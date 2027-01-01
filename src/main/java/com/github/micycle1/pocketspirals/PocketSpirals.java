package com.github.micycle1.pocketspirals;

import java.util.List;
import java.util.Objects;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.geom.prep.PreparedGeometryFactory;

/** Contour-following, two-armed spiral fills in the XY plane. All lengths use input coordinates. */
public final class PocketSpirals {
    private PocketSpirals() {}

    /** Treatment of exposed corners of an inward offset, including corners around holes. */
    public enum JoinStyle { ROUND, MITRE, BEVEL }

    /** Measure a cut along the ring or directly between its endpoints in XY. */
    public enum CutSpacing { ARC_LENGTH, EUCLIDEAN }

    /** Choice of join between consecutive contours. */
    public enum StitchingStrategy {
        /** Stagger successive cuts by one spacing. Prefer short bridges at branches. */
        FERMAT,
        /** Minimize the local change in bending at every join. */
        MINIMUM_CURVATURE,
        /** Keep Fermat arms in pockets and minimize bending at branches and blocked turns. */
        HYBRID,
        /** Choose a feasible sampled join using a repeatable random sequence. */
        RANDOM
    }

    /**
     * @param spacing distance between successive contours
     * @param phase start position as a fraction of the first contour perimeter, in [0, 1)
     * @param smoothingIterations number of spacing-aware smoothing passes, zero for raw polylines
     * @param strategy how to select connections between contours
     * @param seed seed for RANDOM, ignored by the other strategies
     * @param start optional XY starting point covered by the polygon, overrides phase for the first stroke
     * @param joinStyle corner style of the offset contours
     * @param initialInset first offset in input units, zero for the boundary, null for adaptive half-spacing
     * @param cutSpacing how to measure the gaps cut into contours
     */
    public record Options(double spacing, double phase, int smoothingIterations,
                          StitchingStrategy strategy, long seed, Coordinate start,
                          JoinStyle joinStyle, Double initialInset, CutSpacing cutSpacing) {
        public Options {
            if (!Double.isFinite(spacing) || spacing <= 0)
                throw new IllegalArgumentException("Spacing must be finite and positive");
            if (!(phase >= 0 && phase < 1))
                throw new IllegalArgumentException("Phase must be in [0, 1)");
            if (smoothingIterations < 0)
                throw new IllegalArgumentException("Negative smoothing iteration count");
            Objects.requireNonNull(strategy, "strategy");
            Objects.requireNonNull(joinStyle, "joinStyle");
            Objects.requireNonNull(cutSpacing, "cutSpacing");
            if (initialInset != null && (!Double.isFinite(initialInset) || initialInset < 0))
                throw new IllegalArgumentException("Initial inset must be finite and nonnegative");
            if (start != null) {
                if (!start.isValid()) throw new IllegalArgumentException("Start must have finite XY coordinates");
                start = new Coordinate(start.x, start.y);
            }
        }

        @Override
        public Coordinate start() {
            return start == null ? null : start.copy();
        }

        public Options(double spacing, double phase, int smoothingIterations,
                       StitchingStrategy strategy, long seed, Coordinate start) {
            this(spacing, phase, smoothingIterations, strategy, seed, start,
                    JoinStyle.ROUND, null, CutSpacing.ARC_LENGTH);
        }

        public Options(double spacing, double phase, int smoothingIterations, StitchingStrategy strategy) {
            this(spacing, phase, smoothingIterations, strategy, 0L, null);
        }

        public Options(double spacing, double phase, int smoothingIterations) {
            this(spacing, phase, smoothingIterations, StitchingStrategy.HYBRID);
        }

        public Options(double spacing) {
            this(spacing, 0.125, 4);
        }

        public Options withStrategy(StitchingStrategy strategy) {
            return new Options(spacing, phase, smoothingIterations, strategy, seed, start, joinStyle, initialInset, cutSpacing);
        }

        public Options withSeed(long seed) {
            return new Options(spacing, phase, smoothingIterations, strategy, seed, start, joinStyle, initialInset, cutSpacing);
        }

        /** Start at this XY coordinate, or pass null to restore phase-based entry. */
        public Options withStart(Coordinate start) {
            return new Options(spacing, phase, smoothingIterations, strategy, seed, start, joinStyle, initialInset, cutSpacing);
        }

        public Options withJoinStyle(JoinStyle style) {
            return new Options(spacing, phase, smoothingIterations, strategy, seed, start, style, initialInset, cutSpacing);
        }

        /** Use an exact first offset in drawing units, including zero for the boundary. */
        public Options withInitialInset(double inset) {
            return new Options(spacing, phase, smoothingIterations, strategy, seed, start, joinStyle, inset, cutSpacing);
        }

        public Options withCutSpacing(CutSpacing mode) {
            return new Options(spacing, phase, smoothingIterations, strategy, seed, start, joinStyle, initialInset, mode);
        }
    }

    /** A complete uncut contour. Levels and IDs start at zero. Inset is the buffer distance. */
    public record OffsetContour(int id, int level, double inset, boolean hole, LinearRing ring) {}

    /** The two bridges of a successful join, directed from the parent to the child contour. */
    public record Connection(int parentId, int childId, LineString first, LineString second) {}

    /**
     * A standalone chain of contours up to a branch or leaf.
     * @param contourIds ordered IDs of the contours in this pocket
     * @param path the raw spiral before attaching children
     * @param smoothedPath the same spiral smoothed independently with fixed endpoints,
     *                     or a separate copy if smoothing is disabled or unsafe
     */
    public record Pocket(List<Integer> contourIds, LineString path, LineString smoothedPath) {
        public Pocket {
            contourIds = List.copyOf(contourIds);
        }

        public Pocket(List<Integer> contourIds, LineString path) {
            this(contourIds, path, (LineString) path.copy());
        }
    }

    /** Drawing stages from one routing run. Contour IDs index the contours list. */
    public record Result(List<OffsetContour> contours, List<Connection> connections,
                         List<Pocket> pockets, List<LineString> rawPaths, List<LineString> paths) {
        public Result {
            contours = List.copyOf(contours);
            connections = List.copyOf(connections);
            pockets = List.copyOf(pockets);
            rawPaths = List.copyOf(rawPaths);
            paths = List.copyOf(paths);
        }
    }

    /** Creates a single open path with default smoothing. See {@link #generate(Polygon, Options)}. */
    public static LineString generate(Polygon polygon, double spacing) {
        return generate(polygon, new Options(spacing));
    }

    /**
     * Returns the continuous path, or an empty line if no contour fits.
     * @throws IllegalArgumentException if the polygon is invalid or the spacing is below coordinate resolution
     * @throws IllegalStateException if joining every contour would require an unresolved connection
     */
    public static LineString generate(Polygon polygon, Options options) {
        List<LineString> paths = generateAll(polygon, options);
        if (paths.size() > 1)
            throw new IllegalStateException("Could not join " + paths.size() + " strokes. Use generateAll or reduce spacing.");
        return paths.isEmpty() ? polygon.getFactory().createLineString() : paths.get(0);
    }

    /** Like {@link #generateAll(Polygon, Options)} with default smoothing and phase. */
    public static List<LineString> generateAll(Polygon polygon, double spacing) {
        return generateAll(polygon, new Options(spacing));
    }

    /**
     * Returns all strokes, starting with the requested entry or the outer shell.
     * An off-contour entry uses a straight lead-in to the nearest contour.
     * Throws IllegalArgumentException if the entry is outside the polygon or the lead-in leaves it.
     * Keeps unresolved pieces separate.
     * The input is never modified. Offsets use double precision even if the input
     * uses a fixed grid. Returned lines use the input factory without rounding.
     */
    public static List<LineString> generateAll(Polygon polygon, Options options) {
        return run(polygon, options, false).paths();
    }

    /** Like {@link #generateDetailed(Polygon, Options)} with default options. */
    public static Result generateDetailed(Polygon polygon, double spacing) {
        return generateDetailed(polygon, new Options(spacing));
    }

    /** Expose the contours, pocket spirals, bridges and paths, including disconnected pieces. */
    public static Result generateDetailed(Polygon polygon, Options options) {
        return run(polygon, options, true);
    }

    private static final Result EMPTY = new Result(List.of(), List.of(), List.of(), List.of(), List.of());

    private static Result run(Polygon polygon, Options options, boolean detailed) {
        Objects.requireNonNull(options);
        if (polygon.isEmpty()) return EMPTY;
        if (!polygon.isValid()) throw new IllegalArgumentException("Expected a valid polygon");
        Coordinate start = options.start();
        if (start != null && !polygon.covers(polygon.getFactory().createPoint(start)))
            throw new IllegalArgumentException("Start must be inside the polygon or on its boundary");
        var bounds = polygon.getEnvelopeInternal();
        double magnitude = Math.max(Math.max(Math.abs(bounds.getMinX()), Math.abs(bounds.getMaxX())),
                Math.max(Math.abs(bounds.getMinY()), Math.abs(bounds.getMaxY())));
        if (options.spacing() <= 64 * Math.ulp(magnitude))
            throw new IllegalArgumentException("Spacing below coordinate resolution");
        double inset = options.initialInset() == null ? options.spacing() / 2 : options.initialInset();
        if (inset >= Math.min(bounds.getWidth(), bounds.getHeight()) / 2) return EMPTY;

        // Fixed-precision buffer operations can collapse or duplicate whole levels.
        Polygon shape = (Polygon) new GeometryFactory().createGeometry(polygon);
        shape.normalize();
        PreparedGeometry domain = PreparedGeometryFactory.prepare(shape);
        var graph = new ContourGraph(shape, options);
        var router = new Router(graph, options);
        List<LineString> paths = router.trace(polygon.getFactory(), domain);
        if (paths.isEmpty()) return EMPTY;

        Geometry raw = shape.getFactory().buildGeometry(paths);
        if (!raw.isSimple() || !domain.covers(raw))
            throw new IllegalStateException("Invalid contour routing. Try a finer spacing or floating precision.");
        List<LineString> result = paths;
        if (options.smoothingIterations() > 0) {
            List<LineString> smooth = paths.stream().map(p -> CurveOptimizer.smooth(p, domain, options)).toList();
            if (smooth.size() == 1 || shape.getFactory().buildGeometry(smooth).isSimple()) result = smooth;
        }
        if (!detailed) return new Result(List.of(), List.of(), List.of(), List.of(), result);
        return router.details(polygon.getFactory(), domain, paths, result);
    }
}
