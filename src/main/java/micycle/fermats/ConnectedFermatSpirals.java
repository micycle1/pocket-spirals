package micycle.fermats;

import java.util.List;
import java.util.Objects;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.geom.prep.PreparedGeometryFactory;

/** Contour-following, two-armed spiral fills in the XY plane. All lengths use input coordinates. */
public final class ConnectedFermatSpirals {
    private ConnectedFermatSpirals() {}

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
     */
    public record Options(double spacing, double phase, int smoothingIterations,
                          StitchingStrategy strategy, long seed, Coordinate start) {
        public Options {
            if (!Double.isFinite(spacing) || spacing <= 0)
                throw new IllegalArgumentException("Spacing must be finite and positive");
            if (!(phase >= 0 && phase < 1))
                throw new IllegalArgumentException("Phase must be in [0, 1)");
            if (smoothingIterations < 0)
                throw new IllegalArgumentException("Negative smoothing iteration count");
            Objects.requireNonNull(strategy, "strategy");
            if (start != null) {
                if (!start.isValid()) throw new IllegalArgumentException("Start must have finite XY coordinates");
                start = new Coordinate(start.x, start.y);
            }
        }

        @Override
        public Coordinate start() {
            return start == null ? null : start.copy();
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
            return new Options(spacing, phase, smoothingIterations, strategy, seed, start);
        }

        public Options withSeed(long seed) {
            return new Options(spacing, phase, smoothingIterations, strategy, seed, start);
        }

        /** Start at this XY coordinate, or pass null to restore phase-based entry. */
        public Options withStart(Coordinate start) {
            return new Options(spacing, phase, smoothingIterations, strategy, seed, start);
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
        Objects.requireNonNull(options);
        if (polygon.isEmpty()) return List.of();
        if (!polygon.isValid()) throw new IllegalArgumentException("Expected a valid polygon");
        Coordinate start = options.start();
        if (start != null && !polygon.covers(polygon.getFactory().createPoint(start)))
            throw new IllegalArgumentException("Start must be inside the polygon or on its boundary");
        var bounds = polygon.getEnvelopeInternal();
        double magnitude = Math.max(Math.max(Math.abs(bounds.getMinX()), Math.abs(bounds.getMaxX())),
                Math.max(Math.abs(bounds.getMinY()), Math.abs(bounds.getMaxY())));
        if (options.spacing() <= 64 * Math.ulp(magnitude))
            throw new IllegalArgumentException("Spacing below coordinate resolution");
        if (options.spacing() >= Math.min(bounds.getWidth(), bounds.getHeight())) return List.of();

        // Fixed-precision buffer operations can collapse or duplicate whole levels.
        Polygon shape = (Polygon) new GeometryFactory().createGeometry(polygon);
        shape.normalize();
        PreparedGeometry domain = PreparedGeometryFactory.prepare(shape);
        var graph = new ContourGraph(shape, options.spacing());
        List<LineString> paths = new Router(graph, options).trace(polygon.getFactory(), domain);
        if (paths.isEmpty()) return List.of();

        Geometry raw = shape.getFactory().buildGeometry(paths);
        if (!raw.isSimple() || !domain.covers(raw))
            throw new IllegalStateException("Invalid contour routing. Try a finer spacing or floating precision.");
        if (options.smoothingIterations() == 0) return List.copyOf(paths);

        List<LineString> smooth = paths.stream().map(p -> CurveOptimizer.smooth(p, domain, options)).toList();
        return smooth.size() == 1 || shape.getFactory().buildGeometry(smooth).isSimple()
                ? smooth : List.copyOf(paths);
    }
}
