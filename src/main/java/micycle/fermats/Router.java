package micycle.fermats;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Random;

import org.locationtech.jts.algorithm.Angle;
import org.locationtech.jts.algorithm.RobustLineIntersector;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.index.quadtree.Quadtree;

import micycle.fermats.ConnectedFermatSpirals.Options;
import micycle.fermats.ConnectedFermatSpirals.StitchingStrategy;
import micycle.fermats.ContourGraph.Edge;

/** Reroute pairs of contour arcs and walk the resulting two-ended path. */
final class Router {
    private static final class End {
        final Contour ring;
        final double s;
        final Coordinate point;
        End bridge, arc;
        boolean forward;

        End(Contour ring, double s) {
            this.ring = ring;
            this.s = ring.wrap(s);
            point = ring.at(this.s);
        }
    }

    private record Cut(End a, End b) {
        Cut(Contour c, double middle, double width) {
            this(new End(c, middle - width / 2), new End(c, middle + width / 2));
        }

        double width() {
            return a.ring.wrap(b.s - a.s);
        }
    }

    private record Join(Cut from, Cut to, boolean reverse, double cost) {
        End left() { return reverse ? to.b : to.a; }
        End right() { return reverse ? to.a : to.b; }
    }

    private final ContourGraph graph;
    private final Options options;
    private final Random random;
    private final double w;
    private final Quadtree bridges = new Quadtree();
    private final RobustLineIntersector intersector = new RobustLineIntersector();

    Router(ContourGraph graph, Options options) {
        this.graph = graph;
        this.options = options;
        random = new Random(options.seed());
        w = options.spacing();
    }

    List<LineString> trace(GeometryFactory factory, PreparedGeometry domain) {
        if (graph.rings.isEmpty()) return List.of();
        Cut[] incoming = new Cut[graph.rings.size()];
        List<LineString> result = new ArrayList<>();
        var pending = new ArrayDeque<Contour>();
        var roots = new ArrayList<>(graph.rings);
        Coordinate entry = options.start();
        End first = null;
        if (entry != null) {
            first = nearestEntry(entry);
            roots.remove(first.ring);
            roots.add(0, first.ring);
            // Reserve the lead-in before choosing any bridges, including those
            // that approach this contour from the outside.
            if (entry.distance(first.point) > w * 1e-8) {
                var lead = new LineSegment(entry, first.point);
                if (!domain.covers(lead.toGeometry(factory)))
                    throw new IllegalArgumentException("Lead-in to nearest contour leaves the polygon");
                bridges.insert(new Envelope(entry, first.point), lead);
            }
        }
        for (Contour root : roots) {
            if (incoming[root.id] != null) continue;
            End origin = first != null ? first : new End(root, root.length * options.phase());
            Cut start = entryCut(origin);
            incoming[root.id] = start;
            pending.add(root);
            while (!pending.isEmpty()) {
                Contour ring = pending.removeFirst();
                Cut in = incoming[ring.id];
                List<Cut> cuts = new ArrayList<>();
                cuts.add(in);
                boolean chain = ring.tree.size() == (ring == root ? 1 : 2);
                for (Edge edge : ring.tree) {
                    Contour child = edge.other(ring);
                    if (incoming[child.id] != null) continue;
                    Join join = choose(ring, child, edge, cuts, chain);
                    if (join == null) continue; // child becomes a separate root
                    cuts.add(join.from);
                    connect(join.from.a, join.left());
                    connect(join.from.b, join.right());
                    incoming[child.id] = join.to;
                    pending.add(child);
                }
                pairArcs(ring, cuts);
            }
            result.add(walk(factory, start, entry));
            first = null;
            entry = null;
        }
        return result;
    }

    /** Keep the requested entry fixed. Shorten its gap if it would consume
     * every reciprocal site leading to one of the root's neighbors. */
    private Cut entryCut(End origin) {
        Contour root = origin.ring;
        double width = Math.min(root.length / 5, root.tree.size() == 1 && usesArms() ? 1.8 * w : w);
        for (Edge edge : root.tree) {
            double farthest = 0;
            for (var site : edge.sites) {
                double s = edge.a == root ? site.a() : site.b();
                farthest = Math.max(farthest, root.wrap(origin.s - s));
                if (farthest > width + 0.1 * w) break;
            }
            if (farthest > 0 && farthest <= width + 0.1 * w)
                width = Math.min(width, farthest / 2);
        }
        return new Cut(new End(root, origin.s - width), origin);
    }

    private boolean usesArms() {
        return options.strategy() == StitchingStrategy.FERMAT || options.strategy() == StitchingStrategy.HYBRID;
    }

    private Join choose(Contour ring, Contour child, Edge edge, List<Cut> cuts, boolean chain) {
        Cut in = cuts.get(0);
        // Figure 5. Move both rerouting points back by one spacing. In a
        // chain the two cuts overlap, leaving one long arc and one short arc.
        // The incoming arm takes the short arc on every other contour.
        if (usesArms() && chain && in.width() > 1.05 * w && ring.length > 2 * (w + in.width())) {
            Join arm = staggered(ring, child, edge, in);
            if (arm != null) return arm;
        }

        // At a branch, splice each child into a free interval of the parent.
        // Also use this when a gradient link dies at a corner or narrow neck.
        double desired = usesArms() && child.tree.size() == 2 ? 1.8 * w : w;
        double max = Math.min(Math.min(ring.length, child.length) / 5, desired);
        for (double factor : new double[]{1, 0.55, 0.2, 0.05}) {
            double width = max * factor;
            Join best = null;
            double bestScore = Double.POSITIVE_INFINITY;
            for (var site : edge.sites) {
                double s = edge.a == ring ? site.a() : site.b();
                double t = edge.a == ring ? site.b() : site.a();
                if (!free(ring, cuts, s, width)) continue;
                Join join = candidate(ring, child, s, t, width);
                double score = switch (options.strategy()) {
                    case FERMAT -> join.cost + (chain ? 0.12 * ring.wrap(in.a.s - (s + width / 2)) : 0);
                    case MINIMUM_CURVATURE, HYBRID -> bendingChange(join);
                    case RANDOM -> random.nextDouble();
                };
                if ((best == null || score < bestScore || score == bestScore && join.cost < best.cost) && clear(join)) {
                    bestScore = score;
                    best = join;
                }
            }
            if (best != null) return best;
        }
        return null;
    }

    /** Use a reciprocal site even on a regular turn, where an unconstrained
     * projection could otherwise jump to an unrelated part of the next contour. */
    private Join staggered(Contour ring, Contour child, Edge edge, Cut in) {
        double width = in.width();
        double middle = in.a.s + width / 2;
        double bestError = 0.65 * w;
        Join best = null;
        for (var site : edge.sites) {
            double s = edge.a == ring ? site.a() : site.b();
            double t = edge.a == ring ? site.b() : site.a();
            double shift = ring.wrap(middle - s);
            double error = Math.abs(shift - w);
            if (shift >= width - 0.05 * w || error >= bestError) continue;
            Join join = candidate(ring, child, s, t, width);
            if (join.cost < 3.2 * w && clear(join)) {
                bestError = error;
                best = join;
            }
        }
        return best;
    }

    // Estimate the change in squared turning angles at all four bridge ends.
    // Subtracting the bend we remove favors replacing a corner over cutting a flat.
    private double bendingChange(Join join) {
        End a = join.reverse ? join.from.b : join.from.a;
        End b = join.reverse ? join.from.a : join.from.b;
        return bendingChange(join.from, join.left(), join.right()) + bendingChange(join.to, a, b);
    }

    private double bendingChange(Cut cut, End left, End right) {
        Contour ring = cut.a.ring;
        double h = Math.min(0.5 * w, cut.width() / 2);
        Coordinate before = ring.at(cut.a.s - h), after = ring.at(cut.b.s + h);
        Coordinate a = cut.a.point, b = cut.b.point, middle = ring.at(cut.a.s + cut.width() / 2);
        double removed = bend(before, a, middle) + bend(a, middle, b) + bend(middle, b, after);
        return bend(before, a, left.point) + bend(right.point, b, after) - removed;
    }

    private static double bend(Coordinate a, Coordinate b, Coordinate c) {
        double turn = Math.PI - Angle.angleBetween(a, b, c);
        return turn * turn;
    }

    private End nearestEntry(Coordinate p) {
        double best = Double.POSITIVE_INFINITY;
        End entry = null;
        for (Contour ring : graph.rings) {
            for (int i = 1; i < ring.points.length; i++) {
                var seg = new LineSegment(ring.points[i - 1], ring.points[i]);
                double d = seg.distance(p);
                if (d < best) {
                    best = d;
                    entry = new End(ring, ring.distance[i - 1] + seg.segmentFraction(p) * seg.getLength());
                }
            }
        }
        return entry;
    }

    private static boolean free(Contour ring, List<Cut> cuts, double s, double width) {
        for (Cut cut : cuts) {
            double d = ring.wrap(s - cut.b.s);
            double margin = width * 0.53;
            if (d < margin || d > ring.length - cut.width() - margin) return false;
        }
        return true;
    }

    private Join candidate(Contour ring, Contour child, double s, double t, double width) {
        Cut from = new Cut(ring, s, width);
        Cut to = new Cut(child, t, Math.min(width, child.length / 4));
        double direct = from.a.point.distance(to.a.point) + from.b.point.distance(to.b.point);
        double reversed = from.a.point.distance(to.b.point) + from.b.point.distance(to.a.point);
        // Penalize pinching at corners, even if both bridges are short.
        double pinch = width + to.width() - from.a.point.distance(from.b.point) - to.a.point.distance(to.b.point);
        return new Join(from, to, reversed < direct, Math.min(direct, reversed) + pinch);
    }

    private boolean clear(Join join) {
        var first = new LineSegment(join.from.a.point, join.left().point);
        var second = new LineSegment(join.from.b.point, join.right().point);
        return !intersects(first, second) && visible(first, join) && visible(second, join);
    }

    private boolean visible(LineSegment link, Join join) {
        Envelope box = new Envelope(link.p0, link.p1);
        if (!graph.visible(link, join.from.a.ring, join.to.a.ring)) return false;
        for (Object item : bridges.query(box))
            if (intersects(link, (LineSegment) item)) return false;
        return true;
    }

    private boolean intersects(LineSegment a, LineSegment b) {
        intersector.computeIntersection(a.p0, a.p1, b.p0, b.p1);
        return intersector.hasIntersection();
    }

    private void connect(End a, End b) {
        a.bridge = b;
        b.bridge = a;
        bridges.insert(new Envelope(a.point, b.point), new LineSegment(a.point, b.point));
    }

    private static void pairArcs(Contour ring, List<Cut> cuts) {
        // Starting at the end of the incoming cut, keep alternate intervals.
        // Overlap: b -> c and a -> d. Separate cuts: b -> c and d -> a.
        double start = cuts.get(0).b.s;
        List<End> ends = new ArrayList<>();
        for (Cut cut : cuts) {
            ends.add(cut.a);
            ends.add(cut.b);
        }
        ends.sort(Comparator.comparingDouble(e -> ring.wrap(e.s - start)));
        for (int i = 0; i < ends.size(); i += 2) {
            End a = ends.get(i), b = ends.get(i + 1);
            a.arc = b;
            b.arc = a;
            a.forward = true;
        }
    }

    private LineString walk(GeometryFactory factory, Cut start, Coordinate entry) {
        CoordinateList path = new CoordinateList();
        if (entry != null) path.add(entry, false);
        for (End e = start.b; e != null; e = e.arc.bridge) {
            if (e != start.b || entry == null || entry.distance(e.point) > w * 1e-8)
                path.add(e.point, false);
            e.ring.append(path, e.s, e.arc.s, e.forward);
            path.add(e.arc.point, false);
        }
        return factory.createLineString(path.toCoordinateArray());
    }
}
