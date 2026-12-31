package micycle.fermats;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;

import org.locationtech.jts.algorithm.RobustLineIntersector;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.index.quadtree.Quadtree;

import micycle.fermats.ConnectedFermatSpirals.Options;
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
    private final double w;
    private final Quadtree bridges = new Quadtree();
    private final RobustLineIntersector intersector = new RobustLineIntersector();

    Router(ContourGraph graph, Options options) {
        this.graph = graph;
        this.options = options;
        w = options.spacing();
    }

    List<LineString> trace(GeometryFactory factory) {
        Cut[] incoming = new Cut[graph.rings.size()];
        List<LineString> result = new ArrayList<>();
        var pending = new ArrayDeque<Contour>();
        for (Contour root : graph.rings) {
            if (incoming[root.id] != null) continue;
            double width = Math.min(root.length / 5, root.tree.size() == 1 ? 1.8 * w : w);
            Cut start = new Cut(root, root.length * options.phase() - width / 2, width);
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
            result.add(walk(factory, start));
        }
        return result;
    }

    private Join choose(Contour ring, Contour child, Edge edge, List<Cut> cuts, boolean chain) {
        Cut in = cuts.get(0);
        // Figure 5. Move both rerouting points back by one spacing. In a
        // chain the two cuts overlap, leaving one long arc and one short arc.
        // The incoming arm takes the short arc on every other contour.
        double target = in.a.s + in.width() / 2 - w;
        if (chain && in.width() > 1.05 * w && ring.length > 2 * (w + in.width())) {
            Coordinate p = ring.at(target);
            double t = nearest(child, p);
            Join join = candidate(ring, child, target, t, in.width(), 0);
            if (join.cost < 3.2 * w && clear(join)) return join;
        }

        // At a branch, splice each child into a free interval of the parent.
        // Also use this when a gradient link dies at a corner or narrow neck.
        double max = Math.min(Math.min(ring.length, child.length) / 5, child.tree.size() == 2 ? 1.8 * w : w);
        for (double factor : new double[]{1, 0.55, 0.2, 0.05}) {
            double width = max * factor;
            Join best = null;
            for (var site : edge.sites) {
                double s = edge.a == ring ? site.a() : site.b();
                double t = edge.a == ring ? site.b() : site.a();
                if (!free(ring, cuts, s, width)) continue;
                double shift = chain ? ring.wrap(in.a.s - (s + width / 2)) : 0;
                Join join = candidate(ring, child, s, t, width, 0.12 * shift);
                if ((best == null || join.cost < best.cost) && clear(join)) best = join;
            }
            if (best != null) return best;
        }
        return null;
    }

    private static double nearest(Contour ring, Coordinate p) {
        double best = Double.POSITIVE_INFINITY, s = 0;
        for (int i = 1; i < ring.points.length; i++) {
            var seg = new LineSegment(ring.points[i - 1], ring.points[i]);
            double d = seg.distance(p);
            if (d < best) {
                best = d;
                s = ring.distance[i - 1] + seg.segmentFraction(p) * seg.getLength();
            }
        }
        return s;
    }

    private static boolean free(Contour ring, List<Cut> cuts, double s, double width) {
        for (Cut cut : cuts) {
            double d = ring.wrap(s - cut.b.s);
            double margin = width * 0.53;
            if (d < margin || d > ring.length - cut.width() - margin) return false;
        }
        return true;
    }

    private Join candidate(Contour ring, Contour child, double s, double t, double width, double penalty) {
        Cut from = new Cut(ring, s, width);
        Cut to = new Cut(child, t, Math.min(width, child.length / 4));
        double direct = from.a.point.distance(to.a.point) + from.b.point.distance(to.b.point);
        double reversed = from.a.point.distance(to.b.point) + from.b.point.distance(to.a.point);
        // Penalize pinching at corners, even if both bridges are short.
        double pinch = 2 * width - from.a.point.distance(from.b.point) - to.a.point.distance(to.b.point);
        return new Join(from, to, reversed < direct, Math.min(direct, reversed) + penalty + pinch);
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

    private static LineString walk(GeometryFactory factory, Cut start) {
        CoordinateList path = new CoordinateList();
        for (End e = start.b; e != null; e = e.arc.bridge) {
            path.add(e.point, false);
            e.ring.append(path, e.s, e.arc.s, e.forward);
            path.add(e.arc.point, false);
        }
        return factory.createLineString(path.toCoordinateArray());
    }
}
