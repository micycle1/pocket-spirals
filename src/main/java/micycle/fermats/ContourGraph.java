package micycle.fermats;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.locationtech.jts.algorithm.RobustLineIntersector;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.index.strtree.STRtree;
import org.locationtech.jts.operation.buffer.BufferOp;
import org.locationtech.jts.operation.buffer.BufferParameters;

/** Sample the connecting segments of section 4 and build the minimum spanning forest. */
final class ContourGraph {
    private record Segment(Contour ring, int index, LineSegment line) {
        double project(Coordinate p) {
            int i = index;
            return ring.distance[i] + line.segmentFraction(p) * (ring.distance[i + 1] - ring.distance[i]);
        }
    }

    record Site(double a, double b) {}

    static final class Edge {
        final Contour a, b;
        final List<Site> sites = new ArrayList<>();
        double weight;

        Edge(Contour a, Contour b) {
            this.a = a;
            this.b = b;
            if (a.level == b.level) weight = Double.POSITIVE_INFINITY;
        }

        Contour other(Contour c) {
            return c == a ? b : a;
        }
    }

    final List<Contour> rings = new ArrayList<>();
    private final STRtree index = new STRtree();
    private final STRtree boundary = new STRtree();
    private final RobustLineIntersector intersector = new RobustLineIntersector();
    private final double w;

    ContourGraph(Polygon polygon, double spacing) {
        w = spacing;
        offsets(polygon);
        if (rings.isEmpty()) return;
        for (Contour ring : rings) {
            for (int i = 0; i < ring.points.length - 1; i++) {
                var line = new LineSegment(ring.points[i], ring.points[i + 1]);
                index.insert(new Envelope(line.p0, line.p1), new Segment(ring, i, line));
            }
        }
        // Include the domain boundary in subsequent visibility tests.
        for (int i = 0; i <= polygon.getNumInteriorRing(); i++) {
            var line = i == 0 ? polygon.getExteriorRing() : polygon.getInteriorRingN(i - 1);
            Coordinate[] p = line.getCoordinates();
            for (int j = 1; j < p.length; j++)
                boundary.insert(new Envelope(p[j - 1], p[j]), new LineSegment(p[j - 1], p[j]));
        }
        buildTree();
    }

    boolean visible(LineSegment link, Contour from, Contour to) {
        Envelope box = new Envelope(link.p0, link.p1);
        for (Object item : index.query(box)) {
            Segment seg = (Segment) item;
            intersector.computeIntersection(link.p0, link.p1, seg.line.p0, seg.line.p1);
            if (!intersector.hasIntersection()) continue;
            if (intersector.getIntersectionNum() > 1) return false;
            Coordinate p = intersector.getIntersection(0);
            if (seg.ring == from && p.distance(link.p0) < 1e-7 * w) continue;
            if (seg.ring == to && p.distance(link.p1) < 1e-7 * w) continue;
            return false;
        }
        for (Object item : boundary.query(box)) {
            LineSegment seg = (LineSegment) item;
            intersector.computeIntersection(link.p0, link.p1, seg.p0, seg.p1);
            if (intersector.hasIntersection()) return false;
        }
        return true;
    }

    private boolean reachable(Edge edge) {
        for (Site s : edge.sites) {
            var link = new LineSegment(edge.a.at(s.a), edge.b.at(s.b));
            if (visible(link, edge.a, edge.b)) return true;
        }
        return false;
    }

    private void offsets(Polygon shape) {
        var params = new BufferParameters(16);
        params.setSimplifyFactor(0);
        double inset = w / 2;
        for (int level = 0; ; level++) {
            Geometry layer = BufferOp.bufferOp(shape, -(inset + level * w), params);
            if (layer.isEmpty()) break;

            // Preserve a narrow neck or a hole at the first level whenever possible.
            if (level == 0) {
                while (inset > w / 1024 && (layer.getNumGeometries() != 1 ||
                        ((Polygon) layer.getGeometryN(0)).getNumInteriorRing() != shape.getNumInteriorRing())) {
                    inset /= 2;
                    layer = BufferOp.bufferOp(shape, -inset, params);
                }
            }
            layer.normalize();
            for (int i = 0; i < layer.getNumGeometries(); i++) {
                Polygon p = (Polygon) layer.getGeometryN(i);
                add(level, p.getExteriorRing());
                for (int j = 0; j < p.getNumInteriorRing(); j++) add(level, p.getInteriorRingN(j));
            }
        }
    }

    private void add(int level, LineString ring) {
        if (ring.getLength() > w * 1e-8)
            rings.add(new Contour(rings.size(), level, ring));
    }

    private void buildTree() {
        Map<Long, Edge> pairs = new HashMap<>();
        for (Contour ring : rings) {
            int count = Math.max(12, (int) Math.ceil(ring.length / (0.5 * w)));
            double step = ring.length / count;
            for (int i = 0; i < count; i++) sample(pairs, ring, i * step, step);
        }

        // Kruskal. Equal-level edges close bands where a hole meets another
        // hole or the exterior between two offsets, e.g. the middle of an annulus.
        List<Edge> edges = new ArrayList<>(pairs.values());
        edges.removeIf(e -> e.weight == 0);
        edges.sort(Comparator.comparing((Edge e) -> e.a.level == e.b.level)
                .thenComparingDouble(e -> e.weight).thenComparingInt(e -> e.a.id).thenComparingInt(e -> e.b.id));
        int[] parent = new int[rings.size()];
        for (int i = 0; i < parent.length; i++) parent[i] = i;
        for (Edge e : edges) {
            int a = find(parent, e.a.id), b = find(parent, e.b.id);
            if (a == b || !reachable(e)) continue;
            parent[b] = a;
            e.a.tree.add(e);
            e.b.tree.add(e);
        }
    }

    private static int find(int[] parent, int i) {
        while (i != parent[i]) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    }

    private void sample(Map<Long, Edge> pairs, Contour ring, double s, double step) {
        Coordinate p = ring.at(s);
        Envelope box = new Envelope(p);
        box.expandBy(2.25 * w);
        Map<Contour, Segment> nearby = new HashMap<>();
        index.query(box, item -> {
            Segment seg = (Segment) item;
            Contour other = seg.ring;
            if (other == ring || Math.abs(other.level - ring.level) > 1) return;
            double d = seg.line.distance(p);
            if (d > (other.level == ring.level ? 2.25 : 1.55) * w) return;
            Segment prev = nearby.get(other);
            if (prev == null || d < prev.line.distance(p)) nearby.put(other, seg);
        });

        Edge nearest = null;
        double min = Double.POSITIVE_INFINITY;
        for (Segment seg : nearby.values()) {
            Contour other = seg.ring;
            boolean first = ring.id < other.id;
            Contour a = first ? ring : other, b = first ? other : ring;
            long key = ((long) a.id << 32) | b.id;
            Edge edge = pairs.computeIfAbsent(key, k -> new Edge(a, b));
            double t = seg.project(p);
            edge.sites.add(first ? new Site(s, t) : new Site(t, s));
            double d = seg.line.distance(p);
            // For equal levels there is no inward ordering. Prefer the narrowest gap.
            if (other.level == ring.level) edge.weight = Math.min(edge.weight, d);
            if (other.level > ring.level && (d < min || d == min && other.id < nearest.b.id)) {
                min = d;
                nearest = edge;
            }
        }
        if (nearest != null) nearest.weight += step;
    }
}
