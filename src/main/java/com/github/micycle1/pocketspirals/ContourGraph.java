package com.github.micycle1.pocketspirals;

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

import com.github.micycle1.pocketspirals.PocketSpirals.Options;

/** Bidirectional stitching tuples (Tang & Ma, section 3) and a minimum spanning forest. */
final class ContourGraph {
    private static final double LAYER_RADIUS = 1.55;
    private static final double PEER_RADIUS = 2.25;

    private record Segment(Contour ring, LineSegment line) {}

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
        this(polygon, new Options(spacing));
    }

    ContourGraph(Polygon polygon, Options options) {
        w = options.spacing();
        offsets(polygon, options);
        if (rings.size() < 2) return;
        for (Contour ring : rings) {
            for (int i = 0; i < ring.points.length - 1; i++) {
                var line = new LineSegment(ring.points[i], ring.points[i + 1]);
                index.insert(new Envelope(line.p0, line.p1), new Segment(ring, line));
            }
        }
        // At zero inset the boundary is already indexed as level zero. Its own
        // bridges must be allowed to touch it at their endpoints.
        if (rings.get(0).inset > 0) indexBoundary(polygon);
        buildTree();
    }

    private void indexBoundary(Polygon polygon) {
        for (int i = 0; i <= polygon.getNumInteriorRing(); i++) {
            var line = i == 0 ? polygon.getExteriorRing() : polygon.getInteriorRingN(i - 1);
            Coordinate[] p = line.getCoordinates();
            for (int j = 1; j < p.length; j++)
                boundary.insert(new Envelope(p[j - 1], p[j]), new LineSegment(p[j - 1], p[j]));
        }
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

    private void offsets(Polygon shape, Options options) {
        var params = new BufferParameters(16);
        params.setSimplifyFactor(0);
        params.setJoinStyle(switch (options.joinStyle()) {
            case ROUND -> BufferParameters.JOIN_ROUND;
            case MITRE -> BufferParameters.JOIN_MITRE;
            case BEVEL -> BufferParameters.JOIN_BEVEL;
        });
        boolean adaptive = options.initialInset() == null;
        double inset = adaptive ? w / 2 : options.initialInset();
        for (int level = 0; ; level++) {
            double offset = inset + level * w;
            Geometry layer = offset == 0 ? shape.copy() : BufferOp.bufferOp(shape, -offset, params);
            if (layer.isEmpty()) break;

            // Preserve a narrow neck or a hole at the first level whenever possible.
            if (adaptive && level == 0) {
                while (inset > w / 1024 && (layer.getNumGeometries() != 1 ||
                        ((Polygon) layer.getGeometryN(0)).getNumInteriorRing() != shape.getNumInteriorRing())) {
                    inset /= 2;
                    offset = inset;
                    layer = BufferOp.bufferOp(shape, -inset, params);
                }
            }
            layer.normalize();
            for (int i = 0; i < layer.getNumGeometries(); i++) {
                Polygon p = (Polygon) layer.getGeometryN(i);
                add(level, offset, false, p.getExteriorRing());
                for (int j = 0; j < p.getNumInteriorRing(); j++) add(level, offset, true, p.getInteriorRingN(j));
            }
        }
    }

    private void add(int level, double inset, boolean hole, LineString ring) {
        if (ring.getLength() > w * 1e-8)
            rings.add(new Contour(rings.size(), level, inset, hole, ring));
    }

    /** A nearest neighbor in each adjacent layer, independent of traversal direction. */
    private static final class Sample {
        final int id;
        final Contour ring;
        final double s, step;
        final Coordinate point;
        Sample inner, outer;
        double innerDistance = Double.POSITIVE_INFINITY, outerDistance = Double.POSITIVE_INFINITY;
        // Equal-depth joins close a band. Match separately per opposing ring
        // so a closer hole cannot hide every connection to the shell.
        Map<Contour, Sample> peers;

        Sample(int id, Contour ring, double s, double step) {
            this.id = id;
            this.ring = ring;
            this.s = s;
            this.step = step;
            point = ring.at(s);
        }

        void considerEarlier(Sample other, double w, ProximityGrid grid) {
            int delta = ring.level - other.ring.level;
            if (delta > 1) return;
            double d = point.distance(other.point);
            if (delta == 0) {
                if (d > PEER_RADIUS * w) return;
                considerPeer(other, d, grid);
                other.considerPeer(this, d, grid);
            } else if (d <= LAYER_RADIUS * w) {
                if (d < outerDistance || (d == outerDistance && grid.precedes(other.id, outer.id))) {
                    outerDistance = d;
                    outer = other;
                }
                if (d < other.innerDistance || (d == other.innerDistance && grid.precedes(id, other.inner.id))) {
                    other.innerDistance = d;
                    other.inner = this;
                }
            }
        }

        private void considerPeer(Sample other, double d, ProximityGrid grid) {
            if (peers == null) peers = new HashMap<>();
            Sample prev = peers.get(other.ring);
            double best = prev == null ? Double.POSITIVE_INFINITY : point.distance(prev.point);
            if (d < best || (d == best && grid.precedes(other.id, prev.id))) peers.put(other.ring, other);
        }
    }

    int sampleCount(Contour ring) {
        return Math.max(12, (int) Math.ceil(ring.length / (0.25 * w)));
    }

    private List<Edge> reciprocalEdges() {
        int size = rings.stream().mapToInt(this::sampleCount).sum();
        Sample[] samples = new Sample[size];
        int sizeFilled = 0;
        boolean hasPeers = false;
        for (Contour ring : rings) {
            int count = sampleCount(ring);
            double step = ring.length / count;
            if (sizeFilled > 0 && samples[sizeFilled - 1].ring.level == ring.level) hasPeers = true;
            for (int i = 0; i < count; i++) {
                samples[sizeFilled] = new Sample(sizeFilled, ring, i * step, step);
                sizeFilled++;
            }
        }

        var grid = new ProximityGrid(size);
        grid.reset((hasPeers ? PEER_RADIUS : LAYER_RADIUS) * w, i -> new Envelope(samples[i].point));
        int start = 0;
        for (Contour ring : rings) {
            int count = sampleCount(ring);
            // Rings arrive in level order. Compare each pair in both directions
            // before indexing this ring, so we never search its own samples.
            for (int i = 0; i < count; i++) {
                Sample p = samples[start + i];
                int x = grid.cell(p.point.x), y = grid.cell(p.point.y);
                for (int dx = -1; dx <= 1; dx++) {
                    for (int dy = -1; dy <= 1; dy++) {
                        for (int j = grid.first(x + dx, y + dy); j >= 0; j = grid.next(j))
                            p.considerEarlier(samples[j], w, grid);
                    }
                }
            }
            for (int i = start; i < start + count; i++)
                grid.insert(i, samples[i].point.x, samples[i].point.y);
            start += count;
        }

        Map<Long, Edge> pairs = new HashMap<>();
        for (Sample p : samples) {
            if (p.inner != null && p.inner.outer == p) addPair(pairs, p, p.inner);
            if (p.peers == null) continue;
            for (Sample q : p.peers.values()) {
                if (p.ring.id < q.ring.id && q.peers.get(p.ring) == p) addPair(pairs, p, q);
            }
        }
        return new ArrayList<>(pairs.values());
    }

    private static void addPair(Map<Long, Edge> pairs, Sample p, Sample q) {
        long key = ((long) p.ring.id << 32) | q.ring.id;
        Edge edge = pairs.computeIfAbsent(key, k -> new Edge(p.ring, q.ring));
        edge.sites.add(new Site(p.s, q.s));
        if (p.ring.level == q.ring.level) edge.weight = Math.min(edge.weight, p.point.distance(q.point));
        else edge.weight += (p.step + q.step) / 2;
    }

    private void buildTree() {
        // Kruskal. Equal-level edges close bands where a hole meets another
        // hole or the exterior between two offsets, e.g. the middle of an annulus.
        List<Edge> edges = reciprocalEdges();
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
}
