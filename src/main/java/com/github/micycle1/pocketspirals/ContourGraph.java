package com.github.micycle1.pocketspirals;

import java.util.ArrayList;
import java.util.Arrays;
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

    /** Nearest sample on one opposing ring of the same level. */
    private static final class Peer {
        final int ring;
        final Peer next;
        int sample;
        double distance2 = Double.POSITIVE_INFINITY;

        Peer(int ring, Peer next) {
            this.ring = ring;
            this.next = next;
        }

        static Peer find(Peer peer, int ring) {
            while (peer != null && peer.ring != ring) peer = peer.next;
            return peer;
        }
    }

    /** Evenly spaced samples of every ring, each with its nearest neighbor in
     * both adjacent layers, independent of traversal direction. */
    private static final class Samples {
        final int[] ring, inner, outer;
        final double[] s, x, y, innerDistance2, outerDistance2;
        // Equal-depth joins close a band. Match separately per opposing ring
        // so a closer hole cannot hide every connection to the shell.
        final Peer[] peers;

        Samples(int size) {
            ring = new int[size];
            inner = new int[size];
            outer = new int[size];
            s = new double[size];
            x = new double[size];
            y = new double[size];
            innerDistance2 = new double[size];
            outerDistance2 = new double[size];
            peers = new Peer[size];
            Arrays.fill(inner, -1);
            Arrays.fill(outer, -1);
            Arrays.fill(innerDistance2, Double.POSITIVE_INFINITY);
            Arrays.fill(outerDistance2, Double.POSITIVE_INFINITY);
        }

        // Lower indices win exact ties.
        void matchLayers(int i, int j, double d2) {
            if (d2 < outerDistance2[i] || (d2 == outerDistance2[i] && j < outer[i])) {
                outerDistance2[i] = d2;
                outer[i] = j;
            }
            if (d2 < innerDistance2[j] || (d2 == innerDistance2[j] && i < inner[j])) {
                innerDistance2[j] = d2;
                inner[j] = i;
            }
        }

        void matchPeer(int i, int j, double d2) {
            Peer peer = Peer.find(peers[i], ring[j]);
            if (peer == null) peer = peers[i] = new Peer(ring[j], peers[i]);
            if (d2 < peer.distance2 || (d2 == peer.distance2 && j < peer.sample)) {
                peer.distance2 = d2;
                peer.sample = j;
            }
        }
    }

    int sampleCount(Contour ring) {
        return Math.max(12, (int) Math.ceil(ring.length / (0.25 * w)));
    }

    private List<Edge> reciprocalEdges() {
        int size = rings.stream().mapToInt(this::sampleCount).sum();
        var samples = new Samples(size);
        int filled = 0;
        boolean hasPeers = false;
        Contour previous = null;
        for (Contour ring : rings) {
            int count = sampleCount(ring);
            double step = ring.length / count;
            if (previous != null && previous.level == ring.level) hasPeers = true;
            previous = ring;
            for (int i = 0; i < count; i++, filled++) {
                samples.ring[filled] = ring.id;
                samples.s[filled] = i * step;
                Coordinate p = ring.at(i * step);
                samples.x[filled] = p.x;
                samples.y[filled] = p.y;
            }
        }

        var grid = new ProximityGrid(size);
        grid.build((hasPeers ? PEER_RADIUS : LAYER_RADIUS) * w, samples.x, samples.y);
        double layerRadius2 = LAYER_RADIUS * LAYER_RADIUS * w * w;
        double peerRadius2 = PEER_RADIUS * PEER_RADIUS * w * w;
        // Rings arrive in level order, so the samples of the preceding layer
        // [outer, layer) and earlier rings at this level [layer, start) are both
        // contiguous. Matching updates both sides, so later rings can wait.
        int outer = 0, layer = 0, start = 0, level = rings.get(0).level;
        for (Contour ring : rings) {
            if (ring.level != level) {
                outer = ring.level == level + 1 ? layer : start;
                layer = start;
                level = ring.level;
            }
            int end = start + sampleCount(ring);
            for (int i = start; i < end; i++) {
                double x = samples.x[i], y = samples.y[i];
                int cx = grid.cell(x), cy = grid.cell(y);
                for (int gx = cx - 1; gx <= cx + 1; gx++) {
                    for (int gy = cy - 1; gy <= cy + 1; gy++) {
                        int bucket = grid.bucket(gx, gy);
                        for (int slot = grid.start(bucket), stop = grid.end(bucket); slot < stop; slot++) {
                            int j = grid.items[slot];
                            if (j < outer) continue;
                            if (j >= start) break;
                            double dx = x - grid.x[slot], dy = y - grid.y[slot];
                            double d2 = dx * dx + dy * dy;
                            if (j < layer) {
                                if (d2 <= layerRadius2) samples.matchLayers(i, j, d2);
                            } else if (d2 <= peerRadius2) {
                                samples.matchPeer(i, j, d2);
                                samples.matchPeer(j, i, d2);
                            }
                        }
                    }
                }
            }
            start = end;
        }

        Map<Long, Edge> pairs = new HashMap<>();
        for (int i = 0; i < size; i++) {
            int j = samples.inner[i];
            if (j >= 0 && samples.outer[j] == i) {
                Edge edge = addPair(pairs, samples, i, j);
                edge.weight += (edge.a.length / sampleCount(edge.a) + edge.b.length / sampleCount(edge.b)) / 2;
            }
            for (Peer peer = samples.peers[i]; peer != null; peer = peer.next) {
                if (samples.ring[i] > peer.ring) continue;
                Peer back = Peer.find(samples.peers[peer.sample], samples.ring[i]);
                if (back.sample != i) continue;
                Edge edge = addPair(pairs, samples, i, peer.sample);
                edge.weight = Math.min(edge.weight, Math.sqrt(peer.distance2));
            }
        }
        return new ArrayList<>(pairs.values());
    }

    private Edge addPair(Map<Long, Edge> pairs, Samples samples, int i, int j) {
        Contour a = rings.get(samples.ring[i]), b = rings.get(samples.ring[j]);
        Edge edge = pairs.computeIfAbsent(((long) a.id << 32) | b.id, k -> new Edge(a, b));
        edge.sites.add(new Site(samples.s[i], samples.s[j]));
        return edge;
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
