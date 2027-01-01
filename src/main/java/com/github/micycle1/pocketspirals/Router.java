package com.github.micycle1.pocketspirals;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Random;

import org.locationtech.jts.algorithm.Angle;
import org.locationtech.jts.algorithm.RobustLineIntersector;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.geom.prep.PreparedGeometryFactory;
import org.locationtech.jts.index.quadtree.Quadtree;

import com.github.micycle1.pocketspirals.PocketSpirals.*;
import com.github.micycle1.pocketspirals.Contour.Anchor;
import com.github.micycle1.pocketspirals.ContourGraph.Edge;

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
        Cut(Contour c, double middle, double span) {
            this(new End(c, middle - span / 2), new End(c, middle + span / 2));
        }

        double span() {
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
    private final Cut[] incoming;
    private final List<Join> joins = new ArrayList<>();
    private final Quadtree bridges = new Quadtree();
    private final RobustLineIntersector intersector = new RobustLineIntersector();

    Router(ContourGraph graph, Options options) {
        this.graph = graph;
        this.options = options;
        random = new Random(options.seed());
        w = options.spacing();
        incoming = new Cut[graph.rings.size()];
    }

    List<LineString> trace(GeometryFactory factory, PreparedGeometry domain) {
        if (graph.rings.isEmpty()) return List.of();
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
                    joins.add(join);
                    cuts.add(join.from);
                    connect(join.from.a, join.left());
                    connect(join.from.b, join.right());
                    incoming[child.id] = join.to;
                    pending.add(child);
                }
                pairArcs(ring, cuts);
            }
            result.add(walk(factory, start, entry, null));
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
        double span = arcSpan(root, origin.s, width, Anchor.END);
        while (Double.isNaN(span)) {
            width /= 2;
            span = arcSpan(root, origin.s, width, Anchor.END);
        }
        for (Edge edge : root.tree) {
            double farthest = 0;
            for (var site : edge.sites) {
                double s = edge.a == root ? site.a() : site.b();
                farthest = Math.max(farthest, root.wrap(origin.s - s));
                if (farthest > span + 0.1 * w) break;
            }
            if (farthest > 0 && farthest <= span + 0.1 * w)
                span = Math.min(span, farthest / 2);
        }
        return new Cut(new End(root, origin.s - span), origin);
    }

    private boolean usesArms() {
        return options.strategy() == StitchingStrategy.FERMAT || options.strategy() == StitchingStrategy.HYBRID;
    }

    private Join choose(Contour ring, Contour child, Edge edge, List<Cut> cuts, boolean chain) {
        Cut in = cuts.get(0);
        // Figure 5. Move both rerouting points back by one spacing. In a
        // chain the two cuts overlap, leaving one long arc and one short arc.
        // The incoming arm takes the short arc on every other contour.
        if (usesArms() && chain && cutWidth(in) > 1.05 * w && ring.length > 2 * (w + in.span())) {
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
                double span = arcSpan(ring, s, width, Anchor.MIDDLE);
                if (Double.isNaN(span) || !free(ring, cuts, s, span)) continue;
                Join join = candidate(ring, child, s, t, width, span);
                if (join == null) continue;
                double score = switch (options.strategy()) {
                    case FERMAT -> join.cost + (chain ? 0.12 * ring.wrap(in.a.s - (s + span / 2)) : 0);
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
        return endAnchoredJoin(ring, child, edge, cuts, max);
    }

    // A tiny pocket may expose only a vertex. A centered cut would turn
    // around that corner and hide one of the two endpoints.
    private Join endAnchoredJoin(Contour ring, Contour child, Edge edge, List<Cut> cuts, double max) {
        for (double width = max; width >= max / 16; width /= 2) {
            for (var site : edge.sites) {
                double s = edge.a == ring ? site.a() : site.b();
                double t = edge.a == ring ? site.b() : site.a();
                for (Anchor a : List.of(Anchor.START, Anchor.END)) {
                    Cut from = anchoredCut(ring, s, width, a);
                    if (from == null || !free(ring, cuts, from.a.s + from.span() / 2, from.span())) continue;
                    for (Anchor b : List.of(Anchor.START, Anchor.END)) {
                        Cut to = anchoredCut(child, t, width, b);
                        if (to == null) continue;
                        Join join = new Join(from, to, a != b, 0);
                        if (clear(join)) return join;
                    }
                }
            }
        }
        return null;
    }

    private Cut anchoredCut(Contour ring, double s, double width, Anchor anchor) {
        double span = arcSpan(ring, s, width, anchor);
        if (Double.isNaN(span)) return null;
        return anchor == Anchor.START ? new Cut(new End(ring, s), new End(ring, s + span))
                : new Cut(new End(ring, s - span), new End(ring, s));
    }

    /** Use a reciprocal site even on a regular turn, where an unconstrained
     * projection could otherwise jump to an unrelated part of the next contour. */
    private Join staggered(Contour ring, Contour child, Edge edge, Cut in) {
        double width = cutWidth(in);
        double middle = in.a.s + in.span() / 2;
        double bestError = 0.65 * w;
        Join best = null;
        for (var site : edge.sites) {
            double s = edge.a == ring ? site.a() : site.b();
            double t = edge.a == ring ? site.b() : site.a();
            double shift = ring.wrap(middle - s);
            double error = Math.abs(shift - w);
            if (error >= bestError) continue;
            double span = arcSpan(ring, s, width, Anchor.MIDDLE);
            // The staggered cuts must overlap without either containing the other.
            if (Double.isNaN(span) || shift >= (in.span() + span) / 2 - 0.05 * w
                    || shift <= Math.abs(in.span() - span) / 2 + 0.05 * w) continue;
            Join join = candidate(ring, child, s, t, width, span);
            if (join != null && join.cost < 3.2 * w && clear(join)) {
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
        double h = Math.min(0.5 * w, cut.span() / 2);
        Coordinate before = ring.at(cut.a.s - h), after = ring.at(cut.b.s + h);
        Coordinate a = cut.a.point, b = cut.b.point, middle = ring.at(cut.a.s + cut.span() / 2);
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
            if (d < margin || d > ring.length - cut.span() - margin) return false;
        }
        return true;
    }

    private double cutWidth(Cut cut) {
        return options.cutSpacing() == CutSpacing.EUCLIDEAN ? cut.a.point.distance(cut.b.point) : cut.span();
    }

    private double arcSpan(Contour ring, double s, double width, Anchor anchor) {
        return options.cutSpacing() == CutSpacing.EUCLIDEAN ? ring.chordSpan(s, width, anchor) : width;
    }

    private Join candidate(Contour ring, Contour child, double s, double t, double width, double span) {
        double childSpan = arcSpan(child, t, Math.min(width, child.length / 4), Anchor.MIDDLE);
        if (Double.isNaN(childSpan)) return null;
        Cut from = new Cut(ring, s, span);
        Cut to = new Cut(child, t, childSpan);
        double direct = from.a.point.distance(to.a.point) + from.b.point.distance(to.b.point);
        double reversed = from.a.point.distance(to.b.point) + from.b.point.distance(to.a.point);
        // Penalize pinching at corners, even if both bridges are short.
        double pinch = span + to.span() - from.a.point.distance(from.b.point) - to.a.point.distance(to.b.point);
        return new Join(from, to, reversed < direct, Math.min(direct, reversed) + pinch);
    }

    private boolean clear(Join join) {
        // An incoming cut at a fork must leave at least one candidate for
        // each outgoing branch, including small pockets with just one site.
        Contour child = join.to.a.ring;
        if (child.tree.size() > 2) {
            for (Edge edge : child.tree) {
                if (edge.other(child) == join.from.a.ring) continue;
                boolean available = false;
                for (var site : edge.sites) {
                    double s = edge.a == child ? site.a() : site.b();
                    if (child.wrap(s - join.to.a.s) > join.to.span()) {
                        available = true;
                        break;
                    }
                }
                if (!available) return false;
            }
        }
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

    private LineString walk(GeometryFactory factory, Cut start, Coordinate entry, Cut terminal) {
        CoordinateList path = new CoordinateList();
        if (entry != null) path.add(entry, false);
        End e = start.b;
        while (true) {
            if (e != start.b || entry == null || entry.distance(e.point) > w * 1e-8)
                path.add(e.point, false);
            End next = e.arc;
            boolean forward = e.forward;
            // A standalone pocket stops at its fork. Restore the contour arc
            // across the cuts that would normally detour through child pockets.
            if (terminal != null && (e == terminal.a || e == terminal.b)) {
                forward = e == terminal.b;
                next = forward ? terminal.a : terminal.b;
            }
            e.ring.append(path, e.s, next.s, forward);
            path.add(next.point, false);
            if (next == start.a) break;
            e = next.bridge;
        }
        return factory.createLineString(path.toCoordinateArray());
    }

    Result details(GeometryFactory factory, PreparedGeometry domain, List<LineString> raw, List<LineString> paths) {
        List<OffsetContour> contours = new ArrayList<>();
        List<Connection> connections = new ArrayList<>();
        List<List<Integer>> chains = new ArrayList<>();
        List<LineString> spirals = new ArrayList<>();
        List<List<Cut>> children = new ArrayList<>();
        var roots = new ArrayDeque<Cut>();
        for (Contour c : graph.rings) {
            contours.add(new OffsetContour(c.id, c.level, c.inset, c.hole,
                    factory.createLinearRing(CoordinateArrays.copyDeep(c.points))));
            children.add(new ArrayList<>());
            if (incoming[c.id].b.bridge == null) roots.add(incoming[c.id]);
        }
        for (Join join : joins) {
            int parent = join.from.a.ring.id;
            children.get(parent).add(join.to);
            connections.add(new Connection(parent, join.to.a.ring.id,
                    bridge(factory, join.from.a), bridge(factory, join.from.b)));
        }
        while (!roots.isEmpty()) {
            Cut start = roots.removeFirst(), end = start;
            List<Integer> ids = new ArrayList<>();
            while (true) {
                int id = end.a.ring.id;
                ids.add(id);
                List<Cut> next = children.get(id);
                if (next.size() != 1) {
                    roots.addAll(next);
                    break;
                }
                end = next.get(0);
            }
            chains.add(ids);
            spirals.add((LineString) walk(factory, start, null, end).copy());
        }
        List<Pocket> pockets = new ArrayList<>();
        if (spirals.size() == 1 && spirals.get(0).equalsExact(raw.get(0))) {
            // The standalone spiral is already the complete stroke.
            pockets.add(new Pocket(chains.get(0), spirals.get(0), (LineString) paths.get(0).copy()));
        } else {
            smoothPockets(chains, spirals, domain, pockets);
        }
        return new Result(contours, connections, pockets, raw.stream().map(p -> (LineString) p.copy()).toList(), paths);
    }

    private void smoothPockets(List<List<Integer>> chains, List<LineString> spirals,
                               PreparedGeometry domain, List<Pocket> pockets) {
        if (options.smoothingIterations() == 0) {
            for (int i = 0; i < spirals.size(); i++) pockets.add(new Pocket(chains.get(i), spirals.get(i)));
            return;
        }
        // Check each update against both finished pockets and the remaining raw
        // spirals. A tight turn can then backtrack without undoing other pockets.
        Quadtree neighbors = new Quadtree();
        var raw = spirals.stream().map(PreparedGeometryFactory::prepare).toList();
        for (PreparedGeometry p : raw) neighbors.insert(p.getGeometry().getEnvelopeInternal(), p);
        for (int i = 0; i < spirals.size(); i++) {
            LineString line = spirals.get(i);
            neighbors.remove(line.getEnvelopeInternal(), raw.get(i));
            LineString smooth = CurveOptimizer.smooth(line, domain, options, candidate -> {
                for (Object other : neighbors.query(candidate.getEnvelopeInternal()))
                    if (((PreparedGeometry) other).intersects(candidate)) return false;
                return true;
            });
            neighbors.insert(smooth.getEnvelopeInternal(), smooth == line ? raw.get(i) : PreparedGeometryFactory.prepare(smooth));
            pockets.add(smooth == line ? new Pocket(chains.get(i), line) : new Pocket(chains.get(i), line, smooth));
        }
    }

    private static LineString bridge(GeometryFactory factory, End end) {
        return factory.createLineString(new Coordinate[]{end.point.copy(), end.bridge.point.copy()});
    }
}
