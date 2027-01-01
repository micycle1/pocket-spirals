package com.github.micycle1.pocketspirals;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.locationtech.jts.algorithm.Orientation;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.CoordinateArrays;
import org.locationtech.jts.geom.CoordinateList;
import org.locationtech.jts.geom.LineSegment;
import org.locationtech.jts.geom.LineString;

/** Cyclic arc length parametrization. Distances increase in the normalized ring direction. */
final class Contour {
    final int id;
    final int level;
    final double inset;
    final boolean hole;
    final Coordinate[] points;
    final double[] distance;
    final double length;
    final List<ContourGraph.Edge> tree = new ArrayList<>();

    Contour(int id, int level, double inset, boolean hole, LineString ring) {
        this.id = id;
        this.level = level;
        this.inset = inset;
        this.hole = hole;
        points = CoordinateArrays.removeRepeatedPoints(ring.getCoordinates());
        distance = new double[points.length];
        for (int i = 1; i < points.length; i++)
            distance[i] = distance[i - 1] + points[i - 1].distance(points[i]);
        length = distance[points.length - 1];
    }

    double wrap(double s) {
        double r = s % length;
        return r < 0 ? r + length : r;
    }

    private int segment(double s) {
        int i = Arrays.binarySearch(distance, s);
        return i < 0 ? -i - 2 : Math.min(i, points.length - 2);
    }

    Coordinate at(double s) {
        s = wrap(s);
        int i = segment(s);
        Coordinate a = points[i], b = points[i + 1];
        if (s == distance[i]) return a.copy();
        Coordinate p = new LineSegment(a, b).pointAlong((s - distance[i]) / (distance[i + 1] - distance[i]));
        // A split on a slanted boundary can round to the exterior. Normalized
        // shells and holes both keep the polygon on the right of the segment.
        if (inset == 0 && Orientation.index(a, b, p) > 0) {
            double dx = b.x - a.x, dy = b.y - a.y;
            double scale = Math.max(Math.max(Math.abs(p.x), Math.abs(p.y)), Math.sqrt(dx * dx + dy * dy));
            if (Math.abs(dx) > Math.abs(dy)) p.y -= Math.copySign(2 * Math.ulp(scale), dx);
            else p.x += Math.copySign(2 * Math.ulp(scale), dy);
        }
        return p;
    }

    enum Anchor { START, MIDDLE, END }

    /**
     * First local arc span whose endpoints are the requested XY distance apart.
     * Both endpoints move away from a middle anchor. An end anchor stays
     * fixed while the other end moves. Stop at half a turn.
     */
    double chordSpan(double anchor, double width, Anchor position) {
        anchor = wrap(anchor);
        double limit = length / 2;
        if (width > limit) return Double.NaN;
        if (chord(anchor, width, position) >= width * (1 - 1e-12)) return width;

        // Between vertex events the endpoint difference is linear in arc span.
        // Its norm is convex, so an interval with both ends inside the target
        // circle cannot hide a crossing, even on a highly concave contour.
        int n = points.length - 1;
        int left = segment(anchor), right = (left + 1) % n;
        boolean moveBack = position != Anchor.START, moveAhead = position != Anchor.END;
        double rate = position == Anchor.MIDDLE ? 0.5 : 1;
        Coordinate fixed = at(anchor);
        double lo = width;
        for (int event = 0; event <= n && lo < limit; event++) {
            double toLeft = wrap(anchor - distance[left]), toRight = wrap(distance[right] - anchor);
            double back = moveBack ? toLeft / rate : Double.POSITIVE_INFINITY;
            double ahead = moveAhead ? toRight / rate : Double.POSITIVE_INFINITY;
            double hi = Math.min(limit, Math.min(back, ahead));
            int i = left, j = right;
            if (back <= ahead) left = (left + n - 1) % n;
            if (ahead <= back) right = (right + 1) % n;
            if (hi <= lo) continue;

            // Chord at the end of the interval and its change per unit of span.
            double dx, dy, vx = 0, vy = 0;
            if (moveAhead) {
                int k = j == 0 ? n : j;
                Coordinate p = points[k - 1], q = points[k];
                double segment = distance[k] - distance[k - 1];
                double ux = (q.x - p.x) / segment, uy = (q.y - p.y) / segment;
                double rest = toRight - hi * rate;
                dx = q.x - rest * ux;
                dy = q.y - rest * uy;
                vx = ux * rate;
                vy = uy * rate;
            } else {
                dx = fixed.x;
                dy = fixed.y;
            }
            if (moveBack) {
                Coordinate p = points[i], q = points[i + 1];
                double segment = distance[i + 1] - distance[i];
                double ux = (q.x - p.x) / segment, uy = (q.y - p.y) / segment;
                double rest = toLeft - hi * rate;
                dx -= p.x + rest * ux;
                dy -= p.y + rest * uy;
                vx += ux * rate;
                vy += uy * rate;
            } else {
                dx -= fixed.x;
                dy -= fixed.y;
            }
            double excess = dx * dx + dy * dy - width * width;
            if (excess >= 0) {
                // Step back to the nearest root of |d - t v|^2 = width^2. The
                // interval starts inside the circle, so the chord is growing here.
                double a = vx * vx + vy * vy, b = dx * vx + dy * vy;
                double root = Math.sqrt(Math.max(0, b * b - a * excess));
                double t = excess == 0 ? 0 : excess / (b + root);
                return Math.max(lo, hi - t);
            }
            lo = hi;
        }
        return Double.NaN;
    }

    private double chord(double anchor, double span, Anchor position) {
        return switch (position) {
            case START -> at(anchor).distance(at(anchor + span));
            case MIDDLE -> at(anchor - span / 2).distance(at(anchor + span / 2));
            case END -> at(anchor - span).distance(at(anchor));
        };
    }

    /** Append vertices strictly between the endpoints of an oriented subarc. */
    void append(CoordinateList out, double from, double to, boolean forward) {
        int n = points.length - 1;
        double span = wrap(forward ? to - from : from - to);
        int i = segment(from);
        if (forward) i = (i + 1) % n;
        for (int k = 0; k < n; k++) {
            double d = wrap(forward ? distance[i] - from : from - distance[i]);
            if (d >= span) break;
            if (d > 0) out.add(points[i], false);
            i = (i + (forward ? 1 : n - 1)) % n;
        }
    }
}
