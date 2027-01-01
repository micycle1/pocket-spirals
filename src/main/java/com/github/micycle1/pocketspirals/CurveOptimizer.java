package com.github.micycle1.pocketspirals;

import java.util.function.Predicate;

import org.locationtech.jts.geom.*;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.simplify.DouglasPeuckerSimplifier;

import com.github.micycle1.pocketspirals.PocketSpirals.Options;

/** Spacing-preserving fairing, following the least squares formulation in the appendix. */
final class CurveOptimizer {
    private static final double ALPHA = 200;
    private static final double BETA = 1;
    private static final double RADIUS = 1.55;
    private final double[] original, u;
    private final int n;
    private final ProximityGrid grid;
    private final double[] length;
    private double maxStartDistance2;
    // Parallel arrays in solver traversal order, reused on every pass.
    private final int[] sample, edge;
    private final double[] fraction, normalX, normalY;
    private int contactCount;

    // A foot lies a fraction t along edge j. Keep the best projection on
    // each side in scratch space until the entire neighborhood is checked.
    private static final class Foot {
        int j;
        double t, dx, dy, distance2;

        void consider(int j, double t, double dx, double dy, ProximityGrid grid) {
            double d2 = dx*dx + dy*dy;
            if (!(d2 <= distance2 && d2 > 1e-16 && d2 < RADIUS * RADIUS)) return;
            if (d2 == distance2 && !grid.precedes(j / 2, this.j / 2)) return;
            distance2 = d2;
            this.j = j;
            this.t = t;
            this.dx = dx;
            this.dy = dy;
        }
    }

    private void addContact(int i, Foot foot) {
        if (foot.distance2 >= RADIUS * RADIUS) return;
        int k = contactCount++;
        sample[k] = i;
        edge[k] = foot.j;
        fraction[k] = foot.t;
        double d = Math.sqrt(foot.distance2);
        normalX[k] = foot.dx/d;
        normalY[k] = foot.dy/d;
    }

    static LineString smooth(LineString raw, PreparedGeometry domain, Options options) {
        return smooth(raw, domain, options, path -> true);
    }

    static LineString smooth(LineString raw, PreparedGeometry domain, Options options, Predicate<LineString> clear) {
        double w = options.spacing();
        LineString simplified = (LineString) DouglasPeuckerSimplifier.simplify(raw, 0.018 * w);
        if (!simplified.isSimple() || !domain.covers(simplified)) simplified = raw;
        CoordinateList samples = new CoordinateList();
        samples.add(simplified.getCoordinateN(0), false);
        for (int i = 1; i < simplified.getNumPoints(); i++) {
            var segment = new LineSegment(simplified.getCoordinateN(i - 1), simplified.getCoordinateN(i));
            int count = (int) Math.ceil(segment.getLength() / (0.5 * w));
            for (int j = 1; j < count; j++) samples.add(segment.pointAlong((double) j / count), false);
            samples.add(segment.p1, false);
        }

        var optimizer = new CurveOptimizer(samples, w);
        double[] x = optimizer.solve(options.smoothingIterations());
        // Backtrack if smoothing would cut across a notch, hole or another turn.
        for (double scale = 1; scale >= 1.0 / 32; scale /= 2) {
            Coordinate[] p = new Coordinate[samples.size()];
            for (int i = 0; i < p.length; i++) {
                Coordinate q = samples.get(i);
                p[i] = new Coordinate(q.x + w * scale * (x[2*i] - optimizer.original[2*i]),
                        q.y + w * scale * (x[2*i+1] - optimizer.original[2*i+1]));
            }
            LineString path = raw.getFactory().createLineString(p);
            if (path.isSimple() && domain.covers(path) && clear.test(path)) return path;
        }
        return raw;
    }

    private CurveOptimizer(CoordinateList p, double w) {
        // Normalize so that desired spacing is 1 independently of drawing units.
        n = 2 * p.size();
        original = new double[n];
        u = new double[n];
        length = new double[n];
        grid = new ProximityGrid(p.size() - 1);
        // At most two contacts per interior sample.
        sample = new int[n];
        edge = new int[n];
        fraction = new double[n];
        normalX = new double[n];
        normalY = new double[n];
        for (int i = 0; i < p.size(); i++) {
            original[2*i] = (p.get(i).x - p.get(0).x) / w;
            original[2*i+1] = (p.get(i).y - p.get(0).y) / w;
            if (i > 0 && i + 1 < p.size()) {
                double a = p.get(i).distance(p.get(i - 1));
                double b = p.get(i).distance(p.get(i + 1));
                u[2*i] = u[2*i+1] = a / (a + b);
            }
        }
    }

    private double[] solve(int iterations) {
        double[] x = original.clone();
        double[] r = new double[n], direction = new double[n], product = new double[n];
        for (int pass = 0; pass < iterations; pass++) {
            findContacts(x);
            normalProduct(x, r, true);
            for (int i = 0; i < n; i++) direction[i] = r[i] = -r[i];
            double rr = dot(r, r);
            double threshold = Math.max(1e-16, rr * 1e-10);
            if (rr < threshold) break;

            // Conjugate gradients on J^T J, with the endpoints held fixed.
            for (int k = 0; k < 80 && rr > threshold; k++) {
                normalProduct(direction, product, false);
                double step = rr / dot(direction, product);
                double next = 0;
                for (int i = 2; i < n - 2; i++) {
                    x[i] += step * direction[i];
                    r[i] -= step * product[i];
                    next += r[i] * r[i];
                }
                if (next <= threshold) break;
                double ratio = next / rr;
                for (int i = 2; i < n - 2; i++) direction[i] = r[i] + ratio * direction[i];
                rr = next;
            }
        }
        return x;
    }

    private static double dot(double[] x, double[] y) {
        double sum = 0;
        for (int i = 0; i < x.length; i++) sum += x[i] * y[i];
        return sum;
    }

    /** Apply J^T J to a direction, or J^T times the residual at the current iterate. */
    private void normalProduct(double[] x, double[] out, boolean residual) {
        for (int i = 0; i < n; i++) out[i] = residual ? x[i] - original[i] : x[i];
        for (int i = 2; i < n - 2; i++) {
            double a = 1 - u[i], b = u[i];
            double v = ALPHA * (a * x[i-2] - x[i] + b * x[i+2]);
            out[i-2] += a * v;
            out[i] -= v;
            out[i+2] += b * v;
        }
        for (int k = 0; k < contactCount; k++) {
            int i = sample[k], j = edge[k];
            double a = 1 - fraction[k], b = fraction[k];
            double dx = x[i] - a*x[j] - b*x[j+2];
            double dy = x[i+1] - a*x[j+1] - b*x[j+3];
            double v = BETA * (dx*normalX[k] + dy*normalY[k] - (residual ? 1 : 0));
            double vx = v*normalX[k], vy = v*normalY[k];
            out[i] += vx;
            out[i+1] += vy;
            out[j] -= a*vx;
            out[j+1] -= a*vy;
            out[j+2] -= b*vx;
            out[j+3] -= b*vy;
        }
        out[0] = out[1] = out[n-2] = out[n-1] = 0;
    }

    /** Approximate adjacent turns by the closest nonlocal footpoint on each side. */
    private void findContacts(double[] x) {
        contactCount = 0;
        double extent = 0, longest = 0;
        for (int j = 0; j < n - 2; j += 2) {
            double dx = x[j+2] - x[j], dy = x[j+3] - x[j+1];
            extent = Math.max(extent, Math.max(Math.abs(dx), Math.abs(dy)));
            double len = Math.sqrt(dx * dx + dy * dy);
            longest = Math.max(longest, len);
            length[j+2] = length[j] + len;
        }
        maxStartDistance2 = (RADIUS + longest) * (RADIUS + longest);
        // Index each edge once. Even if smoothing lengthens an edge, its
        // midpoint is at most half the maximum extent away on either axis.
        grid.reset(RADIUS + extent / 2, k -> new Envelope(x[2*k], x[2*k+2], x[2*k+1], x[2*k+3]));
        for (int j = 0; j < n - 2; j += 2)
            grid.insert(j / 2, (x[j] + x[j+2]) / 2, (x[j+1] + x[j+3]) / 2);

        Foot left = new Foot(), right = new Foot();
        for (int i = 2; i < n - 2; i += 2) {
            left.distance2 = right.distance2 = RADIUS * RADIUS;
            double tx = x[i+2] - x[i-2], ty = x[i+3] - x[i-1];
            int cx = grid.cell(x[i]), cy = grid.cell(x[i+1]);
            for (int dx = -1; dx <= 1; dx++) {
                for (int dy = -1; dy <= 1; dy++) {
                    for (int k = grid.first(cx + dx, cy + dy); k >= 0; k = grid.next(k))
                        project(x, i, 2*k, tx, ty, left, right);
                }
            }
            addContact(i, left);
            addContact(i, right);
        }
    }

    private void project(double[] x, int i, int j, double tx, double ty, Foot left, Foot right) {
        double dx = x[i] - x[j], dy = x[i+1] - x[j+1];
        if (dx*dx + dy*dy > maxStartDistance2) return;
        double ex = x[j+2] - x[j], ey = x[j+3] - x[j+1];
        double t = (dx*ex + dy*ey) / (ex*ex + ey*ey);
        t = Math.max(0, Math.min(1, t));
        double along = length[j] + t * (length[j+2] - length[j]);
        if (Math.abs(length[i] - along) < 1.8) return;
        dx -= t*ex;
        dy -= t*ey;
        Foot side = tx*dy - ty*dx > 0 ? left : right;
        side.consider(j, t, dx, dy, grid);
    }
}
