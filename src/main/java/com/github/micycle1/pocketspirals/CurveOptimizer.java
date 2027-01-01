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
    // Ignore feet closer than this along the path.
    private static final double LOCAL = 1.8;
    // Relative error reduction per pass, in the preconditioned residual norm.
    private static final double TOLERANCE = 1e-5;
    private static final int MAX_STEPS = 80;
    private final double[] original, u;
    private final int n;
    private final ProximityGrid grid;
    private final double[] length;
    private final double[] middleX, middleY;
    // Parallel arrays in solver traversal order, reused on every pass.
    private final int[] sample, edge;
    private final double[] fraction, normalX, normalY;
    private int contactCount;
    // Factors of the constant part of J^T J, one entry per sample.
    private final double[] lower1, lower2, pivot;

    // A foot lies a fraction t along edge j. Keep the best projection on
    // each side in scratch space until the entire neighborhood is checked.
    private static final class Foot {
        int j;
        double t, dx, dy, distance2;

        boolean consider(int j, double t, double dx, double dy) {
            double d2 = dx*dx + dy*dy;
            if (!(d2 <= distance2 && d2 > 1e-16 && d2 < RADIUS * RADIUS)) return false;
            if (d2 == distance2 && j > this.j) return false; // independent of search order
            distance2 = d2;
            this.j = j;
            this.t = t;
            this.dx = dx;
            this.dy = dy;
            return true;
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
        middleX = new double[p.size() - 1];
        middleY = new double[p.size() - 1];
        // At most two contacts per interior sample.
        sample = new int[n];
        edge = new int[n];
        fraction = new double[n];
        normalX = new double[n];
        normalY = new double[n];
        lower1 = new double[n / 2 + 1];
        lower2 = new double[n / 2 + 1];
        pivot = new double[n / 2 + 1];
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
        double[] r = new double[n], z = new double[n], direction = new double[n];
        double[] banded = new double[n], product = new double[n];
        if (iterations > 0) factorize();
        for (int pass = 0; pass < iterations; pass++) {
            findContacts(x);
            negativeGradient(x, r);
            precondition(r, z);
            double rz = dot(r, z);
            if (rz < 1e-16) break;
            double threshold = Math.max(1e-16, rz * TOLERANCE * TOLERANCE);
            System.arraycopy(z, 0, direction, 0, n);
            System.arraycopy(r, 0, banded, 0, n);

            // Conjugate gradients on J^T J, with the endpoints held fixed. Since
            // M z = r, the recurrence for the direction d also yields M d. Only
            // the contact terms need an explicit product.
            for (int k = 0; k < MAX_STEPS; k++) {
                System.arraycopy(banded, 0, product, 0, n);
                addContactProduct(direction, product);
                double step = rz / dot(direction, product);
                for (int i = 2; i < n - 2; i++) {
                    x[i] += step * direction[i];
                    r[i] -= step * product[i];
                }
                precondition(r, z);
                double next = dot(r, z);
                if (next <= threshold) break;
                double ratio = next / rz;
                for (int i = 2; i < n - 2; i++) {
                    direction[i] = z[i] + ratio * direction[i];
                    banded[i] = r[i] + ratio * banded[i];
                }
                rz = next;
            }
        }
        return x;
    }

    private double dot(double[] x, double[] y) {
        double sum = 0;
        for (int i = 2; i < n - 2; i++) sum += x[i] * y[i];
        return sum;
    }

    /**
     * Factor the displacement and smoothness terms M as L D L^T. They are the
     * same pentadiagonal matrix for X and Y and stay constant between passes.
     */
    private void factorize() {
        int last = n / 2 - 2;
        for (int i = 1; i <= last; i++) {
            // Row i of the smoothness operator is (1 - u, -1, u).
            double b = i > 1 ? u[2*i-2] : 0, a = i < last ? 1 - u[2*i+2] : 0;
            double diagonal = 1 + ALPHA * (1 + a*a + b*b);
            double first = i > 1 ? -ALPHA * (1 - u[2*i] + u[2*i-2]) : 0;
            double second = i > 2 ? ALPHA * (1 - u[2*i-2]) * u[2*i-2] : 0;
            if (i > 2) {
                lower2[i] = second * pivot[i-2];
                first -= second * lower1[i-1];
                diagonal -= second * lower2[i];
            }
            if (i > 1) {
                lower1[i] = first * pivot[i-1];
                diagonal -= first * lower1[i];
            }
            pivot[i] = 1 / diagonal;
        }
    }

    /** Solve M z = r for both coordinates, leaving the endpoints at zero. */
    private void precondition(double[] r, double[] z) {
        int last = n / 2 - 2;
        double x1 = 0, y1 = 0, x2 = 0, y2 = 0;
        for (int i = 1; i <= last; i++) {
            double x = r[2*i] - lower1[i] * x1 - lower2[i] * x2;
            double y = r[2*i+1] - lower1[i] * y1 - lower2[i] * y2;
            z[2*i] = x * pivot[i];
            z[2*i+1] = y * pivot[i];
            x2 = x1;
            y2 = y1;
            x1 = x;
            y1 = y;
        }
        x1 = y1 = x2 = y2 = 0;
        for (int i = last; i > 0; i--) {
            double x = z[2*i] - lower1[i+1] * x1 - lower2[i+2] * x2;
            double y = z[2*i+1] - lower1[i+1] * y1 - lower2[i+2] * y2;
            z[2*i] = x;
            z[2*i+1] = y;
            x2 = x1;
            y2 = y1;
            x1 = x;
            y1 = y;
        }
    }

    /** J^T times the negated residual at the current iterate. */
    private void negativeGradient(double[] x, double[] out) {
        for (int i = 0; i < n; i++) out[i] = original[i] - x[i];
        for (int i = 2; i < n - 2; i++) {
            double a = 1 - u[i], b = u[i];
            double v = ALPHA * (a * x[i-2] - x[i] + b * x[i+2]);
            out[i-2] -= a * v;
            out[i] += v;
            out[i+2] -= b * v;
        }
        for (int k = 0; k < contactCount; k++) addContact(out, k, 1 - separation(x, k));
        out[0] = out[1] = out[n-2] = out[n-1] = 0;
    }

    private void addContactProduct(double[] x, double[] out) {
        for (int k = 0; k < contactCount; k++) addContact(out, k, separation(x, k));
        out[0] = out[1] = out[n-2] = out[n-1] = 0;
    }

    /** Distance from a sample to its foot along the contact normal. */
    private double separation(double[] x, int k) {
        int i = sample[k], j = edge[k];
        double a = 1 - fraction[k], b = fraction[k];
        double dx = x[i] - a*x[j] - b*x[j+2];
        double dy = x[i+1] - a*x[j+1] - b*x[j+3];
        return dx*normalX[k] + dy*normalY[k];
    }

    private void addContact(double[] out, int k, double value) {
        int i = sample[k], j = edge[k];
        double a = 1 - fraction[k], b = fraction[k];
        double vx = BETA * value * normalX[k], vy = BETA * value * normalY[k];
        out[i] += vx;
        out[i+1] += vy;
        out[j] -= a*vx;
        out[j+1] -= a*vy;
        out[j+2] -= b*vx;
        out[j+3] -= b*vy;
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
        // Index each edge once. Even if smoothing lengthens an edge, its
        // midpoint is at most half the maximum extent away on either axis.
        for (int k = 0; k < middleX.length; k++) {
            middleX[k] = (x[2*k] + x[2*k+2]) / 2;
            middleY[k] = (x[2*k+1] + x[2*k+3]) / 2;
        }
        grid.build(RADIUS + extent / 2, middleX, middleY);
        double reach = longest / 2;

        Foot left = new Foot(), right = new Foot();
        for (int i = 2; i < n - 2; i += 2) {
            left.distance2 = right.distance2 = RADIUS * RADIUS;
            double px = x[i], py = x[i+1];
            double tx = x[i+2] - x[i-2], ty = x[i+3] - x[i-1];
            // The feet of the previous sample are usually close to the new ones.
            // Trying them first rules out most other edges by their midpoints.
            int j = left.j, k = right.j;
            project(x, i, j, tx, ty, left, right);
            project(x, i, k, tx, ty, left, right);
            double limit2 = limit2(left, right, reach);
            int cx = grid.cell(px), cy = grid.cell(py);
            for (int gx = cx - 1; gx <= cx + 1; gx++) {
                for (int gy = cy - 1; gy <= cy + 1; gy++) {
                    int bucket = grid.bucket(gx, gy);
                    for (int slot = grid.start(bucket), end = grid.end(bucket); slot < end; slot++) {
                        double dx = px - grid.x[slot], dy = py - grid.y[slot];
                        if (dx*dx + dy*dy <= limit2 && project(x, i, 2 * grid.items[slot], tx, ty, left, right))
                            limit2 = limit2(left, right, reach);
                    }
                }
            }
            addContact(i, left);
            addContact(i, right);
        }
    }

    /** Squared midpoint distance beyond which an edge cannot improve either
     * foot, with a margin so that rounding never discards an exact tie. */
    private static double limit2(Foot left, Foot right, double reach) {
        double limit = Math.sqrt(Math.max(left.distance2, right.distance2)) + reach;
        return limit * limit * (1 + 1e-12);
    }

    /** Project sample i onto edge j. Returns whether this changes a foot. */
    private boolean project(double[] x, int i, int j, double tx, double ty, Foot left, Foot right) {
        // Skip edges that lie entirely within the local stretch of the path.
        if (length[i] - length[j] < LOCAL && length[j+2] - length[i] < LOCAL) return false;
        double dx = x[i] - x[j], dy = x[i+1] - x[j+1];
        double ex = x[j+2] - x[j], ey = x[j+3] - x[j+1];
        double t = (dx*ex + dy*ey) / (ex*ex + ey*ey);
        t = Math.max(0, Math.min(1, t));
        double along = length[j] + t * (length[j+2] - length[j]);
        if (Math.abs(length[i] - along) < LOCAL) return false;
        dx -= t*ex;
        dy -= t*ey;
        Foot side = tx*dy - ty*dx > 0 ? left : right;
        return side.consider(j, t, dx, dy);
    }
}
