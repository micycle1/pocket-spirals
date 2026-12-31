package micycle.fermats;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.function.Predicate;

import org.locationtech.jts.geom.*;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.index.strtree.STRtree;
import org.locationtech.jts.simplify.DouglasPeuckerSimplifier;

import micycle.fermats.ConnectedFermatSpirals.Options;

/** Spacing-preserving fairing, following the least squares formulation in the appendix. */
final class CurveOptimizer {
    private static final double ALPHA = 200;
    private static final double BETA = 1;
    private final double[] original, u;
    private final int n;
    private final List<Contact> contacts = new ArrayList<>();

    // Indices into interleaved x,y arrays. The foot lies a fraction t along edge j.
    private record Contact(int i, int j, double t, double nx, double ny) {}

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
                for (int i = 2; i < n - 2; i++) {
                    x[i] += step * direction[i];
                    r[i] -= step * product[i];
                }
                double next = dot(r, r);
                for (int i = 2; i < n - 2; i++) direction[i] = r[i] + (next / rr) * direction[i];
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
        for (Contact c : contacts) {
            int i = c.i, j = c.j;
            double a = 1 - c.t, b = c.t;
            double dx = x[i] - a*x[j] - b*x[j+2];
            double dy = x[i+1] - a*x[j+1] - b*x[j+3];
            double v = BETA * (dx*c.nx + dy*c.ny - (residual ? 1 : 0));
            double vx = v*c.nx, vy = v*c.ny;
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
        contacts.clear();
        var index = new STRtree();
        double[] length = new double[n];
        for (int j = 0; j < n - 2; j += 2) {
            index.insert(new Envelope(x[j], x[j+2], x[j+1], x[j+3]), j);
            length[j+2] = length[j] + Math.hypot(x[j+2] - x[j], x[j+3] - x[j+1]);
        }

        double[] best = new double[2];
        Contact[] pair = new Contact[2];
        for (int i = 2; i < n - 2; i += 2) {
            Arrays.fill(best, 1.55 * 1.55);
            Arrays.fill(pair, null);
            double tx = x[i+2] - x[i-2], ty = x[i+3] - x[i-1];
            Envelope box = new Envelope(x[i], x[i], x[i+1], x[i+1]);
            box.expandBy(1.55);
            for (Object item : index.query(box)) {
                int j = (int) item;
                double ex = x[j+2] - x[j], ey = x[j+3] - x[j+1];
                double dx = x[i] - x[j], dy = x[i+1] - x[j+1];
                double t = (dx*ex + dy*ey) / (ex*ex + ey*ey);
                t = Math.max(0, Math.min(1, t));
                double along = length[j] + t * (length[j+2] - length[j]);
                if (Math.abs(length[i] - along) < 1.8) continue;
                dx -= t*ex;
                dy -= t*ey;
                double d2 = dx*dx + dy*dy;
                int side = tx*dy - ty*dx > 0 ? 0 : 1;
                if (d2 < best[side] && d2 > 1e-16) {
                    best[side] = d2;
                    double d = Math.sqrt(d2);
                    pair[side] = new Contact(i, j, t, dx/d, dy/d);
                }
            }
            for (Contact c : pair) if (c != null) contacts.add(c);
        }
    }
}
