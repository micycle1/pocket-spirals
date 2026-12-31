package micycle.fermats;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.CoordinateList;
import org.locationtech.jts.geom.LineSegment;
import org.locationtech.jts.geom.LineString;

/** Cyclic arc length parametrization. Distances increase in the normalized ring direction. */
final class Contour {
    final int id;
    final int level;
    final Coordinate[] points;
    final double[] distance;
    final double length;
    final List<ContourGraph.Edge> tree = new ArrayList<>();

    Contour(int id, int level, LineString ring) {
        this.id = id;
        this.level = level;
        points = ring.getCoordinates();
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
        return new LineSegment(points[i], points[i + 1])
                .pointAlong((s - distance[i]) / (distance[i + 1] - distance[i]));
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
