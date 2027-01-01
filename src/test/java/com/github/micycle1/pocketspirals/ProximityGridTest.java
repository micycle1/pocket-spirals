package com.github.micycle1.pocketspirals;

import static org.junit.jupiter.api.Assertions.*;

import java.util.BitSet;
import java.util.Random;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;

class ProximityGridTest {
    @Test
    void neighborhoodsIncludeAllPointsInRangeAcrossCellBoundaries() {
        var random = new Random(123);
        var points = new Coordinate[256];
        var grid = new ProximityGrid(points.length);
        for (double origin : new double[]{0, Integer.MAX_VALUE, -1e12}) {
            grid.reset(1, i -> new Envelope(points[i]));
            for (int i = 0; i < points.length; i++) {
                // Include exact unit distances and points on grid lines.
                var p = i < 16 ? new Coordinate(origin + i - 8, origin)
                        : new Coordinate(origin + 16 * random.nextDouble() - 8, origin + 16 * random.nextDouble() - 8);
                points[i] = p;
                grid.insert(i, p.x, p.y);
            }
            for (Coordinate p : points) {
                BitSet found = new BitSet();
                for (int dx = -1; dx <= 1; dx++) {
                    for (int dy = -1; dy <= 1; dy++) {
                        int head = grid.first(grid.cell(p.x) + dx, grid.cell(p.y) + dy);
                        for (int j = head; j >= 0; j = grid.next(j)) found.set(j);
                    }
                }
                for (int j = 0; j < points.length; j++)
                    if (p.distance(points[j]) <= 1) assertTrue(found.get(j));
            }
        }
    }

    @Test
    void tieOrderFollowsGeometryAfterReset() {
        var grid = new ProximityGrid(2);
        grid.reset(2, i -> new Envelope(0, 0, i, i));
        assertTrue(grid.precedes(0, 1));
        grid.reset(2, i -> new Envelope(0, 0, -i, -i));
        assertTrue(grid.precedes(1, 0));
        assertFalse(grid.precedes(0, 1));
    }
}
