package com.github.micycle1.pocketspirals;

import static org.junit.jupiter.api.Assertions.*;

import java.util.BitSet;
import java.util.Random;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;

class ProximityGridTest {
    @Test
    void neighborhoodsIncludeAllPointsInRangeAcrossCellBoundaries() {
        var random = new Random(123);
        var points = new Coordinate[256];
        var grid = new ProximityGrid(points.length);
        for (double origin : new double[]{0, Integer.MAX_VALUE, -1e12}) {
            double[] x = new double[points.length], y = new double[points.length];
            for (int i = 0; i < points.length; i++) {
                // Include exact unit distances and points on grid lines.
                var p = i < 16 ? new Coordinate(origin + i - 8, origin)
                        : new Coordinate(origin + 16 * random.nextDouble() - 8, origin + 16 * random.nextDouble() - 8);
                points[i] = p;
                x[i] = p.x;
                y[i] = p.y;
            }
            grid.build(1, x, y);
            for (Coordinate p : points) {
                BitSet found = new BitSet();
                for (int dx = -1; dx <= 1; dx++) {
                    for (int dy = -1; dy <= 1; dy++) {
                        int bucket = grid.bucket(grid.cell(p.x) + dx, grid.cell(p.y) + dy);
                        int previous = -1;
                        for (int slot = grid.start(bucket); slot < grid.end(bucket); slot++) {
                            int j = grid.items[slot];
                            assertTrue(j > previous);
                            assertEquals(points[j].x, grid.x[slot]);
                            assertEquals(points[j].y, grid.y[slot]);
                            found.set(j);
                            previous = j;
                        }
                    }
                }
                for (int j = 0; j < points.length; j++)
                    if (p.distance(points[j]) <= 1) assertTrue(found.get(j));
            }
        }
    }
}
