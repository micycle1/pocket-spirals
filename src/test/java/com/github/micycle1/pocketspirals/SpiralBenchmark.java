package com.github.micycle1.pocketspirals;

import java.util.Arrays;
import java.util.Locale;

import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.Polygon;

import com.github.micycle1.pocketspirals.PocketSpirals.Options;

/** Manual end-to-end benchmark. Run on a quiet machine, outside the test suite. */
public final class SpiralBenchmark {
    private record Drawing(String name, Polygon polygon, Options options, boolean detailed) {
        LineString draw() {
            return detailed ? PocketSpirals.generateDetailed(polygon, options).paths().get(0)
                    : PocketSpirals.generate(polygon, options);
        }
    }

    public static void main(String[] args) {
        Polygon disk = Gallery.disk(0, 0, 96);
        Polygon holes = Gallery.perforated();
        Drawing[] drawings = {
                new Drawing("Disk, raw", disk, new Options(2, 0.125, 0), false),
                new Drawing("Disk", disk, new Options(2), false),
                new Drawing("Lobes", Gallery.lobes(), new Options(4), false),
                new Drawing("Holes", holes, new Options(3), false),
                new Drawing("Holes, detailed", holes, new Options(3), true)
        };
        int runs = 9;
        long[][] times = new long[drawings.length][runs];
        int[] points = new int[drawings.length];
        for (int round = -5; round < runs; round++) {
            for (int i = 0; i < drawings.length; i++) {
                long start = System.nanoTime();
                LineString path = drawings[i].draw();
                long elapsed = System.nanoTime() - start;
                points[i] = path.getNumPoints();
                if (round >= 0) times[i][round] = elapsed;
            }
        }
        for (int i = 0; i < drawings.length; i++) {
            Arrays.sort(times[i]);
            System.out.printf(Locale.ROOT, "%-18s %6d vertices   %7.2f ms median%n",
                    drawings[i].name, points[i], times[i][runs / 2] / 1e6);
        }
    }
}
