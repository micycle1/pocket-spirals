package com.github.micycle1.pocketspirals;

import static org.junit.jupiter.api.Assertions.*;

import java.util.Random;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Polygon;

import com.github.micycle1.pocketspirals.Contour.Anchor;

class ContourTest {
    private static double chord(Contour c, double s, double span, Anchor anchor) {
        double from = s - (anchor == Anchor.START ? 0 : anchor == Anchor.MIDDLE ? span / 2 : span);
        return c.at(from).distance(c.at(from + span));
    }

    @Test
    void chordSpanIsTheFirstArcReachingTheWidth() {
        var random = new Random(41);
        Polygon[] shapes = {Gallery.perforated(), Gallery.lobes(), Gallery.disk(900, -400, 30)};
        int bent = 0;
        for (Polygon shape : shapes) {
            var ring = new Contour(0, 0, 1, false, ((Polygon) shape.norm()).getExteriorRing());
            for (int k = 0; k < 300; k++) {
                // Include anchors exactly on vertices.
                double s = k % 3 == 0 ? ring.distance[random.nextInt(ring.distance.length)] : random.nextDouble() * ring.length;
                double width = (0.01 + 0.3 * random.nextDouble()) * ring.length;
                for (Anchor anchor : Anchor.values()) {
                    double span = ring.chordSpan(s, width, anchor);
                    double end = Double.isNaN(span) ? ring.length / 2 : span;
                    for (int i = 0; i < 50; i++) {
                        double shorter = width + (end - width) * i / 50;
                        if (shorter < end) assertTrue(chord(ring, s, shorter, anchor) < width + 1e-9);
                    }
                    if (Double.isNaN(span)) continue;
                    assertEquals(width, chord(ring, s, span, anchor), 1e-9);
                    if (span > width * (1 + 1e-9)) bent++;
                }
            }
        }
        assertTrue(bent > 500);
    }
}
