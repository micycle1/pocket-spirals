package com.github.micycle1.pocketspirals;

import static com.github.micycle1.pocketspirals.PocketSpirals.*;
import static com.github.micycle1.pocketspirals.PocketSpirals.StitchingStrategy.*;
import static org.junit.jupiter.api.Assertions.*;

import java.util.Random;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.io.WKTReader;

class PocketSpiralsTest {
    private static final GeometryFactory GF = new GeometryFactory(new PrecisionModel(), 3857);

    private static Polygon rectangle(double x, double y, double width, double height) {
        return (Polygon) GF.toGeometry(new Envelope(x, x + width, y, y + height));
    }

    private static void assertStroke(Polygon domain, LineString path) {
        assertFalse(path.isEmpty());
        assertFalse(path.isClosed());
        assertTrue(path.isSimple());
        assertTrue(domain.covers(path));
        assertSame(domain.getFactory(), path.getFactory());
        for (int i = 1; i < path.getNumPoints(); i++) {
            assertTrue(path.getCoordinateN(i).distance(path.getCoordinateN(i - 1)) > 0);
        }
    }

    @Test
    void inwardAndOutwardArmsInterleave() {
        Polygon disk = Gallery.disk(0, 0, 100);
        LineString path = generate(disk, new Options(5, 0.125, 0));
        assertStroke(disk, path);
        // Cut across the turns well away from the seam. A regular one-way spiral
        // or independent loops would fail this ordered crossing test.
        LineString ray = GF.createLineString(new Coordinate[]{new Coordinate(0, 0), new Coordinate(0, 110)});
        int count = 0;
        for (int i = 1; i < path.getNumPoints(); i++) {
            Coordinate a = path.getCoordinateN(i - 1), b = path.getCoordinateN(i);
            if ((a.x > 0) == (b.x > 0)) continue;
            double y = a.y + (b.y - a.y) * (-a.x / (b.x - a.x));
            if (y <= 0) continue;
            int level = count < 10 ? 2 * count : 39 - 2 * count;
            assertEquals(97.5 - level * 5, y, 0.15);
            assertEquals(count < 10, a.x < b.x);
            count++;
        }
        assertEquals(20, count);
        assertEquals(count, path.intersection(ray).getNumPoints());
        assertEquals(disk.getArea() / 5, path.getLength(), 50);
        assertTrue(path.getStartPoint().distance(path.getEndPoint()) < 10);
    }

    @Test
    void hybridKeepsArmsAndChangesBranchJoins() {
        Options defaults = new Options(5, 0.125, 0);
        assertEquals(HYBRID, defaults.strategy());
        assertEquals(HYBRID, new Options(5).strategy());
        Polygon disk = Gallery.disk(0, 0, 100);
        assertTrue(generate(disk, defaults).equalsExact(generate(disk, defaults.withStrategy(FERMAT))));

        Polygon shape = Gallery.perforated();
        var hybrid = generate(shape, defaults);
        var fermat = generate(shape, defaults.withStrategy(FERMAT));
        var minimum = generate(shape, defaults.withStrategy(MINIMUM_CURVATURE));
        assertStroke(shape, hybrid);
        assertStroke(shape, fermat);
        assertStroke(shape, minimum);
        assertFalse(hybrid.equalsExact(fermat));
        assertFalse(hybrid.equalsExact(minimum));
        assertTrue(bending(hybrid) < bending(fermat));
    }

    @Test
    void minimumCurvatureReducesBendingOnRectangularContours() {
        Polygon shape = rectangle(0, 0, 120, 93);
        Options options = new Options(5, 0.125, 0, MINIMUM_CURVATURE);
        var minimum = generate(shape, options);
        assertStroke(shape, minimum);
        assertTrue(bending(minimum) < bending(generate(shape, options.withStrategy(FERMAT))));
    }

    @Test
    void randomIsRepeatablePerCallAndSeed() {
        Polygon shape = Gallery.perforated();
        var options = new Options(5, 0.25, 0, RANDOM).withSeed(123);
        var a = generate(shape, options);
        var b = generate(shape, options.withSeed(321));
        assertStroke(shape, a);
        assertStroke(shape, b);
        assertFalse(a.equalsExact(b));
        assertTrue(a.equalsExact(generate(shape.reverse(), options)));
    }

    @Test
    void equidistantSamplesKeepSeededJoinsAndSmoothingStable() {
        // Parallel sides create ties both between ring samples and between
        // projected edges. These reference values use the original JTS search.
        Polygon box = rectangle(-52, -48, 104, 96);
        var result = generateDetailed(box, new Options(3).withStrategy(RANDOM));
        assertEquals(121, result.rawPaths().get(0).getNumPoints());
        var bridge = result.connections().get(0).first();
        assertEquals(50.5, bridge.getCoordinateN(0).x, 1e-10);
        assertEquals(-1.4362934362934254, bridge.getCoordinateN(0).y, 1e-10);
        LineString smooth = result.paths().get(0);
        assertEquals(2288, smooth.getNumPoints());
        assertEquals(-40.33554058149663, smooth.getCoordinateN(2017).x, 1e-6);
        assertEquals(-36.16060225444934, smooth.getCoordinateN(2017).y, 1e-6);
    }

    @Test
    void exactInteriorStartsCanTravelBothUpAndDownTheTree() {
        Polygon shape = rectangle(0, 0, 100, 80);
        for (var strategy : StitchingStrategy.values()) {
            // Third contour, between turns, center, then the input boundary.
            for (var entry : new Coordinate[]{new Coordinate(40, 12.5), new Coordinate(41, 18),
                    new Coordinate(50, 40), new Coordinate(0, 47)}) {
                Options options = new Options(5, 0, 2, strategy).withStart(entry);
                var path = generate(shape, options);
                assertStroke(shape, path);
                assertTrue(entry.equals2D(path.getCoordinateN(0)));
                assertTrue(path.getEnvelopeInternal().getWidth() > 90);
                assertTrue(path.distance(GF.createPoint(new Coordinate(50, 40))) < 5);
            }
        }
    }

    @Test
    void stitchingSitesAreMutuallyNearestAcrossLayers() {
        var graph = new ContourGraph(Gallery.perforated(), 12);
        int checked = 0;
        for (Contour ring : graph.rings) {
            for (var edge : ring.tree) {
                if (edge.a != ring) continue;
                for (var site : edge.sites) {
                    Coordinate a = edge.a.at(site.a()), b = edge.b.at(site.b());
                    assertNearest(graph, edge.a, edge.b, a, b);
                    assertNearest(graph, edge.b, edge.a, b, a);
                    checked++;
                }
            }
        }
        assertTrue(checked > 0);
    }

    private static void assertNearest(ContourGraph graph, Contour from, Contour to, Coordinate a, Coordinate b) {
        double distance = a.distance(b);
        for (Contour ring : graph.rings) {
            if (ring.level != to.level || (from.level == to.level && ring != to)) continue;
            int n = graph.sampleCount(ring);
            for (int i = 0; i < n; i++)
                assertTrue(a.distance(ring.at(i * (ring.length / n))) >= distance - 1e-9);
        }
    }

    @Test
    void startGapLeavesRoomForScarceReciprocalSites() {
        Polygon shape = Gallery.perforated();
        Coordinate entry = new Coordinate(33.2, 22.63);
        var path = generate(shape, new Options(20).withStart(entry));
        assertStroke(shape, path);
        assertTrue(entry.equals2D(path.getCoordinate()));
    }

    @Test
    void startSelectsFirstComponentAndDefensivelyCopiesCoordinates() {
        Polygon shape = (Polygon) rectangle(0, 0, 50, 40).union(rectangle(50, 19, 25, 0.001))
                .union(rectangle(75, 0, 50, 40));
        Coordinate entry = new Coordinate(100, 20);
        Options options = new Options(5).withStart(entry);
        entry.x = 10;
        options.start().x = 0;
        var strokes = generateAll(shape, options);
        assertEquals(2, strokes.size());
        assertTrue(new Coordinate(100, 20).equals2D(strokes.get(0).getCoordinate()));
        assertTrue(strokes.get(1).getEnvelopeInternal().getMaxX() < 75);
        assertNull(options.withStart(null).start());
    }

    @Test
    void rejectsUnusableStarts() {
        Polygon shape = (Polygon) rectangle(0, 0, 100, 100).difference(rectangle(30, 30, 40, 40));
        var options = new Options(5);
        assertThrows(IllegalArgumentException.class, () -> options.withStart(new Coordinate(Double.NaN, 1)));
        assertThrows(IllegalArgumentException.class, () -> generate(shape, options.withStart(new Coordinate(-1, 1))));
        assertThrows(IllegalArgumentException.class, () -> generate(shape, options.withStart(new Coordinate(50, 50))));
    }

    @Test
    void joinsAllFivePockets() {
        Polygon shape = Gallery.lobes();
        LineString path = generate(shape, 4.4);
        assertStroke(shape, path);
        for (int i = 0; i < 5; i++) {
            double a = i * 2 * Math.PI / 5 + 0.35;
            var center = GF.createPoint(new Coordinate(67 * Math.cos(a), 67 * Math.sin(a)));
            assertTrue(path.distance(center) < 4.4);
        }
        assertTrue(path.distance(GF.createPoint(new Coordinate())) < 4.4);
    }

    @Test
    void holesRemainEmptyThroughMergesAndAtCoarseSpacing() {
        Polygon shape = Gallery.perforated();
        for (double w : new double[]{4.4, 8, 29}) {
            LineString path = generate(shape, w);
            assertStroke(shape, path);
            for (int i = 0; i < shape.getNumInteriorRing(); i++) {
                assertTrue(path.distance(shape.getInteriorRingN(i)) < w);
            }
        }
    }

    @Test
    void annulusJoinsOpposingOffsetFamilies() {
        Polygon annulus = (Polygon) Gallery.disk(0, 0, 80).difference(Gallery.disk(0, 0, 24));
        LineString stroke = generate(annulus, 5);
        assertStroke(annulus, stroke);
        assertEquals(annulus.getArea() / 5, stroke.getLength(), annulus.getArea() / 45);
    }

    @Test
    void thinNeckStaysConnected() {
        Polygon shape = (Polygon) rectangle(0, 0, 50, 40).union(rectangle(50, 19, 25, 2))
                .union(rectangle(75, 0, 50, 40));
        var path = generate(shape, 5);
        assertStroke(shape, path);
        assertTrue(path.getEnvelopeInternal().getWidth() > 120);
    }

    @Test
    void smoothingReducesTurnsAndKeepsEndpoints() {
        Polygon box = rectangle(0, 0, 105, 75);
        var raw = generate(box, new Options(5, 0.125, 0));
        var smooth = generate(box, 5);
        assertStroke(box, smooth);
        assertTrue(raw.getStartPoint().equalsExact(smooth.getStartPoint()));
        assertTrue(raw.getEndPoint().equalsExact(smooth.getEndPoint()));
        assertTrue(bending(smooth) < 0.6 * bending(raw));
    }

    private static double bending(LineString line) {
        double sum = 0;
        for (int i = 1; i + 1 < line.getNumPoints(); i++) {
            Coordinate a = line.getCoordinateN(i - 1), b = line.getCoordinateN(i), c = line.getCoordinateN(i + 1);
            double angle = Math.PI - org.locationtech.jts.algorithm.Angle.angleBetween(a, b, c);
            sum += angle * angle;
        }
        return sum;
    }

    @Test
    void deterministicPhaseAndNoInputMutation() {
        Polygon shape = rectangle(3, 7, 60, 40);
        Geometry original = shape.copy();
        var a = generate(shape, new Options(4, 0, 0));
        var b = generate(shape, new Options(4, 0.5, 0));
        assertStroke(shape, a);
        assertEquals(3857, a.getSRID());
        assertTrue(a.getStartPoint().distance(b.getStartPoint()) > 50);
        assertTrue(a.equalsExact(generate(shape.reverse(), new Options(4, 0, 0))));
        assertTrue(shape.equalsExact(original));
    }

    @Test
    void irregularOutlines() {
        Random random = new Random(303);
        for (int k = 0; k < 25; k++) {
            int n = 10 + random.nextInt(35);
            Coordinate[] p = new Coordinate[n + 1];
            for (int i = 0; i < n; i++) {
                double a = 2 * Math.PI * i / n, r = 20 + random.nextDouble() * 80;
                p[i] = new Coordinate(r * Math.cos(a), r * Math.sin(a));
            }
            p[n] = p[0];
            Polygon shape = GF.createPolygon(p);
            assertStroke(shape, generate(shape, new Options(1 + random.nextDouble() * 12, random.nextDouble(), 0)));
        }
    }

    @Test
    void subGridSpacingStillProducesAllContours() {
        var fixed = new GeometryFactory(new PrecisionModel(1), 1234);
        Polygon shape = (Polygon) fixed.toGeometry(new Envelope(0, 50, 0, 40));
        var path = generate(shape, 0.5);
        assertStroke(shape, path);
        assertEquals(4000, path.getLength(), 150);
    }

    @Test
    void disconnectedOffsetsAreReportedWithoutJumping() {
        Polygon shape = (Polygon) rectangle(0, 0, 50, 40).union(rectangle(50, 19, 25, 0.001))
                .union(rectangle(75, 0, 50, 40));
        var strokes = generateAll(shape, 5);
        assertEquals(2, strokes.size());
        strokes.forEach(path -> assertStroke(shape, path));
        assertThrows(IllegalStateException.class, () -> generate(shape, 5));
    }

    @Test
    void singleContourAndNoFit() {
        Polygon shape = rectangle(0, 0, 11, 7);
        assertStroke(shape, generate(shape, 5));
        assertTrue(generate(shape, 8).isEmpty());
        assertTrue(generate(GF.createPolygon(), 1).isEmpty());
    }

    @Test
    void rejectsInvalidInput() throws Exception {
        Polygon bowTie = (Polygon) new WKTReader().read("POLYGON ((0 0, 1 1, 0 1, 1 0, 0 0))");
        assertThrows(IllegalArgumentException.class, () -> generate(bowTie, 1));
        for (double bad : new double[]{0, -1, Double.NaN, Double.POSITIVE_INFINITY, Double.MIN_VALUE})
            assertThrows(IllegalArgumentException.class, () -> generate(rectangle(0, 0, 1, 1), bad));
        assertThrows(IllegalArgumentException.class, () -> new Options(1, 1, 0));
        assertThrows(IllegalArgumentException.class, () -> new Options(1, 0, -1));
    }
}
