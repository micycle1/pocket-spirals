package com.github.micycle1.pocketspirals;

import static com.github.micycle1.pocketspirals.PocketSpirals.*;
import static org.junit.jupiter.api.Assertions.*;

import java.util.HashSet;
import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.io.WKTReader;

class DrawingControlsTest {
    private static final GeometryFactory GF = new GeometryFactory(new PrecisionModel(), 3857);

    private static Polygon box(double minX, double maxX, double minY, double maxY) {
        return (Polygon) GF.toGeometry(new Envelope(minX, maxX, minY, maxY));
    }

    @Test
    void cornersAroundAHoleReflectJoinStyle() {
        Polygon frame = (Polygon) box(0, 100, 0, 100).difference(box(40, 60, 40, 60));
        for (JoinStyle style : JoinStyle.values()) {
            var options = new Options(10, 0, 0).withJoinStyle(style);
            var result = generateDetailed(frame, options);
            var hole = result.contours().get(1);
            assertTrue(hole.hole());
            assertEquals(0, hole.level());
            assertEquals(5, hole.inset());
            int points = hole.ring().getNumPoints();
            switch (style) {
                case ROUND -> assertTrue(points > 9);
                case MITRE -> assertEquals(5, points);
                case BEVEL -> assertEquals(9, points);
            }
            assertEquals(1, result.paths().size());
            assertTrue(frame.covers(result.paths().get(0)));
        }
    }

    @Test
    void explicitInsetIsInDrawingUnitsAndNeverAdjusted() {
        Polygon shape = box(0, 100, 0, 60);
        var result = generateDetailed(shape, new Options(10).withInitialInset(3));
        assertEquals(3, result.contours().size());
        for (var c : result.contours()) {
            assertEquals(3 + 10 * c.level(), c.inset());
            assertEquals(c.inset(), c.ring().getEnvelopeInternal().getMinX());
            assertSame(GF, c.ring().getFactory());
        }
        assertTrue(generate(shape, new Options(10).withInitialInset(30)).isEmpty());
        assertTrue(generateDetailed(GF.createPolygon(), 3).contours().isEmpty());

        Polygon narrow = (Polygon) box(0, 50, 0, 40).union(box(50, 75, 19, 21)).union(box(75, 125, 0, 40));
        assertEquals(1, generateAll(narrow, 5).size());
        var split = generateDetailed(narrow, new Options(5).withInitialInset(2.5));
        assertEquals(2, split.paths().size());
        assertEquals(2.5, split.contours().get(0).inset());
    }

    @Test
    void zeroInsetIncludesSlantedBoundaryAndWorksWithOversizedSpacing() throws Exception {
        var shape = (Polygon) new WKTReader(GF).read("POLYGON ((0 0, 12 39, 14 112, 50 83, 79 112, 78 55, 121 24, 70 12, 0 0))");
        var options = new Options(9, 0.18, 0).withInitialInset(0);
        var result = generateDetailed(shape, options);
        assertTrue(result.contours().get(0).ring().equalsTopo(shape.getExteriorRing()));
        assertEquals(1, result.paths().size());
        assertTrue(shape.covers(result.paths().get(0)));
        assertTrue(generate(shape, 150).isEmpty());
        assertFalse(generate(shape, new Options(150).withInitialInset(0)).isEmpty());
    }

    @Test
    void euclideanEntryGapWrapsAroundCornerWithoutMovingStart() {
        Polygon square = box(0, 100, 0, 100);
        // The first contour starts at (5, 5), travelling up the left edge.
        Options arc = new Options(10, 0, 0).withStart(new Coordinate(5, 11));
        var a = generate(square, arc);
        var b = generate(square, arc.withCutSpacing(CutSpacing.EUCLIDEAN));
        assertTrue(a.getStartPoint().equalsExact(b.getStartPoint()));
        assertEquals(Math.sqrt(6 * 6 + 12 * 12), a.getStartPoint().distance(a.getEndPoint()), 1e-8);
        assertEquals(18, b.getStartPoint().distance(b.getEndPoint()), 1e-8);
    }

    @Test
    void euclideanCutsMeasureBothSidesOfBridgePairs() {
        var shape = Gallery.disk(0, 0, 52);
        var options = new Options(8, 0.25, 0, StitchingStrategy.MINIMUM_CURVATURE)
                .withCutSpacing(CutSpacing.EUCLIDEAN);
        var result = generateDetailed(shape, options);
        assertTrue(result.connections().size() >= 3);
        for (var link : result.connections()) {
            double width = Math.min(8, Math.min(result.contours().get(link.parentId()).ring().getLength(),
                    result.contours().get(link.childId()).ring().getLength()) / 5);
            assertEquals(width, link.first().getStartPoint().distance(link.second().getStartPoint()), 1e-8);
            assertEquals(width, link.first().getEndPoint().distance(link.second().getEndPoint()), 1e-8);
        }
    }

    @Test
    void tinyBevelPocketsStayConnected() {
        Polygon frame = (Polygon) box(0, 130, 0, 120).difference(box(47, 84, 42, 79));
        for (var mode : CutSpacing.values()) {
            Options options = new Options(9, 0.18, 0).withInitialInset(1.7)
                    .withJoinStyle(JoinStyle.BEVEL).withCutSpacing(mode);
            var result = generateDetailed(frame, options);
            assertEquals(10, result.contours().size());
            assertEquals(9, result.connections().size());
            assertEquals(1, result.paths().size());
            assertTrue(frame.covers(result.paths().get(0)));
        }
    }

    @Test
    void detailedStagesShareRoutingButHaveIndependentCoordinates() {
        Polygon shape = Gallery.perforated();
        var options = new Options(5, 0.125, 3).withStrategy(StitchingStrategy.RANDOM).withSeed(12)
                .withCutSpacing(CutSpacing.EUCLIDEAN).withStart(new Coordinate(0, 0));
        var detail = generateDetailed(shape, options);
        assertTrue(detail.paths().get(0).equalsExact(generate(shape, options)));
        assertFalse(detail.paths().get(0).equalsExact(detail.rawPaths().get(0)));
        assertEquals(detail.contours().size() - 1, detail.connections().size());
        assertTrue(detail.pockets().size() > 1);
        var ids = new HashSet<Integer>();
        for (var pocket : detail.pockets()) {
            assertTrue(shape.covers(pocket.path()));
            assertTrue(pocket.path().isSimple());
            for (int id : pocket.contourIds()) assertTrue(ids.add(id));
        }
        assertEquals(detail.contours().size(), ids.size());
        for (var link : detail.connections()) {
            for (var bridge : java.util.List.of(link.first(), link.second())) {
                assertTrue(detail.rawPaths().get(0).covers(bridge));
                assertEquals(0, detail.contours().get(link.parentId()).ring().distance(bridge.getStartPoint()), 1e-8);
                assertEquals(0, detail.contours().get(link.childId()).ring().distance(bridge.getEndPoint()), 1e-8);
            }
        }
        assertThrows(UnsupportedOperationException.class, () -> detail.pockets().clear());
        var raw = detail.rawPaths().get(0);
        var copy = raw.copy();
        detail.pockets().get(0).path().getCoordinate().x += 99;
        detail.contours().get(0).ring().getCoordinate().x += 99;
        detail.connections().get(0).first().getCoordinate().x += 99;
        assertTrue(copy.equalsExact(raw));
    }

    @Test
    void pocketSmoothingPreservesEndsAndKeepsNeighborsSeparate() {
        Polygon shape = Gallery.perforated();
        var detail = generateDetailed(shape, 6.2);
        var pockets = detail.pockets();
        assertTrue(pockets.size() > 1);
        int changed = 0;
        for (int i = 0; i < pockets.size(); i++) {
            LineString raw = pockets.get(i).path();
            LineString smooth = pockets.get(i).smoothedPath();
            assertSame(shape.getFactory(), smooth.getFactory());
            assertTrue(raw.getStartPoint().equalsExact(smooth.getStartPoint()));
            assertTrue(raw.getEndPoint().equalsExact(smooth.getEndPoint()));
            assertTrue(shape.covers(smooth));
            assertTrue(smooth.isSimple());
            for (int j = 0; j < i; j++) assertTrue(smooth.disjoint(pockets.get(j).smoothedPath()));
            if (!smooth.equalsExact(raw)) changed++;
        }
        assertTrue(changed > 1);
    }

    @Test
    void singlePocketMatchesFinalStrokeWithoutSharingCoordinates() {
        var result = generateDetailed(box(0, 100, 0, 80), 5);
        assertEquals(1, result.pockets().size());
        Pocket pocket = result.pockets().get(0);
        assertTrue(pocket.smoothedPath().equalsExact(result.paths().get(0)));
        assertFalse(pocket.smoothedPath().equalsExact(pocket.path()));
        pocket.smoothedPath().getCoordinate().x += 5;
        assertTrue(pocket.path().getStartPoint().equalsExact(result.paths().get(0).getStartPoint()));
    }

    @Test
    void zeroSmoothingLeavesIndependentPocketCopies() {
        var result = generateDetailed(Gallery.perforated(), new Options(6.2, 0.125, 0));
        for (Pocket pocket : result.pockets()) {
            assertTrue(pocket.smoothedPath().equalsExact(pocket.path()));
            pocket.smoothedPath().getCoordinate().x += 1;
            assertFalse(pocket.smoothedPath().equalsExact(pocket.path()));
        }
    }

    @Test
    void validatesOptionsAndKeepsSettingsAcrossCopies() {
        Options base = new Options(7);
        for (double inset : new double[]{-0.1, Double.NaN, Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () -> base.withInitialInset(inset));
        assertThrows(NullPointerException.class, () -> base.withJoinStyle(null));
        assertThrows(NullPointerException.class, () -> base.withCutSpacing(null));
        var copy = base.withJoinStyle(JoinStyle.MITRE).withInitialInset(0)
                .withCutSpacing(CutSpacing.EUCLIDEAN).withStart(new Coordinate(3, 4))
                .withStrategy(StitchingStrategy.RANDOM).withSeed(123);
        assertEquals(JoinStyle.MITRE, copy.joinStyle());
        assertEquals(0, copy.initialInset());
        assertEquals(CutSpacing.EUCLIDEAN, copy.cutSpacing());
        assertEquals(JoinStyle.ROUND, base.joinStyle());
        assertNull(base.initialInset());
        assertEquals(CutSpacing.ARC_LENGTH, base.cutSpacing());
    }
}
