package micycle.fermats;

import java.awt.*;
import java.awt.geom.Ellipse2D;
import java.awt.geom.Line2D;
import java.awt.image.BufferedImage;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import java.util.function.Consumer;
import javax.imageio.ImageIO;

import org.locationtech.jts.geom.*;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.io.WKTWriter;

import micycle.fermats.ConnectedFermatSpirals.*;

/** Run as a Java application to render a gallery and export the actual strokes. */
public final class Gallery {
    private static final GeometryFactory FACTORY = new GeometryFactory();
    private static final Color[] INK = {new Color(0x092841), new Color(0x006c83),
            new Color(0x00a395), new Color(0xe49a35), new Color(0xde4827), new Color(0x952646)};

    static Polygon disk(double x, double y, double r) {
        return (Polygon) FACTORY.createPoint(new Coordinate(x, y)).buffer(r, 48);
    }

    static Polygon lobes() {
        Geometry g = disk(0, 0, 52);
        for (int i = 0; i < 5; i++) {
            double angle = i * 2 * Math.PI / 5 + 0.35;
            g = g.union(disk(67 * Math.cos(angle), 67 * Math.sin(angle), 31));
        }
        return (Polygon) g.buffer(12, 24).buffer(-12, 24);
    }

    static Polygon perforated() {
        Geometry g = disk(0, 0, 96);
        for (int i = 0; i < 4; i++) {
            double angle = i * Math.PI / 2 + 0.38;
            g = g.difference(disk(53 * Math.cos(angle), 53 * Math.sin(angle), 10 + 5 * i));
        }
        return (Polygon) g;
    }

    public static void main(String[] args) throws IOException {
        Path dir = Path.of("target", "gallery");
        Files.createDirectories(dir);
        Polygon shape = perforated();
        Result result = ConnectedFermatSpirals.generateDetailed(shape, 6.2);
        overview(dir, shape, result);
        compareStrategies(dir, shape);
        compareJoins(dir);
        showStages(dir, result);
    }

    /** Main README figure. All four rows use the public drawing API. */
    private static void overview(Path dir, Polygon shape, Result result) throws IOException {
        var image = new BufferedImage(1920, 2110, BufferedImage.TYPE_INT_RGB);
        Graphics2D g = canvas(image);
        g.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
        heading(g, 72, "01", "Path controls", "Navy start   /   raspberry finish");
        var shapes = new Polygon[]{disk(0, 0, 96), lobes(), shape};
        String[] names = {"disk", "lobes", "perforated"};
        String[] labels = {"Spacing 8", "Phase 0.65", "Start (0, 0)"};
        Options[] settings = {new Options(8), new Options(5.2, 0.65, 4), new Options(5.2).withStart(new Coordinate())};
        for (int i = 0; i < shapes.length; i++) {
            var path = ConnectedFermatSpirals.generate(shapes[i], settings[i]);
            Files.writeString(dir.resolve(names[i] + ".wkt"), new WKTWriter().write(path));
            Files.writeString(dir.resolve(names[i] + ".svg"), svg(path));
            cell(g, 4, i, 302, labels[i], p -> markedPath(p, path));
        }
        // The necks vanish at the chosen inset. Show each pen-down stroke separately.
        var clover = (Polygon) disk(0, 51, 45).union(disk(-44, -25, 45)).union(disk(44, -25, 45));
        var parts = ConnectedFermatSpirals.generateAll(clover, new Options(5).withInitialInset(12));
        cell(g, 4, 3, 302, "Inset 12   /   " + parts.size() + " paths", p -> {
            p.translate(0, 36);
            p.setStroke(new BasicStroke(3, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 1, new float[]{8, 9}, 0));
            draw(p, clover.getExteriorRing(), new Color(0x819995));
            p.setStroke(new BasicStroke(5, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
            for (var path : parts) markedPath(p, path);
        });

        heading(g, 642, "02", "Stitching strategies", "Same outline and spacing");
        Polygon letter = letterR();
        String[] strategies = {"Fermat", "Minimum curvature", "Hybrid (default)", "Random   /   seed 42"};
        for (StitchingStrategy strategy : StitchingStrategy.values()) {
            var options = new Options(5.2).withStrategy(strategy).withSeed(42);
            var path = ConnectedFermatSpirals.generate(letter, options);
            cell(g, 4, strategy.ordinal(), 872, strategies[strategy.ordinal()], p -> draw(p, path));
        }

        heading(g, 1212, "03", "Joins and cut spacing", "Zero inset   /   no smoothing");
        var frame = frame();
        String[] styles = {"Round", "Mitre", "Bevel"};
        for (JoinStyle style : JoinStyle.values()) {
            var options = new Options(8, 0.12, 0).withInitialInset(0).withJoinStyle(style);
            var path = ConnectedFermatSpirals.generate(frame, options);
            cell(g, 5, style.ordinal(), 1400, styles[style.ordinal()], p -> draw(p, path));
        }
        for (var mode : CutSpacing.values()) cutDetail(g, mode);

        heading(g, 1694, "04", "Drawing stages", "One polygon   /   four smoothing passes");
        cell(g, 5, 0, 1880, "Contours", p -> contours(p, result));
        cell(g, 5, 1, 1880, "Raw pockets", p -> pockets(p, result, false));
        cell(g, 5, 2, 1880, "Smoothed pockets", p -> pockets(p, result, true));
        cell(g, 5, 3, 1880, "Raw + bridges", p -> bridges(p, result));
        cell(g, 5, 4, 1880, "Final stroke", p -> draw(p, result.paths().get(0)));
        g.dispose();
        ImageIO.write(image, "png", dir.resolve("spirals.png").toFile());
    }

    private static Polygon letterR() {
        Geometry stem = FACTORY.toGeometry(new Envelope(-76, -19, -96, 96));
        Geometry top = FACTORY.toGeometry(new Envelope(-76, 10, -24, 96));
        Geometry leg = FACTORY.createPolygon(new Coordinate[]{new Coordinate(-44, -5),
                new Coordinate(18, -5), new Coordinate(82, -96), new Coordinate(18, -96), new Coordinate(-44, -5)});
        return (Polygon) stem.union(top).union(disk(10, 36, 60)).union(leg).difference(disk(8, 36, 17));
    }

    private static void heading(Graphics2D g, int y, String number, String title, String note) {
        if (y > 100) {
            g.setColor(new Color(0xd4d9cf));
            g.fillRect(60, y - 65, 1800, 2);
        }
        g.setFont(new Font(Font.MONOSPACED, Font.BOLD, 32));
        g.setColor(INK[1]);
        g.drawString(number, 60, y);
        g.setFont(new Font(Font.SANS_SERIF, Font.BOLD, 42));
        g.setColor(INK[0]);
        g.drawString(title, 132, y);
        g.setFont(new Font(Font.SANS_SERIF, Font.PLAIN, 31));
        g.setColor(new Color(0x435e68));
        g.drawString(note, 1860 - g.getFontMetrics().stringWidth(note), y);
    }

    private static void cell(Graphics2D g, int columns, int i, int y, String label, Consumer<Graphics2D> paint) {
        int x = 60 + (2 * i + 1) * 900 / columns;
        Graphics2D panel = (Graphics2D) g.create();
        panel.translate(x, y);
        double scale = columns == 4 ? 0.69 : 0.54;
        panel.scale(scale, scale);
        panel.setStroke(new BasicStroke(6, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        paint.accept(panel);
        panel.dispose();
        g.setFont(new Font(Font.SANS_SERIF, Font.BOLD, 32));
        g.setColor(INK[0]);
        g.drawString(label, x - g.getFontMetrics().stringWidth(label) / 2, y + (columns == 4 ? 230 : 187));
    }

    private static void markedPath(Graphics2D g, LineString path) {
        draw(g, path);
        Coordinate start = path.getCoordinate(), end = path.getCoordinateN(path.getNumPoints() - 1);
        double radius = Math.min(10, start.distance(end) * 1.05);
        mark(g, start, radius, INK[0]);
        mark(g, end, radius, INK[5]);
    }

    private static void mark(Graphics2D g, Coordinate point, double r, Color color) {
        double x = point.x * 2.85, y = -point.y * 2.85;
        g.setColor(new Color(0xfffaf0));
        g.fill(new Ellipse2D.Double(x - r - 2, y - r - 2, 2 * r + 4, 2 * r + 4));
        g.setColor(color);
        g.fill(new Ellipse2D.Double(x - r, y - r, 2 * r, 2 * r));
    }

    // Enlarge the same lower-left entry cut on both squares. The dotted
    // segments show the missing corner and the teal line measures its chord.
    private static void cutDetail(Graphics2D g, CutSpacing mode) {
        var square = (Polygon) FACTORY.toGeometry(new Envelope(0, 100, 0, 100));
        var options = new Options(10, 0, 0).withInitialInset(0).withStart(new Coordinate(0, 6)).withCutSpacing(mode);
        var path = ConnectedFermatSpirals.generate(square, options);
        Coordinate start = path.getCoordinate(), end = path.getCoordinateN(path.getNumPoints() - 1);
        String label = mode == CutSpacing.ARC_LENGTH ? "Arc length" : "Euclidean";
        cell(g, 5, 3 + mode.ordinal(), 1400, label, p -> {
            double x = -220, y = 126;
            double dx = 25 * (end.x - start.x), dy = 25 * (start.y - end.y);
            p.setColor(new Color(0x819995));
            p.setStroke(new BasicStroke(4, BasicStroke.CAP_BUTT, BasicStroke.JOIN_MITER, 1, new float[]{10, 10}, 0));
            p.draw(new Line2D.Double(x, y - dy, x, y));
            p.draw(new Line2D.Double(x, y, x + dx, y));
            p.setStroke(new BasicStroke(7));
            p.setColor(INK[2]);
            p.draw(new Line2D.Double(x, y - dy, x + dx, y));
            p.setStroke(new BasicStroke(11, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
            p.setColor(INK[0]);
            p.draw(new Line2D.Double(x, -230, x, y - dy));
            p.fill(new Ellipse2D.Double(x - 16, y - dy - 16, 32, 32));
            p.setColor(INK[5]);
            p.draw(new Line2D.Double(x + dx, y, 258, y));
            p.fill(new Ellipse2D.Double(x + dx - 16, y - 16, 32, 32));
            p.setFont(new Font(Font.SANS_SERIF, Font.BOLD, 52));
            p.setColor(INK[1]);
            p.drawString(String.format(Locale.ROOT, "Gap %.2f", start.distance(end)), -108, -78);
        });
    }

    private static void compareStrategies(Path dir, Polygon shape) throws IOException {
        var modes = StitchingStrategy.values();
        var image = new BufferedImage(480 * modes.length, 520, BufferedImage.TYPE_INT_RGB);
        Graphics2D g = canvas(image);
        var options = new Options(6.2).withSeed(42).withStart(new Coordinate(0, 0));
        for (int i = 0; i < modes.length; i++) {
            var path = ConnectedFermatSpirals.generate(shape, options.withStrategy(modes[i]));
            panel(g, i, modes[i].name().replace('_', ' '), p -> draw(p, path));
        }
        g.dispose();
        ImageIO.write(image, "png", dir.resolve("strategies.png").toFile());
    }

    private static Polygon frame() {
        return (Polygon) FACTORY.toGeometry(new Envelope(-94, 94, -94, 94))
                .difference(FACTORY.toGeometry(new Envelope(-23, 23, -23, 23)));
    }

    private static void compareJoins(Path dir) throws IOException {
        Polygon frame = frame();
        var image = new BufferedImage(1440, 520, BufferedImage.TYPE_INT_RGB);
        Graphics2D g = canvas(image);
        var options = new Options(6.2, 0.12, 0).withInitialInset(0).withCutSpacing(CutSpacing.EUCLIDEAN);
        for (JoinStyle style : JoinStyle.values()) {
            var path = ConnectedFermatSpirals.generate(frame, options.withJoinStyle(style));
            panel(g, style.ordinal(), style.name(), p -> draw(p, path));
        }
        g.dispose();
        ImageIO.write(image, "png", dir.resolve("joins.png").toFile());
    }

    private static void showStages(Path dir, Result result) throws IOException {
        var image = new BufferedImage(1920, 520, BufferedImage.TYPE_INT_RGB);
        Graphics2D g = canvas(image);
        panel(g, 0, "OFFSET CONTOURS", p -> contours(p, result));
        panel(g, 1, "RAW POCKETS", p -> pockets(p, result, false));
        panel(g, 2, "SMOOTHED POCKETS", p -> pockets(p, result, true));
        panel(g, 3, "RAW PATH AND BRIDGES", p -> bridges(p, result));
        g.dispose();
        ImageIO.write(image, "png", dir.resolve("stages.png").toFile());
    }

    private static void contours(Graphics2D g, Result result) {
        for (var c : result.contours()) draw(g, c.ring(), INK[c.level() % INK.length]);
    }

    private static void pockets(Graphics2D g, Result result, boolean smooth) {
        int i = 0;
        for (var pocket : result.pockets())
            draw(g, smooth ? pocket.smoothedPath() : pocket.path(), INK[(i++ * 5) % INK.length]);
    }

    private static void bridges(Graphics2D g, Result result) {
        for (var path : result.rawPaths()) draw(g, path, INK[0]);
        g.setStroke(new BasicStroke(6, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        for (var link : result.connections()) {
            draw(g, link.first(), INK[4]);
            draw(g, link.second(), INK[4]);
        }
    }

    private static void panel(Graphics2D g, int column, String label, Consumer<Graphics2D> paint) {
        int x = 240 + 480 * column;
        Graphics2D panel = (Graphics2D) g.create();
        panel.translate(x, 240);
        panel.scale(0.8, 0.8);
        paint.accept(panel);
        panel.dispose();
        g.setColor(INK[0]);
        g.setFont(new Font(Font.MONOSPACED, Font.BOLD, 19));
        g.drawString(label, x - g.getFontMetrics().stringWidth(label) / 2, 494);
    }

    private static void draw(Graphics2D g, LineString line, Color color) {
        var path = new java.awt.geom.Path2D.Double();
        path.moveTo(line.getCoordinateN(0).x * 2.85, -line.getCoordinateN(0).y * 2.85);
        for (int i = 1; i < line.getNumPoints(); i++) {
            Coordinate point = line.getCoordinateN(i);
            path.lineTo(point.x * 2.85, -point.y * 2.85);
        }
        g.setColor(color);
        g.draw(path);
    }

    private static Graphics2D canvas(BufferedImage image) {
        Graphics2D g = image.createGraphics();
        g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
        g.setRenderingHint(RenderingHints.KEY_STROKE_CONTROL, RenderingHints.VALUE_STROKE_PURE);
        g.setColor(new Color(0xfffaf0));
        g.fillRect(0, 0, image.getWidth(), image.getHeight());
        g.setStroke(new BasicStroke(4.5f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        return g;
    }

    private static String svg(LineString stroke) {
        // A single open path. Flip y to preserve the orientation of the drawing.
        StringBuilder d = new StringBuilder("M");
        for (Coordinate p : stroke.getCoordinates()) {
            d.append(p.x).append(',').append(-p.y).append(' ');
        }
        return """
                <svg xmlns="http://www.w3.org/2000/svg" viewBox="-105 -105 210 210">
                  <path fill="none" stroke="#006c83" stroke-width="1.55"
                        stroke-linecap="round" stroke-linejoin="round" d="%s"/>
                </svg>
                """.formatted(d);
    }

    private static void draw(Graphics2D g, LineString stroke) {
        double length = stroke.getLength(), distance = 0;
        for (int i = 1; i < stroke.getNumPoints(); i++) {
            Coordinate a = stroke.getCoordinateN(i - 1), b = stroke.getCoordinateN(i);
            double t = distance / length * (INK.length - 1);
            int j = (int) t;
            Color c = INK[j], d = INK[j + 1];
            double f = t - j;
            g.setColor(new Color((int) (c.getRed() * (1-f) + d.getRed() * f),
                    (int) (c.getGreen() * (1-f) + d.getGreen() * f),
                    (int) (c.getBlue() * (1-f) + d.getBlue() * f)));
            g.draw(new Line2D.Double(a.x * 2.85, -a.y * 2.85, b.x * 2.85, -b.y * 2.85));
            distance += a.distance(b);
        }
    }
}
