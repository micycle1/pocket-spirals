package micycle.fermats;

import java.awt.*;
import java.awt.geom.Line2D;
import java.awt.image.BufferedImage;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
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
        var shapes = new Polygon[]{disk(0, 0, 96), lobes(), perforated()};
        String[] names = {"disk", "lobes", "perforated"};
        var image = new BufferedImage(1800, 600, BufferedImage.TYPE_INT_RGB);
        Graphics2D g = canvas(image);
        for (int i = 0; i < shapes.length; i++) {
            Polygon shape = shapes[i];
            LineString stroke = ConnectedFermatSpirals.generate(shape, new Options(4.4, 0.18, 5));
            Files.writeString(dir.resolve(names[i] + ".wkt"), new WKTWriter().write(stroke));
            Files.writeString(dir.resolve(names[i] + ".svg"), svg(stroke));
            g.translate(300 + 600 * i, 300);
            draw(g, stroke);
            g.translate(-300 - 600 * i, -300);
        }
        g.dispose();
        ImageIO.write(image, "png", dir.resolve("spirals.png").toFile());
        compareStrategies(dir, shapes[2]);
        compareJoins(dir);
        showStages(dir, shapes[2]);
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

    private static void compareJoins(Path dir) throws IOException {
        Polygon frame = (Polygon) FACTORY.toGeometry(new Envelope(-94, 94, -94, 94))
                .difference(FACTORY.toGeometry(new Envelope(-23, 23, -23, 23)));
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

    private static void showStages(Path dir, Polygon shape) throws IOException {
        var image = new BufferedImage(1920, 520, BufferedImage.TYPE_INT_RGB);
        Graphics2D g = canvas(image);
        Result result = ConnectedFermatSpirals.generateDetailed(shape, 6.2);
        panel(g, 0, "OFFSET CONTOURS", p -> {
            for (var c : result.contours()) draw(p, c.ring(), INK[c.level() % INK.length]);
        });
        panel(g, 1, "RAW POCKETS", p -> {
            int i = 0;
            for (var pocket : result.pockets()) draw(p, pocket.path(), INK[(i++ * 5) % INK.length]);
        });
        panel(g, 2, "SMOOTHED POCKETS", p -> {
            int i = 0;
            for (var pocket : result.pockets()) draw(p, pocket.smoothedPath(), INK[(i++ * 5) % INK.length]);
        });
        panel(g, 3, "RAW PATH AND BRIDGES", p -> {
            for (var path : result.rawPaths()) draw(p, path, INK[0]);
            p.setStroke(new BasicStroke(6, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
            for (var link : result.connections()) {
                draw(p, link.first(), INK[4]);
                draw(p, link.second(), INK[4]);
            }
        });
        g.dispose();
        ImageIO.write(image, "png", dir.resolve("stages.png").toFile());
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
