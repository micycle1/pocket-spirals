# Connected Fermat Spirals

Fill a JTS polygon with one continuous, open drawing stroke. The line winds into each pocket and comes back out between the earlier turns. Both endpoints are on the outermost offset. Holes stay clear.

![Three single strokes filling a disk, a five-lobed shape and a disk with four holes](docs/spirals.png)

Color follows distance along each stroke, from navy at the start to raspberry at the end. Each example uses the same spacing and start phase.

## Quick start

Requires Java 17+ and [JTS Core](https://github.com/locationtech/jts) 1.20.0. Build with `mvn package` or use `mvn install` for local Maven projects. The Maven coordinates are `micycle:fermat-spirals:1.0-SNAPSHOT`. If using the JAR directly, put `jts-core` on the classpath too.

```java
import micycle.fermats.ConnectedFermatSpirals;
import org.locationtech.jts.geom.*;

GeometryFactory gf = new GeometryFactory();
Polygon disk = (Polygon) gf.createPoint(new Coordinate(200, 200)).buffer(175, 64);
LineString stroke = ConnectedFermatSpirals.generate(disk, 8.0);
```

Use `stroke.getCoordinates()` as ordered XY vertices. Leave the polyline open. In Processing's Java mode, for example, draw it inside `draw()` with

```java
noFill();
beginShape();
for (Coordinate p : stroke.getCoordinates()) {
    vertex((float) p.x, (float) p.y);
}
endShape();
```

For drawing a moving pen at constant speed, wrap the line in JTS's `LengthIndexedLine` and use `extractPoint(progress * stroke.getLength())` with progress from 0 to 1. Vertex spacing varies around corners.

## Controls

```java
var options = new ConnectedFermatSpirals.Options(4.4, 0.18, 5);
LineString path = ConnectedFermatSpirals.generate(polygon, options);
```

| Parameter | Default | Effect |
| --- | --- | --- |
| `spacing` | required | Positive distance between neighboring turns in planar input units. Try a stroke width of 30–50% of this distance. |
| `phase` | 0.125 | Start position in [0, 1) along the normalized first contour, clockwise from its lexicographically first vertex. Changing it can also move joins. |
| `smoothingIterations` | 4 | Use 0 for the angular construction or 3–6 for rounded transitions. |

Use a valid JTS `Polygon` in planar XY coordinates. Offsets are calculated in double precision. The returned geometry uses the input factory, without snapping generated vertices to a fixed grid. The input is unchanged. For a `MultiPolygon`, run each component separately.

* `generate` returns an empty line for empty input or if no half-spacing inset fits. It throws `IllegalStateException` if the contour tree cannot be joined into a single stroke.
* `generateAll` accepts the same arguments and returns a `List<LineString>`. Use it if you can lift the pen between disconnected pieces. It returns an empty list when no contour fits.
* Both methods check simplicity and polygon coverage. An invalid polygon or option raises `IllegalArgumentException`. If the raw geometry fails the final topology checks, both methods throw `IllegalStateException`.

## Gallery and tests

Run `mvn test` to check the two-arm traversal, holes, pocket connections, narrow necks, smoothing, precision, and irregular outlines. Run [Gallery.java](src/test/java/micycle/fermats/Gallery.java) in an IDE or from the project directory with

```sh
mvn test-compile org.codehaus.mojo:exec-maven-plugin:3.5.0:java "-Dexec.mainClass=micycle.fermats.Gallery" "-Dexec.classpathScope=test" "-Djava.awt.headless=true"
```

The gallery writes a color PNG, one editable SVG path per shape, and the corresponding JTS WKT files to `target/gallery/`. The SVG and PNG flip the Y axis for display.

## Construction and tradeoffs

Based on Zhao et al., [Connected Fermat Spirals for Layered Fabrication](https://doi.org/10.1145/2897824.2925958), SIGGRAPH 2016, sections 3–4 and the appendix. This Java implementation makes several practical choices for drawing.

1. **Contours.** JTS negative buffers of the original polygon produce shells and hole rings at half a spacing, then one spacing apart. If the initial inset changes topology, its distance is halved down to a minimum of 1/1024 of the spacing to retain narrow connections where possible.
2. **Contour tree.** Sampled nearest-contour intervals approximate the paper's connection weights. Kruskal's algorithm favors shorter intervals. Visible same-level connections bridge opposing offset families, such as the shell and hole in an annulus.
3. **Two arms.** Overlapping cuts step back one spacing per level. Alternating long and short arcs let the inward arm skip a turn and the outward arm fill it. At branches and obstructed turns, paired links splice the next contour into a free arc. Candidate links are checked against contours, the boundary and previous links.
4. **Fairing.** Optional Gauss–Newton passes combine displacement, chord-weighted smoothness and spacing penalties. The solver estimates neighboring turns from nearby nonlocal projections on each side and uses conjugate gradients. It reduces the update or keeps the original line if smoothing would violate containment or simplicity.

Spacing is a visual target. Sharp corners, very narrow features, and the centers of pockets can show gaps or crowding. The connection search samples candidate sites and can miss a feasible join. Try finer spacing if a feature disappears. Smaller spacing increases the number of offsets and samples, so start coarse for interactive sketches.
