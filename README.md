# Pocket Spirals

Fill a JTS polygon with one continuous, open drawing stroke, using connected Fermat spirals. By default the line winds into each pocket and comes back out between the earlier turns. Both endpoints are on the outermost offset unless you choose a start point. Holes stay clear.

![Path controls, four stitching strategies, three offset joins, two cut spacing modes and the stages from contours to a smoothed stroke](docs/spirals.png)

The gradient follows each stroke from navy to raspberry. The dashed clover shows how an inset can split one polygon into three strokes. The corner close-ups use the same 18-unit cut and show the straight-line gap in teal.

## Quick start

Requires Java 17+ and [JTS Core](https://github.com/locationtech/jts) 1.20.0. Build with `mvn package` or use `mvn install` for local Maven projects. The Maven coordinates are `com.github.micycle1:pocket-spirals:1.0-SNAPSHOT`. If using the JAR directly, put `jts-core` on the classpath too.

```java
import com.github.micycle1.pocketspirals.PocketSpirals;
import org.locationtech.jts.geom.*;

GeometryFactory gf = new GeometryFactory();
Polygon disk = (Polygon) gf.createPoint(new Coordinate(200, 200)).buffer(175, 64);
LineString stroke = PocketSpirals.generate(disk, 8.0);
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
var options = new PocketSpirals.Options(4.4, 0.18, 5);
LineString path = PocketSpirals.generate(polygon, options);
```

| Parameter | Default | Effect |
| --- | --- | --- |
| `spacing` | required | Positive distance between neighboring turns in planar input units. Try a stroke width of 30–50% of this distance. |
| `phase` | 0.125 | Start position in [0, 1) along the normalized first contour, clockwise from its lexicographically first vertex. Changing it can also move joins. |
| `smoothingIterations` | 4 | Use 0 for the angular construction or 3–6 for rounded transitions. |
| `strategy` | `HYBRID` | Selects the joins before smoothing. |
| `seed` | 0 | Sets the repeatable sequence used by `RANDOM`. |
| `start` | `null` | Exact XY start, overriding `phase` for the first stroke. |
| `joinStyle` | `ROUND` | Corner treatment for the offset contours. Choose `ROUND`, `MITRE` or `BEVEL`. |
| `initialInset` | `null` | Adaptive half-spacing by default. Set a nonnegative distance in drawing units to fix the first offset. |
| `cutSpacing` | `ARC_LENGTH` | Measure the gaps along the ring or use `EUCLIDEAN` for straight-line distances. |

### Offset corners and cuts

![Round, mitred and bevelled offsets around a square hole](docs/joins.png)

The three drawings use the same square frame, spacing 6.2, zero inset and no smoothing. Inward offsets show the join style at concave corners and around holes. Convex outer corners of a square stay sharp in every style. JTS applies its default mitre limit to very long points.

```java
import com.github.micycle1.pocketspirals.PocketSpirals.Options;
import com.github.micycle1.pocketspirals.PocketSpirals.JoinStyle;
import com.github.micycle1.pocketspirals.PocketSpirals.CutSpacing;

var settings = new Options(6.2, 0.12, 0)
        .withJoinStyle(JoinStyle.BEVEL)
        .withInitialInset(0)
        .withCutSpacing(CutSpacing.EUCLIDEAN);
LineString stroke = PocketSpirals.generate(polygon, settings);
```

An inset of zero includes the polygon boundary and its holes as the first contours. An explicit inset stays fixed even if it splits a narrow neck. Smoothing may move vertices inward. Set smoothing iterations to zero for exact offset arcs.

Cut spacing controls the ends of each opening in a contour. For example, a cut extending 3 units on either side of a right-angle corner has arc length 6 and straight-line width about 4.24. Euclidean mode extends the cut to reach a straight-line width of 6. It searches locally up to half a turn. Either mode can shorten a gap to fit a small ring or preserve another connection. The distance between successive contours is still `spacing`.

### Stitching strategies

![The four stitching strategies applied to the same polygon, starting at the center](docs/strategies.png)

Each drawing starts at (0, 0) and uses spacing 6.2. The color tracks travel along the resulting path.

| Strategy | How joins are selected |
| --- | --- |
| `FERMAT` | Stagger the cuts by about one spacing on nested turns. Favor short, unpinched connections at branches. |
| `MINIMUM_CURVATURE` | At each join, minimize the local change in squared turning angles. This can move connections onto existing corners. |
| `HYBRID` | Keep the alternating Fermat arms where possible. Use the curvature score at branches and blocked turns. |
| `RANDOM` | Pick among feasible sampled sites using a fresh random sequence initialized from the seed for each call. |

```java
import com.github.micycle1.pocketspirals.PocketSpirals.Options;
import com.github.micycle1.pocketspirals.PocketSpirals.StitchingStrategy;

var settings = new Options(6.2)
        .withStrategy(StitchingStrategy.RANDOM)
        .withSeed(42)
        .withStart(new Coordinate(0, 0));
LineString drawing = PocketSpirals.generate(polygon, settings);
```

### Starting inside the drawing

Supply a point on any turn, between turns or on the polygon boundary. The nearest contour becomes the root, so the path can work both outward and inward. An off-contour start adds a straight lead-in before smoothing, with the first vertex pinned to the supplied XY. The other endpoint remains on the root contour. The start must be covered by the polygon, and the lead-in must stay inside it. A point inside a hole or a lead-in across a notch raises `IllegalArgumentException`.

Options copy the coordinate. Use `settings.withStart(null)` to restore phase-based entry. If the offsets split, `generateAll` returns the component with the requested start first and uses the phase for the others.

### Intermediate geometry

![Uncut contours, raw and smoothed pocket spirals, and the assembled raw line with its bridges highlighted](docs/stages.png)

`generateDetailed` returns the drawing stages from the same routing run. This is useful for coloring individual pockets, drawing just the bridges or comparing the raw and smoothed strokes.

```java
var result = PocketSpirals.generateDetailed(polygon, settings);
for (var pocket : result.pockets()) {
    LineString raw = pocket.path();
    LineString spiral = pocket.smoothedPath();
    var firstContour = result.contours().get(pocket.contourIds().get(0));
    // Use firstContour.level() to choose a color for spiral.
}
```

| Accessor | Geometry |
| --- | --- |
| `contours()` | Uncut JTS `LinearRing`s with zero-based ID and level, buffer distance (`inset()`) and hole flag. IDs index this list. |
| `connections()` | Every successful join, with `parentId()`, `childId()` and two parent-to-child bridge lines, `first()` and `second()`. |
| `pockets()` | Each pocket exposes its raw `path()` and its independently smoothed `smoothedPath()`. Both restore arcs across child attachments and omit any off-contour lead-in. |
| `rawPaths()` | Connected strokes before smoothing, including any lead-in. |
| `paths()` | The same final strokes as `generateAll`. |

Pocket smoothing uses the same spacing and iteration count as the connected stroke. It holds both endpoints fixed and checks the polygon and neighboring pockets for crossings. With zero iterations or no safe update, `smoothedPath()` returns an independent copy of the raw spiral. Standalone curves can differ from the connected stroke near bridges because the two are smoothed separately.

The lists are read-only. Each stage has its own mutable JTS coordinates, so editing a pocket for display leaves the assembled paths intact. Use `generate` or `generateAll` to skip creating and smoothing the intermediate snapshots.

### Geometry and errors

Use a valid JTS `Polygon` in planar XY coordinates. Offsets are calculated in double precision. The returned geometry uses the input factory, without snapping generated vertices to a fixed grid. The input is unchanged. For a `MultiPolygon`, run each component separately.

* `generate` returns an empty line for empty input or if the first inset does not fit. It throws `IllegalStateException` if the contour tree cannot be joined into a single stroke.
* `generateAll` accepts the same arguments and returns a `List<LineString>`. Use it if you can lift the pen between disconnected pieces. It returns an empty list when no contour fits.
* Both methods check simplicity and polygon coverage. An invalid polygon or option raises `IllegalArgumentException`. If the raw geometry fails the final topology checks, both methods throw `IllegalStateException`.

## Gallery and tests

Run `mvn test` to check the two-arm traversal, holes, pocket connections, narrow necks, smoothing, precision, and irregular outlines. Run [Gallery.java](src/test/java/com/github/micycle1/pocketspirals/Gallery.java) in an IDE or from the project directory with

```sh
mvn test-compile org.codehaus.mojo:exec-maven-plugin:3.5.0:java "-Dexec.mainClass=com.github.micycle1.pocketspirals.Gallery" "-Dexec.classpathScope=test" "-Djava.awt.headless=true"
```

The gallery writes the four README PNGs to `target/gallery/`. It also exports the disk, five-lobed shape and perforated disk from the top row as single-path SVGs and JTS WKT files. The SVG and PNG flip the Y axis for display.

### Measuring performance

Run [SpiralBenchmark.java](src/test/java/com/github/micycle1/pocketspirals/SpiralBenchmark.java) to time complete drawings with and without smoothing, including a separate `generateDetailed` run for the perforated disk. It builds the input polygons once, warms up for five rounds and reports the median of nine timed runs per case. Use the same JDK and machine when comparing revisions.

```sh
mvn test-compile org.codehaus.mojo:exec-maven-plugin:3.5.0:java "-Dexec.mainClass=com.github.micycle1.pocketspirals.SpiralBenchmark" "-Dexec.classpathScope=test"
```

## Construction and tradeoffs

Based on Zhao et al., [Connected Fermat Spirals for Layered Fabrication](https://doi.org/10.1145/2897824.2925958), sections 3–4 and the appendix, and the single-path techniques in Tang and Ma, [Multi-Robot Connected Fermat Spiral Coverage](https://arxiv.org/abs/2403.13311v3), section 3. This Java implementation makes several practical choices for drawing.

1. **Contours.** JTS negative buffers of the original polygon produce shells and hole rings at the initial inset, then one spacing apart. In automatic mode the inset starts at half a spacing. If this splits the shape or loses a hole, the distance is halved down to a minimum of 1/1024 of the spacing to retain narrow connections where possible.
2. **Bidirectional matches.** Sample each ring at intervals of at most a quarter spacing. Two samples form a candidate cut location only if each picks the other as its closest sample in the opposite layer. Same-level connections between opposing rings, such as the shell and hole in an annulus, use reciprocal matches per ring pair. Kruskal's algorithm favors shorter matched intervals between successive layers and narrower gaps within a layer.
3. **Routing.** Overlapping staggered cuts create the two interleaved arms. Other joins splice a contour into a free arc with two bridges. The curvature score estimates the four new bends minus the bends removed by both cuts. It is a local heuristic. All strategies check bridge visibility against the boundary, contours, lead-in and earlier bridges.
4. **Fairing.** Optional Gauss–Newton passes combine displacement, chord-weighted smoothness and spacing penalties. The solver estimates neighboring turns from nearby nonlocal projections on each side and uses conjugate gradients, preconditioned with the displacement and smoothness terms. It reduces the update or keeps the original line if smoothing would violate containment or simplicity.

Spacing is a visual target. Sharp corners, very narrow features, and the centers of pockets can show gaps or crowding. The connection search samples candidate sites and can miss a feasible join. Try finer spacing if a feature disappears. Smaller spacing increases the number of offsets and samples, so start coarse for interactive sketches.
