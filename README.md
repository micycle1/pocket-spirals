[![](https://jitpack.io/v/micycle1/pocket-spirals.svg)](https://jitpack.io/#micycle1/pocket-spirals) [![CI](https://github.com/micycle1/pocket-spirals/actions/workflows/ci.yml/badge.svg)](https://github.com/micycle1/pocket-spirals/actions/workflows/ci.yml)

# Pocket Spirals

Spiral fills for polygons, in Java.

![Gallery](docs/spirals.png)

## Overview

*Pocket Spirals* fills the inside of a polygon with a spiral that follows the shape's outline. The polygon can be concave and can have holes.

The spiral winds in towards the centre and then back out between its own turns, so both of its ends normally finish on the outside (this is called a *Fermat spiral*). Most shapes have more than one pocket to fill; each pocket gets its own spiral, and these are joined together so that the whole shape is covered by one continuous line.

The implementation is based on [Connected Fermat Spirals for Layered Fabrication](https://doi.org/10.1145/2897824.2925958) by *Zhao et al.*, and borrows its contour matching from [Multi-Robot Connected Fermat Spiral Coverage](https://arxiv.org/abs/2403.13311v3) by *Tang & Ma*. It works as follows:

1. The polygon is repeatedly offset inwards to produce evenly spaced contours.
2. Neighbouring contours are compared to find where they are mutually closest. A minimum spanning tree over these links decides which contours are joined.
3. Joined contours are cut open and connected by a pair of bridges, leaving a single path.
4. The path is smoothed, while maintaining the spacing between turns.

### Features

* Supports polygons with holes
* Four strategies for joining contours
* Spirals can start from any point in the shape
* Round, mitred or bevelled corners
* Access to the intermediate geometry: contours, bridges and the spiral of each pocket
* [JTS](https://github.com/locationtech/jts) geometry as input and output

![Contours, raw and smoothed pocket spirals, and the raw path with its bridges highlighted](docs/stages.png)

## Quick Start

```java
Polygon polygon = ...
double spacing = 8; // distance between turns

LineString spiral = PocketSpirals.generate(polygon, spacing);

// for shapes that may split into separate pieces when offset
List<LineString> spirals = PocketSpirals.generateAll(polygon, spacing);

// includes contours, bridges and individual pockets
PocketSpirals.Result result = PocketSpirals.generateDetailed(polygon, spacing);
```

## Options

```java
Options options = new Options(spacing)
        .withStrategy(StitchingStrategy.RANDOM)
        .withSeed(42)
        .withStart(new Coordinate(0, 0));

LineString spiral = PocketSpirals.generate(polygon, options);
```

| Option | Default | Description |
| --- | --- | --- |
| `spacing` | | Distance between neighbouring turns. |
| `phase` | 0.125 | Where the spiral starts along the outermost contour, from 0 to 1. |
| `smoothingIterations` | 4 | Number of smoothing passes. Use 0 for no smoothing. |
| `strategy` | `HYBRID` | How contours are joined (see below). |
| `seed` | 0 | Seed for the `RANDOM` strategy. |
| `start` | `null` | Start the spiral from this point, instead of using `phase`. |
| `joinStyle` | `ROUND` | Corner style of the contours: `ROUND`, `MITRE` or `BEVEL`. |
| `initialInset` | `null` | Distance between the polygon's boundary and the first contour. Defaults to half the spacing, or less where this would split the shape. |
| `cutSpacing` | `ARC_LENGTH` | Whether the cuts in contours are measured along the contour (`ARC_LENGTH`) or in a straight line (`EUCLIDEAN`). |

## Illustrations

### Stitching strategy

![Stitching strategies](docs/strategies.png)

* `FERMAT`: staggers successive cuts, giving regular, interleaved spirals.
* `MINIMUM_CURVATURE`: places each join where it adds the least bending, which is often at an existing corner.
* `HYBRID`: uses `FERMAT` within pockets and `MINIMUM_CURVATURE` where pockets branch.
* `RANDOM`: picks joins at random. Different seeds give different spirals.

### Start point

The spirals above start from the centre of the shape. The start point can be anywhere inside the polygon or on its boundary; if it doesn't lie on a contour, it's connected to the nearest one with a straight line.

### Join style

![Join styles](docs/joins.png)

Join style affects concave corners and the corners around holes. The spirals above have an initial inset of 0, so the outermost turn lies on the boundary itself.

### Cut spacing

A cut that goes around a corner leaves a gap narrower than its length. `EUCLIDEAN` lengthens these cuts to compensate (see the third row of the first image).
