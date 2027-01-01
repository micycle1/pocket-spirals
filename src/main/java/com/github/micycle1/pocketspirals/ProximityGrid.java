package com.github.micycle1.pocketspirals;

import java.util.Arrays;

/**
 * Sparse uniform grid for fixed-radius searches. Points are stored contiguously
 * by hash bucket, in increasing index order, so a search reads them in sequence.
 * Search the home cell and its eight neighbors with a cell width at least the
 * search radius. Hash collisions are harmless because callers test the actual
 * distances and only keep the closest items.
 */
final class ProximityGrid {
    private final int[] starts, buckets;
    private double width;
    /** Caller's point index and coordinates at each slot. */
    final int[] items;
    final double[] x, y;

    ProximityGrid(int capacity) {
        starts = new int[Integer.highestOneBit(Math.max(16, capacity)) * 2 + 1];
        buckets = new int[capacity];
        items = new int[capacity];
        x = new double[capacity];
        y = new double[capacity];
    }

    /** Replace the contents. Both arrays must match the capacity. */
    void build(double width, double[] px, double[] py) {
        this.width = width;
        Arrays.fill(starts, 0);
        for (int i = 0; i < items.length; i++) {
            buckets[i] = bucket(cell(px[i]), cell(py[i]));
            starts[buckets[i]]++;
        }
        for (int b = 1; b < starts.length; b++) starts[b] += starts[b - 1];
        // Fill backwards. Each bucket's end moves down to become its start.
        for (int i = items.length - 1; i >= 0; i--) {
            int slot = --starts[buckets[i]];
            items[slot] = i;
            x[slot] = px[i];
            y[slot] = py[i];
        }
    }

    int cell(double position) {
        // Retain low bits even for drawings far from the origin.
        return (int) (long) Math.floor(position / width);
    }

    int bucket(int x, int y) {
        return (x * 73856093 ^ y * 19349663) & (starts.length - 2);
    }

    /** First slot of a bucket. */
    int start(int bucket) {
        return starts[bucket];
    }

    /** Slot after the last one of a bucket. */
    int end(int bucket) {
        return starts[bucket + 1];
    }
}
