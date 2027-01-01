package com.github.micycle1.pocketspirals;

import java.util.Arrays;
import java.util.function.IntFunction;

import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.index.strtree.STRtree;

/**
 * Sparse uniform grid for fixed-radius searches. Items are linked by their
 * caller-supplied array indices. Search the home cell and its eight neighbors
 * with a cell width at least the search radius. Hash collisions are harmless
 * because callers test the actual distances and only keep the closest items.
 */
final class ProximityGrid {
    private final int[] heads, next;
    private double width;
    private IntFunction<Envelope> bounds;
    private int[] rank;

    ProximityGrid(int capacity) {
        heads = new int[Integer.highestOneBit(Math.max(16, capacity)) * 2];
        next = new int[capacity];
    }

    void reset(double width, IntFunction<Envelope> bounds) {
        this.width = width;
        this.bounds = bounds;
        rank = null;
        Arrays.fill(heads, -1);
    }

    /** Preserve the original STRtree query order on exact ties. A traversal
     * of the full tree visits any subset in the same relative order. */
    boolean precedes(int candidate, int current) {
        if (candidate == current) return false;
        if (rank == null) {
            var tree = new STRtree();
            Envelope all = new Envelope();
            for (int i = 0; i < next.length; i++) {
                Envelope box = bounds.apply(i);
                tree.insert(box, i);
                all.expandToInclude(box);
            }
            rank = new int[next.length];
            int index = 0;
            for (Object item : tree.query(all)) rank[(int) item] = index++;
        }
        return rank[candidate] < rank[current];
    }

    int cell(double position) {
        // Retain low bits even for drawings far from the origin.
        return (int) (long) Math.floor(position / width);
    }

    private int bucket(int x, int y) {
        return (x * 73856093 ^ y * 19349663) & (heads.length - 1);
    }

    void insert(int index, double x, double y) {
        int bucket = bucket(cell(x), cell(y));
        next[index] = heads[bucket];
        heads[bucket] = index;
    }

    int first(int x, int y) {
        return heads[bucket(x, y)];
    }

    int next(int index) {
        return next[index];
    }
}
