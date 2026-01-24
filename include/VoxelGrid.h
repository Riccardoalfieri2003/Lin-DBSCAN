#pragma once
#include <vector>
#include <unordered_map>

// Represents a 3D coordinate in space
struct Point {
    float x, y, z;
    int clusterID = -1;
};

// Represents the integer address of a Voxel
struct VoxelKey {
    int ix, iy, iz;

    // We need this to compare keys in our Hash Map
    bool operator==(const VoxelKey& other) const {
        return ix == other.ix && iy == other.iy && iz == other.iz;
    }
};

// Custom Hash logic for VoxelKey (Essential for O(N))
struct VoxelHash {
    std::size_t operator()(const VoxelKey& k) const;
};

class VoxelGrid {
    public:
        VoxelGrid(float epsilon); // Constructor sets the voxel size

        // The O(N) entry point
        void addPoint(const Point& p, int pointIndex);

        // Get the points inside a specific voxel and its 26 neighbors
        std::vector<int> getNeighbors(const Point& p);

    private:
        float voxelSize;
        // The "Engine": Maps a VoxelKey to a list of Point Indices
        std::unordered_map<VoxelKey, std::vector<int>, VoxelHash> grid;
};