#pragma once
#include <vector>
#include <unordered_map>
#include <cstddef>
#include <cmath>

// Represents a 3D coordinate in space
struct Point {
    float x = 0.0f;
    float y = 0.0f;
    float z = 0.0f;
    int clusterID = -1; // -1: unclassified / noise
};

// Represents the integer address of a Voxel
struct VoxelKey {
    int ix = 0;
    int iy = 0;
    int iz = 0;

    // We need this to compare keys in our Hash Map
    bool operator==(const VoxelKey& other) const {
        return ix == other.ix && iy == other.iy && iz == other.iz;
    }

    bool operator<(const VoxelKey& other) const {
        if (ix != other.ix) return ix < other.ix;
        if (iy != other.iy) return iy < other.iy;
        return iz < other.iz;
    }
};

// Custom Hash logic for VoxelKey (Essential for O(N))
// Uses large prime multipliers to minimize spatial hash collisions across adjacent cells.
struct VoxelHash {
    std::size_t operator()(const VoxelKey& k) const noexcept {
        const std::size_t p1 = 73856093;
        const std::size_t p2 = 19349663;
        const std::size_t p3 = 83492791;
        return (static_cast<std::size_t>(k.ix) * p1) ^
               (static_cast<std::size_t>(k.iy) * p2) ^
               (static_cast<std::size_t>(k.iz) * p3);
    }
};

// Voxel cell storing point indices and voxel-level clustering state
struct VoxelCell {
    std::vector<int> pointIndices;
    int clusterID = -1; // -1: unclassified / noise
    bool isCore = false;
};

class VoxelGrid {
    public:
        explicit VoxelGrid(float epsilon); // Constructor sets the voxel size

        // Convert coordinates to integer voxel key
        VoxelKey getVoxelKey(const Point& p) const;
        VoxelKey getVoxelKey(float x, float y, float z) const;

        // The O(N) entry point
        void addPoint(const Point& p, int pointIndex);

        // Build grid from a list of points
        void build(const std::vector<Point>& points);

        // Clears the grid
        void clear();

        // Get candidate point indices inside a specific voxel and its 26 neighbors (27 voxels total)
        std::vector<int> getNeighbors(const Point& p) const;

        // Get points within Euclidean distance (defaults to epsilon/voxelSize)
        std::vector<int> getNeighborsWithinDistance(const Point& p, const std::vector<Point>& allPoints, float maxDist = -1.0f) const;

        // Voxel-level operations for grid algorithms
        std::vector<VoxelKey> getOccupiedVoxelKeys() const;
        std::vector<VoxelKey> getNeighborVoxelKeys(const VoxelKey& center, bool includeSelf = false) const;

        const VoxelCell* getCell(const VoxelKey& key) const;
        VoxelCell* getCell(const VoxelKey& key);

        const std::unordered_map<VoxelKey, VoxelCell, VoxelHash>& getGrid() const { return grid; }
        std::unordered_map<VoxelKey, VoxelCell, VoxelHash>& getGrid() { return grid; }

        float getVoxelSize() const { return voxelSize; }
        std::size_t numVoxels() const { return grid.size(); }

    private:
        float voxelSize;
        // The "Engine": Maps a VoxelKey to a VoxelCell
        std::unordered_map<VoxelKey, VoxelCell, VoxelHash> grid;
};