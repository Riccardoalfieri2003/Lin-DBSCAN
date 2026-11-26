#pragma once
#include "VoxelGrid.h"
#include <vector>

// Voxel-Level DBSCAN: Clusters spatial data at the voxel level in O(N + V) time.
// 1. Builds VoxelGrid in O(N).
// 2. Identifies core voxels based on local point density in O(V).
// 3. Traverses and merges connected core/border voxels via BFS in O(V).
// 4. Assigns cluster IDs from voxels back to points in O(N).
class VoxelDBSCAN {
public:
    // epsilon: edge length of each voxel cell
    // minPts: minimum points in 27-voxel neighborhood for a voxel to be considered core
    VoxelDBSCAN(float epsilon, int minPts);

    // Runs voxel-level DBSCAN on the provided points.
    // Modifies points[i].clusterID in place (-1 for noise, >= 0 for cluster ID).
    // Returns the total number of clusters found.
    int fit(std::vector<Point>& points);

    float getEpsilon() const { return epsilon; }
    int getMinPts() const { return minPts; }
    const VoxelGrid& getGrid() const { return grid; }
    VoxelGrid& getGrid() { return grid; }

private:
    float epsilon;
    int minPts;
    VoxelGrid grid;
};
