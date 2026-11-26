#pragma once
#include "VoxelGrid.h"
#include <vector>

// Point-Level DBSCAN: Classical DBSCAN accelerated with VoxelGrid for O(1) expected neighborhood queries.
// Operates on point-by-point Euclidean distance metrics (<= epsilon).
class PointDBSCAN {
public:
    PointDBSCAN(float epsilon, int minPts);

    // Runs classic point-level DBSCAN.
    // Modifies points[i].clusterID in place (-1 for noise, >= 0 for cluster ID).
    // Returns total number of clusters found.
    int fit(std::vector<Point>& points);

    float getEpsilon() const { return epsilon; }
    int getMinPts() const { return minPts; }

private:
    float epsilon;
    int minPts;
    VoxelGrid grid;
};
