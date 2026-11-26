#pragma once
#include "VoxelGrid.h"
#include <vector>

// Configuration parameters for Iso-Density (Density-Similarity / Level-Set) Clustering
struct IsoDensityParams {
    float epsilon = 1.0f;            // Voxel edge length
    int minPointsPerVoxel = 1;       // Minimum points in a voxel to be non-noise
    int maxNeighborDensityDiff = 5;  // Max allowed absolute difference |rho(u) - rho(v)| between adjacent voxels (-1 to disable)
    float minDensityRatio = 0.0f;    // Min allowed relative ratio min(rho1, rho2) / max(rho1, rho2) (0.0 to disable)
    int maxClusterDensityDiff = -1;  // Max allowed difference from cluster seed density |rho(v) - rho(seed)| (-1 to disable)
    int minClusterPoints = 1;        // Minimum points required for a valid cluster (smaller ones marked noise)
};

// Iso-Density / Density-Similarity Clustering
// Clusters adjacent voxels that exhibit comparable point density (iso-density level sets).
// Time complexity: O(N + V) strictly linear time.
class IsoDensityClustering {
public:
    explicit IsoDensityClustering(const IsoDensityParams& params);
    IsoDensityClustering(float epsilon, int maxNeighborDensityDiff, int minPointsPerVoxel = 1);

    // Runs Iso-Density clustering on the provided points.
    // Sets points[i].clusterID (-1 for noise, >= 0 for cluster ID).
    // Returns total number of clusters found.
    int fit(std::vector<Point>& points);

    const IsoDensityParams& getParams() const { return params; }
    void setParams(const IsoDensityParams& p) { params = p; }
    const VoxelGrid& getGrid() const { return grid; }
    VoxelGrid& getGrid() { return grid; }

private:
    IsoDensityParams params;
    VoxelGrid grid;

    bool areDensitiesCompatible(int d1, int d2, int seedDensity) const;
};
