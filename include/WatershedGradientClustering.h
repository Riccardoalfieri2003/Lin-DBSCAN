#pragma once
#include "VoxelGrid.h"
#include <vector>
#include <unordered_map>

// Density calculation mode for Watershed Gradient Clustering
enum class WatershedDensityMode {
    VoxelPointCount,      // Raw number of points inside the individual voxel
    NeighborhoodSmoothed  // Sum of points across the 27-neighborhood (smoother gradients)
};

// Configuration parameters for Watershed Gradient Clustering
struct WatershedParams {
    float epsilon = 1.0f;                                                      // Voxel edge length
    int minPointsPerVoxel = 1;                                                 // Minimum points in a voxel to be active (below = noise)
    int minPeakDensity = 2;                                                    // Minimum density required for a local maximum to qualify as a cluster peak
    WatershedDensityMode densityMode = WatershedDensityMode::NeighborhoodSmoothed; // Density calculation mode
    bool useSteepestAscent = true;                                             // True: normalize gradient by Euclidean voxel distance; False: raw density difference
    int minClusterPoints = 1;                                                  // Minimum total points in a cluster (smaller ones marked noise)
    int minSaddleDrop = 0;                                                     // Minimum drop from peak to saddle to keep adjacent basins separate (<= 0 to disable merging)
};

// Information about a detected density peak
struct DensityPeak {
    VoxelKey key;
    int density = 0;
    int clusterID = -1;
};

// Density-Peak / Watershed Gradient Clustering
// Computes local discrete density gradients across the 27-neighborhood and traverses uphill
// toward local density maxima (peaks) to cleanly separate touching clusters.
// Time complexity: O(N + V) strictly linear time.
class WatershedGradientClustering {
public:
    explicit WatershedGradientClustering(const WatershedParams& params);
    WatershedGradientClustering(float epsilon, int minPeakDensity = 2, int minPointsPerVoxel = 1);

    // Runs Watershed Gradient clustering on the provided points.
    // Sets points[i].clusterID (-1 for noise, >= 0 for cluster ID).
    // Returns total number of clusters found.
    int fit(std::vector<Point>& points);

    const WatershedParams& getParams() const { return params; }
    void setParams(const WatershedParams& p) { params = p; }
    const VoxelGrid& getGrid() const { return grid; }
    VoxelGrid& getGrid() { return grid; }

    // Returns the list of detected peaks after clustering
    const std::vector<DensityPeak>& getPeaks() const { return peaks; }

    // Returns the computed density of a given voxel (-1 if not present/inactive)
    int getVoxelDensity(const VoxelKey& key) const;

private:
    WatershedParams params;
    VoxelGrid grid;
    std::unordered_map<VoxelKey, int, VoxelHash> voxelDensities;
    std::vector<DensityPeak> peaks;

    void computeDensities();
};

// Convenience alias matching both naming conventions in literature
using DensityPeakClustering = WatershedGradientClustering;
