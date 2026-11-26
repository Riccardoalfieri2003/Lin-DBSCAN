#pragma once
#include "VoxelGrid.h"
#include <vector>

// Neighborhood connectivity topology for occupied voxels
enum class AdjacencyType {
    SixConnected,        // Face-sharing only (6 neighbors in 3D, 4 in 2D)
    TwentySixConnected   // Full neighborhood: face, edge, vertex sharing (26 in 3D, 8 in 2D)
};

// Configuration parameters for Occupancy Connected-Components clustering
struct OccupancyParams {
    float epsilon = 1.0f;                                  // Voxel edge length
    int minPointsPerVoxel = 1;                             // Minimum points required for a voxel to be occupied
    AdjacencyType adjacency = AdjacencyType::TwentySixConnected; // Adjacency stencil
    int minClusterPoints = 1;                              // Minimum points required for a valid cluster
    int maxClusterPoints = -1;                             // Maximum points allowed in a cluster (-1 for unlimited)
};

// Occupancy Connected-Components (Euclidean Cluster Extraction)
// Fast O(N + V) spatial clustering widely used in robotics and autonomous driving LiDAR pipelines.
// Extracts connected components of occupied spatial voxels.
class OccupancyClusterExtraction {
public:
    explicit OccupancyClusterExtraction(const OccupancyParams& params);
    OccupancyClusterExtraction(float epsilon, int minPointsPerVoxel = 1,
                               AdjacencyType adjacency = AdjacencyType::TwentySixConnected);

    // Runs occupancy connected-components clustering on the provided points.
    // Sets points[i].clusterID (-1 for noise, >= 0 for cluster ID).
    // Returns the total number of clusters found.
    int fit(std::vector<Point>& points);

    const OccupancyParams& getParams() const { return params; }
    void setParams(const OccupancyParams& p) { params = p; }
    const VoxelGrid& getGrid() const { return grid; }
    VoxelGrid& getGrid() { return grid; }

private:
    OccupancyParams params;
    VoxelGrid grid;

    std::vector<VoxelKey> getConnectedNeighborKeys(const VoxelKey& center) const;
};
