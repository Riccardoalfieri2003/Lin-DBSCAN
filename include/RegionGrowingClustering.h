#pragma once
#include "VoxelGrid.h"
#include <vector>
#include <array>

// Local geometric feature estimated per active voxel from its neighborhood points
struct VoxelSurface {
    std::array<float, 3> normal = {0.0f, 0.0f, 1.0f}; // Unit surface normal vector (nx, ny, nz)
    std::array<float, 3> centroid = {0.0f, 0.0f, 0.0f}; // Centroid of the local neighborhood
    float curvature = 1.0f;                               // Surface variation (0.0 = planar, 1.0 = fully scattered)
    int pointCount = 0;                                   // Points used to estimate the feature
};

// Configuration parameters for Surface Normal & Geometric Region Growing
struct RegionGrowingParams {
    float epsilon = 1.5f;                       // Voxel edge length
    int minPointsPerVoxel = 3;                  // Minimum points in a voxel (and its neighborhood) to be processed
    int normalNeighborVoxels = 1;               // Radius (in voxels) of the neighborhood used for covariance/normal estimation
    float minNormalDot = 0.90f;                 // Minimum dot product cos(theta) between adjacent normals to connect (0..1)
    float maxCurvature = 0.15f;                 // Maximum surface variation (curvature) for a voxel to seed/grow (1.0 disables)
    int minClusterPoints = 10;                  // Minimum total points in a region (smaller ones marked noise)
    int maxClusterPoints = -1;                  // Maximum total points in a region (-1 for unlimited)
};

// Surface Normal & Geometric Region Growing
// Estimates a local surface normal + curvature per active voxel via PCA of its neighborhood
// points, then grows regions across adjacent voxels whose normals are aligned (n1 . n2 >= cos(theta)).
// Extracts planar and geometric structures (walls, floors, obstacles) in O(N + V) time.
class RegionGrowingClustering {
public:
    explicit RegionGrowingClustering(const RegionGrowingParams& params);
    RegionGrowingClustering(float epsilon, float minNormalDot = 0.90f, int minPointsPerVoxel = 3);

    // Runs Surface Normal & Geometric Region Growing on the provided points.
    // Sets points[i].clusterID (-1 for noise, >= 0 for region ID).
    // Returns the total number of regions found.
    int fit(std::vector<Point>& points);

    const RegionGrowingParams& getParams() const { return params; }
    void setParams(const RegionGrowingParams& p) { params = p; }
    const VoxelGrid& getGrid() const { return grid; }
    VoxelGrid& getGrid() { return grid; }

    // Returns the estimated local surface (normal/curvature/centroid) of a voxel.
    // Returns nullptr if the voxel is inactive or was not processed.
    const VoxelSurface* getVoxelSurface(const VoxelKey& key) const;

private:
    RegionGrowingParams params;
    VoxelGrid grid;
    std::unordered_map<VoxelKey, VoxelSurface, VoxelHash> voxelSurfaces;

    void computeSurfaceFeatures(const std::vector<Point>& points);
};