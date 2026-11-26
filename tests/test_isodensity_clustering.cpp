#include "IsoDensityClustering.h"
#include <iostream>
#include <cassert>
#include <vector>

void testEmptyAndSinglePoint() {
    IsoDensityParams params;
    params.epsilon = 1.0f;
    params.minPointsPerVoxel = 2;
    IsoDensityClustering clusterer(params);

    std::vector<Point> emptyPoints;
    int clusters = clusterer.fit(emptyPoints);
    assert(clusters == 0);

    // Single point in voxel -> density is 1 < minPointsPerVoxel (2) -> must be noise
    std::vector<Point> singlePoint = {{0.5f, 0.5f, 0.0f}};
    clusters = clusterer.fit(singlePoint);
    assert(clusters == 0);
    assert(singlePoint[0].clusterID == -1);

    std::cout << "[PASS] testEmptyAndSinglePoint\n";
}

void testSeparatingTouchingClustersWithDifferentDensities() {
    // Crucial property of Iso-Density clustering:
    // Two spatially touching regions with different density levels are separated!
    IsoDensityParams params;
    params.epsilon = 1.0f;
    params.minPointsPerVoxel = 1;
    params.maxNeighborDensityDiff = 5; // Voxels with |d1 - d2| > 5 will NOT merge
    IsoDensityClustering clusterer(params);

    std::vector<Point> points;

    // High-Density Region: voxel (0, 0, 0) with 20 points
    for (int i = 0; i < 20; ++i) {
        points.push_back({0.1f + i * 0.01f, 0.1f, 0.0f, -1});
    }

    // High-Density Region: adjacent voxel (1, 0, 0) with 20 points
    for (int i = 0; i < 20; ++i) {
        points.push_back({1.1f + i * 0.01f, 0.1f, 0.0f, -1});
    }

    // Low-Density Region: adjacent voxel (2, 0, 0) touching voxel (1, 0, 0), with only 2 points
    points.push_back({2.2f, 0.1f, 0.0f, -1});
    points.push_back({2.5f, 0.1f, 0.0f, -1});

    // Low-Density Region: adjacent voxel (3, 0, 0) with only 2 points
    points.push_back({3.2f, 0.1f, 0.0f, -1});
    points.push_back({3.5f, 0.1f, 0.0f, -1});

    int numClusters = clusterer.fit(points);

    // Should detect 2 distinct clusters despite spatial adjacency:
    // Cluster 1: The high-density voxels (0,0,0) and (1,0,0) with 40 points
    // Cluster 2: The low-density voxels (2,0,0) and (3,0,0) with 4 points
    assert(numClusters == 2);

    int highDensityClusterId = points[0].clusterID;
    int lowDensityClusterId = points[40].clusterID;

    assert(highDensityClusterId >= 0);
    assert(lowDensityClusterId >= 0);
    assert(highDensityClusterId != lowDensityClusterId);

    // Verify all points in high-density voxels share the same cluster ID
    for (int i = 0; i < 40; ++i) {
        assert(points[i].clusterID == highDensityClusterId);
    }

    // Verify all points in low-density voxels share the low-density cluster ID
    for (int i = 40; i < 44; ++i) {
        assert(points[i].clusterID == lowDensityClusterId);
    }

    std::cout << "[PASS] testSeparatingTouchingClustersWithDifferentDensities\n";
}

void testLowDensityNoiseRejection() {
    IsoDensityParams params;
    params.epsilon = 1.0f;
    params.minPointsPerVoxel = 3; // Minimum 3 points per voxel
    params.maxNeighborDensityDiff = 10;
    IsoDensityClustering clusterer(params);

    std::vector<Point> points = {
        // Voxel (0, 0, 0): 4 points (valid)
        {0.1f, 0.1f, 0.0f},
        {0.2f, 0.2f, 0.0f},
        {0.3f, 0.3f, 0.0f},
        {0.4f, 0.4f, 0.0f},

        // Voxel (10, 10, 0): only 1 point (should be noise)
        {10.5f, 10.5f, 0.0f}
    };

    int numClusters = clusterer.fit(points);
    assert(numClusters == 1);

    for (int i = 0; i < 4; ++i) {
        assert(points[i].clusterID == 0);
    }
    assert(points[4].clusterID == -1); // Noise point

    std::cout << "[PASS] testLowDensityNoiseRejection\n";
}

int main() {
    std::cout << "Running Iso-Density (Density-Similarity) Clustering tests...\n";
    testEmptyAndSinglePoint();
    testSeparatingTouchingClustersWithDifferentDensities();
    testLowDensityNoiseRejection();
    std::cout << "All Iso-Density Clustering tests passed successfully!\n";
    return 0;
}
