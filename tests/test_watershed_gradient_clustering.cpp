#include "WatershedGradientClustering.h"
#include <iostream>
#include <cassert>
#include <vector>

void testEmptyAndSinglePoint() {
    WatershedParams params;
    params.epsilon = 1.0f;
    params.minPointsPerVoxel = 2;
    params.minPeakDensity = 2;
    WatershedGradientClustering clusterer(params);

    std::vector<Point> emptyPoints;
    int clusters = clusterer.fit(emptyPoints);
    assert(clusters == 0);

    // Single point: voxel point count 1 < minPointsPerVoxel 2 -> noise
    std::vector<Point> singlePoint = {{0.5f, 0.5f, 0.0f}};
    clusters = clusterer.fit(singlePoint);
    assert(clusters == 0);
    assert(singlePoint[0].clusterID == -1);

    // Single point with minPointsPerVoxel=1, but minPeakDensity=5 -> noise
    params.minPointsPerVoxel = 1;
    params.minPeakDensity = 5;
    clusterer.setParams(params);
    clusters = clusterer.fit(singlePoint);
    assert(clusters == 0);
    assert(singlePoint[0].clusterID == -1);

    // Single point with minPointsPerVoxel=1 and minPeakDensity=1 -> valid cluster
    params.minPeakDensity = 1;
    clusterer.setParams(params);
    clusters = clusterer.fit(singlePoint);
    assert(clusters == 1);
    assert(singlePoint[0].clusterID == 0);

    std::cout << "[PASS] testEmptyAndSinglePoint\n";
}

void testSeparatingTouchingClustersViaGradient() {
    // The signature capability of Watershed Gradient Clustering:
    // Two spatially touching clusters with distinct density peaks separated by a density valley.
    // Classical DBSCAN / Occupancy merges them because they touch.
    // Watershed climbs uphill towards the respective local peaks, separating them cleanly!
    WatershedParams params;
    params.epsilon = 1.0f;
    params.minPointsPerVoxel = 1;
    params.minPeakDensity = 10;
    params.densityMode = WatershedDensityMode::VoxelPointCount;
    WatershedGradientClustering clusterer(params);

    std::vector<Point> points;

    // Peak A: voxel (0, 0, 0) with 30 points
    for (int i = 0; i < 30; ++i) {
        points.push_back({0.1f + i * 0.01f, 0.1f, 0.0f, -1});
    }

    // Slope A: voxel (1, 0, 0) with 15 points
    for (int i = 0; i < 15; ++i) {
        points.push_back({1.1f + i * 0.01f, 0.1f, 0.0f, -1});
    }

    // Valley / Saddle: voxel (2, 0, 0) touching both sides with only 3 points
    for (int i = 0; i < 3; ++i) {
        points.push_back({2.1f + i * 0.01f, 0.1f, 0.0f, -1});
    }

    // Slope B: voxel (3, 0, 0) with 15 points
    for (int i = 0; i < 15; ++i) {
        points.push_back({3.1f + i * 0.01f, 0.1f, 0.0f, -1});
    }

    // Peak B: voxel (4, 0, 0) with 30 points
    for (int i = 0; i < 30; ++i) {
        points.push_back({4.1f + i * 0.01f, 0.1f, 0.0f, -1});
    }

    int numClusters = clusterer.fit(points);

    // Watershed gradient traversal should detect exactly 2 clusters
    assert(numClusters == 2);

    int clusterA = points[0].clusterID;       // Center of Peak A
    int clusterB = points[92].clusterID;      // Center of Peak B (index: 30 + 15 + 3 + 15 + 29 = 92)

    assert(clusterA >= 0);
    assert(clusterB >= 0);
    assert(clusterA != clusterB);

    // All points in Peak A (indices 0..29) and Slope A (indices 30..44) must belong to Cluster A
    for (int i = 0; i < 45; ++i) {
        assert(points[i].clusterID == clusterA);
    }

    // All points in Slope B (indices 48..62) and Peak B (indices 63..92) must belong to Cluster B
    for (int i = 48; i < 93; ++i) {
        assert(points[i].clusterID == clusterB);
    }

    // Check detected peaks
    const auto& peaks = clusterer.getPeaks();
    assert(peaks.size() == 2);

    std::cout << "[PASS] testSeparatingTouchingClustersViaGradient\n";
}

void testFlatPeakPlateauHandling() {
    // When a peak is flat (multiple adjacent voxels sharing identical maximal density),
    // they must be merged into a single peak component and not fractured into multiple clusters.
    WatershedParams params;
    params.epsilon = 1.0f;
    params.minPointsPerVoxel = 1;
    params.minPeakDensity = 10;
    params.densityMode = WatershedDensityMode::VoxelPointCount;
    WatershedGradientClustering clusterer(params);

    std::vector<Point> points;

    // Flat Peak: voxel (0, 0, 0) and voxel (1, 0, 0) each have 20 points
    for (int i = 0; i < 20; ++i) {
        points.push_back({0.1f + i * 0.01f, 0.1f, 0.0f, -1});
    }
    for (int i = 0; i < 20; ++i) {
        points.push_back({1.1f + i * 0.01f, 0.1f, 0.0f, -1});
    }

    // Surrounding lower density: voxel (2, 0, 0) with 5 points
    for (int i = 0; i < 5; ++i) {
        points.push_back({2.1f + i * 0.01f, 0.1f, 0.0f, -1});
    }

    int numClusters = clusterer.fit(points);
    assert(numClusters == 1);

    for (const auto& pt : points) {
        assert(pt.clusterID == 0);
    }

    assert(clusterer.getPeaks().size() == 1);

    std::cout << "[PASS] testFlatPeakPlateauHandling\n";
}

void testNoiseRejectionAndMinClusterPoints() {
    WatershedParams params;
    params.epsilon = 1.0f;
    params.minPointsPerVoxel = 2; // Voxel with 1 point is ignored
    params.minPeakDensity = 5;    // Peak must have density >= 5
    params.minClusterPoints = 10; // Cluster must have at least 10 points
    WatershedGradientClustering clusterer(params);

    std::vector<Point> points;

    // Cluster 1: 15 points in voxel (0, 0, 0) -> valid
    for (int i = 0; i < 15; ++i) {
        points.push_back({0.1f + i * 0.01f, 0.1f, 0.0f, -1});
    }

    // Small bump: 3 points in voxel (10, 10, 0) -> peak density 3 < 5 -> noise
    for (int i = 0; i < 3; ++i) {
        points.push_back({10.1f + i * 0.01f, 10.1f, 0.0f, -1});
    }

    // Single point: in voxel (20, 20, 0) -> points 1 < 2 -> noise
    points.push_back({20.5f, 20.5f, 0.0f, -1});

    int numClusters = clusterer.fit(points);
    assert(numClusters == 1);

    for (int i = 0; i < 15; ++i) {
        assert(points[i].clusterID == 0);
    }
    for (int i = 15; i < 19; ++i) {
        assert(points[i].clusterID == -1);
    }

    std::cout << "[PASS] testNoiseRejectionAndMinClusterPoints\n";
}

void testSaddleDropBasinMerging() {
    // Two adjacent peaks with a shallow valley:
    // Peak 1: density 20
    // Saddle: density 18
    // Peak 2: density 19
    // Saddle drop for lower peak (19) is 19 - 18 = 1.
    // If minSaddleDrop = 5, the drop is < 5, so basins should merge!
    // If minSaddleDrop = 0, basins should stay separate!
    WatershedParams params;
    params.epsilon = 1.0f;
    params.minPointsPerVoxel = 1;
    params.minPeakDensity = 10;
    params.densityMode = WatershedDensityMode::VoxelPointCount;
    params.minSaddleDrop = 0; // Disabled
    WatershedGradientClustering clusterer(params);

    std::vector<Point> points;
    // Peak 1 at (0, 0, 0): 20 points
    for (int i = 0; i < 20; ++i) points.push_back({0.1f + i * 0.01f, 0.1f, 0.0f, -1});
    // Saddle at (1, 0, 0): 18 points
    for (int i = 0; i < 18; ++i) points.push_back({1.1f + i * 0.01f, 0.1f, 0.0f, -1});
    // Peak 2 at (2, 0, 0): 19 points
    for (int i = 0; i < 19; ++i) points.push_back({2.1f + i * 0.01f, 0.1f, 0.0f, -1});

    // Without saddle merging, they form 2 separate clusters
    int numClusters = clusterer.fit(points);
    assert(numClusters == 2);

    // Now enable saddle merging with threshold = 5
    params.minSaddleDrop = 5;
    clusterer.setParams(params);
    numClusters = clusterer.fit(points);
    // Drop is 19 - 18 = 1 < 5 -> Merged into 1 cluster!
    assert(numClusters == 1);

    std::cout << "[PASS] testSaddleDropBasinMerging\n";
}

int main() {
    std::cout << "Running Density-Peak / Watershed Gradient Clustering tests...\n";
    testEmptyAndSinglePoint();
    testSeparatingTouchingClustersViaGradient();
    testFlatPeakPlateauHandling();
    testNoiseRejectionAndMinClusterPoints();
    testSaddleDropBasinMerging();
    std::cout << "All Density-Peak / Watershed Gradient Clustering tests passed successfully!\n";
    return 0;
}
