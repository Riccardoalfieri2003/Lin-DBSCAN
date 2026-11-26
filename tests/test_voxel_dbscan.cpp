#include "VoxelDBSCAN.h"
#include <iostream>
#include <cassert>
#include <vector>
#include <set>

void testEmptyAndSinglePoint() {
    VoxelDBSCAN dbscan(1.0f, 3);

    std::vector<Point> emptyPoints;
    int clusters = dbscan.fit(emptyPoints);
    assert(clusters == 0);

    std::vector<Point> singlePoint = {{0.0f, 0.0f, 0.0f}};
    clusters = dbscan.fit(singlePoint);
    assert(clusters == 0);
    assert(singlePoint[0].clusterID == -1);

    std::cout << "[PASS] testEmptyAndSinglePoint\n";
}

void testTwoSeparateClustersWithNoise() {
    float eps = 1.0f;
    int minPts = 3;
    VoxelDBSCAN dbscan(eps, minPts);

    std::vector<Point> points = {
        // Cluster A
        {0.0f, 0.0f, 0.0f},
        {0.2f, 0.1f, 0.0f},
        {0.1f, 0.3f, 0.1f},

        // Cluster B (far away)
        {20.0f, 20.0f, 20.0f},
        {20.1f, 20.0f, 20.1f},
        {20.2f, 20.2f, 20.0f},

        // Outlier Noise
        {100.0f, 100.0f, 100.0f}
    };

    int numClusters = dbscan.fit(points);
    assert(numClusters == 2);

    // Cluster A points should share the same cluster ID >= 0
    assert(points[0].clusterID >= 0);
    assert(points[0].clusterID == points[1].clusterID);
    assert(points[1].clusterID == points[2].clusterID);

    // Cluster B points should share the same cluster ID >= 0
    assert(points[3].clusterID >= 0);
    assert(points[3].clusterID == points[4].clusterID);
    assert(points[4].clusterID == points[5].clusterID);

    // Cluster A and Cluster B must have different cluster IDs
    assert(points[0].clusterID != points[3].clusterID);

    // Outlier must be noise (-1)
    assert(points[6].clusterID == -1);

    std::cout << "[PASS] testTwoSeparateClustersWithNoise\n";
}

void testBorderVoxelInclusion() {
    float eps = 1.0f;
    int minPts = 3;
    VoxelDBSCAN dbscan(eps, minPts);

    // 3 points in voxel (0, 0, 0) -> makes it a core voxel
    // 1 point in voxel (1, 0, 0) -> border voxel adjacent to core voxel
    std::vector<Point> points = {
        {0.1f, 0.1f, 0.1f},
        {0.2f, 0.2f, 0.2f},
        {0.3f, 0.3f, 0.3f},
        {1.1f, 0.1f, 0.1f}
    };

    int numClusters = dbscan.fit(points);
    assert(numClusters == 1);
    assert(points[0].clusterID == 0);
    assert(points[1].clusterID == 0);
    assert(points[2].clusterID == 0);
    assert(points[3].clusterID == 0); // Border point included in cluster

    std::cout << "[PASS] testBorderVoxelInclusion\n";
}

int main() {
    std::cout << "Running Voxel-Level DBSCAN tests...\n";
    testEmptyAndSinglePoint();
    testTwoSeparateClustersWithNoise();
    testBorderVoxelInclusion();
    std::cout << "All Voxel-Level DBSCAN tests passed successfully!\n";
    return 0;
}
