#include "OccupancyClusterExtraction.h"
#include <iostream>
#include <cassert>
#include <vector>

void testEmptyAndSinglePoint() {
    OccupancyParams params;
    params.epsilon = 1.0f;
    params.minPointsPerVoxel = 2;
    OccupancyClusterExtraction clusterer(params);

    std::vector<Point> empty;
    assert(clusterer.fit(empty) == 0);

    // 1 point in a voxel when minPointsPerVoxel = 2 -> marked as noise (-1)
    std::vector<Point> single = {{0.5f, 0.5f, 0.5f}};
    assert(clusterer.fit(single) == 0);
    assert(single[0].clusterID == -1);

    std::cout << "[PASS] testEmptyAndSinglePoint\n";
}

void testConnectivityModes() {
    // Two diagonally adjacent voxels: (0, 0, 0) and (1, 1, 0)
    // They share an edge, but NO face.
    std::vector<Point> points = {
        {0.2f, 0.2f, 0.0f}, // in voxel (0, 0, 0)
        {1.2f, 1.2f, 0.0f}  // in voxel (1, 1, 0)
    };

    // Case A: 26-Connected (face, edge, or vertex sharing connects them)
    {
        OccupancyParams params;
        params.epsilon = 1.0f;
        params.minPointsPerVoxel = 1;
        params.adjacency = AdjacencyType::TwentySixConnected;
        OccupancyClusterExtraction clusterer(params);

        std::vector<Point> pts = points;
        int numClusters = clusterer.fit(pts);
        assert(numClusters == 1);
        assert(pts[0].clusterID == 0);
        assert(pts[1].clusterID == 0);
    }

    // Case B: 6-Connected (face sharing only: diagonal voxels do NOT connect)
    {
        OccupancyParams params;
        params.epsilon = 1.0f;
        params.minPointsPerVoxel = 1;
        params.adjacency = AdjacencyType::SixConnected;
        OccupancyClusterExtraction clusterer(params);

        std::vector<Point> pts = points;
        int numClusters = clusterer.fit(pts);
        assert(numClusters == 2);
        assert(pts[0].clusterID != pts[1].clusterID);
        assert(pts[0].clusterID >= 0);
        assert(pts[1].clusterID >= 0);
    }

    std::cout << "[PASS] testConnectivityModes\n";
}

void testClusterSizeFilters() {
    // Cluster 1: 5 points
    // Cluster 2: 2 points
    std::vector<Point> points = {
        // Cluster 1 (around origin)
        {0.1f, 0.1f, 0.0f},
        {0.2f, 0.2f, 0.0f},
        {0.3f, 0.3f, 0.0f},
        {0.4f, 0.4f, 0.0f},
        {0.5f, 0.5f, 0.0f},

        // Cluster 2 (far away)
        {50.1f, 50.1f, 0.0f},
        {50.2f, 50.2f, 0.0f}
    };

    OccupancyParams params;
    params.epsilon = 1.0f;
    params.minPointsPerVoxel = 1;
    params.minClusterPoints = 4; // Cluster 2 (2 points) should be filtered out!
    OccupancyClusterExtraction clusterer(params);

    int numClusters = clusterer.fit(points);
    assert(numClusters == 1);

    // Cluster 1 points valid
    for (int i = 0; i < 5; ++i) {
        assert(points[i].clusterID == 0);
    }
    // Cluster 2 points filtered to noise (-1)
    assert(points[5].clusterID == -1);
    assert(points[6].clusterID == -1);

    std::cout << "[PASS] testClusterSizeFilters\n";
}

int main() {
    std::cout << "Running Occupancy Connected-Components Clustering tests...\n";
    testEmptyAndSinglePoint();
    testConnectivityModes();
    testClusterSizeFilters();
    std::cout << "All Occupancy Connected-Components tests passed successfully!\n";
    return 0;
}
