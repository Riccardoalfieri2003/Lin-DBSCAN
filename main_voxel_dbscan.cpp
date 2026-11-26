#include <iostream>
#include <vector>
#include "VoxelDBSCAN.h"

int main() {
    std::cout << "========================================\n";
    std::cout << "   Lin-DBSCAN: Voxel-Level DBSCAN Demo  \n";
    std::cout << "========================================\n";

    // Create sample points: two distinct clusters and some noise
    std::vector<Point> points = {
        // Cluster 0 (dense points around origin)
        {0.0f, 0.0f, 0.0f},
        {0.1f, 0.2f, 0.0f},
        {0.2f, 0.1f, 0.1f},
        {0.0f, 0.1f, 0.2f},

        // Cluster 1 (dense points around (10, 10, 10))
        {10.0f, 10.0f, 10.0f},
        {10.1f, 10.2f, 10.0f},
        {10.2f, 10.1f, 10.1f},
        {10.0f, 10.1f, 10.2f},

        // Noise points (isolated in space)
        {50.0f, 50.0f, 50.0f},
        {-30.0f, 20.0f, 5.0f}
    };

    float epsilon = 0.5f;
    int minPts = 3;

    VoxelDBSCAN clusterer(epsilon, minPts);
    int numClusters = clusterer.fit(points);

    const VoxelGrid& grid = clusterer.getGrid();
    std::cout << "Voxel Size (Epsilon): " << clusterer.getEpsilon() << "\n";
    std::cout << "MinPts:               " << clusterer.getMinPts() << "\n";
    std::cout << "Total Points:         " << points.size() << "\n";
    std::cout << "Occupied Voxels:      " << grid.numVoxels() << "\n";
    std::cout << "Clusters Identified:  " << numClusters << "\n\n";

    std::cout << "Point Clustering Results:\n";
    for (size_t i = 0; i < points.size(); ++i) {
        std::cout << "  Point " << i << " (" << points[i].x << ", " << points[i].y << ", " << points[i].z
                  << ") -> " << (points[i].clusterID == -1 ? "NOISE" : "Cluster " + std::to_string(points[i].clusterID))
                  << "\n";
    }

    return 0;
}
