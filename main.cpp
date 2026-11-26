#include <iostream>
#include <vector>
#include <queue>
#include "VoxelGrid.h"

// Run DBSCAN clustering using the VoxelGrid for O(1) expected neighborhood lookups
void runDBSCAN(std::vector<Point>& points, float epsilon, int minPts) {
    VoxelGrid grid(epsilon);
    grid.build(points);

    int clusterId = 0;
    std::vector<bool> visited(points.size(), false);

    for (size_t i = 0; i < points.size(); ++i) {
        if (visited[i]) {
            continue;
        }
        visited[i] = true;

        std::vector<int> neighbors = grid.getNeighborsWithinDistance(points[i], points, epsilon);

        // Core point check
        if (static_cast<int>(neighbors.size()) < minPts) {
            points[i].clusterID = -1; // Noise
        } else {
            // Start a new cluster
            points[i].clusterID = clusterId;
            std::queue<int> queue;
            for (int neighborIdx : neighbors) {
                if (neighborIdx != static_cast<int>(i)) {
                    queue.push(neighborIdx);
                }
            }

            while (!queue.empty()) {
                int currIdx = queue.front();
                queue.pop();

                if (!visited[currIdx]) {
                    visited[currIdx] = true;
                    points[currIdx].clusterID = clusterId;

                    std::vector<int> currNeighbors = grid.getNeighborsWithinDistance(points[currIdx], points, epsilon);
                    if (static_cast<int>(currNeighbors.size()) >= minPts) {
                        for (int nextIdx : currNeighbors) {
                            queue.push(nextIdx);
                        }
                    }
                } else if (points[currIdx].clusterID == -1) {
                    // Previously marked as noise, now border point
                    points[currIdx].clusterID = clusterId;
                }
            }
            clusterId++;
        }
    }

    std::cout << "DBSCAN finished. Identified " << clusterId << " cluster(s).\n";
}

int main() {
    std::cout << "Lin-DBSCAN Voxelization Demo\n";

    // Create sample points: two distinct clusters and some noise
    std::vector<Point> points = {
        // Cluster 0 (around origin)
        {0.0f, 0.0f, 0.0f},
        {0.1f, 0.2f, 0.0f},
        {0.2f, 0.1f, 0.1f},
        {0.0f, 0.1f, 0.2f},

        // Cluster 1 (around (10, 10, 10))
        {10.0f, 10.0f, 10.0f},
        {10.1f, 10.2f, 10.0f},
        {10.2f, 10.1f, 10.1f},
        {10.0f, 10.1f, 10.2f},

        // Noise
        {50.0f, 50.0f, 50.0f}
    };

    float epsilon = 0.5f;
    int minPts = 3;

    runDBSCAN(points, epsilon, minPts);

    for (size_t i = 0; i < points.size(); ++i) {
        std::cout << "Point " << i << " (" << points[i].x << ", " << points[i].y << ", " << points[i].z
                  << ") -> Cluster: " << points[i].clusterID << "\n";
    }

    return 0;
}
