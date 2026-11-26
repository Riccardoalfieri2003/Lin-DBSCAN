#include "PointDBSCAN.h"
#include <queue>

PointDBSCAN::PointDBSCAN(float epsilon, int minPts)
    : epsilon(epsilon), minPts(minPts), grid(epsilon) {}

int PointDBSCAN::fit(std::vector<Point>& points) {
    if (points.empty()) {
        return 0;
    }

    grid.build(points);

    int clusterId = 0;
    std::vector<bool> visited(points.size(), false);

    for (size_t i = 0; i < points.size(); ++i) {
        if (visited[i]) {
            continue;
        }
        visited[i] = true;

        std::vector<int> neighbors = grid.getNeighborsWithinDistance(points[i], points, epsilon);

        if (static_cast<int>(neighbors.size()) < minPts) {
            points[i].clusterID = -1; // Noise
        } else {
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
                    points[currIdx].clusterID = clusterId;
                }
            }
            clusterId++;
        }
    }

    return clusterId;
}
