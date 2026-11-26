#include "PointDBSCAN.h"
#include <iostream>
#include <cassert>
#include <vector>

void testPointDBSCANBasic() {
    float eps = 1.0f;
    int minPts = 3;
    PointDBSCAN dbscan(eps, minPts);

    std::vector<Point> points = {
        // Cluster 0
        {0.0f, 0.0f, 0.0f},
        {0.2f, 0.1f, 0.0f},
        {0.1f, 0.2f, 0.1f},

        // Cluster 1
        {15.0f, 15.0f, 15.0f},
        {15.1f, 15.2f, 15.0f},
        {15.2f, 15.1f, 15.1f},

        // Noise
        {80.0f, 80.0f, 80.0f}
    };

    int clusters = dbscan.fit(points);
    assert(clusters == 2);
    assert(points[0].clusterID == points[1].clusterID);
    assert(points[1].clusterID == points[2].clusterID);

    assert(points[3].clusterID == points[4].clusterID);
    assert(points[4].clusterID == points[5].clusterID);

    assert(points[0].clusterID != points[3].clusterID);
    assert(points[6].clusterID == -1);

    std::cout << "[PASS] testPointDBSCANBasic\n";
}

int main() {
    std::cout << "Running Point-Level DBSCAN tests...\n";
    testPointDBSCANBasic();
    std::cout << "All Point-Level DBSCAN tests passed successfully!\n";
    return 0;
}
