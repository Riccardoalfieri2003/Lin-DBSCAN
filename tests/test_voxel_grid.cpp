#include "VoxelGrid.h"
#include <iostream>
#include <cassert>
#include <cmath>
#include <algorithm>

void testFloorNegativeCoordinates() {
    VoxelGrid grid(1.0f);
    
    // Testing negative coordinates
    VoxelKey kNeg = grid.getVoxelKey(-0.1f, -1.0f, -1.1f);
    assert(kNeg.ix == -1);
    assert(kNeg.iy == -1);
    assert(kNeg.iz == -2);

    // Testing positive coordinates
    VoxelKey kPos = grid.getVoxelKey(0.0f, 0.99f, 1.0f);
    assert(kPos.ix == 0);
    assert(kPos.iy == 0);
    assert(kPos.iz == 1);

    std::cout << "[PASS] testFloorNegativeCoordinates\n";
}

void testNeighborRetrieval() {
    float eps = 1.0f;
    VoxelGrid grid(eps);

    std::vector<Point> points = {
        {0.1f, 0.1f, 0.1f},     // 0: in center voxel (0, 0, 0)
        {0.9f, 0.9f, 0.9f},     // 1: in center voxel (0, 0, 0)
        {1.1f, 0.1f, 0.1f},     // 2: in neighbor voxel (1, 0, 0)
        {-0.5f, -0.5f, -0.5f},  // 3: in neighbor voxel (-1, -1, -1)
        {5.0f, 5.0f, 5.0f}      // 4: far away in voxel (5, 5, 5)
    };

    grid.build(points);

    // Query from point 0
    std::vector<int> candidates = grid.getNeighbors(points[0]);
    // Should include 0, 1, 2, 3 but NOT 4
    assert(std::find(candidates.begin(), candidates.end(), 0) != candidates.end());
    assert(std::find(candidates.begin(), candidates.end(), 1) != candidates.end());
    assert(std::find(candidates.begin(), candidates.end(), 2) != candidates.end());
    assert(std::find(candidates.begin(), candidates.end(), 3) != candidates.end());
    assert(std::find(candidates.begin(), candidates.end(), 4) == candidates.end());

    // Test exact Euclidean distance
    std::vector<int> exactNeighbors = grid.getNeighborsWithinDistance(points[0], points, eps);
    // Point 0 to 0: dist = 0 <= 1 (yes)
    // Point 0 to 1: dist = sqrt(3 * 0.8^2) = 1.385 > 1 (no, candidate in voxel box, but distance > eps)
    // Point 0 to 2: dist = 1.0 <= 1 (yes)
    // Point 0 to 3: dist = sqrt(3 * 0.6^2) = 1.039 > 1 (no)
    assert(std::find(exactNeighbors.begin(), exactNeighbors.end(), 0) != exactNeighbors.end());
    assert(std::find(exactNeighbors.begin(), exactNeighbors.end(), 2) != exactNeighbors.end());
    assert(std::find(exactNeighbors.begin(), exactNeighbors.end(), 1) == exactNeighbors.end());
    assert(std::find(exactNeighbors.begin(), exactNeighbors.end(), 3) == exactNeighbors.end());
    assert(std::find(exactNeighbors.begin(), exactNeighbors.end(), 4) == exactNeighbors.end());

    std::cout << "[PASS] testNeighborRetrieval\n";
}

int main() {
    std::cout << "Running VoxelGrid tests...\n";
    testFloorNegativeCoordinates();
    testNeighborRetrieval();
    std::cout << "All tests passed successfully!\n";
    return 0;
}
