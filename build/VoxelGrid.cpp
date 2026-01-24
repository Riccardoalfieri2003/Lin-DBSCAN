#include "VoxelGrid.h"
#include <cmath>

// Implementation of the Hash logic
std::size_t VoxelHash::operator()(const VoxelKey& k) const {
    // XORing bit-shifted values is a standard high-speed way to hash 3D coords
    return (std::hash<int>()(k.ix) ^ (std::hash<int>()(k.iy) << 1)) ^ (std::hash<int>()(k.iz) << 2);
}

VoxelGrid::VoxelGrid(float epsilon) : voxelSize(epsilon) {}

void VoxelGrid::addPoint(const Point& p, int pointIndex) {
    // Convert float coordinates to integer Voxel coordinates
    int ix = static_cast<int>(std::floor(p.x / voxelSize));
    int iy = static_cast<int>(std::floor(p.y / voxelSize));
    int iz = static_cast<int>(std::floor(p.z / voxelSize));

    grid[{ix, iy, iz}].push_back(pointIndex);
}

// Logic for looking up the 27 cells (Target + 26 Neighbors) would go here...