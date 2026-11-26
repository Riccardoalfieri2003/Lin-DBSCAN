#include "VoxelGrid.h"
#include <cmath>
#include <stdexcept>

VoxelGrid::VoxelGrid(float epsilon) : voxelSize(epsilon) {
    if (epsilon <= 0.0f) {
        throw std::invalid_argument("Voxel size (epsilon) must be positive.");
    }
}

VoxelKey VoxelGrid::getVoxelKey(float x, float y, float z) const {
    return {
        static_cast<int>(std::floor(x / voxelSize)),
        static_cast<int>(std::floor(y / voxelSize)),
        static_cast<int>(std::floor(z / voxelSize))
    };
}

VoxelKey VoxelGrid::getVoxelKey(const Point& p) const {
    return getVoxelKey(p.x, p.y, p.z);
}

void VoxelGrid::addPoint(const Point& p, int pointIndex) {
    VoxelKey key = getVoxelKey(p);
    grid[key].pointIndices.push_back(pointIndex);
}

void VoxelGrid::build(const std::vector<Point>& points) {
    clear();
    for (int i = 0; i < static_cast<int>(points.size()); ++i) {
        addPoint(points[i], i);
    }
}

void VoxelGrid::clear() {
    grid.clear();
}

std::vector<int> VoxelGrid::getNeighbors(const Point& p) const {
    std::vector<int> candidates;
    VoxelKey center = getVoxelKey(p);

    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                VoxelKey neighborKey{center.ix + dx, center.iy + dy, center.iz + dz};
                auto it = grid.find(neighborKey);
                if (it != grid.end()) {
                    candidates.insert(candidates.end(),
                                     it->second.pointIndices.begin(),
                                     it->second.pointIndices.end());
                }
            }
        }
    }

    return candidates;
}

std::vector<int> VoxelGrid::getNeighborsWithinDistance(const Point& p, const std::vector<Point>& allPoints, float maxDist) const {
    if (maxDist < 0.0f) {
        maxDist = voxelSize;
    }

    std::vector<int> candidates = getNeighbors(p);
    std::vector<int> exactNeighbors;
    float maxDistSq = maxDist * maxDist;

    for (int idx : candidates) {
        const Point& q = allPoints[idx];
        float dx = p.x - q.x;
        float dy = p.y - q.y;
        float dz = p.z - q.z;
        if ((dx * dx + dy * dy + dz * dz) <= maxDistSq) {
            exactNeighbors.push_back(idx);
        }
    }

    return exactNeighbors;
}

std::vector<VoxelKey> VoxelGrid::getOccupiedVoxelKeys() const {
    std::vector<VoxelKey> keys;
    keys.reserve(grid.size());
    for (const auto& pair : grid) {
        keys.push_back(pair.first);
    }
    return keys;
}

std::vector<VoxelKey> VoxelGrid::getNeighborVoxelKeys(const VoxelKey& center, bool includeSelf) const {
    std::vector<VoxelKey> neighbors;
    neighbors.reserve(includeSelf ? 27 : 26);
    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                if (!includeSelf && dx == 0 && dy == 0 && dz == 0) {
                    continue;
                }
                neighbors.push_back({center.ix + dx, center.iy + dy, center.iz + dz});
            }
        }
    }
    return neighbors;
}

const VoxelCell* VoxelGrid::getCell(const VoxelKey& key) const {
    auto it = grid.find(key);
    return (it != grid.end()) ? &(it->second) : nullptr;
}

VoxelCell* VoxelGrid::getCell(const VoxelKey& key) {
    auto it = grid.find(key);
    return (it != grid.end()) ? &(it->second) : nullptr;
}