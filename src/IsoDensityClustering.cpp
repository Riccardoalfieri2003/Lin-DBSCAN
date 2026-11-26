#include "IsoDensityClustering.h"
#include <queue>
#include <cmath>
#include <algorithm>

IsoDensityClustering::IsoDensityClustering(const IsoDensityParams& params)
    : params(params), grid(params.epsilon) {}

IsoDensityClustering::IsoDensityClustering(float epsilon, int maxNeighborDensityDiff, int minPointsPerVoxel)
    : grid(epsilon) {
    params.epsilon = epsilon;
    params.maxNeighborDensityDiff = maxNeighborDensityDiff;
    params.minPointsPerVoxel = minPointsPerVoxel;
}

bool IsoDensityClustering::areDensitiesCompatible(int d1, int d2, int seedDensity) const {
    // 1. Absolute neighbor-to-neighbor density difference
    if (params.maxNeighborDensityDiff >= 0) {
        if (std::abs(d1 - d2) > params.maxNeighborDensityDiff) {
            return false;
        }
    }

    // 2. Relative density ratio
    if (params.minDensityRatio > 0.0f) {
        float minD = static_cast<float>(std::min(d1, d2));
        float maxD = static_cast<float>(std::max(d1, d2));
        if (maxD > 0.0f && (minD / maxD) < params.minDensityRatio) {
            return false;
        }
    }

    // 3. Cluster drift control: check against seed density if configured
    if (params.maxClusterDensityDiff >= 0 && seedDensity >= 0) {
        if (std::abs(d2 - seedDensity) > params.maxClusterDensityDiff) {
            return false;
        }
    }

    return true;
}

int IsoDensityClustering::fit(std::vector<Point>& points) {
    if (points.empty()) {
        return 0;
    }

    // Step 1: Build the voxel grid - O(N)
    grid.clear();
    grid = VoxelGrid(params.epsilon);
    grid.build(points);

    auto& voxelMap = grid.getGrid();
    for (auto& pair : voxelMap) {
        pair.second.clusterID = -1;
    }

    // Step 2: Voxel graph traversal using density compatibility - O(V)
    int currentCluster = 0;

    for (auto& pair : voxelMap) {
        VoxelCell& startCell = pair.second;
        int startDensity = static_cast<int>(startCell.pointIndices.size());

        // Skip voxels below minimum density threshold or already assigned
        if (startDensity < params.minPointsPerVoxel || startCell.clusterID != -1) {
            continue;
        }

        // Initialize new cluster
        startCell.clusterID = currentCluster;
        int seedDensity = startDensity;

        std::queue<VoxelKey> queue;
        queue.push(pair.first);

        int totalClusterPoints = startDensity;
        std::vector<VoxelKey> clusterVoxels;
        clusterVoxels.push_back(pair.first);

        while (!queue.empty()) {
            VoxelKey currKey = queue.front();
            queue.pop();

            VoxelCell* currCell = grid.getCell(currKey);
            if (!currCell) continue;
            int currDensity = static_cast<int>(currCell->pointIndices.size());

            std::vector<VoxelKey> neighborKeys = grid.getNeighborVoxelKeys(currKey, false);
            for (const auto& nKey : neighborKeys) {
                VoxelCell* nCell = grid.getCell(nKey);
                if (!nCell) continue;

                if (nCell->clusterID == -1) {
                    int nDensity = static_cast<int>(nCell->pointIndices.size());
                    if (nDensity < params.minPointsPerVoxel) {
                        continue;
                    }

                    if (areDensitiesCompatible(currDensity, nDensity, seedDensity)) {
                        nCell->clusterID = currentCluster;
                        totalClusterPoints += nDensity;
                        clusterVoxels.push_back(nKey);
                        queue.push(nKey);
                    }
                }
            }
        }

        // Validate cluster size constraint
        if (totalClusterPoints < params.minClusterPoints) {
            for (const auto& vKey : clusterVoxels) {
                VoxelCell* vCell = grid.getCell(vKey);
                if (vCell) {
                    vCell->clusterID = -1;
                }
            }
        } else {
            currentCluster++;
        }
    }

    // Step 3: Map voxel cluster assignments back to individual points - O(N)
    for (size_t i = 0; i < points.size(); ++i) {
        VoxelKey k = grid.getVoxelKey(points[i]);
        const VoxelCell* cell = grid.getCell(k);
        points[i].clusterID = cell ? cell->clusterID : -1;
    }

    return currentCluster;
}
