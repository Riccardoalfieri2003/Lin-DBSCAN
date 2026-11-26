#include "OccupancyClusterExtraction.h"
#include <queue>
#include <cmath>

OccupancyClusterExtraction::OccupancyClusterExtraction(const OccupancyParams& params)
    : params(params), grid(params.epsilon) {}

OccupancyClusterExtraction::OccupancyClusterExtraction(float epsilon, int minPointsPerVoxel, AdjacencyType adjacency)
    : grid(epsilon) {
    params.epsilon = epsilon;
    params.minPointsPerVoxel = minPointsPerVoxel;
    params.adjacency = adjacency;
}

std::vector<VoxelKey> OccupancyClusterExtraction::getConnectedNeighborKeys(const VoxelKey& center) const {
    std::vector<VoxelKey> neighbors;

    if (params.adjacency == AdjacencyType::SixConnected) {
        // Face-sharing only (6 in 3D: +-1 along each primary axis)
        neighbors.reserve(6);
        neighbors.push_back({center.ix + 1, center.iy, center.iz});
        neighbors.push_back({center.ix - 1, center.iy, center.iz});
        neighbors.push_back({center.ix, center.iy + 1, center.iz});
        neighbors.push_back({center.ix, center.iy - 1, center.iz});
        neighbors.push_back({center.ix, center.iy, center.iz + 1});
        neighbors.push_back({center.ix, center.iy, center.iz - 1});
    } else {
        // Full 26-connectivity (face, edge, vertex sharing)
        neighbors = grid.getNeighborVoxelKeys(center, false);
    }

    return neighbors;
}

int OccupancyClusterExtraction::fit(std::vector<Point>& points) {
    if (points.empty()) {
        return 0;
    }

    // Step 1: Voxelize the point cloud - O(N)
    grid.clear();
    grid = VoxelGrid(params.epsilon);
    grid.build(points);

    auto& voxelMap = grid.getGrid();
    for (auto& pair : voxelMap) {
        pair.second.clusterID = -1;
    }

    // Step 2: Connected-components graph search on occupied voxels - O(V)
    int currentCluster = 0;

    for (auto& pair : voxelMap) {
        VoxelCell& startCell = pair.second;
        int pointCount = static_cast<int>(startCell.pointIndices.size());

        // Skip voxels that do not meet minimum occupancy or are already labeled
        if (pointCount < params.minPointsPerVoxel || startCell.clusterID != -1) {
            continue;
        }

        // Initialize new component
        startCell.clusterID = currentCluster;
        std::queue<VoxelKey> queue;
        queue.push(pair.first);

        int totalClusterPoints = pointCount;
        std::vector<VoxelKey> clusterVoxels;
        clusterVoxels.push_back(pair.first);

        while (!queue.empty()) {
            VoxelKey currKey = queue.front();
            queue.pop();

            std::vector<VoxelKey> neighborKeys = getConnectedNeighborKeys(currKey);
            for (const auto& nKey : neighborKeys) {
                VoxelCell* nCell = grid.getCell(nKey);
                if (!nCell) continue;

                if (nCell->clusterID == -1) {
                    int nPoints = static_cast<int>(nCell->pointIndices.size());
                    if (nPoints >= params.minPointsPerVoxel) {
                        nCell->clusterID = currentCluster;
                        totalClusterPoints += nPoints;
                        clusterVoxels.push_back(nKey);
                        queue.push(nKey);
                    }
                }
            }
        }

        // Apply cluster size constraints (minClusterPoints, maxClusterPoints)
        bool isValid = (totalClusterPoints >= params.minClusterPoints);
        if (params.maxClusterPoints > 0 && totalClusterPoints > params.maxClusterPoints) {
            isValid = false;
        }

        if (!isValid) {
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

    // Step 3: Assign cluster labels back to points - O(N)
    for (size_t i = 0; i < points.size(); ++i) {
        VoxelKey k = grid.getVoxelKey(points[i]);
        const VoxelCell* cell = grid.getCell(k);
        points[i].clusterID = cell ? cell->clusterID : -1;
    }

    return currentCluster;
}
