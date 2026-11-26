#include "VoxelDBSCAN.h"
#include <queue>

VoxelDBSCAN::VoxelDBSCAN(float epsilon, int minPts)
    : epsilon(epsilon), minPts(minPts), grid(epsilon) {}

int VoxelDBSCAN::fit(std::vector<Point>& points) {
    if (points.empty()) {
        return 0;
    }

    // Step 1: Construct the voxel grid - O(N)
    grid.build(points);

    // Step 2: Determine core voxels - O(V)
    // A voxel is a core voxel if the total number of points in its 27-neighborhood >= minPts
    auto& voxelMap = grid.getGrid();
    for (auto& [key, cell] : voxelMap) {
        int neighborPoints = 0;
        std::vector<VoxelKey> nKeys = grid.getNeighborVoxelKeys(key, true);
        for (const auto& nk : nKeys) {
            const VoxelCell* nc = grid.getCell(nk);
            if (nc) {
                neighborPoints += static_cast<int>(nc->pointIndices.size());
            }
        }
        cell.isCore = (neighborPoints >= minPts);
        cell.clusterID = -1; // Reset to unclassified / noise
    }

    // Step 3: Voxel-level cluster expansion - O(V)
    int currentCluster = 0;
    for (auto& [key, cell] : voxelMap) {
        if (!cell.isCore || cell.clusterID != -1) {
            continue;
        }

        // Start a new cluster
        cell.clusterID = currentCluster;
        std::queue<VoxelKey> queue;
        queue.push(key);

        while (!queue.empty()) {
            VoxelKey currKey = queue.front();
            queue.pop();

            std::vector<VoxelKey> neighborKeys = grid.getNeighborVoxelKeys(currKey, false);
            for (const auto& nKey : neighborKeys) {
                VoxelCell* nCell = grid.getCell(nKey);
                if (!nCell) continue;

                if (nCell->clusterID == -1) {
                    nCell->clusterID = currentCluster;
                    // Only expand queue through core voxels (border voxels do not expand)
                    if (nCell->isCore) {
                        queue.push(nKey);
                    }
                }
            }
        }
        currentCluster++;
    }

    // Step 4: Map cluster IDs from voxels back to points - O(N)
    for (size_t i = 0; i < points.size(); ++i) {
        VoxelKey k = grid.getVoxelKey(points[i]);
        const VoxelCell* cell = grid.getCell(k);
        points[i].clusterID = cell ? cell->clusterID : -1;
    }

    return currentCluster;
}
