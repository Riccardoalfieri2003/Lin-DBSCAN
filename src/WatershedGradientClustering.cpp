#include "WatershedGradientClustering.h"
#include <queue>
#include <cmath>
#include <algorithm>
#include <functional>
#include <map>

WatershedGradientClustering::WatershedGradientClustering(const WatershedParams& params)
    : params(params), grid(params.epsilon) {}

WatershedGradientClustering::WatershedGradientClustering(float epsilon, int minPeakDensity, int minPointsPerVoxel)
    : grid(epsilon) {
    params.epsilon = epsilon;
    params.minPeakDensity = minPeakDensity;
    params.minPointsPerVoxel = minPointsPerVoxel;
}

int WatershedGradientClustering::getVoxelDensity(const VoxelKey& key) const {
    auto it = voxelDensities.find(key);
    return (it != voxelDensities.end()) ? it->second : -1;
}

void WatershedGradientClustering::computeDensities() {
    voxelDensities.clear();

    const auto& voxelMap = grid.getGrid();

    for (const auto& pair : voxelMap) {
        const VoxelKey& key = pair.first;
        const VoxelCell& cell = pair.second;
        int pts = static_cast<int>(cell.pointIndices.size());

        // Skip voxels below minimum point occupancy
        if (pts < params.minPointsPerVoxel) {
            continue;
        }

        if (params.densityMode == WatershedDensityMode::VoxelPointCount) {
            voxelDensities[key] = pts;
        } else {
            // NeighborhoodSmoothed: sum across 27-neighborhood (central voxel + 26 neighbors)
            int sum = 0;
            std::vector<VoxelKey> neighbors = grid.getNeighborVoxelKeys(key, true);
            for (const auto& nKey : neighbors) {
                const VoxelCell* nCell = grid.getCell(nKey);
                if (nCell) {
                    sum += static_cast<int>(nCell->pointIndices.size());
                }
            }
            voxelDensities[key] = sum;
        }
    }
}

int WatershedGradientClustering::fit(std::vector<Point>& points) {
    peaks.clear();
    if (points.empty()) {
        return 0;
    }

    // Step 1: Voxelize point cloud - O(N)
    grid.clear();
    grid = VoxelGrid(params.epsilon);
    grid.build(points);

    // Compute discrete densities for all active voxels - O(V)
    computeDensities();

    auto& voxelMap = grid.getGrid();
    for (auto& pair : voxelMap) {
        pair.second.clusterID = -1;
    }

    if (voxelDensities.empty()) {
        for (auto& pt : points) {
            pt.clusterID = -1;
        }
        return 0;
    }

    // Step 2: Compute local discrete density gradients across 26-neighborhood - O(V)
    // Find uphill parent pointing in the direction of steepest positive gradient
    std::unordered_map<VoxelKey, VoxelKey, VoxelHash> parent;
    std::queue<VoxelKey> queue;

    for (const auto& pair : voxelDensities) {
        const VoxelKey& u = pair.first;
        int du = pair.second;

        float bestGrad = 0.0f;
        int bestNeighborDensity = -1;
        VoxelKey bestNeighbor;
        bool foundHigher = false;

        std::vector<VoxelKey> neighbors = grid.getNeighborVoxelKeys(u, false);
        for (const auto& v : neighbors) {
            auto it = voxelDensities.find(v);
            if (it == voxelDensities.end()) continue;
            int dv = it->second;

            if (dv > du) {
                float grad = 0.0f;
                if (params.useSteepestAscent) {
                    float dx = static_cast<float>(v.ix - u.ix);
                    float dy = static_cast<float>(v.iy - u.iy);
                    float dz = static_cast<float>(v.iz - u.iz);
                    float dist = std::sqrt(dx * dx + dy * dy + dz * dz);
                    grad = static_cast<float>(dv - du) / dist;
                } else {
                    grad = static_cast<float>(dv - du);
                }

                if (!foundHigher || grad > bestGrad ||
                    (std::abs(grad - bestGrad) < 1e-6f && dv > bestNeighborDensity) ||
                    (std::abs(grad - bestGrad) < 1e-6f && dv == bestNeighborDensity && v < bestNeighbor)) {
                    bestGrad = grad;
                    bestNeighborDensity = dv;
                    bestNeighbor = v;
                    foundHigher = true;
                }
            }
        }

        if (foundHigher && bestGrad > 0.0f) {
            parent[u] = bestNeighbor;
            queue.push(u);
        }
    }

    // Step 3: Equal-density plateau / shoulder resolution - O(V)
    // Propagate downhill paths along flat plateaus that lead towards higher peaks
    while (!queue.empty()) {
        VoxelKey v = queue.front();
        queue.pop();
        int dv = voxelDensities[v];

        std::vector<VoxelKey> neighbors = grid.getNeighborVoxelKeys(v, false);
        for (const auto& u : neighbors) {
            if (voxelDensities.find(u) == voxelDensities.end()) continue;
            if (parent.find(u) == parent.end()) {
                int du = voxelDensities[u];
                if (du == dv) {
                    parent[u] = v;
                    queue.push(u);
                }
            }
        }
    }

    // Step 4: True Peak Plateaus (Local Density Maxima) - O(V)
    // Voxels that cannot reach any strictly higher density anywhere form local peaks.
    // Connect adjacent peak plateau voxels into single canonical maxima components.
    std::unordered_map<VoxelKey, int, VoxelHash> plateauID;
    std::vector<std::vector<VoxelKey>> plateauComponents;

    for (const auto& pair : voxelDensities) {
        const VoxelKey& u = pair.first;
        if (parent.find(u) != parent.end()) continue;
        if (plateauID.find(u) != plateauID.end()) continue;

        int compIdx = static_cast<int>(plateauComponents.size());
        plateauComponents.emplace_back();
        std::vector<VoxelKey>& comp = plateauComponents.back();

        std::queue<VoxelKey> pQueue;
        pQueue.push(u);
        plateauID[u] = compIdx;
        int plateauDensity = pair.second;

        while (!pQueue.empty()) {
            VoxelKey curr = pQueue.front();
            pQueue.pop();
            comp.push_back(curr);

            std::vector<VoxelKey> neighbors = grid.getNeighborVoxelKeys(curr, false);
            for (const auto& n : neighbors) {
                if (parent.find(n) != parent.end()) continue;
                if (plateauID.find(n) != plateauID.end()) continue;
                auto it = voxelDensities.find(n);
                if (it != voxelDensities.end() && it->second == plateauDensity) {
                    plateauID[n] = compIdx;
                    pQueue.push(n);
                }
            }
        }

        // Canonical representative for the plateau: lowest VoxelKey
        VoxelKey repKey = comp[0];
        for (size_t i = 1; i < comp.size(); ++i) {
            if (comp[i] < repKey) {
                repKey = comp[i];
            }
        }

        for (const auto& w : comp) {
            parent[w] = repKey;
        }
    }

    // Step 5: Assign initial cluster IDs to valid local density peaks - O(V)
    std::unordered_map<VoxelKey, int, VoxelHash> peakClusterID;
    int nextClusterID = 0;

    for (const auto& comp : plateauComponents) {
        VoxelKey repKey = comp[0];
        for (size_t i = 1; i < comp.size(); ++i) {
            if (comp[i] < repKey) {
                repKey = comp[i];
            }
        }

        int peakDensity = voxelDensities[repKey];
        if (peakDensity >= params.minPeakDensity) {
            peakClusterID[repKey] = nextClusterID++;
        } else {
            peakClusterID[repKey] = -1; // Noise peak: below minPeakDensity
        }
    }

    // Step 6: Uphill Gradient Traversal & Watershed Basin Assignment - O(V)
    // Follow uphill path from every active voxel until reaching its local peak
    std::unordered_map<VoxelKey, int, VoxelHash> voxelCluster;

    for (const auto& pair : voxelDensities) {
        const VoxelKey& u = pair.first;
        VoxelKey curr = u;
        std::vector<VoxelKey> path;

        while (parent.find(curr) != parent.end() && !(parent[curr] == curr)) {
            path.push_back(curr);
            curr = parent[curr];
        }

        int cId = (peakClusterID.find(curr) != peakClusterID.end()) ? peakClusterID[curr] : -1;
        voxelCluster[curr] = cId;
        for (const auto& k : path) {
            parent[k] = curr; // Path compression
            voxelCluster[k] = cId;
        }
        voxelCluster[u] = cId;
    }

    // Step 7: Optional Saddle Drop / Basin Merging - O(V)
    if (params.minSaddleDrop > 0 && nextClusterID > 1) {
        std::vector<int> dsu(nextClusterID);
        for (int i = 0; i < nextClusterID; ++i) dsu[i] = i;

        std::vector<int> clusterPeakDensity(nextClusterID, 0);
        for (const auto& pair : peakClusterID) {
            if (pair.second >= 0) {
                clusterPeakDensity[pair.second] = voxelDensities[pair.first];
            }
        }

        std::function<int(int)> findRoot = [&](int i) -> int {
            if (dsu[i] == i) return i;
            return dsu[i] = findRoot(dsu[i]);
        };

        auto unionClusters = [&](int c1, int c2) {
            int r1 = findRoot(c1);
            int r2 = findRoot(c2);
            if (r1 != r2) {
                dsu[r2] = r1;
                clusterPeakDensity[r1] = std::max(clusterPeakDensity[r1], clusterPeakDensity[r2]);
            }
        };

        // Find highest saddle density between adjacent clusters
        std::map<std::pair<int, int>, int> maxSaddle;
        for (const auto& pair : voxelCluster) {
            int c1 = pair.second;
            if (c1 < 0) continue;
            const VoxelKey& u = pair.first;
            int du = voxelDensities[u];

            std::vector<VoxelKey> neighbors = grid.getNeighborVoxelKeys(u, false);
            for (const auto& v : neighbors) {
                auto it = voxelCluster.find(v);
                if (it == voxelCluster.end()) continue;
                int c2 = it->second;
                if (c2 < 0 || c1 == c2) continue;

                int dv = voxelDensities[v];
                int s = std::min(du, dv);
                int lowC = std::min(c1, c2);
                int highC = std::max(c1, c2);
                maxSaddle[{lowC, highC}] = std::max(maxSaddle[{lowC, highC}], s);
            }
        }

        for (const auto& entry : maxSaddle) {
            int c1 = entry.first.first;
            int c2 = entry.first.second;
            int s = entry.second;

            int r1 = findRoot(c1);
            int r2 = findRoot(c2);
            if (r1 == r2) continue;

            int p1 = clusterPeakDensity[r1];
            int p2 = clusterPeakDensity[r2];
            int lowerPeak = std::min(p1, p2);
            int saddleDrop = lowerPeak - s;

            if (saddleDrop < params.minSaddleDrop) {
                unionClusters(r1, r2);
            }
        }

        for (auto& pair : voxelCluster) {
            if (pair.second >= 0) {
                pair.second = findRoot(pair.second);
            }
        }
    }

    // Step 8: Cluster Size Constraint & Consecutive Relabeling - O(V)
    std::unordered_map<int, int> clusterPointCounts;
    for (const auto& pair : voxelMap) {
        auto it = voxelCluster.find(pair.first);
        if (it != voxelCluster.end() && it->second >= 0) {
            clusterPointCounts[it->second] += static_cast<int>(pair.second.pointIndices.size());
        }
    }

    std::unordered_map<int, int> clusterRemap;
    int finalClusterCount = 0;
    for (const auto& pair : clusterPointCounts) {
        if (pair.second >= params.minClusterPoints) {
            clusterRemap[pair.first] = finalClusterCount++;
        }
    }

    for (auto& pair : voxelMap) {
        auto it = voxelCluster.find(pair.first);
        if (it != voxelCluster.end() && it->second >= 0) {
            auto remapIt = clusterRemap.find(it->second);
            if (remapIt != clusterRemap.end()) {
                pair.second.clusterID = remapIt->second;
            } else {
                pair.second.clusterID = -1; // Filtered by minClusterPoints
            }
        } else {
            pair.second.clusterID = -1;
        }
    }

    // Step 9: Map voxel cluster assignments back to individual points - O(N)
    for (size_t i = 0; i < points.size(); ++i) {
        VoxelKey k = grid.getVoxelKey(points[i]);
        const VoxelCell* cell = grid.getCell(k);
        points[i].clusterID = cell ? cell->clusterID : -1;
    }

    // Step 10: Record final detected peaks
    std::unordered_map<int, bool> recordedCluster;
    for (const auto& comp : plateauComponents) {
        VoxelKey repKey = comp[0];
        for (size_t i = 1; i < comp.size(); ++i) {
            if (comp[i] < repKey) {
                repKey = comp[i];
            }
        }

        const VoxelCell* cell = grid.getCell(repKey);
        if (cell && cell->clusterID >= 0) {
            if (!recordedCluster[cell->clusterID]) {
                peaks.push_back({repKey, voxelDensities[repKey], cell->clusterID});
                recordedCluster[cell->clusterID] = true;
            }
        }
    }

    std::sort(peaks.begin(), peaks.end(), [](const DensityPeak& a, const DensityPeak& b) {
        return a.clusterID < b.clusterID;
    });

    return finalClusterCount;
}
