#include "RegionGrowingClustering.h"
#include <queue>
#include <cmath>
#include <algorithm>

namespace {

// Smallest-eigenvalue eigenvector of a symmetric 3x3 matrix via the Jacobi rotation method.
// On input, a holds the covariance matrix (row-major 3x3). On output, a is overwritten.
// Returns the eigenvector corresponding to the smallest eigenvalue through smallestEval.
void smallestEigenvectorSymmetric3x3(float a[3][3], float eigenvector[3], float& smallestEval) {
    float v[3][3] = {{1.0f, 0.0f, 0.0f},
                     {0.0f, 1.0f, 0.0f},
                     {0.0f, 0.0f, 1.0f}};

    // Iterative Jacobi sweeps to diagonalize the symmetric matrix
    for (int sweep = 0; sweep < 32; ++sweep) {
        // Find the largest off-diagonal magnitude
        float off = std::fabs(a[0][1]) + std::fabs(a[0][2]) + std::fabs(a[1][2]);
        if (off < 1e-12f) {
            break;
        }

        for (int p = 0; p < 2; ++p) {
            for (int q = p + 1; q < 3; ++q) {
                if (std::fabs(a[p][q]) < 1e-15f) {
                    continue;
                }

                float theta = (a[q][q] - a[p][p]) / (2.0f * a[p][q]);
                float t = (theta >= 0.0f ? 1.0f : -1.0f) /
                          (std::fabs(theta) + std::sqrt(theta * theta + 1.0f));
                float c = 1.0f / std::sqrt(t * t + 1.0f);
                float s = t * c;

                // Apply rotation to A
                float app = a[p][p];
                float aqq = a[q][q];
                float apq = a[p][q];
                a[p][p] = c * c * app - 2.0f * s * c * apq + s * s * aqq;
                a[q][q] = s * s * app + 2.0f * s * c * apq + c * c * aqq;
                a[p][q] = a[q][p] = 0.0f;

                for (int r = 0; r < 3; ++r) {
                    if (r != p && r != q) {
                        float arp = a[r][p];
                        float arq = a[r][q];
                        a[r][p] = a[p][r] = c * arp - s * arq;
                        a[r][q] = a[q][r] = s * arp + c * arq;
                    }
                }

                // Accumulate rotation into eigenvector matrix V
                for (int r = 0; r < 3; ++r) {
                    float vrp = v[r][p];
                    float vrq = v[r][q];
                    v[r][p] = c * vrp - s * vrq;
                    v[r][q] = s * vrp + c * vrq;
                }
            }
        }
    }

    // Identify the smallest diagonal eigenvalue
    int minIdx = 0;
    smallestEval = a[0][0];
    for (int i = 1; i < 3; ++i) {
        if (a[i][i] < smallestEval) {
            smallestEval = a[i][i];
            minIdx = i;
        }
    }

    eigenvector[0] = v[0][minIdx];
    eigenvector[1] = v[1][minIdx];
    eigenvector[2] = v[2][minIdx];

    // Normalize
    float norm = std::sqrt(eigenvector[0] * eigenvector[0] +
                           eigenvector[1] * eigenvector[1] +
                           eigenvector[2] * eigenvector[2]);
    if (norm > 1e-12f) {
        eigenvector[0] /= norm;
        eigenvector[1] /= norm;
        eigenvector[2] /= norm;
    } else {
        eigenvector[0] = 0.0f;
        eigenvector[1] = 0.0f;
        eigenvector[2] = 1.0f;
    }
}

} // namespace

RegionGrowingClustering::RegionGrowingClustering(const RegionGrowingParams& params)
    : params(params), grid(params.epsilon) {}

RegionGrowingClustering::RegionGrowingClustering(float epsilon, float minNormalDot, int minPointsPerVoxel)
    : grid(epsilon) {
    params.epsilon = epsilon;
    params.minNormalDot = minNormalDot;
    params.minPointsPerVoxel = minPointsPerVoxel;
}

const VoxelSurface* RegionGrowingClustering::getVoxelSurface(const VoxelKey& key) const {
    auto it = voxelSurfaces.find(key);
    return (it != voxelSurfaces.end()) ? &(it->second) : nullptr;
}

void RegionGrowingClustering::computeSurfaceFeatures(const std::vector<Point>& points) {
    voxelSurfaces.clear();

    const auto& voxelMap = grid.getGrid();
    const int radius = std::max(0, params.normalNeighborVoxels);

    for (const auto& pair : voxelMap) {
        const VoxelKey& key = pair.first;
        int ownPoints = static_cast<int>(pair.second.pointIndices.size());

        if (ownPoints < params.minPointsPerVoxel) {
            continue;
        }

        // Gather neighborhood points within +/- radius voxels (inclusive cube stencil)
        double cx = 0.0, cy = 0.0, cz = 0.0;
        std::vector<int> neighborPointIndices;
        neighborPointIndices.reserve(ownPoints * (radius > 0 ? 27 : 1));

        for (int dx = -radius; dx <= radius; ++dx) {
            for (int dy = -radius; dy <= radius; ++dy) {
                for (int dz = -radius; dz <= radius; ++dz) {
                    VoxelKey nKey{key.ix + dx, key.iy + dy, key.iz + dz};
                    const VoxelCell* nCell = grid.getCell(nKey);
                    if (!nCell) continue;
                    for (int idx : nCell->pointIndices) {
                        neighborPointIndices.push_back(idx);
                        cx += points[idx].x;
                        cy += points[idx].y;
                        cz += points[idx].z;
                    }
                }
            }
        }

        int totalPts = static_cast<int>(neighborPointIndices.size());
        if (totalPts < params.minPointsPerVoxel) {
            continue;
        }

        cx /= totalPts;
        cy /= totalPts;
        cz /= totalPts;

        // Compute the 3x3 covariance matrix about the neighborhood centroid
        float cov[3][3] = {{0.0f, 0.0f, 0.0f},
                           {0.0f, 0.0f, 0.0f},
                           {0.0f, 0.0f, 0.0f}};

        for (int idx : neighborPointIndices) {
            float dx = points[idx].x - static_cast<float>(cx);
            float dy = points[idx].y - static_cast<float>(cy);
            float dz = points[idx].z - static_cast<float>(cz);
            cov[0][0] += dx * dx;
            cov[0][1] += dx * dy;
            cov[0][2] += dx * dz;
            cov[1][1] += dy * dy;
            cov[1][2] += dy * dz;
            cov[2][2] += dz * dz;
        }

        float invN = 1.0f / static_cast<float>(totalPts);
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                cov[r][c] *= invN;
            }
        }
        cov[1][0] = cov[0][1];
        cov[2][0] = cov[0][2];
        cov[2][1] = cov[1][2];

        // Smallest eigenvector = surface normal; curvature = lambda0 / trace(cov)
        float normal[3];
        float smallestEval = 0.0f;
        smallestEigenvectorSymmetric3x3(cov, normal, smallestEval);

        float trace = cov[0][0] + cov[1][1] + cov[2][2];
        float curvature = (trace > 1e-12f)
                              ? std::max(0.0f, smallestEval / trace)
                              : 1.0f;

        VoxelSurface surface;
        surface.normal = {normal[0], normal[1], normal[2]};
        surface.centroid = {static_cast<float>(cx), static_cast<float>(cy), static_cast<float>(cz)};
        surface.curvature = std::min(1.0f, curvature);
        surface.pointCount = totalPts;

        voxelSurfaces[key] = surface;
    }
}

int RegionGrowingClustering::fit(std::vector<Point>& points) {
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

    // Step 2: Estimate per-voxel surface normal & curvature via local PCA - O(N + V)
    computeSurfaceFeatures(points);

    // Step 3: Region growing over normal-aligned adjacent voxels - O(V)
    int currentCluster = 0;

    for (auto& pair : voxelMap) {
        VoxelCell& startCell = pair.second;
        if (startCell.clusterID != -1) {
            continue;
        }

        auto startIt = voxelSurfaces.find(pair.first);
        // Only smooth (low-curvature) voxels with a valid normal can seed a region
        if (startIt == voxelSurfaces.end() || startIt->second.curvature > params.maxCurvature) {
            continue;
        }

        startCell.clusterID = currentCluster;
        std::queue<VoxelKey> queue;
        queue.push(pair.first);

        int totalClusterPoints = static_cast<int>(startCell.pointIndices.size());
        std::vector<VoxelKey> clusterVoxels;
        clusterVoxels.push_back(pair.first);

        while (!queue.empty()) {
            VoxelKey currKey = queue.front();
            queue.pop();

            const VoxelSurface* currSurf = getVoxelSurface(currKey);
            if (!currSurf) continue;

            std::vector<VoxelKey> neighborKeys = grid.getNeighborVoxelKeys(currKey, false);
            for (const auto& nKey : neighborKeys) {
                VoxelCell* nCell = grid.getCell(nKey);
                if (!nCell || nCell->clusterID != -1) continue;

                const VoxelSurface* nSurf = getVoxelSurface(nKey);
                if (!nSurf) continue;

                // Curvature gate: do not grow across rough/scattered voxels
                if (nSurf->curvature > params.maxCurvature) continue;

                // Normal alignment gate: adjacent normals must be sufficiently parallel
                float dot = currSurf->normal[0] * nSurf->normal[0] +
                            currSurf->normal[1] * nSurf->normal[1] +
                            currSurf->normal[2] * nSurf->normal[2];
                dot = std::fabs(dot); // Normals are sign-ambiguous (oriented surface)

                if (dot >= params.minNormalDot) {
                    nCell->clusterID = currentCluster;
                    totalClusterPoints += static_cast<int>(nCell->pointIndices.size());
                    clusterVoxels.push_back(nKey);
                    queue.push(nKey);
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

    // Step 4: Assign region labels back to points - O(N)
    for (size_t i = 0; i < points.size(); ++i) {
        VoxelKey k = grid.getVoxelKey(points[i]);
        const VoxelCell* cell = grid.getCell(k);
        points[i].clusterID = cell ? cell->clusterID : -1;
    }

    return currentCluster;
}