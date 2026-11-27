#include "RegionGrowingClustering.h"
#include <iostream>
#include <cassert>
#include <vector>
#include <map>
#include <algorithm>
#include <cmath>
#include <random>

namespace {

// Helper to generate a planar patch of points on z = z0 with small in-plane jitter.
// Because the surface is flat, the smallest covariance eigenvector (normal) is (0,0,1).
std::vector<Point> makePlane(float z0, float x0, float y0, int n, unsigned int seed) {
    std::vector<Point> pts;
    std::mt19937 rng(seed);
    std::uniform_real_distribution<float> jitter(-0.05f, 0.05f);
    for (int i = 0; i < n; ++i) {
        float x = x0 + jitter(rng) * 20.0f;
        float y = y0 + jitter(rng) * 20.0f;
        pts.push_back({x, y, z0, -1});
    }
    return pts;
}

} // namespace

void testEmptyAndSinglePoint() {
    RegionGrowingParams params;
    params.epsilon = 1.0f;
    params.minPointsPerVoxel = 2;
    params.minClusterPoints = 2;
    RegionGrowingClustering clusterer(params);

    std::vector<Point> emptyPoints;
    int clusters = clusterer.fit(emptyPoints);
    assert(clusters == 0);

    // Single point: 1 < minPointsPerVoxel 2 -> noise
    std::vector<Point> singlePoint = {{0.5f, 0.5f, 0.0f}};
    clusters = clusterer.fit(singlePoint);
    assert(clusters == 0);
    assert(singlePoint[0].clusterID == -1);

    std::cout << "[PASS] testEmptyAndSinglePoint\n";
}

void testCoplanarRegionGrowing() {
    // A single flat surface patch: region growing should merge all points into one cluster.
    RegionGrowingParams params;
    params.epsilon = 2.0f;
    params.minPointsPerVoxel = 3;
    params.normalNeighborVoxels = 1;
    params.minNormalDot = 0.90f;
    params.maxCurvature = 0.20f;
    params.minClusterPoints = 10;
    RegionGrowingClustering clusterer(params);

    std::vector<Point> points = makePlane(0.0f, 0.0f, 0.0f, 200, 1);

    int numClusters = clusterer.fit(points);
    assert(numClusters == 1);
    for (const auto& pt : points) {
        assert(pt.clusterID == 0);
    }

    // Verify the estimated normal is (approximately) the plane normal (0, 0, 1)
    const auto& grid = clusterer.getGrid();
    bool checkedNormal = false;
    for (const auto& pair : grid.getGrid()) {
        const VoxelSurface* surf = clusterer.getVoxelSurface(pair.first);
        if (surf) {
            float dot = std::fabs(surf->normal[2]);
            assert(dot > 0.99f); // normal aligned with z-axis
            checkedNormal = true;
            break;
        }
    }
    assert(checkedNormal);

    std::cout << "[PASS] testCoplanarRegionGrowing\n";
}

void testPerpendicularPlanesSeparated() {
    // Two perpendicular planes (z=0 horizontal, x=0 vertical) separated by a gap.
    // Their normals differ by 90 degrees, so region growing must keep them separate.
    // Points are grid-sampled at 0.8*epsilon spacing so every occupied voxel gets
    // enough points and the result is deterministic.
    RegionGrowingParams params;
    params.epsilon = 2.0f;
    params.minPointsPerVoxel = 3;
    params.normalNeighborVoxels = 1;
    params.minNormalDot = 0.90f;
    params.maxCurvature = 0.20f;
    params.minClusterPoints = 10;
    RegionGrowingClustering clusterer(params);

    std::vector<Point> points;
    const float step = 0.7f; // < epsilon, so each voxel gets ~(2/0.7)^2 ≈ 8 points

    int horizStart = 0;
    // Horizontal plane z=0 spanning x in [4, 20], y in [0, 20] (gap from vertical)
    for (float x = 4.0f; x <= 20.0f; x += step) {
        for (float y = 0.0f; y <= 20.0f; y += step) {
            points.push_back({x, y, 0.0f, -1});
        }
    }
    int vertStart = static_cast<int>(points.size());
    // Vertical plane x=0 spanning y in [0, 20], z in [4, 20] (gap from horizontal)
    for (float y = 0.0f; y <= 20.0f; y += step) {
        for (float z = 4.0f; z <= 20.0f; z += step) {
            points.push_back({0.0f, y, z, -1});
        }
    }

    int numClusters = clusterer.fit(points);
    assert(numClusters == 2);

    // Find the most common cluster ID among each plane's interior points (skip noise).
    auto dominantCluster = [&](int start, int end) -> int {
        std::map<int, int> freq;
        for (int i = start; i < end; ++i) {
            if (points[i].clusterID >= 0) freq[points[i].clusterID]++;
        }
        return freq.empty() ? -1 : std::max_element(freq.begin(), freq.end(),
            [](const auto& a, const auto& b){ return a.second < b.second; })->first;
    };

    int cHoriz = dominantCluster(horizStart, vertStart);
    int cVert  = dominantCluster(vertStart, static_cast<int>(points.size()));
    assert(cHoriz >= 0 && cVert >= 0);
    assert(cHoriz != cVert);

    std::cout << "[PASS] testPerpendicularPlanesSeparated\n";
}

void testCurvatureRejectsScatteredNoise() {
    // A big flat plane plus a compact 3D blob (high curvature) far away.
    // The blob must not be absorbed into the plane region (and is rejected as noise).
    RegionGrowingParams params;
    params.epsilon = 2.0f;
    params.minPointsPerVoxel = 3;
    params.normalNeighborVoxels = 1;
    params.minNormalDot = 0.90f;
    params.maxCurvature = 0.10f;
    params.minClusterPoints = 10;
    RegionGrowingClustering clusterer(params);

    std::vector<Point> points = makePlane(0.0f, 0.0f, 0.0f, 200, 3);

    int planeStart = static_cast<int>(points.size());

    // Isotropic 3D Gaussian blob centered at (30, 30, 30) with std 2.0 -> high curvature
    {
        std::mt19937 rng(99);
        std::normal_distribution<float> gauss(30.0f, 2.0f);
        for (int i = 0; i < 120; ++i) {
            points.push_back({gauss(rng), gauss(rng), gauss(rng), -1});
        }
    }

    int numClusters = clusterer.fit(points);

    // The plane is a valid single region; the scattered blob is not planar enough to seed/grow.
    assert(numClusters == 1);

    for (int i = 0; i < planeStart; ++i) {
        assert(points[i].clusterID == 0);
    }
    for (int i = planeStart; i < static_cast<int>(points.size()); ++i) {
        assert(points[i].clusterID == -1);
    }

    std::cout << "[PASS] testCurvatureRejectsScatteredNoise\n";
}

void testMinClusterPointsFiltering() {
    // A tiny planar patch below minClusterPoints must be rejected as noise.
    RegionGrowingParams params;
    params.epsilon = 2.0f;
    params.minPointsPerVoxel = 3;
    params.normalNeighborVoxels = 1;
    params.minNormalDot = 0.90f;
    params.maxCurvature = 0.20f;
    params.minClusterPoints = 100; // patch has far fewer points
    RegionGrowingClustering clusterer(params);

    std::vector<Point> points = makePlane(0.0f, 0.0f, 0.0f, 30, 5);

    int numClusters = clusterer.fit(points);
    assert(numClusters == 0);
    for (const auto& pt : points) {
        assert(pt.clusterID == -1);
    }

    std::cout << "[PASS] testMinClusterPointsFiltering\n";
}

int main() {
    std::cout << "Running Surface Normal & Geometric Region Growing tests...\n";
    testEmptyAndSinglePoint();
    testCoplanarRegionGrowing();
    testPerpendicularPlanesSeparated();
    testCurvatureRejectsScatteredNoise();
    testMinClusterPointsFiltering();
    std::cout << "All Surface Normal & Geometric Region Growing tests passed successfully!\n";
    return 0;
}