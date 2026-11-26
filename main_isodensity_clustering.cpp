#include <iostream>
#include <vector>
#include <string>
#include <random>
#include <chrono>
#include <iomanip>
#include <map>
#include <cstdio>
#include <cstdlib>
#include "IsoDensityClustering.h"

struct Config {
    int numPoints = 1200;
    int dimensions = 2; // 2 or 3
    float epsilon = 1.5f;

    // Iso-Density specific parameters
    int minPointsPerVoxel = 2;
    int maxNeighborDensityDiff = 8;
    float minDensityRatio = 0.0f;
    int maxClusterDensityDiff = -1;
    int minClusterPoints = 10;

    // Boundaries of the space
    float minX = -40.0f;
    float maxX = 40.0f;
    float minY = -40.0f;
    float maxY = 40.0f;
    float minZ = -40.0f;
    float maxZ = 40.0f;

    // Synthetic data configuration
    int numClusters = 3;
    float clusterStd = 2.0f;
    float noiseRatio = 0.10f;
    unsigned int seed = 42;

    bool showPlot = true;
};

void printHelp(const char* progName) {
    std::cout << "Usage: " << progName << " [options]\n\n"
              << "Iso-Density Clustering Options:\n"
              << "  -n, --points <int>             Total points to generate (default: 1200)\n"
              << "  -d, --dim <2|3>                Dimensions (default: 2)\n"
              << "  -e, --epsilon <float>          Voxel size (default: 1.5)\n"
              << "      --min-voxel-pts <int>      Minimum points per valid voxel (default: 2)\n"
              << "      --max-diff <int>           Max |rho(u) - rho(v)| between adjacent voxels (default: 8)\n"
              << "      --min-ratio <float>        Min density ratio min(d1, d2)/max(d1, d2) [0.0 - 1.0] (default: 0.0)\n"
              << "      --max-cluster-diff <int>   Max density difference from seed voxel (default: -1 / disabled)\n"
              << "      --min-cluster-pts <int>    Minimum total points in a cluster (default: 10)\n"
              << "  -b, --bounds <min> <max>       Symmetric spatial bounds (e.g. -b -50 50)\n"
              << "      --min-x / --max-x <float>  X axis boundaries\n"
              << "      --min-y / --max-y <float>  Y axis boundaries\n"
              << "      --min-z / --max-z <float>  Z axis boundaries (3D only)\n"
              << "  -k, --clusters <int>           Number of distinct cluster centers (default: 3)\n"
              << "      --cluster-std <float>      Standard deviation of clusters (default: 2.0)\n"
              << "      --noise <float>            Fraction of uniform background noise (default: 0.1)\n"
              << "      --seed <int>               Random seed (default: 42)\n"
              << "      --no-plot                  Do not display 2D visualization window\n"
              << "  -h, --help                     Display this help message\n\n"
              << "Examples:\n"
              << "  " << progName << " -d 2 -n 1500 -e 1.2 --max-diff 6\n"
              << "  " << progName << " -d 3 -n 5000 -e 2.0 --max-diff 10 -b -60 60\n";
}

bool parseArgs(int argc, char* argv[], Config& config) {
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];

        if (arg == "-h" || arg == "--help") {
            printHelp(argv[0]);
            return false;
        } else if ((arg == "-n" || arg == "--points") && i + 1 < argc) {
            config.numPoints = std::stoi(argv[++i]);
        } else if ((arg == "-d" || arg == "--dim") && i + 1 < argc) {
            config.dimensions = std::stoi(argv[++i]);
            if (config.dimensions != 2 && config.dimensions != 3) {
                std::cerr << "Error: Only 2 or 3 dimensions are supported.\n";
                return false;
            }
        } else if ((arg == "-e" || arg == "--epsilon") && i + 1 < argc) {
            config.epsilon = std::stof(argv[++i]);
        } else if (arg == "--min-voxel-pts" && i + 1 < argc) {
            config.minPointsPerVoxel = std::stoi(argv[++i]);
        } else if (arg == "--max-diff" && i + 1 < argc) {
            config.maxNeighborDensityDiff = std::stoi(argv[++i]);
        } else if (arg == "--min-ratio" && i + 1 < argc) {
            config.minDensityRatio = std::stof(argv[++i]);
        } else if (arg == "--max-cluster-diff" && i + 1 < argc) {
            config.maxClusterDensityDiff = std::stoi(argv[++i]);
        } else if (arg == "--min-cluster-pts" && i + 1 < argc) {
            config.minClusterPoints = std::stoi(argv[++i]);
        } else if ((arg == "-b" || arg == "--bounds") && i + 2 < argc) {
            float minVal = std::stof(argv[++i]);
            float maxVal = std::stof(argv[++i]);
            config.minX = config.minY = config.minZ = minVal;
            config.maxX = config.maxY = config.maxZ = maxVal;
        } else if (arg == "--min-x" && i + 1 < argc) {
            config.minX = std::stof(argv[++i]);
        } else if (arg == "--max-x" && i + 1 < argc) {
            config.maxX = std::stof(argv[++i]);
        } else if (arg == "--min-y" && i + 1 < argc) {
            config.minY = std::stof(argv[++i]);
        } else if (arg == "--max-y" && i + 1 < argc) {
            config.maxY = std::stof(argv[++i]);
        } else if (arg == "--min-z" && i + 1 < argc) {
            config.minZ = std::stof(argv[++i]);
        } else if (arg == "--max-z" && i + 1 < argc) {
            config.maxZ = std::stof(argv[++i]);
        } else if ((arg == "-k" || arg == "--clusters") && i + 1 < argc) {
            config.numClusters = std::max(1, std::stoi(argv[++i]));
        } else if (arg == "--cluster-std" && i + 1 < argc) {
            config.clusterStd = std::stof(argv[++i]);
        } else if (arg == "--noise" && i + 1 < argc) {
            config.noiseRatio = std::stof(argv[++i]);
        } else if (arg == "--seed" && i + 1 < argc) {
            config.seed = static_cast<unsigned int>(std::stoul(argv[++i]));
        } else if (arg == "--no-plot") {
            config.showPlot = false;
        } else {
            std::cerr << "Unknown option: " << arg << "\n";
            return false;
        }
    }
    return true;
}

// Generate multi-density synthetic data to demonstrate iso-density separation
std::vector<Point> generateMultiDensityData(const Config& config) {
    std::mt19937 rng(config.seed);
    std::vector<Point> points;
    points.reserve(config.numPoints);

    int noiseCount = static_cast<int>(config.numPoints * config.noiseRatio);
    int clusterPointsTotal = config.numPoints - noiseCount;

    // Distribute centers
    float marginX = (config.maxX - config.minX) * 0.2f;
    float marginY = (config.maxY - config.minY) * 0.2f;
    float marginZ = (config.maxZ - config.minZ) * 0.2f;

    std::uniform_real_distribution<float> distX(config.minX + marginX, config.maxX - marginX);
    std::uniform_real_distribution<float> distY(config.minY + marginY, config.maxY - marginY);
    std::uniform_real_distribution<float> distZ(config.minZ + marginZ, config.maxZ - marginZ);

    struct Center { float x, y, z; float stdDev; int pointCount; };
    std::vector<Center> centers;

    // Create clusters with deliberately different density regimes (tight/dense vs sparse/spread)
    for (int i = 0; i < config.numClusters; ++i) {
        float cx = distX(rng);
        float cy = distY(rng);
        float cz = (config.dimensions == 3) ? distZ(rng) : 0.0f;

        // Alternate between high density (tight stdDev) and medium density (wider stdDev)
        float stdDev = (i % 2 == 0) ? (config.clusterStd * 0.6f) : (config.clusterStd * 1.5f);
        int count = clusterPointsTotal / config.numClusters;
        centers.push_back({cx, cy, cz, stdDev, count});
    }

    for (const auto& c : centers) {
        std::normal_distribution<float> gauss(0.0f, c.stdDev);
        for (int p = 0; p < c.pointCount; ++p) {
            float px = c.x + gauss(rng);
            float py = c.y + gauss(rng);
            float pz = (config.dimensions == 3) ? (c.z + gauss(rng)) : 0.0f;
            points.push_back({px, py, pz, -1});
        }
    }

    // Uniform noise
    std::uniform_real_distribution<float> noiseX(config.minX, config.maxX);
    std::uniform_real_distribution<float> noiseY(config.minY, config.maxY);
    std::uniform_real_distribution<float> noiseZ(config.minZ, config.maxZ);

    for (int i = 0; i < noiseCount; ++i) {
        float nx = noiseX(rng);
        float ny = noiseY(rng);
        float nz = (config.dimensions == 3) ? noiseZ(rng) : 0.0f;
        points.push_back({nx, ny, nz, -1});
    }

    return points;
}

void plot2DIsoDensity(const std::vector<Point>& points, float epsilon, int maxDiff, int numClusters) {
    std::cout << "\nLaunching interactive 2D visualization window...\n";

#ifdef _WIN32
    FILE* pipe = _popen("python", "w");
#else
    FILE* pipe = popen("python3", "w");
#endif

    if (!pipe) {
        std::cerr << "Warning: Could not open pipe to Python. Make sure Python with matplotlib is installed.\n";
        return;
    }

    fprintf(pipe, "import matplotlib.pyplot as plt\n");
    fprintf(pipe, "import numpy as np\n\n");

    fprintf(pipe, "xs = [");
    for (size_t i = 0; i < points.size(); ++i) {
        fprintf(pipe, "%.3f%s", points[i].x, (i + 1 == points.size() ? "" : ","));
    }
    fprintf(pipe, "]\n");

    fprintf(pipe, "ys = [");
    for (size_t i = 0; i < points.size(); ++i) {
        fprintf(pipe, "%.3f%s", points[i].y, (i + 1 == points.size() ? "" : ","));
    }
    fprintf(pipe, "]\n");

    fprintf(pipe, "labels = [");
    for (size_t i = 0; i < points.size(); ++i) {
        fprintf(pipe, "%d%s", points[i].clusterID, (i + 1 == points.size() ? "" : ","));
    }
    fprintf(pipe, "]\n\n");

    fprintf(pipe, "xs = np.array(xs)\n");
    fprintf(pipe, "ys = np.array(ys)\n");
    fprintf(pipe, "labels = np.array(labels)\n\n");

    fprintf(pipe, "fig, ax = plt.subplots(figsize=(10, 8))\n");
    fprintf(pipe, "unique_labels = sorted(list(set(labels)))\n");
    fprintf(pipe, "cmap = plt.get_cmap('tab10' if len(unique_labels) <= 10 else 'tab20')\n\n");

    fprintf(pipe, "for idx, lbl in enumerate(unique_labels):\n");
    fprintf(pipe, "    mask = (labels == lbl)\n");
    fprintf(pipe, "    if lbl == -1:\n");
    fprintf(pipe, "        ax.scatter(xs[mask], ys[mask], c='gray', marker='x', s=35, alpha=0.5, label='Noise (n={})'.format(np.sum(mask)))\n");
    fprintf(pipe, "    else:\n");
    fprintf(pipe, "        color = cmap(idx %% 20)\n");
    fprintf(pipe, "        ax.scatter(xs[mask], ys[mask], color=color, marker='o', s=45, alpha=0.85, edgecolors='black', linewidth=0.5, label='Cluster {} (n={})'.format(lbl, np.sum(mask)))\n\n");

    fprintf(pipe, "ax.set_title('Lin-DBSCAN: Iso-Density Clustering (2D) | Clusters: %d, Epsilon: %.2f, MaxDiff: %d, Total: %zu', fontsize=11, fontweight='bold')\n",
            numClusters, epsilon, maxDiff, points.size());
    fprintf(pipe, "ax.set_xlabel('X Coordinate', fontsize=11)\n");
    fprintf(pipe, "ax.set_ylabel('Y Coordinate', fontsize=11)\n");
    fprintf(pipe, "ax.grid(True, linestyle='--', alpha=0.5)\n");
    fprintf(pipe, "ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', frameon=True)\n");
    fprintf(pipe, "plt.tight_layout()\n");
    fprintf(pipe, "plt.show()\n");

#ifdef _WIN32
    _pclose(pipe);
#else
    pclose(pipe);
#endif
}

int main(int argc, char* argv[]) {
    Config config;
    if (!parseArgs(argc, argv, config)) {
        return 0;
    }

    std::cout << "========================================================\n";
    std::cout << "    Lin-DBSCAN: Iso-Density (Similarity) Clustering      \n";
    std::cout << "========================================================\n";
    std::cout << "Dimensions:          " << config.dimensions << "D\n";
    std::cout << "Points:              " << config.numPoints << "\n";
    std::cout << "Voxel Size (Eps):    " << config.epsilon << "\n";
    std::cout << "Min Points/Voxel:    " << config.minPointsPerVoxel << "\n";
    std::cout << "Max Neighbor Diff:   " << config.maxNeighborDensityDiff << "\n";
    std::cout << "Min Density Ratio:   " << config.minDensityRatio << "\n";
    std::cout << "Boundaries:          X: [" << config.minX << ", " << config.maxX << "], "
              << "Y: [" << config.minY << ", " << config.maxY << "]";
    if (config.dimensions == 3) {
        std::cout << ", Z: [" << config.minZ << ", " << config.maxZ << "]";
    }
    std::cout << "\n--------------------------------------------------------\n";

    // Data generation
    auto tStartData = std::chrono::high_resolution_clock::now();
    std::vector<Point> points = generateMultiDensityData(config);
    auto tEndData = std::chrono::high_resolution_clock::now();
    double dataTimeMs = std::chrono::duration<double, std::milli>(tEndData - tStartData).count();
    std::cout << "Multi-density point cloud generated in " << std::fixed << std::setprecision(2)
              << dataTimeMs << " ms.\n";

    // Clustering
    IsoDensityParams params;
    params.epsilon = config.epsilon;
    params.minPointsPerVoxel = config.minPointsPerVoxel;
    params.maxNeighborDensityDiff = config.maxNeighborDensityDiff;
    params.minDensityRatio = config.minDensityRatio;
    params.maxClusterDensityDiff = config.maxClusterDensityDiff;
    params.minClusterPoints = config.minClusterPoints;

    IsoDensityClustering clusterer(params);

    auto tStartCluster = std::chrono::high_resolution_clock::now();
    int numClusters = clusterer.fit(points);
    auto tEndCluster = std::chrono::high_resolution_clock::now();
    double clusterTimeMs = std::chrono::duration<double, std::milli>(tEndCluster - tStartCluster).count();

    const VoxelGrid& grid = clusterer.getGrid();

    // Statistics
    std::map<int, int> clusterCounts;
    for (const auto& pt : points) {
        clusterCounts[pt.clusterID]++;
    }
    int noiseCount = clusterCounts.count(-1) ? clusterCounts[-1] : 0;

    std::cout << "\n------------------ CLUSTERING RESULTS ------------------\n";
    std::cout << "Clustering Time:       " << std::fixed << std::setprecision(3) << clusterTimeMs << " ms\n";
    std::cout << "Occupied Voxels (V):   " << grid.numVoxels() << "\n";
    std::cout << "Clusters Identified:   " << numClusters << "\n";
    std::cout << "Noise Points:          " << noiseCount << " / " << points.size() << " ("
              << (points.size() > 0 ? (noiseCount * 100.0f / points.size()) : 0.0f) << "%)\n";

    std::cout << "\nCluster Size Distribution:\n";
    for (const auto& pair : clusterCounts) {
        if (pair.first == -1) {
            std::cout << "  [Noise]     : " << pair.second << " points\n";
        } else {
            std::cout << "  Cluster " << std::setw(3) << pair.first << " : " << pair.second << " points\n";
        }
    }

    if (config.dimensions == 2 && config.showPlot) {
        plot2DIsoDensity(points, config.epsilon, config.maxNeighborDensityDiff, numClusters);
    } else if (config.dimensions == 3 && config.showPlot) {
        std::cout << "\n[Note: 2D plot was skipped because dataset is in 3 dimensions.]\n";
    }

    return 0;
}
