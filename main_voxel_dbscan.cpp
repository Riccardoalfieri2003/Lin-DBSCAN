#include <iostream>
#include <vector>
#include <string>
#include <random>
#include <chrono>
#include <iomanip>
#include <map>
#include <cstdio>
#include <cstdlib>
#include "VoxelDBSCAN.h"

// Configuration struct for CLI personalization
struct Config {
    int numPoints = 600;
    int dimensions = 2; // 2 or 3
    float epsilon = 1.5f;
    int minPts = 5;

    // Boundaries of the space
    float minX = -30.0f;
    float maxX = 30.0f;
    float minY = -30.0f;
    float maxY = 30.0f;
    float minZ = -30.0f;
    float maxZ = 30.0f;

    // Synthetic data parameters
    int numClusters = 4;
    float clusterStd = 2.0f;
    float noiseRatio = 0.10f; // 10% noise
    unsigned int seed = 42;

    bool showPlot = true;
};

void printHelp(const char* progName) {
    std::cout << "Usage: " << progName << " [options]\n\n"
              << "Options:\n"
              << "  -n, --points <int>         Total number of points to generate (default: 600)\n"
              << "  -d, --dim <2|3>            Number of dimensions (default: 2)\n"
              << "  -e, --epsilon <float>      Voxel edge size / DBSCAN epsilon (default: 1.5)\n"
              << "  -m, --min-pts <int>        MinPts required in neighborhood (default: 5)\n"
              << "  -b, --bounds <min> <max>   Symmetric bounds for all axes (e.g. -b -50 50)\n"
              << "      --min-x <float>        Minimum boundary for X axis\n"
              << "      --max-x <float>        Maximum boundary for X axis\n"
              << "      --min-y <float>        Minimum boundary for Y axis\n"
              << "      --max-y <float>        Maximum boundary for Y axis\n"
              << "      --min-z <float>        Minimum boundary for Z axis (3D only)\n"
              << "      --max-z <float>        Maximum boundary for Z axis (3D only)\n"
              << "  -k, --clusters <int>       Number of synthetic cluster centers (default: 4)\n"
              << "      --cluster-std <float>  Spread (std deviation) of cluster points (default: 2.0)\n"
              << "      --noise <float>        Fraction of uniform random noise [0.0 - 1.0] (default: 0.1)\n"
              << "      --seed <int>           Random seed for reproducibility (default: 42)\n"
              << "      --no-plot              Do not display matplotlib plot window in 2D\n"
              << "  -h, --help                 Display this help message and exit\n\n"
              << "Examples:\n"
              << "  " << progName << " -d 2 -n 1000 -e 1.2 -m 4 -k 5\n"
              << "  " << progName << " -d 3 -n 5000 -e 2.0 -m 8 -b -100 100\n"
              << "  " << progName << " -d 2 -n 800 -b -40 40 --no-plot\n";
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
        } else if ((arg == "-m" || arg == "--min-pts") && i + 1 < argc) {
            config.minPts = std::stoi(argv[++i]);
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
            std::cerr << "Unknown or incomplete option: " << arg << "\n";
            std::cerr << "Run with --help for usage information.\n";
            return false;
        }
    }
    return true;
}

std::vector<Point> generateSyntheticData(const Config& config) {
    std::mt19937 rng(config.seed);
    std::vector<Point> points;
    points.reserve(config.numPoints);

    int noiseCount = static_cast<int>(config.numPoints * config.noiseRatio);
    int clusterPointsTotal = config.numPoints - noiseCount;
    int pointsPerCluster = config.numClusters > 0 ? (clusterPointsTotal / config.numClusters) : 0;

    // Margin from boundaries for cluster centers
    float marginX = (config.maxX - config.minX) * 0.15f;
    float marginY = (config.maxY - config.minY) * 0.15f;
    float marginZ = (config.maxZ - config.minZ) * 0.15f;

    std::uniform_real_distribution<float> distX(config.minX + marginX, config.maxX - marginX);
    std::uniform_real_distribution<float> distY(config.minY + marginY, config.maxY - marginY);
    std::uniform_real_distribution<float> distZ(config.minZ + marginZ, config.maxZ - marginZ);

    // Generate cluster centers
    struct Center { float x, y, z; };
    std::vector<Center> centers;
    for (int i = 0; i < config.numClusters; ++i) {
        float cx = distX(rng);
        float cy = distY(rng);
        float cz = (config.dimensions == 3) ? distZ(rng) : 0.0f;
        centers.push_back({cx, cy, cz});
    }

    std::normal_distribution<float> gauss(0.0f, config.clusterStd);

    // Generate points around cluster centers
    for (int c = 0; c < config.numClusters; ++c) {
        int count = (c == config.numClusters - 1) ? (clusterPointsTotal - c * pointsPerCluster) : pointsPerCluster;
        for (int p = 0; p < count; ++p) {
            float px = centers[c].x + gauss(rng);
            float py = centers[c].y + gauss(rng);
            float pz = (config.dimensions == 3) ? (centers[c].z + gauss(rng)) : 0.0f;
            points.push_back({px, py, pz, -1});
        }
    }

    // Generate uniform random noise points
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

// Opens an interactive Matplotlib window for 2D clustering without saving to disk
void plot2DClusters(const std::vector<Point>& points, float epsilon, int minPts, int numClusters) {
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

    // Write Python plotting script directly into stdin of the python process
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
    fprintf(pipe, "        ax.scatter(xs[mask], ys[mask], c='gray', marker='x', s=35, alpha=0.6, label='Noise (n={})'.format(np.sum(mask)))\n");
    fprintf(pipe, "    else:\n");
    fprintf(pipe, "        color = cmap(idx %% 20)\n");
    fprintf(pipe, "        ax.scatter(xs[mask], ys[mask], color=color, marker='o', s=45, alpha=0.85, edgecolors='black', linewidth=0.5, label='Cluster {} (n={})'.format(lbl, np.sum(mask)))\n\n");

    fprintf(pipe, "ax.set_title('Lin-DBSCAN (Voxel-Level 2D) | Clusters: %d, Epsilon: %.2f, MinPts: %d, Total: %zu', fontsize=12, fontweight='bold')\n",
            numClusters, epsilon, minPts, points.size());
    fprintf(pipe, "ax.set_xlabel('X Coordinate', fontsize=11)\n");
    fprintf(pipe, "ax.set_ylabel('Y Coordinate', fontsize=11)\n");
    fprintf(pipe, "ax.grid(True, linestyle='--', alpha=0.5)\n");
    fprintf(pipe, "ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', frameon=True)\n");
    fprintf(pipe, "plt.tight_layout()\n");
    fprintf(pipe, "plt.show()\n"); // Opens interactive window without saving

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
    std::cout << "        Lin-DBSCAN: Voxel-Level DBSCAN Execution         \n";
    std::cout << "========================================================\n";
    std::cout << "Dimensions:     " << config.dimensions << "D\n";
    std::cout << "Points:         " << config.numPoints << "\n";
    std::cout << "Epsilon (Voxel):" << config.epsilon << "\n";
    std::cout << "MinPts:         " << config.minPts << "\n";
    std::cout << "Boundaries:     X: [" << config.minX << ", " << config.maxX << "], "
              << "Y: [" << config.minY << ", " << config.maxY << "]";
    if (config.dimensions == 3) {
        std::cout << ", Z: [" << config.minZ << ", " << config.maxZ << "]";
    }
    std::cout << "\nClusters:       " << config.numClusters << " (std=" << config.clusterStd
              << ", noise=" << (config.noiseRatio * 100.0f) << "%)\n";
    std::cout << "--------------------------------------------------------\n";

    // Generate data
    auto tStartData = std::chrono::high_resolution_clock::now();
    std::vector<Point> points = generateSyntheticData(config);
    auto tEndData = std::chrono::high_resolution_clock::now();
    double dataTimeMs = std::chrono::duration<double, std::milli>(tEndData - tStartData).count();
    std::cout << "Synthetic point cloud generated in " << std::fixed << std::setprecision(2)
              << dataTimeMs << " ms.\n";

    // Run Voxel-Level DBSCAN
    auto tStartCluster = std::chrono::high_resolution_clock::now();
    VoxelDBSCAN clusterer(config.epsilon, config.minPts);
    int numClusters = clusterer.fit(points);
    auto tEndCluster = std::chrono::high_resolution_clock::now();
    double clusterTimeMs = std::chrono::duration<double, std::milli>(tEndCluster - tStartCluster).count();

    const VoxelGrid& grid = clusterer.getGrid();

    // Collect cluster statistics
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

    // Detail print if point count is small
    if (points.size() <= 20) {
        std::cout << "\nIndividual Points:\n";
        for (size_t i = 0; i < points.size(); ++i) {
            std::cout << "  Point " << i << " (" << points[i].x << ", " << points[i].y;
            if (config.dimensions == 3) {
                std::cout << ", " << points[i].z;
            }
            std::cout << ") -> " << (points[i].clusterID == -1 ? "NOISE" : "Cluster " + std::to_string(points[i].clusterID))
                      << "\n";
        }
    }

    // Display 2D graph if requested and working with 2 dimensions
    if (config.dimensions == 2 && config.showPlot) {
        plot2DClusters(points, config.epsilon, config.minPts, numClusters);
    } else if (config.dimensions == 3 && config.showPlot) {
        std::cout << "\n[Note: 2D plot was skipped because dataset is in 3 dimensions.]\n";
    }

    return 0;
}
