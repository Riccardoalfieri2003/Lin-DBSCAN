# Lin-DBSCAN: Linear-Time 3D Spatial Clustering via Voxelization

**Lin-DBSCAN** is a high-performance C++ framework designed to perform 3D point cloud clustering in linear time ($O(N)$ expected) by replacing expensive pairwise distance evaluations and tree searches with uniform **spatial voxelization** and **spatial hashing**.

---

## 1. Project Overview

Traditional clustering algorithms such as classical DBSCAN (*Density-Based Spatial Clustering of Applications with Noise*) require neighborhood queries for every point:
$$\mathcal{N}_\epsilon(p) = \{ q \in D \mid \|p - q\|_2 \le \epsilon \}$$

- Without acceleration, calculating all pairwise Euclidean distances requires **$O(N^2)$** time, making it impractical for large 3D point clouds (e.g., LiDAR scans, photogrammetry, depth sensors with millions of points).
- Even with spatial trees ($k$-d trees, octrees), querying takes **$O(N \log N)$**, and tree construction overhead and traversal branch mispredictions can be significant.

**Lin-DBSCAN** leverages uniform 3D grid partitioning (voxelization) with cell edge length $s = \epsilon$. By hashing coordinates into discrete integer voxel addresses, spatial neighborhood searches are reduced to inspecting a fixed set of $3 \times 3 \times 3 = 27$ adjacent voxels in **$O(1)$ expected time**, yielding true linear scaling with respect to the input size.

---

## 2. Current Implementation Status

### What the Project Currently Has

1. **Robust 3D Voxel Grid (`VoxelGrid`)**:
   - **Negative-safe integer quantization**: Uses `std::floor(coord / voxelSize)` to prevent negative coordinate truncation anomalies around the origin.
   - **Low-Collision Spatial Hashing (`VoxelHash`)**: Uses large prime multipliers ($p_1 = 73856093$, $p_2 = 19349663$, $p_3 = 83492791$) to avoid hash collisions across spatially adjacent grid cells in `std::unordered_map`.
   - **27-Neighborhood Retrieval**: $O(1)$ lookup for the central voxel and all 26 surrounding neighboring voxels.
   - **Exact Distance Pruning**: Candidate points from the 27-cell bounding box can be filtered by true Euclidean distance ($\le \epsilon$).
   - **Voxel-Level Metadata (`VoxelCell`)**: Stores point indices, core status, and cluster ID per voxel.

2. **Voxel-Level DBSCAN (`VoxelDBSCAN`)**:
   - Operates on voxels rather than individual points.
   - Calculates core density by aggregating point counts in the 27-neighborhood.
   - Performs cluster expansion via Breadth-First Search (BFS) directly across adjacent core/border voxels.
   - Propagates cluster labels back to points in a single pass.
   - **Time Complexity**: **$O(N + V)$**, where $V$ is the number of occupied voxels ($V \ll N$ for dense datasets).

3. **Iso-Density / Density-Similarity Clustering (`IsoDensityClustering`)**:
   - Groups adjacent voxels that exhibit comparable point density (iso-density level sets).
   - Prevents classical DBSCAN "leakage" where touching dense and sparse objects merge into a single giant cluster.
   - Filters sparse background noise below `minPointsPerVoxel`.
   - Supports both absolute density difference thresholds $|\rho_1 - \rho_2| \le \tau$ and relative ratio thresholds $\min/\max \ge \alpha$.
   - **Time Complexity**: **$O(N + V)$** strictly linear time.

4. **Point-Level DBSCAN (`PointDBSCAN`)**:
   - Classical point-level DBSCAN accelerated using the voxel grid.
   - Uses the 27 neighbor voxels as an $O(1)$ candidate generator, followed by exact Euclidean distance checks $\|p - q\|_2 \le \epsilon$.
   - **Time Complexity**: **$O(N)$ expected**.

5. **Modular Project Layout & Test Suites**:
   - `include/`: Header files (`VoxelGrid.h`, `VoxelDBSCAN.h`, `IsoDensityClustering.h`, `PointDBSCAN.h`).
   - `src/`: Implementation files (`VoxelGrid.cpp`, `VoxelDBSCAN.cpp`, `IsoDensityClustering.cpp`, `PointDBSCAN.cpp`).
   - `tests/`: Modular test suites covering grid math, negative coordinates, voxel DBSCAN, point DBSCAN, and iso-density clustering.
   - Executable demos: `main_voxel_dbscan.cpp` and `main_isodensity_clustering.cpp` with interactive 2D Matplotlib visualization.

---

## 3. Mathematical Foundations & Algorithms

### Spatial Voxelization & Hashing

Given a point $p = (x, y, z) \in \mathbb{R}^3$ and voxel side length $\epsilon > 0$, the voxel integer address $k = (i_x, i_y, i_z) \in \mathbb{Z}^3$ is defined as:
$$i_x = \left\lfloor \frac{x}{\epsilon} \right\rfloor, \quad i_y = \left\lfloor \frac{y}{\epsilon} \right\rfloor, \quad i_z = \left\lfloor \frac{z}{\epsilon} \right\rfloor$$

The spatial hash function $h(k)$ maps the 3D key to a 64-bit integer index:
$$h(k) = (i_x \cdot p_1) \oplus (i_y \cdot p_2) \oplus (i_z \cdot p_3)$$
where $p_1, p_2, p_3$ are large prime constants. This minimizes bucket collisions in `std::unordered_map` for nearby coordinates.

### Voxel-Level DBSCAN Algorithm

1. **Grid Ingestion ($O(N)$)**:
   Insert all $N$ points into their corresponding voxel cell $V_k$.
   $$\rho(V_k) = |V_k| = \text{number of points in voxel } k$$

2. **Core Voxel Evaluation ($O(V)$)**:
   For every occupied voxel $V$, evaluate its 27-neighborhood point density:
   $$\mathcal{N}_{27}(V) = \bigcup_{\Delta \in \{-1, 0, 1\}^3} \text{Grid}(k_V + \Delta)$$
   $$\text{Density}(V) = \sum_{U \in \mathcal{N}_{27}(V)} \rho(U)$$
   - If $\text{Density}(V) \ge minPts$, mark $V$ as a **Core Voxel**.
   - Otherwise, mark $V$ as non-core (potential border or noise).

3. **Voxel Graph Traversal ($O(V)$)**:
   - Iterate through all core voxels. For each unvisited core voxel, start a new cluster $C$ and enqueue it.
   - For each dequeued voxel $curr$:
     - Inspect all adjacent voxels $adj \in \mathcal{N}_{27}(curr) \setminus \{curr\}$.
     - If $adj$ is unassigned:
       - Assign $adj.\text{clusterID} = C$.
       - If $adj$ is a core voxel, push $adj$ into the traversal queue.
       - If $adj$ is a non-core (border) voxel, do **not** expand further from it.

4. **Point Labeling ($O(N)$)**:
   Each point $p_i$ inherits the cluster ID of its containing voxel:
   $$\text{Cluster}(p_i) = \text{Cluster}(\text{Voxel}(p_i))$$
   Unassigned voxels remain marked as noise ($-1$).

### Iso-Density (Density-Similarity / Level-Set) Clustering Algorithm

While classical DBSCAN connects any two points as long as both belong to regions above a fixed density threshold ($minPts$), real-world data often consists of multiple coexisting density regimes (e.g. dense obstacle surfaces surrounded by medium-density foliage or light sensor spray). Standard DBSCAN erroneously merges them together whenever they touch.

**Iso-Density Clustering** partitions the point cloud into coherent density level sets by enforcing both spatial proximity and local density continuity:

1. **Voxel Density**:
   $$\rho(V) = |V.\text{pointIndices}|$$
   Any voxel with $\rho(V) < \text{minPointsPerVoxel}$ is immediately filtered out as noise.

2. **Density Compatibility Metric**:
   Two spatially adjacent voxels $V_1, V_2 \in \text{Adj}_{26}$ are connected if:
   - **Absolute Difference**: $|\rho(V_1) - \rho(V_2)| \le \tau_{\text{diff}}$
   - **Relative Ratio** *(optional)*: $\frac{\min(\rho(V_1), \rho(V_2))}{\max(\rho(V_1), \rho(V_2))} \ge \alpha$
   - **Cluster Seed Bounding** *(optional)*: $|\rho(V_2) - \rho(\text{seed})| \le \tau_{\text{cluster}}$, preventing unbounded gradient drift.

3. **Graph Extraction ($O(V)$)**:
   A BFS queue expands clusters across compatible adjacent voxels. Discontinuous density boundaries prevent cluster leakage.

4. **Point Assignment ($O(N)$)**:
   Each point inherits its voxel's cluster assignment.

---

## 4. Computational Complexity & Advantages

| Feature / Metric | Naive DBSCAN | $k$-d Tree DBSCAN | Point-Level Voxel DBSCAN | Voxel-Level DBSCAN | Iso-Density Clustering |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Index Construction** | None ($O(1)$) | $O(N \log N)$ | $O(N)$ (Hash table) | $O(N)$ (Hash table) | $O(N)$ (Hash table) |
| **Neighbor Query Time** | $O(N)$ per point | $O(\log N)$ average | $O(1)$ expected | $O(1)$ per voxel | $O(1)$ per voxel |
| **Total Time Complexity** | **$O(N^2)$** | **$O(N \log N)$** | **$O(N)$ expected** | **$O(N + V)$** | **$O(N + V)$** |
| **Clustering Graph Size** | $N$ points | $N$ points | $N$ points | **$V$ voxels ($V \ll N$)** | **$V$ voxels ($V \ll N$)** |
| **Separates Touching Densities** | No | No | No | No | **Yes (discontinuity check)** |
| **Memory Overhead** | $O(1)$ extra | $O(N)$ pointer nodes | $O(N)$ hash buckets | $O(N + V)$ | $O(N + V)$ |
| **Memory Cache Locality** | Poor | Poor (tree hops) | Moderate (hash table) | High (voxel aggregation) | High (voxel aggregation) |

### Key Advantages:
- **Graph Reduction ($V \ll N$)**: In typical LiDAR clouds (e.g., $10^6$ points), points are tightly concentrated on surfaces and objects. Many points fall into the same voxels, compressing the problem into tens of thousands of active voxels ($V$). The BFS traversal runs only over $V$ elements.
- **Constant Neighbor Queries**: Neighborhood lookups query a fixed 27-cell stencil regardless of total cloud size.
- **Linear Memory & Time**: Both insertion and cluster assignment scale strictly with $O(N)$.
- **Density Discontinuity Robustness**: Iso-Density prevents low-density "bridges" from causing unintended cluster merging.

---

## 5. Roadmap: Remaining Planned Algorithms

The voxel grid serves as a foundation for multiple grid-based spatial algorithms:

1. **Occupancy Connected Components (Euclidean Cluster Extraction)**:
   - Merges all adjacent non-empty voxels into clusters regardless of density.
   - Ultra-fast $O(V)$ obstacle extraction for real-time robotic navigation and automotive LiDAR.

2. **Density-Peak / Watershed Gradient Clustering**:
   - Computes local discrete density gradients across the 27-neighborhood.
   - Traverses uphill toward local density maxima to cleanly separate touching clusters.

3. **Surface Normal & Geometric Region Growing**:
   - Computes local covariance and normal vectors for each voxel.
   - Merges adjacent voxels sharing aligned surface normals ($\vec{n}_1 \cdot \vec{n}_2 \ge \cos \theta$) to extract planar and geometric structures (walls, floors, obstacles).

4. **Surface Normal & Geometric Region Growing**:
   - Computes local covariance and normal vectors for each voxel.
   - Merges adjacent voxels sharing aligned surface normals ($\vec{n}_1 \cdot \vec{n}_2 \ge \cos \theta$) to extract planar and geometric structures (walls, floors, obstacles).

---

## 6. Directory Structure

```text
Lin-DBSCAN/
├── include/
│   ├── IsoDensityClustering.h # Iso-Density / Similarity clustering declaration
│   ├── PointDBSCAN.h          # Point-level DBSCAN class declaration
│   ├── VoxelDBSCAN.h          # Voxel-level DBSCAN class declaration
│   └── VoxelGrid.h            # Core 3D spatial hash grid & VoxelCell definitions
├── src/
│   ├── IsoDensityClustering.cpp # Iso-Density clustering implementation
│   ├── PointDBSCAN.cpp        # Point-level DBSCAN implementation
│   ├── VoxelDBSCAN.cpp        # Voxel-level DBSCAN implementation
│   └── VoxelGrid.cpp          # Grid construction & neighborhood querying
├── tests/
│   ├── test_isodensity_clustering.cpp # Unit tests for IsoDensityClustering
│   ├── test_point_dbscan.cpp          # Unit tests for PointDBSCAN
│   ├── test_voxel_dbscan.cpp          # Unit tests for VoxelDBSCAN
│   └── test_voxel_grid.cpp            # Unit tests for VoxelGrid hashing & bounds
├── .vscode/
│   └── tasks.json             # Build configurations for VS Code
├── .gitignore
├── main_isodensity_clustering.cpp # Executable demo for Iso-Density clustering
├── main_voxel_dbscan.cpp      # Executable demo for Voxel-Level DBSCAN
└── README.md                  # Project documentation
```

---

## 7. Building and Running

### Prerequisites
- A C++17 compliant compiler (`g++`, `clang++`, or MSVC).
- *(Optional for 2D visualization)* Python 3 with `matplotlib` (`pip install matplotlib`).

---

### Executable 1: Voxel-Level DBSCAN (`voxel_dbscan.exe`)

#### Compilation:
```powershell
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/VoxelDBSCAN.cpp main_voxel_dbscan.cpp -o voxel_dbscan.exe
```

#### Command-Line Arguments:
```text
Options:
  -n, --points <int>         Total number of points to generate (default: 600)
  -d, --dim <2|3>            Number of dimensions (default: 2)
  -e, --epsilon <float>      Voxel edge size / DBSCAN epsilon (default: 1.5)
  -m, --min-pts <int>        MinPts required in neighborhood (default: 5)
  -b, --bounds <min> <max>   Symmetric boundaries for all axes (e.g. -b -50 50)
  -k, --clusters <int>       Number of synthetic cluster centers (default: 4)
      --cluster-std <float>  Spread (std deviation) of cluster points (default: 2.0)
      --noise <float>        Fraction of uniform random noise [0.0 - 1.0] (default: 0.1)
      --no-plot              Do not display matplotlib plot window in 2D
  -h, --help                 Display help message and exit
```

#### Example Runs:
```powershell
# 2D Clustering with 1000 points, 5 clusters, bounds [-40, 40], and interactive plot
.\voxel_dbscan.exe -d 2 -n 1000 -e 1.5 -m 5 -k 5 -b -40 40

# 3D Clustering with 10,000 points across bounds [-100, 100]
.\voxel_dbscan.exe -d 3 -n 10000 -e 2.5 -m 8 -k 6 -b -100 100
```

---

### Executable 2: Iso-Density Clustering (`isodensity_clustering.exe`)

#### Compilation:
```powershell
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/IsoDensityClustering.cpp main_isodensity_clustering.cpp -o isodensity_clustering.exe
```

#### Command-Line Arguments:
```text
Iso-Density Clustering Options:
  -n, --points <int>             Total points to generate (default: 1200)
  -d, --dim <2|3>                Dimensions: 2 or 3 (default: 2)
  -e, --epsilon <float>          Voxel size (default: 1.5)
      --min-voxel-pts <int>      Minimum points per valid voxel (default: 2)
      --max-diff <int>           Max |rho(u) - rho(v)| between adjacent voxels (default: 8)
      --min-ratio <float>        Min density ratio min(d1, d2)/max(d1, d2) [0.0 - 1.0] (default: 0.0)
      --max-cluster-diff <int>   Max density difference from seed voxel (default: -1 / disabled)
      --min-cluster-pts <int>    Minimum total points in a cluster (default: 10)
  -b, --bounds <min> <max>       Symmetric spatial bounds (e.g. -b -50 50)
  -k, --clusters <int>           Number of distinct cluster centers (default: 3)
      --cluster-std <float>      Standard deviation of clusters (default: 2.0)
      --noise <float>            Fraction of uniform background noise (default: 0.1)
      --no-plot                  Do not display 2D visualization window
  -h, --help                     Display help message and exit
```

#### Example Runs:
```powershell
# 2D Iso-Density clustering separating touching multi-density regimes
.\isodensity_clustering.exe -d 2 -n 1500 -e 1.5 --max-diff 6

# 3D Iso-Density clustering with 5,000 points
.\isodensity_clustering.exe -d 3 -n 5000 -e 2.0 --max-diff 10 -b -60 60
```

---

### Run All Test Suites

```powershell
# 1. Iso-Density Clustering Tests
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/IsoDensityClustering.cpp tests/test_isodensity_clustering.cpp -o test_isodensity.exe
.\test_isodensity.exe

# 2. Voxel-Level DBSCAN Tests
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/VoxelDBSCAN.cpp tests/test_voxel_dbscan.cpp -o test_voxel_dbscan.exe
.\test_voxel_dbscan.exe

# 3. Point-Level DBSCAN Tests
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/PointDBSCAN.cpp tests/test_point_dbscan.cpp -o test_point_dbscan.exe
.\test_point_dbscan.exe

# 4. Voxel Grid Core Tests
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp tests/test_voxel_grid.cpp -o test_voxel_grid.exe
.\test_voxel_grid.exe
```
```
