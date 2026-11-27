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

4. **Occupancy Connected-Components (`OccupancyClusterExtraction`)**:
   - High-speed Euclidean Cluster Extraction over active voxel occupancy.
   - The standard clustering algorithm utilized in robotics and autonomous driving LiDAR stacks (e.g., ROS, PCL, Autoware).
   - Supports both **6-connectivity** (face sharing) and **26-connectivity** (face, edge, and vertex sharing).
   - Fast cluster size bounding (`minClusterPoints` and `maxClusterPoints`).
   - **Time Complexity**: **$O(N + V)$** with lowest constant factor overhead.

5. **Density-Peak / Watershed Gradient Clustering (`WatershedGradientClustering`)**:
   - Computes local discrete density gradients across the 26-neighborhood.
   - Propagates downhill/uphill flow paths toward local density maxima (peaks).
   - Cleanly separates spatially touching clusters that have distinct density peaks and valleys.
   - Handles flat peak plateaus robustly and supports optional saddle drop basin merging.
   - **Time Complexity**: **$O(N + V)$** strictly linear time.

6. **Point-Level DBSCAN (`PointDBSCAN`)**:
   - Classical point-level DBSCAN accelerated using the voxel grid.
   - Uses the 27 neighbor voxels as an $O(1)$ candidate generator, followed by exact Euclidean distance checks $\|p - q\|_2 \le \epsilon$.
   - **Time Complexity**: **$O(N)$ expected**.

7. **Surface Normal & Geometric Region Growing (`RegionGrowingClustering`)**:
   - Estimates a local surface normal and curvature per voxel via PCA of the neighborhood point cloud.
   - Grows regions across adjacent voxels whose normals are aligned: $\vec{n}_1 \cdot \vec{n}_2 \ge \cos\theta$.
   - Curvature gate rejects scattered or mixed-surface voxels before seeding or expanding regions.
   - Extracts planar and geometric structures (walls, floors, obstacles) from 3D point clouds.
   - **Time Complexity**: **$O(N + V)$** strictly linear time.

8. **Modular Project Layout & Test Suites**:
   - `include/`: Header files (`VoxelGrid.h`, `VoxelDBSCAN.h`, `IsoDensityClustering.h`, `OccupancyClusterExtraction.h`, `WatershedGradientClustering.h`, `PointDBSCAN.h`, `RegionGrowingClustering.h`).
   - `src/`: Implementation files (`VoxelGrid.cpp`, `VoxelDBSCAN.cpp`, `IsoDensityClustering.cpp`, `OccupancyClusterExtraction.cpp`, `WatershedGradientClustering.cpp`, `PointDBSCAN.cpp`, `RegionGrowingClustering.cpp`).
   - `tests/`: Modular test suites covering grid math, negative coordinates, voxel DBSCAN, point DBSCAN, iso-density, occupancy extraction, watershed gradient clustering, and surface normal region growing.
   - Executable demos with interactive 2D Matplotlib visualization.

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

### Occupancy Connected-Components (Euclidean Cluster Extraction)

In real-time perception (e.g. automotive LiDAR, robotic obstacle avoidance), cluster extraction must execute within single-digit milliseconds. The traditional Euclidean Cluster Extraction using $k$-d trees ($O(N \log N)$) often causes latency spikes on dense million-point frames.

**Voxel Occupancy Connected-Components** reformulates the problem as connected-component labeling over active spatial voxels:

1. **Occupancy Criterion**:
   A voxel $V$ is active if its point count satisfies:
   $$\text{Active}(V) = (|V.\text{pointIndices}| \ge \text{minPointsPerVoxel})$$
   Voxels below this count are filtered out as isolated sensor noise.

2. **Adjacency Topology**:
   - **26-Connected** ($\mathcal{N}_{26}$): Connects voxels sharing a face, edge, or vertex ($[-1, 1]^3 \setminus \{(0,0,0)\}$).
   - **6-Connected** ($\mathcal{N}_6$): Connects strictly face-sharing voxels ($|dx| + |dy| + |dz| = 1$).

3. **Connected Components ($O(V)$)**:
   Performs BFS component labeling over active voxels. Enforces cluster size constraints ($\text{minClusterPoints} \le |C| \le \text{maxClusterPoints}$) to eliminate residual noise and massive background planes.

4. **Point Assignment ($O(N)$)**:
   Points inherit their containing voxel's cluster ID in a single $O(N)$ pass.

### Density-Peak / Watershed Gradient Clustering Algorithm

When two distinct physical objects or clusters touch (e.g. adjacent pedestrians, vehicles near barriers, touching cells), their spatial bounding boxes or active voxels form a continuous connected bridge. Both standard DBSCAN and Occupancy Clustering merge them into a single giant component.

**Density-Peak / Watershed Gradient Clustering** separates touching objects by leveraging density topography:
- Objects naturally possess higher point densities toward their centroids/surfaces.
- The boundary where they touch forms a **density valley** (saddle zone).
- By following the uphill discrete density gradient, every voxel flows into its respective local maximum (density peak).

1. **Discrete Voxel Density Estimation**:
   For each active voxel $V$ ($|V.\text{pointIndices}| \ge \text{minPointsPerVoxel}$):
   - **Neighborhood-Smoothed** (default):
     $$\rho(V) = \sum_{U \in \mathcal{N}_{27}(V)} |U.\text{pointIndices}|$$
     Smooths out single-voxel point sampling noise across the 27-neighborhood.
   - **Voxel Point Count**:
     $$\rho(V) = |V.\text{pointIndices}|$$

2. **Steepest Ascent Discrete Gradient**:
   For each active voxel $u$, evaluate all active neighbors $v \in \mathcal{N}_{26}(u)$ with $\rho(v) > \rho(u)$:
   $$g(u \to v) = \frac{\rho(v) - \rho(u)}{\|v - u\|_2}$$
   where $\|v - u\|_2 = \sqrt{\Delta i_x^2 + \Delta i_y^2 + \Delta i_z^2}$.
   The uphill parent $\text{parent}(u)$ is chosen as the neighbor maximizing $g(u \to v)$.

3. **Plateau Resolution & Local Peak Identification**:
   - Voxels on flat plateaus ($\rho(v) = \rho(u)$) that have a path to higher density are propagated toward that exit.
   - Voxels that cannot reach any higher density form **Peak Plateaus** (local maxima).
   - Adjacent plateau voxels are united into a single canonical peak representative.
   - Peaks with $\rho(\text{peak}) \ge \text{minPeakDensity}$ receive a unique cluster ID; below this, they are marked noise.

4. **Catchment Basin Assignment ($O(V)$)**:
   Each voxel follows its parent chain with path compression until reaching its local peak:
   $$\text{Cluster}(u) = \text{Cluster}(\text{Peak}(u))$$

5. **Optional Saddle Depth Merging**:
   If $\text{minSaddleDrop} > 0$, adjacent basins sharing a shallow saddle boundary ($\min(P_1, P_2) - \rho_{\text{saddle}} < \text{minSaddleDrop}$) are merged via Disjoint-Set Union (DSU) to avoid over-segmentation.

6. **Point Assignment ($O(N)$)**:
   Points inherit their containing voxel's cluster ID in $O(N)$ time.

### Surface Normal & Geometric Region Growing Algorithm

Standard density-based and occupancy-based methods treat all occupied voxels equivalently. They cannot distinguish between a flat wall, a curved object surface, or a noise cluster — all three can have similar point counts. **Surface Normal & Geometric Region Growing** leverages the *local geometry* of the point distribution within and around each voxel to segment geometric structures such as planar walls, floors, and obstacle surfaces.

**Core insight**: points lying on a smooth surface are coplanar within their local neighborhood. The covariance matrix of those points is rank-deficient: two large eigenvalues capture the in-plane spread, and the smallest eigenvalue's eigenvector is the **surface normal**.

1. **Voxel Grid Construction ($O(N)$)**:
   All $N$ points are inserted into voxel cells of edge length $\epsilon$.

2. **Per-Voxel Surface Feature Estimation ($O(N + V)$)**:
   For each occupied voxel $V$ with $\ge \text{minPointsPerVoxel}$ points, gather all points from its $(2r+1)^3$ neighborhood cube (radius $r = \text{normalNeighborVoxels}$):
   $$\mathcal{P}(V) = \bigcup_{\Delta \in [-r,r]^3} \text{Points in Grid}(k_V + \Delta)$$
   Compute the 3×3 covariance matrix of $\mathcal{P}(V)$ about its centroid $\bar{p}$:
   $$\Sigma = \frac{1}{|\mathcal{P}|} \sum_{p_i \in \mathcal{P}} (p_i - \bar{p})(p_i - \bar{p})^\top$$
   Decompose $\Sigma$ via iterative Jacobi eigenvalue decomposition. The eigenvector $\vec{n}$ corresponding to the **smallest eigenvalue** $\lambda_0$ is the **surface normal**. The **surface variation** (curvature) is:
   $$\kappa = \frac{\lambda_0}{\lambda_0 + \lambda_1 + \lambda_2} = \frac{\lambda_0}{\text{tr}(\Sigma)}$$
   A perfectly planar neighborhood yields $\kappa \approx 0$; an isotropic (scattered) neighborhood yields $\kappa \approx 1/3$.

3. **Region Growing via Normal Alignment ($O(V)$)**:
   For each unvisited voxel $V_s$ with $\kappa(V_s) \le \text{maxCurvature}$, start a new region $C$ and push $V_s$ into a BFS queue. For each dequeued voxel $u$, inspect all 26-adjacent voxels $v$:
   - Skip if $v$ is already assigned or above the curvature threshold.
   - Compute the absolute normal dot product (normals are sign-ambiguous):
     $$d = |\vec{n}_u \cdot \vec{n}_v|$$
   - If $d \ge \text{minNormalDot}$ ($= \cos\theta_{\max}$), assign $v$ to region $C$ and enqueue it.

4. **Cluster Size Filtering ($O(V)$)**:
   Regions with total point count below $\text{minClusterPoints}$ or above $\text{maxClusterPoints}$ are discarded (all member voxels reset to noise).

5. **Point Labeling ($O(N)$)**:
   Each point inherits its containting voxel's cluster ID.

---

## 4. Computational Complexity & Advantages

| Feature / Metric | Naive DBSCAN | $k$-d Tree DBSCAN | Point-Level Voxel DBSCAN | Voxel-Level DBSCAN | Iso-Density Clustering | Occupancy Extraction | Watershed Gradient Clustering | Region Growing |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Index Construction** | None ($O(1)$) | $O(N \log N)$ | $O(N)$ (Hash table) | $O(N)$ (Hash table) | $O(N)$ (Hash table) | $O(N)$ (Hash table) | $O(N)$ (Hash table) | $O(N)$ (Hash table) |
| **Neighbor Query Time** | $O(N)$ per point | $O(\log N)$ average | $O(1)$ expected | $O(1)$ per voxel | $O(1)$ per voxel | $O(1)$ per voxel | $O(1)$ per voxel | $O(1)$ per voxel |
| **Total Time Complexity** | **$O(N^2)$** | **$O(N \log N)$** | **$O(N)$ expected** | **$O(N + V)$** | **$O(N + V)$** | **$O(N + V)$** *(Fastest)* | **$O(N + V)$** | **$O(N + V)$** |
| **Clustering Graph Size** | $N$ points | $N$ points | $N$ points | **$V$ voxels ($V \ll N$)** | **$V$ voxels ($V \ll N$)** | **$V$ voxels ($V \ll N$)** | **$V$ voxels ($V \ll N$)** | **$V$ voxels ($V \ll N$)** |
| **Density Sensitivity** | Fixed threshold | Fixed threshold | Fixed threshold | Fixed threshold | **Multi-density bands** | **Binary (Occupied/Empty)** | **Gradients & Peaks** | Minimum per voxel |
| **Separates Touching Densities** | No | No | No | No | **Yes** | No | **Yes (via valleys/saddles)** | **Yes (via normal divergence)** |
| **Geometry Awareness** | None | None | None | None | None | None | None | **Surface normals & curvature** |
| **Memory Overhead** | $O(1)$ extra | $O(N)$ pointer nodes | $O(N)$ hash buckets | $O(N + V)$ | $O(N + V)$ | $O(N + V)$ | $O(N + V)$ | $O(N + V)$ |
| **Memory Cache Locality** | Poor | Poor (tree hops) | Moderate (hash table) | High (voxel aggregation) | High (voxel aggregation) | High (voxel aggregation) | High (voxel aggregation) | High (voxel aggregation) |

### Key Advantages:
- **Graph Reduction ($V \ll N$)**: In typical LiDAR clouds (e.g., $10^6$ points), points are tightly concentrated on surfaces and objects. Many points fall into the same voxels, compressing the problem into tens of thousands of active voxels ($V$). The BFS traversal runs only over $V$ elements.
- **Constant Neighbor Queries**: Neighborhood lookups query a fixed 27-cell stencil regardless of total cloud size.
- **Linear Memory & Time**: Both insertion and cluster assignment scale strictly with $O(N)$.
- **Occupancy Extraction Speed**: Avoids density gradient calculations, maximizing throughput for real-time robotic perception.
- **Touching Cluster Separation**: Watershed gradient ascent splits touching objects where standard DBSCAN and Euclidean extraction merge them.
- **Geometry-Aware Segmentation**: Surface Normal Region Growing segments planar structures (walls, floors) by surface normal alignment, independently of point density.

---

## 5. Directory Structure

```text
Lin-DBSCAN/
├── include/
│   ├── IsoDensityClustering.h         # Iso-Density / Similarity clustering declaration
│   ├── OccupancyClusterExtraction.h   # Occupancy Connected-Components declaration
│   ├── PointDBSCAN.h                  # Point-level DBSCAN class declaration
│   ├── RegionGrowingClustering.h      # Surface Normal & Region Growing declaration
│   ├── VoxelDBSCAN.h                  # Voxel-level DBSCAN class declaration
│   └── VoxelGrid.h                    # Core 3D spatial hash grid & VoxelCell definitions
├── src/
│   ├── IsoDensityClustering.cpp       # Iso-Density clustering implementation
│   ├── OccupancyClusterExtraction.cpp # Occupancy Connected-Components implementation
│   ├── PointDBSCAN.cpp                # Point-level DBSCAN implementation
│   ├── RegionGrowingClustering.cpp    # Surface Normal & Region Growing implementation
│   ├── VoxelDBSCAN.cpp                # Voxel-level DBSCAN implementation
│   └── VoxelGrid.cpp                  # Grid construction & neighborhood querying
├── tests/
│   ├── test_isodensity_clustering.cpp    # Unit tests for IsoDensityClustering
│   ├── test_occupancy_clustering.cpp     # Unit tests for OccupancyClusterExtraction
│   ├── test_point_dbscan.cpp             # Unit tests for PointDBSCAN
│   ├── test_region_growing_clustering.cpp# Unit tests for RegionGrowingClustering
│   ├── test_voxel_dbscan.cpp             # Unit tests for VoxelDBSCAN
│   ├── test_voxel_grid.cpp               # Unit tests for VoxelGrid hashing & bounds
│   └── test_watershed_gradient_clustering.cpp # Unit tests for WatershedGradientClustering
├── .vscode/
│   └── tasks.json                     # Build configurations for VS Code
├── .gitignore
├── main_isodensity_clustering.cpp     # Executable demo for Iso-Density clustering
├── main_occupancy_clustering.cpp      # Executable demo for Occupancy Connected-Components
├── main_region_growing_clustering.cpp # Executable demo for Surface Normal Region Growing
├── main_voxel_dbscan.cpp              # Executable demo for Voxel-Level DBSCAN
├── main_watershed_clustering.cpp      # Executable demo for Watershed Gradient Clustering
└── README.md                          # Project documentation
```

---

## 6. Building and Running

### Prerequisites
- A C++17 compliant compiler (`g++`, `clang++`, or MSVC).
- *(Optional for 2D visualization)* Python 3 with `matplotlib` (`pip install matplotlib`).

---

### Executable 1: Voxel-Level DBSCAN (`voxel_dbscan.exe`)

#### Compilation:
```powershell
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/VoxelDBSCAN.cpp main_voxel_dbscan.cpp -o voxel_dbscan.exe
```

#### Example Run:
```powershell
.\voxel_dbscan.exe -d 2 -n 1000 -e 1.5 -m 5 -k 5 -b -40 40
```

---

### Executable 2: Iso-Density Clustering (`isodensity_clustering.exe`)

#### Compilation:
```powershell
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/IsoDensityClustering.cpp main_isodensity_clustering.cpp -o isodensity_clustering.exe
```

#### Example Run:
```powershell
.\isodensity_clustering.exe -d 2 -n 1500 -e 1.5 --max-diff 6
```

---

### Executable 3: Occupancy Connected-Components (`occupancy_clustering.exe`)

#### Compilation:
```powershell
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/OccupancyClusterExtraction.cpp main_occupancy_clustering.cpp -o occupancy_clustering.exe
```

#### Command-Line Arguments:
```text
Occupancy Connected-Components Options:
  -n, --points <int>             Total points to generate (default: 800)
  -d, --dim <2|3>                Dimensions: 2 or 3 (default: 2)
  -e, --epsilon <float>          Voxel size (default: 1.5)
      --min-voxel-pts <int>      Minimum points required per occupied voxel (default: 1)
      --adjacency <6|26>         Adjacency stencil: 6 (face only) or 26 (face/edge/vertex) (default: 26)
      --min-cluster-pts <int>    Minimum total points for a valid cluster (default: 5)
      --max-cluster-pts <int>    Maximum total points for a cluster (-1 for unlimited) (default: -1)
  -b, --bounds <min> <max>       Symmetric spatial bounds (e.g. -b -50 50)
  -k, --clusters <int>           Number of distinct cluster centers (default: 4)
      --cluster-std <float>      Standard deviation of clusters (default: 2.0)
      --noise <float>            Fraction of uniform background noise (default: 0.1)
      --no-plot                  Do not display 2D visualization window
  -h, --help                     Display help message
```

#### Example Runs:
```powershell
# 2D Occupancy extraction with 26-connectivity and interactive plot
.\occupancy_clustering.exe -d 2 -n 1000 -e 1.5 --adjacency 26

# 3D Occupancy extraction with 6-connectivity (face-sharing)
.\occupancy_clustering.exe -d 3 -n 5000 -e 2.0 --adjacency 6 -b -60 60
```

---

### Run All Test Suites

```powershell
# 1. Occupancy Connected-Components Tests
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/OccupancyClusterExtraction.cpp tests/test_occupancy_clustering.cpp -o test_occupancy.exe
.\test_occupancy.exe

# 2. Iso-Density Clustering Tests
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/IsoDensityClustering.cpp tests/test_isodensity_clustering.cpp -o test_isodensity.exe
.\test_isodensity.exe

# 3. Voxel-Level DBSCAN Tests
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/VoxelDBSCAN.cpp tests/test_voxel_dbscan.cpp -o test_voxel_dbscan.exe
.\test_voxel_dbscan.exe

# 4. Point-Level DBSCAN Tests
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/PointDBSCAN.cpp tests/test_point_dbscan.cpp -o test_point_dbscan.exe
.\test_point_dbscan.exe

# 5. Voxel Grid Core Tests
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp tests/test_voxel_grid.cpp -o test_voxel_grid.exe
.\test_voxel_grid.exe

# 6. Watershed Gradient Clustering Tests
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/WatershedGradientClustering.cpp tests/test_watershed_gradient_clustering.cpp -o test_watershed.exe
.\test_watershed.exe

# 7. Surface Normal & Region Growing Tests
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/RegionGrowingClustering.cpp tests/test_region_growing_clustering.cpp -o test_region_growing.exe
.\test_region_growing.exe
```

### Executable 4: Surface Normal & Geometric Region Growing (`region_growing_clustering.exe`)

#### Compilation:
```powershell
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/RegionGrowingClustering.cpp main_region_growing_clustering.cpp -o region_growing_clustering.exe
```

#### Command-Line Arguments:
```text
Surface Normal & Geometric Region Growing Options:
  -n, --points <int>             Total points to generate (default: 800)
  -d, --dim <2|3>                Dimensions (default: 2)
  -e, --epsilon <float>          Voxel size (default: 1.5)
      --min-voxel-pts <int>      Minimum points required per occupied voxel (default: 3)
      --normal-neighbors <int>   Neighborhood radius (in voxels) for surface normal estimation (default: 1)
      --min-normal-dot <float>   Minimum normal dot product alignment threshold 0..1 (default: 0.90)
      --max-curvature <float>    Maximum surface curvature for a valid region seed/grow (default: 0.15)
      --min-cluster-pts <int>    Minimum total points for a valid cluster (default: 10)
      --max-cluster-pts <int>    Maximum total points for a cluster (-1 for unlimited) (default: -1)
  -b, --bounds <min> <max>       Symmetric spatial bounds (e.g. -b -50 50)
  -k, --clusters <int>           Number of distinct cluster centers (default: 4)
      --cluster-std <float>      Standard deviation of clusters (default: 2.0)
      --noise <float>            Fraction of uniform background noise (default: 0.1)
      --no-plot                  Do not display 2D visualization window
  -h, --help                     Display help message
```

#### Example Runs:
```powershell
# 2D region growing with interactive plot
.\region_growing_clustering.exe -d 2 -n 1500 -e 1.5 --normal-neighbors 1

# 3D region growing over a large spatial volume
.\region_growing_clustering.exe -d 3 -n 5000 -e 2.0 --normal-neighbors 2 -b -60 60
```
