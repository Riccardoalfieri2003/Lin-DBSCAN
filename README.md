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

3. **Point-Level DBSCAN (`PointDBSCAN`)**:
   - Classical point-level DBSCAN accelerated using the voxel grid.
   - Uses the 27 neighbor voxels as an $O(1)$ candidate generator, followed by exact Euclidean distance checks $\|p - q\|_2 \le \epsilon$.
   - **Time Complexity**: **$O(N)$ expected**.

4. **Modular Project Layout & Test Suites**:
   - `include/`: Header files (`VoxelGrid.h`, `VoxelDBSCAN.h`, `PointDBSCAN.h`).
   - `src/`: Implementation files (`VoxelGrid.cpp`, `VoxelDBSCAN.cpp`, `PointDBSCAN.cpp`).
   - `tests/`: Modular test suites covering grid math, negative coordinates, voxel DBSCAN, and point DBSCAN.
   - `main_voxel_dbscan.cpp`: Executable demo of Voxel-Level DBSCAN.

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

---

## 4. Computational Complexity & Advantages

| Feature / Metric | Naive DBSCAN | $k$-d Tree DBSCAN | Point-Level Voxel DBSCAN | Voxel-Level DBSCAN |
| :--- | :--- | :--- | :--- | :--- |
| **Index Construction** | None ($O(1)$) | $O(N \log N)$ | $O(N)$ (Hash table) | $O(N)$ (Hash table) |
| **Neighbor Query Time** | $O(N)$ per point | $O(\log N)$ average | $O(1)$ expected | $O(1)$ per voxel |
| **Total Time Complexity** | **$O(N^2)$** | **$O(N \log N)$** | **$O(N)$ expected** | **$O(N + V)$** |
| **Clustering Graph Size** | $N$ points | $N$ points | $N$ points | **$V$ voxels ($V \ll N$)** |
| **Memory Overhead** | $O(1)$ extra | $O(N)$ pointer nodes | $O(N)$ hash buckets | $O(N + V)$ |
| **Memory Cache Locality** | Poor | Poor (tree hops) | Moderate (hash table) | High (voxel aggregation) |

### Key Advantages of Voxel-Level DBSCAN:
- **Graph Reduction ($V \ll N$)**: In typical LiDAR clouds (e.g., $10^6$ points), points are tightly concentrated on surfaces and objects. Many points fall into the same voxels, compressing the problem into tens of thousands of active voxels ($V$). The BFS traversal runs only over $V$ elements.
- **Constant Neighbor Queries**: Neighborhood lookups query a fixed 27-cell stencil regardless of total cloud size.
- **Linear Memory & Time**: Both insertion and cluster assignment scale strictly with $O(N)$.

---

## 5. Roadmap: Planned Clustering Algorithms

The voxel grid serves as a foundation for multiple grid-based spatial algorithms:

1. **Density-Similarity Clustering (Iso-Density / Level-Set)**:
   - Clusters adjacent voxels that exhibit comparable point density:
     $$|\rho(V_1) - \rho(V_2)| \le \tau_{\text{diff}} \quad \text{or} \quad \frac{\min(\rho_1, \rho_2)}{\max(\rho_1, \rho_2)} \ge \alpha$$
   - Useful for segmenting objects of varying density regimes (e.g., dense object cores vs. sparse foliage or background spray).

2. **Occupancy Connected Components (Euclidean Cluster Extraction)**:
   - Merges all adjacent non-empty voxels into clusters regardless of density.
   - Ultra-fast $O(V)$ obstacle extraction for real-time robotic navigation and automotive LiDAR.

3. **Density-Peak / Watershed Gradient Clustering**:
   - Computes local discrete density gradients across the 27-neighborhood.
   - Traverses uphill toward local density maxima to cleanly separate touching clusters.

4. **Surface Normal & Geometric Region Growing**:
   - Computes local covariance and normal vectors for each voxel.
   - Merges adjacent voxels sharing aligned surface normals ($\vec{n}_1 \cdot \vec{n}_2 \ge \cos \theta$) to extract planar and geometric structures (walls, floors, obstacles).

---

## 6. Directory Structure

```text
Lin-DBSCAN/
├── include/
│   ├── PointDBSCAN.h       # Point-level DBSCAN class declaration
│   ├── VoxelDBSCAN.h       # Voxel-level DBSCAN class declaration
│   └── VoxelGrid.h         # Core 3D spatial hash grid & VoxelCell definitions
├── src/
│   ├── PointDBSCAN.cpp     # Point-level DBSCAN implementation
│   ├── VoxelDBSCAN.cpp     # Voxel-level DBSCAN implementation
│   └── VoxelGrid.cpp       # Grid construction & neighborhood querying
├── tests/
│   ├── test_point_dbscan.cpp   # Unit tests for PointDBSCAN
│   ├── test_voxel_dbscan.cpp   # Unit tests for VoxelDBSCAN
│   └── test_voxel_grid.cpp     # Unit tests for VoxelGrid hashing & bounds
├── .vscode/
│   └── tasks.json          # Build configurations for VS Code
├── .gitignore
├── main_voxel_dbscan.cpp   # Executable demonstration program
└── README.md               # Project documentation
```

---

## 7. Building and Running

### Prerequisites
- A C++17 compliant compiler (`g++`, `clang++`, or MSVC).
- *(Optional for 2D visualization)* Python 3 with `matplotlib` (`pip install matplotlib`).

### Compile the Voxel-Level DBSCAN Executable
```powershell
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/VoxelDBSCAN.cpp main_voxel_dbscan.cpp -o voxel_dbscan.exe
```

### Command-Line Personalization
`voxel_dbscan.exe` supports highly customizable command-line arguments:

```text
Options:
  -n, --points <int>         Total number of points to generate (default: 600)
  -d, --dim <2|3>            Number of dimensions (default: 2)
  -e, --epsilon <float>      Voxel edge size / DBSCAN epsilon (default: 1.5)
  -m, --min-pts <int>        MinPts required in neighborhood (default: 5)
  -b, --bounds <min> <max>   Symmetric boundaries for all axes (e.g. -b -50 50)
      --min-x <float>        Minimum boundary for X axis
      --max-x <float>        Maximum boundary for X axis
      --min-y <float>        Minimum boundary for Y axis
      --max-y <float>        Maximum boundary for Y axis
      --min-z <float>        Minimum boundary for Z axis (3D only)
      --max-z <float>        Maximum boundary for Z axis (3D only)
  -k, --clusters <int>       Number of synthetic cluster centers (default: 4)
      --cluster-std <float>  Spread (std deviation) of cluster points (default: 2.0)
      --noise <float>        Fraction of uniform random noise [0.0 - 1.0] (default: 0.1)
      --seed <int>           Random seed for reproducibility (default: 42)
      --no-plot              Do not display matplotlib plot window in 2D
  -h, --help                 Display help message and exit
```

#### Example Runs:
```powershell
# 2D Clustering with 1000 points, 5 clusters, bounds [-40, 40], and interactive plot
.\voxel_dbscan.exe -d 2 -n 1000 -e 1.5 -m 5 -k 5 -b -40 40

# 3D Clustering with 10,000 points across bounds [-100, 100]
.\voxel_dbscan.exe -d 3 -n 10000 -e 2.5 -m 8 -k 6 -b -100 100

# 2D Clustering without plot display (for batch or headless environments)
.\voxel_dbscan.exe -d 2 -n 800 --no-plot
```

### Run the Test Suites

**1. Voxel-Level DBSCAN Tests:**
```powershell
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/VoxelDBSCAN.cpp tests/test_voxel_dbscan.cpp -o test_voxel_dbscan.exe
.\test_voxel_dbscan.exe
```

**2. Point-Level DBSCAN Tests:**
```powershell
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp src/PointDBSCAN.cpp tests/test_point_dbscan.cpp -o test_point_dbscan.exe
.\test_point_dbscan.exe
```

**3. Voxel Grid Core Tests:**
```powershell
g++ -std=c++17 -Wall -Wextra -Iinclude src/VoxelGrid.cpp tests/test_voxel_grid.cpp -o test_voxel_grid.exe
.\test_voxel_grid.exe
```
