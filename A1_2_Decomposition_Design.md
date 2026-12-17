A1.2 – Dependency Analysis and Decomposition Design
1. Introduction
SmogCast uses a two-dimensional grid to simulate the movement and spread of PM2.5 pollution across Lahore.
Each grid cell represents the PM2.5 concentration at a particular geographical location. The concentration of each cell is updated using its four neighboring cells through a 5-point stencil.
The main objective of decomposition is to divide the computational workload into smaller tasks that can be processed efficiently using parallel computing platforms.
2. Dependency Analysis
The simulation uses a 5-point stencil pattern.
Each cell depends on:
•	Its top neighboring cell.
•	Its bottom neighboring cell.
•	Its left neighboring cell.
•	Its right neighboring cell.
•	Its previous concentration value.
These dependencies must be handled correctly during every simulation step.
Double Buffering
Double buffering is required to maintain correctness.
We will use two separate arrays:
1.	Current array: Stores concentration values from the previous time step.
2.	Next array: Stores newly calculated concentration values.
After calculating all cells, the arrays are swapped.
This prevents newly calculated values from affecting other calculations in the same time step.
Halo Cells
Halo cells are additional boundary cells used to exchange neighboring data between partitions.
For a 5-point stencil, a halo width of one cell is sufficient for neighboring-cell communication.
Halo cells are particularly important for MPI because different processes may calculate different portions of the grid.
3. Foster's Four-Step Methodology
Step 1 – Partitioning
The complete 2D grid will be divided into smaller sections.
We will investigate two possible approaches:
•	Domain decomposition: Divide the geographical grid into smaller blocks or rows.
•	Ensemble decomposition: Assign different ensemble members to different processors.
Each ensemble member performs a separate simulation using perturbed wind conditions.
Step 2 – Communication
Communication is required when a calculation needs information from another partition.
For domain decomposition:
•	Neighboring partitions exchange boundary cells.
•	MPI processes communicate halo values.
•	Synchronization is required after exchanging boundary information.
For ensemble decomposition:
•	Different ensemble members can run independently.
•	Results are combined when calculating probabilities and statistics.
Step 3 – Agglomeration
Small computational tasks will be grouped into larger tasks to reduce communication overhead.
For example:
•	Multiple grid rows can be assigned to one OpenMP thread.
•	Larger grid blocks can be assigned to MPI processes.
•	Multiple grid cells can be processed by CUDA thread blocks.
This reduces unnecessary communication and improves computational efficiency.
Step 4 – Mapping
Tasks will be assigned to suitable computing resources.
•	OpenMP: Assign grid rows or blocks to CPU threads.
•	MPI: Assign grid partitions or ensemble members to different processes.
•	CUDA: Assign grid-cell calculations to GPU threads.
The final mapping will depend on hardware availability and measured performance.
4. Proposed Parallelization Strategies
OpenMP Strategy
We propose row-wise parallelization using OpenMP.
Different CPU threads will calculate different grid rows. Double buffering will ensure that all threads read the same previous time-step values.
Reduction operations will be used to calculate district statistics and other required results.
MPI Strategy
We propose two possible approaches:
1.	Domain decomposition, where the grid is divided among MPI processes.
2.	Ensemble decomposition, where different processes calculate different ensemble members.
For domain decomposition, neighboring processes will exchange halo cells. Global statistics can be combined using MPI collective operations such as Allreduce.
CUDA Strategy
We propose a two-dimensional CUDA grid.
GPU threads will calculate individual grid cells, while thread blocks will organize the computation.
The concentration fields should remain in GPU memory during simulation to reduce unnecessary data transfers.
Reduction operations will be used for statistical calculations.
5. Rejected Alternatives
In-place Stencil Updating
We reject updating the same array directly because newly calculated values could affect neighboring calculations within the same time step.
This would produce incorrect results.
Excessive Small-Task Partitioning
We reject creating too many tiny tasks because scheduling and communication overhead may become greater than the computational benefit.
Communication-Free Domain Decomposition
We reject domain decomposition without halo exchange because boundary cells require neighboring values from adjacent partitions.
Ignoring these dependencies would produce incorrect results.
6. Workload and Computational Complexity
The project provides four problem tiers.
Tier	Grid Size	Time Steps
S	120 × 120	1,200
M	480 × 480	5,232
L	1,200 × 1,200	15,360
XL	2,400 × 2,400	38,400
The computational workload increases significantly as grid resolution becomes finer.
Each simulation step updates every grid cell. Therefore, the approximate computational complexity for one ensemble member is:
O(N × T)
Where:
•	N represents the number of grid cells.
•	T represents the number of simulation time steps.
For multiple ensemble members, the workload increases further.
7. Hourly Reductions
After every simulated hour, the program must calculate:
•	District average PM2.5 concentrations.
•	District maximum concentrations.
•	Population-weighted exposure.
•	Number of cells exceeding specified thresholds.
•	Top 20 hotspot cells.
These operations require reduction and aggregation techniques.
They will be considered when designing the OpenMP, MPI and CUDA implementations.
8. Conclusion
The SmogCast problem contains data dependencies because each grid cell requires information from neighboring cells.
Double buffering will maintain correctness, while halo exchange will support communication between distributed grid partitions.
We propose OpenMP row-wise parallelization, MPI domain or ensemble decomposition, and CUDA two-dimensional grid processing.
These are initial design proposals that will be evaluated during future implementation and performance testing.

