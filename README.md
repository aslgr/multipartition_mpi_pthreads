# MPI + Pthreads Multipartition

A hybrid parallel implementation of a data multipartitioning algorithm in C using **MPI** and **POSIX Threads (Pthreads)**.

The project explores shared-memory and distributed-memory parallelism by combining multiple MPI processes with multiple threads per process, while evaluating performance across different multi-node configurations.

## Overview

The goal of this project is to partition a large array of `long long` values into multiple ranges, or bins, according to a set of partition limits.

Given an input array, the algorithm produces:

* A partitioned output array, where values belonging to the same bin are grouped together.
* A `Pos` array containing the starting position of each bin in the output.

The implementation uses a hybrid parallel approach:

* **MPI** distributes the workload across processes and nodes.
* **Pthreads** parallelizes the local partitioning performed by each MPI process.

After local partitioning, the resulting bins are redistributed among MPI processes so that each process becomes responsible for a subset of the global bins.

## Implementation

### Pivot Selection

Each MPI process generates its local portion of the input and selects a subset of pivots.

The pivots are gathered by rank 0 using `MPI_Gather`, sorted, and used to generate the global partition limits. These limits are then distributed to all processes using `MPI_Bcast`.

### Local Partitioning with Pthreads

Local partitioning uses a persistent thread pool to avoid the overhead of repeatedly creating and destroying threads.

Each thread:

1. Processes a portion of the local input.
2. Counts how many elements belong to each bin.
3. Uses calculated offsets to write its elements into the correct positions of the output array.

A single-threaded execution path is also available and is used as the serial reference for performance measurements.

### MPI Redistribution

After local partitioning, bins are redistributed between MPI processes.

Adjacent bins assigned to the same destination process are grouped together and exchanged using collective MPI operations:

* `MPI_Alltoall`
* `MPI_Alltoallv`

The receiving process then reconstructs its portion of the globally partitioned array.

### Correctness Verification

The optional `-Verify` flag enables both local and global correctness checks.

Local verification ensures that elements were placed in the correct bins, while global verification checks the result after MPI redistribution.

The final verification result combines the checks performed across all MPI processes and execution rounds.

## Technologies

* C
* MPI
* POSIX Threads (Pthreads)
* SLURM
* GNU Make
* Linux

## Project Structure

```text
mpi-pthreads-multipartition/
│
├── README.md
├── Makefile
├── .gitignore
│
├── src/
│   ├── faixas_mpi.c
│   └── chrono.c
│
├── scripts/
│   ├── exp1_1node_8mpi_1thread.sh
│   ├── exp2_2nodes_4mpi_2threads.sh
│   └── exp3_4nodes_2mpi_4threads.sh
│
└── docs/
    ├── relatorio.pdf
    └── planilhas.ods
```

### `src/`

Contains the main implementation of the multipartitioning algorithm and the timing utilities used for performance measurements.

### `scripts/`

Contains the SLURM scripts used to reproduce the three experimental configurations evaluated in the project:

* `exp1_1node_8mpi_1thread.sh`: 1 node, 8 MPI processes per node, and 1 thread per process.
* `exp2_2nodes_4mpi_2threads.sh`: 2 nodes, 4 MPI processes per node, and 2 threads per process.
* `exp3_4nodes_2mpi_4threads.sh`: 4 nodes, 2 MPI processes per node, and 4 threads per process.

All configurations use a total of 8 MPI processes and execute the benchmark with correctness verification enabled.

### `docs/`

Contains the original supporting material produced for the academic project:

* `relatorio.pdf`: original project report describing the implementation, experimental methodology, results, and discussion.
* `planilhas.ods`: spreadsheet containing the experimental measurements and calculations used during the performance analysis.

The original documentation is written in Portuguese.

## Building

The project requires an MPI implementation with `mpicc` and support for POSIX threads.

Compile the project using:

```bash
make
```

This generates the executable:

```text
MPI+Pthreads-Multipartition
```

To remove the compiled executable:

```bash
make clean
```

## Usage

The program can be executed with:

```bash
mpirun -np <processes> ./MPI+Pthreads-Multipartition \
    <elements> <pivots> <bins> <threads> <rounds> [-Verify]
```

For example:

```bash
mpirun -np 8 ./MPI+Pthreads-Multipartition \
    32000000 32000 512 4 10 -Verify
```

The parameters represent:

* `elements`: total number of elements.
* `pivots`: number of pivots used to determine partition limits.
* `bins`: number of partitions.
* `threads`: number of Pthreads per MPI process.
* `rounds`: number of benchmark repetitions.
* `-Verify`: optional correctness verification.

## Experiments

Performance was evaluated using **32 million elements**, **32,000 pivots**, **512 bins**, **10 repetitions**, and a total of **8 MPI processes**.

Three configurations were tested:

| Configuration | Nodes | MPI Processes / Node | Threads / Process |
| ------------- | ----: | -------------------: | ----------------: |
| Experiment 1  |     1 |                    8 |                 1 |
| Experiment 2  |     2 |                    4 |                 2 |
| Experiment 3  |     4 |                    2 |                 4 |

The experiments were executed on a cluster using SLURM with exclusive node allocation.

## Results

| Configuration | Avg. Parallel Time | Avg. Speedup |
| ------------- | -----------------: | -----------: |
| Experiment 1  |            0.838 s |       5.661x |
| Experiment 2  |            0.969 s |       4.881x |
| Experiment 3  |        **0.785 s** |   **6.002x** |

Experiment 3 achieved the best overall performance, reaching an average throughput of **40.79 MEPS** and a **6.002x speedup** over the serial partitioning implementation.

All evaluated configurations passed both local and global correctness checks.

The experiments also highlight an important trade-off in hybrid parallel applications: increasing computational resources does not necessarily lead to linear performance gains due to synchronization overhead, memory movement, and inter-node communication costs.