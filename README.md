# SmogCast Phase 2: OpenMP, MPI and CUDA versions

Phase 2 (A2.1 to A2.3) of CCP-1, CC425 Parallel and Distributed Computing, Fall 2026.

A 48-hour PM2.5 forecast on a 120 km x 120 km region around Lahore, in four versions that take the same input and write the same files: serial, OpenMP, MPI and CUDA.

> Results are model output with synthetic emissions. They are not a real forecast.

## Status

| Version | Compiled | Run and compared with serial |
|---|---|---|
| Serial (Phase 1 baseline) | yes | reference |
| OpenMP | yes | yes, tiers S, M, L in full, XL for 1 hour |
| MPI, blocks and ensemble | yes | yes, tiers S, M, L in full, XL for 1 hour (ensemble: S and M) |
| CUDA | yes, nvcc 12.0 and 13.0 | yes, on a Tesla T4 GPU: tiers S, M, L in full, XL for 1 hour |

## One command

```
bash run_all.sh          # build, all tests, tool checks, matrix, outputs (about 20 minutes on 2 cores)
bash run_all.sh quick    # tier S matrix only (about 6 minutes)
```

A version whose compiler or hardware is missing is reported as SKIPPED or NOT RUN, never as passed.

## What to install

Ubuntu 24.04, or Windows with WSL Ubuntu:

```
sudo apt install g++ openmpi-bin libopenmpi-dev                  # serial, OpenMP, MPI
sudo apt install clang libomp-dev libclang-rt-18-dev             # race checks (optional)
```

CUDA needs an NVIDIA GPU, its driver and the CUDA Toolkit 11 or newer. If your g++ is too new for your CUDA version, name an older one: `NVCCFLAGS="-ccbin g++-12" bash scripts/build.sh`.

Used here: g++ 13.3.0, Open MPI 4.1.6, clang++ 18.1.3, nvcc 12.0.140 with g++ 12. See `outputs/platform.txt`.

## Build

```
bash scripts/build.sh
```

This makes the programs in `build/`. Other compilers: `CXX=... MPICXX=... MPIRUN=... NVCC=... bash scripts/build.sh`.

By hand, for one version:

```
CORE=$(ls common/*.cpp | grep -v driver.cpp)
F="-std=c++17 -O3 -ffp-contract=off -Wall -Wextra"
g++ $F common/driver.cpp $CORE serial/simulation.cpp -o build/smogcast_serial
g++ $F -fopenmp common/driver.cpp $CORE openmp/simulation_omp.cpp -o build/smogcast_omp
mpicxx $F mpi/*.cpp $CORE serial/simulation.cpp -o build/smogcast_mpi
nvcc -std=c++17 -O3 --fmad=false -Xcompiler -ffp-contract=off common/driver.cpp $CORE cuda/simulation_cuda.cu -o build/smogcast_cuda
```

## Run

```
./build/smogcast_serial --tier M
./build/smogcast_omp --tier M --threads 4
mpirun -np 4 ./build/smogcast_mpi --tier M                       # blocks, arrangement chosen by MPI
mpirun -np 6 ./build/smogcast_mpi --tier M --dims 3x2            # 3 rows x 2 columns of processes
mpirun -np 4 ./build/smogcast_mpi --mode ensemble --members 16   # whole members shared out
./build/smogcast_cuda --tier M
```

Add `--oversubscribe` after `mpirun` if it refuses to start more processes than you have cores.

| Option | Meaning | Default |
|---|---|---|
| `--tier S\|M\|L\|XL` | 1 km, 250 m, 100 m, 50 m | S |
| `--hours N` | 1 to 48 | 48 |
| `--members N` | ensemble members, 1 to 32 | 1 |
| `--reps N` | repeat and report the fastest | 1 |
| `--out DIR` | write result files into an existing folder | none |
| `--field` | with `--out`, also write raw fields for the comparison tool | off |
| `--seed N` | seed of the ensemble winds | 425 |
| `--start "T"` | forecast start | 2026-01-14 18:00:00 |
| `--synthetic` | generated weather, no CSV | off |

## Reproducing each reported result

| Result in the reports | Command | Output |
|---|---|---|
| Test matrix | `bash scripts/verify.sh` | `outputs/verification/test_matrix.csv` |
| Component tests | `bash scripts/component_tests.sh` | `outputs/verification/component_tests.txt` |
| Race, memory, deadlock, repeat runs | `bash scripts/check_tools.sh` | `outputs/verification/tool_checks.txt` |
| Result files, quick timings, Phase 1 regression | `bash scripts/run_examples.sh` | `outputs/serial`, `openmp`, `mpi`, `phase1_regression.txt` |
| GPU tests | `bash scripts/gpu_tests.sh` on a machine with a GPU | `outputs/gpu/gpu_report.txt` |
| Compile check for GPU generations | commands inside the file | `outputs/verification/cuda_compile_check.txt` |

Times depend on the machine. Everything else should repeat, except the last digits of hourly sums with several threads (see A2.2).

## CUDA on a real GPU

All GPU tests passed on a Tesla T4 in Google Colab. The log is `outputs/gpu/gpu_report.txt`. In `test_matrix.csv` the GPU cases say NOT RUN, because that file comes from a machine without a GPU. To repeat the GPU tests:

Free option: Google Colab.

1. Open colab.research.google.com, choose **File > Upload notebook** and pick `cuda/SmogCast_GPU_Colab.ipynb`.
2. Choose **Runtime > Change runtime type > T4 GPU**.
3. Run the cells in order and upload `SmogCast_Phase2.zip` when asked.
4. Put the downloaded `gpu_report.txt` in `outputs/gpu/`.

On your own machine with an NVIDIA GPU: `bash scripts/gpu_tests.sh`.

## Output files

| File | Contents |
|---|---|
| `*_hourly_stats.csv` | Each hour: exposure, cells above 150 and 250, mean and maximum of 9 districts |
| `*_hotspots.csv` | Top 20 cells each hour |
| `*_exceedance_1km.csv` | Share of members whose 1 km mean passed the threshold in any hour |
| `*_final_field.csv` | Every cell at hour 48 (tiers S and M; kept for serial only, the others are identical) |
| `*_final_field.bin`, `*_peak_maps.bin` | With `--field`: raw doubles for `compare_runs` |
| `*_near_threshold.csv` | With `--field`, serial: cells within the tolerance of a threshold |

Compare any two runs made with `--field`: `./build/compare_runs REFERENCE_DIR TEST_DIR S`.

## Folders

| Folder | Contents |
|---|---|
| `common/` | Input, grid, constants, output, options: used by every version |
| `serial/`, `openmp/`, `mpi/`, `cuda/` | One version each |
| `cuda/emulation/` | Test tool that runs the kernels on the CPU |
| `tests/` | Component tests, comparison tool, and the Phase 1 tests |
| `scripts/` | Build, test and run |
| `dataset/` | Fixed input. Details in `dataset/DATASET_INFO.md` |
| `reference/` | Phase 1 output, used as a regression check |
| `docs/` | Reports, checklist, contribution log |

## Input data

Real observations: hourly wind and PM2.5 for Lahore from the Kaggle dataset "Pakistan Air Quality & Weather (10 Cities)". Generated in the code: emissions, crop burning, population, districts and ensemble winds. The seed is fixed, so every run uses the same input.

## Known limitations

- The CUDA version was tested on one GPU model only, a Tesla T4.
- No instructor reference output exists. The reference is the Phase 1 serial program, which has its own 63 tests.
- The test machine has 2 virtual CPUs. More threads or processes share them, which is fine for correctness but says nothing about speed.
- MPI was tested on one machine with Open MPI only.
- XL was run for 1 hour, not 48.

## Git and contributions

Each member should commit their own work under their own name. `docs/CONTRIBUTION_LOG.md` is the weekly log to fill in.

## AI assistance

Claude (Anthropic) was asked to complete Phase 2 from the course guidelines and the Phase 1 project. It wrote the OpenMP, MPI and CUDA code, the tests, scripts and this README, ran the checks logged in `outputs/` (the team ran the GPU tests in Colab), and drafted the reports in `docs/`. The team reports that the instructor allowed AI for the code and the reports.

## References

- CC425 PDC: Complex Computing Problems (CCP), Fall 2026. Course guidelines.
- OpenMP Architecture Review Board, *OpenMP Application Programming Interface*.
- Message Passing Interface Forum, *MPI: A Message-Passing Interface Standard*.
- NVIDIA, *CUDA C++ Programming Guide*.
