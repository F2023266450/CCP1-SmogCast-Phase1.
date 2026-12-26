# SmogCast: a 48-hour smog forecast for Lahore

Phase 1 (A1.1 to A1.4) of CCP-1, CC425 Parallel and Distributed Computing, Fall 2026.

A serial C++17 program that forecasts PM2.5 on a 120 km x 120 km region around Lahore. It is the verified baseline for the OpenMP, MPI and CUDA versions planned for Phase 2.

> Results are model output with synthetic emissions. They are not a real forecast.

## Objectives

- Solve the advection-diffusion equation from the guidelines with a 5-point stencil.
- Report hourly district statistics, exposure, threshold counts and the top 20 hotspots.
- Check correctness with independent tests.
- Measure the baseline and predict parallel performance.

## Phase 1 activities

| Activity | File |
|---|---|
| A1.1 Problem formulation | `docs/A1.1_Problem_Formulation.docx` |
| A1.2 Dependency analysis and decomposition | `docs/A1.2_Dependency_Analysis_and_Decomposition.docx` |
| A1.3 Serial baseline and methodology | `docs/A1.3_Serial_Baseline_and_Methodology.docx`, `src/`, `tests/` |
| A1.4 Characterization and model | `docs/A1.4_Baseline_Characterization_and_Model.docx` |
| Full report | `docs/Final_Phase1_Report.docx` and `.pdf` |
| Requirement checklist | `docs/COMPLIANCE_CHECKLIST.md` |

## Requirements

- A C++17 compiler: g++ 9 or newer, or clang++. Tested with g++ 13.3.0 and clang++ 18.1.3 on Linux.
- No other libraries. CMake 3.10 or newer is optional.

## Dataset

"Pakistan Air Quality & Weather (10 Cities)" from Kaggle, included at `dataset/original/pakistan_air_quality_final_clean_v2.csv`. If you download it again, keep that name and folder. Details and limits are in `dataset/DATASET_INFO.md`.

## Build and run on Linux, macOS or WSL

Run these from the project folder.

```
bash scripts/build.sh          # makes build/smogcast and build/smogcast_tests
bash scripts/run_tests.sh      # 63 checks
bash scripts/run.sh            # tiers S and M, writes outputs/
bash scripts/run.sh all        # also tier L, ensembles and the model (about 7 minutes)
```

Running the scripts replaces the files in `outputs/` with your own results.

With CMake instead:

```
cmake -S . -B build
cmake --build build
ctest --test-dir build         # needs CMake 3.20 or newer
```

## Build and run in Windows PowerShell

Install g++ (for example from MSYS2 or WinLibs) and add it to the PATH. This script was written for Windows but has not been tested on it.

```
powershell -ExecutionPolicy Bypass -File scripts\build_and_run.ps1
```

## Single runs

```
./build/smogcast --tier S --reps 20
./build/smogcast --tier M --reps 5
./build/smogcast --tier S --members 16
./build/smogcast --model --reps 3
./build/smogcast --help
```

On Windows use `.\build\smogcast.exe`.

**Online compiler:** paste `standalone/smogcast_single_file.cpp`, choose C++17 and press Run. Without the CSV it says so and uses generated weather, so its numbers differ from this repository.

## Outputs

| File | Contents |
|---|---|
| `outputs/tier_S/S_hourly_stats.csv` | Each hour: exposure, cells above 150 and 250, mean and maximum for 9 districts |
| `S_hotspots.csv` | Top 20 cells each hour, with position in km |
| `S_exceedance_1km.csv` | Share of members whose 1 km mean passed the threshold in any hour. With one member it is 0 or 1 |
| `S_final_field.csv` | Every cell at hour 48 (tiers S and M only) |
| `console.txt` | What the program printed |
| `outputs/timing_results.csv` | Every timed repetition |
| `outputs/test_results.txt` | Expected and observed value of each check |
| `outputs/performance_model.txt` | Model calibration, errors and Amdahl table |
| `outputs/callgrind.txt`, `build_checks.txt`, `sensitivity.txt` | Profiler, compiler and sensitivity checks |

Tier M files start with `M_`. Concentrations are in ug/m3.

## Measuring performance

The program times the 48-hour loop with `std::chrono::steady_clock` and reports the fastest repetition. Reading input and writing files are timed separately. Close other programs first. If you use times from your own computer in a report, replace all of them and the hardware description.

## Comparing results

```
./build/smogcast --compare outputs/tier_S/S_final_field.csv reference/S_final_field.csv
```

`reference/` holds this program's own output from an earlier verified build. The instructor supplied no reference output, so this only detects later changes.

## Folders

`src/` program, `tests/` checks, `scripts/` build and run, `dataset/` input, `outputs/` results, `screenshots/` terminal captures, `docs/` reports and diagrams, `standalone/` one-file version, `reference/` saved results.

## Known limitations

- Emissions, population, districts and ensemble winds are generated, because the dataset has one point for Lahore.
- One wind value covers the whole region each hour.
- The forecast has not been compared with observed PM2.5.
- Timings come from a shared cloud machine and vary by up to a factor of two.
- The parallel versions are designs only.

## AI assistance

Claude (Anthropic) was asked to complete Phase 1 from the course guidelines and the dataset. It wrote the C++ program, tests, scripts and this README, ran the experiments, and drafted the reports in `docs/`. The team reports that the instructor allowed AI for both the code and the reports.

## References

- CC425 PDC: Complex Computing Problems (CCP), Fall 2026. Course guidelines.
- Pakistan Air Quality & Weather (10 Cities). Dataset, Kaggle.
- I. Foster, *Designing and Building Parallel Programs*, 1995.
- G. M. Amdahl, "Validity of the single processor approach to achieving large scale computing capabilities", AFIPS, 1967.
