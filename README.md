# SmogCast CCP-1 — Phase 1 (Dataset-integrated serial baseline)

## Contents
- `smogcast.cpp` — serial 2D advection-diffusion baseline with CSV input.
- `data/pakistan_air_quality_final_clean_v2.csv` — Kaggle air-quality/weather dataset used by this project.
- `A1.1.docx` ... `A1.4_Baseline_Characterization.docx` — Phase 1 activity documents.
- `SMOGCAST_Phase1_Final_Report.docx` — consolidated report.

## Build and run
Requires a C++11-or-newer compiler.

```bash
g++ -O2 -std=c++11 smogcast.cpp -o smogcast
./smogcast
```

To provide a different CSV path:
```bash
./smogcast path/to/dataset.csv
```

The CSV must contain `city`, `pm2_5`, `wind_speed`, and `wind_direction` columns. The program filters rows for `Lahore`, skips malformed numeric records, and uses the observed Lahore PM2.5 mean as the initial concentration level for the simulation. It reports the number of Lahore records and descriptive wind statistics loaded from the dataset.

## Dataset integration and modelling limitation
The attached Kaggle file contains 21,840 hourly records for 10 Pakistani cities from 2025-11-06 through 2026-02-04. The serial simulation currently uses the Lahore subset (2,184 rows). This is a **station/time-series dataset, not a measured 2D Lahore concentration grid**. Therefore it informs the baseline initial condition; the spatial enhancement and constant source term remain explicit modelling assumptions. The code does not claim that the CSV supplies gridded observations, district boundaries, population, emissions, or a 48-hour forecast ground truth.

The wind statistics are reported for traceability. The numerical baseline retains the brief's fixed, bounded `U=V=1.5 m/s` so the S/M stability conditions remain reproducible; the dataset wind values are not silently treated as m/s because the source file's unit convention needs independent confirmation.

## Important reproducibility note
Execution times and output statistics must be regenerated on the machine/compiler used for submission. Do not reuse timings from the earlier synthetic-initialization version. Run the command above and paste the actual output into the report before submission.

## Dataset source
Kaggle dataset supplied by the student: `pakistan_air_quality_final_clean_v2.csv`. Add the exact Kaggle dataset URL and author/license here before final submission.

## AI assistance disclosure
AI assistance was used to help integrate CSV input, explain debugging changes, and revise documentation. Team members should review and understand the submitted code and disclose assistance according to course rules.
