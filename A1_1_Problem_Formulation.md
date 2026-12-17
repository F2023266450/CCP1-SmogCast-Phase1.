A1.1 – Problem Formulation
CCP-1: SmogCast – A 48-Hour Smog Forecast for Lahore
1. Introduction
Smog is a major environmental and public health problem in Lahore. High PM2.5 concentrations can cause serious health problems, especially for children, elderly people and patients with respiratory diseases.
The purpose of SmogCast is to develop a computational system that predicts PM2.5 concentrations across a 120 km × 120 km region around Lahore for the next 48 hours.
The system will use wind forecasts, emission sources and a two-dimensional advection-diffusion model to simulate the movement and spread of smog.
The main objective is to produce a reliable forecast within 60 minutes so that authorities can make informed decisions before issuing public advisories at 8 PM.
2. Problem Statement
The main challenge is to process a large geographical grid and calculate smog concentrations for multiple time steps and ensemble members.
The system must provide accurate predictions while meeting time, memory and computing resource limitations.
The project involves several conflicting requirements, including high resolution, prediction accuracy, ensemble size and execution time.
Our team will analyze these requirements and develop a suitable computational strategy.
3. Stakeholder Analysis
Stakeholder	Main Requirements	Conflicting Requirements
Air-quality cell	Timely and reliable smog forecasts	High resolution and large ensembles require more computing resources
School Education Department	Reliable district-level school closure decisions	False alarms may cause unnecessary school closures
Hospitals and Health Department	Early warnings and identification of dangerous hotspots	Coarse grids may hide local pollution hotspots
Citizens	Simple and honest public information	Officials may prefer a single summary number
Industry and Traffic Police	Emission restrictions based on evidence	Precautionary restrictions may affect their operations
University Computing Centre	Limited node-hours and controlled GPU usage	High-resolution simulations require more resources
4. System Requirements
The system must satisfy the following requirements:
R1 – Timeliness: Complete the 48-hour forecast within 60 minutes, including input and output operations.
R2 – Resolution: Support 100 m or finer resolution near schools, while 250 m resolution is acceptable for district statistics.
R3 – Uncertainty: Use at least 16 ensemble members to estimate the probability of exceeding PM2.5 thresholds.
R4 – Correctness: Parallel implementations must produce results within a justified tolerance of the serial baseline.
R5 – Outputs: Generate hourly district statistics, population-weighted exposure, top-20 hotspots and a 1 km exceedance-probability map.
R6 – Resources: Stay within the available computing resource limits. GPU access is limited to 30 minutes.
R7 – Communication: Produce a two-page advisory brief showing forecast uncertainty clearly.
5. Conflicting Requirements
The major conflicts in this project are:
1.	Higher grid resolution improves spatial detail but increases computational workload.
2.	More ensemble members improve uncertainty estimation but increase execution time.
3.	Faster execution may require reducing resolution or ensemble size.
4.	GPU acceleration may improve performance, but GPU availability is limited.
5.	Public safety requires reliable warnings, while unnecessary warnings can cause economic and educational disruption.
The team must find a reasonable balance between these requirements.
6. Proposed Assumptions
The following are initial team assumptions and must be reviewed against the instructor's supplied data and generator:
1.	The instructor-provided synthetic data will be used for all experiments.
2.	The simulation will cover the complete 48-hour forecast period.
3.	The development tier S will be used first to verify the program.
4.	Tier M will be used for additional baseline testing.
5.	At least 16 ensemble members will be considered in the proposed design.
6.	Floating-point differences will be handled using a documented numerical tolerance.
7.	The team will initially investigate both ensemble parallelism and domain decomposition.
These assumptions may be revised when testing and implementation provide further evidence.
7. Measurable Acceptance Criteria
Requirement	Acceptance Criteria
Execution time	Complete forecast within 60 minutes
Ensemble size	At least 16 members
Correctness	Pass comparison against the serial reference within the justified tolerance
District statistics	Produce hourly district means and maximum values
Exposure	Calculate population-weighted exposure
Hotspots	Identify the top 20 hotspot cells
Public output	Generate the required 1 km exceedance-probability map
8. Conclusion
SmogCast is a complex computing problem because it involves multiple stakeholders, conflicting requirements, large computational workloads and limited hardware resources.
The team will analyze the computational dependencies, develop a verified serial baseline and investigate suitable parallelization strategies.
The final objective of Phase 1 is to establish a clear problem definition and a reliable performance baseline for future development.

