# Online VNE Simulator

C++17 implementation of VNE-BCP and the VNE-RFD-B, VNE-RFD-D, D-ViNE-LB, and R-ViNE-LB baselines.

## Environment and build

The code was tested on Ubuntu 22.04 with GCC 11.4, CMake 4.3, and GLPK 5.0.

```bash
sudo apt install build-essential cmake libglpk-dev
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

## Running experiments

Place each case under `examples/<case>/` with matching `substrate_<seed>.txt` and `requests_<seed>.txt` files, then run:

```bash
./build/vne_sim --case <case> --algo VNE-BCP --seed 10 \
  --sample-mode paired --warmup 10000 --measurement-window 50000 \
  --results-dir results
```

Use `--input-dir /absolute/path/to/cases` to load cases from another location. `--results-dir` also accepts an absolute path.

`--seed N` loads seeds `0` through `N-1`; use `--seed-offset` to change the first seed. `paired` evaluates matching substrate/request seeds, while `cartesian` evaluates every combination.

Algorithms: `VNE-BCP`, `VNE-RFD-B`, `VNE-RFD-D`, `D-ViNE-LB`, and `R-ViNE-LB`.

Main options: `--threads`, `--horizon`, `--tau`, `--ksp`, `--delta`, `--max-d`, `--alpha`, `--beta`, `--lambda`, `--gamma`, `--vine-timeout`, `--vine-seed`, and `--vine-diagnostics`.

Each run writes `summary.csv`, `runs.csv`, and `requests.csv` to a timestamped result directory.

`requests.csv` includes `embedding_time_ms` alongside `accepted` (1/0) and `reason` for measurement-window requests, excluding warmup. `runs.csv` and `summary.csv` report total, accepted, and rejected embedding time sums and averages; averages use the corresponding request counts and are 0 for empty groups.

RFD precomputation is recorded separately as `initialization_ms` in `runs.csv` and `total_initialization_ms` in `summary.csv` (0 for BCP and ViNE). Embedding times exclude this initialization; existing runtime columns still include initialization and warmup.

## Baseline validation

The ViNEYard-LB implementations were cross-checked against a publicly available repository(https://github.com/shaeri/vne-sim) by Haeri and Trajkovic (IEEE Trans. Cybernetics, 2018). No public implementation of VNE-RFD was available for direct cross-validation. However, VNE-RFD consistently outperformed ViNEYard-LB on Columbus under both default and varying VNR arrival rates, consistent with the relative performance ordering reported in the original VNE-RFD study.
