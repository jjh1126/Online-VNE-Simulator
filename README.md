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

Algorithms: `VNE-BCP`, `VNE-RFD-B`, `VNE-RFD-D`, `D-ViNE-LB`, and `R-ViNE-LB`, plus the matched-search variants `VNE-RFD-G` and `VNE-BCP-G`.

Main options: `--threads`, `--horizon`, `--tau`, `--ksp`, `--delta`, `--max-d`, `--alpha`, `--beta`, `--lambda`, `--gamma`, `--vine-timeout`, `--vine-seed`, and `--vine-diagnostics`.

Each run writes `summary.csv`, `runs.csv`, and `requests.csv` to a timestamped result directory.

`requests.csv` includes `embedding_time_ms` alongside `accepted` (1/0) and `reason` for measurement-window requests, excluding warmup. `runs.csv` and `summary.csv` report total, accepted, and rejected embedding time sums and averages; averages use the corresponding request counts and are 0 for empty groups.

RFD precomputation is recorded separately as `initialization_ms` in `runs.csv` and `total_initialization_ms` in `summary.csv` (0 for BCP and ViNE). Embedding times exclude this initialization; existing runtime columns still include initialization and warmup.

## Matched-search ablation

VNE-RFD-G is a greedy variant using the original RFD-based objective within the
common embedding framework. VNE-BCP-G is a greedy variant using the original
Boundary Loss-based objective within the same framework. The pair compares the
contribution of each objective under the same search procedure.

Both variants refine the root placement using the RFD rule on every VNR. They
then follow BCP's virtual-node BFS and route each pending link on one
bandwidth-feasible minimum-hop path. They evaluate all unused CPU-feasible hosts
and commit the best feasible candidate without backtracking. The same workload
and seed reproduce the root choice, which uses the existing request-ID seed.

- Both variants use `--max-d` for root refinement. The legacy CLI accepts and
  records `--ksp` and `--delta`, which have no effect on either greedy search.
- VNE-RFD-G uses `--tau` for the RFD metric's path neighborhood and
  `--alpha`, `--beta`, and `--lambda` for the original candidate score.
  It scores the new node and its newly routed links using the weighted CPU and
  bandwidth-hop costs plus the weighted fragmentation change from the committed
  state immediately before the candidate.
- VNE-BCP-G uses `--beta` and `--gamma` (both default to 1). It scores the
  cumulative Boundary Loss change from the substrate state immediately before
  the VNR, weighted by the residual resources after the candidate.

From the simulator directory, run both variants on the archived Columbus inputs.

```bash
for algo in VNE-RFD-G VNE-BCP-G; do
  ./build/vne_sim --case zoo_columbus_load40 --input-dir ../inputs \
    --algo "$algo" --seed 10 --sample-mode paired --warmup 10000 \
    --measurement-window 50000 --results-dir results
done
```

## Baseline validation

The ViNEYard-LB implementations were cross-checked against a publicly available repository(https://github.com/shaeri/vne-sim) by Haeri and Trajkovic (IEEE Trans. Cybernetics, 2018). No public implementation of VNE-RFD was available for direct cross-validation. However, VNE-RFD consistently outperformed ViNEYard-LB on Columbus under both default and varying VNR arrival rates, consistent with the relative performance ordering reported in the original VNE-RFD study.
