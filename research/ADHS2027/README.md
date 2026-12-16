# Trajectory-Guided Ellipsoidal Abstractions for Reach-Avoid Control: reproducibility capsule

This capsule runs the experiments of the ADHS 2027 paper with Dionysos.jl. Each experiment
plans a nominal trajectory (a grid abstraction, then the cross-entropy method, CEM) and
certifies a chain of ellipsoids with affine feedback laws along it; E5 only plans.

## Run

On CodeOcean, *Reproducible Run* executes `./run` and writes to `/results`.

Locally, from this folder inside the Dionysos.jl repository:

    julia --project=. -e 'import Pkg; Pkg.instantiate()'
    julia --project=. --threads=auto run_all.jl                          # E1–E7
    julia --project=. --threads=auto experiments/E3_reverse_parking.jl   # one experiment

| variable | effect |
|---|---|
| `FIGURES=0` | no figures, no animations |
| `ANIMATIONS=0` | no animations |
| `RESULTS_DIR=path` | output folder (default `results/`) |
| `E5_VALIDATION=1` | E5 only: rng seeds 2–11, no figures |
| `E5_SEEDS=1` | E5 only: rng seeds 1–50, four runs each (cold/warm × σ_low/σ_high), Table 2; ≈ 2 h |
| `E5_DIAGNOSTIC=1` | E5 only: the same 200 runs stopped after 50 iterations; samples and CEM mean per iteration, saved to `results/e5_diagnostic.txt`; ≈ 15 min |

`E5_SEEDS=1` and `E5_DIAGNOSTIC=1` are not part of `run_all.jl`.

## Experiments

| | task | method | outputs | time | paper |
|---|---|---|---|---|---|
| E1 | swing a pendulum up | seed → CEM → chain | result, terminal ellipsoid; `fig_e1.pdf`, `e1.mp4` | 1 min | additional benchmark, not in the paper |
| E2 | drive a tractor-trailer nose first into a dead-end bay | seed → CEM → chain | result, rig clearance; `fig_e2.pdf`, `e2.mp4` | 1 min | Fig. 5(a) |
| E3 | turn, then back the trailer into the same bay | seed → CEM over 8 s → chain | result, ellipsoid sizes, rig clearance; `fig_e3.pdf`, `e3.mp4` | 1 min | "reverse variant" of Section 5.3 (the rig overlaps a wall) |
| E4 | reverse a tractor-trailer into a 9 m slot between two cars | seed → CEM over 10 s → chain | result, ellipsoid sizes, rig clearance; `fig_e4.pdf`, `e4.mp4` | 1.5 min | Fig. 5(b) and the 12.4 cm clearance |
| E5 | reach the target of a maze in 120 steps without collision | CEM from a cold (zero) or warm (abstraction) start, σ_low or σ_high | per run: iterations, J0, admissibility, time; `fig_e5_progress.pdf`, `fig_e5_quality.pdf`, `e5.mp4` | 3 min | Table 2 (`E5_SEEDS=1`) and the warm-start diagnostic (`E5_DIAGNOSTIC=1`) |
| E6 | the maze task, three certificates: uniform grid, tube grid, ellipsoidal chain | seed → CEM (nominal), then each certificate | success, states, state–input pairs, times; `fig_e6.pdf` | 1.5 min | Table 1 and Fig. 2 |
| E7 | from x_I, reach X_T1 or X_T2, choosing in X_D | three chains A → (B or C), junction checked | steps, success, junction; `fig_e7.pdf`, `e7_AB.mp4`, `e7_AC.mp4` | 1.5 min | Fig. 3 |

seed: grid abstraction (centre simulation); chain: backward ellipsoidal chain. Times: final
`run_all.jl` with animations, Apple M6 (12 cores), Julia 1.12.6, `--threads=auto`. The header
of each script gives the system, X, U, X_I, X_T, the method and the Dionysos components.
`figures/fig_articulated_parking.jl` draws Fig. 5 from data saved by E2 and E4.

## What is certified

1. The model is RK4 with one substep of Δt, with W = {0}; the constraints hold at the
   sampling instants only.
2. The obstacles constrain the tractor's rear axle (E2–E4). Full-body clearance is measured
   along the nominal and closed-loop trajectories (Δt/10 sampling), not certified. In E4, the
   0.5 m margin and the auxiliary obstacle are heuristics.
3. The linearization error is bounded with interval arithmetic on the box of each step.
4. Every SDP solution (Clarabel) is re-checked in floating point: LMIs posed with margin 1e-7,
   accepted at eigenvalue ≥ −1e-9. This is a numerical validation, not verified arithmetic.
5. Every closed loop of a chain uses its time-indexed policy (`FunnelController`).
6. E5 and E6 plan on RK4 with five substeps; every certificate and closed loop uses one
   substep.
7. Settings were tuned per benchmark; each script sets them in its sections 2 (planner) and 3
   (certifier), E5–E7 also in `lib/maze.jl`.
8. A failure to certify does not imply that the task is infeasible.

## Expected output

The summary lines of the final run, times replaced by `…`:

```
E1: success = true, 120 steps, failed_k = none, time = … s
x̄_N: distance to the target centre 0.246, terminal ellipsoid centred on the target box
Ω_N: centre [3.1416, 0.0], half-axes [0.2618, 1.0] (target half-widths [0.2618, 1.0])
E1: Ω_0 ⊇ [x0 ± r], r = (5.07°, 19.86°/s)
E2: success = true, 42 steps, failed_k = none, time = … s
E2: rig clearance to the walls: nominal -123.9 mm (trailer body, lower wall), closed loop from x0 -123.9 mm (trailer body, lower wall)
E2: Ω_0 ⊇ [x0 ± r], r = (4.87 cm, 4.87 cm, 0.49°, 0.49°)
E3: success = true, 80 steps, failed_k = none, time = … s
E3: smallest (x, y) semi-axis of the ellipsoids: p20 7.16 cm, median 9.66 cm, at x0 5.75 cm
E3: rig clearance to the walls: nominal -257.2 mm (tractor body, lower wall), closed loop from x0 -257.2 mm (tractor body, lower wall)
E3: Ω_0 ⊇ [x0 ± r], r = (2.87 cm, 2.87 cm, 0.29°, 0.08°)
E4: success = true, 100 steps, failed_k = none, time = … s
E4: smallest (x, y) semi-axis of the ellipsoids: p20 3.5 cm, median 6.52 cm, at x0 2.95 cm
E4: rig clearance to the cars: nominal 124.5 mm, closed loop from x0 125.0 mm (tractor body)
E4: Ω_0 ⊇ [x0 ± r], r = (1.47 cm, 1.47 cm, 0.15°, 0.07°)
E5 cold_local (rng 1): 500 iterations, iteration_limit, J0 = 107.80981901407094, admissible = false, first quality at --, … s
E5 warm_local (rng 1): 500 iterations, iteration_limit, J0 = 65.28553352071545, admissible = true, first quality at 117, … s
E5 cold_global (rng 1): 500 iterations, iteration_limit, J0 = 68.81511152997915, admissible = true, first quality at 323, … s
nominal: 93 steps
method             success  size             state–input pairs      planning  certif.   total
uniform grid       true     26285 cells      26285 × 49 = 1287965   … s    … s    … s
tube grid          true     10542 cells      10542 × 49 = 516558    … s   … s    … s
ellipsoidal chain  true     94 ellipsoids    93 feedback labels     … s   … s    … s
E6: Ω_0 ⊇ [x0 ± r], r = (4.54 cm, 4.54 cm, 0.91°)
E7 B: seed of 26 steps, H = 32, 262 CEM iterations, quality_center_stagnation
E7 B: 22 steps generated, 21 certified: success = true
E7 C: seed of 26 steps, H = 32, 292 CEM iterations, quality_center_stagnation
E7 C: 32 steps generated, 23 certified: success = true
E7 A: seed of 34 steps, H = 41, 500 CEM iterations, iteration_limit
E7 A: 40 steps generated, 40 certified: success = true
E7: junction Ω^A_N ⊆ Ω^B_0 ∩ Ω^C_0 ∩ X_D = true
E7 A: Ω_0 ⊇ [x0 ± r], r = (5.51 cm, 5.51 cm, 1.11°)
E7 B: Ω_0 ⊇ [x0 ± r], r = (6.67 cm, 6.67 cm, 1.34°)
E7 C: Ω_0 ⊇ [x0 ± r], r = (6.78 cm, 6.78 cm, 1.36°)
```

With `E5_SEEDS=1`, E5 ends with Table 2:

```
E5 seeds 1–50          σ_low                     σ_high
                       success  final cost       success  final cost
cold                   0/50     –                36/50    61.45–74.69
warm                   50/50    63.70–65.86      0/50     105.41
cold σ_high: first feasible iteration 284–499
…
```

With `E5_DIAGNOSTIC=1`, E5 ends with (the first line, a time estimate, omitted):

```
E5 diagnostic, rng seeds 1–50, CEM iterations 1–50; % of the 2000 samples: mean over seeds (min–max)
             collision-free samples                  admissible samples                      seeds with admissible mean
             it 1                it 1–50             it 1                it 1–50             it 1   it 10  it 50
cold σ_low   87.8 (86.2–89.6)    82.1 (75.9–88.0)    0.0 (0.0–0.0)       0.0 (0.0–0.0)       0/50   0/50   0/50
warm σ_low   0.5 (0.1–0.9)       2.9 (2.4–3.5)       0.1 (0.0–0.4)       1.2 (0.9–1.6)       2/50   0/50   50/50
cold σ_high  2.2 (1.4–2.9)       5.0 (4.5–5.7)       0.0 (0.0–0.0)       0.0 (0.0–0.0)       0/50   0/50   0/50
warm σ_high  0.0 (0.0–0.0)       0.0 (0.0–0.0)       0.0 (0.0–0.0)       0.0 (0.0–0.0)       0/50   0/50   0/50
warm σ_low: first iteration with an inadmissible mean: median 1.0 (1–2), in 50/50 seeds; colliding steps of the mean at it 1, 10, 50: median 5.0, 1.5, 0.0
warm σ_high: first iteration with an inadmissible mean: median 1.0 (1–1), in 50/50 seeds; colliding steps of the mean at it 1, 10, 50: median 77.0, 65.0, 60.5
E5 diagnostic: archive costs of iterations 0–50 equal a full run (rng seed 1): cold_local true, warm_local true, cold_global true, warm_global true
```

## Layout

    run, run_all.jl           CodeOcean entry point; E1–E7, one Julia process each
    environment/postInstall   CodeOcean build step
    Project.toml, Manifest.toml
    experiments/              E1–E7
    figures/                  fig_articulated_parking.jl (Fig. 5)
    lib/                      setup.jl (packages, switches), helpers.jl (problems, costs,
                              certification), maze.jl (planner of E5–E7), vehicle.jl (rig
                              of E2–E4), figures.jl
    results/                  figures; animations/ (each as MP4 to download and GIF for
                              the inline preview); data/ (for Fig. 5)

## Reproducibility and software

- Every random choice has a fixed seed: `MersenneTwister(1)` for the CEM; E5: rng seeds 2–11
  (`E5_VALIDATION`), 1–50 (`E5_SEEDS`, `E5_DIAGNOSTIC`).
- The printed results do not depend on the number of threads: E1, E2 and E7 give the same
  output with `--threads=1`.
- Times depend on the machine.
- Julia 1.12.6; the manifest is pinned (solver results depend on package versions).
- Dionysos.jl: https://github.com/dionysos-dev/Dionysos.jl, branch `ADHS2027`, tag
  `ADHS2027-v2`, commit `ebb99f6` (set in `environment/postInstall`; the manifest points to
  `../..`). The capsule uses these additions to Dionysos: the problems
  `forward_parking_problem`, `reverse_parking_problem` and
  `parallel_parking_problem_with_clearance` (`problems/ArticulatedVehicle`);
  `AR1GaussianMPPINoise`, `keep_best_sample` and `observer` (with early stop) in the
  MPPI/CEM generator; the uniform-grid certifier of the tube grid on domains with holes.
- SDP solver: Clarabel.
