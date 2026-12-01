# Graph-Based Lyapunov Abstractions of Constrained Switched Systems

Code and data that regenerate every number, table and generated figure of the journal paper
(`../HSCC2027_journal_paper_v2`), in its order and its notation. The refactor that aligned this capsule
with the paper is logged in `plan.md`. The Code Ocean entry points (`run`, `environment/`) come once
the Dionysos commit that the capsule pins is merged.

```
julia --project=. -e 'using Pkg; Pkg.develop(path="../.."); Pkg.instantiate()'
julia --project=. run_all.jl
```

`run_all.jl` runs the five experiments, then draws the figures, each script in its own process, in
about three hours from an empty cache on the laptop below. The
experiments cache their quotients in `cache/` and write their numbers, as LaTeX macros, and the rows of
Tables 1 and 2 into the paper's `numbers/`, which its `main.tex` inputs (into `results/` when the paper
is not beside the capsule; `NUMBERS_OUT=<dir>` chooses another folder). Contraction rates are rounded
up, since a certificate with rate γ has every larger rate. The figure scripts read the caches and
build no quotient.

- `CACHE=0` rebuilds every quotient instead of reading it from `cache/`.
- `TIMING=0` skips the build times. With timing, each quotient is rebuilt once all the quotients of
  its experiment exist, after a garbage collection, until `SAMPLES` builds (three by default) are
  timed, and the median is reported; a build that takes more than 10 s is timed once.
- `FIGURES_OUT=<dir>` writes the figures into `<dir>` instead of the paper's `Figures/` and `Tikz/`.

## Experiments

| script | paper | run time | what it computes |
| :--- | :--- | :--- | :--- |
| `experiments/E1_running_example.jl` | Examples 4.5, 5.6, 6.3, 7.2; Section 5.5 | minutes | the GLF on the constraint graph and its quotient, the controller and the witness words from x₀, the De Bruijn quotient on a working set that contains 𝒳, the bound of Proposition 5.8 |
| `experiments/E2_gol_example.jl` | Section 8.1, "The example of Gol et al." | minutes | the PCLF-based and iCLF-based quotients of the running example under arbitrary switching |
| `experiments/E3_complete_cocomplete.jl` | Section 8.1, "Complete versus co-complete graphs"; Table 1 | minutes | the primal and dual certificates of system (16) and their PCLF-based and iCLF-based quotients |
| `experiments/E4_rotation_family.jl` | Section 8.1, "The rotation family"; Table 2 | about 10 min | the rotation family without regions, n = 2, 4 and M = 2, 3, 4 |
| `experiments/E5_unstable_system.jl` | Section 8.2 | 1 to 1.5 h | the running example with A₁ scaled by 1.2: the GLF on the constraint graph, its quotient and the controller from (−6.3, −3.1) |

## Figures

`figures/run_figures.jl` draws them in the order of the paper. Figures 1, 2 and 5 are drawn by hand in
the paper's `Tikz/`.

| script | figure | writes |
| :--- | :--- | :--- |
| `figures/fig_running_sets.jl` | 3(a) | `Tikz/running_sets.tex` |
| `figures/fig_running_quotient.jl` | 3(b), 3(c) | `Figures/running_quotient_3d.png`, `Figures/running_won_3d.png` |
| `figures/fig_running_solution.jl` | 4 | `Figures/running_synthesis.png`, `Figures/running_verification.png` |
| `figures/fig_gol_example.jl` | 6, 7 | `Tikz/glb_sets.tex`, `Figures/glb_*` |
| `figures/fig_complete_cocomplete.jl` | 8, 9 | `Figures/pd_*` |
| `figures/fig_unstable_system.jl` | 10 | `Figures/running_unstable.png` |

## Code

- `common.jl` holds the running example (the system, the regions, the specification of eq. (7) in
  its co-safe form, x₀ and the constraint graph), the certificate (the LP of Corollary 2.17), the
  construction of a quotient (Algorithm 2) and its timing, the synthesis and verification on a
  quotient (Proposition 6.1), the witness words, and the output of numbers.
- `pclf_producer.jl` is a verbatim copy of `research/common/pclf_producer.jl`, which solves the LP:
  the published counts depend on the exact programs it solves.
- `figures/figure_utils.jl` holds the drawing helpers.

A certificate is a named tuple with the notation of the paper: its GLF `glf` (and, under arbitrary
switching, its iCLF `iclf`), its contraction rate `γ`, its outer level `τX` and its number of slices
`N`, so that the levels are τ_𝒳 γᵏ for k = 0, …, N. Caches are named `<experiment>_<object>_N<N>`.

## Environment

The numbers of the paper are computed with Julia 1.12.5 on a laptop with an Intel Core Ultra 5 235U
processor and 16 GB of RAM. `Manifest.toml` pins every package; Dionysos comes from the surrounding
repository, until the capsule pins its commit.
