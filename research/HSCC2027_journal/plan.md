# Plan: align the journal capsule with the paper

Status (2026-12-01). The content of the journal paper (`../HSCC2027_journal_paper_v2`) is settled:
its experiments, tables, figures, their order and their presentation. Two items remain open on the
paper side: the re-run of every number with one code version, and the bib entry of the conference
version. This plan makes `research/HSCC2027_journal` regenerate exactly what the paper reports, in
the paper's order and notation, and nothing else. The re-run is its last phase.

## 1. Goal and rules

- Every number, table and generated figure of the paper comes from one script of the capsule, run
  at one Dionysos commit (the pinned `Manifest.toml`), in one run.
- The capsule holds nothing the paper does not use.
- File names, experiment order and notation follow the paper.
- The capsule is self-contained: it runs from its own folder, with registered packages and one
  pinned Dionysos commit as its only dependencies.
  - It includes no script of the conference capsule `research/HSCC2027` and reads none of its
    caches. The conference capsule stays untouched.
  - It carries a verbatim copy of `research/common/pclf_producer.jl`, which solves the LP of
    Corollary 2.17: the published counts depend on the exact programs it solves, and a capsule
    shipped alone would not have `research/common`.
  - Its `Manifest.toml` pins Dionysos to a git commit (URL and revision) instead of
    `Pkg.develop(path="../..")`, once the commit that the capsule needs is merged (last step).
- Experiments compute: they build the quotients, cache them and write the numbers. Figure scripts
  never build a quotient: they read the caches, and may solve the specification on a cached
  quotient, which is cheap, to colour its cells and draw closed loops.
- Nothing is committed unless asked. When asked, one commit per phase.

## 2. What the paper contains, and where it comes from today

| paper | content | source today | target |
| :--- | :--- | :--- | :--- |
| Examples 4.5, 5.6, 6.3, 7.2; bound of Section 5.5 | running example on 𝒢_c: template of 7 cones, rate 0.829, S₀ = {b}, τ_𝒳 from the regions, 𝒳 := 𝒳₁, N = 5, 1433 cells; words from x₀ (212; 8 words, from 212 to 12222); De Bruijn PCLF of rate 0.865; r = 4, e = 2, bound 5³¹ | `experiments/E3_constrained_plant.jl` (v1 settings and probe-grid areas); the words and the De Bruijn quotient on a raised outer level are computed in `figures/fig_running_solution.jl`; the bound by hand | `experiments/E1_running_example.jl` |
| Figure 3(a) | sets of Example 4.5 | `figures/fig_running_sets.jl` | `figures/fig_running_sets.jl` |
| Figure 3(b, c) | quotient of Example 5.6, W^∃ with the closed loop | `figures/fig_running_3d.jl`, from the cache of E3 | `figures/fig_running_quotient.jl` |
| Figure 4 | sets of Example 6.3 under 𝒢_c and under the De Bruijn graph | `figures/fig_running_solution.jl`, which also builds a quotient | same script, drawing only, from the caches of E1 |
| Section 8.1, "The example of Gol et al." | PCLF of rate 0.865, pieces with 14 and 12 facets; 4625 cells, 14.5 and 205 facets, 131 s; iCLF-based 2434 cells, 36.7 and 622 facets, 256 s | conference experiment 1, run with the conference code; the capsule's E3 rebuilds the PCLF quotient (4625 cells, 14.6 s) | `experiments/E2_gol_example.jl` |
| Figures 6 and 7 | sets, both quotients, facet histogram | `figures/fig_experiments.jl`, from `research/HSCC2027/cache/exp1_*` | `figures/fig_gol_example.jl`, from the cache of E2 |
| Section 8.1, "Complete versus co-complete graphs" | system (16), template of 8 cones, rates 0.903 and 0.870, τ_𝒳 from the square [−2, 2]², N = 8; Table 1 | conference experiment 3 (`experiment3_diverse_pieces.jl`), run with the conference code; no capsule script | `experiments/E3_complete_cocomplete.jl` |
| Figures 8 and 9 | the four quotients, facet histograms | `figures/fig_experiments.jl`, from `research/HSCC2027/cache/exp3_*` | `figures/fig_complete_cocomplete.jl`, from the cache of E3 |
| Section 8.1, "The rotation family" | Table 2 | `experiments/E6_coset_family.jl` (current code, settled) | `experiments/E4_rotation_family.jl` |
| Section 8.2 | spectral radius 1.027, template of 16 cones, rate 0.894, S₀ = {b}, N = 9, 32530 cells, word 12122 from (−6.3, −3.1) | `figures/fig_unstable.jl`, which recomputes the certificate, the quotient (cached), the cell count and the word, as the scratchpad script `rerun_unstable_regions.jl` did; no experiment writes these numbers, and the spectral radius is computed nowhere (the v1 `E4_unstable_plant.jl`, other outer level, N = 8 and 16054 cells, was removed in Phase 1) | `experiments/E5_unstable_system.jl` |
| Figure 10 | inner approximation and closed loop | `figures/fig_unstable.jl`, which also builds the quotient (about an hour) | `figures/fig_unstable_system.jl`, drawing only, from the cache of E5 |
| Figures 1, 2, 5 | overview, graphs, rotation family | drawn by hand in the paper's `Tikz/` | no script |
| 0.94 | rate of the CLF of Gol et al. | their paper | not computed |

The Section 8.2 numbers are reproduced only inside a figure script, and the spectral radius nowhere:
E5 makes them an experiment.

## 3. Remove

- `experiments/E2_graph.jl`. It runs conference experiment 2, two graphs whose pieces nearly
  coincide, which the paper does not report. Its name suggests the primal and dual certificates of
  Table 1, but those come from conference experiment 3.
- `experiments/E5_dwell_time.jl`. The paper dropped the dwell time.
- `experiments/cells_per_slice.jl`. The paper does not report cells per slice.
- `experiments/fig_coset_family.jl`. Figure 5 is drawn by hand.
- The v1 parts of E3 and E4: the probe-grid areas, the counts of broken points, the category
  panels, and every `results/fig_*.png`.
- From `common.jl`, once unused: `PROBE_BOX`, `probe_grid`, `locate`, `project`, `covered`, `outline`,
  `fill_gaps`, `category_panel`, and the v1 conventions `SCALE`, `XBOX`, `X` and the option
  `outer = :box`, if no target script needs them. The colours move to `figures/figure_utils.jl`.
- The two PDFs in this folder (the thesis of V. Debauche, the paper of Gol et al.). They move to
  `../HSCC2027_journal_paper_v2/sources/`, which stays untracked.
- The local cache entries of the removed experiments (`cache/` is ignored).

## 4. Target layout

```
research/HSCC2027_journal/
  README.md         paper-to-script map, how to run, run times, environment
  Project.toml      Manifest.toml (pinned)
  run_all.jl        the experiments, then the figures, in the order of the paper
  common.jl         running example, certificate (LP of Corollary 2.17), construction
                    (Algorithm 2), timing, synthesis and verification (Proposition 6.1), outputs
  experiments/
    E1_running_example.jl       Sections 4 to 7
    E2_gol_example.jl           Section 8.1, "The example of Gol et al."
    E3_complete_cocomplete.jl   Section 8.1, "Complete versus co-complete graphs"
    E4_rotation_family.jl       Section 8.1, "The rotation family"
    E5_unstable_system.jl       Section 8.2
  figures/
    fig_running_sets.jl          Figure 3(a)
    fig_running_quotient.jl      Figure 3(b, c)
    fig_running_solution.jl      Figure 4
    fig_gol_example.jl           Figures 6 and 7
    fig_complete_cocomplete.jl   Figures 8 and 9
    fig_unstable_system.jl       Figure 10
    figure_utils.jl
    run_figures.jl
  results/   ignored: numbers and table bodies (or written into the paper, see Section 6)
  cache/     ignored: quotients, named <experiment>_<object>_N<N>.jld2
```

Experiments are numbered in the order of the paper and named after its titles, so that section
renumbering does not rename files. Figure scripts are named after what they draw, and
`run_figures.jl` runs them in the order of the figures.

## 5. Notation: code against paper

| paper | code today | target |
| :--- | :--- | :--- |
| constraint graph 𝒢_c, nodes a and b | `CONSTRAINT_EDGES` with nodes 0 (= b) and 1 (= a); "switching constraints graph", "restriction", "constraint state" | `Gc`; "constraint graph"; the node correspondence stated once, or nodes named `:a` and `:b` |
| initial nodes S₀ = {b} | dictionaries of initial nodes per constraint state (v1) | `S0` |
| outer level τ_𝒳 | `ΓX`, as the field of `cert` and as the optimizer attribute | `τX` in the capsule; the attribute keeps its library name, or is renamed in a separate library change |
| terminal level Γ | `τD` in the library | Γ in comments |
| N, the slices above the terminal one | `cert.N` counts the levels, N + 1 | the capsule stores the paper's N and passes N + 1 as `nb_levels` |
| GLF, PCLF, iCLF | `pclf` for any GLF, `common` for the iCLF | `glf`, `iclf`; "PCLF-based" and "iCLF-based" in the output |
| W^∃, W^∀, 𝒳^∃, 𝒳^∀ | `won`, the attribute `controllable_set` | `Wexists`, `Wforall` |
| φ of eq. (7), and its co-safe form with π_D (Remark 6.4) | `PHI`, the co-safe form, without comment | `PHI`, documented as the co-safe form of (7) |
| switched system | "plant" | "switched system": the paper never says plant |
| rotation family, 𝒢_M, U, α | "coset certificate", `E6_coset_family` | "rotation family" |
| the two inclusions of Theorem 4.4 | uncommitted library renames `is_simulated_by` and `is_path_complete` (formerly `respects_constraint` and `covers_constraint`) | `is_language_included(G, S0, H, T0)`, called in both directions (decision D3, Phase 6) |
| statements of the paper | v1 references: Sections 10.x, Corollary 9.2, Propositions 3.1 and 9.3, Theorem 8.2 | v2 statements, cited by title where possible, since numbers move |

## 6. Numbers into the paper

Today the paper types every number by hand. The README says that the paper includes
`results/numbers_*.tex`, which v2 does not, and `results/` is ignored by git, so the paper could not
include it anyway.

Recommended: each experiment writes its macros, and the bodies of Tables 1 and 2, into the paper
folder (for instance `../HSCC2027_journal_paper_v2/numbers/`, tracked with the paper), as the figure
scripts already write into its `Tikz/`. The paper inputs them, so the text cannot disagree with the
code. Macros are named by experiment and quantity, for instance `\RunCellsGc`, `\GolCellsPCLF`,
`\GolTimeICLF`.

Cheaper and weaker alternative: keep the typed numbers, and add a script that checks every number
of the paper against `results/`.

## 7. One timing protocol

The protocol of E6 applied to every experiment: a warm-up in each dimension, then the median of
`SAMPLES` builds (three by default), each after a garbage collection, or a single build when it
takes more than 10 s. One helper in `common.jl`, and the setup paragraph of Section 8 states the
protocol.

## 8. Phases

1. **Remove and move** (Section 3). Check: what remains still runs.
2. **Restructure** (Section 4).
   - Split E3 into `E1_running_example.jl`, which also computes the words of Example 6.3 and the
     De Bruijn quotient that `fig_running_solution.jl` builds today, and the bound of Section 5.5.
   - Port conference experiment 1 into `E2_gol_example.jl` and conference experiment 3 into
     `E3_complete_cocomplete.jl`, self-contained, with the templates, levels and tolerances that
     the paper states.
   - Rename `E6_coset_family.jl` to `E4_rotation_family.jl`.
   - Move the computation of Section 8.2 out of `figures/fig_unstable.jl` (the same as the scratchpad
     script `rerun_unstable_regions.jl`) into `E5_unstable_system.jl`, with the spectral radius.
   - Make every figure script read the capsule's caches only, and split `fig_experiments.jl`
     into `fig_gol_example.jl` and `fig_complete_cocomplete.jl`.
   - Copy `research/common/pclf_producer.jl` verbatim into the capsule and include the copy.
   - Check: the cell counts equal the paper's (4625 and 2434; 1433; 1429, 1706, 3815 and 2463;
     32530; Table 2), and the figures regenerate (`FIGURES_OUT`) and match the current PNGs, up to
     the colours of cells where a quotient changed.
3. **Notation** (Section 5): names, comments, docstrings, and a rewritten README (title of v2,
   paper-to-script table, run times, environment).
4. **Numbers into the paper** (Section 6), as decided.
5. **Re-run with one code version**: `CACHE=0`, every experiment and figure. Update the paper's
   numbers, Tables 1 and 2 and the PNGs, rebuild it, and check every number against the outputs.
6. **Library follow-up**, if decision D3 renames: `src/utils/pclf.jl`, `test/utils/pclf.jl` and
   `src/optim/hybrid_systems/PCLFBisimulationQuotient/cosafe_ltl_problem.jl`; format, run the fast
   tests, and commit with the capsule.
7. **Pin Dionysos**, once the commit the capsule needs is merged: replace `Pkg.develop(path="../..")`
   by the git URL and revision in `Project.toml` and `Manifest.toml`, and check that the capsule runs
   from a copy of its folder outside the repository.

## 9. Run time (current code, this laptop)

Measured in Phase 5, from an empty cache with timing: E1, 11 minutes; E2, 5; E3, 4; E4, 8; E5, an
hour and a half (its quotient, 32530 cells, built in 57 minutes in an earlier run, under less memory
pressure); figures, 42 minutes, 26 of them for `fig_running_quotient.jl`, the first figure drawn with
CairoMakie. About two hours and three quarters in all, which the README states.

## 10. Decisions

- **D1, names.** E1 to E5 in the order of the paper, named after its titles. Recommended.
- **D2, numbers.** Macros written into the paper folder and input by the paper. Recommended over a
  check script.
- **D3, library names for the inclusions of Theorem 4.4.** The uncommitted `is_path_complete(G, S0, Gc)`
  calls the inclusion ℒ_c ⊆ ℒ(𝒢, S₀) path-completeness with respect to 𝒢_c, a term the paper does
  not use. Recommended: one function named after the language inclusion, for instance
  `language_included(G, S0, H, T0)` for ℒ(G, S0) ⊆ ℒ(H, T0), called in both directions.
- **D4, solvers and tolerances.** Keep them as they are (HiGHS with inset 1e-3; Clarabel with inset
  1e-4 for E5). They decide the published counts.

## 11. Risks

- The counts of conference experiments 1 and 3 may change with the current code. The capsule
  already reproduces 4625 cells for the PCLF of experiment 1; experiment 3 has not been checked.
  If a count changes, the text of the paper changes with it.
- E5 builds for about an hour and may run out of memory on this laptop (2 to 3 GB free): run it
  alone, with `julia -g0`.
- The PNGs go through MiKTeX, whose pdflatex failed once with an internal error under low memory;
  a retry succeeded.

## 12. Log

- **Phase 1 (2026-12-01).** Removed `E2_graph.jl`, `E5_dwell_time.jl`, `cells_per_slice.jl`,
  `fig_coset_family.jl` and the v1 `E4_unstable_plant.jl`; E3 keeps its two quotients, rates, cells
  and build times, without the probe-grid comparison and its figure; the probe-grid and panel helpers
  left `common.jl`, and the colours moved to `figures/figure_utils.jl`; the two PDFs moved to the
  paper's `sources/`; stale results and caches deleted (kept: `E3_constrained_6`, `E3_free_6`,
  `E3_free_onX_8`, `E4_regions_order3_atol4_10`).
- **Phase 2 (2026-12-01).** Experiments E1 to E5 in the order of the paper: E1 (running example,
  with the witness words and the raised De Bruijn quotient that the Figure 4 script built before),
  E2 (example of Gol et al., ported from conference experiment 1), E3 (complete versus co-complete,
  ported from conference experiment 3), E4 (the former E6) and E5 (the computation of the former
  `fig_unstable.jl`, with the spectral radius). `pclf_producer.jl` is vendored verbatim. The figure
  scripts read the experiments' caches only (`load_cached`), and `fig_experiments.jl` is split into
  `fig_gol_example.jl` and `fig_complete_cocomplete.jl`. Caches renamed to the new experiments.
  Check (`TIMING=0`): every count equals the paper's (1433; 4625 and 2434 with 14.5/205 and 36.7/622
  facets; Table 1; 32530), with the same rates, words and bound. Open for Phase 4: the paper prints
  the primal rate of system (16) as 0.903, the code gives 0.902151 (rounded up, or a conference
  value), whereas 0.829144 is printed 0.829; decide one rounding convention for certified rates.
- **Phase 3 (2026-12-01).** Notation of the paper in the code: a certificate is `(; glf, iclf, γ, τX, N)`
  with the paper's N (the optimizer gets N + 1 levels and calls τ_𝒳 `ΓX`), caches are named
  `<experiment>_<object>_N<N>`, `Wexists`/`Wforall` for the winning cells, eq. (7) and Remark 6.4 at
  `PHI`; the unused option `outer = :box` is gone. One timing protocol (`timed_construct`, the median of
  SAMPLES builds or one build above 10 s), used by every experiment. README rewritten for v2. Check
  (`TIMING=0`): every number unchanged, all 15 figures identical.
- **Phase 4 (2026-12-01).** Each experiment writes its numbers as LaTeX macros, and E3 and E4 the rows
  of Tables 1 and 2 (bold and underline computed), into the paper's `numbers/`, which its `main.tex`
  inputs; certified rates are rounded up (0.829 → 0.830, 0.894 → 0.895; 0.903 and 0.870 kept); the
  paper's Section 8 states the timing protocol. At the user's request the paper is one `main.tex`
  (sections inlined; `Tikz/` and `numbers/` stay separate files). Without the paper beside the capsule,
  numbers and figures go to `results/`. Check: the paper builds clean and every macro equals the
  former typed number, times excepted (Phase 5).
- **Phase 5 (2026-12-01).** Full re-run from an empty cache, with timing (`run_all.jl`, exit 0, about
  2 h 45 min). Every count, rate, word and the bound equal the paper's, and the 15 figures are
  identical to those before the run (PNG pixels, PDFs rendered, TikZ up to comments). The paper's
  numbers now carry the measured times: Gol et al. 18.3 and 43.5 s (were 131 and 256), Table 1
  8.68/2.64/14.4/9.53 s (were 13.9/4.6/31.8/14.1), Table 2 speed-ups 1.4 to 284 (were 1.4 to 120);
  the bold and underline of Table 1 are unchanged. Since the PCLF-based construction is now 3.3 times
  faster on the primal certificate of system (16) and 1.5 times on the dual one, the paper says
  "faster" without "two to three times" (user). Paper rebuilt (19 pages), audits clean. E5 warns once
  that `clean_poly` kept a polytope whose redundant constraints it could not remove; the count is
  unchanged.
- **Phase 6 (2026-12-01).** Decision D3 in the library: `respects_constraint` and `covers_constraint`
  (renamed `is_simulated_by` and `is_path_complete` in the uncommitted edits) and their helpers
  `_successor` and `_check_constraint_graph` are replaced by `is_language_included(G, S0, H, T0)`,
  whether ℒ(G, S0) ⊆ ℒ(H, T0), called in both directions. One subset construction on `H`, both graphs
  trimmed of their dead ends; `H` no longer needs to be deterministic. The docstrings of
  `trim_dead_ends`, `product_graph` and `certified_at` point to it, and the last one says "switched
  system" for "plant". `test/utils/pclf.jl` checks both directions on the same cases, plus the
  trimming and two nondeterministic graphs; the product check with the dual graph named nodes `(:c0, 1)`
  that do not exist (the dual nodes are `(1,)`), so it held vacuously, and now names `(:c0, (1,))`.
  Nothing in the capsule calls these functions.
- **Notation of the paper (2026-12-01).** Proposition 5.8 now calls the largest out-degree Δ (it was
  `e`, which also indexes the cone generators of Definition 2.16): E1 names it `Δ` and writes the macro
  `\ERunBoundDelta`, and the paper's `numbers/E1_running_example.tex` was updated to match.
- **Phase 7, first half (2026-12-01).** The capsule runs from a copy outside the repository, with no
  paper beside it: `Pkg.develop` of the working tree (in the copy only), `Pkg.instantiate`, then
  `TIMING=0 run_all.jl` on the copied caches (exit 0; about 75 minutes, most of it precompilation and
  figures slowed by low memory). Numbers and figures went to `results/`; every macro and table row
  equals the paper's, times aside, and all 15 figures are identical. Left: pinning Dionysos by git URL
  and revision, once the library change of Phase 6 is merged.

## 13. Planned experiments (not run)

Both answer questions a referee will ask about Section 8; neither is run yet (user, 2026-12-01).

### 13.1 Synthesis and verification times on the quotients

**Question.** The PCLF-based quotients often have more cells than the iCLF-based ones (4625 against 2434
for the example of Gol et al.), and the paper reports construction times only. Does solving on the
quotient give back the gain of the construction?

**Scope.** E2 is the comparison that matters: both quotients are cached, and the specification is (7).
E1 (𝒢_c, 1433 cells; De Bruijn, 35443) and E5 (32530) give the scale. E3 and E4 have no regions and no
specification, so there is nothing to solve.

**Measure.** Time `solve_optimizer` (product with the automaton of φ, then the fixed point), for
synthesis (controlled switching) and for verification (autonomous switching) separately, with the
protocol of the construction (`timed_construct`: median of three runs, one run above 10 s). Record the
number of product states and of winning cells. On E2, also check the claim of Section 8.1 that both
quotients give the same sets: compare the membership of a grid of points of 𝒳 in 𝒳^∃ and 𝒳^∀
computed on each quotient (`certified_at`); disagreements can only come from the inset strips.

**Outputs.** Printed first; macros (`EGolSynthPCLF`, `EGolSynthICLF`, `EGolVerifPCLF`, `EGolVerifICLF`)
only once the paper uses them.

**Decision.** If solving takes far less than construction on both quotients, one sentence in 8.1
gives the times. If it is comparable, or reverses the comparison, the times go next to the
construction times, and the efficiency claim of the abstract and conclusion is restated as a
construction claim.

**Cost.** Quotients cached; a few seconds to a minute per solve, minutes for E5. Under 30 minutes.

### 13.2 A lift of the constraint graph (optional)

**Question.** The two roles of the graph are shown in different settings: the language role under the
constraint (running example, Section 8.2), the memory role under arbitrary switching only (Section 8.1,
Proposition 7.3). Does a lift of 𝒢_c, same language and more memory, allow simpler pieces?

**Experiment.** On the running example, the 2-path-dependent lift of 𝒢_c (one node per edge of 𝒢_c,
three nodes), which Section 7.1 cites. For templates of 3 to 7 cones per node, the best rate on 𝒢_c
and on the lift; then, at the smallest template where the lift reaches the rate of 𝒢_c with seven cones
(0.830), both quotients: cells, facets per cell, construction time, and the sets, equal by Theorem
6.2(c).

**Success.** The lift reaches the same rate with fewer facets per piece, and its quotient has simpler
cells. **Failure is informative too:** a table of rates against template size on both graphs shows
what memory buys under the constraint, or that it buys nothing on this example.

**Cost.** LPs in seconds; two quotients of the size of E1, minutes each.
