# Draws every generated figure of the journal paper (research/HSCC2027_journal_paper_v2):
#     julia --project=. figures/run_figures.jl          [FIGURES_OUT=<dir>]
# into the paper's Figures/ and Tikz/, or into <dir>. Each script runs in its own process. The scripts read
# the quotients from cache/ and from research/HSCC2027/cache, and build those missing from cache/ (that of
# fig_unstable.jl takes about an hour); research/HSCC2027/run_all.jl rebuilds the conference caches.
scripts = (
    "fig_running_sets.jl",        # Figure 3(a), Tikz/running_sets.tex
    "fig_running_3d.jl",          # Figure 3(b, c)
    "fig_running_solution.jl",    # Figure 4
    "fig_experiments.jl",         # Figures 6 to 9, Tikz/glb_sets.tex
    "fig_unstable.jl",            # Figure 10
)
for script in scripts
    println("\n", "#"^84, "\n# ", script, "\n", "#"^84)
    run(`$(Base.julia_cmd()) --project=$(dirname(@__DIR__)) $(joinpath(@__DIR__, script))`)
end
