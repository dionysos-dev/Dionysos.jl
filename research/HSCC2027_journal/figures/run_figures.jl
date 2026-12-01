# Draws every generated figure of the journal paper (research/HSCC2027_journal_paper_v2):
#     julia --project=. figures/run_figures.jl          [FIGURES_OUT=<dir>]
# into the paper's Figures/ and Tikz/, or into <dir>. Each script runs in its own process. The scripts read
# the quotients that the experiments cache in cache/, so run_all.jl, or the experiments, must have run first.
scripts = (
    "fig_running_sets.jl",        # Figure 3(a), Tikz/running_sets.tex
    "fig_running_quotient.jl",    # Figure 3(b, c)
    "fig_running_solution.jl",    # Figure 4
    "fig_gol_example.jl",         # Figures 6 and 7, Tikz/glb_sets.tex
    "fig_complete_cocomplete.jl", # Figures 8 and 9
    "fig_unstable_system.jl",     # Figure 10
)
for script in scripts
    println("\n", "#"^84, "\n# ", script, "\n", "#"^84)
    run(`$(Base.julia_cmd()) --project=$(dirname(@__DIR__)) $(joinpath(@__DIR__, script))`)
end
