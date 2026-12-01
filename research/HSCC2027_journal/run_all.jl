# Runs the experiments, then draws the figures:  julia --project=. run_all.jl   [CACHE=0] [TIMING=0] [SAMPLES=n]
# Each experiment writes its numbers to results/numbers_<script>.tex and caches its quotients in cache/,
# from which figures/run_figures.jl draws the figures of the paper. Every script runs in its own process.
experiments = (
    "E1_running_example.jl",
    "E2_gol_example.jl",
    "E3_complete_cocomplete.jl",
    "E4_rotation_family.jl",
    "E5_unstable_system.jl",
)
for script in experiments
    println("\n", "#"^84, "\n# ", script, "\n", "#"^84)
    run(
        `$(Base.julia_cmd()) --project=$(@__DIR__) $(joinpath(@__DIR__, "experiments", script))`,
    )
end
run(
    `$(Base.julia_cmd()) --project=$(@__DIR__) $(joinpath(@__DIR__, "figures", "run_figures.jl"))`,
)
println(
    "\nnumbers in ",
    joinpath(@__DIR__, "results"),
    ", figures in the paper's Figures/ and Tikz/",
)
