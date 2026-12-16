# Runs E1–E7, each in its own Julia process, and prints one summary line per script; the
# figure of E2 and E4 (figures/fig_articulated_parking.jl) runs after E4.
#
#   julia --project=. --threads=auto run_all.jl
#
#   FIGURES=0         skip the figures
#   ANIMATIONS=0      skip the animations
#   RESULTS_DIR=path  output folder (default results/)

const SCRIPTS = [
    "experiments/E1_pendulum.jl",
    "experiments/E2_forward_parking.jl",
    "experiments/E3_reverse_parking.jl",
    "experiments/E4_parallel_parking.jl",
    "figures/fig_articulated_parking.jl",  # reads what E2 and E4 saved
    "experiments/E5_cem_warm_start.jl",
    "experiments/E6_grid_vs_ellipsoids.jl",
    "experiments/E7_composition.jl",
]

julia = `$(Base.julia_cmd()) --project=$(Base.active_project()) --threads=$(Threads.nthreads())`
summary = String[]
for script in SCRIPTS
    script == "figures/fig_articulated_parking.jl" &&
        get(ENV, "FIGURES", "1") != "1" &&
        continue
    println("\n", "#"^84, "\n# ", script, "\n", "#"^84)
    seconds = @elapsed ok =
        success(pipeline(`$julia $(joinpath(@__DIR__, script))`; stdout, stderr))
    push!(
        summary,
        rpad(basename(script), 36) * (ok ? "ran" : "FAILED") * ", $(round(Int, seconds)) s",
    )
end
println("\n", join(summary, "\n"))
# A failed script fails the run (the summary above names it).
any(line -> occursin("FAILED", line), summary) && exit(1)
