# E6: the rotation family of Proposition 7.3 (paper, Sections 7.2 and 8.1).
#
#     julia --project=. experiments/E6_coset_family.jl   [TIMING=0] [SAMPLES=n]
#
# A_m = α U^(m-1), with U the rotation by π/(2M) in each of the n/2 planes. The certificate on the
# graph G_M has M nodes and cube pieces with 2n facets, rotated by U^s at node s, with rate α attained
# exactly; its induced common Lyapunov function max_s V_s has 2Mn facets, its unit ball being a
# product of regular 4M-gons. Both are written in closed form, without any LP.
#
# Without regions, every ring between two consecutive levels is mapped onto a ring, so that no cell is
# split: the quotients have exactly M (N + 1) and N + 1 cells, and the comparison measures the geometry
# of the cells alone. After a warm-up in each dimension, each quotient is timed as the median of
# SAMPLES builds, or by a single build above SINGLE_ABOVE seconds, since the slowest one (n = 4,
# M = 4, induced function) takes about twenty minutes.
include(joinpath(dirname(@__DIR__), "common.jl"))

const ALPHA = 0.8
const N_FREE = 5
const SINGLE_ABOVE = 10.0
const CASES = ((2, 2), (2, 3), (2, 4), (4, 2), (4, 3), (4, 4))

rotation(θ) = [cos(θ) -sin(θ); sin(θ) cos(θ)]

"The rotation family in dimension `n` with `M` modes and rate `α`, its certificate on `G_M` and its
induced common function."
function family(n, M; α = ALPHA)
    U = kron(Matrix(1.0LinearAlgebra.I, n ÷ 2, n ÷ 2), rotation(π / (2M)))
    As = [α * U^(m - 1) for m in 1:M]
    graph = PCLF.edgeList_to_LabDigraph([
        (s, mod(s + m - 1, M), m) for s in 0:(M - 1) for m in 1:M
    ])
    pieces = Dict{Any, PCLF.AbstractPiece}(
        s => PCLF.PolyhedralPiece(Matrix(transpose(U^s)), ones(n)) for s in 0:(M - 1)
    )
    pclf = PCLF.PCLF(graph, pieces, α)
    return (; As, α, pclf, common = PCLF.build_common_lyapunov(pclf; mode = :max))
end

box(low, high) = UT._as_hpolytope(LazySets.Hyperrectangle(; low, high))

"The problem without regions on the working set `[-1, 1]^n`."
function free_problem(fam, n)
    return PR.BisimulationQuotientProblem(
        switched(fam.As; controlled = true),
        box(-ones(n), ones(n)),
        LazySets.HPolytope{Float64}[],
    )
end

const CERT = (; N = N_FREE, ΓX = 1.0)

"""
The quotient of `problem` on `pieces` and its build time: the median of `SAMPLES` builds, each after a
garbage collection, or the first build alone when it exceeds `SINGLE_ABOVE` seconds. `NaN` when
`TIMING=0`.
"""
function timed_stats(problem, pieces)
    GC.gc()
    built = construct(problem, CERT, pieces)
    stats = cell_stats(built.quotient)
    TIMING || return (; stats, seconds = NaN)
    times = [built.seconds]
    while times[1] <= SINGLE_ABOVE && length(times) < SAMPLES
        GC.gc()
        push!(times, construct(problem, CERT, pieces).seconds)
    end
    return (; stats, seconds = Statistics.median(times))
end

println(
    "="^84,
    "\nE6 — the rotation family without regions, N = ",
    N_FREE - 1,
    "\n",
    "="^84,
)

# Warm-up in each dimension, so that no timed build pays the compilation.
for n in (2, 4)
    fam = family(n, 2)
    problem = free_problem(fam, n)
    construct(problem, CERT, fam.common)
    construct(problem, CERT, fam.pclf)
end

rows = []
for (n, M) in CASES
    fam = family(n, M)
    problem = free_problem(fam, n)
    common = timed_stats(problem, fam.common)
    pclf = timed_stats(problem, fam.pclf)
    push!(rows, (; n, M, common, pclf))
    Printf.@printf(
        "n = %d, M = %d: iCLF %d cells / %.1f mean facets / %s s; PCLF %d / %.1f / %s s\n",
        n,
        M,
        common.stats.cells,
        common.stats.mean_facets,
        fmt_seconds(common.seconds),
        pclf.stats.cells,
        pclf.stats.mean_facets,
        fmt_seconds(pclf.seconds)
    )
    flush(stdout)
end
closed_form =
    all(r -> r.common.stats.cells == N_FREE && r.pclf.stats.cells == r.M * N_FREE, rows)
println("cells M (N + 1) and N + 1: ", closed_form ? "ok" : "MISMATCH")

open(joinpath(RESULTS, "table_E6_coset_family.tex"), "w") do io
    println(io, "% Written by experiments/E6_coset_family.jl. Do not edit.")
    println(io, "\\begin{tabular}{cc rr rr rr}")
    println(io, "\\toprule")
    println(
        io,
        "& & \\multicolumn{2}{c}{cells} & \\multicolumn{2}{c}{mean facets per cell} & \\multicolumn{2}{c}{time (s)} \\\\",
    )
    println(io, "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}")
    println(io, "\$n\$ & \$M\$ & iCLF & PCLF & iCLF & PCLF & iCLF & PCLF \\\\")
    println(io, "\\midrule")
    for r in rows
        Printf.@printf(
            io,
            "%d & %d & %d & %d & %s & %s & %s & %s \\\\\n",
            r.n,
            r.M,
            r.common.stats.cells,
            r.pclf.stats.cells,
            fmt(r.common.stats.mean_facets),
            fmt(r.pclf.stats.mean_facets),
            fmt_seconds(r.common.seconds),
            fmt_seconds(r.pclf.seconds)
        )
    end
    println(io, "\\bottomrule")
    return println(io, "\\end{tabular}")
end
speedup(r) = r.common.seconds / r.pclf.seconds
write_numbers(
    "E6_coset_family",
    Pair{String, Any}[
        "ESixClosedFormHolds" => closed_form ? "true" : "false",
        "ESixAlpha" => fmt(ALPHA),
        "ESixFreeN" => fmt(N_FREE - 1),
        "ESixMaxSpeedup" => fmt(maximum(speedup, rows); digits = 0),
        "ESixMinSpeedup" => fmt(minimum(speedup, rows); digits = 1),
    ],
)

# The illustration of the planar case M = 2 is drawn by experiments/fig_coset_family.jl.
println("table and numbers written to results/")
