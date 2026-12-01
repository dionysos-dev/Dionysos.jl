# E4: the rotation family (paper, Proposition 7.3 and Section 8.1, "The rotation family").
#
#     julia --project=. experiments/E4_rotation_family.jl   [TIMING=0] [SAMPLES=n]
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
const N = 4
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
    glf = PCLF.PCLF(graph, pieces, α)
    return (; As, α, glf, iclf = PCLF.build_common_lyapunov(glf; mode = :max))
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

const CERT = (; N, τX = 1.0)

"The statistics of the quotient of `problem` on `pieces` and its build time ([`timed_construct`](@ref))."
function timed_stats(problem, pieces)
    t = timed_construct(problem, CERT, pieces)
    return (; stats = cell_stats(t.built.quotient), t.seconds)
end

println("="^84, "\nE4 — the rotation family without regions, N = ", N, "\n", "="^84)

# Warm-up in each dimension, so that no timed build pays the compilation.
for n in (2, 4)
    fam = family(n, 2)
    problem = free_problem(fam, n)
    construct(problem, CERT, fam.iclf)
    construct(problem, CERT, fam.glf)
end

rows = []
for (n, M) in CASES
    fam = family(n, M)
    problem = free_problem(fam, n)
    iclf = timed_stats(problem, fam.iclf)
    pclf = timed_stats(problem, fam.glf)
    push!(rows, (; n, M, iclf, pclf))
    Printf.@printf(
        "n = %d, M = %d: iCLF %d cells / %.1f mean facets / %s s; PCLF %d / %.1f / %s s\n",
        n,
        M,
        iclf.stats.cells,
        iclf.stats.mean_facets,
        fmt_seconds(iclf.seconds),
        pclf.stats.cells,
        pclf.stats.mean_facets,
        fmt_seconds(pclf.seconds)
    )
    flush(stdout)
end
closed_form =
    all(r -> r.iclf.stats.cells == N + 1 && r.pclf.stats.cells == r.M * (N + 1), rows)
println("cells M (N + 1) and N + 1: ", closed_form ? "ok" : "MISMATCH")

# Table 2, one row per case.
write_table_body(
    "E4_rotation_family",
    [
        join(
            [
                "\$$x\$" for x in (
                    r.n,
                    r.M,
                    r.iclf.stats.cells,
                    r.pclf.stats.cells,
                    fmt(r.iclf.stats.mean_facets),
                    fmt(r.pclf.stats.mean_facets),
                    fmt_seconds(r.iclf.seconds),
                    fmt_seconds(r.pclf.seconds),
                )
            ],
            " & ",
        ) * " \\\\" for r in rows
    ],
)
mean_facets_pclf(n) = Statistics.mean(r.pclf.stats.mean_facets for r in rows if r.n == n)
speedup(r) = r.iclf.seconds / r.pclf.seconds
write_numbers(
    "E4_rotation_family",
    Pair{String, Any}[
        "ERotClosedFormHolds" => closed_form ? "true" : "false",
        "ERotAlpha" => fmt(ALPHA),
        "ERotFreeN" => fmt(N),
        "ERotMaxSpeedup" => fmt(maximum(speedup, rows); digits = 0),
        "ERotMinSpeedup" => fmt(minimum(speedup, rows); digits = 1),
        "ERotFacetsPlane" => fmt(round(Int, mean_facets_pclf(2))),
        "ERotFacetsFour" => fmt(round(Int, mean_facets_pclf(4))),
        "ERotFacetsMax" => fmt(round(Int, maximum(r.iclf.stats.mean_facets for r in rows))),
    ],
)

println("numbers and Table 2 written to ", NUMBERS_DIR)
