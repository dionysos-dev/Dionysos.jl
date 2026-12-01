# E3: complete versus co-complete graphs (paper, Section 8.1, "Complete versus co-complete graphs").
#
#     julia --project=. experiments/E3_complete_cocomplete.jl   [CACHE=0] [TIMING=0] [SAMPLES=n]
#
# System (16), without regions. Its PCLFs on the De Bruijn graph of order one, which is complete (the
# primal certificate), and on its dual, which is co-complete (the dual certificate), with the
# template of eight cones per node; for each, the PCLF-based quotient against the quotient built on
# its iCLF, on the same levels (Table 1). Without regions the paper fixes N = 8, and the outer level
# is the smallest level at which the sublevel set of the iCLF contains the square [-2, 2]², up to the
# factor 1 + 10⁻² of the optimizer, for both constructions. Ported from conference experiment 3, with
# its system, templates, LP solver and tolerances. The four quotients are cached for Figures 8 and 9.
include(joinpath(dirname(@__DIR__), "common.jl"))
import Clarabel
import JuMP

const A16 =
    [(1 / 10) * [1.5519 0.4474; 7.6412 7.4716], (1 / 10) * [0.4750 9.1755; 1.8955 0.1850]]
const N16 = 8
const SOLVER = JuMP.optimizer_with_attributes(
    Clarabel.Optimizer,
    "max_iter" => 1000,
    "verbose" => false,
)

f = switched(A16; controlled = true)
square = LazySets.Hyperrectangle(; low = [-2.0, -2.0], high = [2.0, 2.0])
problem = PR.BisimulationQuotientProblem(f, square, typeof(square)[])

println("="^84, "\nE3 — complete versus co-complete graphs, system (16)\n", "="^84)

"The PCLF on the De Bruijn graph of order one or on its dual, its iCLF, and their common levels."
function certificate16(dual::Bool)
    graph = PCLFProducer.generate_DeBruijn_edges(2, 1; dual)
    nodes = sort(collect(graph.verts); by = string)
    pclf = PCLFProducer.compute_polyhedral_pieces_pclf(
        f,
        graph,
        SOLVER,
        PCLFProducer.conic_partitions_dict_2d(2, nodes);
        MLF = true,
    )
    isinf(pclf.JSRapprox) &&
        error("no certificate on the $(dual ? "dual" : "primal") graph")
    iclf = PCLF.build_common_lyapunov(pclf)
    levels = PCQ.build_levels_from_problem(
        iclf,
        UT._as_hpolytope(square),
        LazySets.HPolytope{Float64}[];
        tol = 1e-2,
        nb_levels = N16 + 1,  # the levels τ_𝒳 γ^k, k = 0, …, N
    )
    return (; glf = pclf, iclf, γ = pclf.JSRapprox, τX = maximum(levels), N = N16)
end

results = map((false, true)) do dual
    tag = dual ? "dual" : "primal"
    cert = certificate16(dual)
    Printf.@printf("%-6s            rate %.6f, outer level %.4f\n", tag, cert.γ, cert.τX)
    stats_iclf = cell_stats(build("E3_$(tag)_iclf", problem, cert, cert.iclf).quotient)
    stats_pclf = cell_stats(build("E3_$(tag)_pclf", problem, cert, cert.glf).quotient)
    return (; tag, cert, stats_iclf, stats_pclf)
end

# Timed once the four quotients exist; the columns of Table 1, in its order.
columns = NamedTuple[]
for r in results
    t_iclf = build_seconds(problem, r.cert, r.cert.iclf)
    t_pclf = build_seconds(problem, r.cert, r.cert.glf)
    push!(columns, (; r.tag, name = "iCLF", s = r.stats_iclf, t = t_iclf))
    push!(columns, (; r.tag, name = "PCLF", s = r.stats_pclf, t = t_pclf))
end
numbers = Pair{String, Any}[]
for c in columns
    Printf.@printf(
        "%-6s %-10s %d cells, %.1f facets per cell on average and %d at most, %s s\n",
        c.tag,
        c.name * "-based",
        c.s.cells,
        c.s.mean_facets,
        c.s.max_facets,
        fmt_seconds(c.t)
    )
    T = uppercasefirst(c.tag)
    append!(
        numbers,
        [
            "EComp$(T)Cells$(c.name)" => fmt(c.s.cells),
            "EComp$(T)MeanFacets$(c.name)" => fmt(c.s.mean_facets),
            "EComp$(T)MaxFacets$(c.name)" => fmt(c.s.max_facets),
            "EComp$(T)Time$(c.name)" => fmt_seconds(c.t),
        ],
    )
end
for r in results
    push!(numbers, "EComp$(uppercasefirst(r.tag))Rate" => fmt_rate(r.cert.γ))
end
write_numbers("E3_complete_cocomplete", numbers)

# Table 1: smaller is better; the better of each pair in bold, the best of the four underlined.
metrics = (
    ("Number of cells", c -> c.s.cells, fmt),
    ("Mean facets per cell", c -> c.s.mean_facets, x -> fmt(x)),
    ("Max facets per cell", c -> c.s.max_facets, fmt),
    ("Computation time (s)", c -> c.t, fmt_seconds),
)
rows = String[]
for (label, value, show) in metrics
    v = [value(c) for c in columns]
    marked = !any(isnan, Float64.(v))
    pair_best = marked ? (argmin(v[1:2]), 2 + argmin(v[3:4])) : ()
    best = marked ? argmin(v) : 0
    function entry(k)
        k == best && return "\\underline{\\bm{$(show(v[k]))}}"
        k in pair_best && return "\\bm{$(show(v[k]))}"
        return show(v[k])
    end
    push!(
        rows,
        "\\textbf{$label} & " * join(["\$$(entry(k))\$" for k in 1:4], " & ") * " \\\\",
    )
end
write_table_body("E3_complete_cocomplete", rows)
println("numbers and Table 1 written to ", NUMBERS_DIR)
