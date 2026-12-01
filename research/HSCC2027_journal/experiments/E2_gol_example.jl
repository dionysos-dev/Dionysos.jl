# E2: the example of Gol et al. (paper, Section 8.1, "The example of Gol et al.").
#
#     julia --project=. experiments/E2_gol_example.jl   [CACHE=0] [TIMING=0] [SAMPLES=n]
#
# The running example without its constraint, which is Example 3.1 of Gol, Ding, Lazar and Belta.
# The PCLF on the De Bruijn graph of order one, with the template of seven cones per node, and its
# quotient, against the quotient that their construction builds on the iCLF of the same PCLF, on the
# same levels. Ported from conference experiment 1. Both quotients are cached for Figures 6 and 7.
include(joinpath(dirname(@__DIR__), "common.jl"))

f = switched([A1, A2]; controlled = true)
problem = PR.BisimulationQuotientProblem(f, X, [R1, R2, R3])
debruijn = PCLFProducer.generate_DeBruijn_edges(2, 1)

println("="^84, "\nE2 — the example of Gol et al.\n", "="^84)
free = certificate(f, debruijn; with_iclf = true)
nodes = sort(collect(debruijn.verts); by = string)
"Number of facets of the unit ball of a polyhedral piece."
facets_of(piece) = length(
    LazySets.constraints_list(
        LazySets.remove_redundant_constraints(
            UT._as_hpolytope(PCLF.get_sublevel_set(piece, 1.0)),
        ),
    ),
)
facets = [facets_of(free.glf.pieces[nd]) for nd in nodes]
Printf.@printf(
    "PCLF              rate %.6f, pieces with %s facets, N = %d\n",
    free.γ,
    join(facets, " and "),
    free.N
)

built_pclf = build("E2_pclf", problem, free, free.glf)
built_iclf = build("E2_iclf", problem, free, free.iclf)
pclf, iclf = cell_stats(built_pclf.quotient), cell_stats(built_iclf.quotient)
pclf.cells == 4625 ||
    @warn "the PCLF-based quotient differs from the paper (4625 cells)" pclf.cells
iclf.cells == 2434 ||
    @warn "the iCLF-based quotient differs from the paper (2434 cells)" iclf.cells

# Timed once both quotients exist.
seconds_pclf = build_seconds(problem, free, free.glf)
seconds_iclf = build_seconds(problem, free, free.iclf)
for (name, s, t) in (("PCLF-based", pclf, seconds_pclf), ("iCLF-based", iclf, seconds_iclf))
    Printf.@printf(
        "%-17s %d cells, %.1f facets per cell on average and %d at most, %s s\n",
        name,
        s.cells,
        s.mean_facets,
        s.max_facets,
        fmt_seconds(t)
    )
end

write_numbers(
    "E2_gol_example",
    Pair{String, Any}[
        "EGolRate" => fmt_rate(free.γ),
        "EGolFacetsA" => fmt(facets[1]),
        "EGolFacetsB" => fmt(facets[2]),
        "EGolCellsPCLF" => fmt(pclf.cells),
        "EGolMeanFacetsPCLF" => fmt(pclf.mean_facets),
        "EGolMaxFacetsPCLF" => fmt(pclf.max_facets),
        "EGolTimePCLF" => fmt_seconds(seconds_pclf),
        "EGolCellsICLF" => fmt(iclf.cells),
        "EGolMeanFacetsICLF" => fmt(iclf.mean_facets),
        "EGolMaxFacetsICLF" => fmt(iclf.max_facets),
        "EGolTimeICLF" => fmt_seconds(seconds_iclf),
    ],
)
println("numbers written to ", NUMBERS_DIR)
