# E1: the running example (paper, Examples 4.5, 5.6, 6.3 and 7.2, and the bound of Section 5.5).
#
#     julia --project=. experiments/E1_running_example.jl   [CACHE=0]
#
# The GLF on the constraint graph, with the template of seven cones per node, and its quotient; the
# word that the synthesised controller plays from x0, and the admissible words after which the
# specification holds whatever the continuation. For the comparison of Example 6.3, the PCLF on the
# De Bruijn graph of order one (Example 7.2) and its quotient on a working set that contains that of
# the constraint graph. Both quotients are cached for the figures.
include(joinpath(dirname(@__DIR__), "common.jl"))

f = switched([A1, A2]; controlled = true)
problem = PR.BisimulationQuotientProblem(f, X, [R1, R2, R3])
Gc = PCLF.edgeList_to_LabDigraph(CONSTRAINT_EDGES)
debruijn = PCLFProducer.generate_DeBruijn_edges(2, 1)

println("="^84, "\nE1 — the running example\n", "="^84)

# ── Examples 4.5 and 5.6: the GLF on the constraint graph and its quotient ──────────────────────────
cons = certificate(f, Gc)
Printf.@printf("constraint graph  rate %.6f, N = %d\n", cons.γ, cons.N)
built_cons = build("E1_constraint_graph", problem, cons, cons.glf)
cells_cons = cell_stats(built_cons.quotient).cells
println("constraint graph  ", cells_cons, " cells")
cells_cons == 1433 || @warn "the quotient differs from Example 5.6 (1433 cells)" cells_cons

# ── Example 6.3: the controller from x0 and the witness words ─────────────────────────────────────────
syn = solve_optimizer(f, built_cons)
x0 = collect(Float64, X0)
run = PCQ.simulate_closed_loop(
    f,
    PCQ.solve_concrete_problem(syn),
    x0,
    initial_memory_b(syn, x0);
    N = 40,
)
word = join(run.U)
witnesses = witness_words(f, cons, x0, 0)
println(
    "from x0           word ",
    word,
    "; ",
    length(witnesses),
    " witness words, from ",
    join(first(witnesses).word),
    " to ",
    join(last(witnesses).word),
)

# ── Examples 6.3 and 7.2: the De Bruijn PCLF, on a working set that contains that of 𝒢_c ─────────────
free = certificate(f, debruijn; with_iclf = true)
pieceof(cert, nd, τ) = UT._as_hpolytope(PCLF.get_sublevel_set(cert.glf.pieces[nd], τ))
X1c = LazySets.intersection(pieceof(cons, 0, cons.τX), pieceof(cons, 1, cons.τX))
free_on_X = raised_outer_level(free, X1c)
Printf.@printf(
    "De Bruijn graph   rate %.6f; outer level raised from %.4f to %.4f, N = %d\n",
    free.γ,
    free.τX,
    free_on_X.τX,
    free_on_X.N
)
built_free = build("E1_de_bruijn", problem, free_on_X, free_on_X.glf)
X1f = reduce(
    LazySets.intersection,
    [pieceof(free_on_X, nd, free_on_X.τX) for nd in debruijn.verts],
)
LazySets.issubset(X1c, X1f) ||
    error("the working set of 𝒢_c is not inside that of the De Bruijn graph")
println("De Bruijn graph   ", cell_stats(built_free.quotient).cells, " cells")

# ── Section 5.5: the bound of Proposition 5.8 for the running example ───────────────────────────────
r = length(REGIONS) + 1
Δ = maximum(count(edge -> edge[1] == nd, CONSTRAINT_EDGES) for nd in (0, 1))
N = cons.N
exponent = sum(Δ^j for j in 0:(N - 1))
Printf.@printf(
    "bound             r = %d, Δ = %d, N = %d: (r + 1)^%d ≈ 10^%.1f cells per node\n",
    r,
    Δ,
    N,
    exponent,
    exponent * log10(r + 1)
)

write_numbers(
    "E1_running_example",
    Pair{String, Any}[
        "ERunRateGc" => fmt_rate(cons.γ),
        "ERunN" => fmt(N),
        "ERunCells" => fmt(cells_cons),
        "ERunWord" => word,
        "ERunWitnessCount" => fmt(length(witnesses)),
        "ERunWitnessShortest" => join(first(witnesses).word),
        "ERunWitnessLongest" => join(last(witnesses).word),
        "ERunRateDeBruijn" => fmt_rate(free.γ),
        "ERunBoundR" => fmt(r),
        "ERunBoundDelta" => fmt(Δ),
        "ERunBoundBase" => fmt(r + 1),
        "ERunBoundExponent" => fmt(exponent),
        "ERunBoundPowerOfTen" => fmt(floor(Int, exponent * log10(r + 1))),
    ],
)
println("numbers written to ", NUMBERS_DIR)
