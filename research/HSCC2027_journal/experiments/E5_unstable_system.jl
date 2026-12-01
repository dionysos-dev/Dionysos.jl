# E5: an unstable switched system (paper, Section 8.2).
#
#     julia --project=. experiments/E5_unstable_system.jl   [CACHE=0]
#
# The running example with A_1 scaled by 1.2, under arbitrary switching. It admits no common Lyapunov
# function, but a GLF on the constraint graph (uniform template of 16 cones per node, Clarabel, inset
# 10⁻⁴), whose language is contained in that of arbitrary switching, so that Theorem 6.2(a) gives an
# inner approximation of the set of Problem 1. As in Example 4.5, the outer level is the smallest one
# whose sublevel sets contain every region, X = X_1 and S_0 = {b}. The quotient takes about an hour
# to build, and is cached for Figure 10.
include(joinpath(dirname(@__DIR__), "common.jl"))
import Clarabel
import JuMP

const SCALING = 1.2
As = [SCALING * A1, A2]
f = switched(As; controlled = true)
problem = PR.BisimulationQuotientProblem(f, X, [R1, R2, R3])
clarabel = JuMP.optimizer_with_attributes(
    Clarabel.Optimizer,
    "max_iter" => 4000,
    "verbose" => false,
    "tol_feas" => 1e-6,
    "tol_gap_abs" => 1e-6,
    "tol_gap_rel" => 1e-6,
)

println("="^84, "\nE5 — an unstable switched system\n", "="^84)
spectral = maximum(abs, LinearAlgebra.eigvals(As[1]))
Printf.@printf("mode 1            spectral radius %.4f\n", spectral)

cert = certificate(
    f,
    PCLF.edgeList_to_LabDigraph(CONSTRAINT_EDGES);
    cones = PCLFProducer.conic_partitions_2d(3),
    optimizer = clarabel,
)
Printf.@printf("constraint graph  rate %.6f, N = %d\n", cert.γ, cert.N)
piece(nd, τ) = UT._as_hpolytope(PCLF.get_sublevel_set(cert.glf.pieces[nd], τ))
X1 = LazySets.intersection(piece(0, cert.τX), piece(1, cert.τX))
for (nm, R) in REGIONS
    LazySets.issubset(UT._as_hpolytope(R), X1) || error("$nm is not inside X_1")
end

built = build("E5_constraint_graph", problem, cert, cert.glf; atol = 1e-4)
cells = cell_stats(built.quotient).cells
println("quotient          ", cells, " cells")
cells == 32530 || @warn "the quotient differs from Section 8.2 (32530 cells)" cells

syn = solve_optimizer(f, built)
start = [-6.3, -3.1]
run = PCQ.simulate_closed_loop(
    f,
    PCQ.solve_concrete_problem(syn),
    start,
    PCQ.initial_controller_memory(syn, start);
    N = 40,
)
word = join(run.U)
occursin("11", word) && error("the controller applies mode 1 twice in a row")
println("from ", start, "  word ", word)

write_numbers(
    "E5_unstable_system",
    Pair{String, Any}[
        "EUnstSpectral" => fmt(spectral; digits = 3),
        "EUnstRate" => fmt_rate(cert.γ),
        "EUnstN" => fmt(cert.N),
        "EUnstCells" => fmt(cells),
        "EUnstWord" => word,
    ],
)
println("numbers written to ", NUMBERS_DIR)
