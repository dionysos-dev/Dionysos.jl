# Figure 10 of the journal paper: the running example with A_1 scaled by 1.2, under arbitrary switching, and a
# GLF on the constraint graph (uniform template of 16 cones per node, Clarabel, inset 1e-4). The outer level is
# the smallest one whose sublevel sets contain every region, and X = X_1. Drawn as Figure 4: the cells of the
# initial node b, clipped to X, winning (green) or not (red), and the closed loop from (-6.3, -3.1). The quotient
# is built once (about an hour), then read from cache/. Writes Figures/running_unstable.png.
include(joinpath(@__DIR__, "figure_utils.jl"))
import Clarabel
import JuMP

As = [1.2 * A1, A2]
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
cert = certificate(
    f,
    PCLF.edgeList_to_LabDigraph(CONSTRAINT_EDGES);
    outer = :regions,
    cones = PCLFProducer.conic_partitions_2d(3),
    optimizer = clarabel,
)
Γ = cert.ΓX * cert.γ^(cert.N - 1)
println(
    "rate = ",
    cert.γ,
    "   N (paper) = ",
    cert.N - 1,
    "   tau_X = ",
    cert.ΓX,
    "   Gamma = ",
    Γ,
)
piece(nd, τ) = UT._as_hpolytope(PCLF.get_sublevel_set(cert.pclf.pieces[nd], τ))
TERM = Dict(nd => piece(nd, Γ) for nd in (0, 1))
X1 = LazySets.intersection(piece(0, cert.ΓX), piece(1, cert.ΓX))
for (nm, R) in REGIONS
    LazySets.issubset(UT._as_hpolytope(R), X1) || error("$nm is not inside X_1")
end

built = build("E4_regions_order3_atol4", problem, cert, cert.pclf; atol = 1e-4)
q = built.quotient
println("cells = ", length(q.states))
syn = solve_optimizer(f, built)
won = Set(MOI.get(syn, MOI.RawOptimizerAttribute("controllable_set")))

controller = PCQ.solve_concrete_problem(syn)
start = [-6.3, -3.1]
run = PCQ.simulate_closed_loop(
    f,
    controller,
    start,
    PCQ.initial_controller_memory(syn, start);
    N = 40,
)
word = join(run.U)
println("start ", start, "   word ", word, "   contains 11: ", occursin("11", word))

L = ceil(maximum(maximum(abs, v) for v in LazySets.vertices_list(X1))) + 0.5
p = Plots.plot(; aspect_ratio = :equal, legend = false)
ids_b = [i for (i, st) in q.states if st.node == 0]
fill_rings!(p, clipped_rings(q, [i for i in ids_b if !(i in won)], X1), LOST)
fill_rings!(p, clipped_rings(q, [i for i in ids_b if i in won], X1), WON)
println("node b: ", length(ids_b), " cells, ", count(in(won), ids_b), " winning")
Plots.plot!(
    p,
    X1;
    fillalpha = 0.0,
    linecolor = :black,
    linealpha = 1.0,
    linewidth = 1.0,
    label = "",
)
for (_, R) in REGIONS
    Plots.plot!(
        p,
        R;
        fillalpha = 0.0,
        linecolor = :black,
        linealpha = 1.0,
        linewidth = 1.8,
        label = "",
    )
end
for nd in (0, 1)
    Plots.plot!(
        p,
        TERM[nd];
        fillalpha = 0.0,
        linecolor = :black,
        linestyle = :dash,
        linealpha = 1.0,
        linewidth = 0.7,
        label = "",
    )
end
Plots.plot!(
    p,
    first.(run.X),
    last.(run.X);
    color = :black,
    linealpha = 1.0,
    linewidth = 1.1,
    marker = :circle,
    markersize = 1.8,
    markerstrokewidth = 0,
    label = "",
)
Plots.scatter!(
    p,
    [start[1]],
    [start[2]];
    color = :white,
    markerstrokecolor = :black,
    markerstrokewidth = 0.8,
    markersize = 3,
    label = "",
)
Plots.plot!(p; xlims = (-L, L), ylims = (-L, L))
sty = "black, line width=1.1pt, mark=*, mark size=1pt, mark options={solid, fill=black}"
ticks = L >= 16 ? "-15,-10,-5,0,5,10,15" : "-10,-5,0,5,10"
out = latex_axes_lm(
    p,
    joinpath(FIGDIR, "running_unstable.png");
    legend = [(sty, "\$$word\$")],
    ticks,
    width_pt = 150,
)
println("wrote ", out)
