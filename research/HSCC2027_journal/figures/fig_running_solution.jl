# Figure 4 of the journal paper, on the working set X = X_1 of the running example: (a) X^exists(L_c) (green),
# the states of X^exists(<M>*) outside it (orange) and the synthesised trajectory; (b) X^forall(<M>*) (green),
# the states of X^forall(L_c) outside it (blue), and the shortest and the longest witness words from x0; red
# elsewhere. The constrained sets are read at the initial node b of the quotient on the constraint graph, the
# arbitrary-switching ones on the quotient of the De Bruijn PCLF whose outer level is raised until its working
# set contains X, with S_0 = S (union over the nodes for exists, intersection for forall), both cached by
# experiments/E1_running_example.jl.
# Writes Figures/running_synthesis.png and Figures/running_verification.png.
include(joinpath(@__DIR__, "figure_utils.jl"))

const L = 13.5

# ── the two quotients and their sets ─────────────────────────────────────────────────────────────
f = switched([A1, A2]; controlled = true)
f_forall = switched([A1, A2]; controlled = false)
debruijn = PCLFProducer.generate_DeBruijn_edges(2, 1)
cons = certificate(f, PCLF.edgeList_to_LabDigraph(CONSTRAINT_EDGES))
free = certificate(f, debruijn; with_iclf = true)
pieceof(cert, nd, τ) = UT._as_hpolytope(PCLF.get_sublevel_set(cert.glf.pieces[nd], τ))
X1c = LazySets.intersection(pieceof(cons, 0, cons.τX), pieceof(cons, 1, cons.τX))
Γ = cons.τX * cons.γ^(cons.N)
TERM = Dict(nd => pieceof(cons, nd, Γ) for nd in (0, 1))

bc = load_cached("E1_constraint_graph", cons)
qc = bc.quotient
free2 = raised_outer_level(free, X1c)
bf = load_cached("E1_de_bruijn", free2)
qf = bf.quotient
X1f2 =
    reduce(LazySets.intersection, [pieceof(free2, nd, free2.τX) for nd in debruijn.verts])
LazySets.issubset(X1c, X1f2) ||
    error("X is not inside the working set of the De Bruijn quotient")
syn_c = solve_optimizer(f, bc)
Wexists_c = Set(MOI.get(syn_c, MOI.RawOptimizerAttribute("controllable_set")))
Wforall_c = Set(
    MOI.get(solve_optimizer(f_forall, bc), MOI.RawOptimizerAttribute("controllable_set")),
)
Wexists_f =
    Set(MOI.get(solve_optimizer(f, bf), MOI.RawOptimizerAttribute("controllable_set")))
Wforall_f = Set(
    MOI.get(solve_optimizer(f_forall, bf), MOI.RawOptimizerAttribute("controllable_set")),
)
ids_b = [i for (i, st) in qc.states if st.node == 0]
ids_f = collect(keys(qf.states))
println(
    "constrained node b: ",
    length(ids_b),
    " cells; De Bruijn: ",
    length(ids_f),
    " cells",
)

rings_c_syn_won = clipped_rings(qc, [i for i in ids_b if i in Wexists_c], X1c)
rings_c_syn_lost = clipped_rings(qc, [i for i in ids_b if !(i in Wexists_c)], X1c)
rings_c_ver_won = clipped_rings(qc, [i for i in ids_b if i in Wforall_c], X1c)
rings_c_ver_lost = clipped_rings(qc, [i for i in ids_b if !(i in Wforall_c)], X1c)
rings_f_syn_won = clipped_rings(qf, [i for i in ids_f if i in Wexists_f], X1c)
rings_f_ver_lost = clipped_rings(qf, [i for i in ids_f if !(i in Wforall_f)], X1c)

# ── closed loop and witness words ────────────────────────────────────────────────────────────────
x0 = collect(Float64, X0)
run = PCQ.simulate_closed_loop(
    f,
    PCQ.solve_concrete_problem(syn_c),
    x0,
    initial_memory_b(syn_c, x0);
    N = 40,
)
word_syn = join(run.U)
branches = witness_words(f, cons, x0, 0)
shown = length(branches) ≤ 2 ? branches : [branches[1], branches[end]]
println(
    "word ",
    word_syn,
    "; ",
    length(branches),
    " witness words, shown ",
    join([join(b.word) for b in shown], " "),
)

# ── panels ───────────────────────────────────────────────────────────────────────────────────────
function decorate!(p, runs)
    Plots.plot!(
        p,
        X1c;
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
    for (X, col) in runs
        Plots.plot!(
            p,
            first.(X),
            last.(X);
            color = col,
            linealpha = 1.0,
            linewidth = 2.0,
            marker = :circle,
            markersize = 2.6,
            markerstrokewidth = 0,
            label = "",
        )
    end
    Plots.scatter!(
        p,
        [x0[1]],
        [x0[2]];
        color = :white,
        markerstrokecolor = :black,
        markerstrokewidth = 0.8,
        markersize = 3,
        label = "",
    )
    Plots.plot!(p; xlims = (-L, L), ylims = (-L, L))
    return p
end
sty(col) = "$col, line width=2pt, mark=*, mark size=1.4pt, mark options={solid, fill=$col}"
# (a): red, then orange (won under arbitrary switching), then green (won under the constraint) on top
pa = Plots.plot(; aspect_ratio = :equal, legend = false)
fill_rings!(pa, rings_c_syn_lost, LOST)
fill_rings!(pa, rings_f_syn_won, UNSOUND)
fill_rings!(pa, rings_c_syn_won, WON)
out = latex_axes_lm(
    decorate!(pa, [(run.X, :black)]),
    joinpath(FIGDIR, "running_synthesis.png");
    legend = [(sty("black"), "\$$word_syn\$")],
)
println("wrote ", out)
# (b): green (verified under the constraint), then blue (not verified under arbitrary switching), then red on top.
# The second word in violet, since blue marks a set; xcolor's violet is rgb(0.5, 0, 0.5).
pb = Plots.plot(; aspect_ratio = :equal, legend = false)
fill_rings!(pb, rings_c_ver_won, WON)
fill_rings!(pb, rings_f_ver_lost, MISSED)
fill_rings!(pb, rings_c_ver_lost, LOST)
cols = [(:black, "black"), (Plots.RGB(0.5, 0.0, 0.5), "violet")]
out = latex_axes_lm(
    decorate!(pb, [(b.X, cols[i][1]) for (i, b) in enumerate(shown)]),
    joinpath(FIGDIR, "running_verification.png");
    legend = [(sty(cols[i][2]), "\$$(join(b.word))\$") for (i, b) in enumerate(shown)],
)
println("wrote ", out)
