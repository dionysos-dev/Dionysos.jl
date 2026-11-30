# Figure 3(a) of the journal paper: the regions, the pieces of the running example's GLF on the constraint
# graph at the outer level tau_X (node a dashed, node b solid), the working set X_1 and the sublevel sets at the
# terminal level Gamma. Same certificate as experiments/E3_constrained_plant.jl (HiGHS, seven cones per node).
# Writes Tikz/running_sets.tex.
include(joinpath(@__DIR__, "figure_utils.jl"))
import Printf

f = switched([A1, A2]; controlled = true)
cons = certificate(f, PCLF.edgeList_to_LabDigraph(CONSTRAINT_EDGES))
τX = cons.ΓX
Γ = cons.ΓX * cons.γ^(cons.N - 1)
println(
    "rate = ",
    cons.γ,
    "   N (paper) = ",
    cons.N - 1,
    "   tau_X = ",
    τX,
    "   Gamma = ",
    Γ,
)

piece(nd, τ) = UT._as_hpolytope(PCLF.get_sublevel_set(cons.pclf.pieces[nd], τ))
path(P) =
    join([Printf.@sprintf("(%.3f,%.3f)", v[1], v[2]) for v in ring(P)], " -- ") * " -- cycle"
centroid(P) = (V = ring(P); sum(V) / length(V))

Xa, Xb = piece(1, τX), piece(0, τX)
X1 = LazySets.intersection(Xa, Xb)
Da, Db = piece(1, Γ), piece(0, Γ)
allv = vcat(ring(Xa), ring(Xb), [ring(R) for (_, R) in REGIONS]...)
L = ceil(maximum(maximum(abs.(v)) for v in allv)) + 0.5
unit = 5.6 / (2L)

io = IOBuffer()
println(
    io,
    "% Written by research/HSCC2027_journal/figures/fig_running_sets.jl. Do not edit by hand.",
)
println(
    io,
    "% Running example: regions, pieces at tau_X (node a dashed), working set X_1, terminal sublevel sets.",
)
println(io, Printf.@sprintf("\\begin{tikzpicture}[x=%.4fcm, y=%.4fcm]", unit, unit))
println(
    io,
    "\\filldraw[fill=gray!10, draw=gray!70, line width=0.5pt, dashed] ",
    path(Xa),
    ";",
)
println(io, "\\filldraw[fill=gray!10, draw=gray!70, line width=0.5pt] ", path(Xb), ";")
println(io, "\\draw[black, line width=0.9pt] ", path(X1), ";")
colours = ["green!50!black", "blue!60!black", "orange!90!black"]
for (i, (_, R)) in enumerate(REGIONS)
    println(
        io,
        "\\filldraw[fill=$(colours[i]), fill opacity=0.3, draw=black, line width=1.2pt] ",
        path(R),
        ";",
    )
end
println(
    io,
    "\\filldraw[fill=red, fill opacity=0.3, draw=red, line width=0.6pt, dashed] ",
    path(Da),
    ";",
)
println(
    io,
    "\\filldraw[fill=red, fill opacity=0.3, draw=red, line width=0.6pt] ",
    path(Db),
    ";",
)
for (i, (_, R)) in enumerate(REGIONS)
    c = centroid(R) .+ (i == 2 ? [3.272, -2.366] : [0.0, 0.0])   # R_2 beside its thin triangle
    println(
        io,
        Printf.@sprintf(
            "\\node[text=%s] at (%.3f,%.3f) {\\small\$R_%d\$};",
            colours[i],
            c[1],
            c[2],
            i
        )
    )
end
# X_1 inside, near its lowest vertex; X_2 outside X_1, at an outer vertex of the pieces
let V = ring(X1)
    v = V[argmin([w[2] for w in V])]
    println(
        io,
        Printf.@sprintf(
            "\\node at (%.3f,%.3f) {\\small\$\\mathcal X_1\$};",
            0.82 * v[1],
            0.82 * v[2]
        )
    )
end
let cs = LazySets.constraints_list(X1), V = vcat(ring(Xa), ring(Xb))
    far = filter(w -> maximum(c.a' * w - c.b for c in cs) > 1e-6, V)
    cand = isempty(far) ? V : far
    v = cand[argmax([w[1] + w[2] for w in cand])]
    println(
        io,
        Printf.@sprintf(
            "\\node[text=gray!80!black] at (%.3f,%.3f) {\\small\$\\mathcal X_2\$};",
            1.1 * v[1],
            1.1 * v[2]
        )
    )
end
println(
    io,
    Printf.@sprintf(
        "\\draw[line width=0.4pt] (%.1f,%.1f) rectangle (%.1f,%.1f);",
        -L,
        -L,
        L,
        L
    )
)
for t in (L >= 11 ? (-10:5:10) : (-5:5:5))
    println(
        io,
        Printf.@sprintf(
            "\\draw[line width=0.4pt] (%d,%.1f) -- (%d,%.2f) node[below] {\\scriptsize\$%d\$};",
            t,
            -L,
            t,
            -L - 0.25,
            t
        )
    )
    println(
        io,
        Printf.@sprintf(
            "\\draw[line width=0.4pt] (%.1f,%d) -- (%.2f,%d) node[left] {\\scriptsize\$%d\$};",
            -L,
            t,
            -L - 0.25,
            t,
            t
        )
    )
end
println(io, Printf.@sprintf("\\node at (0,%.2f) {\\small\$x_1\$};", -L - 3.0))
println(io, Printf.@sprintf("\\node[rotate=90] at (%.2f,0) {\\small\$x_2\$};", -L - 3.4))
println(io, "\\end{tikzpicture}")
out = joinpath(TIKZDIR, "running_sets.tex")
write(out, String(take!(io)))
println("wrote ", out)
