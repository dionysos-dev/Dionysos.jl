# Figures 6 and 7 of the journal paper (Section 8.1, "The example of Gol et al."): (a) the sets of the
# De Bruijn PCLF, drawn as Figure 3(a), with D_1 and D_2; (b) the iCLF-based quotient; (c) the PCLF-based
# quotient, one layer per node; Figure 7, the facets per cell of both. From the quotients cached by
# experiments/E2_gol_example.jl. Writes Tikz/glb_sets.tex, Figures/glb_quotient_3d.png,
# Figures/glb_iclf_quotient.png and Figures/glb_facets_hist.pdf.
include(joinpath(@__DIR__, "figure_utils.jl"))

# ── Figure 6(a): the sets of the De Bruijn PCLF, drawn as Figure 3(a), with D_1 and D_2 ──────────────
f = switched([A1, A2]; controlled = true)
debruijn = PCLFProducer.generate_DeBruijn_edges(2, 1)
free = certificate(f, debruijn; with_iclf = true)
nds = sort(collect(debruijn.verts); by = string)
println(
    "De Bruijn nodes ",
    nds,
    " (a, b); rate ",
    free.γ,
    ", tau_X ",
    free.τX,
    ", N ",
    free.N,
)
piece(nd, τ) = UT._as_hpolytope(PCLF.get_sublevel_set(free.glf.pieces[nd], τ))
Γ = free.τX * free.γ^(free.N)
path(P) =
    join(
        ["($(round(v[1]; digits = 3)),$(round(v[2]; digits = 3)))" for v in ring(P)],
        " -- ",
    ) * " -- cycle"
Xa, Xb = piece(nds[1], free.τX), piece(nds[2], free.τX)
X1 = LazySets.intersection(Xa, Xb)
Da, Db = piece(nds[1], Γ), piece(nds[2], Γ)
D1 = LazySets.intersection(Da, Db)
L = 13.5
unit = 5.6 / (2L)
io = IOBuffer()
println(
    io,
    "% Written by research/HSCC2027_journal/figures/fig_gol_example.jl. Do not edit by hand.",
)
println(
    io,
    "\\begin{tikzpicture}[x=$(round(unit; digits = 4))cm, y=$(round(unit; digits = 4))cm]",
)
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
    c = sum(ring(R)) / length(ring(R)) .+ (i == 2 ? [3.272, -2.366] : [0.0, 0.0])   # R_2 beside its thin triangle
    println(
        io,
        "\\node[text=$(colours[i])] at ($(round(c[1]; digits = 3)),$(round(c[2]; digits = 3))) {\\small\$R_$i\$};",
    )
end
let c = sum(ring(D1)) / length(ring(D1))
    println(
        io,
        "\\node at ($(round(c[1]; digits = 3)),$(round(c[2]; digits = 3))) {\\small\$\\mathcal D_1\$};",
    )
end
println(io, "\\node[text=red] at (-6.3,1.5) {\\small\$\\mathcal D_2\$};")   # left of the red sets, between R_1 and R_2
let V = ring(X1)
    v = V[argmin([w[2] for w in V])]
    println(
        io,
        "\\node at ($(round(0.82 * v[1]; digits = 3)),$(round(0.82 * v[2]; digits = 3))) {\\small\$\\mathcal X_1\$};",
    )
end
let cs = LazySets.constraints_list(X1), V = vcat(ring(Xa), ring(Xb))
    far = filter(w -> maximum(c.a' * w - c.b for c in cs) > 1e-6, V)
    cand = isempty(far) ? V : far
    v = cand[argmax([w[1] + w[2] for w in cand])]
    println(
        io,
        "\\node[text=gray!80!black] at ($(round(1.1 * v[1]; digits = 3)),$(round(1.1 * v[2]; digits = 3))) {\\small\$\\mathcal X_2\$};",
    )
end
println(io, "\\draw[line width=0.4pt] ($(-L),$(-L)) rectangle ($L,$L);")
for t in -10:5:10
    println(
        io,
        "\\draw[line width=0.4pt] ($t,$(-L)) -- ($t,$(-L - 0.25)) node[below] {\\scriptsize\$$t\$};",
    )
    println(
        io,
        "\\draw[line width=0.4pt] ($(-L),$t) -- ($(-L - 0.25),$t) node[left] {\\scriptsize\$$t\$};",
    )
end
println(io, "\\node at (0,$(-L - 3.0)) {\\small\$x_1\$};")
println(io, "\\node[rotate=90] at ($(-L - 3.4),0) {\\small\$x_2\$};")
println(io, "\\end{tikzpicture}")
write(joinpath(TIKZDIR, "glb_sets.tex"), String(take!(io)))
println("wrote glb_sets.tex")

# ── Figures 6(b, c) and 7 ────────────────────────────────────────────────────────────────────────
q2 = load_cached("E2_pclf", free).quotient
println("example of Gol et al., PCLF-based quotient: ", length(q2.states), " cells")
layered_png(q2, joinpath(FIGDIR, "glb_quotient_3d.png"))
f2 = facets(q2)
q2 = nothing
GC.gc()
q1 = load_cached("E2_iclf", free).quotient
println("example of Gol et al., iCLF-based quotient: ", length(q1.states), " cells")
flat_png(
    q1,
    joinpath(FIGDIR, "glb_iclf_quotient.png");
    L = 13.5,
    ticks = "-10,-5,0,5,10",
    width_pt = 125,
)
f1 = facets(q1)
q1 = nothing
GC.gc()
println(
    "facets per cell: PCLF-based mean ",
    round(sum(f2) / length(f2); digits = 1),
    " max ",
    maximum(f2),
    "; iCLF-based mean ",
    round(sum(f1) / length(f1); digits = 1),
    " max ",
    maximum(f1),
)
hist_pdf(
    hist_axis(f1, f2; top = max(maximum(f1), maximum(f2)), legend = true),
    joinpath(FIGDIR, "glb_facets_hist.pdf"),
)
