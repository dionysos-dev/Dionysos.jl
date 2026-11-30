# Figures 6 to 9 of the journal paper (Section 8.1), the conference figures redrawn in the style of the running
# example, from the cached conference quotients (research/HSCC2027/cache, written by research/HSCC2027/run_all.jl)
# and the De Bruijn certificate of this capsule, which is the conference PCLF. Writes Tikz/glb_sets.tex,
# Figures/glb_quotient_3d.png, Figures/glb_iclf_quotient.png, Figures/glb_facets_hist.pdf,
# Figures/pd_{primal,dual}_3d.png, Figures/pd_{primal,dual}_iclf.png and Figures/pd_facets_hist.pdf.
include(joinpath(@__DIR__, "figure_utils.jl"))
import CairoMakie
import CairoMakie: @L_str

latinmodern = latin_modern()

load_conf(name) = JLD2.jldopen(joinpath(CONF, "cache", name), "r") do io
    return io["quotient"]
end
nodes_of(q) = sort(unique(st.node for st in values(q.states)); by = string)
function extent(q)
    m = 0.0
    for st in values(q.states), P in parts(st.set)
        for v in LazySets.vertices_list(UT._as_hpolytope(P))
            m = max(m, maximum(abs, v))
        end
    end
    return m
end

"The quotient `q`, one layer per node (the first node below, named a), each colour one cell."
function layered_png(q, out; regions = true, zlabels = ["node a", "node b"])
    nds = nodes_of(q)
    node_z = Dict(nd => z for (nd, z) in zip(nds, (0.0, 1.0)))
    mk = CairoMakie.Figure(;
        size = (900, 700),
        fonts = isnothing(latinmodern) ? NamedTuple() : (; regular = latinmodern),
    )
    ax = CairoMakie.Axis3(
        mk[1, 1];
        xlabel = L"x_1",
        ylabel = L"x_2",
        zlabel = "",
        zticks = ([0.0, 1.0], zlabels),
        azimuth = 1.2π,
        elevation = 0.16π,
        xlabelsize = 34,
        ylabelsize = 34,
        zlabelsize = 34,
        xticklabelsize = 28,
        yticklabelsize = 28,
        zticklabelsize = 28,
    )
    DI.plot_augmented_bisimulation!(
        ax,
        q;
        node_z = node_z,
        color_by = :state,
        alpha = 0.55,
        show_contours = false,
    )
    if regions
        for (_, R) in REGIONS
            V = ring(R)
            push!(V, V[1])
            for z in values(node_z)
                CairoMakie.lines!(
                    ax,
                    first.(V),
                    last.(V),
                    fill(z + 0.005, length(V));
                    color = :black,
                    linewidth = 2.5,
                )
            end
        end
    end
    CairoMakie.save(out, mk; px_per_unit = 3)
    crop_png!(out)
    return println("wrote ", basename(out))
end

"The quotient `q` in the plane, each colour one cell."
function flat_png(q, out; L, regions = true, ticks, width_pt = 95)
    p = Plots.plot(; aspect_ratio = :equal, legend = false)
    Plots.plot!(
        p,
        q;
        what = :states,
        by = :state,
        show_contours = true,
        linewidth = 0.2,
        fillalpha = 0.6,
    )
    if regions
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
    end
    Plots.plot!(p; xlims = (-L, L), ylims = (-L, L))
    latex_axes_lm(p, out; ticks, width_pt)
    return println("wrote ", basename(out))
end

facets(q) = PCQ.cell_complexities(q)[2]

"Overlaid histograms of facets per cell, iCLF (firebrick) and PCLF (steelblue), as a pgfplots axis."
function hist_axis(fi, fp; top, label = "", legend = false, xlabel = true)
    bins = collect(range(0, 1.02 * top; length = 45))
    count_in(v) = [count(x -> bins[k] <= x < bins[k + 1], v) for k in 1:(length(bins) - 1)]
    coords(c) =
        join(
            ["($(round(bins[k]; digits = 3)),$(max(c[k], 0.7)))" for k in eachindex(c)],
            " ",
        ) * " ($(round(bins[end]; digits = 3)),0.7)"
    ci, cp = count_in(fi), count_in(fp)
    return """
\\begin{axis}[
  width=205pt, height=70pt, scale only axis, ymode=log, ymin=0.7, ymax=5000, log origin=infty,
  xmin=0, xmax=$(round(1.02 * top; digits = 3)), axis lines=box, axis line style={line width=0.4pt},
  tick label style={font=\\fontsize{7}{8}\\selectfont}, label style={font=\\fontsize{8}{9}\\selectfont},
  ylabel={cells}, $(xlabel ? "xlabel={facets per cell}," : "xticklabels={},") tick align=outside, xtick pos=bottom, ytick pos=left,$(legend ? " legend pos=north east, legend cell align=left, legend style={font=\\fontsize{7}{8}\\selectfont, draw=black, inner sep=1pt}," : "")
]
\\addplot[ybar interval, area legend, fill=firebrick, draw=firebrick, fill opacity=0.55, draw opacity=0.8] coordinates {$(coords(ci))};
\\addplot[ybar interval, area legend, fill=steelblue, draw=steelblue, fill opacity=0.55, draw opacity=0.8] coordinates {$(coords(cp))};
\\draw[firebrick, dashed, line width=1pt] (axis cs:$(maximum(fi)),0.7) -- (axis cs:$(maximum(fi)),5000);
\\draw[steelblue, dashed, line width=1pt] (axis cs:$(maximum(fp)),0.7) -- (axis cs:$(maximum(fp)),5000);
$(isempty(label) ? "" : "\\node[anchor=north west, font=\\fontsize{7}{8}\\selectfont] at (rel axis cs:0.55,0.95) {$label};")
$(legend ? "\\legend{iCLF, PCLF}" : "")
\\end{axis}
"""
end
function hist_pdf(axes_tex, out)
    dir = mktempdir()
    write(
        joinpath(dir, "h.tex"),
        """
\\documentclass[border=1pt]{standalone}
\\usepackage[T1]{fontenc}
\\usepackage{lmodern}
\\usepackage{pgfplots}
\\pgfplotsset{compat=1.16}
\\definecolor{firebrick}{RGB}{178,34,34}
\\definecolor{steelblue}{RGB}{70,130,180}
\\begin{document}
\\begin{tikzpicture}
$axes_tex
\\end{tikzpicture}
\\end{document}
""",
    )
    cd(dir) do
        Base.run(`pdflatex -interaction=nonstopmode -halt-on-error h.tex`)
        return nothing
    end
    cp(joinpath(dir, "h.pdf"), out; force = true)
    rm(dir; recursive = true, force = true)
    return println("wrote ", basename(out))
end

# ── Figure 6(a): the sets of the De Bruijn PCLF, drawn as Figure 3(a), with D_1 and D_2 ──────────────
f = switched([A1, A2]; controlled = true)
debruijn = PCLFProducer.generate_DeBruijn_edges(2, 1)
free = certificate(f, debruijn; with_common = true)
nds = sort(collect(debruijn.verts); by = string)
println(
    "De Bruijn nodes ",
    nds,
    " (a, b); rate ",
    free.γ,
    ", tau_X ",
    free.ΓX,
    ", N ",
    free.N - 1,
)
piece(nd, τ) = UT._as_hpolytope(PCLF.get_sublevel_set(free.pclf.pieces[nd], τ))
Γ = free.ΓX * free.γ^(free.N - 1)
path(P) =
    join(
        ["($(round(v[1]; digits = 3)),$(round(v[2]; digits = 3)))" for v in ring(P)],
        " -- ",
    ) * " -- cycle"
Xa, Xb = piece(nds[1], free.ΓX), piece(nds[2], free.ΓX)
X1 = LazySets.intersection(Xa, Xb)
Da, Db = piece(nds[1], Γ), piece(nds[2], Γ)
D1 = LazySets.intersection(Da, Db)
L = 13.5
unit = 5.6 / (2L)
io = IOBuffer()
println(
    io,
    "% Written by research/HSCC2027_journal/figures/fig_experiments.jl. Do not edit by hand.",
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
q2 = load_conf("exp1_approach2_6.jld2")
println("example of Gol et al., PCLF-based quotient: ", length(q2.states), " cells")
layered_png(q2, joinpath(FIGDIR, "glb_quotient_3d.png"))
f2 = facets(q2)
q2 = nothing
GC.gc()
q1 = load_conf("exp1_approach1_6.jld2")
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

# ── Figures 8 and 9 ──────────────────────────────────────────────────────────────────────────────
fh = Dict{String, Vector{Int}}()
for tag in ("primal", "dual")
    qp = load_conf("exp3_$(tag)_approach2_9.jld2")
    println("$tag certificate, PCLF-based quotient: ", length(qp.states), " cells")
    layered_png(qp, joinpath(FIGDIR, "pd_$(tag)_3d.png"); regions = false)
    fh["$(tag)_pclf"] = facets(qp)
    qp = nothing
    GC.gc()
    qi = load_conf("exp3_$(tag)_approach1_9.jld2")
    println("$tag certificate, iCLF-based quotient: ", length(qi.states), " cells")
    Li = ceil(extent(qi) * 2) / 2 + 0.25
    flat_png(
        qi,
        joinpath(FIGDIR, "pd_$(tag)_iclf.png");
        L = Li,
        regions = false,
        ticks = "-4,-2,0,2,4",
    )
    fh["$(tag)_iclf"] = facets(qi)
    qi = nothing
    GC.gc()
end
top = maximum(maximum(v) for v in values(fh))
axes_tex =
    "\\begin{scope}\n" *
    hist_axis(fh["primal_iclf"], fh["primal_pclf"]; top, label = "primal", xlabel = false) *
    "\\end{scope}\n" *
    "\\begin{scope}[yshift=-82pt]\n" *
    hist_axis(fh["dual_iclf"], fh["dual_pclf"]; top, label = "dual", legend = true) *
    "\\end{scope}\n"
hist_pdf(axes_tex, joinpath(FIGDIR, "pd_facets_hist.pdf"))
