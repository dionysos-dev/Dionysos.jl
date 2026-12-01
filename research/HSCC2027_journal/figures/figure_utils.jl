# Shared by the scripts of this folder, which draw the figures of the journal paper
# (research/HSCC2027_journal_paper_v2) from the quotients that the experiments cache in
# cache/; they build none. They are written into the paper's Figures/ and Tikz/ when the paper
# lies beside the capsule, into results/ otherwise; `FIGURES_OUT=<dir>` writes them into <dir>, for instance to compare a regenerated figure with the one in the paper.
const CAP = dirname(@__DIR__)
const PAPER = joinpath(dirname(CAP), "HSCC2027_journal_paper_v2")
const FIGURES_OUT = get(ENV, "FIGURES_OUT", "")
const FIGDIR =
    !isempty(FIGURES_OUT) ? FIGURES_OUT :
    isdir(PAPER) ? joinpath(PAPER, "Figures") : joinpath(CAP, "results")
const TIKZDIR =
    !isempty(FIGURES_OUT) ? FIGURES_OUT :
    isdir(PAPER) ? joinpath(PAPER, "Tikz") : joinpath(CAP, "results")
cd(CAP)
include(joinpath(CAP, "common.jl"))
import PNGFiles
import Plots
import CairoMakie
import CairoMakie: @L_str
mkpath(FIGDIR)
mkpath(TIKZDIR)

# Colours of the sets: won, lost, won only under arbitrary switching, lost only under it.
const WON = Plots.RGB(0.36, 0.70, 0.36)
const LOST = Plots.RGB(0.85, 0.33, 0.31)
const UNSOUND = Plots.RGB(0.98, 0.65, 0.13)
const MISSED = Plots.RGB(0.40, 0.62, 0.95)

"Crops the PNG at `path` to its content, keeping `pad` pixels of background."
function crop_png!(path; pad = 3)
    img = PNGFiles.load(path)
    bg = img[1, 1]
    rows = findall(i -> any(!=(bg), view(img, i, :)), axes(img, 1))
    cols = findall(j -> any(!=(bg), view(img, :, j)), axes(img, 2))
    (isempty(rows) || isempty(cols)) && return nothing
    r = max(first(rows) - pad, 1):min(last(rows) + pad, size(img, 1))
    c = max(first(cols) - pad, 1):min(last(cols) + pad, size(img, 2))
    PNGFiles.save(path, img[r, c])
    return nothing
end

"""
    latex_axes_lm(p, out; legend, width_pt, ticks)

The Plots figure `p`, rasterised without axes, inside a pgfplots axis typeset in Latin Modern, the font
of the paper, written as the PNG `out`. `legend` is a list of (pgfplots style, label) pairs.
"""
function latex_axes_lm(
    p,
    out;
    legend = nothing,
    width_pt = 95,
    tick_pt = 7,
    label_pt = 8,
    dpi = 400,
    ticks = "-10,-5,0,5,10",
)
    (x0, x1), (y0, y1) = Plots.xlims(p), Plots.ylims(p)
    h = round(Int, width_pt * (y1 - y0) / (x1 - x0))
    dir = mktempdir()
    img = joinpath(dir, "graphics.png")
    Plots.plot!(
        p;
        framestyle = :box,
        ticks = false,
        xlabel = "",
        ylabel = "",
        title = "",
        xlims = (x0, x1),
        ylims = (y0, y1),
        widen = false,
        left_margin = 0Plots.PlotMeasures.mm,
        right_margin = 0Plots.PlotMeasures.mm,
        top_margin = 0Plots.PlotMeasures.mm,
        bottom_margin = 0Plots.PlotMeasures.mm,
        dpi = dpi,
    )
    Plots.savefig(p, img)
    crop_png!(img; pad = 0)
    let a = PNGFiles.load(img), k = 2
        PNGFiles.save(img, a[(1 + k):(end - k), (1 + k):(end - k)])
    end
    leg_opts =
        isnothing(legend) ? "" :
        "  legend pos=north east, legend cell align=left,\n  legend style={font=\\fontsize{6}{7}\\selectfont, fill=white, draw=black, inner sep=1pt},\n"
    leg_body =
        isnothing(legend) ? "" :
        join(
            ["\\addlegendimage{$st}\n\\addlegendentry{$tx}" for (st, tx) in legend],
            "\n",
        ) * "\n"
    write(
        joinpath(dir, "fig.tex"),
        """
\\documentclass[border=1pt]{standalone}
\\usepackage[T1]{fontenc}
\\usepackage{lmodern}
\\usepackage{pgfplots}
\\pgfplotsset{compat=1.16}
\\begin{document}
\\begin{tikzpicture}
\\begin{axis}[
  width=$(width_pt)pt, height=$(h)pt, scale only axis,
  axis lines=box, axis line style={line width=0.4pt},
  enlargelimits=false,
  xmin=$x0, xmax=$x1, ymin=$y0, ymax=$y1,
  xtick={$ticks}, ytick={$ticks},
  xlabel={\$x_1\$}, ylabel={\$x_2\$},
  tick label style={font=\\fontsize{$tick_pt}{$(tick_pt + 2)}\\selectfont},
  label style={font=\\fontsize{$label_pt}{$(label_pt + 2)}\\selectfont},
  tick align=outside, xtick pos=bottom, ytick pos=left,
$leg_opts]
\\addplot[forget plot] graphics[xmin=$x0, xmax=$x1, ymin=$y0, ymax=$y1]{graphics.png};
$leg_body\\end{axis}
\\end{tikzpicture}
\\end{document}
""",
    )
    cd(dir) do
        Base.run(`pdflatex -interaction=nonstopmode -halt-on-error fig.tex`)
        return nothing
    end
    Base.run(
        `pdftocairo -png -r $dpi -singlefile $(joinpath(dir, "fig.pdf")) $(splitext(out)[1])`,
    )
    crop_png!(out)
    rm(dir; recursive = true, force = true)
    return out
end

"The Latin Modern font file, for the labels of the 3-D panels, or `nothing` if it is not found."
latin_modern() =
    let kp = Sys.which("kpsewhich")
        p = kp === nothing ? "" : try
            strip(read(`$kp lmroman10-regular.otf`, String))
        catch
            ""
        end
        isempty(p) || !isfile(p) ? nothing : String(p)
    end

"The vertices of the convex polygon `P` in cyclic order, or `nothing` if it has fewer than three."
function ring(P)
    V = LazySets.vertices_list(UT._as_hpolytope(P))
    length(V) < 3 && return nothing
    c = sum(V) / length(V)
    return V[sortperm([atan(v[2] - c[2], v[1] - c[1]) for v in V])]
end

parts(S) = S isa LazySets.UnionSetArray ? S.array : [S]

"The convex parts of the cells `ids` of the quotient `q`, clipped to the convex set `C`, as vertex rings."
function clipped_rings(q, ids, C)
    rings = Vector{Vector{Vector{Float64}}}()
    for i in ids, P in parts(q.states[i].set)
        I = LazySets.intersection(UT._as_hpolytope(P), C)
        LazySets.isempty(I) && continue
        r = ring(I)
        r === nothing || push!(rings, r)
    end
    return rings
end

"Fills all `rings` with one colour, as one series."
function fill_rings!(p, rings, colour)
    isempty(rings) && return p
    X = Float64[]
    Y = Float64[]
    for r in rings
        append!(X, first.(r))
        push!(X, r[1][1], NaN)
        append!(Y, last.(r))
        push!(Y, r[1][2], NaN)
    end
    Plots.plot!(
        p,
        Plots.Shape(X, Y);
        seriestype = :shape,
        fillcolor = colour,
        linecolor = colour,
        linewidth = 0.5,
        fillalpha = 1.0,
        linealpha = 1.0,
        seriesalpha = 1.0,
        label = "",
    )
    return p
end

const LATIN_MODERN = latin_modern()

# ── drawing a quotient, and its facets per cell ──────────────────────────────────────────────────────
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
        fonts = isnothing(LATIN_MODERN) ? NamedTuple() : (; regular = LATIN_MODERN),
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
