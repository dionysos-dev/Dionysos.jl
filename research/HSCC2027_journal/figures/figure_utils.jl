# Shared by the scripts of this folder, which draw the figures of the journal paper
# (research/HSCC2027_journal_paper_v2) from the caches of this capsule (cache/) and of the conference
# capsule (research/HSCC2027/cache). `FIGURES_OUT=<dir>` writes every figure into <dir> instead of the
# paper's Figures/ and Tikz/, for instance to compare a regenerated figure with the one in the paper.
const CAP = dirname(@__DIR__)
const CONF = joinpath(dirname(CAP), "HSCC2027")
const PAPER = joinpath(dirname(CAP), "HSCC2027_journal_paper_v2")
const FIGURES_OUT = get(ENV, "FIGURES_OUT", "")
const FIGDIR = isempty(FIGURES_OUT) ? joinpath(PAPER, "Figures") : FIGURES_OUT
const TIKZDIR = isempty(FIGURES_OUT) ? joinpath(PAPER, "Tikz") : FIGURES_OUT
cd(CAP)
include(joinpath(CAP, "common.jl"))
import PNGFiles
const OPDS = DI.Optim.DiscreteSystems
mkpath(FIGDIR)
mkpath(TIKZDIR)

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

"""
    initial_memory_b(opt, x)

The controller memory from `x` at the initial node b of the constraint graph (node 0), as
`PCQ.initial_controller_memory` restricted to that node.
"""
function initial_memory_b(opt, x)
    Q = opt.quotient_automaton
    P = opt.abstract_optimizer.product_automaton_optimizer.problem.system
    W = opt.abstract_optimizer.product_automaton_optimizer.controllable_set
    absprob = opt.abstract_problem
    labeling =
        absprob.labeling isa Function ? absprob.labeling :
        OPDS.labeling_function_from_state_sets(absprob.labeling)
    spec = absprob.spec
    for (qs, qid) in enumerate(Q.qids)
        (Q.quotient.states[qid].node == 0 && x ∈ Q.quotient.states[qid].set) || continue
        qa = OPDS.step(spec, OPDS.init_state(spec), labeling(qs))
        p0 = get(P.pid, (qs, qa), nothing)
        p0 !== nothing && p0 in W && return (qa, qid)
    end
    return error("no winning cell at node b contains x0")
end

# The constraint graph of the running example: node 0 is b (initial, mode 1 allowed), node 1 is a (mode 1
# just applied), edges (source, target, mode).
const CONSTRAINT_EDGES = [(0, 0, 2), (0, 1, 1), (1, 0, 2)]
