# Figures 8 and 9 of the journal paper (Section 8.1, "Complete versus co-complete graphs"): the
# iCLF-based and PCLF-based quotients of system (16) for the primal and the dual certificates, and their
# facets per cell. From the quotients cached by experiments/E3_complete_cocomplete.jl, on its levels
# (N = 8). Writes Figures/pd_{primal,dual}_3d.png, Figures/pd_{primal,dual}_iclf.png and
# Figures/pd_facets_hist.pdf.
include(joinpath(@__DIR__, "figure_utils.jl"))

const LEVELS = (; N = 8)

# ── Figures 8 and 9 ──────────────────────────────────────────────────────────────────────────────
fh = Dict{String, Vector{Int}}()
for tag in ("primal", "dual")
    qp = load_cached("E3_$(tag)_pclf", LEVELS).quotient
    println("$tag certificate, PCLF-based quotient: ", length(qp.states), " cells")
    layered_png(qp, joinpath(FIGDIR, "pd_$(tag)_3d.png"); regions = false)
    fh["$(tag)_pclf"] = facets(qp)
    qp = nothing
    GC.gc()
    qi = load_cached("E3_$(tag)_iclf", LEVELS).quotient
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
