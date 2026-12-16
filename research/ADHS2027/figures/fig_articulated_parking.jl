# fig_articulated_parking.pdf: the (x₁, x₂) plane of E2 (top) and of E4 (bottom), one key.
#
#   julia --project=. figures/fig_articulated_parking.jl
#
# Reads results/data/e2_plane.jls and results/data/e4_plane.jls, saved by E2 and E4 when
# FIGURES=1: draws what fig_e2 and fig_e4 draw in (x₁, x₂), both frames one column wide.

include(joinpath(@__DIR__, "..", "lib", "setup.jl"))
include(joinpath(@__DIR__, "..", "lib", "helpers.jl"))
include(joinpath(@__DIR__, "..", "lib", "figures.jl"))

# The data an experiment saved with save_figure_data.
load_figure_data(name) = Serialization.deserialize(joinpath(RESULTS, "data", "$name.jls"))

# Draws fig_articulated_parking: (a) the E2 plane, (b) the E4 plane, a key.
# `e2`, `e4`: the data of E2 and E4 (frame, walls, sets, ellipsoids, nominal, t; E4 also the
# obstacles as constrained).
function articulated_parking_figure(e2, e4)
    # obstacles as constrained: 0.5 m margin (outline in the fill: GR draws lw = 0 as a hairline)
    MARGIN = (; color = :gray85, linecolor = :gray85, alpha = 1, lw = 0)
    # under the obstacles: they show over white, as in fig_e4
    CLEAR = (; color = :white, linecolor = :white, alpha = 1, lw = 0)
    TITLE = 8.46  # title centre above the frame (pt): fig_e6, 0.45 m at 18.8 pt/m
    lims(frame) = Tuple((LazySets.low(frame, i), LazySets.high(frame, i)) for i in 1:2)
    # the obstacles of E2 and the cars of E4: one key entry, in OBSTACLE_STYLE
    @assert Base.structdiff(e2.walls[1][3], (; seriestype = nothing)) == OBSTACLE_STYLE
    @assert e4.walls[1][3] == OBSTACLE_STYLE

    # A panel: obstacle layers, target, ellipsoids, nominal and x0, as in fig_e2 and fig_e4.
    function draw_panel(d, layers; xticks, yticks, top_margin)
        # bottom_margin: negative, GR over-reserves label space
        p = panel(;
            xlabel = POSITION_LABELS[1],
            ylabel = POSITION_LABELS[2],
            xticks,
            yticks,
            top_margin,
            bottom_margin = -1.5Plots.mm,
        )
        plot_walls!(p, layers)
        sets = (; system = (; X = nothing), d.initial_set, d.target_set)
        plot_task!(p, sets; walls = false)
        plot_ellipsoids!(p, d.ellipsoids, d.t)
        plot_path!(p, d.nominal)
        plot_initial!(p, d.initial_set)
        xlims, ylims = lims(d.frame)
        return Plots.plot!(p; xlims, ylims, widen = false)  # framed on the box, after the series
    end

    # The key: obstacles, auxiliary obstacle, x0, target, ellipsoids, nominal; the 0.5 m
    # margin has no entry (the row does not fit with it).
    entries = [
        KEYS.walls,
        ("auxiliary obstacle", (; seriestype = :shape, e4.walls[2][3]...)),
        KEYS.initial,
        KEYS.target,
        KEYS.chain,
        KEYS.nominal,
    ]

    # Both frames one column wide (the column aligns them), each at its own scale with
    # equal axes; the titles; the key under (b), its hatch at the scale of (b).
    function layout(pa, pb, key)
        fig = Plots.plot(pa, pb, key; layout = Plots.grid(3, 1), size = (COLUMN, 400))
        span(i, letter) = -(reverse(Plots.axis_limits(fig[i], letter))...)
        scales = (0.0Plots.mm, 0.0Plots.mm)  # length per m of (a), (b)
        for _ in 1:8
            Plots.prepare_output(fig)
            areas = Plots.plotarea.((fig[1], fig[2], fig[3]))
            scales = Tuple(Plots.width(areas[i]) / span(i, :x) for i in 1:2)
            pads =
                sum(Plots.height(Plots.bbox(fig[i])) - Plots.height(areas[i]) for i in 1:3)
            inner = [span(1, :y) * scales[1], span(2, :y) * scales[2], KEY_ROW * Plots.px]
            fig.layout.heights .= inner ./ sum(inner) .* Plots.pct
            Plots.plot!(fig; size = (COLUMN, (pads + sum(inner)) / Plots.px))
        end
        # equal axes once at scale (set earlier, the frame width would follow its height)
        Plots.plot!(fig; aspect_ratio = :equal, subplot = 1)
        Plots.plot!(fig; aspect_ratio = :equal, subplot = 2)
        Plots.prepare_output(fig)
        for (i, title) in enumerate(("(a) forward parking", "(b) parallel parking"))
            (x0, x1), (_, y1) = Plots.axis_limits(fig[i], :x), Plots.axis_limits(fig[i], :y)
            Plots.annotate!(
                fig[i],
                (x0 + x1) / 2,
                y1 + TITLE * Plots.px / scales[i],
                Plots.text(title, 6, :center, :black; family = TEX_FONT),
            )
        end
        # the hatched obstacle is drawn in (b)
        return row_key!(fig, entries; printed = scales[2] / Plots.pt)
    end

    pa = draw_panel(e2, e2.walls; xticks = 0:2:10, yticks = 0:2:8, top_margin = 2Plots.mm)
    pb = draw_panel(
        e4,
        [
            ("0.5 m margin", e4.constrained, MARGIN)
            ("", reduce(vcat, [boxes for (_, boxes, _) in e4.walls]), CLEAR)
            e4.walls
        ];
        xticks = 0:2:20,
        yticks = 0:2:4,
        top_margin = 0Plots.mm,
    )
    return layout(pa, pb, key_panel(; top_margin = -6Plots.mm))
end

save_figure(
    articulated_parking_figure(load_figure_data("e2_plane"), load_figure_data("e4_plane")),
    "fig_articulated_parking",
)
