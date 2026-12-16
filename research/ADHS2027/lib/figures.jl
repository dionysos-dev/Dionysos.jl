# Figures and animations; they draw what the experiments computed.

import Serialization

# Style ------------------------------------------------------------------------------------

const COLUMN = 330  # one IFAC column (8.4 cm) at 100 dpi
const TEX_FONT = "Computer Modern"
# Style of the column figures; a string with $…$ and a backslash is set in LaTeX.
const STYLE = (;
    fontfamily = TEX_FONT,
    guidefontsize = 6,
    tickfontsize = 5,
    guidefontcolor = :black,
    tickfontcolor = :black,
    foreground_color_border = :black,
    legendfontsize = 5,
    foreground_color_legend = nothing,
    background_color_legend = nothing,
    grid = false,
    framestyle = :box,
)
const COLORS = (;
    initial = :green,
    target = :red,
    ellipsoid = :steelblue,
    ellipsoid_edge = :navy,
    nominal = :gray45,
    loop = :black,
    wall = :black,
    second = "#009E73",
    tractor = :gray60,
    trailer = :gray80,
    rig = :black,
)
const ALPHA = (; ellipsoid = 0.75, set = 0.5)
# The task objects, in every panel and key: obstacles, target, initial state x0 (a dot).
const OBSTACLE_STYLE = (; color = COLORS.wall, alpha = 0.8, lw = 0)
const TARGET_STYLE = (; color = COLORS.target, alpha = ALPHA.set, lw = 0)
const INITIAL_DOT = (; color = COLORS.initial, ms = 2.5, msw = 0, label = "")
# Ellipsoids, nominal and closed loop, in the panels and keys.
const ELLIPSOID_STYLE = (;
    color = COLORS.ellipsoid,
    alpha = ALPHA.ellipsoid,
    linecolor = COLORS.ellipsoid_edge,
    lw = 0.3,
)
const NOMINAL_STYLE = (; color = COLORS.nominal, lw = 0.9)
const LOOP_STYLE = (; color = COLORS.loop, lw = 0.9)
# Axis labels of the vehicle position (x₁, x₂), in m.
const POSITION_LABELS = (raw"$x_1\,(\mathrm{m})$", raw"$x_2\,(\mathrm{m})$")

# An empty panel in STYLE.
panel(; kwargs...) = Plots.plot(; STYLE..., legend = false, kwargs...)

# Saves `fig` as results/<name>.pdf.
function save_figure(fig, name)
    Plots.savefig(Plots.plot!(fig; grid = false), joinpath(RESULTS, "$name.pdf"))
    return println("figure: ", joinpath(RESULTS, "$name.pdf"))
end

# Sets and chains --------------------------------------------------------------------------

# The projection of a box on `dims`; a pair (lo, hi) is the 2-D box [lo, hi].
box2(H; dims = [1, 2]) = LazySets.Hyperrectangle(;
    low = SVector{2}(LazySets.low(H)[dims]),
    high = SVector{2}(LazySets.high(H)[dims]),
)
box2((lo, hi)::Tuple; dims = [1, 2]) =
    LazySets.Hyperrectangle(; low = SVector{2}(lo[dims]), high = SVector{2}(hi[dims]))
# Draws the projection of the box H on `dims`.
plot_box!(p, H; dims = [1, 2], kwargs...) =
    Plots.plot!(p, box2(H; dims); lw = 0, label = "", kwargs...)

# Draws the target and (on `walls`) the holes of X, on `dims`.
function plot_task!(p, problem; dims = [1, 2], walls = dims == [1, 2])
    X = problem.system.X
    if walls && X isa UT.SetMinus
        for H in holes(X)
            plot_box!(p, H; dims, OBSTACLE_STYLE...)
        end
    end
    plot_box!(p, problem.target_set; dims, TARGET_STYLE...)
    return p
end

# Draws the initial state x0 of the initial set {x0} on `dims`, last: over the ellipsoids.
function plot_initial!(p, X_I; dims = [1, 2], kwargs...)
    x0 = LazySets.center(X_I)
    return Plots.scatter!(p, [x0[dims[1]]], [x0[dims[2]]]; INITIAL_DOT..., kwargs...)
end

# Draws the ellipsoids (in z = x ./ t) in physical units, projected on `dims`.
function plot_ellipsoids!(p, ellipsoids, t; dims = [1, 2])
    for E in ellipsoids
        Ex = ST.denormalize_ellipsoid(E, t)
        Q = Matrix(LazySets.shape_matrix(Ex))[dims, dims]
        Plots.plot!(
            p,
            LazySets.Ellipsoid(LazySets.center(Ex)[dims], Matrix(LA.Symmetric(Q)));
            ELLIPSOID_STYLE...,
            label = "",
        )
    end
    return p
end

# Draws a trajectory (by default as the nominal) on `dims`.
function plot_path!(p, traj; dims = [1, 2], kwargs...)
    xs = ST.states(traj)
    return Plots.plot!(
        p,
        [x[dims[1]] for x in xs],
        [x[dims[2]] for x in xs];
        NOMINAL_STYLE...,
        label = "",
        kwargs...,
    )
end

# Keys -------------------------------------------------------------------------------------

# Key entries (label, handle). The handle's `seriestype`: :shape a box (hatched if it has a
# `hatch`), :scatter a dot, :path a segment, :ellipse an ellipse (`through`: a segment across
# it, in that style), :frame a box outline; its other fields are the panel's plot keywords.
const KEYS = (;
    walls = ("obstacles", (; seriestype = :shape, OBSTACLE_STYLE...)),
    initial = (raw"initial state $x_0$", (; seriestype = :scatter, INITIAL_DOT...)),
    target = (raw"target $X_T$", (; seriestype = :shape, TARGET_STYLE...)),
    chain = ("ellipsoids", (; seriestype = :ellipse, ELLIPSOID_STYLE...)),
    nominal = ("nominal", (; seriestype = :path, NOMINAL_STYLE...)),
)
# The paper's symbols, which replace these labels in every key when KEY_SYMBOLS is set.
const SYMBOLS = Dict(
    raw"initial state $x_0$" => raw"$x_0$",
    raw"target $X_T$" => raw"$X_T$",
    raw"targets $X_{T_1}, X_{T_2}$" => raw"$X_{T_1}, X_{T_2}$",
    raw"decision region $X_D$" => raw"$X_D$",
)
# Set: the rows of fig_e2–fig_e4, fig_e6, fig_e7 and fig_articulated_parking do not fit at
# the tick size with the full labels.
const KEY_SYMBOLS = true
# Key geometry, in units of the key font size: handle width and half-height, handle to text,
# text to the next handle; the dot's marker size.
const KEY_GEOMETRY =
    (; handle = 1.2, half = 0.45, text_gap = 0.4, entry_gap = 0.8, dot = 0.5)
# GR sets whole points only: the key text is set at KEY_FONT pt in a key subplot scaled to
# the chosen size (see row_key!).
const KEY_FONT = 10
const KEY_ROW = 18  # height of the key row of a column figure (px)

# An empty subplot, for the key row.
key_panel(; kwargs...) =
    Plots.plot(; framestyle = :none, legend = false, grid = false, kwargs...)

# The width (pt) of `label` set at `size` pt in `fig`, as GR measures it.
function text_width(fig, label, size)
    GR = Plots.GR
    GR.savestate()
    Plots.gr_set_font(Plots.font(KEY_FONT; family = TEX_FONT), fig)
    GR.setcharheight(Plots.gr_point_mult(fig) * size)
    xs, _ = Plots.gr_inqtext(0, 0, label)
    GR.restorestate()
    # NDC to px (the larger side of the figure is 1), then px to pt
    return (maximum(xs) - minimum(xs)) *
           maximum(Plots.get_size(fig)) *
           (Plots.px / Plots.pt)
end

# The left and right edges of the axes frame of `sp`: with equal axes, GR narrows the frame
# within the plot area, centred.
function frame_edges(sp)
    area = Plots.plotarea(sp)
    l, r = Plots.left(area), Plots.right(area)
    ratio = Plots.get_aspect_ratio(sp)
    ratio === :none && return l, r
    ratio === :equal && (ratio = 1)
    x0, x1, y0, y1 = Plots.gr_xy_axislims(sp)
    w = min(r - l, Plots.height(area) * (x1 - x0) / (y1 - y0) / ratio)
    return (l + r - w) / 2, (l + r + w) / 2
end

# Draws the handle `h` of a key entry on `sp`, from (x, y) at the font size f (pt), in a
# subplot scaled by s (line widths and markers divided by s); `printed`: pt per m of hatches.
function key_handle!(sp, h, x, y, f, s, printed)
    g = KEY_GEOMETRY
    w, d = g.handle * f, g.half * f
    kw = Base.structdiff(h, (; seriestype = nothing, label = nothing, hatch = nothing))
    kw = Base.structdiff(kw, (; through = nothing))
    kw = merge(kw, NamedTuple(k => kw[k] / s for k in (:lw, :msw) if haskey(kw, k)))
    kind = h.seriestype
    if kind == :shape
        plot_box!(sp, box2(((x, y - d), (x + w, y + d))); kw...)
        haskey(h, :hatch) && plot_hatch!(
            sp,
            (x, y - d),
            (x + w, y + d);
            spacing = h.hatch.spacing * printed,
            color = h.hatch.color,
            lw = h.hatch.lw / s,
        )
    elseif kind == :scatter
        Plots.scatter!(sp, [x + w / 2], [y]; kw..., ms = g.dot * f / s, label = "")
    elseif kind == :ellipse
        θ = range(0, 2π; length = 61)
        outline = Plots.Shape(x .+ w / 2 .* (1 .+ cos.(θ)), y .+ d .* sin.(θ))
        Plots.plot!(sp, outline; kw..., label = "")
        haskey(h, :through) && Plots.plot!(
            sp,
            [x, x + w],
            [y, y];
            h.through...,
            lw = h.through.lw / s,
            label = "",
        )
    elseif kind == :frame
        Plots.plot!(
            sp,
            [x, x + w, x + w, x, x],
            [y - d, y - d, y + d, y + d, y - d];
            kw...,
            label = "",
        )
    else
        Plots.plot!(sp, [x, x + w], [y, y]; kw..., label = "")
    end
    return sp
end

# Draws the key `entries` (label, handle) on the subplot `key` of `fig`, in one row from the
# left edge of the leftmost axes frame, within the right edge of the rightmost one, at the
# largest font from `guides` down to `ticks` pt, in steps of 0.25, that fits. With
# KEY_SYMBOLS, the entries labelled in `optional` are dropped if the row does not fit at
# `ticks`. `printed`: pt per m of the hatched handles. Run with JULIA_DEBUG=Main to see the
# chosen size.
function row_key!(
    fig,
    entries;
    key = length(fig.subplots),
    guides = STYLE.guidefontsize,
    ticks = STYLE.tickfontsize,
    optional = (),
    printed = 1.0,
)
    g = KEY_GEOMETRY
    Plots.prepare_output(fig)
    sp = fig[key]
    # the axes frames (a plot title is a frameless subplot)
    edges = [frame_edges(p) for p in fig.subplots if p !== sp && p[:framestyle] != :none]
    left, right = minimum(first.(edges)), maximum(last.(edges))
    area = Plots.plotarea(sp)
    pt(l) = l / Plots.pt
    x0, available = pt(left - Plots.left(area)), pt(right - left)
    W, H = pt(Plots.width(area)), pt(Plots.height(area))
    # (1e-6 pt: rounding, the frame may span the key subplot exactly)
    x0 >= -1e-6 && x0 + available <= W + 1e-6 || error(
        "the key subplot ($(round(W; digits = 1)) pt) is narrower than the frames " *
        "($(round(x0; digits = 1)) + $(round(available; digits = 1)) pt)",
    )
    labelled = [(KEY_SYMBOLS ? get(SYMBOLS, l, l) : l, h) for (l, h) in entries]
    width(es, f) =
        sum(f * (g.handle + g.text_gap) + text_width(fig, l, f) for (l, _) in es) +
        (length(es) - 1) * g.entry_gap * f
    KEY_SYMBOLS &&
        width(labelled, ticks) > available &&
        filter!(e -> first(e) ∉ optional, labelled)
    width(labelled, ticks) <= available || error(
        "key: $(round(width(labelled, ticks); digits = 1)) pt at $ticks pt, " *
        "$(round(available; digits = 1)) pt available",
    )
    f = Float64(guides)
    while width(labelled, f) > available
        f -= 0.25
    end
    s = f / KEY_FONT  # scale of the key subplot
    x, y = x0, H / 2
    for (label, h) in labelled
        key_handle!(sp, h, x, y, f, s, printed)
        x += f * (g.handle + g.text_gap)
        Plots.annotate!(
            sp,
            x,
            y,
            Plots.text(label, KEY_FONT, :left, :vcenter, :black; family = TEX_FONT),
        )
        x += text_width(fig, label, f) + g.entry_gap * f
    end
    Plots.plot!(sp; xlims = (0, W), ylims = (0, H), widen = false, legend = false)
    # the key subplot drawn in a copy of `fig` scaled by s: KEY_FONT pt prints at f pt
    scaled = Plots.Plot()
    merge!(scaled.attr, fig.attr)
    scaled[:thickness_scaling] = s
    sp.plt = scaled
    @debug "key" fontsize = f width = round(width(labelled, f); digits = 1) available =
        round(available; digits = 1) labels = first.(labelled)
    return fig
end

# E1 ---------------------------------------------------------------------------------------

# Draws fig_e1: the phase plane (θ, θ̇) with the sets, the ellipsoids and the nominal; a key.
function e1_figure(problem, result, t, nominal)
    p = panel(;
        xlabel = raw"$\theta\;(\mathrm{rad})$",
        ylabel = raw"$\dot\theta\;(\mathrm{rad/s})$",
        bottom_margin = -2Plots.mm,
    )
    plot_task!(p, problem)
    result === nothing || plot_ellipsoids!(p, result.lmi_data.ellipsoids, t)
    plot_path!(p, nominal)
    plot_initial!(p, problem.initial_set)
    keys = [KEYS.initial, KEYS.target, KEYS.chain, KEYS.nominal]
    result === nothing && filter!(k -> k != KEYS.chain, keys)
    heights = [260, KEY_ROW]  # px
    fig = Plots.plot(
        p,
        key_panel(; top_margin = -4.5Plots.mm);
        layout = Plots.grid(2, 1; heights = heights ./ sum(heights)),
        size = (COLUMN, sum(heights)),
    )
    return row_key!(fig, keys)
end

# E2–E4 ------------------------------------------------------------------------------------

# Draws a hatching of the 2-D box [lo, hi]: segments of slope 1, `spacing` apart along x.
function plot_hatch!(p, lo, hi; spacing, color = :gray25, lw = 0.4)
    xs, ys = Float64[], Float64[]
    for c in (floor((lo[2] - hi[1]) / spacing) * spacing):spacing:(hi[2] - lo[1])
        a, b = max(lo[1], lo[2] - c), min(hi[1], hi[2] - c)
        a < b && (append!(xs, (a, b, NaN)); append!(ys, (a + c, b + c, NaN)))
    end
    return Plots.plot!(p, xs, ys; color, lw, label = "")
end

# Draws the box [lo, hi] in the style `kw`, hatched if `kw` has a `hatch` = (; spacing, …).
function plot_styled_box!(p, lo, hi; kw...)
    style = Base.structdiff((; kw...), (; seriestype = nothing, hatch = nothing))
    plot_box!(p, box2((lo, hi)); style...)
    haskey(kw, :hatch) && plot_hatch!(p, lo, hi; kw[:hatch]...)
    return p
end

# Draws obstacle layers (label, 2-D boxes, style), in order.
function plot_walls!(p, walls)
    for (_, boxes, style) in walls, H in boxes
        plot_styled_box!(p, LazySets.low(H), LazySets.high(H); style...)
    end
    return p
end
# The legend entries of obstacle layers.
wall_keys(walls) =
    [(label, (; seriestype = :shape, style...)) for (label, _, style) in walls]

# Draws a key in the data frame of `p`: entries (label, kw) as in KEYS, boxes or segments.
# From the swatch at `at`: rows `row` apart, columns `col` apart.
function data_legend!(
    p,
    entries;
    at,
    row,
    col,
    columns = 1,
    swatch,
    gap,
    fontsize,
    font = (),
)
    rows = cld(length(entries), columns)
    for (i, (label, kw)) in enumerate(entries)
        x, y = at[1] + ((i - 1) ÷ rows) * col, at[2] - ((i - 1) % rows) * row
        lo, hi = (x, y - swatch[2] / 2), (x + swatch[1], y + swatch[2] / 2)
        if get(kw, :seriestype, :path) == :shape
            plot_styled_box!(p, lo, hi; kw...)
        else
            style = Base.structdiff((; kw...), (; seriestype = nothing))
            Plots.plot!(p, [lo[1], hi[1]], [y, y]; label = "", style...)
        end
        Plots.annotate!(
            p,
            hi[1] + gap,
            y,
            Plots.text(label, font..., fontsize, :left, :vcenter),
        )
    end
    return Plots.plot!(p; legend = false)
end

# Saves results/data/<name>.jls: the named tuple `data` (Serialization), what a figure built
# outside the experiment draws.
function save_figure_data(name, data)
    path = joinpath(mkpath(joinpath(RESULTS, "data")), "$name.jls")
    Serialization.serialize(path, data)
    return println("data: ", path)
end

# Draws fig_e2–fig_e4: (x, y) with obstacles, sets, ellipsoids and nominal; (θ, ϕ); a key.
# `walls`: obstacle layers, drawn instead of the holes of X, the first one the obstacles;
# `angles_height`: (θ, ϕ) in pt.
function vehicle_figure(
    problem,
    result,
    t,
    nominal;
    lims,
    walls = nothing,
    angles_height = 81,
    angles_yticks = :auto,
    exact_lims = false,
)
    PULL = -3.5Plots.mm  # negative margin: GR over-reserves label space

    # The (x, y) and (θ, ϕ) panels: obstacles, target, ellipsoids, nominal, x0.
    function draw_panels()
        top = panel(;
            xlabel = POSITION_LABELS[1],
            ylabel = POSITION_LABELS[2],
            aspect_ratio = :equal,
            xlims = lims[1],
            ylims = lims[2],
            bottom_margin = PULL,
        )
        bottom = panel(;
            xlabel = raw"$\theta\;(\mathrm{rad})$",
            ylabel = raw"$\phi\;(\mathrm{rad})$",
            yticks = angles_yticks,
            top_margin = -1.5Plots.mm,
            bottom_margin = PULL,
        )
        walls === nothing || plot_walls!(top, walls)
        plot_task!(top, problem; walls = walls === nothing)
        plot_task!(bottom, problem; dims = [3, 4])
        for (p, dims) in ((top, [1, 2]), (bottom, [3, 4]))
            result === nothing || plot_ellipsoids!(p, result.lmi_data.ellipsoids, t; dims)
            plot_path!(p, nominal; dims)
            plot_initial!(p, problem.initial_set; dims)
        end
        exact_lims && Plots.plot!(top; xlims = lims[1], ylims = lims[2])
        return top, bottom
    end

    # The key: obstacles, x0, target, ellipsoids, nominal, the other obstacle layers.
    entries = Any[KEYS.walls, KEYS.initial, KEYS.target]
    result === nothing || push!(entries, KEYS.chain)
    push!(entries, KEYS.nominal)
    walls === nothing || append!(
        entries,
        [(l, (; seriestype = :shape, st...)) for (l, _, st) in walls[2:end]],
    )

    # The panel heights by fixed point, (x, y) at scale; then the key, its hatches at scale.
    function layout(top, bottom, key)
        fig = Plots.plot(top, bottom, key; layout = Plots.grid(3, 1), size = (COLUMN, 400))
        span(letter) = -(reverse(Plots.axis_limits(fig[1], letter))...)
        ratio = span(:y) / span(:x)
        for _ in 1:5
            Plots.prepare_output(fig)
            areas = Plots.plotarea.((fig[1], fig[2], fig[3]))
            pads =
                sum(Plots.height(Plots.bbox(fig[i])) - Plots.height(areas[i]) for i in 1:3)
            inner = [
                Plots.width(areas[2]) * ratio,
                angles_height * Plots.px,
                KEY_ROW * Plots.px,
            ]
            fig.layout.heights .= inner ./ sum(inner) .* Plots.pct
            Plots.plot!(fig; size = (COLUMN, (pads + sum(inner)) / Plots.px))
        end
        Plots.prepare_output(fig)
        printed = Plots.width(Plots.plotarea(fig[1])) / Plots.pt / span(:x)  # pt per m
        return row_key!(fig, entries; printed)
    end

    top, bottom = draw_panels()
    return layout(top, bottom, key_panel(; top_margin = -1Plots.mm))
end

# E5 ---------------------------------------------------------------------------------------

const E5_NAMES = (:cold_local, :warm_local, :cold_global)  # the three runs
const E5_LABELS = ("CEM cold start", "CEM warm start")
const E5_SEED_STYLE = (; color = :gray45, linestyle = :dash)
# The legend name of a run.
e5_name(name) = E5_LABELS[name == :warm_local ? 2 : 1]
# The noise σ of a run, as text.
e5_sigma(s) =
    "σ = (" *
    join([x < 0.1 ? @sprintf("%.3f", x) : @sprintf("%.2f", x) for x in s.sigma], ", ") *
    ")"
# The legend label of a run: name and σ.
e5_label(s) = e5_name(s.name) * ", " * e5_sigma(s)
# The line style of a run.
e5_style(name) = (;
    color = name == :warm_local ? COLORS.ellipsoid_edge : COLORS.second,
    linestyle = :solid,
)
# An empty E5 panel.
e5_plot(; kw...) = Plots.plot(;
    guidefontsize = 8,
    tickfontsize = 7,
    legendfontsize = 7,
    grid = false,
    framestyle = :box,
    foreground_color_legend = nothing,
    background_color_legend = :white,
    fontfamily = TEX_FONT,
    left_margin = 5Plots.mm,
    kw...,
)
# Draws the (x, y) path of a recorded trajectory.
e5_path!(p, tr; kw...) = Plots.plot!(p, tr.x[1, :], tr.x[2, :]; label = "", kw...)
# The run `name` of the recorded data `d`.
e5_run(d, name) = only(filter(r -> r.summary.name == name, d.results))
# Draws the maze and the initial state.
function e5_geometry!(p, g)
    for (lo, hi) in g.walls
        Plots.plot!(
            p,
            Plots.Shape([lo[1], hi[1], hi[1], lo[1]], [lo[2], lo[2], hi[2], hi[2]]);
            OBSTACLE_STYLE...,
            label = "",
        )
    end
    lo, hi = g.target
    Plots.plot!(
        p,
        Plots.Shape([lo[1], hi[1], hi[1], lo[1]], [lo[2], lo[2], hi[2], hi[2]]);
        TARGET_STYLE...,
        label = "",
    )
    Plots.scatter!(p, [g.initial[1]], [g.initial[2]]; INITIAL_DOT..., label = "")
    return p
end
# A panel with the maze `g`.
function e5_map(g; title = "")
    p = e5_plot(;
        title,
        titlefontsize = 8,
        xlabel = "x (m)",
        ylabel = "y (m)",
        aspect_ratio = :equal,
        xlims = (g.domain[1][1], g.domain[2][1]),
        ylims = (g.domain[1][2], g.domain[2][2]),
        legend = false,
    )
    return e5_geometry!(p, g)
end
const E5_KEY_ROW = 26  # height of the key row (px)
# The key of the E5 figures: the maze, the abstraction seed and the runs (`suffix`: appended
# to a run's label).
e5_key(results; suffix = r -> "") = Any[
    KEYS.walls,
    KEYS.initial,
    KEYS.target,
    ("Initial abstraction", (; seriestype = :path, E5_SEED_STYLE...)),
    [
        (
            e5_label(r.summary) * suffix(r),
            (; seriestype = :path, e5_style(r.summary.name)...),
        ) for r in results
    ]...,
]
# `layout` (a figure `height` px high) over a key row; the key is the last subplot.
function e5_with_key(layout, height)
    heights = [height, E5_KEY_ROW]
    full = Plots.grid(2, 1; heights = heights ./ sum(heights))
    full[1, 1] = layout
    return full, sum(heights)
end
# The E5 figure of `subplots` over the key `entries`, `size` without the key.
function e5_figure(subplots, layout, entries; size, kwargs...)
    full, height = e5_with_key(layout, size[2])
    fig = Plots.plot(
        subplots...,
        key_panel(; top_margin = -7Plots.mm);
        layout = full,
        size = (size[1], height),
        kwargs...,
    )
    return row_key!(fig, entries; key = length(subplots) + 1, guides = 8, ticks = 7)
end

# Draws fig_e5_progress: the retained trajectory at iterations 0, 30, 100, 250 and at the
# end, for the cold CEM with large noise and the guided CEM; the archive cost per iteration.
function e5_progress(d)
    results = [e5_run(d, :cold_global), e5_run(d, :warm_local)]
    panels = []
    for (row, r) in enumerate(results), requested in (0, 30, 100, 250, :final)
        it =
            requested === :final ? r.summary.iterations :
            min(requested, r.summary.iterations)
        snap = only(filter(s -> s.it == it, r.snapshots))
        heading =
            requested === :final ? "Final: $it" :
            it < requested ? "Stopped: $it" : row == 1 ? string(it) : " "
        p = e5_map(d.geometry; title = heading)
        Plots.plot!(
            p;
            xticks = false,
            yticks = false,
            xlabel = "",
            ylabel = requested == 0 ? e5_name(r.summary.name) : "",
            left_margin = requested == 0 ? 5Plots.mm : 1Plots.mm,
            right_margin = 0Plots.mm,
            top_margin = row == 1 ? 2Plots.mm : 1Plots.mm,
            bottom_margin = 1Plots.mm,
        )
        row == 2 && e5_path!(p, r.initial; E5_SEED_STYLE..., linewidth = 0.6)
        style = e5_style(r.summary.name)
        e5_path!(
            p,
            snap.retained;
            color = style.color,
            linestyle = snap.admissible ? style.linestyle : :dot,
            linewidth = 1.1,
        )
        Plots.scatter!(
            p,
            [snap.retained.x[1, end]],
            [snap.retained.x[2, end]];
            color = style.color,
            markershape = snap.admissible ? :circle : :xcross,
            markersize = 3,
            markerstrokewidth = 0.7,
            label = "",
        )
        push!(panels, p)
    end
    convergence = e5_plot(;
        xlabel = "Iteration",
        ylabel = "Trajectory cost",
        legend = false,
        title = "Convergence",
        titlefontsize = 10,
        right_margin = 5Plots.mm,
    )
    values = Float64[]
    for r in results
        label = e5_label(r.summary)
        h = r.history
        s = r.summary
        style = e5_style(s.name)
        costs = getproperty.(h, :admissible_objective_cost)
        append!(values, filter(isfinite, costs))
        Plots.plot!(
            convergence,
            getproperty.(h, :it),
            costs;
            style...,
            linewidth = 1.5,
            label,
        )
        if isfinite(last(costs))
            Plots.scatter!(
                convergence,
                [s.iterations],
                [last(costs)];
                color = style.color,
                markersize = 4,
                label = "",
            )
        end
    end
    if !isempty(values)
        Plots.ylims!(convergence, (max(0, minimum(values) - 4), maximum(values) + 4))
    end
    layout = Plots.grid(1, 2; widths = [0.6, 0.4])
    layout[1, 1] = Plots.grid(2, 5)
    # a run without an admissible trajectory: said in its key entry
    infeasible(r) =
        isfinite(last(getproperty.(r.history, :admissible_objective_cost))) ? "" :
        ": no feasible trajectory found"
    return save_figure(
        e5_figure(
            [panels; convergence],
            layout,
            e5_key(results; suffix = infeasible);
            size = (1100, 510),
            plot_title = "Trajectory optimization",
            plot_titlefontsize = 11,
        ),
        "fig_e5_progress",
    )
end

# Draws fig_e5_quality: the final trajectories, their inputs and clearance over time.
function e5_quality(d)
    results = [e5_run(d, :cold_global), e5_run(d, :warm_local)]
    spatial = e5_map(d.geometry; title = "Trajectories")
    Plots.plot!(
        spatial;
        titlefontsize = 10,
        left_margin = 3Plots.mm,
        right_margin = 2Plots.mm,
    )
    lo, hi = d.geometry.target
    center = (lo + hi) / 2
    profiles = [
        e5_plot(;
            ylabel = y,
            xlabel = i == 3 ? "Time (s)" : "",
            xticks = i == 3 ? :auto : false,
            legend = false,
            linewidth = 1.1,
            left_margin = 3Plots.mm,
            right_margin = 3Plots.mm,
            top_margin = 1Plots.mm,
            bottom_margin = 1Plots.mm,
        ) for
        (i, y) in enumerate(("Velocity (m/s)", "Steering angle (rad)", "Clearance (m)"))
    ]
    # the seed up to the end of its rollout, before zero padding
    shown = Any[(
        d.abstraction.trajectory,
        "Initial abstraction",
        min(d.abstraction.steps, d.H),
        E5_SEED_STYLE.color,
        E5_SEED_STYLE.linestyle,
    )]
    for r in results
        label = e5_label(r.summary)
        k = r.summary.stopping_index === nothing ? d.H : r.summary.stopping_index
        style = e5_style(r.summary.name)
        push!(shown, (r.final, label, k, style.color, style.linestyle))
    end
    duration = maximum(k * d.dt for (_, _, k, _, _) in shown)
    for (tr, label, k, color, linestyle) in shown
        e5_path!(spatial, tr; color, linestyle, linewidth = 1.3)
        Plots.scatter!(
            spatial,
            [tr.x[1, k + 1]],
            [tr.x[2, k + 1]];
            color,
            markersize = 2.5,
            label = "",
        )
        times = (0:k) .* d.dt
        for i in 1:2
            # zero-order hold, last input repeated at the end
            terminal = k < d.H ? tr.u[i, k + 1] : tr.u[i, end]
            Plots.plot!(
                profiles[i],
                times,
                vcat(tr.u[i, 1:k], terminal);
                color,
                linestyle,
                seriestype = :steppost,
                label = i == 1 ? label : "",
                xlims = (0, duration),
            )
        end
        Plots.plot!(
            profiles[3],
            times,
            tr.clearance[1:(k + 1)];
            color,
            linestyle,
            label = "",
            xlims = (0, duration),
        )
    end
    Plots.scatter!(
        spatial,
        [center[1]],
        [center[2]];
        markershape = :plus,
        markersize = 6,
        color = :black,
        markerstrokewidth = 1,
        label = "",
    )
    layout = Plots.grid(1, 2; widths = [0.34, 0.66])
    layout[1, 2] = Plots.grid(3, 1)
    return save_figure(
        e5_figure(
            [spatial; profiles],
            layout,
            e5_key(results);
            size = (1000, 620),
            plot_title = "Trajectory quality",
            plot_titlefontsize = 10,
        ),
        "fig_e5_quality",
    )
end

# E6 ---------------------------------------------------------------------------------------

# Draws fig_e6: (x, y) for (a) the uniform grid, (b) the tube grid, (c) the ellipsoidal
# chain, with closed loops.
# `ellipsoid_loop`: the closed loop of (c), or nothing.
function e6_figure(full, tube, ellipsoids, t, ellipsoid_loop, walls, target, x0)
    CELLS = (; color = :gray90, linecolor = :gray55, lw = 0.2)  # grid cells
    line!(p, states; kwargs...) =
        Plots.plot!(p, first.(states), getindex.(states, 2); kwargs...)

    # One panel per method: its cells or ellipsoids, walls, target, closed loop and title.
    function draw_panels()
        titles = ("(a) uniform grid", "(b) tube grid", "(c) ellipsoidal chain")
        return map(enumerate((full, tube, nothing))) do (j, o)
            p = Plots.plot(;
                xlabel = raw"$x_1\;(\mathrm{m})$",
                ylabel = j == 1 ? raw"$x_2\;(\mathrm{m})$" : "",
                yformatter = j == 1 ? :auto : (_ -> ""),
                xticks = 0:2:4,
                aspect_ratio = :equal,
                legend = false,
                STYLE...,
                left_margin = j == 1 ? 0Plots.mm : -5Plots.mm,
                top_margin = 2Plots.mm,
            )
            if o === nothing
                plot_ellipsoids!(p, ellipsoids, t)
            else
                Plots.plot!(
                    p,
                    SY.get_state_mapping(o.abstract_system);
                    efficient = false,
                    CELLS...,
                )
            end
            for w in walls
                Plots.plot!(p, box2(w); OBSTACLE_STYLE...)
            end
            Plots.plot!(p, box2(target); TARGET_STYLE...)
            if o === nothing
                ellipsoid_loop === nothing ||
                    line!(p, ST.states(ellipsoid_loop); LOOP_STYLE...)
            elseif o.closed_loop !== nothing
                line!(p, ST.states(o.closed_loop); LOOP_STYLE...)
            end
            Plots.scatter!(p, [x0[1]], [x0[2]]; INITIAL_DOT...)
            Plots.plot!(p; xlims = (0, 4), ylims = (0, 10))
            Plots.annotate!(
                p,
                2.0,
                10.45,
                Plots.text(titles[j], 6, :center, :black; family = TEX_FONT),
            )
            return p
        end
    end

    # The key: cells, obstacles, x0, target, closed loop, ellipsoids.
    entries = [
        ("grid cells", (; seriestype = :shape, CELLS...)),
        KEYS.walls,
        KEYS.initial,
        KEYS.target,
        ("closed loop", (; seriestype = :path, LOOP_STYLE...)),
        KEYS.chain,
    ]
    heights = [243, KEY_ROW]  # px
    layout = Plots.grid(2, 1; heights = heights ./ sum(heights))
    layout[1, 1] = Plots.grid(1, 3)
    fig = Plots.plot(
        draw_panels()...,
        key_panel(; top_margin = -9.5Plots.mm);
        layout,
        size = (COLUMN, sum(heights)),
        grid = false,
        right_margin = 2Plots.mm,
    )
    return save_figure(row_key!(fig, entries), "fig_e6")
end

# E7 ---------------------------------------------------------------------------------------

# Draws fig_e7: the chains A, B, C and their nominals, the walls, the targets, x_I and X_D
# (dashed). `chains`: (name, ellipsoids, nominal) for A, B, C; `x0`: the initial state x_I.
function e7_figure(chains, walls, x0, X_D, targets, t)
    ink = (; A = "#F06292", B = COLORS.ellipsoid, C = "#FDD835")
    dark = (; A = "#880E4F", B = COLORS.ellipsoid_edge, C = "#8D6E00")
    LINE = 1.0  # width of the nominals
    # the ellipsoids of a chain; the nominal of a chain
    chain(name) = (;
        fillcolor = ink[name],
        fillalpha = ALPHA.ellipsoid,
        linecolor = dark[name],
        lw = 0.3,
    )
    nominal(name) = (; color = dark[name], lw = LINE)
    DECISION = (; color = :black, ls = :dash, lw = 0.8)  # X_D
    XMAX, YMAX = 12.2, 6  # the map: [0, XMAX] × [0, YMAX] (m)
    RIGHT = 1.5Plots.mm  # right margin of the map and the key
    PAD = 30  # height of the map's margins and labels (px)
    # Boundary of a 2-D ellipsoid (centre c, shape Q).
    function outline(c, Q; n = 90)
        L = LA.cholesky(LA.Symmetric(Matrix(Q))).L
        pts = [c .+ L * [cos(s), sin(s)] for s in range(0, 2pi; length = n)]
        return first.(pts), last.(pts)
    end
    rect(x0, y0, x1, y1) = ([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0])
    rect(H) = rect(
        LazySets.low(H, 1),
        LazySets.low(H, 2),
        LazySets.high(H, 1),
        LazySets.high(H, 2),
    )

    # The map: walls, targets, the ellipsoids, then the nominals and x_I on top, and X_D.
    function draw_map()
        pa = Plots.plot(;
            xlabel = raw"$x_1\;(\mathrm{m})$",
            ylabel = raw"$x_2\;(\mathrm{m})$",
            legend = false,
            STYLE...,
            top_margin = 0.5Plots.mm,
            right_margin = RIGHT,
            bottom_margin = -1.5Plots.mm,
        )
        for w in walls
            Plots.plot!(pa, rect(w)...; seriestype = :shape, OBSTACLE_STYLE...)
        end
        for T in targets
            Plots.plot!(pa, rect(T)...; seriestype = :shape, TARGET_STYLE...)
        end
        for (name, ellipsoids, _) in chains, E in ellipsoids
            S = ST.denormalize_ellipsoid(E, t)
            Plots.plot!(
                pa,
                outline(LazySets.center(S)[1:2], LazySets.shape_matrix(S)[1:2, 1:2])...;
                seriestype = :shape,
                chain(Symbol(name))...,
            )
        end
        for (name, _, path) in chains
            xs = collect(ST.states(path))
            Plots.plot!(pa, first.(xs), getindex.(xs, 2); nominal(Symbol(name))...)
        end
        Plots.scatter!(pa, [x0[1]], [x0[2]]; INITIAL_DOT...)
        Plots.plot!(pa, rect(X_D)...; DECISION...)
        # framed on X, after the series
        Plots.plot!(
            pa;
            xlims = (0, XMAX),
            ylims = (0, YMAX),
            xticks = 0:2:12,
            yticks = 0:2:YMAX,
            widen = false,
        )
        return pa
    end

    # The key: obstacles, x_I, targets, X_D, ellipsoids (dropped if the row needs it), chains.
    entries = Any[
        KEYS.walls,
        KEYS.initial,
        (raw"targets $X_{T_1}, X_{T_2}$", KEYS.target[2]),
        (raw"decision region $X_D$", (; seriestype = :frame, DECISION...)),
        (
            "ellipsoids",
            (;
                seriestype = :ellipse,
                fillcolor = :gray60,
                fillalpha = ALPHA.ellipsoid,
                linecolor = :gray25,
                lw = 0.3,
            ),
        ),
        [
            (
                "chain \$$name\$",
                (;
                    seriestype = :ellipse,
                    chain(Symbol(name))...,
                    through = nominal(Symbol(name)),
                ),
            ) for (name, _, _) in chains
        ]...,
    ]

    # The map over the key, the map at scale.
    heights = [round(Int, 290 * YMAX / XMAX) + PAD, KEY_ROW]  # px
    fig = Plots.plot(
        draw_map(),
        key_panel(; top_margin = -4.5Plots.mm, right_margin = RIGHT);
        layout = Plots.grid(2, 1; heights = heights ./ sum(heights)),
        size = (COLUMN, sum(heights)),
        grid = false,
    )
    return save_figure(row_key!(fig, entries; optional = ("ellipsoids",)), "fig_e7")
end

# Animations -------------------------------------------------------------------------------

# Makes the MP4 at `path` play inline in web viewers and writes a GIF preview of the same
# name next to it, with the ffmpeg that Plots bundles: moves the moov atom before the media
# data (stream copy, no re-encode), then draws the GIF, 700 px wide at 12 fps, with a palette
# computed from the video.
function web_ready(path)
    ffmpeg(args) = Plots.FFMPEG.exe(`-y -loglevel error $args`)
    remuxed = tempname(dirname(path))  # ffmpeg cannot write over its input
    ffmpeg(`-i $path -c copy -movflags +faststart -f mp4 $remuxed`)
    mv(remuxed, path; force = true)
    palette = "fps=12,scale=700:-1:flags=lanczos,split[a][b];[a]palettegen[p];[b][p]paletteuse"
    ffmpeg(`-i $path -vf $palette $(first(splitext(path))).gif`)
    return path
end

# Saves the dashboard of `traj` as results/animations/<name>, each frame drawn by `draw`.
function animation(draw, traj, name; kwargs...)
    ANIMATIONS || return
    path = Dionysos.animate_trajectory_dashboard(
        draw,
        traj;
        filename = joinpath(mkpath(joinpath(RESULTS, "animations")), name),
        kwargs...,
    )
    return println("animation: ", web_ready(path))
end

# Frame drawer of the vehicle animations: `walls` and their key, x0, the target, the rig.
# `data_legend`: keywords of data_legend!; `caption`: (x, y, text).
vehicle_frame(rig, problem; walls = nothing, data_legend = nothing, caption = nothing) =
    (fig, x, u) -> begin
        if walls !== nothing
            plot_walls!(fig, walls)
            data_legend!(fig, wall_keys(walls); data_legend...)
        end
        plot_initial!(fig, problem.initial_set)
        plot_box!(fig, problem.target_set; color = COLORS.target, alpha = 0.4)
        caption === nothing || Plots.annotate!(
            fig,
            caption[1],
            caption[2],
            Plots.text(caption[3], 9, :left),
        )
        rig(fig, x, u)
    end

# A frame of e5.mp4: the three mazes side by side at iteration `iteration`.
# `preview` > 0: a preview stage (1: planar cells, 2: + visited cells, 3: + seed).
function e5_animation_frame(
    d,
    results,
    iteration;
    preview = 0,
    preview_fraction = 0.0,
    pause = false,
)
    PAD = 0.15  # horizontal margin around the mazes (m)
    TEXT, SMALL = 13, 11  # font sizes of the labels
    COST_DROP = 1.2  # third label line, below the maze (m)
    g = d.geometry
    lo, hi = g.domain
    width = hi[1] - lo[1]
    gap = 0.35
    offsets = (0.0, width + gap, 2(width + gap))
    p = e5_plot(;
        size = (1200, 1260),
        xlims = (lo[1] - PAD, hi[1] + last(offsets) + PAD),
        ylims = (lo[2] - 1.9, hi[2] + 1.3),
        aspect_ratio = :equal,
        axis = false,
        ticks = false,
        framestyle = :none,
        legend = false,
        margin = 0Plots.mm,
        left_margin = 0Plots.mm,
    )

    # The header: a bracket over the first two runs, which share their hyperparameters.
    function draw_header()
        left, right = lo[1] + PAD, hi[1] + offsets[2] - PAD
        Plots.plot!(
            p,
            [left, left, right, right],
            hi[2] .+ [0.78, 0.93, 0.93, 0.78];
            color = :gray40,
            linewidth = 0.6,
            label = "",
        )
        return Plots.annotate!(
            p,
            (left + right) / 2,
            hi[2] + 1.12,
            Plots.text("Same hyperparameters", TEXT, TEX_FONT, :black),
        )
    end

    # The state of the run `r` at this frame, drawn at `offset`.
    function run_state(r, offset)
        s = r.summary
        warm = s.name == :warm_local
        it = min(iteration, last(r.history).it)
        h = only(filter(h -> h.it == it, r.history))
        elapsed =
            preview > 0 ? (warm ? preview_fraction * d.abstraction_seconds : 0.0) :
            h.total_seconds - s.initialization_seconds +
            (warm ? d.abstraction_seconds : 0.0)
        return (;
            r,
            s,
            offset,
            warm,
            it,
            h,
            cx = (lo[1] + hi[1]) / 2 + offset,
            admissible = isfinite(h.admissible_objective_cost),
            elapsed,
            ready = preview == 0,
        )
    end

    # The timer and labels: name and σ above the maze; time, iteration and cost below.
    function draw_labels(m)
        Plots.annotate!(
            p,
            m.cx,
            hi[2] + 0.55,
            Plots.text(e5_name(m.s.name), 15, TEX_FONT, :black),
        )
        Plots.annotate!(
            p,
            m.cx,
            hi[2] + 0.20,
            Plots.text(e5_sigma(m.s), SMALL, TEX_FONT, :black),
        )
        Plots.annotate!(
            p,
            m.cx,
            lo[2] - 0.38,
            Plots.text(@sprintf("%.2f s", m.elapsed), 23, TEX_FONT, :black),
        )
        Plots.annotate!(
            p,
            m.cx,
            lo[2] - 0.83,
            Plots.text(
                m.ready ? "Iteration $(m.it)" : m.warm ? "Building the abstraction" : "",
                TEXT,
                TEX_FONT,
                :gray30,
            ),
        )
        m.ready || return
        cost = m.admissible ? @sprintf("%.2f", m.h.admissible_objective_cost) : "–"
        Plots.annotate!(
            p,
            m.cx,
            lo[2] - COST_DROP,
            Plots.text("Trajectory cost: $cost", TEXT, TEX_FONT, :gray30),
        )
        if iteration >= maximum(last(r.history).it for r in results) && !m.admissible
            Plots.annotate!(
                p,
                m.cx,
                lo[2] - 1.57,
                Plots.text("No feasible trajectory found", SMALL, TEX_FONT, :gray30),
            )
        end
    end

    # The panel frame: abstraction cells (preview only), walls, target, border.
    function draw_frame(m)
        offset = m.offset
        if m.warm && preview > 0
            function draw_cells(cells, color)
                xx, yy = Float64[], Float64[]
                h = d.HX / 2
                for c in cells
                    append!(xx, c[1] .+ offset .+ [-h, h, h, -h, -h, NaN])
                    append!(yy, c[2] .+ [-h, -h, h, h, -h, NaN])
                end
                return Plots.plot!(
                    p,
                    xx,
                    yy;
                    seriestype = :shape,
                    color,
                    linecolor = :gray55,
                    lw = 0.35,
                    label = "",
                )
            end
            draw_cells(d.abstraction.planar_cells, :gray90)
            preview >= 2 && draw_cells(eachcol(d.abstraction.cells), :gray75)
            Plots.annotate!(
                p,
                m.cx,
                lo[2] - COST_DROP,
                Plots.text(
                    @sprintf("hx = %.2f     hu = %.2f", d.HX, d.HU),
                    SMALL,
                    TEX_FONT,
                    :gray40,
                ),
            )
        end
        for (a, b) in g.walls
            Plots.plot!(
                p,
                Plots.Shape(offset .+ [a[1], b[1], b[1], a[1]], [a[2], a[2], b[2], b[2]]);
                OBSTACLE_STYLE...,
                label = "",
            )
        end
        a, b = g.target
        Plots.plot!(
            p,
            Plots.Shape(offset .+ [a[1], b[1], b[1], a[1]], [a[2], a[2], b[2], b[2]]);
            TARGET_STYLE...,
            label = "",
        )
        return Plots.plot!(
            p,
            offset .+ [lo[1], hi[1], hi[1], lo[1], lo[1]],
            [lo[2], lo[2], hi[2], hi[2], lo[2]];
            color = :black,
            linewidth = 0.6,
            label = "",
        )
    end

    # The samples of the last recorded population, elites on top, each clipped to its maze.
    function draw_samples(m)
        (m.ready && !pause) || return
        k = findlast(f -> f.it <= m.it, m.r.frames)
        k === nothing && return
        style = e5_style(m.s.name)
        for sample in sort(m.r.frames[k].population; by = s -> s.elite)
            inside =
                (lo[1] .<= sample.x[1, :]) .& (sample.x[1, :] .<= hi[1]) .&
                (lo[2] .<= sample.x[2, :]) .& (sample.x[2, :] .<= hi[2])
            Plots.plot!(
                p,
                ifelse.(inside, sample.x[1, :] .+ m.offset, NaN),
                sample.x[2, :];
                color = sample.colliding ? :firebrick :
                        sample.elite ? style.color : :gray50,
                alpha = sample.elite ? 0.5 : 0.1,
                linestyle = style.linestyle,
                linewidth = sample.elite ? 0.8 : 0.25,
                label = "",
            )
        end
    end

    # The trajectory: seed (warm run), retained one (dotted, crossed if inadmissible), x0.
    function draw_trajectory(m)
        offset = m.offset
        if m.warm && m.ready
            Plots.plot!(
                p,
                m.r.initial.x[1, :] .+ offset,
                m.r.initial.x[2, :];
                E5_SEED_STYLE...,
                linewidth = 0.6,
                label = "",
            )
        end
        tr =
            preview > 0 ? (m.warm && preview == 3 ? d.abstraction.trajectory : nothing) :
            only(filter(t -> t.it == m.it, m.r.timeline)).retained
        if tr !== nothing
            style = preview > 0 ? E5_SEED_STYLE : e5_style(m.s.name)
            Plots.plot!(
                p,
                tr.x[1, :] .+ offset,
                tr.x[2, :];
                style...,
                linestyle = m.ready && !m.admissible ? :dot : style.linestyle,
                linewidth = 2.1,
                label = "",
            )
        end
        if m.ready && !m.admissible
            Plots.scatter!(
                p,
                [tr.x[1, end] + offset],
                [tr.x[2, end]];
                color = e5_style(m.s.name).color,
                markershape = :xcross,
                markersize = 4,
                markerstrokewidth = 0.7,
                label = "",
            )
        end
        return Plots.scatter!(
            p,
            [g.initial[1] + offset],
            [g.initial[2]];
            INITIAL_DOT...,
            label = "",
        )
    end

    draw_header()
    for (r, offset) in zip(results, offsets)
        m = run_state(r, offset)
        draw_labels(m)
        draw_frame(m)
        draw_samples(m)
        draw_trajectory(m)
    end
    return p
end

# Saves results/animations/e5.mp4: a 7-s preview, a frame per iteration, a 3-s final pause.
function e5_animation(d)
    ANIMATIONS || return
    results = [e5_run(d, name) for name in E5_NAMES]
    anim = Plots.Animation()
    fps = 10
    for frame in 1:70
        stage = frame <= 23 ? 1 : frame <= 46 ? 2 : 3
        fig = e5_animation_frame(
            d,
            results,
            0;
            preview = stage,
            preview_fraction = (frame - 1) / 69,
        )
        Plots.frame(anim, fig)
    end
    last_iteration = maximum(last(r.history).it for r in results)
    for iteration in 0:last_iteration
        Plots.frame(anim, e5_animation_frame(d, results, iteration))
    end
    final = e5_animation_frame(d, results, last_iteration; pause = true)
    for _ in 1:30
        Plots.frame(anim, final)
    end
    path = joinpath(mkpath(joinpath(RESULTS, "animations")), "e5.mp4")
    Plots.mp4(anim, path; fps)
    return println("animation: ", web_ready(path))
end

# Saves results/animations/e7_<label>.mp4: a composed run in the maze, both targets shown.
function e7_animation(traj, label, walls, targets, Δt)
    rig = PathPlanning.system_plot!(; xlims = (-0.1, 12.3), ylims = (-0.1, 6.1))
    frame =
        (fig, x, u) -> begin
            for W in walls
                plot_box!(fig, W; color = COLORS.wall, alpha = 0.8)
            end
            for T in targets
                Plots.plot!(fig, box2(T); color = COLORS.target, alpha = 0.4)
            end
            rig(fig, x, u)
        end
    return animation(
        frame,
        traj,
        "e7_$label.mp4";
        xdims = (1, 2),
        udims = (1, 2),
        Δt,
        fps = 12,
        title = "Branching: $label",
    )
end
