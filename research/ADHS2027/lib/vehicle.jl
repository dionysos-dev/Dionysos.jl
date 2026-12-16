# Rig of the articulated vehicle: polygons, signed distance to boxes, drawing.

# The rig at the state x, as named polygons (vertex lists): bodies, six wheels, hitch link.
function footprint(x, p, dp = AV.DrawParams(p))
    P_rear, P_front, H, P_tr, θ1, θ2 = AV.vehicle_keypoints(p, x, dp)
    e(θ) = SVector(cos(θ), sin(θ))
    n(θ) = SVector(-sin(θ), cos(θ))
    rect(c, θ, L, W) = [
        c + a * L / 2 * e(θ) + b * W / 2 * n(θ) for
        (a, b) in ((1, 1), (1, -1), (-1, -1), (-1, 1))
    ]
    wheel(c, θ) = rect(c, θ, dp.wheel_length, dp.wheel_width)
    parts = [
        "tractor body" => rect(
            P_rear + dp.tractor_length / 2 * e(θ1),
            θ1,
            dp.tractor_length,
            dp.tractor_width,
        ),
        "trailer body" => rect(
            P_tr + dp.trailer_length / 2 * e(θ2),
            θ2,
            dp.trailer_length,
            dp.trailer_width,
        ),
        "hitch link" => [P_rear, H],
    ]
    for s in (-1, 1)
        push!(
            parts,
            "tractor rear wheel" => wheel(P_rear + s * dp.axle_halfwidth * n(θ1), θ1),
        )
        push!(
            parts,
            "tractor front wheel" => wheel(P_front + s * dp.axle_halfwidth * n(θ1), θ1),
        )
        push!(parts, "trailer wheel" => wheel(P_tr + s * dp.axle_halfwidth * n(θ2), θ2))
    end
    return parts
end

# Frame drawer of the rig: polygons and axles (keywords of AV.system_plot!).
function rig_plot!(; params, obstacles2d = nothing, xlims, ylims)
    dp = AV.DrawParams(params)
    shape(P) = Plots.Shape(first.(P), last.(P))
    n(θ) = SVector(-sin(θ), cos(θ))
    outline = (; linecolor = COLORS.rig, linewidth = 1, label = false)
    line = (; color = COLORS.rig, linewidth = 1.5, label = false)
    return function (fig, x, u)
        obstacles2d === nothing || AV.plot_xy_obstacles!(fig, obstacles2d)
        parts = footprint(x, params, dp)
        part(name) = only(P for (k, P) in parts if k == name)
        Plots.plot!(
            fig,
            shape(part("tractor body"));
            fillcolor = COLORS.tractor,
            outline...,
        )
        Plots.plot!(
            fig,
            shape(part("trailer body"));
            fillcolor = COLORS.trailer,
            outline...,
        )
        P_rear, P_front, _, P_tr, θ1, θ2 = AV.vehicle_keypoints(params, x, dp)
        for (c, θ) in ((P_rear, θ1), (P_front, θ1), (P_tr, θ2))
            a, b = c - dp.axle_halfwidth * n(θ), c + dp.axle_halfwidth * n(θ)
            Plots.plot!(fig, [a[1], b[1]], [a[2], b[2]]; line...)
        end
        hitch = part("hitch link")
        Plots.plot!(fig, first.(hitch), last.(hitch); line...)
        for (name, P) in parts
            endswith(name, "wheel") &&
                Plots.plot!(fig, shape(P); fillcolor = COLORS.rig, outline...)
        end
        Plots.xlims!(fig, xlims...)
        Plots.ylims!(fig, ylims...)
        return fig
    end
end

# Signed distance between a convex polygon (or segment) P and a 2-D box B: the gap, or minus
# the penetration depth (separating axes) when they overlap.
function signed_distance(P, B)
    lo, hi = LazySets.low(B), LazySets.high(B)
    Q = [
        SVector(lo[1], lo[2]),
        SVector(hi[1], lo[2]),
        SVector(hi[1], hi[2]),
        SVector(lo[1], hi[2]),
    ]
    sides(V) =
        [(V[i], V[mod1(i + 1, length(V))]) for i in 1:(length(V) == 2 ? 1 : length(V))]
    function to_segment(q, (a, b))
        d = b - a
        return LA.norm(q - (a + clamp(LA.dot(q - a, d) / LA.dot(d, d), 0.0, 1.0) * d))
    end
    normals = [SVector(-(b - a)[2], (b - a)[1]) / LA.norm(b - a) for (a, b) in sides(P)]
    depth = Inf
    for a in [[SVector(1.0, 0.0), SVector(0.0, 1.0)]; normals]
        pa, qa = [LA.dot(a, v) for v in P], [LA.dot(a, v) for v in Q]
        overlap = min(maximum(pa), maximum(qa)) - max(minimum(pa), minimum(qa))
        overlap <= 0 && return min(
            minimum(to_segment(q, s) for q in Q for s in sides(P)),
            minimum(to_segment(v, s) for v in P for s in sides(Q)),
        )
        depth = min(depth, overlap)
    end
    return -depth
end

# Smallest signed distance between the rig and the 2-D boxes `obstacles` along xs: (; d, k,
# obstacle, part), d in m, k the state index.
function rig_clearance(xs, obstacles, p)
    dp = AV.DrawParams(p)
    best = (; d = Inf, k = 0, obstacle = 0, part = "")
    for (k, x) in enumerate(xs), (part, P) in footprint(x, p, dp)
        for (i, B) in enumerate(obstacles)
            d = signed_distance(P, B)
            d < best.d && (best = (; d, k, obstacle = i, part))
        end
    end
    return best
end

# The states from x0 under `us`, each input held for `substeps` steps of the map `fine`.
function dense_states(fine, x0, us; substeps = 10)
    xs = [x0]
    for u in us, _ in 1:substeps
        push!(xs, fine(xs[end], u))
    end
    return xs
end

# Rig clearance along the nominal and along the closed loop of the chain from x0, sampled
# every Δt/10 (RK4, one substep); two results of rig_clearance.
function rig_clearances(problem, Δt, x0, nominal, controller, t, obstacles, params)
    fine = MS.mapping(PR.discretize_problem(problem, Δt / 10; num_substeps = 1).system)
    plant = PR.discretize_problem(problem, Δt; num_substeps = 10).system
    loop = chain_closed_loop(plant, controller, x0, t)
    clearance(us) = rig_clearance(dense_states(fine, x0, us), obstacles, params)
    return (;
        nominal = clearance(ST.inputs(nominal)),
        closed_loop = clearance(ST.inputs(loop)),
    )
end

# Prints the two results of rig_clearances to the bay walls `walls` (lower, upper), in mm,
# with the part of the rig and the wall.
function print_wall_clearances(name, gaps, walls, X_T)
    wall(i) =
        LazySets.high(walls[i], 2) <= LazySets.low(X_T, 2) ? "lower wall" : "upper wall"
    mm(c) = "$(round(1000c.d; digits = 1)) mm ($(c.part), $(wall(c.obstacle)))"
    return println(
        "$name: rig clearance to the walls: nominal $(mm(gaps.nominal)), ",
        "closed loop from x0 $(mm(gaps.closed_loop))",
    )
end
