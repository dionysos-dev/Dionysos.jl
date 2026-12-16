# Maze planner: collision test, geodesic distance field, objective J0, abstraction seed, CEM
# with an admissible archive.

# Planar geometry --------------------------------------------------------------------------

const PBox = Tuple{SVector{2, Float64}, SVector{2, Float64}}

# The (x, y) projection of the box T, as (lo, hi).
planar_box(T) = (
    SVector(LazySets.low(T, 1), LazySets.low(T, 2)),
    SVector(LazySets.high(T, 1), LazySets.high(T, 2)),
)

# The closed segment [a, b] meets the closed box [lo, hi] (Liang–Barsky).
function segment_meets_box(a, b, lo, hi)
    t0, t1 = 0.0, 1.0
    for i in 1:2
        d = b[i] - a[i]
        if iszero(d)
            lo[i] <= a[i] <= hi[i] || return false
        else
            enter, leave = minmax((lo[i] - a[i]) / d, (hi[i] - a[i]) / d)
            t0, t1 = max(t0, enter), min(t1, leave)
            t0 <= t1 || return false
        end
    end
    return true
end

# True if p is in the closed box [lo, hi].
in_box2(p, lo, hi) = lo[1] <= p[1] <= hi[1] && lo[2] <= p[2] <= hi[2]

# Squared distance from p to the box [lo, hi] (zero inside).
box_distance2(p, lo, hi) =
    max(lo[1] - p[1], 0.0, p[1] - hi[1])^2 + max(lo[2] - p[2], 0.0, p[2] - hi[2])^2

# Sagitta of a constant-input arc of one step: v = umax[1], δ = umax[2].
sagitta(umax, Δt) = tan(umax[2]) * sqrt(4 + tan(umax[2])^2) * umax[1]^2 * Δt^2 / 16

# The planning environment from X (a box minus walls): planar domain, walls, θ bounds, and
# the walls and domain sides inflated by `collision_margin` for the collision test.
function maze_env(problem, x0, umax; Δt, collision_margin = 0.015)
    # chords suffice: the margin bounds the sagitta of a constant-input arc
    sagitta(umax, Δt) <= collision_margin || error(
        "the collision margin $collision_margin m is below the sagitta $(sagitta(umax, Δt)) m",
    )
    X = problem.system.X
    box = UT.minus_included(X)
    domain = (
        SVector(LazySets.low(box, 1), LazySets.low(box, 2)),
        SVector(LazySets.high(box, 1), LazySets.high(box, 2)),
    )
    walls = [
        (
            SVector(LazySets.low(w, 1), LazySets.low(w, 2)),
            SVector(LazySets.high(w, 1), LazySets.high(w, 2)),
        ) for w in holes(X)
    ]
    lo, hi = domain
    boxes = PBox[(w[1] .- collision_margin, w[2] .+ collision_margin) for w in walls]
    for (a, b) in (
        (SVector(lo[1], lo[2]), SVector(lo[1], hi[2])),
        (SVector(hi[1], lo[2]), SVector(hi[1], hi[2])),
        (SVector(lo[1], lo[2]), SVector(hi[1], lo[2])),
        (SVector(lo[1], hi[2]), SVector(hi[1], hi[2])),
    )
        push!(boxes, (a .- collision_margin, b .+ collision_margin))
    end
    return (;
        problem,
        F = MS.mapping(problem.system),
        x0,
        domain,
        walls,
        boxes,
        umax,
        theta_bounds = (LazySets.low(box, 3), LazySets.high(box, 3)),
    )
end

# The step a → b leaves the domain or the θ bounds, or its chord meets an inflated box.
function collides(env, a, b)
    lo, hi = env.domain
    (lo[1] <= b[1] <= hi[1] && lo[2] <= b[2] <= hi[2]) || return true
    env.theta_bounds[1] <= b[3] <= env.theta_bounds[2] || return true
    for (blo, bhi) in env.boxes
        segment_meets_box(a, b, blo, bhi) && return true
    end
    return false
end

# Distance from x to the nearest wall or domain side.
function clearance(env, x)
    lo, hi = env.domain
    d = min(x[1] - lo[1], hi[1] - x[1], x[2] - lo[2], hi[2] - x[2])
    for (wlo, whi) in env.walls
        d = min(d, sqrt(box_distance2(x, wlo, whi)))
    end
    return max(0.0, d)
end

# The rollout of the inputs `us` from x0.
simulate(env, us; x0 = env.x0) =
    first(AB.rollout_trajectory(env.F, x0, us, identity, nothing, false))

# The planar centre (low + high) / 2 of a box.
planar_center(T) = ((LazySets.low(T) + LazySets.high(T)) / 2)[1:2]

# Geodesic distance field ------------------------------------------------------------------

struct DistanceField
    h::Float64
    nx::Int
    ny::Int
    V::Matrix{Float64}         # Inf at blocked and unreachable nodes
    clear::BitMatrix           # cell free of obstacles, with four finite corners
    vmax::Float64              # value at invalid positions
    boxes::Vector{PBox}
    domain::PBox
    target::PBox
end

# The node (i, j) of the field.
node(F::DistanceField, i, j) = SVector((i - 1) * F.h, (j - 1) * F.h) .+ F.domain[1]

# Geodesic distance to the planar target on a grid of step h: Dijkstra over visible
# 8-neighbours, Euclidean edges, no corner cutting.
function build_field(boxes, domain, target; h = 0.05)
    lo, hi = domain
    nx = round(Int, (hi[1] - lo[1]) / h) + 1
    ny = round(Int, (hi[2] - lo[2]) / h) + 1
    grid_point(i, j) = SVector((i - 1) * h, (j - 1) * h) .+ lo
    free = falses(nx, ny)
    for j in 1:ny, i in 1:nx
        p = grid_point(i, j)
        free[i, j] = !any(b -> in_box2(p, b[1], b[2]), boxes)
    end
    segfree(a, b) = !any(bx -> segment_meets_box(a, b, bx[1], bx[2]), boxes)
    V = fill(Inf, nx, ny)
    heap = DataStructures.BinaryMinHeap{Tuple{Float64, Int, Int}}()
    for j in 1:ny, i in 1:nx
        if free[i, j] && in_box2(grid_point(i, j), target...)
            V[i, j] = 0.0
            push!(heap, (0.0, i, j))
        end
    end
    while !isempty(heap)
        d, i, j = pop!(heap)
        d > V[i, j] && continue
        for di in -1:1, dj in -1:1
            (di == 0 && dj == 0) && continue
            i2, j2 = i + di, j + dj
            (1 <= i2 <= nx && 1 <= j2 <= ny && free[i2, j2]) || continue
            if di != 0 && dj != 0
                (free[i + di, j] && free[i, j + dj]) || continue
            end
            segfree(grid_point(i, j), grid_point(i2, j2)) || continue
            nd = d + (di != 0 && dj != 0 ? sqrt(2.0) * h : h)
            if nd < V[i2, j2]
                V[i2, j2] = nd
                push!(heap, (nd, i2, j2))
            end
        end
    end
    clear = falses(nx - 1, ny - 1)
    for j in 1:(ny - 1), i in 1:(nx - 1)
        corners_ok = all(isfinite, (V[i, j], V[i + 1, j], V[i, j + 1], V[i + 1, j + 1]))
        clo, chi = grid_point(i, j), grid_point(i + 1, j + 1)
        overlap = any(
            b ->
                b[1][1] <= chi[1] &&
                clo[1] <= b[2][1] &&
                b[1][2] <= chi[2] &&
                clo[2] <= b[2][2],
            boxes,
        )
        clear[i, j] = corners_ok && !overlap
    end
    vmax = maximum(v for v in V if isfinite(v))
    return DistanceField(h, nx, ny, V, clear, vmax, boxes, domain, target)
end

# True if p is inside the domain and outside every inflated box.
valid_position(F::DistanceField, p) =
    in_box2(p, F.domain[1], F.domain[2]) && !any(b -> in_box2(p, b[1], b[2]), F.boxes)

# Geodesic distance at p: bilinear in clear cells, else via the best visible node nearby.
function geodesic(F::DistanceField, p)
    q = SVector(p[1], p[2])
    in_box2(q, F.target...) && return 0.0
    valid_position(F, q) || return F.vmax
    rel = (q .- F.domain[1]) ./ F.h
    i = clamp(floor(Int, rel[1]) + 1, 1, F.nx - 1)
    j = clamp(floor(Int, rel[2]) + 1, 1, F.ny - 1)
    if F.clear[i, j]
        tx, ty = rel[1] - (i - 1), rel[2] - (j - 1)
        V = F.V
        return (1 - tx) * (1 - ty) * V[i, j] +
               tx * (1 - ty) * V[i + 1, j] +
               (1 - tx) * ty * V[i, j + 1] +
               tx * ty * V[i + 1, j + 1]
    end
    best = Inf
    for i2 in max(1, i - 1):min(F.nx, i + 2), j2 in max(1, j - 1):min(F.ny, j + 2)
        v = F.V[i2, j2]
        isfinite(v) || continue
        n = node(F, i2, j2)
        cand = v + sqrt(sum(abs2, q - n))
        cand < best || continue
        any(b -> segment_meets_box(q, n, b[1], b[2]), F.boxes) && continue
        best = cand
    end
    return isfinite(best) ? best : F.vmax
end

# Objective, effective trajectory, admissibility -------------------------------------------

# The number τ of inputs before the first state in `terminal` (nothing if none).
function stopping_index(tr, terminal)
    k = findfirst(terminal, ST.states(tr))
    return k === nothing ? nothing : k - 1
end

# The trajectory stopped at τ: from τ on, the state held and the inputs zero.
function effective_trajectory(tr, terminal)
    tau = stopping_index(tr, terminal)
    xs, us = ST.states(tr), ST.inputs(tr)
    (tau === nothing || tau == length(us)) && return tr
    z = zero(first(us))
    endpoint = xs[tau + 1]
    all(==(z), us[(tau + 1):end]) && all(==(endpoint), xs[(tau + 2):end]) && return tr
    return ST.Trajectory(
        vcat(xs[1:(tau + 1)], fill(endpoint, length(us) - tau));
        inputs = vcat(us[1:tau], fill(z, length(us) - tau)),
    )
end

# In T and within `radius` m of its planar centre.
central_target(T, radius) = x -> x in T && sum(abs2, x[1:2] - planar_center(T)) <= radius^2

# Geodesic distance plus a clearance barrier.
spatial_potential(env, field, x, w_clearance) =
    geodesic(field, x) + w_clearance * (0.25 / (clearance(env, x) + 0.025))^2

# The number of colliding steps of xs.
collisions(env, xs) = count(k -> collides(env, xs[k], xs[k + 1]), 1:(length(xs) - 1))

# Mean squared input step, in units of umax.
control_variation(us, umax) =
    sum(sum(abs2, (us[k + 1] - us[k]) ./ umax) for k in 1:(length(us) - 1)) /
    (length(us) - 1)

# J0: collisions (1e9 each), terminal and mean geodesic potential, control variation.
function spatial_objective(env, field, tr; w_clearance = 0.2)
    xs, us = ST.states(tr), ST.inputs(tr)
    H = length(us)
    potential(x) = spatial_potential(env, field, x, w_clearance)
    return 1e9 * collisions(env, xs) +
           potential(xs[end]) +
           10.0 * sum(potential(xs[k + 1]) for k in 1:H) / H +
           10.0 * 5.0 * control_variation(us, env.umax)
end

# Distance from the final planar position to `center`.
center_distance(tr, center) = sqrt(sum(abs2, last(ST.states(tr))[1:2] - center))

# Bounded centring term λ min(d² / 0.5², 1).
centering(d; λ = 1.0) = λ * min(d^2 / 0.5^2, 1.0)

# H inputs within umax, from the initial set to the target, without collision.
function trajectory_admissible(env, tr, H)
    xs, us = ST.states(tr), ST.inputs(tr)
    return length(us) == H &&
           first(xs) in env.problem.initial_set &&
           all(u -> all(abs.(u) .<= env.umax), us) &&
           collisions(env, xs) == 0 &&
           xs[end] in env.problem.target_set
end

# Abstraction seed, run on the concrete map ------------------------------------------------

# The states padded with v = 0 inputs up to `nstep` steps.
function padded_seed(f, xs, us, nstep)
    while length(us) < nstep
        push!(us, SVector(0.0, 0.0))
        push!(xs, f(xs[end], us[end]))
    end
    return ST.Trajectory(xs; inputs = us)
end

# The controller of a centre-simulation grid abstraction (cells hx, inputs hu), run on the
# concrete map from x0 for at most H steps, the nearest controlled cell used outside them;
# padded with v = 0 up to H if `pad`. Also returns the cells visited.
function maze_seed(
    env,
    abstract_problem,
    H;
    hx,
    hu,
    dt,
    substeps,
    rollout_target = env.problem.target_set,
    pad = true,
)
    opt = MOI.instantiate(AB.UniformGridAbstraction.Optimizer)
    set_attributes!(
        opt;
        concrete_problem = abstract_problem,
        state_grid = MP.GridFree(SVector(0.0, 0.0, 0.0), SVector(hx, hx, hx)),
        input_grid = MP.GridFree(SVector(0.0, 0.0), SVector(hu, hu)),
        time_step = dt,
        nsystem = substeps,
        approx_mode = AB.UniformGridAbstraction.CENTER_SIMULATION,
        early_stop = false,
    )
    MOI.set(opt, MOI.Silent(), true)
    MOI.optimize!(opt)
    attribute(key) = MOI.get(opt, MOI.RawOptimizerAttribute(key))
    sym, ctrl = attribute("abstract_system"), attribute("abstract_controller")
    controlled = sort!(collect(attribute("controllable_set").bits))
    isempty(controlled) && return nothing
    centers = [SY.get_concrete_state(sym, q) for q in controlled]
    xs, us = [env.x0], SVector{2, Float64}[]
    visited = SVector{3, Float64}[]
    for _ in 1:H
        x = last(xs)
        x in rollout_target && break
        q = SY.get_abstract_state(sym, x)
        if q === nothing || !(q in controlled)
            q = controlled[argmin([sum(abs2, (c - x) / hx) for c in centers])]
        end
        push!(visited, SY.get_concrete_state(sym, q))
        symbol = ST.output_control(ctrl, nothing, q)
        symbol === nothing && return nothing
        u = SY.get_concrete_input(sym, symbol)
        push!(us, u)
        push!(xs, env.F(x, u))
    end
    steps = length(us)
    seed = pad ? padded_seed(env.F, xs, us, H) : ST.Trajectory(xs; inputs = us)
    return (;
        seed,
        steps,
        cells = isempty(visited) ? zeros(3, 0) : reduce(hcat, visited),
        sym,
    )
end

# CEM with an admissible archive -----------------------------------------------------------

# Quality of a planned trajectory: J0, clearance (m) and control variation bounds.
const QUALITY = (; max_cost = 85.0, min_clearance = 0.075, max_variation = 0.10)

# The archive stagnates: its cost fell by at most rtol (relative) in `patience` iterations.
function stationary(costs, it, eligible; patience, rtol)
    it >= patience && eligible || return false
    previous, current = costs[end - patience], last(costs)
    return isfinite(previous) && (previous - current) / max(abs(previous), 1e-12) <= rtol
end

# CEM from `seed` on the trajectories stopped in `terminal`, with an archive of the best
# admissible trajectory over H (never fed to the sampling mean). Stops once the archive
# stagnates while it reaches `terminal` and meets QUALITY (J0 ≤ max_cost if `j0` is given).
# `observe(p, retained, best_adm, elapsed, stop)` sees every iteration.
function cem_plan(
    env,
    seed;
    H,
    terminal,
    objective,
    sigma,
    ns,
    ni,
    elite_frac,
    anneal,
    patience,
    rtol,
    rng_seed = 1,
    j0 = nothing,
    max_cost = Inf,
    observe = nothing,
)
    effective(tr) = effective_trajectory(tr, terminal)
    admissible(tr) = trajectory_admissible(env, effective(tr), H)
    good(tr) =
        admissible(tr) &&
        stopping_index(tr, terminal) !== nothing &&
        (j0 === nothing || j0(tr) <= max_cost) &&
        minimum(x -> clearance(env, x), ST.states(tr)) >= QUALITY.min_clearance &&
        control_variation(ST.inputs(tr), env.umax) <= QUALITY.max_variation
    seed = effective(seed)
    best_adm, incumbent = nothing, deepcopy(seed)
    stop_reason = :iteration_limit
    admissible_calls = Threads.Atomic{Int}(0)
    cost = function (_, tr)
        tr = effective(tr)
        J = objective(tr)
        J < 1e9 &&
            last(ST.states(tr)) in env.problem.target_set &&
            admissible(tr) &&
            Threads.atomic_add!(admissible_calls, 1)
        return J
    end
    t0 = UInt64(0)
    iterations = 0
    archive_costs = Float64[]
    observer = function (p)
        iterations = p.it
        incumbent = effective(p.best_traj)
        mean =
            p.it == 0 || (p.best_source == :mean && p.best_it == p.it) ? incumbent :
            effective(simulate(env, p.u_mean))
        mean_ok = admissible(mean)
        n_adm = p.it == 0 ? 0 : admissible_calls[] - Int(mean_ok)
        admissible_calls[] = 0
        if mean_ok && (best_adm === nothing || p.mean_cost < best_adm[1])
            best_adm = (p.mean_cost, deepcopy(mean))
        end
        if p.it > 0 && n_adm > 0
            for i in sortperm(p.costs)
                best_adm !== nothing && p.costs[i] >= best_adm[1] && break
                p.costs[i] >= 1e9 && break
                tr = effective(simulate(env, p.u_samples[i]))
                if admissible(tr)
                    best_adm = (p.costs[i], deepcopy(tr))
                    break
                end
            end
        end
        retained = best_adm === nothing ? incumbent : best_adm[2]
        push!(archive_costs, best_adm === nothing ? NaN : best_adm[1])
        stop =
            stationary(archive_costs, p.it, good(effective(retained)); patience, rtol)
        elapsed() = (time_ns() - t0) / 1e9
        observe === nothing || observe(p, retained, best_adm, elapsed, stop)
        stop && (stop_reason = :quality_center_stagnation)
        return stop
    end
    gen = MPPI.TrajectoryGenerator(;
        rng = Random.MersenneTwister(rng_seed),
        seed_trajectory = seed,
        nstep = length(ST.inputs(seed)),
        nsamples = ns,
        niter = ni,
        noise = MPPI.GaussianMPPINoise(sigma),
        project_input = u -> SVector(
            clamp(u[1], -env.umax[1], env.umax[1]),
            clamp(u[2], -env.umax[2], env.umax[2]),
        ),
        cost,
        update_rule = :cem,
        elite_frac = elite_frac,
        anneal = anneal,
        antithetic = true,
        stop_on_success = false,
        keep_best_sample = true,
        α = 1.0,
        observer,
    )
    AB.set_problem!(gen, env.problem)
    t0 = time_ns()
    timed = @timed AB.generate!(gen)
    seconds = (time_ns() - t0) / 1e9
    final = deepcopy(best_adm === nothing ? incumbent : best_adm[2])  # full horizon
    return (;
        final,
        iterations,
        stop_reason,
        seconds,
        timing_valid = timed.compile_time == 0,
    )
end

# Certification in the maze ----------------------------------------------------------------

# Options of the backward ellipsoidal chain in the maze (a new object per chain: mutable).
function maze_chain_options(t)
    boxes = EB.AdaptiveLinearizationBoxOptions(;
        ΔX_initial = [0.05, 0.05, 0.05] ./ t,
        ΔX_min = [0.005, 0.005, 0.005] ./ t,
        ΔX_max = [1.0, 1.0, 1.0] ./ t,
        ΔU_initial = [0.1, 0.1],
        ΔU_min = [0.01, 0.01],
        ΔU_max = [1.0, 0.4],
        objective = :max_volume,                    # largest ellipsoid over the scales
        search_scales = [1.0, 2.0, 4.0, 8.0, 16.0],  # box scales tried at each step
    )
    return EB.ChainOptions(;
        maxδx = 8.0,
        maxδu = 3.0,
        λ = 0.001,                  # weight of the transition cost
        terminal_shape = nothing,   # ellipsoid inscribed in the target
        terminal_shrink = 0.9,      # terminal ellipsoid shrunk by 10 %
        linearization_δx = [0.05, 0.05, 0.05] ./ t,
        linearization_δu = [0.1, 0.1],
        adaptive_boxes = boxes,
        objective = :maximin,       # maximize the smallest semi-axis
        remainder_model = :vertices,
        domain_cap = true,          # boxes within the outer box of X
        check_state_domain = true,  # every ellipsoid inside X
    )
end
