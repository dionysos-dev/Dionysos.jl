# Problem, cost, generator and certifier utilities of the experiments.

# Problems and frames ----------------------------------------------------------------------

# The box [lo, hi].
box_set(lo, hi) = LazySets.Hyperrectangle(; low = lo, high = hi)

# The initial set {x0}, as a degenerate box.
singleton_set(x0) = box_set(x0, x0)

# `problem` with the initial set {x0}, the rest unchanged.
with_initial(problem, x0) = PR.remake(problem; initial_set = singleton_set(x0))

# `problem` with its system rebuilt on the state set X and the input set U.
function with_sets(problem; X = problem.system.X, U = problem.system.U)
    system = MS.ConstrainedBlackBoxControlContinuousSystem(
        MS.mapping(problem.system),
        LazySets.dim(X),
        LazySets.dim(U),
        X,
        U,
    )
    return PR.OptimalControlProblem(
        system,
        problem.initial_set,
        problem.target_set,
        nothing,
        nothing,
    )
end

# The members of a union of sets (the set itself otherwise).
_members(S) = S isa LazySets.UnionSetArray ? LazySets.array(S) : [S]

# The holes of a box minus boxes, as a list of boxes.
holes(X) = _members(UT.minus_hole(X))

# A box, or a box minus boxes, in the frame z = x ./ t.
normalize_set(X::LazySets.AbstractHyperrectangle, t) = ST.normalize_box(X, t)
normalize_set(X::UT.SetMinus, t) = UT.set_minus(
    ST.normalize_box(UT.minus_included(X), t),
    UT.set_union([ST.normalize_box(H, t) for H in holes(X)]),
)

# `problem` in the frame z = x ./ t (inputs unchanged), with the normalized target `target`.
function normalized_problem(problem, t; target = ST.normalize_box(problem.target_set, t))
    sys = problem.system
    zsys = MS.ConstrainedBlackBoxControlContinuousSystem(
        MS.mapping(sys),
        LazySets.dim(sys.X),
        LazySets.dim(sys.U),
        normalize_set(sys.X, t),
        sys.U,
    )
    return PR.OptimalControlProblem(
        zsys,
        ST.normalize_box(problem.initial_set, t),
        target,
        nothing,
        nothing,
        PR.Infinity(),
        nothing,
    )
end

# Sets the raw attributes `kw` of the optimizer `opt`, in order.
function set_attributes!(opt; kw...)
    for (key, value) in kw
        MOI.set(opt, MOI.RawOptimizerAttribute(string(key)), value)
    end
    return opt
end

# Cost terms -------------------------------------------------------------------------------

# Cost w Σₖ max(0, r − dₖ)², dₖ the planar distance from (xₖ, yₖ) to the nearest hole of X.
struct WallClearanceCost <: AB.AbstractCostTerm
    walls::Vector{Tuple{SVector{2, Float64}, SVector{2, Float64}}}
    r::Float64
    w::Float64
end
WallClearanceCost(X::UT.SetMinus, r, w) = WallClearanceCost(
    [
        (
            SVector(LazySets.low(H, 1), LazySets.low(H, 2)),
            SVector(LazySets.high(H, 1), LazySets.high(H, 2)),
        ) for H in holes(X)
    ],
    r,
    w,
)
wall_distance(c::WallClearanceCost, x) = minimum(
    LA.norm(max.(lo .- SVector(x[1], x[2]), 0.0, SVector(x[1], x[2]) .- hi)) for
    (lo, hi) in c.walls
)
_penalty(c::WallClearanceCost, x) = c.w * max(0.0, c.r - wall_distance(c, x))^2
AB.cost_step(c::WallClearanceCost, acc, x, u, k) = acc + _penalty(c, x)
AB.cost_final(c::WallClearanceCost, acc, xT) = acc + _penalty(c, xT)

# Cost w max(0, n − allowed), n the sign changes of v outside the dead band |v| ≤ ε.
struct DirectionChangeCost <: AB.AbstractCostTerm
    w::Float64
    ε::Float64
    allowed::Int
end
DirectionChangeCost(; w, ε, allowed = 0) =
    DirectionChangeCost(Float64(w), Float64(ε), Int(allowed))
AB.cost_init(::DirectionChangeCost) = (0, 0)
function AB.cost_step(c::DirectionChangeCost, acc, x, u, k)
    n, previous = acc
    s = u[1] > c.ε ? 1 : u[1] < -c.ε ? -1 : 0
    s == 0 && return acc
    return (n + (previous != 0 && s != previous), s)
end
AB.cost_final(c::DirectionChangeCost, acc, xT) = c.w * max(0, acc[1] - c.allowed)

# True if x is in the box T and Σᵢ ((xᵢ − cᵢ) / (shrink rᵢ))² ≤ 0.8².
centred_in(x, T, shrink) =
    x ∈ T &&
    sum(
        ((x .- LazySets.center(T)) ./ (shrink .* LazySets.radius_hyperrectangle(T))) .^ 2,
    ) <= 0.8^2

# The trajectory cut at its first state centred in T (unchanged when there is none).
function cut_centred(traj, T, shrink)
    xs, us = collect(ST.states(traj)), collect(ST.inputs(traj))
    k = findfirst(x -> centred_in(x, T, shrink), xs)
    (k === nothing || k == length(xs)) && return traj
    k = max(k, 2)  # at least one input
    return ST.Trajectory(xs[1:k]; inputs = us[1:(k - 1)])
end

# The terms of `inner` on the rollout up to its first state centred in T (see cut_centred).
struct StopAtCentredCost{C <: AB.CompositeCost, B} <: AB.AbstractCostTerm
    inner::C
    T::B
    shrink::Float64
end
StopAtCentredCost(T, shrink, terms...) =
    StopAtCentredCost(AB.CompositeCost(terms...), T, Float64(shrink))
# The cost state: (accumulators of the terms, stopped, stopping state).
AB.cost_init(c::StopAtCentredCost) = (map(AB.cost_init, c.inner.terms), false, nothing)
function AB.cost_step(c::StopAtCentredCost, acc, x, u, k)
    accs, stopped, _ = acc
    stopped && return acc
    centred_in(x, c.T, c.shrink) && return (accs, true, x)
    return (map((t, a) -> AB.cost_step(t, a, x, u, k), c.inner.terms, accs), false, nothing)
end
function AB.cost_final(c::StopAtCentredCost, acc, xT)
    accs, stopped, xs = acc
    xf = stopped ? xs : xT
    return sum(map((t, a) -> Float64(AB.cost_final(t, a, xf)), c.inner.terms, accs))
end

# Seed horizon -----------------------------------------------------------------------------

# The CEM's observer that keeps its incumbent, before MPPI truncates it at the target.
mutable struct CEMArchive
    best::Any
end
CEMArchive() = CEMArchive(nothing)
(a::CEMArchive)(o) = (a.best = o.best_traj; nothing)

# Seed re-timed onto `seconds` (see retime), then the CEM; returns the incumbent cut at its
# first state centred in `target`. `archive`: the CEM's observer.
mutable struct SeedHorizon{G, T} <: AB.AbstractTrajectoryGenerator
    cem::G
    seconds::Float64
    dt::Float64
    mode::Symbol
    target::T
    shrink::Float64
    archive::CEMArchive
    trajectory::Union{Nothing, ST.Trajectory}
end
function SeedHorizon(cem; seconds, dt, mode, target, shrink = 0.8, archive)
    mode in (:stretch, :keep_distance) ||
        error("unknown re-timing $mode (:stretch, :keep_distance)")
    return SeedHorizon(
        cem,
        Float64(seconds),
        Float64(dt),
        mode,
        target,
        Float64(shrink),
        archive,
        nothing,
    )
end

# The inputs `us` on n steps. :stretch: at step k, the input at the same fraction of `us`;
# :keep_distance (n ≥ length(us)): each constant arc over its share of the n steps (rounded
# half up), v scaled so that the arc keeps its length.
function retime(us, n, mode)
    m = length(us)
    mode === :stretch &&
        return [us[clamp(floor(Int, (k - 0.5) * m / n) + 1, 1, m)] for k in 1:n]
    n >= m || error("retime: a horizon of $n steps is shorter than the seed ($m)")
    half_up(x) = floor(Int, x + 0.5)
    starts = [1; [k for k in 2:m if us[k] != us[k - 1]]; m + 1]
    out = eltype(us)[]
    for i in 1:(length(starts) - 1)
        a, b = starts[i], starts[i + 1] - 1
        count = half_up(b * n / m) - half_up((a - 1) * n / m)
        append!(out, fill(Base.setindex(us[a], us[a][1] * (b - a + 1) / count, 1), count))
    end
    return out
end
function AB.set_seed_trajectory!(g::SeedHorizon, tr)
    n = max(1, round(Int, g.seconds / g.dt))
    AB.set_horizon!(g.cem, n)
    us = retime(collect(ST.inputs(tr)), n, g.mode)
    f = MS.mapping(g.cem.problem.system)
    xs = [first(ST.states(tr))]
    for u in us
        push!(xs, f(xs[end], g.cem.project_input(u)))
    end
    return AB.set_seed_trajectory!(g.cem, ST.Trajectory(xs; inputs = us))
end
function AB.set_problem!(g::SeedHorizon, problem)
    g.trajectory = nothing
    g.archive.best = nothing
    AB.set_problem!(g.cem, problem)
    return g
end
function AB.generate!(g::SeedHorizon)
    AB.generate!(g.cem)
    raw = g.archive.best === nothing ? AB.get_trajectory(g.cem) : g.archive.best
    g.trajectory = raw === nothing ? raw : cut_centred(raw, g.target, g.shrink)
    return g
end
AB.get_trajectory(g::SeedHorizon) = g.trajectory
AB.get_success(g::SeedHorizon) =
    g.trajectory !== nothing && PR.trajectory_success(g.cem.problem, g.trajectory)
AB.get_solve_time(g::SeedHorizon) = AB.get_solve_time(g.cem)

# Certification ----------------------------------------------------------------------------

# Symbolic affine approximation of `substeps` RK4 substeps of `f` over Δt, in z = x ./ t.
# `names` (state, input, noise) order the symbolic terms.
function rk4_provider(f, n, m, U, Δt, t; names = (:x, :u, :w), substeps = 1)
    x, u, w = Symbolics.@variables $(names[1])[1:n] $(names[2])[1:m] $(names[3])[1:n]
    Symbolics.@variables T
    xs, us, ws = collect(x), collect(u), collect(w)
    F = Symbolics.substitute(ST.runge_kutta4(f, xs, us, T, substeps), Dict(T => Δt))
    W = LazySets.Hyperrectangle(; low = zeros(SVector{n}), high = zeros(SVector{n}))
    provider = ST.SymbolicAffineApproximationProvider(
        F .+ ws,
        xs,
        us,
        ws,
        zeros(n),
        ST.format_input_set(U),
        ST.format_noise_set(W),
    )
    return ST.normalized_symbolic_provider(provider, t)
end

# Backward ellipsoidal certifier on RK4 of `system` over Δt, in z = x ./ t (Clarabel).
ellipsoid_certifier(system, Δt, t, options; names = (:x, :u, :w), substeps = 1) =
    EB.BackwardCertifier(
        rk4_provider(
            MS.mapping(system),
            MS.statedim(system),
            MS.inputdim(system),
            system.U,
            Δt,
            t;
            names,
            substeps,
        ),
        SDP,
        options,
    )

# Closed loop ------------------------------------------------------------------------------

# Closed loop of a certified chain from x0 on `system`: u = κ_k(x ./ t) while x ./ t ∈ Ω_k.
function chain_closed_loop(system, controller::ST.FunnelController, x0, t; U = nothing)
    K = length(controller.kappas)
    f = MS.mapping(system)
    loop = ST.get_closed_loop_trajectory(
        system,
        controller,
        x0,
        K;
        meas = x -> x ./ t,
        f_map_override = (x, u) -> f(x, SVector{length(u)}(u)),
    )
    xs, us = ST.states(loop), ST.inputs(loop)
    if length(us) < K
        k = length(us) + 1
        Ω = controller.ellipsoids[k]
        δ = collect(xs[k] ./ t) - collect(LazySets.center(Ω))
        error(
            "closed loop leaves Ω_$k: (z − c)ᵀ Q⁻¹ (z − c) = ",
            δ' * (Matrix(LazySets.shape_matrix(Ω)) \ δ),
        )
    end
    inputs = [SVector{length(u)}(u) for u in us]
    for (k, u) in enumerate(inputs)
        U === nothing || u ∈ U || error("closed loop: input $k, $u, is not in U")
    end
    return ST.Trajectory(collect(xs); inputs)
end

# Report -----------------------------------------------------------------------------------

# The gate reason (or status) of the first failing step of a chain.
function failure_reason(result)
    bad = findfirst(s -> s.status != :ok, result.steps)
    return bad === nothing ? "" :
           string(get(result.steps[bad].summary, :gate_reason, result.steps[bad].status))
end

# Prints the certification summary; returns (nominal, result, certified).
function report(name, optimizer, certifier)
    attribute(key) = MOI.get(optimizer, MOI.RawOptimizerAttribute(key))
    nominal, result = attribute("trajectory"), EB.get_result(certifier)
    steps = nominal === nothing ? 0 : length(ST.inputs(nominal))
    why = result === nothing ? "" : failure_reason(result)
    println(
        "$name: success = $(attribute("success")), $steps steps, failed_k = ",
        result === nothing ? "not certified" : something(result.failed_k, "none"),
        isempty(why) ? "" : " ($why)",
        ", time = $(round(MOI.get(optimizer, MOI.SolveTimeSec()); digits = 1)) s",
    )
    return nominal, result, attribute("success")
end

# The smallest semi-axis (m) of the (x, y) shadow of each ellipsoid.
function xy_semiaxes(ellipsoids, t)
    scale = t[1:2] * t[1:2]'  # shape matrix in z = x ./ t to metres, (x, y) block
    function smallest(E)
        Q = Matrix(LazySets.shape_matrix(E))[1:2, 1:2] .* scale
        return sqrt(max(LA.eigmin(LA.Symmetric(Q)), 0.0))
    end
    return [smallest(E) for E in ellipsoids]
end

# Prints the 20th percentile, the median and the first value of xy_semiaxes, in cm.
function print_ellipsoid_sizes(name, result, t)
    xy = 100 .* xy_semiaxes(result.lmi_data.ellipsoids, t)
    cm(v) = round(v; digits = 2)
    return println(
        "$name: smallest (x, y) semi-axis of the ellipsoids: p20 $(cm(Statistics.quantile(xy, 0.2))) cm, ",
        "median $(cm(Statistics.quantile(xy, 0.5))) cm, at x0 $(cm(xy[1])) cm",
    )
end

# Printed units: (scale from SI, unit).
const CM, DEG, DEG_S = (100.0, " cm"), (180 / π, "°"), (180 / π, "°/s")

# Prints the half-widths r of a box [x0 ± r] ⊆ Ω_0, in `units` (CM, DEG or DEG_S per
# coordinate), and returns r (physical units). In z = x ./ t, with
# M = Q⁻¹: dᵢ = 1/√Mᵢᵢ (where Ω_0 meets axis i), α = (maxₛ (d∘s)ᵀ M (d∘s))^(−1/2) over
# s ∈ {±1}ⁿ, r = α d.
function print_initial_box(name, Ω0, x0, t, units)
    z0, M = x0 ./ t, inv(Matrix(LazySets.shape_matrix(Ω0)))
    LazySets.center(Ω0) ≈ z0 || error("$name: Ω_0 is not centred at x0")
    d = 1 ./ sqrt.(LA.diag(M))
    signs = Iterators.product(fill((-1.0, 1.0), length(z0))...)
    α = maximum(s -> (d .* collect(s))' * M * (d .* collect(s)), signs)^(-1 / 2)
    r = α .* d .* t  # physical units
    # the vertices x0 + r∘s, mapped to z: (z − c)ᵀ M (z − c) ≤ 1
    inside(s) = (δ = (x0 .+ r .* collect(s)) ./ t .- LazySets.center(Ω0); δ' * M * δ)
    all(s -> inside(s) <= 1 + 1e-9, signs) ||
        error("$name: a vertex of [x0 ± r] is outside Ω_0")
    fmt(i) = "$(round(r[i] * units[i][1]; digits = 2))$(units[i][2])"
    println("$name: Ω_0 ⊇ [x0 ± r], r = (", join(fmt.(eachindex(r)), ", "), ")")
    return r
end
