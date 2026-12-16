module ArticulatedVehicle

using StaticArrays
using MathematicalSystems
using Dionysos
import LazySets
using Plots

const UT = Dionysos.Utils
const ST = Dionysos.System
const PR = Dionysos.Problem

# ----------------------------
# Parameters (edit as you want)
# ----------------------------
Base.@kwdef struct Params{T}
    L1::T = 2.0      # tractor wheelbase
    L2::T = 6.0      # trailer length
    Lc::T = 1.0      # off-axle hitch length (called "c" in the paper)
end

# ----------------------------
# Dynamics: ẋ = f(x,u)
# x = [x1, x2, θ1, ϕ]
# u = [v1, δ]
# ----------------------------
function dynamic(p::Params = Params())
    return (x, u) -> begin
        v = u[1]
        δ = u[2]
        θ = x[3]
        ϕ = x[4]

        return SVector{4}(
            v * cos(θ),
            v * sin(θ),
            (v / p.L1) * tan(δ),
            -(v / (p.L1 * p.L2)) * (p.L1 * sin(ϕ) + (p.Lc * cos(ϕ) + p.L2) * tan(δ)),
        )
    end
end

# ----------------------------
# Jacobian A(x,u) = ∂f/∂x
# ----------------------------
function jacobian(p::Params = Params())
    return (x, u) -> begin
        v = u[1]
        θ = x[3]
        ϕ = x[4]
        δ = u[2]
        tδ = tan(δ)

        d4dϕ = -(v / (p.L1 * p.L2)) * (p.L1 * cos(ϕ) - p.Lc * sin(ϕ) * tδ)
        # `SMatrix` fills column by column. Only θ = x[3] and ϕ = x[4] appear on a right-hand
        # side, so the non-zero entries are ∂f1/∂θ, ∂f2/∂θ and ∂f4/∂ϕ — that is, the *third*
        # and fourth columns.
        return SMatrix{4, 4}(
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            -v*sin(θ),
            v*cos(θ),
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            d4dϕ,
        )
    end
end

# ----------------------------
# A cheap bound matrix Jb(u) such that |A(x,u)| ≤ Jb(u) elementwise
# (useful for abstraction growth bounds)
# ----------------------------
function jacobian_bound(p::Params = Params())
    return u -> begin
        v = abs(u[1])
        δ = u[2]
        tδ = abs(tan(δ))

        # Bounds:
        # |∂f1/∂θ| ≤ |v|, |∂f2/∂θ| ≤ |v|
        # |∂f4/∂ϕ| = |v|/(L1 L2)·|L1 cosϕ − Lc tanδ sinϕ|
        #          ≤ |v|/(L1 L2)·√(L1² + (Lc tanδ)²)
        # (harmonic amplitude |a cosϕ + b sinϕ| ≤ √(a² + b²) — strictly tighter
        # than the triangle bound L1 + |Lc tanδ|; from PR #569's 2-trailer file)
        bθ = v
        bϕ = v/(p.L1*p.L2) * sqrt(p.L1^2 + (p.Lc*tδ)^2)

        # `bθ` bounds ∂f1/∂θ and ∂f2/∂θ, so it belongs in the *third column* (θ = x[3]) —
        # `SMatrix` fills column by column, and putting it in the first two columns instead
        # leaves the real sensitivity unbounded.
        return SMatrix{4, 4}(
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            bθ,
            bθ,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            bϕ,
        )
    end
end

# Optional: scalar bound on ||A|| (simple conservative one)
function bound_norm_jacobian(p::Params = Params())
    return u -> begin
        v = abs(u[1])
        tδ = abs(tan(u[2]))
        bϕ = v/(p.L1*p.L2) * sqrt(p.L1^2 + (p.Lc*tδ)^2)
        # crude but monotone (you can replace by something tighter)
        return v + bϕ
    end
end

# Optional: bound on Hessian tensor norm (only f4 has nonzero ϕϕ term)
function bound_norm_hessian_tensor(p::Params = Params())
    return u -> begin
        v = abs(u[1])
        tδ = abs(tan(u[2]))
        # ∂²f4/∂ϕ² = −(v/(L1 L2))·(−L1 sinϕ − Lc tanδ cosϕ): same harmonic
        # amplitude √(L1² + (Lc tanδ)²) as the Jacobian entry.
        return v/(p.L1*p.L2) * sqrt(p.L1^2 + (p.Lc*tδ)^2)
    end
end

# ----------------------------
# Dionysos system wrapper
# ----------------------------
function system(
    _X_;
    _U_ = LazySets.Hyperrectangle(; low = SVector(-1.0, -0.6), high = SVector(1.0, 0.6)),
    params::Params = Params(),
)
    return MathematicalSystems.ConstrainedBlackBoxControlContinuousSystem(
        dynamic(params),
        LazySets.dim(_X_),
        LazySets.dim(_U_),
        _X_,
        _U_,
    )
end

function with_phi_limit(_X_::LazySets.AbstractHyperrectangle; phi_max = 0.7)
    lb = SVector(LazySets.low(_X_, 1), LazySets.low(_X_, 2), LazySets.low(_X_, 3), -phi_max)
    ub = SVector(
        LazySets.high(_X_, 1),
        LazySets.high(_X_, 2),
        LazySets.high(_X_, 3),
        phi_max,
    )
    return LazySets.Hyperrectangle(; low = lb, high = ub)
end

function extrude_xy_obstacle_to_4d(ob2d, _X_)
    # ob2d has lb=[x,y], ub=[x,y]
    lb = SVector(
        LazySets.low(ob2d, 1),
        LazySets.low(ob2d, 2),
        LazySets.low(_X_, 3),
        LazySets.low(_X_, 4),
    )
    ub = SVector(
        LazySets.high(ob2d, 1),
        LazySets.high(ob2d, 2),
        LazySets.high(_X_, 3),
        LazySets.high(_X_, 4),
    )
    return LazySets.Hyperrectangle(; low = lb, high = ub)
end
function with_xy_obstacles(
    _X_::LazySets.AbstractHyperrectangle;
    obstacles2d = parking_obstacles(),
)
    obs4d = [extrude_xy_obstacle_to_4d(ob, _X_) for ob in obstacles2d]
    return UT.set_minus(_X_, UT.set_union(obs4d))
end

# ----------------------------
# Reverse-parking benchmark ("Permis" scenario, PR #569)
# ----------------------------
# Two walls leave a dead-end bay (the free corridor y ∈ [4.7, 6.0] for
# x ∈ [4, 10]) opening to the west. The vehicle starts near the origin heading
# east and must end INSIDE the bay facing back out (θ ≈ π) — it has to turn
# around in the open area and then back the trailer in, reversing trailer-first:
# the jackknife-unstable maneuver a funnel controller exists to stabilize.
# `margin` inflates every obstacle uniformly: the benchmark's collision model
# is the POINT (x, y) — the tractor rear axle — so a body-clearance margin
# (≈ half the rig's width plus slack) makes the certified point trajectory
# keep the drawn bodies clear of the true obstacles.
_inflate(ob, margin) = LazySets.Hyperrectangle(;
    low = SVector(LazySets.low(ob, 1) - margin, LazySets.low(ob, 2) - margin),
    high = SVector(LazySets.high(ob, 1) + margin, LazySets.high(ob, 2) + margin),
)

parking_obstacles(; margin = 0.0) = [
    _inflate(
        LazySets.Hyperrectangle(; low = SVector(4.0, -1.0), high = SVector(10.0, 4.7)),
        margin,
    ),
    _inflate(
        LazySets.Hyperrectangle(; low = SVector(4.0, 6.0), high = SVector(10.0, 9.0)),
        margin,
    ),
]

# The benchmark's compact rig — short tractor, short trailer, mid off-axle hitch.
parking_params() = Params(; L1 = 1.0, L2 = 1.0, Lc = 0.5)

# ----------------------------
# Parallel-parking benchmark (the "créneau" scenario of the same PR)
# ----------------------------
# A 21 × 5.6 m street: two parked cars along the bottom curb leave an 8 m slot
# between them. The rig starts in the traffic lane AHEAD of the slot, heading
# along the street, and must reverse trailer-first through the classic S-curve
# back into the slot, ending parallel-parked (θ ≈ 0, rig straight).
# The slot is 9 m for the 6.7 m rig (nose-to-trailer-rear). The PR's original
# slot was 8 m — 1.3 m of spare, which its POINT collision model tolerated but
# a body-aware pose analysis shows is parkable only by multi-shunt maneuvers;
# 9 m (2.3 m spare) is the tightest slot the one-shot S enters cleanly.
parallel_parking_obstacles(; margin = 0.0) = [
    _inflate(
        LazySets.Hyperrectangle(; low = SVector(0.0, 0.0), high = SVector(6.3, 2.1)),
        margin,
    ),
    _inflate(
        LazySets.Hyperrectangle(; low = SVector(15.3, 0.0), high = SVector(21.0, 2.1)),
        margin,
    ),
]

# The créneau's realistic rig — car-sized tractor towing a longer trailer.
parallel_parking_params() = Params(; L1 = 2.2, L2 = 2.8, Lc = 0.9)

"""
    parallel_parking_problem(; params, obstacles2d, phi_max) -> OptimalControlProblem

The parallel-parking (créneau) control problem: street `[0,21] × [0,5.6]` minus
the two parked cars, hitch angle limited to `±phi_max`, inputs `v ∈ [-5, 5]`
(reverse allowed), `δ ∈ ±0.96`. Initial states in the lane ahead of the slot
(`[18,20.6] × [3.5,4.5]`, θ ∈ ±3°), target = the slot `[10,12.8] × [0.5,1.6]`
with θ ∈ ±6° and ϕ ∈ ±3°. θ never approaches the ±π seam, so no periodic
cover is needed.
"""
function parallel_parking_problem(;
    params::Params = parallel_parking_params(),
    obstacles2d = parallel_parking_obstacles(),
    phi_max = deg2rad(65.0),
    transition_cost = nothing,
    state_cost = nothing,
)
    box = LazySets.Hyperrectangle(;
        low = SVector(0.0, 0.0, -pi, -phi_max),
        high = SVector(21.0, 5.6, pi, phi_max),
    )
    _X_ = with_xy_obstacles(box; obstacles2d = obstacles2d)

    δ_max = 0.959931
    _U_ = LazySets.Hyperrectangle(; low = SVector(-5.0, -δ_max), high = SVector(5.0, δ_max))

    _I_ = LazySets.Hyperrectangle(;
        low = SVector(18.0, 3.5, -deg2rad(3.0), -deg2rad(2.0)),
        high = SVector(20.6, 4.5, deg2rad(3.0), deg2rad(2.0)),
    )
    # The state is the TRACTOR REAR AXLE; the body extends BOTH ways — the
    # trailer ends Lc + L2 (3.7 m for the default rig) behind it and the
    # tractor nose 1.25·L1 (2.75 m) ahead. In the 9 m slot between the cars
    # (x ∈ [6.3, 15.3]) the parked point must sit in x ∈ ~[10.5, 12.3]: left
    # face 10.6 keeps the trailer rear ≥ 6.9, right face 12.0 keeps the
    # tractor nose ≤ 14.75.
    _T_ = LazySets.Hyperrectangle(;
        low = SVector(10.6, 0.5, -deg2rad(6.0), -deg2rad(3.0)),
        high = SVector(12.0, 1.6, deg2rad(6.0), deg2rad(3.0)),
    )

    sys = MathematicalSystems.ConstrainedBlackBoxControlContinuousSystem(
        dynamic(params),
        4,
        2,
        _X_,
        _U_,
    )
    return PR.OptimalControlProblem(sys, _I_, _T_, state_cost, transition_cost)
end

"""
    parking_problem(; params, obstacles2d, phi_max, theta_lims, heading) -> OptimalControlProblem

The bay-parking control problem: domain `[-1,10] × [-1,9]` minus the
`obstacles2d` walls, hitch angle limited to `±phi_max`, inputs
`v ∈ [-5, 5]` (reverse allowed), `δ ∈ [-π/4, π/4]`. Initial states around the
origin heading east. `heading` picks the parked pose in the bay corridor:

- `:back_in` (the PR benchmark) — backed in trailer-first, `θ ∈ π ± 5°`
  (facing back out), target `[9,10] × [5,6]`;
- `:nose_in` — driven in forward, `θ ∈ ±5°`, target `[8.0,8.7] × [5,6]`
  (shallower: the tractor nose extends 1.25·L1 ahead of the state point and
  must stay inside the bay).

`theta_lims` widens the θ box when the caller works on a periodic-unwrapped
cover.
"""
function parking_problem(;
    params::Params = parking_params(),
    obstacles2d = parking_obstacles(),
    phi_max = deg2rad(50.0),
    theta_lims = (-pi, pi),
    heading::Symbol = :back_in,
    transition_cost = nothing,
    state_cost = nothing,
)
    heading in (:back_in, :nose_in) ||
        error("heading must be :back_in or :nose_in, got $heading.")
    box = LazySets.Hyperrectangle(;
        low = SVector(-1.0, -1.0, theta_lims[1], -phi_max),
        high = SVector(10.0, 9.0, theta_lims[2], phi_max),
    )
    _X_ = with_xy_obstacles(box; obstacles2d = obstacles2d)

    _U_ =
        LazySets.Hyperrectangle(; low = SVector(-5.0, -pi / 4), high = SVector(5.0, pi / 4))

    _I_ = LazySets.Hyperrectangle(;
        low = SVector(-1.0, -1.0, -0.4, -0.4),
        high = SVector(1.0, 1.0, 0.4, 0.4),
    )
    θT = heading === :back_in ? Float64(pi) : 0.0
    xT = heading === :back_in ? (9.0, 10.0) : (8.0, 8.7)
    _T_ = LazySets.Hyperrectangle(;
        low = SVector(xT[1], 5.0, θT - deg2rad(5.0), -deg2rad(5.0)),
        high = SVector(xT[2], 6.0, θT + deg2rad(5.0), deg2rad(5.0)),
    )

    sys = MathematicalSystems.ConstrainedBlackBoxControlContinuousSystem(
        dynamic(params),
        4,
        2,
        _X_,
        _U_,
    )
    return PR.OptimalControlProblem(sys, _I_, _T_, state_cost, transition_cost)
end

# ----------------------------
# ADHS 2027 tasks: one initial state x0, the initial set {x0} a degenerate box
# ----------------------------
_singleton(x0) = LazySets.Hyperrectangle(; low = x0, high = x0)

# x₂ range of the forward-parking target: inside the bay x₂ ∈ [4.7, 6], off the wall x₂ = 6.
const FORWARD_TARGET_X2 = (5.05, 5.95)

"""
    forward_parking_problem(; x0 = 0) -> OptimalControlProblem

Forward parking in the dead-end bay, rig `parking_params()`:

- X   = [-1, 10] × [-1, 9] × [-π, π] × [-50°, 50°] minus the obstacles
- U   = [-5, 5] × [-45°, 45°]
- X_I = {x0}
- X_T = [8, 8.7] × `FORWARD_TARGET_X2` × [-5°, 5°] × [-5°, 5°]
- O   = [4, 10] × ([-1, 4.7] ∪ [6, 9]) (`parking_obstacles()`), on the rear axle (x₁, x₂)
"""
function forward_parking_problem(; x0 = SVector(0.0, 0.0, 0.0, 0.0))
    base = parking_problem(; params = parking_params(), heading = :nose_in)
    target = LazySets.Hyperrectangle(;
        low = SVector(8.0, FORWARD_TARGET_X2[1], -deg2rad(5.0), -deg2rad(5.0)),
        high = SVector(8.7, FORWARD_TARGET_X2[2], deg2rad(5.0), deg2rad(5.0)),
    )
    return PR.remake(base; initial_set = _singleton(x0), target_set = target)
end

"""
    reverse_parking_problem(; x0 = 0) -> OptimalControlProblem

Reverse parking in the dead-end bay, trailer first, rig `parking_params()`; θ unwrapped:

- X   = [-1, 10] × [-1, 9] × [-2π, 2π] × [-50°, 50°] minus the obstacles
- U   = [-5, 5] × [-45°, 45°]
- X_I = {x0}
- X_T = [6, 8] × [5, 5.75] × [π - 10°, π + 10°] × [-10°, 10°]
- O   = [4, 10] × ([-1, 4.7] ∪ [6, 9]) (`parking_obstacles()`), on the rear axle (x₁, x₂)
"""
function reverse_parking_problem(; x0 = SVector(0.0, 0.0, 0.0, 0.0))
    base = parking_problem(; params = parking_params(), theta_lims = (-2π, 2π))
    target = LazySets.Hyperrectangle(;
        low = SVector(6.0, 5.0, π - deg2rad(10.0), -deg2rad(10.0)),
        high = SVector(8.0, 5.75, π + deg2rad(10.0), deg2rad(10.0)),
    )
    return PR.remake(base; initial_set = _singleton(x0), target_set = target)
end

"""
    parallel_parking_problem_with_clearance(; x0 = (19.3, 4, 0, 0), margin = 0.5)
        -> (; problem, cars, auxiliary)

Parallel parking between two cars, rig `parallel_parking_params()`, with the obstacles
inflated for the rig's shape:

- X   = [0, 21] × [0, 5.6] × [-π, π] × [-65°, 65°] minus O'
- U   = [-5, 5] × [-55°, 55°]
- X_I = {x0}
- X_T = [10.6, 12] × [0.5, 1.6] × [-6°, 6°] × [-3°, 3°]
- O'  = (O ∪ A) ⊕ [-margin, margin]², on the rear axle (x₁, x₂)

Also returns the physical obstacles: `cars`, O = ([0, 6.3] ∪ [15.3, 21]) × [0, 2.1]
(`parallel_parking_obstacles()`), and `auxiliary`, A = [6.3, 10] × [0, 2.1], which keeps
the trailer, Lc + L2 = 3.7 m behind the rear axle, off the left car.
"""
function parallel_parking_problem_with_clearance(;
    x0 = SVector(19.3, 4.0, 0.0, 0.0),
    margin = 0.5,
)
    cars = parallel_parking_obstacles()
    auxiliary =
        LazySets.Hyperrectangle(; low = SVector(6.3, 0.0), high = SVector(10.0, 2.1))
    inflated = [parallel_parking_obstacles(; margin); _inflate(auxiliary, margin)]
    base = parallel_parking_problem(;
        params = parallel_parking_params(),
        obstacles2d = inflated,
    )
    problem = PR.remake(base; initial_set = _singleton(x0))
    return (; problem, cars, auxiliary)
end

# ----------------------------
# Benchmark "problem" factory
# (you can tune X/I/T to your benchmark)
# ----------------------------
function problem(;
    params::Params = Params(),
    transition_cost = nothing,
    state_cost = nothing,
)

    # Example domains (edit):
    _X_ = LazySets.Hyperrectangle(;
        low = SVector(-20.0, -20.0, -pi, -pi/2),
        high = SVector(20.0, 20.0, pi, pi/2),
    )

    _I_ = LazySets.Hyperrectangle(;
        low = SVector(-10.0, -10.0, -0.2, 0.0),
        high = SVector(-9.0, -9.0, 0.2, 0.0),
    )

    _T_ = LazySets.Hyperrectangle(;
        low = SVector(9.0, 9.0, -0.2, -0.2),
        high = SVector(10.0, 10.0, 0.2, 0.2),
    )

    sys = system(_X_; params = params)

    # If you want pure reachability: state_cost = nothing, transition_cost = nothing.
    return PR.OptimalControlProblem(sys, _I_, _T_, state_cost, transition_cost)
end

################################################
########## Visualization tools #################
################################################
Base.@kwdef struct DrawParams{T}
    tractor_length::T
    tractor_width::T
    trailer_length::T
    trailer_width::T
    wheel_length::T
    wheel_width::T
    axle_halfwidth::T
end
function DrawParams(
    p::Params{T};
    tractor_length = 1.25*p.L1,          # body a bit longer than wheelbase
    tractor_width = 0.45*p.L1,
    trailer_length = 1.00*p.L2,          # trailer body ≈ trailer length
    trailer_width = 0.40*p.L1,          # often similar width as tractor
    wheel_length = 0.22*p.L1,
    wheel_width = 0.08*p.L1,
    axle_halfwidth = 0.25*p.L1,
) where {T}
    return DrawParams{T}(
        tractor_length,
        tractor_width,
        trailer_length,
        trailer_width,
        wheel_length,
        wheel_width,
        axle_halfwidth,
    )
end

rot2(θ) = @SMatrix [cos(θ) -sin(θ); sin(θ) cos(θ)]

# rectangle centered at c, oriented by θ, size (L, W)
function rect_poly(c::SVector{2, Float64}, θ, L, W)
    R = rot2(θ)
    hl, hw = L/2, W/2
    pts = (
        c + R*SVector(hl, hw),
        c + R*SVector(hl, -hw),
        c + R*SVector(-hl, -hw),
        c + R*SVector(-hl, hw),
        c + R*SVector(hl, hw),
    )
    xs = [p[1] for p in pts]
    ys = [p[2] for p in pts]
    return xs, ys
end

function vehicle_keypoints(p, x, dp::DrawParams)
    x1, x2, θ1, ϕ = x
    θ2 = θ1 + ϕ

    P_rear = SVector(x1, x2)                          # tractor rear axle (state position)
    P_front = P_rear + p.L1 * SVector(cos(θ1), sin(θ1))  # tractor front axle (wheelbase L1)

    H = P_rear - p.Lc * SVector(cos(θ1), sin(θ1))      # hitch behind rear axle
    P_tr = H - p.L2 * SVector(cos(θ2), sin(θ2))        # trailer axle center

    return P_rear, P_front, H, P_tr, θ1, θ2
end

function draw_articulated!(
    plt,
    p,
    dp::DrawParams,
    x,
    u;
    show_axes = true,
    show_heading = true,
    show_phi_arc = true,
)
    P_rear, P_front, H, P_tr, θ1, θ2 = vehicle_keypoints(p, x, dp)
    δ = u[2]

    # --- Bodies (rectangles) ---
    # Tractor body: center somewhere between rear and front (rough)
    tractor_center = P_rear + 0.5 * dp.tractor_length * SVector(cos(θ1), sin(θ1))
    tx, ty = rect_poly(tractor_center, θ1, dp.tractor_length, dp.tractor_width)
    plot!(plt, tx, ty; lw = 1, fill = (true, 0.10), label = false)

    # Trailer body: center around trailer axle forward by half trailer length
    trailer_center = P_tr + 0.5 * dp.trailer_length * SVector(cos(θ2), sin(θ2))
    rx, ry = rect_poly(trailer_center, θ2, dp.trailer_length, dp.trailer_width)
    plot!(plt, rx, ry; lw = 1, fill = (true, 0.08), label = false)

    # --- Axles (lines) ---
    if show_axes
        # rear axle line (perpendicular to θ1)
        n1 = SVector(-sin(θ1), cos(θ1))
        A1a = P_rear + dp.axle_halfwidth*n1
        A1b = P_rear - dp.axle_halfwidth*n1
        plot!(plt, [A1a[1], A1b[1]], [A1a[2], A1b[2]]; lw = 2, label = false)

        # front axle line
        A2a = P_front + dp.axle_halfwidth*n1
        A2b = P_front - dp.axle_halfwidth*n1
        plot!(plt, [A2a[1], A2b[1]], [A2a[2], A2b[2]]; lw = 2, label = false)

        # trailer axle line (perp to θ2)
        n2 = SVector(-sin(θ2), cos(θ2))
        Ta = P_tr + dp.axle_halfwidth*n2
        Tb = P_tr - dp.axle_halfwidth*n2
        plot!(plt, [Ta[1], Tb[1]], [Ta[2], Tb[2]]; lw = 2, label = false)
    end

    # --- Wheels (rectangles) ---
    # rear wheels aligned with θ1
    n1 = SVector(-sin(θ1), cos(θ1))
    for s in (-1.0, 1.0)
        c = P_rear + s*dp.axle_halfwidth*n1
        wx, wy = rect_poly(c, θ1, dp.wheel_length, dp.wheel_width)
        plot!(plt, wx, wy; lw = 1, fill = (true, 0.25), label = false)
    end

    # front wheels aligned with θ1+δ
    θw = θ1 + δ
    n1f = SVector(-sin(θ1), cos(θ1))
    for s in (-1.0, 1.0)
        c = P_front + s*dp.axle_halfwidth*n1f
        wx, wy = rect_poly(c, θw, dp.wheel_length, dp.wheel_width)
        plot!(plt, wx, wy; lw = 1, fill = (true, 0.25), label = false)
    end

    # trailer wheels aligned with θ2
    n2 = SVector(-sin(θ2), cos(θ2))
    for s in (-1.0, 1.0)
        c = P_tr + s*dp.axle_halfwidth*n2
        wx, wy = rect_poly(c, θ2, dp.wheel_length, dp.wheel_width)
        plot!(plt, wx, wy; lw = 1, fill = (true, 0.25), label = false)
    end

    # --- Hitch link ---
    plot!(plt, [P_rear[1], H[1]], [P_rear[2], H[2]]; lw = 2, label = false)

    # --- Heading arrows ---
    if show_heading
        a1 = P_rear + 1.2*SVector(cos(θ1), sin(θ1))
        plot!(plt, [P_rear[1], a1[1]], [P_rear[2], a1[2]]; lw = 2, label = false)
        a2 = P_tr + 1.2*SVector(cos(θ2), sin(θ2))
        plot!(plt, [P_tr[1], a2[1]], [P_tr[2], a2[2]]; lw = 2, label = false)

        # steering direction indicator at front axle
        sdir = P_front + 1.0*SVector(cos(θw), sin(θw))
        plot!(
            plt,
            [P_front[1], sdir[1]],
            [P_front[2], sdir[2]];
            lw = 2,
            ls = :dash,
            label = false,
        )
    end

    # --- φ arc (simple polyline arc around hitch) ---
    if show_phi_arc
        ϕ = x[4]
        r = 1.0
        t0 = θ1
        ts = range(t0, t0 + ϕ; length = 25)
        ax = [H[1] + r*cos(t) for t in ts]
        ay = [H[2] + r*sin(t) for t in ts]
        plot!(plt, ax, ay; lw = 2, ls = :dot, label = false)
    end

    return plt
end

function plot_xy_obstacles!(plt, obs2d; alpha = 0.8, color = :black, kwargs...)
    for ob in obs2d
        x1l, y1l = LazySets.low(ob, 1), LazySets.low(ob, 2)
        x1u, y1u = LazySets.high(ob, 1), LazySets.high(ob, 2)
        xs = [x1l, x1u, x1u, x1l, x1l]
        ys = [y1l, y1l, y1u, y1u, y1l]
        plot!(
            plt,
            xs,
            ys;
            lw = 1,
            color = color,
            fill = (true, alpha),
            label = false,
            kwargs...,
        )
    end
    return plt
end

function system_plot!(;
    params::Params = Params(),
    draw_params::DrawParams = DrawParams(params),
    xlims = nothing,
    ylims = nothing,
    domain = nothing,
    obstacles2d = nothing,
    show_axes = true,
    show_heading = true,
    show_phi_arc = true,
)
    return function (fig, x, u)
        if domain !== nothing
            plot!(fig, domain; color = :grey, opacity = 0.1, label = false)
        end

        if obstacles2d !== nothing
            plot_xy_obstacles!(fig, obstacles2d)
        end

        draw_articulated!(
            fig,
            params,
            draw_params,
            x,
            u;
            show_axes = show_axes,
            show_heading = show_heading,
            show_phi_arc = show_phi_arc,
        )

        if xlims !== nothing
            xlims!(fig, xlims...)
        end

        if ylims !== nothing
            ylims!(fig, ylims...)
        end

        return fig
    end
end

end # module
