# E7 — Composition of certified chains at a branching, A → (B | C) (Fig. 3).
#
#   julia --project=. experiments/E7_composition.jl
#
# System    car (PathPlanning); x = (x, y, θ), u = (v, δ) ∈ [−1, 1]²; RK4, one substep,
#           Δt = 0.3 s; the planner uses |v|, |δ| ≤ 0.8
# X         [0, 12.2] × [0, 6] × [−π − 0.4, π + 0.4] minus eight walls: three partitions
#           with doors, and a wall between the two target rooms
# Sets      X_I  = {x_I}, x_I = (0.80, 4.90, −π/4)
#           X_D  = (6.90, 3.40, 0) ± (0.30, 0.25, 0.20)       decision region
#           X_T1 = (11.45, 5.00, 0) ± (0.30, 0.25, 0.30)
#           X_T2 = (11.45, 0.80, 0) ± (0.30, 0.25, 0.30)
# Task      from x_I, reach X_T1 or X_T2, the choice being made in X_D
# Method    B: x_D → X_T1 and C: x_D → X_T2 (B and C start from x_D), each grid
#           abstraction seed → CEM → backward ellipsoidal chain; E_J ⊆ Ω^B_0 ∩ Ω^C_0 ∩ X_D
#           centred at x_D; A: x_I → E_J. The junction Ω^A_N ⊆ Ω^B_0 ∩ Ω^C_0 ∩ X_D is
#           checked exactly (S-lemma); A·B and A·C run from x_I on the certified model
# Dionysos  UniformGridAbstraction, MPPI (CEM update), BackwardCertifier, is_included,
#           FunnelController, get_closed_loop_trajectory
# Capsule   lib/maze.jl (planner); cut_centred (lib/helpers.jl): B and C stop at their first
#           state centred in the target
# Prints    steps and success of each chain, the junction; saves fig_e7.pdf, e7_AB.mp4,
#           e7_AC.mp4

include(joinpath(@__DIR__, "..", "lib", "setup.jl"))
include(joinpath(@__DIR__, "..", "lib", "helpers.jl"))
include(joinpath(@__DIR__, "..", "lib", "maze.jl"))
include(joinpath(@__DIR__, "..", "lib", "figures.jl"))
include(joinpath(PROBLEMS, "PathPlanning", "path_planning.jl"))

# 1. Problem -------------------------------------------------------------------------------

box = box_set(SVector(0.0, 0.0, -pi - 0.4), SVector(12.2, 6.0, pi + 0.4))
wall(xl, yl, xh, yh) =
    box_set(SVector(xl, yl, LazySets.low(box, 3)), SVector(xh, yh, LazySets.high(box, 3)))
walls = [
    wall(3.15, 0.00, 3.45, 1.95),   # partition 1, door y ∈ [1.95, 3.45]
    wall(3.15, 3.45, 3.45, 6.00),
    wall(5.80, 0.00, 6.10, 3.10),   # partition 2, door y ∈ [3.10, 4.70]
    wall(5.80, 4.70, 6.10, 6.00),
    wall(9.10, 0.00, 9.40, 1.05),   # partition 3, lower door y ∈ [1.05, 2.50]
    wall(9.10, 2.50, 9.40, 4.05),   # partition 3, upper door y ∈ [4.05, 5.25]
    wall(9.10, 5.25, 9.40, 6.00),
    wall(9.40, 2.85, 12.20, 3.15),  # between the two target rooms
]
system = PathPlanning.system(UT.set_minus(box, UT.set_union(walls)))
U = system.U
Δt = 0.3  # s
# Centre ± half-widths in (x, y, θ).
box3(c, r) = LazySets.Hyperrectangle(; low = c .- r, high = c .+ r)
x_I, x_D = SVector(0.80, 4.90, -pi / 4), SVector(6.90, 3.40, 0.0)
X_I = singleton_set(x_I)
X_D = box3(x_D, SVector(0.30, 0.25, 0.20))  # decision region
X_T1 = box3(SVector(11.45, 5.00, 0.0), SVector(0.30, 0.25, 0.30))
X_T2 = box3(SVector(11.45, 0.80, 0.0), SVector(0.30, 0.25, 0.30))
reach(initial, target) = PR.OptimalControlProblem(system, initial, target, nothing, nothing)
discrete(initial, target) =
    PR.discretize_problem(reach(initial, target), Δt; num_substeps = 1)

# 2. Nominals: abstraction seed → CEM ------------------------------------------------------

U_plan = SVector(0.8, 0.8)  # 0.8 × U; the margin is left to the feedback
# The nominal from x0 to `target` (box or ellipsoid), its seed aiming at `coarse_target`.
function plan(name, initial, x0, target, coarse_target)
    env = maze_env(discrete(initial, target), x0, U_plan; Δt)
    coarse = PR.OptimalControlProblem(
        PathPlanning.system(system.X; _U_ = box_set(-U_plan, U_plan)),
        initial,
        coarse_target,
        nothing,
        nothing,
    )
    # seed: first grid, coarse to fine, reaching the target without collision;
    # H = 1.2 × its length
    seed = nothing
    for hx in (0.20, 0.15, 0.10)
        s = maze_seed(
            env,
            coarse,
            400;
            hx,
            hu = 0.70,
            dt = Δt,
            substeps = 1,
            rollout_target = coarse_target,
            pad = false,
        )
        s !== nothing &&
            last(ST.states(s.seed)) in coarse_target &&
            collisions(env, ST.states(s.seed)) == 0 &&
            (seed = s; break)
    end
    seed === nothing && error("E7 $name: no grid gives a seed")
    H = ceil(Int, 1.2 * seed.steps)
    field = build_field(
        env.boxes,
        env.domain,
        (
            SVector(LazySets.low(coarse_target)[1:2]...),
            SVector(LazySets.high(coarse_target)[1:2]...),
        );
        h = 0.05,
    )
    # terminal region: within 0.5 half-widths of a box target's centre, or in the ellipsoid
    c = LazySets.center(target)
    terminal(x) =
        x in target && (
            target isa LazySets.Ellipsoid ||
            sum(abs2, (x - c) ./ LazySets.radius_hyperrectangle(target)) <= 0.5^2
        )
    pull =
        target isa LazySets.Ellipsoid ?
        AB.TerminalEllipsoidCost(target; w_outside = 1e5, w_center = 1e4) : nothing
    penalty(x) =
        pull === nothing ?
        min(sum(abs2, (x - c) ./ LazySets.radius_hyperrectangle(target)), 1.0) :
        AB.cost_final(pull, 0.0, x)
    effective(tr) = effective_trajectory(tr, terminal)
    objective(tr) =
        spatial_objective(env, field, effective(tr); w_clearance = 0.2) +
        penalty(last(ST.states(effective(tr))))
    run = cem_plan(
        env,
        padded_seed(env.F, copy(ST.states(seed.seed)), copy(ST.inputs(seed.seed)), H);
        H,
        terminal,
        objective,
        sigma = SVector(0.075, 0.10),
        ns = 2000,
        ni = 500,
        elite_frac = 0.01,
        anneal = 0.99,  # σ × 0.99 per iteration
        patience = 50,
        rtol = 1e-3,
    )
    trajectory_admissible(env, effective(run.final), H) ||
        error("E7 $name: the nominal is not admissible")
    # cut the stationary tail: up to the stopping index, else the last non-zero input
    k = something(
        stopping_index(run.final, terminal),
        findlast(u -> !iszero(u), ST.inputs(run.final)),
        H,
    )
    println(
        "E7 $name: seed of $(seed.steps) steps, H = $H, $(run.iterations) CEM iterations, $(run.stop_reason)",
    )
    return ST.Trajectory(
        ST.states(run.final)[1:(k + 1)];
        inputs = ST.inputs(run.final)[1:k],
    )
end

# 3. Certifier: backward ellipsoidal chain -------------------------------------------------

t = [8.0, 8.0, 2.8]  # certification frame z = x ./ t

# The chain along `nominal` for `problem` in z, to `ztarget`, cut at its first state
# centred in a box target.
function certify_chain(
    name,
    nominal,
    problem;
    ztarget = ST.normalize_box(problem.target_set, t),
    options = maze_chain_options(t),
)
    znominal = ST.normalize_trajectory(nominal, t)
    if ztarget isa LazySets.AbstractHyperrectangle
        znominal = cut_centred(znominal, ztarget, options.terminal_shrink)
    end
    K = length(ST.inputs(znominal))
    certifier = ellipsoid_certifier(system, Δt, t, options; names = (:xv, :uv, :wv))
    AB.set_problem!(certifier, normalized_problem(problem, t; target = ztarget))
    AB.set_trajectory!(certifier, znominal)
    AB.certify!(certifier)
    result = EB.get_result(certifier)
    println(
        "E7 $name: $(length(ST.inputs(nominal))) steps generated, $K certified: success = $(result.success)",
    )
    return (;
        nominal = ST.Trajectory(
            ST.states(nominal)[1:(K + 1)];
            inputs = ST.inputs(nominal)[1:K],
        ),
        result,
        controller = AB.get_controller(certifier),
    )
end

# 4. Chains and junction -------------------------------------------------------------------

XI_D = singleton_set(x_D)  # B and C start from x_D
B = certify_chain("B", plan("B", XI_D, x_D, X_T1, X_T1), reach(XI_D, X_T1))
C = certify_chain("C", plan("C", XI_D, x_D, X_T2, X_T2), reach(XI_D, X_T2))
B.result.success && C.result.success || error("E7: chain B or C is not certified")
ΩB0, ΩC0 = B.controller.ellipsoids[1], C.controller.ellipsoids[1]

# E_J ⊆ Ω^B_0 ∩ Ω^C_0, centred at x_D: largest of the two forms on each joint eigenaxis
G = LA.eigen(
    LA.Symmetric(Matrix(UT.get_quadratic_form(ΩC0))),
    LA.Symmetric(Matrix(UT.get_quadratic_form(ΩB0))),
)
Vi = inv(G.vectors)
PJ = Matrix(LA.Symmetric(Vi' * LA.Diagonal((1 + 1e-6) .* max.(1.0, G.values)) * Vi))
EJ = LazySets.Ellipsoid(collect(x_D ./ t), Matrix(LA.Symmetric(inv(PJ))))
zX_D = ST.normalize_box(X_D, t)
UT.is_included(EJ, ΩB0) && UT.is_included(EJ, ΩC0) && LazySets.issubset(EJ, zX_D) ||
    error("E7: E_J ⊄ Ω^B_0 ∩ Ω^C_0 ∩ X_D")

# A: seed aims at X_D, CEM at 0.03 × E_J, chain ends in 0.95 × E_J
D = LA.Diagonal(t)
aim = LazySets.Ellipsoid(
    t .* collect(LazySets.center(EJ)),
    0.03^2 .* Matrix(D * Matrix(LazySets.shape_matrix(EJ)) * D),
)
options = maze_chain_options(t)
options.terminal_shape = 0.95^2 .* Matrix(LazySets.shape_matrix(EJ))
options.check_terminal = false
A = certify_chain(
    "A",
    plan("A", X_I, x_I, aim, X_D),
    reach(X_I, X_D);
    ztarget = EJ,
    options,
)
ΩAN = A.result.lmi_data.ellipsoids[end]
junction =
    A.result.success &&
    UT.is_included(ΩAN, ΩB0) &&
    UT.is_included(ΩAN, ΩC0) &&
    LazySets.issubset(ΩAN, zX_D)
junction || error("E7 A: Ω^A_N ⊄ Ω^B_0 ∩ Ω^C_0 ∩ X_D")
println("E7: junction Ω^A_N ⊆ Ω^B_0 ∩ Ω^C_0 ∩ X_D = $junction")
for (name, chain, x0) in (("A", A, x_I), ("B", B, x_D), ("C", C, x_D))
    print_initial_box("E7 $name", chain.result.lmi_data.ellipsoids[1], x0, t, (CM, CM, DEG))
end

# 5. Composition ---------------------------------------------------------------------------

# The chain `a`, then the chain `b`: Ω^a_N is replaced by Ω^b_0.
compose(a, b) = ST.FunnelController(
    vcat(a.kappas, b.kappas),
    vcat(a.ellipsoids[1:(end - 1)], b.ellipsoids),
)
AB_ctrl, AC_ctrl = compose(A.controller, B.controller), compose(A.controller, C.controller)
plant = discrete(X_D, X_T1).system
loops = [
    (label, chain_closed_loop(plant, ctrl, x_I, t; U)) for
    (label, ctrl) in (("AB", AB_ctrl), ("AC", AC_ctrl))
]

# 6. Figure and animations -----------------------------------------------------------------

if FIGURES
    chains = (
        ("A", A.controller.ellipsoids, A.nominal),
        ("B", B.controller.ellipsoids, B.nominal),
        ("C", C.controller.ellipsoids, C.nominal),
    )
    e7_figure(chains, walls, x_I, X_D, (X_T1, X_T2), t)
    for (label, loop) in loops
        e7_animation(loop, label, walls, (X_T1, X_T2), Δt)
    end
end
