# E1 — Pendulum swing-up (additional benchmark, not in the paper).
#
#   julia --project=. experiments/E1_pendulum.jl
#
# System    pendulum θ̈ = −(g/l) sin θ + u, l = 1 m, g = 9.81 m/s²; x = (θ, θ̇); RK4, one
#           substep, Δt = 0.05 s
# X         [−2π, 2π] × [−7, 7], θ unwrapped; no obstacle
# U         [−4.5, 4.5]; the planner uses |u| ≤ 2.7
# X_I       {x0}, x0 = (0, 0)
# X_T       [π − 15°, π + 15°] × [−1, 1]
# Task      swing the pendulum up from the bottom to the upright position
# Method    grid abstraction (seed) → CEM (nominal) → backward ellipsoidal chain (certificate)
# Dionysos  UniformGridAbstraction, OptimizerTrajectoryGenerator, MPPI (CEM update),
#           CompositeTrajectoryGenerator, BackwardCertifier, TrajectoryCertificationOptimizer
# Prints    the certification result and the terminal ellipsoid; saves fig_e1.pdf, e1.mp4

include(joinpath(@__DIR__, "..", "lib", "setup.jl"))
include(joinpath(@__DIR__, "..", "lib", "helpers.jl"))
include(joinpath(@__DIR__, "..", "lib", "figures.jl"))
include(joinpath(PROBLEMS, "Pendulum", "simple_pendulum.jl"))

# 1. Problem -------------------------------------------------------------------------------

params = SimplePendulum.Params(; l = 1.0, g = 9.81)
base = SimplePendulum.optimal_control_problem(;
    params,
    objective = "reachability_up_medium_power_no_obstacle",
)
x0 = SVector(0.0, 0.0)  # bottom, at rest
problem = with_sets(base; X = box_set(SVector(-2π, -7.0), SVector(2π, 7.0)))
problem = with_initial(problem, x0)  # X_I = {x0}
X, X_T = problem.system.X, problem.target_set
Δt = 0.05               # s
U_plan = SVector(2.7)   # 0.6 × U; the margin is left to the feedback
planning = with_sets(problem; U = box_set(-U_plan, U_plan))

# 2. Nominal: abstraction seed → CEM -------------------------------------------------------

abstraction = MOI.instantiate(AB.UniformGridAbstraction.Optimizer)
set_attributes!(
    abstraction;
    concrete_problem = planning,
    # grid centred at x0: the seed starts at x0
    # cells: ¼ of the target half-widths
    state_grid = MP.GridFree(x0, SVector(0.0654, 0.25)),
    input_grid = MP.GridFree(SVector(0.0), U_plan ./ 2),  # 5 levels per input
    time_step = Δt,
    nsystem = 1,                                          # one RK4 substep
    approx_mode = AB.UniformGridAbstraction.CENTER_SIMULATION,  # a seed, not a certificate
    early_stop = true,
)
MOI.set(abstraction, MOI.Silent(), true)
seed = AB.OptimizerTrajectoryGenerator.TrajectoryGenerator(
    abstraction;
    initial_state = x0,
    concrete = false,
    nstep = 2000,
)
cem = MPPI.TrajectoryGenerator(;
    rng = MersenneTwister(1),
    nstep = 120,
    nsamples = 1000,
    niter = 100,
    update_rule = :cem,
    elite_frac = 0.05,
    anneal = 0.99,            # σ × 0.99 per iteration
    antithetic = true,
    stop_on_success = false,  # keep improving once the target is reached
    noise = MPPI.GaussianMPPINoise(0.4 .* U_plan),
    project_input = u -> clamp.(u, -U_plan, U_plan),
    cost = AB.CompositeCost(
        AB.DomainPenaltyCost(X; w = 1e7),  # leaving X ranks worst
        AB.TerminalPullCost(               # end near the target centre
            collect(LazySets.center(X_T)),
            collect(LazySets.radius_hyperrectangle(X_T));
            w = 1e3,
        ),
        AB.InputSmoothnessCost(; w_du = 0.5, w_ddu = 0.1),
        AB.InputEffortCost(0.01),
    ),
)
generator =
    AB.CompositeTrajectoryGenerator.TrajectoryGenerator(seed, cem; Δt, num_substeps = 1)

# 3. Certifier: backward ellipsoidal chain -------------------------------------------------

t = [0.85 * 15π / 180, 0.25]  # certification frame z = x ./ t
options = EB.ChainOptions(;
    maxδx = 12.0,
    maxδu = 3.0,
    λ = 0.001,                 # weight of the transition cost
    terminal_shape = nothing,  # ellipsoid inscribed in the target
    terminal_shrink = 1.0,
    linearization_δx = [0.05, 0.10] ./ t,
    linearization_δu = [1.0],
    adaptive_boxes = EB.AdaptiveLinearizationBoxOptions(;
        ΔX_initial = [0.05, 0.10] ./ t,
        ΔX_min = [0.005, 0.005] ./ t,
        ΔX_max = [2.5, 3.5] ./ t,
        ΔU_initial = [0.25],
        ΔU_min = [0.01],
        ΔU_max = [4.5],
        search_scales = [0.75, 1.0, 1.5, 2.0],  # box scales tried at each step
        objective = :max_volume,                # largest ellipsoid over the scales
    ),
    objective = :logdet,        # maximize the volume
    check_state_domain = true,  # every ellipsoid inside X
)
certifier = ellipsoid_certifier(problem.system, Δt, t, options)

# 4. Solve ---------------------------------------------------------------------------------

optimizer = AB.TrajectoryCertificationOptimizer.Optimizer(generator, certifier)
set_attributes!(
    optimizer;
    concrete_problem = planning,
    certifier_problem = normalized_problem(problem, t),
    prepare_trajectory = traj -> ST.normalize_trajectory(traj, t),
)
MOI.optimize!(optimizer)

# 5. Result --------------------------------------------------------------------------------

nominal, result, certified = report("E1", optimizer, certifier)
x̄N = ST.states(nominal)[end]
c, r = LazySets.center(X_T), LazySets.radius_hyperrectangle(X_T)
d = sqrt(sum(abs2, (x̄N .- c) ./ (options.terminal_shrink .* r)))
println(
    "x̄_N: distance to the target centre $(round(d; digits = 3)), terminal ellipsoid centred on ",
    centred_in(x̄N, X_T, options.terminal_shrink) ? "the target box" : "x̄_N",
)
if result !== nothing && !isempty(result.lmi_data.ellipsoids)
    ΩN = ST.denormalize_ellipsoid(result.lmi_data.ellipsoids[end], t)
    println(
        "Ω_N: centre ",
        round.(LazySets.center(ΩN); digits = 4),
        ", half-axes ",
        round.(sqrt.(LA.diag(Matrix(LazySets.shape_matrix(ΩN)))); digits = 4),
        " (target half-widths ",
        round.(r; digits = 4),
        ")",
    )
end
certified && print_initial_box("E1", result.lmi_data.ellipsoids[1], x0, t, (DEG, DEG_S))

# 6. Figure and animation ------------------------------------------------------------------

if FIGURES && nominal !== nothing
    save_figure(e1_figure(problem, result, t, nominal), "fig_e1")
    animation(
        SimplePendulum.system_plot!(; params),
        nominal,
        "e1.mp4";
        xdims = (1, 2),
        udims = (1,),
        Δt,
        fps = 15,
        title = certified ? "Certified pendulum swing-up" : "Pendulum swing-up (nominal)",
    )
end
