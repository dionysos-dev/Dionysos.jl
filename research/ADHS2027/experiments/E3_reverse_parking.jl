# E3 — Reverse parking of a tractor-trailer in a dead-end bay (Section 5.3, "reverse
# variant").
#
#   julia --project=. experiments/E3_reverse_parking.jl
#
# System    tractor-trailer (L1 = 1, L2 = 1, Lc = 0.5 m); x = (x₁, x₂, θ, ϕ): rear axle,
#           heading, hitch angle; u = (v, δ); RK4, one substep, Δt = 0.1 s
# X         [−1, 10] × [−1, 9] × [−2π, 2π] × [−50°, 50°] minus two walls in (x₁, x₂),
#           [4, 10] × [−1, 4.7] and [4, 10] × [6, 9]: a bay x₂ ∈ [4.7, 6]
# U         [−5, 5] × [−45°, 45°]; the planner uses (0.6, 0.5) × U
# X_I       {x0}, x0 = 0
# X_T       [6, 8] × [5, 5.75] × [π − 10°, π + 10°] × [−10°, 10°]
# Task      turn in the open area, then back the trailer into the bay: one reversal of v
# Method    grid abstraction (seed) → CEM over 8 s (nominal, cut at its first state centred in
#           X_T) → backward ellipsoidal chain (certificate)
# Dionysos  reverse_parking_problem (problems/ArticulatedVehicle), UniformGridAbstraction,
#           OptimizerTrajectoryGenerator, MPPI (CEM update, AR(1) noise, best-sample
#           archive), CompositeTrajectoryGenerator, BackwardCertifier,
#           TrajectoryCertificationOptimizer
# Capsule   SeedHorizon, StopAtCentredCost, DirectionChangeCost, WallClearanceCost
#           (lib/helpers.jl), rig clearance (lib/vehicle.jl)
# Prints    the certification result, the ellipsoid sizes, the rig's clearance to the walls;
#           saves fig_e3.pdf, e3.mp4
#
# The walls constrain the rear axle only: the tractor body overlaps the lower wall by ≈ 26 cm.

include(joinpath(@__DIR__, "..", "lib", "setup.jl"))
include(joinpath(@__DIR__, "..", "lib", "helpers.jl"))
include(joinpath(@__DIR__, "..", "lib", "figures.jl"))
include(joinpath(@__DIR__, "..", "lib", "vehicle.jl"))
include(joinpath(PROBLEMS, "ArticulatedVehicle", "articulated_vehicle.jl"))
import .ArticulatedVehicle as AV

# 1. Problem -------------------------------------------------------------------------------

problem = AV.reverse_parking_problem()  # X_I = {x0}, x0 = 0
x0 = LazySets.center(problem.initial_set)
X, X_T = problem.system.X, problem.target_set
Δt = 0.1                       # s
U_plan = SVector(3.0, π / 8)   # (0.6, 0.5) × U; the margin is left to the feedback
planning = with_sets(problem; U = box_set(-U_plan, U_plan))

# 2. Nominal: abstraction seed → CEM -------------------------------------------------------

abstraction = MOI.instantiate(AB.UniformGridAbstraction.Optimizer)
set_attributes!(
    abstraction;
    concrete_problem = planning,
    # grid centred at x0: the seed starts at x0
    # cells: one step moves more than half a cell
    state_grid = MP.GridFree(x0, SVector(0.5, 0.5, 0.2, 0.2)),
    input_grid = MP.GridFree(SVector(0.0, 0.0), U_plan ./ 2),  # 5 levels per input
    time_step = Δt,
    nsystem = 1,                                               # one RK4 substep
    approx_mode = AB.UniformGridAbstraction.CENTER_SIMULATION, # a seed, not a certificate
    early_stop = true,
)
MOI.set(abstraction, MOI.Silent(), true)
seed = AB.OptimizerTrajectoryGenerator.TrajectoryGenerator(
    abstraction;
    initial_state = x0,
    concrete = false,
    nstep = 2000,
)
archive = CEMArchive()  # records the CEM incumbent
cem = MPPI.TrajectoryGenerator(;
    rng = MersenneTwister(1),
    nstep = 1,                 # set by SeedHorizon
    nsamples = 2048,
    niter = 400,
    update_rule = :cem,
    elite_frac = 0.05,
    anneal = 0.03^(1 / 400),   # σ × 0.03 over 400 iterations
    keep_best_sample = true,   # incumbent: best sample so far
    observer = archive,
    antithetic = true,
    stop_on_success = false,   # keep improving once the target is reached
    # correlated in time: smooth samples
    noise = MPPI.AR1GaussianMPPINoise(0.1 .* U_plan, 0.9),
    project_input = u -> clamp.(u, -U_plan, U_plan),
    cost = AB.CompositeCost(
        StopAtCentredCost(  # costs up to the first state centred in X_T
            X_T,
            0.8,
            AB.DomainPenaltyCost(X; w = 1e7),  # leaving X ranks worst
            AB.TerminalPullCost(               # end near the target centre
                collect(LazySets.center(X_T)),
                collect(LazySets.radius_hyperrectangle(X_T));
                w = 1e3,
            ),
            WallClearanceCost(X, 0.3, 1e3),    # 0.3 m off the walls
            AB.InputSmoothnessCost(; w_du = 0.5, w_ddu = 0.1),
            # one reversal of v allowed
            DirectionChangeCost(; w = 1e3, ε = 0.05 * U_plan[1], allowed = 1),
        ),
    ),
)
generator = AB.CompositeTrajectoryGenerator.TrajectoryGenerator(
    seed,
    # seed stretched onto 8 s
    SeedHorizon(
        cem;
        seconds = 8.0,
        dt = Δt,
        mode = :stretch,
        target = X_T,
        shrink = 0.8,
        archive,
    );
    Δt,
    num_substeps = 1,
)

# 3. Certifier: backward ellipsoidal chain -------------------------------------------------

t = [8.0, 8.0, 1.4, 0.4]  # certification frame z = x ./ t
options = EB.ChainOptions(;
    maxδx = 8.0,
    maxδu = 3.0,
    λ = 1e-4,                   # weight of the transition cost
    terminal_shape = nothing,   # ellipsoid inscribed in the target
    terminal_shrink = 1.0,
    linearization_δx = [0.05, 0.05, 0.05, 0.05] ./ t,
    linearization_δu = [0.3, 0.1],
    adaptive_boxes = EB.AdaptiveLinearizationBoxOptions(;
        ΔX_initial = [0.1, 0.1, 0.1, 0.1] ./ t,
        ΔX_min = [0.0025, 0.0025, 0.0025, 0.0025] ./ t,
        ΔX_max = [6.0, 6.0, 2.0, 2.0] ./ t,
        ΔU_initial = [0.15, 0.05],
        ΔU_min = [0.03, 0.01],
        ΔU_max = [2.0, 0.5],
        search_scales = [1.0, 2.0, 4.0, 8.0, 16.0],  # box scales tried at each step
        objective = :max_volume,                     # largest ellipsoid over the scales
    ),
    objective = :maximin,       # maximize the smallest semi-axis
    remainder_model = :vertices,
    two_step_rescue = false,
    domain_cap = true,          # boxes within the outer box of X
    check_state_domain = true,  # every ellipsoid inside X
    check_terminal = true,      # terminal ellipsoid inside the target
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

nominal, result, certified = report("E3", optimizer, certifier)
if certified
    print_ellipsoid_sizes("E3", result, t)
    # rig (bodies, wheels, hitch) to the physical walls, every Δt/10; < 0: overlap
    walls = AV.parking_obstacles()
    controller = AB.get_controller(certifier)
    gaps =
        rig_clearances(problem, Δt, x0, nominal, controller, t, walls, AV.parking_params())
    print_wall_clearances("E3", gaps, walls, X_T)
    print_initial_box("E3", result.lmi_data.ellipsoids[1], x0, t, (CM, CM, DEG, DEG))
end

# 6. Figure and animation ------------------------------------------------------------------

if FIGURES && nominal !== nothing
    fig = vehicle_figure(problem, result, t, nominal; lims = ((-1.0, 10.0), (-1.0, 9.0)))
    save_figure(fig, "fig_e3")
    rig = rig_plot!(;
        params = AV.parking_params(),
        obstacles2d = AV.parking_obstacles(),  # physical walls
        xlims = (-4.0, 10.5),
        ylims = (-2.0, 9.5),
    )
    animation(
        vehicle_frame(rig, problem),
        nominal,
        "e3.mp4";
        xdims = (1, 2),
        udims = (1, 2),
        Δt,
        fps = 12,
        xlabel_state = POSITION_LABELS[1],
        ylabel_state = POSITION_LABELS[2],
        title = certified ? "Certified for the axle point; the body overlaps the wall" :
                "Reverse parking (nominal)",
    )
end
