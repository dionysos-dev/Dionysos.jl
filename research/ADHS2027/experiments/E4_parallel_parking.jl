# E4 — Parallel parking of a tractor-trailer between two parked cars (Fig. 5(b)).
#
#   julia --project=. experiments/E4_parallel_parking.jl
#
# System    tractor-trailer (L1 = 2.2, L2 = 2.8, Lc = 0.9 m); x = (x₁, x₂, θ, ϕ): rear axle,
#           heading, hitch angle; u = (v, δ); RK4, one substep, Δt = 0.1 s
# X         [0, 21] × [0, 5.6] × [−π, π] × [−65°, 65°] minus O′ = (O ∪ A) ⊕ [−0.5, 0.5]² in
#           (x₁, x₂): the parked cars O = ([0, 6.3] ∪ [15.3, 21]) × [0, 2.1] and the
#           auxiliary obstacle A = [6.3, 10] × [0, 2.1]
# U         [−5, 5] × [−55°, 55°]; the planner uses 0.6 × U
# X_I       {x0}, x0 = (19.3, 4, 0, 0)
# X_T       [10.6, 12] × [0.5, 1.6] × [−6°, 6°] × [−3°, 3°]
# Task      reverse into the 9 m slot between the cars: one reversal of v
# Method    grid abstraction (seed) → CEM over 10 s (nominal, cut at its first state centred
#           in X_T) → backward ellipsoidal chain (certificate)
# Dionysos  parallel_parking_problem_with_clearance (problems/ArticulatedVehicle),
#           UniformGridAbstraction, OptimizerTrajectoryGenerator, MPPI (CEM update, AR(1)
#           noise, best-sample archive), CompositeTrajectoryGenerator, BackwardCertifier,
#           TrajectoryCertificationOptimizer
# Capsule   SeedHorizon, StopAtCentredCost, DirectionChangeCost, WallClearanceCost
#           (lib/helpers.jl), rig clearance (lib/vehicle.jl)
# Prints    the certification result, the ellipsoid sizes, the rig's clearance to the cars;
#           saves fig_e4.pdf, e4.mp4
#
# The obstacles constrain the rear axle only. The 0.5 m margin (the rig's width) and A (its
# length: the trailer ends 3.7 m behind the axle) are heuristics, not certified.

include(joinpath(@__DIR__, "..", "lib", "setup.jl"))
include(joinpath(@__DIR__, "..", "lib", "helpers.jl"))
include(joinpath(@__DIR__, "..", "lib", "figures.jl"))
include(joinpath(@__DIR__, "..", "lib", "vehicle.jl"))
include(joinpath(PROBLEMS, "ArticulatedVehicle", "articulated_vehicle.jl"))
import .ArticulatedVehicle as AV

# 1. Problem -------------------------------------------------------------------------------

params = AV.parallel_parking_params()
task = AV.parallel_parking_problem_with_clearance()  # X_I = {x0}
problem = task.problem
parked, clearance_box = task.cars, task.auxiliary    # physical size, for the clearance
x0 = LazySets.center(problem.initial_set)
X, X_T = problem.system.X, problem.target_set
Δt = 0.1                                       # s
# 0.6 × U; the margin is left to the feedback
U_plan = 0.6 .* LazySets.high(problem.system.U)
planning = with_sets(problem; U = box_set(-U_plan, U_plan))

# 2. Nominal: abstraction seed → CEM -------------------------------------------------------

abstraction = MOI.instantiate(AB.UniformGridAbstraction.Optimizer)
set_attributes!(
    abstraction;
    concrete_problem = planning,
    # grid centred at x0: the seed starts at x0
    # cells: one step moves more than half a cell
    state_grid = MP.GridFree(x0, SVector(0.5, 0.4, 0.15, 0.1)),
    input_grid = MP.GridFree(SVector(0.0, 0.0), U_plan ./ 3),  # 7 levels per input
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
    anneal = 0.1^(1 / 400),    # σ × 0.1 over 400 iterations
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
            WallClearanceCost(X, 0.3, 1e3),    # 0.3 m off the obstacles
            AB.InputSmoothnessCost(; w_du = 0.5, w_ddu = 0.1),
            # 1e3 per reversal of v
            DirectionChangeCost(; w = 1e3, ε = 0.05 * U_plan[1], allowed = 0),
        ),
    ),
)
generator = AB.CompositeTrajectoryGenerator.TrajectoryGenerator(
    seed,
    # seed re-timed onto 10 s, arc lengths kept
    SeedHorizon(
        cem;
        seconds = 10.0,
        dt = Δt,
        mode = :keep_distance,
        target = X_T,
        shrink = 0.8,
        archive,
    );
    Δt,
    num_substeps = 1,
)

# 3. Certifier: backward ellipsoidal chain -------------------------------------------------

t = [8.0, 8.0, 1.4, 0.7]  # certification frame z = x ./ t
options = EB.ChainOptions(;
    maxδx = 16.0,
    maxδu = 6.0,
    λ = 1e-3,                   # weight of the transition cost
    terminal_shape = nothing,   # ellipsoid inscribed in the target
    terminal_shrink = 1.0,
    linearization_δx = [0.05, 0.05, 0.05, 0.05] ./ t,
    linearization_δu = [0.3, 0.1],
    adaptive_boxes = EB.AdaptiveLinearizationBoxOptions(;
        ΔX_initial = [0.1, 0.1, 0.1, 0.1] ./ t,
        ΔX_min = [0.005, 0.005, 0.005, 0.005] ./ t,
        ΔX_max = [6.0, 6.0, 2.0, 2.0] ./ t,
        ΔU_initial = [0.3, 0.1],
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

nominal, result, certified = report("E4", optimizer, certifier)
if certified
    print_ellipsoid_sizes("E4", result, t)
    # rig (bodies, wheels, hitch) to the physical cars, every Δt/10
    controller = AB.get_controller(certifier)
    gaps = rig_clearances(problem, Δt, x0, nominal, controller, t, parked, params)
    println(
        "E4: rig clearance to the cars: nominal $(round(1000gaps.nominal.d; digits = 1)) mm, ",
        "closed loop from x0 $(round(1000gaps.closed_loop.d; digits = 1)) mm ",
        "($(gaps.closed_loop.part))",
    )
    print_initial_box("E4", result.lmi_data.ellipsoids[1], x0, t, (CM, CM, DEG, DEG))
end

# 6. Figure and animation ------------------------------------------------------------------

# obstacles at physical size: parked cars (solid), clearance box (hatched)
hatch = (; spacing = 0.45, color = :gray25, lw = 0.5)
walls = [
    ("parked cars", parked, OBSTACLE_STYLE),
    (
        "auxiliary obstacle",
        [clearance_box],
        (; color = :white, linecolor = :gray25, lw = 0.6, hatch),
    ),
]
if FIGURES && nominal !== nothing
    street = UT.minus_included(problem.system.X)  # (x₁, x₂) box of X
    fig = vehicle_figure(
        problem,
        result,
        t,
        nominal;
        lims = Tuple((LazySets.low(street, i), LazySets.high(street, i)) for i in 1:2),
        exact_lims = true,
        walls,
        angles_height = 50,
        angles_yticks = [-0.5, 0, 0.5],
    )
    save_figure(fig, "fig_e4")
    # for fig_articulated_parking: (x₁, x₂) frame, obstacles as drawn and as constrained, sets,
    # chain, nominal
    save_figure_data(
        "e4_plane",
        (;
            frame = box2(street),
            walls,
            constrained = [box2(H) for H in holes(X)],
            initial_set = problem.initial_set,
            target_set = X_T,
            ellipsoids = result === nothing ? [] : result.lmi_data.ellipsoids,
            nominal,
            t,
        ),
    )
    rig = rig_plot!(; params, xlims = (-0.5, 22.5), ylims = (-2.0, 7.0))
    frame = vehicle_frame(
        rig,
        problem;
        walls,
        data_legend = (;
            at = (0.3, 6.2),
            row = 0.75,
            col = 0.0,
            swatch = (1.2, 0.45),
            gap = 0.3,
            fontsize = 8,
        ),
        caption = (
            0.0,
            -1.3,
            "The clearance obstacle keeps the trailer off the parked car.",
        ),
    )
    animation(
        frame,
        nominal,
        "e4.mp4";
        xdims = (1, 2),
        udims = (1, 2),
        Δt,
        fps = 12,
        xlabel_state = POSITION_LABELS[1],
        ylabel_state = POSITION_LABELS[2],
        title = certified ? "Certified parallel parking" : "Parallel parking (nominal)",
    )
end
