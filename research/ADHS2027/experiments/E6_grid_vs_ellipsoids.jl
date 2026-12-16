# E6 — Uniform grid, tube grid and ellipsoidal chain in the maze (Table 1, Fig. 2).
#
#   julia --project=. --threads=auto experiments/E6_grid_vs_ellipsoids.jl
#
# System    car (PathPlanning); x = (x, y, θ), u = (v, δ); certified model: RK4, one substep,
#           Δt = 0.3 s, no disturbance
# X         [0, 4] × [0, 10] × [−π − 0.4, π + 0.4] minus three walls in (x, y),
#           [1, 1.2] × [0, 9], [2.2, 2.4] × [0, 5] and [2.2, 2.4] × [6, 10]
# U         [−1, 1]²; the planner uses |v| ≤ 0.8, |δ| ≤ 0.85
# X_I, X_T  x0 = (0.4, 0.4, 0); [3, 3.6] × [0.3, 0.8], θ bounded by X
# Task      one reach task, three certificates: (a) uniform grid, a growth-bound grid
#           abstraction of X (cells 0.2, inputs 0.3); (b) tube grid, the same abstraction on
#           a tube around a nominal (1 m in (x, y), π/2 in θ); (c) ellipsoidal chain, a
#           backward ellipsoidal chain along that nominal
# Method    nominal: grid abstraction seed → CEM, on RK4 with five substeps; it only guides
#           certification
# Dionysos  UniformGridAbstraction, UniformGridTrajectoryCertifier, MPPI (CEM update),
#           BackwardCertifier, get_closed_loop_trajectory
# Capsule   lib/maze.jl (planner)
# Prints    success, size (states; state–input pairs: cells × inputs for the grids, feedback
#           labels for the chain), planning and certification times; saves fig_e6.pdf (each
#           controller's closed loop from x0)

include(joinpath(@__DIR__, "..", "lib", "setup.jl"))
include(joinpath(@__DIR__, "..", "lib", "helpers.jl"))
include(joinpath(@__DIR__, "..", "lib", "maze.jl"))
include(joinpath(@__DIR__, "..", "lib", "figures.jl"))
include(joinpath(PROBLEMS, "PathPlanning", "path_planning.jl"))

const PLAN_SUBSTEPS = 5  # RK4 substeps of the planner
const CERT_SUBSTEPS = 1  # RK4 substeps of the certificates and closed loops

# 1. Problem -------------------------------------------------------------------------------

problem = PathPlanning.problem(; simple = true)
X, U = problem.system.X, problem.system.U
X_I, X_T = problem.initial_set, problem.target_set
walls = holes(X)
x0 = LazySets.center(X_I)
Δt = 0.3  # s
discrete(p, substeps) = PR.discretize_problem(p, Δt; num_substeps = substeps)
# target with θ bounded by X
X_T_bounded = box_set(SVector(3.0, 0.3, -pi - 0.4), SVector(3.6, 0.8, pi + 0.4))

# 2. Nominal: abstraction seed → CEM -------------------------------------------------------

U_plan = SVector(0.8, 0.85)  # (0.8, 0.85) × U; the margin is left to the feedback
H = 120                      # horizon, steps
planning = with_sets(problem; U = box_set(-U_plan, U_plan))
terminal = central_target(X_T, 0.05)  # within 0.05 m of the target centre

# The nominal, cut where it reaches `terminal` (nothing if the CEM fails).
function plan(; ns = 2000, ni = 500)
    env = maze_env(discrete(planning, PLAN_SUBSTEPS), x0, U_plan; Δt)
    field = build_field(env.boxes, env.domain, planar_box(X_T); h = 0.05)
    seed =
        maze_seed(env, planning, H; hx = 0.20, hu = 0.70, dt = Δt, substeps = PLAN_SUBSTEPS)
    effective(tr) = effective_trajectory(tr, terminal)
    us(tr) = ST.inputs(effective(tr))
    j0(tr) = spatial_objective(env, field, effective(tr); w_clearance = 0.5)
    # Objective: J0 + control variation + soft margin |δ| ≤ 0.8 + centring.
    objective(tr) =
        j0(tr) +
        100.0 * control_variation(us(tr), U_plan) +
        10.0 * sum(u -> max(0.0, abs(u[2]) - 0.8)^2, us(tr)) / H +
        centering(center_distance(effective(tr), planar_center(X_T)))
    run = cem_plan(
        env,
        seed.seed;
        H,
        terminal,
        objective,
        sigma = SVector(0.075, 0.10),
        ns,
        ni,
        elite_frac = 0.01,
        anneal = 0.99,  # σ × 0.99 per iteration
        patience = 50,
        rtol = 1e-3,
        j0,
        max_cost = 85.0,
    )
    τ = stopping_index(run.final, terminal)
    (τ === nothing || !trajectory_admissible(env, effective(run.final), H)) &&
        return nothing
    xs, inputs = [x0], collect(ST.inputs(run.final))[1:τ]
    foreach(u -> push!(xs, env.F(xs[end], u)), inputs)
    return ST.Trajectory(xs; inputs)
end

# 3. Certifiers ----------------------------------------------------------------------------

# Growth-bound grid abstraction, shared by the uniform and the tube grid.
function grid_optimizer()
    opt = MOI.instantiate(AB.UniformGridAbstraction.Optimizer)
    set_attributes!(
        opt;
        state_grid = MP.GridFree(SVector(0.0, 0.0, 0.0), SVector(0.2, 0.2, 0.2)),
        input_grid = MP.GridFree(SVector(0.0, 0.0), SVector(0.3, 0.3)),
        time_step = Δt,
        nsystem = CERT_SUBSTEPS,
        approx_mode = AB.UniformGridAbstraction.GROWTH,
        jacobian_bound = PathPlanning.jacobian_bound(),
    )
    MOI.set(opt, MOI.Silent(), true)
    return opt
end
function solve_uniform()
    opt = grid_optimizer()
    set_attributes!(opt; concrete_problem = problem)
    MOI.optimize!(opt)
    return opt
end

# Tube grid: the abstraction on a tube around `traj`, intersected with X.
function solve_tube(traj)
    certifier = AB.UniformGridTrajectoryCertifier.TrajectoryCertifier(;
        optimizer = grid_optimizer(),
        radius = [1.0, 1.0, π / 2],  # tube radius 1 m in (x, y), π/2 in θ
        incl_mode = MP.INNER,
        enforce_safe_max_step = true,
        handle_system_domain = true,
    )
    AB.set_problem!(certifier, problem)
    AB.set_trajectory!(certifier, traj)
    AB.certify!(certifier)
    return certifier.optimizer
end

t = [8.0, 8.0, 2.8]  # certification frame z = x ./ t
zproblem = normalized_problem(
    PR.OptimalControlProblem(problem.system, X_I, X_T_bounded, nothing, nothing),
    t,
)
function solve_ellipsoid(traj)
    certifier = ellipsoid_certifier(
        problem.system,
        Δt,
        t,
        maze_chain_options(t);
        names = (:xv, :uv, :wv),
        substeps = CERT_SUBSTEPS,
    )
    AB.set_problem!(certifier, zproblem)
    AB.set_trajectory!(certifier, ST.normalize_trajectory(traj, t))
    AB.certify!(certifier)
    return EB.get_result(certifier), AB.get_controller(certifier)
end

# 4. Solve ---------------------------------------------------------------------------------

plan(; ns = 4, ni = 1)  # warm-up
planning_time = @elapsed nominal = plan()
nominal === nothing && error("E6: the CEM gives no admissible nominal")
# Runs `f` once to compile, then once timed.
function timed(f)
    f()
    time = @elapsed value = f()
    return value, time
end
uniform_opt, uniform_time = timed(solve_uniform)
tube_opt, tube_time = timed(() -> solve_tube(nominal))
(ell, controller), ell_time = timed(() -> solve_ellipsoid(nominal))

# 5. Result --------------------------------------------------------------------------------

# Success, cells, inputs, and the closed loop of the grid controller from x0 (at most 400
# steps).
function grid_result(opt)
    attribute(key) = MOI.get(opt, MOI.RawOptimizerAttribute(key))
    success = attribute("success")
    loop =
        success ?
        ST.get_closed_loop_trajectory(
            attribute("discrete_time_system"),
            attribute("concrete_controller"),
            x0,
            400;
            stopping = x -> x ∈ X_T,
        ) : nothing
    abstract_system = attribute("abstract_system")
    cells = SY.get_n_state(SY.get_automaton(abstract_system))
    inputs = SY.get_n_input(abstract_system)
    return (; success, cells, inputs, abstract_system, closed_loop = loop)
end
uniform_grid, tube_grid = grid_result(uniform_opt), grid_result(tube_opt)
ellipsoids = ell.lmi_data.ellipsoids
ell_loop =
    ell.success ?
    chain_closed_loop(discrete(problem, CERT_SUBSTEPS).system, controller, x0, t; U) :
    nothing

println("nominal: $(length(ST.inputs(nominal))) steps")
pairs(g) = "$(g.cells) × $(g.inputs) = $(g.cells * g.inputs)"
@printf(
    "%-19s%-9s%-17s%-23s%s\n",
    "method",
    "success",
    "size",
    "state–input pairs",
    "planning  certif.   total",
)
for (name, success, size, npairs, plan_t, cert_t) in (
    (
        "uniform grid",
        uniform_grid.success,
        "$(uniform_grid.cells) cells",
        pairs(uniform_grid),
        0.0,
        uniform_time,
    ),
    (
        "tube grid",
        tube_grid.success,
        "$(tube_grid.cells) cells",
        pairs(tube_grid),
        planning_time,
        tube_time,
    ),
    (
        "ellipsoidal chain",
        ell.success,
        "$(length(ellipsoids)) ellipsoids",
        # No controller without a certificate: the failure line below gives the step.
        ell.success ? "$(length(controller.kappas)) feedback labels" : "–",
        planning_time,
        ell_time,
    ),
)
    seconds(x) = @sprintf("%.2f s", x)
    @printf(
        "%-19s%-9s%-17s%-23s%-10s%-10s%-10s\n",
        name,
        success,
        size,
        npairs,
        seconds(plan_t),
        seconds(cert_t),
        seconds(plan_t + cert_t),
    )
end
ell.success ||
    println("ellipsoidal chain fails at k = $(ell.failed_k): $(failure_reason(ell))")
ell.success && print_initial_box("E6", ellipsoids[1], x0, t, (CM, CM, DEG))

# 6. Figure --------------------------------------------------------------------------------

FIGURES &&
    e6_figure(uniform_grid, tube_grid, ellipsoids, t, ell_loop, walls, X_T_bounded, x0)
