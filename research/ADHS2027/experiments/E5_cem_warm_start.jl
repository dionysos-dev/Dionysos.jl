# E5 — Cold-start versus abstraction-guided CEM in a maze (Table 2).
#
#   julia --project=. experiments/E5_cem_warm_start.jl                   # rng seed 1
#   E5_VALIDATION=1 julia --project=. experiments/E5_cem_warm_start.jl   # rng seeds 2–11
#   E5_SEEDS=1 julia --project=. experiments/E5_cem_warm_start.jl        # rng seeds 1–50, table
#   E5_DIAGNOSTIC=1 julia --project=. experiments/E5_cem_warm_start.jl   # rng seeds 1–50, 50 its
#
# System    car (PathPlanning); x = (x, y, θ), u = (v, δ); RK4, five substeps, Δt = 0.3 s
# X         [0, 4] × [0, 10] × [−π − 0.4, π + 0.4] minus three walls in (x, y),
#           [1, 1.2] × [0, 9], [2.2, 2.4] × [0, 5] and [2.2, 2.4] × [6, 10]
# U         [−1, 1]²; the planner uses |v| ≤ 0.8
# X_I, X_T  x0 = (0.4, 0.4, 0); [3, 3.6] × [0.3, 0.8], any θ
# Task      reach X_T within 120 steps without collision; no certification
# Method    one CEM (2000 samples, at most 500 iterations), three runs: zero seed with
#           σ = (0.075, 0.10); abstraction seed, same σ; zero seed with σ = (0.30, 0.40).
#           With E5_SEEDS=1 a fourth: abstraction seed, σ = (0.30, 0.40). All runs minimize
#           J0 (geodesic distance to X_T, clearance, input variation)
# Dionysos  UniformGridAbstraction (seed: its controller replayed on the model), MPPI (CEM
#           update, best-sample archive, observer)
# Capsule   lib/maze.jl: seed replay, geodesic field and J0, admissible archive, stopping rule
# Prints    per run: iterations, J0, admissibility, first quality iteration, time; saves
#           fig_e5_progress.pdf, fig_e5_quality.pdf, e5.mp4 (not in validation mode); with
#           E5_SEEDS=1 no figure, then Table 2; with E5_DIAGNOSTIC=1 no figure, the four
#           runs stopped after 50 iterations, and per run and iteration the collision-free
#           and admissible samples and the CEM mean, as a table also saved to
#           results/e5_diagnostic.txt
#
# Times are measured after a warm-up; the abstraction's time counts for the guided run.

include(joinpath(@__DIR__, "..", "lib", "setup.jl"))
include(joinpath(@__DIR__, "..", "lib", "helpers.jl"))
include(joinpath(@__DIR__, "..", "lib", "maze.jl"))
include(joinpath(@__DIR__, "..", "lib", "figures.jl"))
include(joinpath(PROBLEMS, "PathPlanning", "path_planning.jl"))

# 1. Problem -------------------------------------------------------------------------------

problem = PathPlanning.problem(; simple = true)
X_I, X_T = problem.initial_set, problem.target_set
x0 = LazySets.center(X_I)
Δt = 0.3                    # s
U_plan = SVector(0.8, 1.0)  # planned (v, δ) bounds
H = 120                     # horizon, steps
planning = with_sets(problem; U = box_set(-U_plan, U_plan))
# The walls inflated by the collision margin, and the geodesic field to the target.
geometry() = (
    env = maze_env(PR.discretize_problem(planning, Δt; num_substeps = 5), x0, U_plan; Δt);
    (env, build_field(env.boxes, env.domain, planar_box(X_T); h = 0.05))
)

# 2. Planner -------------------------------------------------------------------------------

terminal = central_target(X_T, 0.05)  # within 0.05 m of the target centre
effective(tr) = effective_trajectory(tr, terminal)
j0(field, tr) = spatial_objective(env, field, effective(tr); w_clearance = 0.2)
distance(tr) = center_distance(effective(tr), planar_center(X_T))
objective(field, tr) = j0(field, tr) + centering(distance(tr))

hx, hu = 0.20, 0.70  # abstraction cells and inputs
zero_seed() = padded_seed(env.F, [x0], SVector{2, Float64}[], H)
warm_seed() = maze_seed(env, planning, H; hx, hu, dt = Δt, substeps = 5)

# Everything the figures need about a trajectory, as plain arrays.
function pack(tr)
    tr = effective(tr)
    xs = ST.states(tr)
    return (;
        x = reduce(hcat, xs),
        u = reduce(hcat, ST.inputs(tr)),
        clearance = [clearance(env, x) for x in xs],
    )
end
function quality(field, tr)
    tr = effective(tr)
    τ = stopping_index(tr, terminal)
    cost = j0(field, tr)
    return (;
        admissible = trajectory_admissible(env, tr, H),
        cost,
        objective_cost = cost + centering(distance(tr)),
        center_distance = distance(tr),
        stopping_index = τ,
        center_reached = τ !== nothing,
        target_reached = any(x -> x in X_T, ST.states(tr)),
        duration = (τ === nothing ? H : τ) * Δt,
        min_clearance = minimum(x -> clearance(env, x), ST.states(tr)),
        smoothness = control_variation(ST.inputs(tr), U_plan),
    )
end
meets(q) =
    q.admissible &&
    q.cost <= QUALITY.max_cost &&
    q.min_clearance >= QUALITY.min_clearance &&
    q.smoothness <= QUALITY.max_variation

const MAX_ITERATIONS = 500  # CEM iterations at most
# iterations of the animation
frame_its = unique(round.(Int, range(1, MAX_ITERATIONS; length = 120)))

# One CEM run from `seed`: the archive cost per iteration, snapshots, and if `capture` every
# retained trajectory and the population of the animation's iterations. `init` is the timed
# initialization of the seed, counted in the total. `record(p)`, if given, also sees every
# iteration; `iterations` caps the run.
function run_cem(
    field,
    seed,
    sigma,
    name,
    rng_seed,
    init;
    warmup = false,
    capture = false,
    iterations = MAX_ITERATIONS,
    record = nothing,
)
    overhead = common.time + init.time
    ns, ni = warmup ? (4, 1) : (2000, iterations)
    history, snapshots, frames, timeline = [], [], [], []
    first_quality = nothing
    recording_seconds = 0.0
    # records each iteration; its own time is subtracted from the timings
    observe = function (p, retained, best_adm, elapsed, stop)
        started = time_ns()
        cem_seconds = elapsed() - recording_seconds
        record === nothing || record(p)
        q = quality(field, retained)
        first_quality === nothing && meets(q) && (first_quality = p.it)
        cost = best_adm === nothing ? NaN : best_adm[1]
        push!(
            history,
            (;
                p.it,
                admissible_objective_cost = cost,
                admissible_cost = q.admissible ? q.cost : NaN,
                total_seconds = overhead + cem_seconds,
            ),
        )
        last_it = stop || p.it == ni
        (p.it in (0, 30, 100, 250, 500) || last_it) &&
            push!(snapshots, (; p.it, retained = deepcopy(retained), q.admissible))
        capture && push!(timeline, (; p.it, retained = deepcopy(retained)))
        if capture && p.it > 0 && (p.it in frame_its || last_it)
            ids = sort!(union(collect(1:min(30, ns)), p.elite))
            push!(
                frames,
                (;
                    p.it,
                    population = [
                        (; i, elite = i in p.elite, u = deepcopy(p.u_samples[i])) for
                        i in ids
                    ],
                ),
            )
        end
        return recording_seconds += (time_ns() - started) / 1e9
    end
    run = cem_plan(
        env,
        effective(seed);
        H,
        terminal,
        objective = tr -> objective(field, tr),
        sigma,
        ns,
        ni,
        elite_frac = 0.01,
        anneal = 0.99,  # σ × 0.99 per iteration
        patience = 50,
        rtol = 1e-3,
        rng_seed,
        j0 = tr -> j0(field, tr),
        max_cost = QUALITY.max_cost,
        observe,
    )
    q = quality(field, run.final)
    timing_valid = run.timing_valid && common.compile_time == 0 && init.compile_time == 0
    summary = (;
        name,
        sigma,
        run.iterations,
        run.stop_reason,
        q...,
        first_quality,
        total_seconds = overhead + run.seconds - recording_seconds,
        recording_seconds,
        initialization_seconds = overhead,
        timing_valid,
    )
    population(f) = map(f.population) do s
        tr = effective(simulate(env, s.u))
        return (;
            s.elite,
            colliding = collisions(env, ST.states(tr)) > 0,
            x = reduce(hcat, ST.states(tr)),
        )
    end
    return (;
        summary,
        history,
        initial = pack(seed),
        final = pack(run.final),
        snapshots = [
            (; s.it, retained = pack(s.retained), s.admissible) for s in snapshots
        ],
        frames = [(; f.it, population = population(f)) for f in frames],
        timeline = [(; s.it, retained = pack(s.retained)) for s in timeline],
    )
end

# 3. Runs ----------------------------------------------------------------------------------

validation = get(ENV, "E5_VALIDATION", "0") == "1"
seeds = !validation && get(ENV, "E5_SEEDS", "0") == "1"  # data only, no capture
diagnostic = !validation && !seeds && get(ENV, "E5_DIAGNOSTIC", "0") == "1"
rng_seeds = validation ? (2:11) : (seeds || diagnostic) ? (1:50) : (1:1)
env, field = geometry()  # warm-up, not timed
zero_seed(), warm_seed()
common = @timed geometry()
env, field = common.value
cold = @timed zero_seed()
warm = @timed warm_seed()
warm.value === nothing && error("E5: the abstraction has no controller")
trajectory_admissible(env, effective(warm.value.seed), H) ||
    error("E5: the warm seed is not admissible")
# name, seed, its timed initialization, σ; in the figures :cold_local and :cold_global are
# "CEM cold start", :warm_local "CEM warm start"; E5_SEEDS and E5_DIAGNOSTIC add :warm_global
runs = (
    (:cold_local, cold.value, cold, SVector(0.075, 0.10)),
    (:warm_local, warm.value.seed, warm, SVector(0.075, 0.10)),
    (:cold_global, cold.value, cold, SVector(0.30, 0.40)),
)
(seeds || diagnostic) &&
    (runs = (runs..., (:warm_global, warm.value.seed, warm, SVector(0.30, 0.40))))
for (name, seed, init, σ) in runs  # warm-up, not timed
    run_cem(
        field,
        seed,
        σ,
        name,
        1,
        init;
        warmup = true,
        capture = !seeds && !diagnostic && ANIMATIONS,
    )
end
results = []
for rng_seed in (diagnostic ? () : rng_seeds), (name, seed, init, σ) in runs
    r = run_cem(
        field,
        seed,
        σ,
        name,
        rng_seed,
        init;
        capture = !validation && !seeds && ANIMATIONS,
    )
    push!(results, r)
    s = r.summary
    println(
        "E5 $name (rng $rng_seed): $(s.iterations) iterations, $(s.stop_reason), J0 = $(s.cost), ",
        "admissible = $(s.admissible), first quality at $(something(s.first_quality, "--")), $(round(s.total_seconds; digits = 1)) s",
    )
end

# 4. Result --------------------------------------------------------------------------------

sym = warm.value.sym
planar_cells =
    unique([SVector{2}(SY.get_concrete_state(sym, q)[1:2]) for q in 1:SY.get_n_state(sym)])
data = (;
    H,
    abstraction_seconds = warm.time,
    dt = Δt,
    HX = hx,
    HU = hu,
    geometry = (;
        env.walls,
        env.domain,
        initial = x0,
        target = (LazySets.low(X_T), LazySets.high(X_T)),
    ),
    abstraction = (;
        trajectory = pack(warm.value.seed),
        warm.value.steps,
        warm.value.cells,
        planar_cells,
    ),
    results,
)
# The archive cost of a run per iteration; NaN (no feasible trajectory yet) counts as +∞.
archive(r) = [
    isnan(h.admissible_objective_cost) ? Inf : h.admissible_objective_cost for
    h in r.history
]
initial_cost(r) = first(archive(r))
final_cost(r) = last(archive(r))
# success: a feasible trajectory better than the initialization
success(r) = final_cost(r) < initial_cost(r)
first_feasible(r) = r.history[findfirst(isfinite, archive(r))].it

# Prints Table 2 over `results` (rng seeds `rng_seeds`), then the first
# feasible iteration of cold σ_high and the times (these depend on the machine).
function seeds_table(results, rng_seeds, abstraction_seconds)
    labels = (;
        cold_local = "cold σ_low",
        cold_global = "cold σ_high",
        warm_local = "warm σ_low",
        warm_global = "warm σ_high",
    )
    of(name) = [r for r in results if r.summary.name == name]
    span(xs, f) = isempty(xs) ? "–" : join(unique(f.(extrema(xs))), "–")
    cell(name) =
        rpad("$(count(success, of(name)))/$(length(of(name)))", 9) *
        rpad(span(filter(isfinite, final_cost.(of(name))), c -> @sprintf("%.2f", c)), 17)
    title = "E5 seeds $(first(rng_seeds))–$(last(rng_seeds))"
    println(rpad(title, 23), rpad("σ_low", 26), "σ_high")
    println(" "^23, "success  final cost       success  final cost")
    println(rpad("cold", 23), cell(:cold_local), rstrip(cell(:cold_global)))
    println(rpad("warm", 23), cell(:warm_local), rstrip(cell(:warm_global)))
    feasible = [first_feasible(r) for r in of(:cold_global) if any(isfinite, archive(r))]
    println("cold σ_high: first feasible iteration ", span(feasible, string))
    cem(r) = r.summary.total_seconds - r.summary.initialization_seconds
    times = [
        @sprintf("%s %.1f s", l, Statistics.median(cem.(of(n)))) for (n, l) in pairs(labels)
    ]
    return println(
        @sprintf("abstraction %.2f s; median CEM time per run: ", abstraction_seconds),
        join(times, ", "),
    )
end
seeds && seeds_table(results, rng_seeds, data.abstraction_seconds)

# 5. Diagnostic (E5_DIAGNOSTIC=1) ---------------------------------------------------------

const DIAGNOSTIC_ITERATIONS = 50  # σ depends on the iteration only: as in the full runs

# Per iteration ≥ 1: the fractions of collision-free and of admissible samples (effective
# rollouts, admissible as for the archive), and the admissibility and colliding steps of the
# CEM mean after the update. `check`: compares p.costs .< 1e9 with the explicit collision
# count at iteration 1.
function diagnostic_recorder(rows; check = false)
    return function (p)
        p.it == 0 && return nothing
        n = length(p.costs)
        free = p.costs .< 1e9  # J0 counts 1e9 per colliding step
        if check && p.it == 1
            explicit = Vector{Bool}(undef, n)
            Threads.@threads for i in 1:n
                xs = ST.states(effective(simulate(env, p.u_samples[i])))
                explicit[i] = collisions(env, xs) == 0
            end
            explicit == free ||
                error("E5 diagnostic: p.costs .< 1e9 differs from the collision count")
        end
        admissible = zeros(Bool, n)  # collision-free first: simulate those only
        Threads.@threads for i in findall(free)
            tr = effective(simulate(env, p.u_samples[i]))
            admissible[i] = trajectory_admissible(env, tr, H)
        end
        mean = effective(simulate(env, p.u_mean))
        push!(
            rows,
            (;
                p.it,
                free = count(free) / n,
                admissible = count(admissible) / n,
                mean_admissible = trajectory_admissible(env, mean, H),
                mean_collisions = collisions(env, ST.states(mean)),
            ),
        )
        return nothing
    end
end

# Prints the diagnostic table over `diagnosis` (name => one row list per rng seed) and saves
# it to results/e5_diagnostic.txt.
function diagnostic_table(diagnosis, rng_seeds)
    labels = (;
        cold_local = "cold σ_low",
        warm_local = "warm σ_low",
        cold_global = "cold σ_high",
        warm_global = "warm σ_high",
    )
    pct(x) = @sprintf("%.1f", 100x)
    stat(xs) = "$(pct(Statistics.mean(xs))) ($(pct(minimum(xs)))–$(pct(maximum(xs))))"
    out = IOBuffer()
    println(
        out,
        "E5 diagnostic, rng seeds $(first(rng_seeds))–$(last(rng_seeds)), CEM iterations ",
        "1–$DIAGNOSTIC_ITERATIONS; % of the 2000 samples: mean over seeds (min–max)",
    )
    println(
        out,
        rpad("", 13),
        rpad("collision-free samples", 40),
        rpad("admissible samples", 40),
        "seeds with admissible mean",
    )
    println(
        out,
        rpad("", 13),
        rpad("it 1", 20),
        rpad("it 1–50", 20),
        rpad("it 1", 20),
        rpad("it 1–50", 20),
        "it 1   it 10  it 50",
    )
    for name in keys(labels)
        rows = diagnosis[name]
        at(k, f) = [f(r[k]) for r in rows]
        avg(f) = [Statistics.mean(f.(r)) for r in rows]
        seeds_ok(k) = rpad("$(count(at(k, x -> x.mean_admissible)))/$(length(rows))", 7)
        println(
            out,
            rpad(labels[name], 13),
            rpad(stat(at(1, x -> x.free)), 20),
            rpad(stat(avg(x -> x.free)), 20),
            rpad(stat(at(1, x -> x.admissible)), 20),
            rpad(stat(avg(x -> x.admissible)), 20),
            seeds_ok(1),
            seeds_ok(10),
            rstrip(seeds_ok(50)),
        )
    end
    for name in (:warm_local, :warm_global)
        rows = diagnosis[name]
        first_bad = [findfirst(x -> !x.mean_admissible, r) for r in rows]
        bad = [rows[i][k].it for (i, k) in enumerate(first_bad) if k !== nothing]
        span =
            isempty(bad) ? "–" :
            "median $(Statistics.median(bad)) ($(minimum(bad))–$(maximum(bad)))"
        println(
            out,
            "$(labels[name]): first iteration with an inadmissible mean: $span, in ",
            "$(length(bad))/$(length(rows)) seeds; colliding steps of the mean at it 1, 10, 50: ",
            "median ",
            join(
                [
                    Statistics.median([r[k].mean_collisions for r in rows]) for
                    k in (1, 10, 50)
                ],
                ", ",
            ),
        )
    end
    table = String(take!(out))
    print(table)
    write(joinpath(RESULTS, "e5_diagnostic.txt"), table)
    return table
end

if diagnostic
    diagnosis = Dict(name => [] for (name, _, _, _) in runs)
    archives = Dict()  # archive costs of iterations 0–50, rng seed 1
    for rng_seed in rng_seeds
        seconds = @elapsed for (name, seed, init, σ) in runs
            rows = []
            r = run_cem(
                field,
                seed,
                σ,
                name,
                rng_seed,
                init;
                iterations = DIAGNOSTIC_ITERATIONS,
                record = diagnostic_recorder(rows; check = rng_seed == 1),
            )
            length(rows) == DIAGNOSTIC_ITERATIONS ||
                error("E5 diagnostic: run stopped early")
            push!(diagnosis[name], rows)
            rng_seed == 1 && (archives[name] = archive(r))
        end
        # estimate: the other seeds, then four full runs (500 iterations) of rng seed 1
        rng_seed == 1 && @printf(
            "E5 diagnostic: rng seed 1 took %.0f s; estimated total %.0f min\n",
            seconds,
            (length(rng_seeds) * seconds + 10 * seconds) / 60
        )
    end
    diagnostic_table(diagnosis, rng_seeds)
    # bit-for-bit: iterations 0–50 of rng seed 1 as in a full run
    same = map(runs) do (name, seed, init, σ)
        full = archive(run_cem(field, seed, σ, name, 1, init))
        return isequal(full[1:(DIAGNOSTIC_ITERATIONS + 1)], archives[name])
    end
    println(
        "E5 diagnostic: archive costs of iterations 0–$DIAGNOSTIC_ITERATIONS equal a full run ",
        "(rng seed 1): ",
        join(["$name $ok" for ((name, _, _, _), ok) in zip(runs, same)], ", "),
    )
    all(same) || error("E5 diagnostic: the capped runs differ from the full runs")
end

# 6. Figures and animation -----------------------------------------------------------------

if FIGURES && !validation && !seeds && !diagnostic
    e5_progress(data)
    e5_quality(data)
    e5_animation(data)
end
