# The MPPI trajectory generator: iterated open-loop MPPI with elitism, used as a
# one-shot trajectory optimizer on a discrete-time problem. Per iteration:
# pre-draw all noise sequentially (deterministic given the rng, independent of the
# thread schedule), roll out and score the samples in parallel, weight or refit,
# update the nominal, keep the best trajectory seen.

_identity_wrap_state(problem, x) = x

mutable struct TrajectoryGenerator{RNG, FNOISE, FPROJ, FCOST, FWRAP, FOBS} <:
               AbstractTrajectoryGenerator
    # Inputs
    problem::Union{Nothing, PR.ProblemType} # system must be a MS.AbstractDiscreteSystem
    seed_generator::Union{Nothing, AbstractTrajectoryGenerator}
    seed_trajectory::Union{Nothing, ST.Trajectory}

    # Parameters
    rng::RNG
    nstep::Int
    nsamples::Int
    niter::Int
    λ::Float64
    noise::FNOISE          # GaussianMPPINoise or legacy (rng, u, k) -> ε closure
    project_input::FPROJ
    cost::FCOST            # CompositeCost / AbstractCostTerm or legacy (problem, traj) -> J
    wrap_state::FWRAP      # for periodic systems
    hard_constraint::Bool  # freeze rollouts leaving the state set (never truncate)
    violation_penalty::Float64
    ess_target::Union{Nothing, Float64}  # target ESS fraction; nothing = fixed λ
    α::Float64             # IS exploration parameter; α = 1 disables the cross term
    update_rule::Symbol    # :mppi or :cem
    elite_frac::Float64
    anneal::Float64        # per-iteration σ multiplier (structured noise only)
    antithetic::Bool       # mirrored ± noise pairs
    stop_on_success::Bool  # false: keep optimizing the cost after reaching the
    # target — what re-planning needs when the seed already "succeeds" but is
    # not certifiable
    keep_best_sample::Bool # incumbent over seed, means and samples (false: seed and means)
    observer::FOBS         # nothing or a read-only callback, see below

    # Outputs
    trajectory::Union{Nothing, ST.Trajectory}
    success::Bool
    solve_time_sec::Float64
    diagnostics::NamedTuple
end

# `observer = nothing`: optional read-only callback, called at initialization (`it = 0`) and
# after each update with `(; it, u_mean, mean_cost, best_traj, best_source, best_it, costs,
# u_samples, elite)`; `costs`, `u_samples`, `elite` are `nothing` at `it = 0`.
# `best_source` (:seed, :mean or :sample) and `best_it` say where the incumbent comes from.
# It must not mutate its argument or use `gen.rng`. The observer may return `true` to stop;
# any other return value is ignored.
#
# `u_samples` holds the exact projected controls with which each sample was evaluated.
#
# `keep_best_sample = true` turns the elitist incumbent into an archive over seed, means and
# individual samples. It needs no extra random draw and no extra cost evaluation.
function TrajectoryGenerator(;
    rng,
    seed_generator = nothing,
    seed_trajectory = nothing,
    nstep::Integer,
    nsamples::Integer,
    niter::Integer,
    λ::Real = 1.0,
    noise = nothing,
    noise_sampler = nothing,
    project_input,
    cost = nothing,
    trajectory_cost = nothing,
    wrap_state = _identity_wrap_state,
    hard_constraint::Bool = false,
    violation_penalty::Real = 1e6,
    ess_target = nothing,
    α::Real = 1.0,
    update_rule::Symbol = :mppi,
    elite_frac::Real = 0.1,
    anneal::Real = 1.0,
    antithetic::Bool = false,
    stop_on_success::Bool = true,
    keep_best_sample::Bool = false,
    observer = nothing,
)
    noise_model = noise === nothing ? noise_sampler : noise
    noise_model === nothing &&
        error("Provide `noise` (GaussianMPPINoise) or `noise_sampler`.")
    cost_model = cost === nothing ? trajectory_cost : cost
    cost_model === nothing && error("Provide `cost` (cost terms) or `trajectory_cost`.")
    update_rule in (:mppi, :cem) || error("update_rule must be :mppi or :cem.")

    return TrajectoryGenerator{
        typeof(rng),
        typeof(noise_model),
        typeof(project_input),
        typeof(cost_model),
        typeof(wrap_state),
        typeof(observer),
    }(
        nothing,
        seed_generator,
        seed_trajectory,
        rng,
        Int(nstep),
        Int(nsamples),
        Int(niter),
        Float64(λ),
        noise_model,
        project_input,
        cost_model,
        wrap_state,
        hard_constraint,
        Float64(violation_penalty),
        ess_target === nothing ? nothing : Float64(ess_target),
        Float64(α),
        update_rule,
        Float64(elite_frac),
        Float64(anneal),
        antithetic,
        stop_on_success,
        keep_best_sample,
        observer,
        nothing,
        false,
        NaN,
        (;),
    )
end

function set_problem!(gen::TrajectoryGenerator, problem::PR.ProblemType)
    gen.problem = problem

    if gen.seed_generator !== nothing
        set_problem!(gen.seed_generator, problem)
    end

    gen.trajectory = nothing
    gen.success = false
    gen.solve_time_sec = NaN
    gen.diagnostics = (;)

    return gen
end

function set_seed_trajectory!(gen::TrajectoryGenerator, traj::ST.Trajectory)
    gen.seed_trajectory = traj
    return gen
end

get_trajectory(gen::TrajectoryGenerator) = gen.trajectory
get_seed(gen::TrajectoryGenerator) = gen.seed_trajectory
get_success(gen::TrajectoryGenerator) = gen.success
get_solve_time(gen::TrajectoryGenerator) = gen.solve_time_sec
get_diagnostics(gen::TrajectoryGenerator) = gen.diagnostics

function set_horizon!(gen::TrajectoryGenerator, nstep::Int)
    gen.nstep = nstep
    return gen
end

function set_stop_on_success!(gen::TrajectoryGenerator, flag::Bool)
    previous = gen.stop_on_success
    gen.stop_on_success = flag
    return previous
end

# ------------------------------------------------------------
# Cost evaluation (function barrier over the two cost styles)
# ------------------------------------------------------------

_as_composite(c::CompositeCost) = c
_as_composite(t::AbstractCostTerm) = CompositeCost((t,))

function _evaluate_controls(gen, f, X, x0, us, wrapf)
    if gen.cost isa Union{CompositeCost, AbstractCostTerm}
        c, _ = rollout_cost(
            f,
            x0,
            us,
            wrapf,
            _as_composite(gen.cost),
            X,
            gen.hard_constraint,
            gen.violation_penalty,
        )
        return c
    end
    traj, frozen = rollout_trajectory(f, x0, us, wrapf, X, gen.hard_constraint)
    return Float64(gen.cost(gen.problem, traj)) + gen.violation_penalty * frozen
end

# ------------------------------------------------------------
# One update iteration
# ------------------------------------------------------------

function _mppi_update(gen::TrajectoryGenerator, f, X, x0, u_nom, wrapf, rng, σ_scale)
    ns = gen.nsamples
    horizon = length(u_nom)

    # Sequential noise draw: determinism is independent of the thread schedule.
    first_seq = _draw_sequence(gen.noise, rng, u_nom, σ_scale)
    eps = Vector{typeof(first_seq)}(undef, ns)
    eps[1] = first_seq
    for s in 2:ns
        if gen.antithetic && iseven(s)
            eps[s] = [-e for e in eps[s - 1]]
        else
            eps[s] = _draw_sequence(gen.noise, rng, u_nom, σ_scale)
        end
    end

    costs = Vector{Float64}(undef, ns)
    eff = Vector{typeof(first_seq)}(undef, ns)
    keep = gen.observer !== nothing || gen.keep_best_sample
    u_samples = keep ? Vector{typeof(u_nom)}(undef, ns) : nothing
    Threads.@threads for s in 1:ns
        u_roll = [gen.project_input(u_nom[k] + eps[s][k]) for k in 1:horizon]
        u_samples !== nothing && (u_samples[s] = u_roll)
        eff[s] = [u_roll[k] - u_nom[k] for k in 1:horizon]
        costs[s] = _evaluate_controls(gen, f, X, x0, u_roll, wrapf)
    end

    # Importance-sampling correction (structured noise, α < 1): γ·Σₖ ūₖᵀΣ⁻¹εₖ.
    if gen.α < 1.0 && _supports_is_term(gen.noise)
        γ = gen.λ * (1.0 - gen.α)
        for s in 1:ns
            costs[s] += γ * sum(_is_dot(gen.noise, u_nom[k], eff[s][k]) for k in 1:horizon)
        end
    end

    λ_used = gen.ess_target === nothing ? gen.λ : _ess_lambda(costs, gen.ess_target * ns)
    weights, ess, entropy = _softmin_weights(costs, λ_used)

    elite = gen.update_rule === :cem ? _elite_indices(costs, gen.elite_frac) : nothing
    u_new =
        gen.update_rule === :cem ? _cem_new_controls(u_nom, eff, elite, gen.project_input) :
        _mppi_new_controls(u_nom, eff, weights, gen.project_input)

    return u_new,
    (;
        sample_best_cost = minimum(costs),
        ess = ess,
        entropy = entropy,
        λ_used = λ_used,
        costs,
        u_samples,
        elite,
    )
end

# ------------------------------------------------------------
# The elitist outer loop
# ------------------------------------------------------------

function generate!(gen::TrajectoryGenerator)
    _validate!(gen)

    problem = gen.problem

    gen.trajectory = nothing
    gen.success = false
    gen.solve_time_sec = NaN
    gen.diagnostics = (;)

    t0 = time()

    seed = _get_seed_trajectory(gen)
    gen.seed_trajectory = seed

    if seed === nothing
        gen.solve_time_sec = time() - t0
        gen.diagnostics = (; seed_available = false)
        return gen
    end

    isempty(ST.states(seed)) && error("Seed trajectory has no state sequence.")

    f = MS.mapping(problem.system)
    X = MS.stateset(problem.system)
    wrapf = x -> gen.wrap_state(problem, x)
    x0 = first(ST.states(seed))

    u_nom = collect(ST.inputs(seed))
    u_nom = _pad_or_trim_controls(u_nom, gen.nstep)
    u_nom = [gen.project_input(u) for u in u_nom]

    best_traj, _ = rollout_trajectory(f, x0, u_nom, wrapf, X, gen.hard_constraint)
    seed_cost = _evaluate_controls(gen, f, X, x0, u_nom, wrapf)
    best_cost = seed_cost
    best_source, best_it = :seed, 0

    stop =
        gen.observer !== nothing &&
        gen.observer((;
            it = 0,
            u_mean = u_nom,
            mean_cost = seed_cost,
            best_traj,
            best_source,
            best_it,
            costs = nothing,
            u_samples = nothing,
            elite = nothing,
        )) === true

    iterations_done = 0
    last_info = (; sample_best_cost = NaN, ess = NaN, entropy = NaN, λ_used = gen.λ)

    for it in 1:(stop ? 0 : gen.niter)
        iterations_done = it
        σ_scale = gen.anneal^(it - 1)

        u_new, info = _mppi_update(gen, f, X, x0, u_nom, wrapf, gen.rng, σ_scale)
        last_info = info

        cand_cost = _evaluate_controls(gen, f, X, x0, u_new, wrapf)

        u_nom = u_new

        # Archive: the best sample competes first (cost and controls already known).
        if gen.keep_best_sample
            s_best = argmin(info.costs)
            if info.costs[s_best] < best_cost
                best_cost = info.costs[s_best]
                best_traj, _ = rollout_trajectory(
                    f,
                    x0,
                    info.u_samples[s_best],
                    wrapf,
                    X,
                    gen.hard_constraint,
                )
                best_source, best_it = :sample, it
            end
        end
        if cand_cost < best_cost
            best_cost = cand_cost
            best_traj, _ = rollout_trajectory(f, x0, u_new, wrapf, X, gen.hard_constraint)
            best_source, best_it = :mean, it
        end

        stop =
            gen.observer !== nothing &&
            gen.observer((;
                it,
                u_mean = u_nom,
                mean_cost = cand_cost,
                best_traj,
                best_source,
                best_it,
                costs = info.costs,
                u_samples = info.u_samples,
                elite = info.elite,
            )) === true
        stop && break

        if gen.stop_on_success && PR.trajectory_success(problem, best_traj)
            break
        end
    end

    best_traj = truncate_at_target(problem, best_traj)
    gen.trajectory = best_traj
    gen.success = PR.trajectory_success(problem, best_traj)
    gen.solve_time_sec = time() - t0
    gen.diagnostics = (;
        seed_available = true,
        seed_cost = seed_cost,
        best_cost = best_cost,
        final_cost = best_cost,
        last_sample_best_cost = last_info.sample_best_cost,
        ess = last_info.ess,
        weight_entropy = last_info.entropy,
        λ_used = last_info.λ_used,
        iterations = iterations_done,
    )

    return gen
end

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------

function _pad_or_trim_controls(u_seq::AbstractVector, nstep::Int)
    isempty(u_seq) && error("Seed trajectory has no input sequence.")

    length(u_seq) == nstep && return collect(u_seq)
    length(u_seq) > nstep && return collect(u_seq[1:nstep])

    padded = collect(u_seq)
    last_u = padded[end]

    while length(padded) < nstep
        push!(padded, last_u)
    end

    return padded
end

function _get_seed_trajectory(gen::TrajectoryGenerator)
    if gen.seed_trajectory !== nothing
        return gen.seed_trajectory
    end

    if gen.seed_generator !== nothing
        generate!(gen.seed_generator)
        return get_trajectory(gen.seed_generator)
    end

    return nothing
end

# Normalized depth of x inside a box target (min face distance over the half-widths),
# −Inf outside; unions take the best member; non-box members count as depth 0 when
# they contain x (admissible but unranked).
_target_members(S) = S isa LazySets.UnionSetArray ? LazySets.array(S) : (S,)

function _target_depth(x, target_set)
    best = -Inf
    for m in _target_members(target_set)
        if m isa LazySets.AbstractHyperrectangle
            c = LazySets.center(m)
            d = minimum(
                1 - abs(x[i] - c[i]) / LazySets.radius_hyperrectangle(m, i) for
                i in 1:LazySets.dim(m)
            )
            d >= 0 && (best = max(best, d))
        elseif x ∈ m
            best = max(best, 0.0)
        end
    end
    return best
end

# Truncate at the DEEPEST in-target state, not the first hit: a first-hit endpoint
# sits on the target boundary by construction, which starves the certifier's
# terminal seed — the box-centered inscription needs a central endpoint
# (plan.md gap-D / terminal-seed insight).
function truncate_at_target(problem, traj::ST.Trajectory)
    xs = ST.states(traj)
    depths = [_target_depth(x, problem.target_set) for x in xs]
    idx = findfirst(d -> d >= 0, depths)

    idx === nothing && return traj
    best_idx = idx
    for k in (idx + 1):length(xs)
        depths[k] > depths[best_idx] && (best_idx = k)
    end
    best_idx == length(xs) && return traj

    return ST.Trajectory(xs[1:best_idx]; inputs = ST.inputs(traj)[1:(best_idx - 1)])
end

function _validate!(gen::TrajectoryGenerator)
    @assert gen.problem !== nothing "Call set_problem!(gen, problem) first."
    @assert gen.problem.system isa MS.AbstractDiscreteSystem "Should be a discrete-time system."
    @assert gen.nstep >= 1
    @assert gen.nsamples >= 1
    @assert gen.niter >= 1
    @assert gen.λ > 0.0
    @assert 0.0 < gen.α <= 1.0
    @assert 0.0 < gen.elite_frac <= 1.0
    @assert gen.anneal > 0.0
end
