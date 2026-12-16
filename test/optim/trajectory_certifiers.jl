module TestMain

import Dionysos
include(joinpath(dirname(dirname(pathof(Dionysos))), "test", "testsetup.jl"))

import LazySets
import LinearAlgebra as LA
import MathOptInterface as MOI
using Symbolics
import Clarabel
using Random

include("../../problems/Integrator/integrator.jl")

const EB = AB.EllipsoidalTrajectoryCertifier

# Contract test for the trajectory certifiers. Builds a tiny reach trajectory with the
# optimizer-based generator, then certifies it with both the uniform-grid certifier and
# the ellipsoidal backward certifier. Adapted from the certification case-study script.
@testset "trajectory certifiers" begin
    Δt = 0.3
    _X_ = LazySets.Hyperrectangle(; low = SVector(-2.0, -2.0), high = SVector(4.0, 4.0))
    _U_ = LazySets.Hyperrectangle(; low = SVector(-1.0, -1.0), high = SVector(1.0, 1.0))
    concrete_system = Integrator.system(; _X_ = _X_, _U_ = _U_)
    jacobian_bound = Integrator.jacobian_bound()

    build_optimizer = function ()
        opt = MOI.instantiate(AB.UniformGridAbstraction.Optimizer)
        MOI.set(
            opt,
            MOI.RawOptimizerAttribute("concrete_problem"),
            PR.AlternatingSimulationProblem(concrete_system, concrete_system.X),
        )
        MOI.set(
            opt,
            MOI.RawOptimizerAttribute("state_grid"),
            MP.GridFree(SVector(-2.0, -2.0), SVector(0.2, 0.2)),
        )
        MOI.set(
            opt,
            MOI.RawOptimizerAttribute("input_grid"),
            MP.GridFree(SVector(-1.0, -1.0), SVector(0.5, 0.5)),
        )
        MOI.set(opt, MOI.RawOptimizerAttribute("time_step"), Δt)
        MOI.set(
            opt,
            MOI.RawOptimizerAttribute("approx_mode"),
            AB.UniformGridAbstraction.GROWTH,
        )
        MOI.set(opt, MOI.RawOptimizerAttribute("jacobian_bound"), jacobian_bound)
        MOI.set(opt, MOI.RawOptimizerAttribute("n_samples"), 1)
        MOI.set(opt, MOI.Silent(), true)
        MOI.optimize!(opt)
        return opt
    end

    _I_ = LazySets.Hyperrectangle(; low = SVector(-1.7, -1.7), high = SVector(-1.6, -1.6))
    target_set = UT.set_union([
        LazySets.Hyperrectangle(; low = SVector(-1.0, 3.0), high = SVector(-0.3, 3.7)),
        LazySets.Hyperrectangle(; low = SVector(1.0, 2.0), high = SVector(3.0, 3.7)),
    ])
    concrete_problem =
        PR.OptimalControlProblem(concrete_system, _I_, target_set, nothing, nothing, 20)

    # A reach trajectory to certify.
    optimizer = build_optimizer()
    gen = AB.OptimizerTrajectoryGenerator.TrajectoryGenerator(
        optimizer;
        initial_state = SVector(-1.65, -1.65),
        concrete = false,
        nstep = 20,
    )
    AB.set_problem!(gen, concrete_problem)
    AB.generate!(gen)
    traj = AB.get_trajectory(gen)
    @test traj !== nothing

    # 1) Uniform-grid trajectory certifier: builds a tube around the trajectory and
    #    re-synthesizes on the restricted region.
    ug_optimizer = build_optimizer()
    ug_cert = AB.UniformGridTrajectoryCertifier.TrajectoryCertifier(;
        optimizer = ug_optimizer,
        radius = 0.3,
        n_between = 0,
    )
    AB.set_problem!(ug_cert, concrete_problem)
    AB.set_trajectory!(ug_cert, traj)
    AB.certify!(ug_cert)
    @test AB.get_success(ug_cert) isa Bool
    @test AB.get_solve_time(ug_cert) >= 0.0

    # 2) Ellipsoidal backward certifier: SDP-based tube certification.
    Symbolics.@variables x[1:2]
    Symbolics.@variables u[1:2]
    Symbolics.@variables w[1:2]
    fsymbolic = [x[1] + Δt * (u[1] + w[1]), x[2] + Δt * (u[2] + w[2])]
    Wformat = LazySets.Hyperrectangle(; low = SVector(0.0, 0.0), high = SVector(0.0, 0.0))
    provider = ST.SymbolicAffineApproximationProvider(
        fsymbolic,
        collect(x),
        collect(u),
        collect(w),
        [0.0, 0.0],
        ST.format_input_set(_U_),
        ST.format_noise_set(Wformat),
    )
    adaptive_opts = EB.AdaptiveLinearizationBoxOptions(;
        enabled = false,
        ΔX_initial = [0.2, 0.2],
        ΔX_min = [0.01, 0.01],
        ΔX_max = [1.0, 1.0],
        ΔU_initial = [0.5, 0.5],
        ΔU_min = [0.01, 0.01],
        ΔU_max = [1.0, 1.0],
        growth = 2.0,
        max_iters = 1,
    )
    ellip_opts = EB.ChainOptions(;
        maxδx = 30,
        maxδu = 1.0,
        λ = 0.05,
        terminal_shape = Matrix{Float64}(LA.I, 2, 2) * 0.5^2,
        linearization_δx = [0.2, 0.2],
        linearization_δu = [0.5, 0.5],
        adaptive_boxes = adaptive_opts,
        objective = :trace,
    )
    eb_cert = EB.BackwardCertifier(provider, Clarabel.Optimizer, ellip_opts)
    AB.set_problem!(eb_cert, concrete_problem)
    AB.set_trajectory!(eb_cert, traj)
    AB.certify!(eb_cert)
    @test AB.get_success(eb_cert) isa Bool
    @test EB.get_result(eb_cert) !== nothing

    # 2b) Ellipsoidal forward certifier: propagate the tube from a small entry
    #     ellipsoid along the same trajectory (exactly affine dynamics, so the
    #     remainder is zero and per-step certification must go through).
    fwd_opts = EB.ForwardOptions(;
        maxδu = 1.0,
        linearization_δu = [0.5, 0.5],
        entry_shape = Matrix{Float64}(LA.I, 2, 2) * 0.05^2,
        target_mode = :free,
        q_min = 1e-8,
        q_max = 1e4,
    )
    fw_cert = EB.ForwardCertifier(provider, Clarabel.Optimizer, fwd_opts)
    AB.set_problem!(fw_cert, concrete_problem)
    AB.set_trajectory!(fw_cert, traj)
    AB.certify!(fw_cert)
    fw_res = EB.get_result(fw_cert)
    @test AB.get_success(fw_cert) isa Bool
    @test fw_res !== nothing
    # With a user-supplied entry_shape the coverage is REAL, not assumed: this
    # 0.05-radius entry provably does not cover the 0.05-half-width initial box
    # (half-diagonal ≈ 0.0707), so the margin must exceed 1.
    @test fw_res.initial_coverage isa Float64
    @test fw_res.initial_coverage > 1.0
    @test length(fw_res.lmi_data.ellipsoids) == length(ST.states(traj)) ||
          fw_res.failed_k !== nothing

    # 2c) Bidirectional handoff: certified as soon as the forward tube at some
    #     state is contained in the backward funnel there; on success the spliced
    #     funnel controller covers the whole horizon.
    bi_fw = EB.ForwardCertifier(provider, Clarabel.Optimizer, fwd_opts)
    bi_bw = EB.BackwardCertifier(provider, Clarabel.Optimizer, ellip_opts)
    handoff = EB.bidirectional_certify!(bi_fw, bi_bw, concrete_problem, traj)
    @test handoff.success isa Bool
    @test handoff.forward_result !== nothing
    @test handoff.backward_result !== nothing
    if handoff.success
        @test handoff.controller isa ST.FunnelController
        @test 1 <= handoff.k_handoff <= length(ST.states(traj))
    end

    # 3) Combined trajectory-generation + certification optimizer: a composite generator
    #    (optimizer seed refined by MPPI) feeding the certifier, driven through MOI.
    discrete_problem = PR.discretize_problem(concrete_problem, Δt)
    mppi_gen = AB.MPPITrajectoryGenerator.TrajectoryGenerator(;
        rng = Random.MersenneTwister(0),
        seed_trajectory = traj,
        nstep = 20,
        nsamples = 40,
        niter = 3,
        λ = 1.0,
        noise_sampler = (rng, u, k) -> SVector(0.3 * randn(rng), 0.3 * randn(rng)),
        project_input = u -> SVector(clamp(u[1], -1.0, 1.0), clamp(u[2], -1.0, 1.0)),
        trajectory_cost = (problem, tr) -> sum(LA.norm(u)^2 for u in ST.inputs(tr)),
        hard_constraint = false,
    )
    combo_gen = AB.CompositeTrajectoryGenerator.TrajectoryGenerator(
        gen,
        mppi_gen;
        Δt = Δt,
        num_substeps = 5,
    )
    tc_cert = EB.BackwardCertifier(provider, Clarabel.Optimizer, ellip_opts)
    tc_optimizer = AB.TrajectoryCertificationOptimizer.Optimizer(combo_gen, tc_cert)
    MOI.set(tc_optimizer, MOI.RawOptimizerAttribute("concrete_problem"), concrete_problem)
    MOI.set(tc_optimizer, MOI.RawOptimizerAttribute("max_rounds"), 2)
    replan_calls = Ref(0)
    MOI.set(
        tc_optimizer,
        MOI.RawOptimizerAttribute("replan!"),
        (gen, cert) -> (replan_calls[] += 1),
    )
    MOI.optimize!(tc_optimizer)
    @test MOI.get(tc_optimizer, MOI.RawOptimizerAttribute("trajectory")) !== nothing
    @test MOI.get(tc_optimizer, MOI.RawOptimizerAttribute("success")) isa Bool
    @test MOI.get(tc_optimizer, MOI.SolveTimeSec()) >= 0.0
    rounds = MOI.get(tc_optimizer, MOI.RawOptimizerAttribute("rounds"))
    @test 1 <= rounds <= 2
    # the hook fires exactly between failed rounds
    @test replan_calls[] == rounds - 1 ||
          MOI.get(tc_optimizer, MOI.RawOptimizerAttribute("success"))
end

# The adaptive box search picks the largest candidate funnel that passes every gate of
# the chain, not the largest one: obstacles are not constraints of the SDP, so the
# largest candidate may cross one while a smaller one is certifiable. One step of a
# 2-D integrator held at the origin: with `domain_cap`, the candidate at box scale s
# is the disk of radius 0.05·s (s = 1, 2, 4), all centred at the origin.
@testset "adaptive boxes: gate-aware candidate selection" begin
    Δt = 0.3
    _U_ = LazySets.Hyperrectangle(; low = SVector(-1.0, -1.0), high = SVector(1.0, 1.0))
    Symbolics.@variables x[1:2]
    Symbolics.@variables u[1:2]
    Symbolics.@variables w[1:2]
    provider = ST.SymbolicAffineApproximationProvider(
        [x[1] + Δt * (u[1] + w[1]), x[2] + Δt * (u[2] + w[2])],
        collect(x),
        collect(u),
        collect(w),
        [0.0, 0.0],
        ST.format_input_set(_U_),
        ST.format_noise_set(
            LazySets.Hyperrectangle(; low = SVector(0.0, 0.0), high = SVector(0.0, 0.0)),
        ),
    )
    options = EB.ChainOptions(;
        maxδx = 30,
        maxδu = 1.0,
        λ = 0.05,
        terminal_shape = Matrix{Float64}(LA.I, 2, 2) * 0.08^2,
        adaptive_boxes = EB.AdaptiveLinearizationBoxOptions(;
            ΔX_initial = [0.05, 0.05],
            ΔX_min = [0.01, 0.01],
            ΔX_max = [2.0, 2.0],
            ΔU_initial = [0.5, 0.5],
            ΔU_min = [0.01, 0.01],
            ΔU_max = [1.0, 1.0],
            search_scales = [1.0, 2.0, 4.0],
            objective = :max_volume,
        ),
        objective = :maximin,
        domain_cap = true,
        check_state_domain = true,
    )
    backend = MOI.OptimizerWithAttributes(Clarabel.Optimizer, MOI.Silent() => true)
    box = LazySets.Hyperrectangle(; low = SVector(-3.0, -3.0), high = SVector(3.0, 3.0))
    traj =
        ST.Trajectory([SVector(0.0, 0.0), SVector(0.0, 0.0)]; inputs = [SVector(0.0, 0.0)])
    function problem_with(hole)
        X = UT.set_minus(box, hole)
        return PR.OptimalControlProblem(
            Integrator.system(; _X_ = X, _U_ = _U_),
            LazySets.Hyperrectangle(; low = SVector(0.0, 0.0), high = SVector(0.0, 0.0)),
            LazySets.Hyperrectangle(; low = SVector(-0.5, -0.5), high = SVector(0.5, 0.5)),
            nothing,
            nothing,
            1,
        )
    end
    function step(problem)
        cert = EB.BackwardCertifier(provider, backend, options)
        ctx = EB.build_context(problem, traj, provider, cert.backend, options)
        E_terminal, _ = EB._terminal_ellipsoid(ctx)
        rec = EB._adaptive_backward_step!(ctx, 1, E_terminal)
        return rec, EB.apply_gates(rec, ctx)
    end
    radius(E) = sqrt(LA.eigmax(Matrix(LazySets.shape_matrix(E))))

    # (a) The hole crosses the scale-4 disk (radius 0.2) but not the scale-2 one (0.1).
    hole = LazySets.Hyperrectangle(; low = SVector(0.12, -0.05), high = SVector(0.3, 0.05))
    rec, gated = step(problem_with(hole))
    @test rec.summary.candidate_statuses == [:ok, :ok, :ok]
    @test argmax(rec.summary.candidate_logvolumes) == 3  # the largest crosses the hole
    @test rec.summary.selected_candidate_index == 2
    @test rec.summary.selected_scale == 2.0
    @test isapprox(radius(rec.ellipsoid), 0.1; rtol = 1e-4)
    @test gated.status == :ok
    cert = EB.BackwardCertifier(provider, backend, options)
    AB.set_problem!(cert, problem_with(hole))
    AB.set_trajectory!(cert, traj)
    AB.certify!(cert)
    @test AB.get_success(cert)

    # (b) A hole at the origin meets every candidate: the step returns the largest
    #     candidate, as before the change, and the chain's gate rejects it.
    hole =
        LazySets.Hyperrectangle(; low = SVector(-0.01, -0.01), high = SVector(0.01, 0.01))
    rec, gated = step(problem_with(hole))
    @test rec.status == :ok
    @test rec.summary.selected_candidate_index == 3
    @test gated.status == :infeasible
    @test gated.summary.gate == :state_domain
    @test occursin("obstacle", gated.summary.gate_reason)
end

end # module TestMain
