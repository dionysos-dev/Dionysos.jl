# Adaptive linearization-box search (backward direction): the SDP synthesizes the
# source ellipsoid, so the box the Hessian bound was taken on is only known to be
# large enough a posteriori. Grow on infeasibility, grow to the required radii on
# inconsistency, then optionally line-search box scales for the largest volume.

_clamp_box_radii(δ, δmin, δmax) = min.(max.(δ, δmin), δmax)
_grow_infeasible_box_radii(δ, δmax, growth) = min.(growth .* δ, δmax)
_grow_to_required_box_radii(required, δmin, δmax, safety) =
    min.(max.(safety .* required, δmin), δmax)

function _evaluate_adaptive_box_candidate(ctx, E_next, k, xk, uk, δx, δu; atol)
    approx = ST.build_affine_approximation(ctx.affine_provider, xk, uk; δx = δx, δu = δu)

    E_prev, kappa, cost = _solve_transition(
        ctx,
        approx,
        E_next,
        xk,
        uk;
        box_cap = ctx.options.domain_cap ? δx : nothing,
    )

    if E_prev === nothing || kappa === nothing
        return (;
            status = :lmi_infeasible,
            approx,
            E_prev = nothing,
            kappa = nothing,
            cost = nothing,
            required_X_radius = nothing,
            required_U_radius = nothing,
            logvolume = nothing,
        )
    end

    required_X_radius, required_U_radius =
        _required_linearization_box_radii(E_prev, kappa, xk, uk)

    if !_box_contains_required_radii(
        δx,
        δu,
        required_X_radius,
        required_U_radius;
        atol = atol,
    )
        return (;
            status = :inconsistent_box,
            approx,
            E_prev,
            kappa,
            cost,
            required_X_radius,
            required_U_radius,
            logvolume = nothing,
        )
    end

    logvolume = _ellipsoid_logvolume(E_prev)

    if !isfinite(logvolume)
        return (;
            status = :invalid_logvolume,
            approx,
            E_prev,
            kappa,
            cost,
            required_X_radius,
            required_U_radius,
            logvolume = nothing,
        )
    end

    return (;
        status = :ok,
        approx,
        E_prev,
        kappa,
        cost,
        required_X_radius,
        required_U_radius,
        logvolume,
    )
end

# The step record of a box candidate `sel = (; δx, δu, result, iter)`; index 0 is the
# base box.
function _adaptive_step_record(k, sel, index, scale, number_of_candidates, diag_tuple)
    return StepRecord(
        k,
        :ok,
        Float64(sel.result.cost),
        sel.result.E_prev,
        sel.result.kappa,
        _step_summary(
            sel.result.approx.lipschitz,
            sel.δx,
            sel.δu,
            sel.result.required_X_radius,
            sel.result.required_U_radius,
            sel.iter,
            index == 0 ? :base_fallback : :max_volume_selected;
            selected_logvolume = sel.result.logvolume,
            selected_scale = scale,
            selected_candidate_index = index,
            number_of_candidate_boxes = number_of_candidates,
            provider_summary = sel.result.approx.summary,
            diag_tuple...,
        ),
    )
end

# The candidate would pass every gate the chain applies to the selected step (the
# gates read the ellipsoid, the box and the required radii, not the diagnostics).
# `result` is an evaluation of `_evaluate_adaptive_box_candidate` on the box (δx, δu).
function _candidate_passes_gates(ctx::ChainContext, k, result, δx, δu)
    rec = _adaptive_step_record(
        k,
        (; δx, δu, result, iter = 0),
        0,
        1.0,
        0,
        _candidate_diagnostics_empty(),
    )
    return apply_gates(rec, ctx).status == :ok
end

function _adaptive_backward_step!(ctx::ChainContext, k::Int, E_next)
    opts = ctx.options.adaptive_boxes
    @assert opts !== nothing "adaptive_boxes cannot be nothing in adaptive mode."

    xk = collect(ctx.xs[k])
    uk = collect(ctx.us[k])

    δx = _clamp_box_radii(copy(opts.ΔX_initial), opts.ΔX_min, opts.ΔX_max)
    δu = _clamp_box_radii(copy(opts.ΔU_initial), opts.ΔU_min, opts.ΔU_max)

    last_result = nothing
    last_status = :not_started
    last_iter = 0
    base = nothing

    for iter in 1:opts.max_iters
        result = _evaluate_adaptive_box_candidate(
            ctx,
            E_next,
            k,
            xk,
            uk,
            δx,
            δu;
            atol = opts.atol,
        )

        last_result = result
        last_status = result.status
        last_iter = iter

        if result.status == :lmi_infeasible
            new_δx = _grow_infeasible_box_radii(δx, opts.ΔX_max, opts.growth)
            new_δu = _grow_infeasible_box_radii(δu, opts.ΔU_max, opts.growth)

            if all(new_δx .<= δx .+ opts.atol) && all(new_δu .<= δu .+ opts.atol)
                last_status = :lmi_infeasible_at_max_box
                break
            end

            δx, δu = new_δx, new_δu
            continue
        end

        if result.status == :ok
            base = (; δx = copy(δx), δu = copy(δu), result, iter)

            if opts.objective == :first_consistent
                return StepRecord(
                    k,
                    :ok,
                    Float64(result.cost),
                    result.E_prev,
                    result.kappa,
                    _step_summary(
                        result.approx.lipschitz,
                        δx,
                        δu,
                        result.required_X_radius,
                        result.required_U_radius,
                        iter,
                        :accepted;
                        selected_logvolume = result.logvolume,
                        selected_scale = 1.0,
                        selected_candidate_index = 0,
                        number_of_candidate_boxes = 0,
                        provider_summary = result.approx.summary,
                        _candidate_diagnostics_empty()...,
                    ),
                )
            end

            break
        end

        new_δx = _grow_to_required_box_radii(
            result.required_X_radius,
            opts.ΔX_min,
            opts.ΔX_max,
            opts.safety,
        )
        new_δu = _grow_to_required_box_radii(
            result.required_U_radius,
            opts.ΔU_min,
            opts.ΔU_max,
            opts.safety,
        )

        if all(new_δx .<= δx .+ opts.atol) && all(new_δu .<= δu .+ opts.atol)
            last_status = :inconsistent_at_max_box
            break
        end

        δx, δu = new_δx, new_δu
    end

    if base !== nothing
        diag = (;
            scales = Float64[],
            logvolumes = Union{Nothing, Float64}[],
            statuses = Symbol[],
            Xbar_radii = Vector{Float64}[],
            Ubar_radii = Vector{Float64}[],
        )

        # Two selections over the same candidates: the largest volume among those that
        # pass every soundness gate of the chain (box consistency with the candidate's
        # own box, collapse, state domain and obstacles), and — kept only to report the
        # failure as before when no candidate passes — the largest volume overall.
        # Selecting before gating would discard a certifiable step whenever the
        # largest candidate alone crosses an obstacle.
        best = base
        best_index = 0
        best_scale = 1.0
        best_logvolume = best.result.logvolume === nothing ? -Inf : best.result.logvolume

        base_passes = _candidate_passes_gates(ctx, k, base.result, base.δx, base.δu)
        gated = base_passes ? (; selection = base, index = 0, scale = 1.0) : nothing
        gated_logvolume = base_passes ? best_logvolume : -Inf

        for (idx, scale) in enumerate(opts.search_scales)
            δx_candidate = _clamp_box_radii(scale .* base.δx, opts.ΔX_min, opts.ΔX_max)
            δu_candidate = _clamp_box_radii(scale .* base.δu, opts.ΔU_min, opts.ΔU_max)

            candidate = _evaluate_adaptive_box_candidate(
                ctx,
                E_next,
                k,
                xk,
                uk,
                δx_candidate,
                δu_candidate;
                atol = opts.atol,
            )

            _append_candidate_diagnostic!(
                diag,
                scale,
                δx_candidate,
                δu_candidate,
                candidate,
            )

            if candidate.status == :ok &&
               candidate.logvolume !== nothing &&
               candidate.logvolume > best_logvolume
                best = (;
                    δx = copy(δx_candidate),
                    δu = copy(δu_candidate),
                    result = candidate,
                    iter = base.iter,
                )
                best_index = idx
                best_scale = Float64(scale)
                best_logvolume = candidate.logvolume
            end

            if candidate.status == :ok &&
               candidate.logvolume !== nothing &&
               candidate.logvolume > gated_logvolume &&
               _candidate_passes_gates(ctx, k, candidate, δx_candidate, δu_candidate)
                gated = (;
                    selection = (;
                        δx = copy(δx_candidate),
                        δu = copy(δu_candidate),
                        result = candidate,
                        iter = base.iter,
                    ),
                    index = idx,
                    scale = Float64(scale),
                )
                gated_logvolume = candidate.logvolume
            end
        end

        diag_tuple = _candidate_diagnostics_tuple(diag)

        # No candidate passes the gates: return the largest one, as before, so that
        # the chain's gates reject it with their reason.
        gated === nothing ||
            ((best, best_index, best_scale) = (gated.selection, gated.index, gated.scale))

        return _adaptive_step_record(
            k,
            best,
            best_index,
            best_scale,
            length(opts.search_scales),
            diag_tuple,
        )
    end

    approx = last_result === nothing ? nothing : last_result.approx

    return StepRecord(
        k,
        :infeasible,
        nothing,
        nothing,
        nothing,
        _step_summary(
            approx === nothing ? nothing : approx.lipschitz,
            δx,
            δu,
            last_result === nothing ? nothing : last_result.required_X_radius,
            last_result === nothing ? nothing : last_result.required_U_radius,
            last_iter,
            last_status;
            provider_summary = approx === nothing ? nothing : approx.summary,
            _candidate_diagnostics_empty()...,
        ),
    )
end
