# Noise models. The structured Gaussian type is what unlocks the theory-side
# features (importance-sampling correction, annealing, covariance adaptation); a
# legacy `(rng, u, k) -> ε` closure keeps working as the escape hatch — it simply
# opts out of those features.

"""
    GaussianMPPINoise(σ)

Zero-mean diagonal Gaussian exploration noise with per-dimension standard
deviations `σ` (an `SVector` keeps the sampling loop allocation-free). Enables the
importance-sampling cross term (`α < 1`) and σ-annealing (`anneal`).
"""
struct GaussianMPPINoise{S}
    σ::S
    Σinv_diag::S
end

function GaussianMPPINoise(σ::AbstractVector)
    Σinv = map(s -> s > 0 ? 1 / s^2 : 0.0, σ)
    return GaussianMPPINoise(σ, Σinv)
end

_draw(n::GaussianMPPINoise{<:SVector}, rng, u, k, scale) =
    scale .* n.σ .* randn(rng, typeof(n.σ))
_draw(n::GaussianMPPINoise, rng, u, k, scale) = scale .* n.σ .* randn(rng, length(n.σ))

# Legacy closure: draws are whatever the user's sampler returns; `scale` (annealing)
# does not apply.
_draw(sampler, rng, u, k, scale) = sampler(rng, u, k)

_supports_is_term(::GaussianMPPINoise) = true
_supports_is_term(::Any) = false

# uᵀΣ⁻¹ε for the importance-sampling correction.
_is_dot(n::GaussianMPPINoise, u, ε) = sum(n.Σinv_diag .* u .* ε)

# One perturbation sequence over the horizon of `u_nom`, drawn step by step in time order.
_draw_sequence(noise, rng, u_nom, scale) =
    [_draw(noise, rng, u_nom[k], k, scale) for k in eachindex(u_nom)]

"""
    AR1GaussianMPPINoise(σ, ρ)

Temporally correlated diagonal Gaussian noise: a stationary AR(1) process over the
horizon, `ε₁ ~ N(0, Σ)`, `εₖ₊₁ = ρ εₖ + √(1−ρ²) ξₖ` with `ξₖ ~ N(0, Σ)` and
`Σ = diag(σ²)`. Every `εₖ` has the marginal covariance `Σ` of
[`GaussianMPPINoise`](@ref); `ρ = 0` reproduces its draws exactly. Annealing scales
the whole sequence. The importance-sampling cross term is not supported (the
sequence covariance is not block diagonal).
"""
struct AR1GaussianMPPINoise{S}
    σ::S
    ρ::Float64
    function AR1GaussianMPPINoise(σ::S, ρ::Real) where {S <: AbstractVector}
        0 <= ρ < 1 || throw(ArgumentError("AR(1) coefficient must satisfy 0 ≤ ρ < 1"))
        return new{S}(σ, Float64(ρ))
    end
end

function _draw_sequence(n::AR1GaussianMPPINoise, rng, u_nom, scale)
    white = GaussianMPPINoise(n.σ)
    c = sqrt(1 - n.ρ^2)
    first_draw = _draw(white, rng, u_nom[1], 1, scale)
    seq = Vector{typeof(first_draw)}(undef, length(u_nom))
    seq[1] = first_draw
    for k in 2:length(u_nom)
        seq[k] = n.ρ .* seq[k - 1] .+ c .* _draw(white, rng, u_nom[k], k, scale)
    end
    return seq
end
