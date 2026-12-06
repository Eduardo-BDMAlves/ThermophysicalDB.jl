# Residual Helmholtz energy of an empirical equation of state, for the fits.
#
# The residual part of a fundamental equation in the reduced variables `delta = rho / rho_r` and
# `tau = T_r / T` is a sum of terms with one coefficient each, `alpha^r = sum_i n_i u_i(delta, tau)`,
# with four families of terms:
#
#   polynomial   u = delta^d tau^t
#   exponential  u = delta^d tau^t exp(-g delta^l)
#   Gaussian     u = delta^d tau^t exp(-eta (delta - epsilon)^2 - beta (tau - gamma)^2)
#   non-analytic u = delta Delta^b exp(-C (delta - 1)^2 - D (tau - 1)^2),
#                  Delta = theta^2 + B ((delta - 1)^2)^a,  theta = (1 - tau) + A ((delta - 1)^2)^(1 / (2 beta))
#
# Every property that is a combination of derivatives of `alpha^r` is linear in the coefficients `n_i`
# (`p`, `c_v`, `h`, `s`, `g`), so the Jacobian of those properties with respect to `n` is made of the
# derivatives of the unit terms `u_i`, which the kernels below give in closed form. The kernels
# are plain Julia with no dependency; the equations of Clapeyron.jl are converted to and from
# `HelmholtzTerms` in the Clapeyron extension.

"""
    HelmholtzTerms{T}

The terms of a residual Helmholtz energy `alpha^r(delta, tau)` as arrays (struct of arrays), in the
order polynomial, exponential, Gaussian and non-analytic, with `n` the coefficients of all of them.

Fields:

  - `n`: coefficients, `npoly + nexp + ngauss + nna` of them.
  - `t`, `d`: exponents of `tau` and `delta` of the polynomial, exponential and Gaussian terms.
  - `l`, `g`: exponent and factor of the exponential terms (`exp(-g delta^l)`).
  - `eta`, `beta`, `gamma`, `epsilon`: Gaussian terms, `exp(-eta (delta - epsilon)^2 - beta (tau - gamma)^2)`.
  - `A`, `B`, `C`, `D`, `a`, `b`, `betana`: non-analytic terms (critical region).
  - `counts`: `(npoly, nexp, ngauss, nna)`.

Construct it with the keyword form [`HelmholtzTerms`](@ref); `terms.n` is what a linear fit estimates.
[`residual_derivatives`](@ref) evaluates the energy and its five derivatives; [`with_coefficients`](@ref)
gives the same structure with other coefficients.
"""
struct HelmholtzTerms{T<:Real}
    n::Vector{T}
    t::Vector{T}
    d::Vector{T}
    l::Vector{T}
    g::Vector{T}
    eta::Vector{T}
    beta::Vector{T}
    gamma::Vector{T}
    epsilon::Vector{T}
    A::Vector{T}
    B::Vector{T}
    C::Vector{T}
    D::Vector{T}
    a::Vector{T}
    b::Vector{T}
    betana::Vector{T}
    counts::NTuple{4,Int}
end

"""
    HelmholtzTerms(; n, t, d, l = [], g = ones(length(l)), eta = [], beta = [], gamma = [], epsilon = [],
                   A = [], B = [], C = [], D = [], a = [], b = [], betana = [])

Build the terms. `n` has one coefficient per term in the order polynomial, exponential, Gaussian and
non-analytic; `t` and `d` have one entry per polynomial, exponential and Gaussian term (the first
`npoly + nexp + ngauss` coefficients). The number of exponential terms is `length(l)`, the number of
Gaussian terms `length(eta)` and the number of non-analytic terms `length(A)`; the polynomial terms
are the rest of `t`. Lengths that do not agree raise an `ArgumentError`.
"""
function HelmholtzTerms(;
    n::AbstractVector{<:Real},
    t::AbstractVector{<:Real},
    d::AbstractVector{<:Real},
    l::AbstractVector{<:Real} = Float64[],
    g::AbstractVector{<:Real} = ones(length(l)),
    eta::AbstractVector{<:Real} = Float64[],
    beta::AbstractVector{<:Real} = Float64[],
    gamma::AbstractVector{<:Real} = Float64[],
    epsilon::AbstractVector{<:Real} = Float64[],
    A::AbstractVector{<:Real} = Float64[],
    B::AbstractVector{<:Real} = Float64[],
    C::AbstractVector{<:Real} = Float64[],
    D::AbstractVector{<:Real} = Float64[],
    a::AbstractVector{<:Real} = Float64[],
    b::AbstractVector{<:Real} = Float64[],
    betana::AbstractVector{<:Real} = Float64[],
)
    nexp = length(l)
    ngauss = length(eta)
    nna = length(A)
    length(g) == nexp ||
        throw(ArgumentError("`g` needs one entry per exponential term ($nexp)"))
    all(==(ngauss), (length(beta), length(gamma), length(epsilon))) ||
        throw(ArgumentError("`eta`, `beta`, `gamma` and `epsilon` need the same length"))
    all(==(nna), (length(B), length(C), length(D), length(a), length(b), length(betana))) ||
        throw(
            ArgumentError("`A`, `B`, `C`, `D`, `a`, `b` and `betana` need the same length"),
        )
    length(t) == length(d) || throw(ArgumentError("`t` and `d` need the same length"))
    npoly = length(t) - nexp - ngauss
    npoly >= 0 ||
        throw(ArgumentError("`t` has fewer entries than exponential plus Gaussian terms"))
    length(n) == length(t) + nna || throw(
        ArgumentError("`n` needs $(length(t) + nna) coefficients, it has $(length(n))"),
    )
    T = promote_type(
        eltype(n),
        eltype(t),
        eltype(d),
        eltype(l),
        eltype(g),
        eltype(eta),
        eltype(beta),
        eltype(gamma),
        eltype(epsilon),
        eltype(A),
        eltype(B),
        eltype(C),
        eltype(D),
        eltype(a),
        eltype(b),
        eltype(betana),
    )
    T = float(T)
    return HelmholtzTerms{T}(
        collect(T, n),
        collect(T, t),
        collect(T, d),
        collect(T, l),
        collect(T, g),
        collect(T, eta),
        collect(T, beta),
        collect(T, gamma),
        collect(T, epsilon),
        collect(T, A),
        collect(T, B),
        collect(T, C),
        collect(T, D),
        collect(T, a),
        collect(T, b),
        collect(T, betana),
        (npoly, nexp, ngauss, nna),
    )
end

Base.length(terms::HelmholtzTerms) = length(terms.n)

function Base.show(io::IO, terms::HelmholtzTerms{T}) where {T}
    npoly, nexp, ngauss, nna = terms.counts
    return print(
        io,
        "HelmholtzTerms{$T}($(length(terms)) terms: $npoly polynomial, $nexp exponential, ",
        "$ngauss Gaussian, $nna non-analytic)",
    )
end

"""
    term_counts(terms) -> (npoly, nexp, ngauss, nna)

The number of terms of each family.
"""
term_counts(terms::HelmholtzTerms) = terms.counts

"""
    with_coefficients(terms, n) -> HelmholtzTerms

The same structure (exponents and shape parameters) with the coefficients `n`. The arrays other than
`n` are shared with `terms`, not copied; they are not modified by any function of the package.
"""
function with_coefficients(terms::HelmholtzTerms{T}, n::AbstractVector{<:Real}) where {T}
    length(n) == length(terms.n) || throw(
        ArgumentError("`n` needs $(length(terms.n)) coefficients, it has $(length(n))"),
    )
    S = promote_type(T, eltype(n))
    S === T && return HelmholtzTerms{T}(
        collect(T, n),
        terms.t,
        terms.d,
        terms.l,
        terms.g,
        terms.eta,
        terms.beta,
        terms.gamma,
        terms.epsilon,
        terms.A,
        terms.B,
        terms.C,
        terms.D,
        terms.a,
        terms.b,
        terms.betana,
        terms.counts,
    )
    conv(x) = collect(S, x)
    return HelmholtzTerms{S}(
        collect(S, n),
        conv(terms.t),
        conv(terms.d),
        conv(terms.l),
        conv(terms.g),
        conv(terms.eta),
        conv(terms.beta),
        conv(terms.gamma),
        conv(terms.epsilon),
        conv(terms.A),
        conv(terms.B),
        conv(terms.C),
        conv(terms.D),
        conv(terms.a),
        conv(terms.b),
        conv(terms.betana),
        terms.counts,
    )
end

# ---- kernels: the unit term (n = 1) and its derivatives ---------------------------------------
# Every kernel returns `(u, u_delta, u_tau, u_delta_delta, u_delta_tau, u_tau_tau)`. The terms of the
# first three families are `u = exp(phi)` with `phi` separable in delta and tau, so the derivatives
# follow from those of `phi`: `u_x = u phi_x`, `u_xx = u (phi_x^2 + phi_xx)`, `u_xy = u phi_x phi_y`.

@inline function poly_unit(d, t, δ, τ, lδ, lτ)
    u = exp(d * lδ + t * lτ)
    φδ = d / δ
    φτ = t / τ
    return (u, u * φδ, u * φτ, u * (φδ^2 - d / δ^2), u * φδ * φτ, u * (φτ^2 - t / τ^2))
end

@inline function exp_unit(d, t, l, g, δ, τ, lδ, lτ)
    x = exp(l * lδ)                      # delta^l
    u = exp(d * lδ + t * lτ - g * x)
    φδ = d / δ - g * l * x / δ
    φτ = t / τ
    φδδ = -d / δ^2 - g * l * (l - 1) * x / δ^2
    return (u, u * φδ, u * φτ, u * (φδ^2 + φδδ), u * φδ * φτ, u * (φτ^2 - t / τ^2))
end

@inline function gauss_unit(d, t, η, β, γ, ε, δ, τ, lδ, lτ)
    u = exp(d * lδ + t * lτ - η * (δ - ε)^2 - β * (τ - γ)^2)
    φδ = d / δ - 2η * (δ - ε)
    φτ = t / τ - 2β * (τ - γ)
    φδδ = -d / δ^2 - 2η
    φττ = -t / τ^2 - 2β
    return (u, u * φδ, u * φτ, u * (φδ^2 + φδδ), u * φδ * φτ, u * (φτ^2 + φττ))
end

# `delta = 1` makes `((delta - 1)^2)^(a - 1)` singular; as Clapeyron does, the square is floored.
@inline function na_unit(A, B, C, D, a, b, β, δ, τ)
    Δδ = δ - 1
    Δτ = τ - 1
    s = Δδ * Δδ
    iszero(s) && (s = floatmin(typeof(s)))
    p = 1 / (2β)
    sp = s^p
    θ = -Δτ + A * sp
    Δ = θ * θ + B * s^a
    # derivatives of s, theta and Delta
    sδ = 2Δδ
    θδ = A * p * sp / s * sδ
    θδδ = A * p * sp / s * (2 + (p - 1) * sδ * sδ / s)
    sa = B * s^a
    Δ_δ = 2θ * θδ + a * sa / s * sδ
    Δ_τ = -2θ
    Δ_δδ = 2θδ * θδ + 2θ * θδδ + a * sa / s * (2 + (a - 1) * sδ * sδ / s)
    Δ_δτ = -2θδ
    Δ_ττ = 2 * one(θ)
    # phi = log(u) = log(delta) + b log(Delta) - C (delta - 1)^2 - D (tau - 1)^2
    u = δ * exp(-C * s - D * Δτ * Δτ) * Δ^b
    φδ = 1 / δ + b * Δ_δ / Δ - 2C * Δδ
    φτ = b * Δ_τ / Δ - 2D * Δτ
    φδδ = -1 / δ^2 + b * (Δ_δδ / Δ - (Δ_δ / Δ)^2) - 2C
    φττ = b * (Δ_ττ / Δ - (Δ_τ / Δ)^2) - 2D
    φδτ = b * (Δ_δτ / Δ - Δ_δ * Δ_τ / Δ^2)
    return (u, u * φδ, u * φτ, u * (φδ^2 + φδδ), u * (φδ * φτ + φδτ), u * (φτ^2 + φττ))
end

"""
    unit_derivatives(terms, k, delta, tau) -> (u, u_d, u_t, u_dd, u_dt, u_tt)

The value and the five derivatives of the term `k` of `terms` with coefficient one (the order of
`terms.n`). Multiplying by `terms.n[k]` gives the term itself. These six numbers are the entries of the
design matrix of a linear fit: the residual `Z - 1 = delta alpha^r_delta` has `delta u_d` in the column
`k`, and the residual `c_v / R = -tau^2 (alpha^0_tautau + alpha^r_tautau)` has `-tau^2 u_tt`.
"""
function unit_derivatives(terms::HelmholtzTerms, k::Int, δ::Real, τ::Real)
    npoly, nexp, ngauss, nna = terms.counts
    1 <= k <= length(terms.n) || throw(BoundsError(terms.n, k))
    lδ = log(δ)
    lτ = log(τ)
    nlead = npoly + nexp + ngauss
    @inbounds if k <= npoly
        return poly_unit(terms.d[k], terms.t[k], δ, τ, lδ, lτ)
    elseif k <= npoly + nexp
        j = k - npoly
        return exp_unit(terms.d[k], terms.t[k], terms.l[j], terms.g[j], δ, τ, lδ, lτ)
    elseif k <= nlead
        j = k - npoly - nexp
        return gauss_unit(
            terms.d[k],
            terms.t[k],
            terms.eta[j],
            terms.beta[j],
            terms.gamma[j],
            terms.epsilon[j],
            δ,
            τ,
            lδ,
            lτ,
        )
    else
        j = k - nlead
        return na_unit(
            terms.A[j],
            terms.B[j],
            terms.C[j],
            terms.D[j],
            terms.a[j],
            terms.b[j],
            terms.betana[j],
            δ,
            τ,
        )
    end
end

"""
    residual_derivatives(terms, delta, tau) -> (alpha, alpha_d, alpha_t, alpha_dd, alpha_dt, alpha_tt)

The residual Helmholtz energy `alpha^r` and its first and second derivatives with respect to
`delta` and `tau`, in a tuple and without allocating. With them:

```math
\\frac{p}{\\rho R T} = 1 + \\delta \\alpha^r_\\delta, \\qquad
\\frac{c_v^r}{R} = -\\tau^2 \\alpha^r_{\\tau\\tau}.
```

The derivatives are exact (closed form, not finite differences). `delta` and `tau` must be positive.
"""
function residual_derivatives(terms::HelmholtzTerms{T}, δ::Real, τ::Real) where {T}
    npoly, nexp, ngauss, nna = terms.counts
    lδ = log(δ)
    lτ = log(τ)
    S = float(promote_type(T, typeof(δ), typeof(τ)))
    s1 = s2 = s3 = s4 = s5 = s6 = zero(S)
    n = terms.n
    t = terms.t
    d = terms.d
    @inbounds for k = 1:npoly
        x = poly_unit(d[k], t[k], δ, τ, lδ, lτ)
        c = n[k]
        s1 += c * x[1]
        s2 += c * x[2]
        s3 += c * x[3]
        s4 += c * x[4]
        s5 += c * x[5]
        s6 += c * x[6]
    end
    @inbounds for j = 1:nexp
        k = npoly + j
        x = exp_unit(d[k], t[k], terms.l[j], terms.g[j], δ, τ, lδ, lτ)
        c = n[k]
        s1 += c * x[1]
        s2 += c * x[2]
        s3 += c * x[3]
        s4 += c * x[4]
        s5 += c * x[5]
        s6 += c * x[6]
    end
    @inbounds for j = 1:ngauss
        k = npoly + nexp + j
        x = gauss_unit(
            d[k],
            t[k],
            terms.eta[j],
            terms.beta[j],
            terms.gamma[j],
            terms.epsilon[j],
            δ,
            τ,
            lδ,
            lτ,
        )
        c = n[k]
        s1 += c * x[1]
        s2 += c * x[2]
        s3 += c * x[3]
        s4 += c * x[4]
        s5 += c * x[5]
        s6 += c * x[6]
    end
    @inbounds for j = 1:nna
        k = npoly + nexp + ngauss + j
        x = na_unit(
            terms.A[j],
            terms.B[j],
            terms.C[j],
            terms.D[j],
            terms.a[j],
            terms.b[j],
            terms.betana[j],
            δ,
            τ,
        )
        c = n[k]
        s1 += c * x[1]
        s2 += c * x[2]
        s3 += c * x[3]
        s4 += c * x[4]
        s5 += c * x[5]
        s6 += c * x[6]
    end
    return (s1, s2, s3, s4, s5, s6)
end

"""
    helmholtz_fluid(terms, template)

A fluid of the equation of state of Clapeyron.jl (`SingleFluid`) whose residual part is `terms` and
whose reducing parameters, ideal part, ancillary equations and reference state are those of
`template`. The method is in the Clapeyron extension (`using Clapeyron`); the result is a model of
Clapeyron, so every property function of that package works on it.
"""
function helmholtz_fluid(terms, template)
    throw(
        ArgumentError(
            "`helmholtz_fluid` builds a `SingleFluid` of Clapeyron.jl: load it with `using Clapeyron` " *
            "and pass a `HelmholtzTerms` and a `SingleFluid` template",
        ),
    )
end

# ---- third derivative with respect to delta (critical-point conditions) ---------------------------
# `u_ddd = u (phi_d^3 + 3 phi_d phi_dd + phi_ddd)` with `phi = log(u)`.

@inline function third_poly(d, δ)
    φδ = d / δ
    φδδ = -d / δ^2
    return φδ^3 + 3φδ * φδδ + 2d / δ^3
end

@inline function third_exp(d, l, g, δ, lδ)
    x = exp(l * lδ)
    φδ = d / δ - g * l * x / δ
    φδδ = -d / δ^2 - g * l * (l - 1) * x / δ^2
    φδδδ = 2d / δ^3 - g * l * (l - 1) * (l - 2) * x / δ^3
    return φδ^3 + 3φδ * φδδ + φδδδ
end

@inline function third_gauss(d, η, ε, δ)
    φδ = d / δ - 2η * (δ - ε)
    φδδ = -d / δ^2 - 2η
    return φδ^3 + 3φδ * φδδ + 2d / δ^3
end

@inline function third_na(A, B, C, D, a, b, β, δ, τ)
    Δδ = δ - 1
    Δτ = τ - 1
    s = Δδ * Δδ
    iszero(s) && (s = floatmin(typeof(s)))
    p = 1 / (2β)
    sδ = 2Δδ
    sp = s^p
    θ = -Δτ + A * sp
    θδ = A * p * s^(p - 1) * sδ
    θδδ = A * p * ((p - 1) * s^(p - 2) * sδ^2 + 2 * s^(p - 1))
    θδδδ = A * p * ((p - 1) * (p - 2) * s^(p - 3) * sδ^3 + 6 * (p - 1) * s^(p - 2) * sδ)
    sa = s^a
    Δ = θ * θ + B * sa
    Δ_δ = 2θ * θδ + B * a * s^(a - 1) * sδ
    Δ_δδ = 2θδ^2 + 2θ * θδδ + B * a * ((a - 1) * s^(a - 2) * sδ^2 + 2 * s^(a - 1))
    Δ_δδδ =
        6θδ * θδδ +
        2θ * θδδδ +
        B * a * ((a - 1) * (a - 2) * s^(a - 3) * sδ^3 + 6 * (a - 1) * s^(a - 2) * sδ)
    φδ = 1 / δ + b * Δ_δ / Δ - 2C * Δδ
    φδδ = -1 / δ^2 + b * (Δ_δδ / Δ - (Δ_δ / Δ)^2) - 2C
    φδδδ = 2 / δ^3 + b * (Δ_δδδ / Δ - 3Δ_δ * Δ_δδ / Δ^2 + 2 * (Δ_δ / Δ)^3)
    u = δ * exp(-C * s - D * Δτ * Δτ) * Δ^b
    return u * (φδ^3 + 3φδ * φδδ + φδδδ)
end

"""
    unit_third_derivative(terms, k, delta, tau) -> u_ddd

The third derivative with respect to `delta` of the term `k` with coefficient one. Together with
[`unit_derivatives`](@ref) it gives the critical-point conditions, which need `alpha^r_{\\delta\\delta\\delta}`.
"""
function unit_third_derivative(terms::HelmholtzTerms, k::Int, δ::Real, τ::Real)
    npoly, nexp, ngauss, nna = terms.counts
    1 <= k <= length(terms.n) || throw(BoundsError(terms.n, k))
    lδ = log(δ)
    lτ = log(τ)
    nlead = npoly + nexp + ngauss
    @inbounds if k <= npoly
        u = exp(terms.d[k] * lδ + terms.t[k] * lτ)
        return u * third_poly(terms.d[k], δ)
    elseif k <= npoly + nexp
        j = k - npoly
        u = exp_unit(terms.d[k], terms.t[k], terms.l[j], terms.g[j], δ, τ, lδ, lτ)[1]
        return u * third_exp(terms.d[k], terms.l[j], terms.g[j], δ, lδ)
    elseif k <= nlead
        j = k - npoly - nexp
        u = gauss_unit(
            terms.d[k],
            terms.t[k],
            terms.eta[j],
            terms.beta[j],
            terms.gamma[j],
            terms.epsilon[j],
            δ,
            τ,
            lδ,
            lτ,
        )[1]
        return u * third_gauss(terms.d[k], terms.eta[j], terms.epsilon[j], δ)
    else
        j = k - nlead
        return third_na(
            terms.A[j],
            terms.B[j],
            terms.C[j],
            terms.D[j],
            terms.a[j],
            terms.b[j],
            terms.betana[j],
            δ,
            τ,
        )
    end
end
