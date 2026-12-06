# Linear constraints on the coefficients of a residual Helmholtz energy.
#
# With the exponents and shape parameters fixed, the critical-point conditions, the phase-equilibrium
# condition and the shape conditions that keep an equation sensible outside the region of the data are
# linear in the coefficients `n` (they are combinations of derivatives of `alpha^r`). A constraint is
# `rows * n = rhs` (equality) or `rows * n >= rhs` (inequality), in the total coefficients, not in the
# change of a step.

"""
    LinearConstraints(rows, rhs)

`size(rows, 1)` linear conditions `rows * n (= or >=) rhs` on the coefficients `n`; the meaning (equality
or inequality) is given by where it is passed ([`helmholtz_step`](@ref) takes `equalities` and
`inequalities`). `LinearConstraints(N)` is an empty set for `N` coefficients; `vcat(a, b)` joins sets.
"""
struct LinearConstraints
    rows::Matrix{Float64}
    rhs::Vector{Float64}
    function LinearConstraints(rows::AbstractMatrix{<:Real}, rhs::AbstractVector{<:Real})
        size(rows, 1) == length(rhs) ||
            throw(DimensionMismatch("`rows` and `rhs` need the same number of rows"))
        return new(Matrix{Float64}(rows), Vector{Float64}(rhs))
    end
end

LinearConstraints(N::Integer) = LinearConstraints(zeros(0, N), Float64[])

Base.length(c::LinearConstraints) = length(c.rhs)
Base.isempty(c::LinearConstraints) = isempty(c.rhs)
Base.vcat(a::LinearConstraints, b::LinearConstraints) =
    LinearConstraints(vcat(a.rows, b.rows), vcat(a.rhs, b.rhs))
Base.show(io::IO, c::LinearConstraints) = print(
    io,
    "LinearConstraints(",
    length(c),
    " conditions on ",
    size(c.rows, 2),
    " coefficients)",
)

"""
    constraint_violation(n, equalities, inequalities) -> Float64

The largest violation of the linear constraints by the coefficients `n`, relative to the size of each condition
(its row times the coefficients, and its right-hand side): `|rows n - rhs|` for an equality and `max(rhs - rows n, 0)`
for an inequality (`rows n >= rhs`). Zero means feasible. `nothing` stands for no constraints.
"""
function constraint_violation(
    n::AbstractVector{<:Real},
    equalities::Union{Nothing,LinearConstraints},
    inequalities::Union{Nothing,LinearConstraints},
)
    worst = 0.0
    for (cons, equality) in ((equalities, true), (inequalities, false))
        cons === nothing && continue
        for i = 1:length(cons)
            row = view(cons.rows, i, :)
            value = sum(row[j] * n[j] for j in eachindex(n))
            scale = sum(abs(row[j] * n[j]) for j in eachindex(n)) + abs(cons.rhs[i]) + eps()
            gap = equality ? abs(value - cons.rhs[i]) : max(cons.rhs[i] - value, 0.0)
            worst = max(worst, gap / scale)
        end
    end
    return worst
end

# states where a term is not defined (the non-analytic terms at the critical point itself) give no row
function drop_nonfinite(c::LinearConstraints)
    keep = Bool[all(isfinite, view(c.rows, i, :)) && isfinite(c.rhs[i]) for i = 1:length(c)]
    all(keep) && return c
    return LinearConstraints(c.rows[keep, :]::Matrix{Float64}, c.rhs[keep]::Vector{Float64})
end

"""
    critical_point_constraints(terms, delta_c, tau_c; pressure = nothing) -> LinearConstraints

The conditions of the critical point `(delta_c, tau_c)` as equalities: the isotherm has an inflection
with a horizontal tangent,

```math
\\left(\\frac{\\partial p}{\\partial \\rho}\\right)_T = 0:\\; 1 + 2\\delta\\alpha^r_\\delta + \\delta^2\\alpha^r_{\\delta\\delta} = 0, \\qquad
\\left(\\frac{\\partial^2 p}{\\partial \\rho^2}\\right)_T = 0:\\; 2\\alpha^r_\\delta + 4\\delta\\alpha^r_{\\delta\\delta} + \\delta^2\\alpha^r_{\\delta\\delta\\delta} = 0,
```

and, when `pressure = p_c / (rho_c R T_c)` is given, the pressure at that point, `1 + delta alpha^r_delta = pressure`.
The conditions are linear in the coefficients; they hold exactly for the fitted equation (the critical
point is adopted, not estimated). The non-analytic terms are singular at the critical point and are not
part of the conditions (their columns are zero): fix them (`fixed = :nonanalytic`) or accept that they
change the behaviour in the immediate neighbourhood of the point.
"""
function critical_point_constraints(
    terms::HelmholtzTerms,
    δc::Real,
    τc::Real;
    pressure::Union{Nothing,Real} = nothing,
)
    N = length(terms)
    nrows = pressure === nothing ? 2 : 3
    rows = Matrix{Float64}(undef, nrows, N)
    fill!(rows, 0.0)
    rhs = zeros(nrows)
    nlead = sum(terms.counts[1:3])
    # the non-analytic terms are singular at the critical point itself (their derivatives diverge or are
    # not defined there), so they take no part in the conditions
    @inbounds for k = 1:nlead
        u = unit_derivatives(terms, k, δc, τc)
        rows[1, k] = 2δc * u[2] + δc^2 * u[4]
        rows[2, k] = 2u[2] + 4δc * u[4] + δc^2 * unit_third_derivative(terms, k, δc, τc)
        pressure === nothing || (rows[3, k] = δc * u[2])
    end
    rhs[1] = -1.0
    pressure === nothing || (rhs[3] = Float64(pressure) - 1)
    return LinearConstraints(rows, rhs)
end

"""
    stability_constraints(terms, delta, tau; margin = 0.0) -> LinearConstraints

Mechanical stability `(dp/drho)_T >= margin R T` at the states `(delta[i], tau[i])`, as inequalities:
`1 + 2 delta alpha^r_delta + delta^2 alpha^r_delta_delta >= margin`. A fluid in a single phase has a
positive isothermal compressibility; on a grid of supercritical states this keeps the equation from
developing a loop of the isotherms where the data do not constrain it.
"""
function stability_constraints(
    terms::HelmholtzTerms,
    δ::AbstractVector{<:Real},
    τ::AbstractVector{<:Real};
    margin::Real = 0.0,
)
    length(δ) == length(τ) ||
        throw(DimensionMismatch("`delta` and `tau` need the same length"))
    N = length(terms)
    rows = Matrix{Float64}(undef, length(δ), N)
    fill!(rows, 0.0)
    @inbounds for i in eachindex(δ), k = 1:N
        u = unit_derivatives(terms, k, δ[i], τ[i])
        rows[i, k] = 2δ[i] * u[2] + δ[i]^2 * u[4]
    end
    return drop_nonfinite(LinearConstraints(rows, fill(-1.0 + Float64(margin), length(δ))))
end

"""
    heat_capacity_constraints(terms, delta, tau, a0tt; margin = 0.0) -> LinearConstraints

Thermodynamic stability `c_v / R >= margin` at the states `(delta[i], tau[i])`, as inequalities:
`-tau^2 alpha^r_tautau >= margin + tau^2 a0tt(tau)`, with `a0tt(tau)` the second derivative of the ideal part
with respect to `tau` (a function; `c_v^0 / R = -tau^2 a0tt`).
"""
function heat_capacity_constraints(
    terms::HelmholtzTerms,
    δ::AbstractVector{<:Real},
    τ::AbstractVector{<:Real},
    a0tt;
    margin::Real = 0.0,
)
    length(δ) == length(τ) ||
        throw(DimensionMismatch("`delta` and `tau` need the same length"))
    N = length(terms)
    rows = Matrix{Float64}(undef, length(δ), N)
    fill!(rows, 0.0)
    rhs = zeros(length(δ))
    @inbounds for i in eachindex(δ)
        for k = 1:N
            rows[i, k] = -τ[i]^2 * unit_derivatives(terms, k, δ[i], τ[i])[6]
        end
        rhs[i] = margin + τ[i]^2 * a0tt(τ[i])
    end
    return drop_nonfinite(LinearConstraints(rows, rhs))
end

"""
    maxwell_row!(row, Ul, Uv, delta_l, delta_v, terms) -> value

The equality of the Gibbs energies of the saturated liquid and vapour at one temperature, `g_l = g_v`
(the ideal part cancels except for the logarithm of the densities):
`ln(delta_l / delta_v) + sum_k n_k [(u_k + delta u_{k,delta})_l - (...)_v] = 0`. `Ul` and `Uv` are the
unit-term matrices ([`unit_matrix!`](@ref)) at the two densities and the same `tau`. The row is
filled and the value of the left side at the current coefficients is returned.
"""
function maxwell_row!(
    row::AbstractVector{Float64},
    Ul::AbstractMatrix{Float64},
    Uv::AbstractMatrix{Float64},
    δl::Real,
    δv::Real,
    terms::HelmholtzTerms,
)
    N = length(terms)
    length(row) == N || throw(DimensionMismatch("`row` needs $N entries"))
    s = log(δl / δv)
    @inbounds for k = 1:N
        row[k] = (Ul[1, k] + δl * Ul[2, k]) - (Uv[1, k] + δv * Uv[2, k])
        s += terms.n[k] * row[k]
    end
    return s
end
