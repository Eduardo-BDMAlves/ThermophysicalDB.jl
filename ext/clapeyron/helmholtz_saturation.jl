# Saturation rows of `fit_helmholtz`: vapor pressures and saturated densities as Gauss-Newton rows on the
# saturation line of the equation itself.
#
# At a temperature T the equation has a saturation state (p_s, rho_l, rho_v) that depends on the coefficients n
# through p_l(rho_l) = p_v(rho_v) = p_s and the equal Gibbs energies. Differentiating that system implicitly gives
# rows that are exact to first order, so the equality of the Gibbs energies (Maxwell) needs no rows of its own:
#
# * at fixed p and T, d(g/RT)/dn_k = alpha^r_k(delta, tau) in each phase, so the Gibbs energies stay equal when
#       dp_s/dn_k = RT (alpha^r_k(l) - alpha^r_k(v)) / (v_v - v_l)                      (vapor pressure row)
# * a saturated density follows from p(rho, n) = p_s(n):
#       d rho_X/dn_k = (dp_s/dn_k - (dp/dn_k)_rho,X) / (dp/drho)_X,    (dp/dn_k)_rho = R T rho delta u2_k,
#       (dp/drho) = R T D,   D = 1 + 2 delta alpha_delta + delta^2 alpha_deltadelta     (saturated density rows)
#
# The rows wait (are left out) at the temperatures where the current equation has no saturation state.

const SATURATION_KINDS = (:satp, :satDL, :satDV)

# The saturation state (p_s, rho_l, rho_v) in Pa and mol/m3 of the equation at T, or `nothing` where it has none.
function eos_saturation(fluid, T::Real)
    try
        ps, vl, vv = Clapeyron.saturation_pressure(fluid, T)
        (isfinite(ps) && ps > 0 && isfinite(vl) && isfinite(vv) && 0 < vl < vv) ||
            return nothing
        return (Float64(ps), 1 / Float64(vl), 1 / Float64(vv))
    catch
        return nothing
    end
end

"""
Fills `row` (derivative of the property with respect to the coefficients) of the saturation row of kind `k` at
the saturation state `sat` and returns the value of the property for the current coefficients.
`Ul` and `Uv` are work matrices (6 x N).
"""
function saturation_row!(row, k::Symbol, terms, pr, sat, T::Real, Ul, Uv)
    R = pr.Rgas
    ps, rl, rv = sat
    τ = pr.Tr / T
    δl, δv = rl / pr.rhor, rv / pr.rhor
    ThermophysicalDB.unit_matrix!(Ul, terms, δl, τ)
    ThermophysicalDB.unit_matrix!(Uv, terms, δv, τ)
    N = length(terms)
    vl, vv = 1 / rl, 1 / rv
    k === :satp && (c = R * T / (vv - vl); @inbounds for j = 1:N
        row[j] = c * (Ul[1, j] - Uv[1, j])
    end; return ps)
    # saturated density of one phase
    U, δ, ρ = k === :satDL ? (Ul, δl, rl) : (Uv, δv, rv)
    αδ = αδδ = 0.0
    @inbounds for j = 1:N
        αδ += terms.n[j] * U[2, j]
        αδδ += terms.n[j] * U[4, j]
    end
    dpdρ = R * T * abs(1 + 2δ * αδ + δ^2 * αδδ)
    c = R * T / (vv - vl)
    @inbounds for j = 1:N
        dps = c * (Ul[1, j] - Uv[1, j])
        row[j] = (dps - R * T * ρ * δ * U[2, j]) / dpdρ
    end
    return ρ
end
