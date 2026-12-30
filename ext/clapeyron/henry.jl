# The Henry's law constants of a solute in a solvent, from the fugacity of the solute at infinite dilution.

const HENRY_FRACTION, HENRY_MOLALITY, HENRY_CONCENTRATION = ThermophysicalDB.HENRY_CONSTANTS

"""
    henry_state(model, T, k, z) -> (H, V, M)

The Henry's law constant of the component `k` in the solvent `z` (the mole fractions of the solution without
the solute), `H = lim f_k / x_k` at the saturation pressure of the solvent, in Pa, with the molar volume of the
liquid solvent (m3/mol) and its molar mass (kg/mol).

At infinite dilution the fugacity of the solute is `φ_k x_k p`, so `H = φ_k p` with the coefficient of a
trace of the solute in the saturated liquid.
"""
function henry_state(model, T, k, z)
    j = Int(k)
    1 <= j <= length(z) || return (NaN, NaN, NaN)
    solvent = [i == j ? zero(x) : x for (i, x) in enumerate(z)]
    total = sum(solvent)
    total > 0 || return (NaN, NaN, NaN)
    solvent ./= total
    p, V = saturated_solvent(model, T, solvent)
    isfinite(p) && isfinite(V) && p > 0 && V > 0 || return (NaN, NaN, NaN)
    w = [i == j ? DILUTE_TRACE : x * (1 - DILUTE_TRACE) for (i, x) in enumerate(solvent)]
    φ = Clapeyron.VT_fugacity_coefficient(model, V, T, w, p)[j]
    return φ * p, V, Clapeyron.molecular_weight(model, solvent)
end

# The saturation pressure of the solvent and the molar volume of its liquid.
function saturated_solvent(model, T, z)
    present = findall(>(0), z)
    if length(present) == 1
        pure = Clapeyron.split_pure_model(model)[only(present)]
        state = pure_saturation(Clapeyron.saturation_pressure, pure, T)
        return state[1], state[2]
    end
    state = saturation_state(bubble_pressure, model, T, z, NaN)
    return state === nothing ? (NaN, NaN) : (state[1], state[2])
end

henry_fraction(model, T, k, z) = first(henry_state(model, T, k, z))
# in a very dilute solution the molality is x / M and the concentration x / V, with those of the solvent
function henry_molality(model, T, k, z)
    H, _, M = henry_state(model, T, k, z)
    return H * M
end
function henry_concentration(model, T, k, z)
    H, V, _ = henry_state(model, T, k, z)
    return H * V
end

function register_henry!()
    for (name, f, unit) in (
        (HENRY_FRACTION, henry_fraction, "Pa"),
        (HENRY_MOLALITY, henry_molality, "Pa*kg/mol"),
        (HENRY_CONCENTRATION, henry_concentration, "Pa*m3/mol"),
    )
        register_property!(
            MIXTURE,
            name,
            f;
            args = (:temperature, :component, :composition),
            phased = false,
            unit,
        )
    end
    return nothing
end
