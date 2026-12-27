# The points of a mixture whose condition and value are not those of the property of the model: the
# temperatures at which two liquids separate, the crystals, and the constants of Henry.

const LIQUID_LIQUID_TEMPERATURE = "Liquid-liquid equilibrium temperature"
const SOLID_LIQUID_TEMPERATURE = "Solid-liquid equilibrium temperature"

# The composition of the liquid at the measured temperature: the property of the models that give the
# composition of two liquids at a temperature, and not the temperature (the activity models).
const LIQUID_FRACTION = "Liquid mole fraction at the liquid-liquid equilibrium"

const HENRY_CONSTANTS = (
    "Henry's Law constant (mole fraction scale)",
    "Henry's Law constant (molality scale)",
    "Henry's Law constant (amount concentration scale)",
)

# The crystal of a point is a compound of several components (a hydrate, a cocrystal), which is not the
# crystal of one of them.
is_compound_crystal(phases::AbstractString) = occursin("intercomponent", phases)

# A measured temperature of two liquids, for a model that gives their composition: the temperature becomes
# a condition, and the value is the mole fraction of the scarcer component of the pair.
# Returns the columns of the values, the units and the uncertainties, copied when they change.
function place_liquids!(fitted, components, conditions, d::PlotData, amounts)
    value, unit, unc = column(d, :value), column(d, :unit), column(d, :unc_k2)
    any(==(LIQUID_FRACTION), fitted) || return value, unit, unc
    T = copy(conditions_si(d, :temperature))
    value, unit, unc = copy(value), copy(unit), copy(unc)
    for i in eachindex(fitted)
        fitted[i] == LIQUID_FRACTION || continue
        x = ntuple(k -> amounts[k][i], length(amounts))
        T[i] = value[i] * unit_si_factor(unit[i])
        # the uncertainty is that of the temperature
        value[i], unit[i], unc[i] = NaN, "1", NaN
        present = findall(>(0), collect(x))
        length(present) == 2 || continue
        k = present[argmin([x[j] for j in present])]
        components[i] = k
        value[i] = x[k]
    end
    conditions[:temperature] = T
    return value, unit, unc
end

# The composition of the constants of Henry is that of the solvent, without the solute (the component of the
# property). In a solution of two components it is the other one, whatever amounts the source gives.
function place_henry!(fitted, amounts, components, d::PlotData, keys_)
    any(in(HENRY_CONSTANTS), fitted) || return fitted
    t = parent(d.table)
    for i in eachindex(fitted)
        fitted[i] in HENRY_CONSTANTS || continue
        solute = Int(components[i])
        compounds = filter(!isempty, [t.compound1[i], t.compound2[i], t.compound3[i]])
        if solute < 1 || !all(in(keys_), compounds)
            fitted[i] = ""
        elseif length(compounds) == 2
            solvent = findfirst(c -> c != keys_[solute], compounds)
            for k in eachindex(amounts)
                amounts[k][i] = keys_[k] == compounds[solvent]
            end
        else
            amounts[solute][i] = 0.0
            total = sum(k -> amounts[k][i], eachindex(amounts))
            for k in eachindex(amounts)
                amounts[k][i] /= total
            end
        end
    end
    return fitted
end
