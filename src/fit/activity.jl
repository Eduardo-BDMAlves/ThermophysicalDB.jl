# The activity data of a mixture: which component each value is of, what it is relative to, and the
# points at infinite dilution, which are a group of their own.

# A component is at infinite dilution below this mole fraction. The archive gives it as exactly zero,
# and has no point between this and 0.0001.
const DILUTE_FRACTION = 1.0e-6

# The standard state of a value relative to the component at infinite dilution (the convention of
# Henry), as ThermoML writes it. The models give the coefficient relative to the pure liquid (that of
# Raoult). At infinite dilution the first one is 1 by definition, so a value there is of the second.
const DILUTE_STANDARD_STATE = "Infinite dilution solute"

const MOLALITY_KIND = "Molality, mol/kg"

"""
    component_masses(model) -> Union{Nothing,Vector{Float64}}

The molar masses (g/mol) of the components of `model`, in its order, with which a molality becomes a
mole fraction; `nothing` (the default) when the model does not know them.
"""
component_masses(::AbstractModel) = nothing

"""
    measured_start(model, data) -> AbstractModel

`model` with the parameters of its pairs started from the activity coefficients at infinite
dilution of the training points of `data`, for the pairs without published parameters. The default is
`model` itself; the extension of Clapeyron has the method for its equations.
"""
measured_start(model, data) = model

# Places the activity data of a mixture, in the points where `fitted` has one of their properties:
#
#   - a coefficient of a component whose mole fraction is zero is at infinite dilution;
#   - a molality becomes mole fractions with the molar masses of the compounds. The solvent is the one
#     component whose amount the source does not give;
#   - a point is left out when its component is not known, its value is not positive, or it is relative to
#     another standard state than the pure liquid.
#
# Only for the models that have the coefficient at infinite dilution: a model of a solution of salts places
# its own data.
function place_activities!(fitted, amounts, components, d::PlotData, model, keys_, source)
    supports_property(model, INFINITE_DILUTION) || return fitted
    any(in((ACTIVITY_COEFFICIENT, RELATIVE_ACTIVITY)), fitted) || return fitted
    t = parent(d.table)
    value = column(d, :value)
    state = :standard_state in keys(t) ? t.standard_state : nothing
    masses = :given_kind in keys(t) ? known_masses(model, keys_, source) : nothing
    for i in eachindex(fitted)
        target = fitted[i]
        target in (ACTIVITY_COEFFICIENT, RELATIVE_ACTIVITY) || continue
        k = components[i]
        if !(k >= 1 && value[i] > 0)
            fitted[i] = ""
            continue
        end
        masses !== nothing &&
            t.given_kind[i] == MOLALITY_KIND &&
            amounts_of_molality!(amounts, t, i, keys_, masses)
        x = amounts[Int(k)][i]
        dilute = x <= DILUTE_FRACTION
        if dilute && target == ACTIVITY_COEFFICIENT
            fitted[i] = INFINITE_DILUTION
        elseif dilute || (state !== nothing && state[i] == DILUTE_STANDARD_STATE)
            # an activity of an absent component is zero whatever the model
            fitted[i] = ""
        end
    end
    return fitted
end

# The molar masses (g/mol) of the components: that of the compound database of the source, by the key of the
# component or by its name in the model, or that of the model for a compound that is not there. `nothing`
# when one of them is not known.
function known_masses(model, keys_, source)
    compounds = source_compounds(source)
    own = component_masses(model)
    names = model_components(model)
    masses = map(eachindex(keys_)) do k
        if compounds !== nothing
            for name in (keys_[k], names[k])
                mass = exact_molar_mass(compounds, name)
                isfinite(mass) && return mass
            end
        end
        return own === nothing ? NaN : own[k]
    end
    return all(m -> isfinite(m) && m > 0, masses) ? masses : nothing
end

# The mole fractions of the point `i` from its molalities (mol/kg of the component without one). They stay
# as they are when a compound is not of the model or the amounts do not say which one is the solvent.
function amounts_of_molality!(amounts, t, i::Int, keys_, masses)
    compounds = (t.compound1[i], t.compound2[i], t.compound3[i])
    given = (t.given1[i], t.given2[i], t.given3[i])
    n = count(!isempty, compounds)
    solvents = count(j -> !isfinite(given[j]), 1:n)
    solvents == 1 || return amounts
    moles = zeros(length(keys_))
    for j = 1:n
        k = findfirst(==(compounds[j]), keys_)
        k === nothing && return amounts
        moles[k] = isfinite(given[j]) ? given[j] : 1000 / masses[k]
    end
    total = sum(moles)
    isfinite(total) && total > 0 || return amounts
    for (k, c) in enumerate(amounts)
        c[i] = moles[k] / total
    end
    return amounts
end
