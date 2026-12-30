# ---- data relative to the pure solvent --------------------------------------------------------------
# Many densities and speeds of sound of the archive are the difference between the solution and the pure solvent, and an
# apparent heat capacity or volume is what the solute adds to that of the solvent. A fit compares the solution: the
# value of the pure solvent, calculated by the model at the start of the fit, is added to the measured one.

# The property of the solution that each one of the archive gives together with the pure solvent.
const RELATIVE_PROPERTIES = Dict(
    "Mass density [difference from reference state]" => "Mass density",
    "Speed of sound [difference from reference state]" => "Speed of sound",
    "Apparent molar heat capacity" => "Molar heat capacity at constant pressure",
    "Apparent molar volume" => "Molar volume",
)
# those of the solute, per mole of it; the others are differences to the solvent
const APPARENT_PROPERTIES = ("Apparent molar heat capacity", "Apparent molar volume")
const PURE_SOLVENT = "Pure solvent at the same temperature and pressure"

is_relative(property::AbstractString) = haskey(RELATIVE_PROPERTIES, property)

# Whether a model of a mixture can calculate the solution and the solvent of a relative property.
supports_relative(model, property::AbstractString) =
    is_relative(property) && supports_property(model, RELATIVE_PROPERTIES[property])

"""
    solvent_of_solution(x, given) -> Union{Nothing,Vector{Float64}}

The composition (mole fractions) of the solvent of a solution of composition `x`, where `given` says which components are
solutes, those whose amount the source gives. `nothing` when there is no solute or no solvent.
"""
function solvent_of_solution(x, given)
    solvent = [g === true ? 0.0 : Float64(a) for (a, g) in zip(x, given)]
    total = sum(solvent)
    isfinite(total) && total > 0 && any(given) || return nothing
    return solvent ./ total
end

# The relative properties as values of the solution, in the unit of the source. A point stays out when its reference is
# not the pure solvent, its composition is not known or the model has no value of the solvent. Returns the columns of
# the values, copied when they change.
function place_relative!(fitted, amounts, d::PlotData, model, keys_, values_)
    property = column(d, :property)
    rows = findall(i -> is_relative(property[i]) && !isempty(fitted[i]), eachindex(fitted))
    isempty(rows) && return values_
    t = parent(d.table)
    phase = column(d, :phase)
    p, T = conditions_si(d, :pressure), conditions_si(d, :temperature)
    value, unit, unc = copy.(values_)
    # the value of each solvent, by its property and conditions: many solutions share it
    solvents = Dict{Any,Float64}()
    left = 0
    for i in rows
        x = map(a -> a[i], amounts)
        given = solutes_of_point(t, i, keys_)
        z = solvent_of_solution(x, given)
        reference = :reference_state in keys(t) ? t.reference_state[i] : ""
        apparent = property[i] in APPARENT_PROPERTIES
        known = z !== nothing && isfinite(p[i]) && isfinite(T[i])
        pure = if known && (apparent || reference == PURE_SOLVENT)
            get!(solvents, (fitted[i], phase[i], p[i], T[i], z)) do
                Float64(evaluate(model, fitted[i], p[i], T[i], z...; phase = phase[i]))
            end
        else
            NaN
        end
        if !isfinite(pure)
            fitted[i] = ""
            left += 1
            continue
        end
        pure /= unit_si_factor(unit[i])
        if apparent
            solute = sum(x[k] for k in eachindex(x) if given[k])
            value[i] = solute * value[i] + (1 - solute) * pure
            unc[i] *= solute
        else
            value[i] += pure
        end
    end
    left == 0 ||
        @info "$left points relative to a reference state stay out of the fit: the reference is not the pure solvent, or the model gives no value of it"
    return value, unit, unc
end

# Which components of the model are the solutes of a point: those whose amount the source gives.
function solutes_of_point(t, i::Int, keys_)
    compounds = (t.compound1[i], t.compound2[i], t.compound3[i])
    given = (t.given1[i], t.given2[i], t.given3[i])
    return map(keys_) do key
        j = findfirst(==(key), compounds)
        j !== nothing && isfinite(given[j])
    end
end
