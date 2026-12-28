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
function place_liquids!(fitted, components, conditions, d::PlotData, amounts, values_)
    value, unit, unc = values_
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

# ---- solubilities -----------------------------------------------------------------------------
# The composition of a liquid saturated with a crystal at a given temperature. The solute is the component of
# the property, and its crystal is the one in equilibrium.

const SOLUBILITY = "Solubility of a crystal (mole fraction)"

# The scales of the solubilities that become a mole fraction, with the composition of the solvent.
const SOLUBILITY_SCALES =
    ("Mole fraction", "Mass fraction", "Molality", "Mass ratio of solute to solvent")

# The amount of a solute in a liquid (or in a supercritical fluid) with a crystal of one component.
is_solubility(property, phase, phases) =
    property in SOLUBILITY_SCALES &&
    (startswith(phase, "Liquid") || startswith(phase, "Fluid")) &&
    !is_compound_crystal(phases)

# The mole fraction of the solute from its amount `v` in the scale `property`; `M` is its molar mass and `Ms`
# that of the solvent (g/mol).
function solute_fraction(property, v, M, Ms)
    property == "Mole fraction" && return v
    ratio =
        property == "Molality" ? v * Ms / 1000 :
        (property == "Mass fraction" ? v / (1 - v) : v) * Ms / M
    return ratio / (1 + ratio)
end

# The moles of the two components of a solvent from what the source gives, the amounts `a` and `b` in the scale
# `kind`, one of them or both; `nothing` for another scale (a volume needs the densities).
function solvent_moles(kind, a, b, Ma, Mb)
    isfinite(a) || isfinite(b) || return nothing
    isfinite(a) || return reverse_moles(solvent_moles(kind, b, a, Mb, Ma))
    if kind == "Mole fraction"
        return (a, isfinite(b) ? b : 1 - a)
    elseif kind == "Mass fraction"
        return (a / Ma, (isfinite(b) ? b : 1 - a) / Mb)
    elseif isfinite(b)
        return nothing
    elseif kind == "Molality, mol/kg"
        return (a, 1000 / Mb)
    elseif kind == "Amount ratio of component to other component of binary solvent"
        return (a, 1.0)
    elseif kind == "Mass ratio of component to other component of binary solvent"
        return (a / Ma, 1 / Mb)
    end
    return nothing
end

reverse_moles(moles) = moles === nothing ? nothing : reverse(moles)

# The scales of the amount of one solute, by the name of the composition.
const SOLUTE_SCALES = Dict(
    "Mole fraction" => "Mole fraction",
    "Mass fraction" => "Mass fraction",
    "Molality, mol/kg" => "Molality",
)

# The mole fractions of the solutions whose source gives the amount of one solute and, apart, the composition of the
# solvent without it (a salt in two solvents), and of those in molalities, whose solvent is the one component without
# an amount: the points that `mixture_amounts` leaves without them. `masses()` gives the molar masses, or `nothing`.
function solution_amounts!(amounts, d::PlotData, keys_, masses)
    t = parent(d.table)
    :solvent_kind in keys(t) && :given_kind in keys(t) || return amounts
    known = nothing
    moles = zeros(length(keys_))
    for i in eachindex(t.solvent_kind)
        all(c -> isfinite(c[i]), amounts) && continue
        by_molality = isempty(t.solvent_kind[i])
        by_molality && t.given_kind[i] != MOLALITY_KIND && continue
        known === nothing && (known = something(masses(), fill(NaN, length(keys_))))
        if by_molality
            amounts_of_molality!(amounts, t, i, keys_, known)
            continue
        end
        scale = get(SOLUTE_SCALES, t.given_kind[i], nothing)
        scale === nothing && continue
        given = (t.given1[i], t.given2[i], t.given3[i])
        count(isfinite, given) == 1 || continue
        j = something(findfirst(isfinite, given))
        solute = findfirst(==((t.compound1[i], t.compound2[i], t.compound3[i])[j]), keys_)
        solute === nothing && continue
        solvent_of_point!(moles, t, i, solute, keys_, known) || continue
        Ms = scale == "Mole fraction" ? NaN : sum(moles .* known)
        x = solute_fraction(scale, given[j], known[solute], Ms)
        0 <= x < 1 || continue
        for k in eachindex(amounts)
            amounts[k][i] = k == solute ? x : (1 - x) * moles[k]
        end
    end
    return amounts
end

# The solubilities as mole fractions of the solute, with the mole fractions of the solvent alone as their
# composition. A point is left out when a compound is not of the model or its solvent is not known.
# `masses()` gives the molar masses, or `nothing`. Returns the columns of the values, copied when they change.
function place_solubilities!(
    fitted,
    amounts,
    components,
    d::PlotData,
    keys_,
    masses,
    values_,
)
    any(==(SOLUBILITY), fitted) || return values_
    t = parent(d.table)
    property = column(d, :property)
    value, unit, unc = copy.(values_)
    known = masses()
    M = known === nothing ? fill(NaN, length(keys_)) : known
    moles = zeros(length(keys_))
    for i in eachindex(fitted)
        fitted[i] == SOLUBILITY || continue
        solute = Int(components[i])
        if solute < 1 || !solvent_of_point!(moles, t, i, solute, keys_, M)
            fitted[i] = ""
            continue
        end
        Ms = property[i] == "Mole fraction" ? NaN : sum(moles .* M)
        v, scale = value[i], unit_si_factor(unit[i])
        x = solute_fraction(property[i], v * scale, M[solute], Ms)
        unc[i] = solute_fraction(property[i], (v + unc[i]) * scale, M[solute], Ms) - x
        value[i], unit[i] = 0 < x < 1 ? x : NaN, "1"
        for k in eachindex(amounts)
            amounts[k][i] = moles[k]
        end
    end
    return value, unit, unc
end

# Writes the mole fractions of the solvent of the point `i` in `moles`; `false` when they are not known.
function solvent_of_point!(moles, t, i::Int, solute::Int, keys_, M)
    fill!(moles, 0.0)
    compounds = (t.compound1[i], t.compound2[i], t.compound3[i])
    places =
        [(j, findfirst(==(c), keys_)) for (j, c) in enumerate(compounds) if !isempty(c)]
    any(p -> last(p) === nothing, places) && return false
    solvents = filter(p -> last(p) != solute, places)
    length(solvents) == length(places) - 1 || return false
    if length(solvents) == 1
        moles[last(only(solvents))] = 1.0
        return true
    elseif length(solvents) != 2 || !(:solvent_kind in keys(t))
        return false
    end
    given = (t.solvent1[i], t.solvent2[i], t.solvent3[i])
    (ja, a), (jb, b) = solvents
    pair = solvent_moles(t.solvent_kind[i], given[ja], given[jb], M[a], M[b])
    pair === nothing && return false
    total = sum(pair)
    all(>=(0), pair) && isfinite(total) && total > 0 || return false
    moles[a], moles[b] = pair ./ total
    return true
end

# One group for each phase of the property `name`, whatever the scale of the source was.
function join_entries!(entries, name)
    k = 1
    while k <= length(entries)
        target, phase, _, rows = entries[k]
        if target == name
            same = findall(
                q -> q > k && entries[q][1:2] == (target, phase),
                eachindex(entries),
            )
            foreach(q -> append!(rows, entries[q][4]), same)
            sort!(rows)
            deleteat!(entries, same)
        end
        k += 1
    end
    return entries
end
