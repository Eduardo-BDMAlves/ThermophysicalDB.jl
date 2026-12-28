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
        # (the crystal can be that of the other component: the amount is then not a solubility)
        crystals = :crystals in keys(t) ? t.crystals[i] : ""
        if solute < 1 ||
           !(isempty(crystals) || occursin(keys_[solute], crystals)) ||
           !solvent_of_point!(moles, t, i, solute, keys_, M)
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

# ---- a solution of two salts saturated with a crystal --------------------------------------------
# The flash of a crystal takes one solute, and the source can give the amount of a salt whose crystal does not
# form. So these points compare the condition of equilibrium at the measured composition: the product of the
# activities of the ions of the crystal over its solubility product, which is 1 when the solution is saturated.

const SATURATION = "Saturation ratio of a crystal"

# The components of the model whose crystals take part in `SATURATION`: the salts of an electrolyte solution.
saturated_salts(model) = 1:0

# One linear condition on the moles of the solutes `a` and `b` in 1 kg of the solvent `w`, as the coefficients of
# both and the independent term. The component `c` (1, 2 or 3 for a, b or w) has the amount `v` in `scale`; `M`
# are the three molar masses (g/mol). `without` is the solute that the amount does not count (0 for none): the
# scale is then of the mixture that dissolves it, or per mass of that mixture. `nothing` for another scale.
function amount_equation(scale, v, c::Int, M, without::Int = 0)
    mass = c == 3 ? (0.0, 0.0, 1000.0) : ntuple(k -> k == c ? M[k] : 0.0, 3)
    moles = c == 3 ? (0.0, 0.0, 1000 / M[3]) : ntuple(k -> k == c ? 1.0 : 0.0, 3)
    counts(k) = k != without
    total_mass = (counts(1) * M[1], counts(2) * M[2], 1000.0)
    total_moles = (counts(1) * 1.0, counts(2) * 1.0, 1000 / M[3])
    row = if scale == "Mass fraction"
        mass .- v .* total_mass
    elseif scale == "Mole fraction"
        moles .- v .* total_moles
    elseif c == 3
        return nothing
    elseif startswith(scale, "Molality")
        1000 .* moles .- v .* (without == 0 ? (0.0, 0.0, 1000.0) : total_mass)
    elseif scale == "Mass ratio of solute to solvent"
        mass .- v .* (without == 0 ? (0.0, 0.0, 1000.0) : total_mass)
    else
        return nothing
    end
    return row[1], row[2], -row[3]
end

# The mole fractions of a, b and the solvent from two conditions of `amount_equation`; `nothing` when they have no
# solution with positive amounts.
function two_salt_fractions(first_, second_, Mw)
    (first_ === nothing || second_ === nothing) && return nothing
    a1, b1, c1 = first_
    a2, b2, c2 = second_
    det = a1 * b2 - a2 * b1
    a, b = (c1 * b2 - c2 * b1) / det, (a1 * c2 - a2 * c1) / det
    (isfinite(a) && isfinite(b) && a >= 0 && b >= 0 && a + b > 0) || return nothing
    w = 1000 / Mw
    total = a + b + w
    return a / total, b / total, w / total
end

# The points of a solution of two salts in one solvent with the crystal of one of them, as values of `SATURATION`
# with the composition of the solution. Returns the columns of the values, copied when they change.
function place_saturations!(
    fitted,
    amounts,
    components,
    d::PlotData,
    model,
    keys_,
    masses,
    values_,
)
    salts = saturated_salts(model)
    t = parent(d.table)
    (isempty(salts) || !all(in(keys(t)), (:crystals, :given_kind, :solvent_kind))) &&
        return values_
    property, phase = column(d, :property), column(d, :phase)
    place(key) = something(findfirst(==(key), keys_), 0)
    compounds(i) = place.((t.compound1[i], t.compound2[i], t.compound3[i]))
    # (the crystal is another one when the archive says that it is of several components)
    rows = filter(eachindex(fitted)) do i
        property[i] in SOLUBILITY_SCALES &&
            startswith(phase[i], "Liquid") &&
            has_solid_phase(t.phases[i]) &&
            all(>(0), compounds(i)) &&
            count(in(salts), compounds(i)) == 2
    end
    isempty(rows) && return values_
    known = masses()
    known === nothing && (known = fill(NaN, length(keys_)))
    value, unit, unc = copy.(values_)
    # both amounts can be measured, each in a point of its own
    state(i) = (t.source[i], t.doi[i], t.experiment[i], t.temperature[i], t.pressure[i])
    alone(i) = isempty(t.given_kind[i]) && isempty(t.solvent_kind[i])
    partners = Dict{Any,Vector{Int}}()
    foreach(i -> alone(i) && push!(get!(partners, state(i), Int[]), i), rows)
    seen = Set{Any}()
    no_crystal = no_amounts = 0
    for i in rows
        fitted[i] = ""
        a = Int(components[i])
        crystals = filter(in(salts), place.(split(t.crystals[i], "; "; keepempty = false)))
        if isempty(crystals)
            no_crystal += 1
            continue
        end
        x =
            a in salts ?
            two_salt_point(t, i, a, compounds(i), salts, known, values_, partners, state) :
            nothing
        if x === nothing
            no_amounts += 1
            continue
        end
        crystal = a in crystals ? a : first(crystals)
        # the two amounts of one state say the same of one crystal
        if alone(i)
            (state(i), crystal) in seen && continue
            push!(seen, (state(i), crystal))
        end
        for k in eachindex(amounts)
            amounts[k][i] = x[k]
        end
        fitted[i] = SATURATION
        components[i] = crystal
        relative = unc[i] / value[i]
        value[i], unit[i], unc[i] = 1.0, "1", isfinite(relative) ? relative : NaN
    end
    no_crystal == 0 ||
        @info "$no_crystal points of solutions of two salts stay out of the fit: their crystal is a compound of several components, or the source does not say which one it is"
    no_amounts == 0 ||
        @info "$no_amounts points of solutions of two salts stay out of the fit: the source does not give both amounts, or gives one as a concentration, which needs the density"
    return value, unit, unc
end

# The mole fractions, in the order of the model, of the solution of the point `i`, whose measured amount is that of
# the salt `a`; `nothing` when the source does not give the amount of the other salt.
function two_salt_point(t, i, a, compounds, salts, masses, values_, partners, state)
    b = only(k for k in compounds if k in salts && k != a)
    w = only(k for k in compounds if !(k in salts))
    order = (a, b, w)
    M = (masses[a], masses[b], masses[w])
    all(isfinite, M) || return nothing
    given, solvent = (t.given1[i], t.given2[i], t.given3[i]),
    (t.solvent1[i], t.solvent2[i], t.solvent3[i])
    amount(q) = values_[1][q] * unit_si_factor(values_[2][q])
    if !isempty(t.given_kind[i]) &&
       isempty(t.solvent_kind[i]) &&
       count(isfinite, given) == 1
        j = something(findfirst(isfinite, given))
        c = something(findfirst(==(compounds[j]), order))
        c == 1 && return nothing
        other = amount_equation(t.given_kind[i], given[j], c, M)
        measured = amount_equation(t.property[i], amount(i), 1, M)
    elseif !isempty(t.solvent_kind[i]) && isempty(t.given_kind[i]) && any(isfinite, solvent)
        j = something(findfirst(isfinite, solvent))
        c = something(findfirst(==(compounds[j]), order))
        c == 1 && return nothing
        other = amount_equation(t.solvent_kind[i], solvent[j], c, M, 1)
        # a molality of both salts is per mass of the pure solvent, and the other ratios per mass of the mixture
        # that dissolves the salt
        by_molality = startswith(t.solvent_kind[i], "Molality")
        by_molality && (other = amount_equation(t.solvent_kind[i], solvent[j], c, M))
        ratio = t.property[i] in ("Molality", "Mass ratio of solute to solvent")
        measured =
            amount_equation(t.property[i], amount(i), 1, M, ratio && !by_molality ? 1 : 0)
    else
        rows = get(partners, state(i), Int[])
        same = filter(q -> t.property_compound[q] == t.property_compound[i], rows)
        others = filter(q -> !(q in same), rows)
        (length(same) == 1 && length(others) == 1) || return nothing
        measured = amount_equation(t.property[i], amount(i), 1, M)
        other = amount_equation(t.property[only(others)], amount(only(others)), 2, M)
    end
    x = two_salt_fractions(measured, other, M[3])
    x === nothing && return nothing
    out = zeros(length(masses))
    out[a], out[b], out[w] = x
    return out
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
