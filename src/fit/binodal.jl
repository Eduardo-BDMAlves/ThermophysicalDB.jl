# ---- cloud points of ternaries -----------------------------------------------------------------------
# A source of a binodal curve gives the composition of the liquid that begins to separate and not that of the second
# liquid, so its points are not tie lines (`tie_lines.jl`). The model gives the mole fraction of the measured component on
# its own binodal, with the other two components in the ratio of the point.

const BINODAL = "Binodal mole fraction"

# The points of the pressure of the air do not always say it, and two liquids hardly depend on it.
const BINODAL_PRESSURE = 101325.0

# The mole fractions of the three components of the liquid of the point `i`, in the order of the source, from the
# amounts that it fixed and the one that it measured. `nothing` when they are not of one liquid or not complete.
function binodal_composition(t, i::Int, mass::F) where {F}
    scale = t.property[i]
    phase = t.phase[i]
    compounds = (t.compound1[i], t.compound2[i], t.compound3[i])
    any(isempty, compounds) && return nothing
    startswith(phase, "Liquid") || return nothing
    # (two liquids: a composition of one liquid alone is that of a solution)
    phases = split(t.phases[i], "; ")
    length(phases) >= 2 && all(startswith("Liquid"), phases) || return nothing
    x = fill(NaN, 3)
    for (j, (given, of)) in
        enumerate(((t.given1, t.xphase1), (t.given2, t.xphase2), (t.given3, t.xphase3)))
        isfinite(given[i]) || continue
        t.given_kind[i] == scale && of[i] == phase || return nothing
        x[j] = given[i]
    end
    k = findfirst(==(t.property_compound[i]), compounds)
    k === nothing && return nothing
    isnan(x[k]) || return nothing
    x[k] = t.value[i] * unit_si_factor(t.unit[i])
    complete_phase!(x) && all(>=(0), x) && 0 < x[k] < 1 || return nothing
    if scale == MASS_FRACTION
        M = [mass(c) for c in compounds]
        all(m -> isfinite(m) && m > 0, M) || return nothing
        mole_fractions!(x, M)
    end
    return x
end

# Give the points of a binodal, which no other property takes, their property, composition and pressure. Returns the
# columns of the values, copied when they change.
function place_binodals!(
    fitted,
    amounts,
    conditions,
    d::PlotData,
    model,
    keys_,
    ties,
    masses,
    values_,
)
    length(keys_) >= 3 && supports_property(model, BINODAL) || return values_
    t = parent(d.table)
    rows = findall(eachindex(fitted)) do i
        isempty(fitted[i]) &&
            t.property[i] in FRACTIONS &&
            (ties === nothing || ties.number[i] == 0) &&
            all(in(keys_), (t.compound1[i], t.compound2[i], t.compound3[i]))
    end
    isempty(rows) && return values_
    known = any(i -> t.property[i] == MASS_FRACTION, rows) ? masses() : nothing
    mass = known === nothing ? Dict{String,Float64}() : Dict(zip(keys_, known))
    value, unit, unc = copy.(values_)
    p = copy(get(() -> conditions_si(d, :pressure), conditions, :pressure))
    for i in rows
        x = binodal_composition(t, i, c -> get(mass, c, NaN))
        x === nothing && continue
        fitted[i] = BINODAL
        isfinite(p[i]) || (p[i] = BINODAL_PRESSURE)
        foreach(a -> a[i] = 0.0, amounts)
        compounds = (t.compound1[i], t.compound2[i], t.compound3[i])
        for (j, c) in enumerate(compounds)
            amounts[findfirst(==(c), keys_)][i] = x[j]
        end
        k = findfirst(==(t.property_compound[i]), compounds)
        # (the relative uncertainty stays that of the source)
        unc[i] *= x[k] / value[i]
        value[i], unit[i] = x[k], "1"
    end
    conditions[:pressure] = p
    return value, unit, unc
end
