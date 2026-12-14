"""
    DataView(dataset, rows)

A lazy selection of measurements: it stores only the row numbers (`rows`, positions in
`dataset.measurements`) and never copies values. Refine it with [`points`](@ref) and turn
it into columns with [`table`](@ref). Because a view is just a list of rows, chaining
filters costs one scan of the rows that survived the previous one.

The rows are a `UnitRange{Int32}` when the selection is a block of consecutive rows (the whole
dataset, in particular: `DataView(dataset)` allocates nothing, whatever its size) and a
`Vector{Int32}` otherwise. Both iterate and index alike; call `collect(view.rows)` for a vector.
"""
struct DataView
    dataset::Dataset
    rows::Union{UnitRange{Int32},Vector{Int32}}

    # Any list of integers is accepted: a range stays a range, anything else becomes a vector.
    DataView(dataset::Dataset, rows::AbstractVector{<:Integer}) =
        new(dataset, stored_rows(rows))
end

stored_rows(rows::Vector{Int32}) = rows
stored_rows(rows::UnitRange{Int32}) = rows
stored_rows(rows::AbstractUnitRange{<:Integer}) = UnitRange{Int32}(first(rows), last(rows))
stored_rows(rows::AbstractVector{<:Integer}) = Vector{Int32}(rows)

DataView(ds::Dataset) = DataView(ds, Int32(1):Int32(length(ds.measurements)))

# Rows reserved at the start of a selection; the vector grows by doubling beyond it.
const MAX_ROWS_HINT = 1 << 14

Base.length(view::DataView) = length(view.rows)
Base.isempty(view::DataView) = isempty(view.rows)

# ----------------------------------------------------------------------------------
# Range arguments
# ----------------------------------------------------------------------------------

# Native units of the conditions in the tables: temperature in K, pressure in kPa.
# A bound is a plain number in that unit or a quantity of a units package whose extension is
# loaded (see `units/backend.jl`), so 25u"°C" or 1u"atm" work with Unitful.
native(x::Real, ::Nothing) = Float64(x)
native(x, kind::QuantityKind) = native_value(x, kind)
function native(x, ::Nothing)
    throw(ArgumentError("units are not accepted here, got $x"))
end

# Inclusive bounds as Float64. `nothing` leaves a side open: `(300, nothing)` is T >= 300.
bounds(::Nothing, unit = nothing) = (-Inf, Inf)
bounds(x::Integer, unit = nothing) = (Float64(x), Float64(x))
bounds(r::AbstractRange, unit = nothing) = (native(first(r), unit), native(last(r), unit))
function bounds(t::Tuple{Any,Any}, unit = nothing)
    lo = t[1] === nothing ? -Inf : native(t[1], unit)
    hi = t[2] === nothing ? Inf : native(t[2], unit)
    # Converted quantities carry rounding noise (20 °C -> 293.15000000000003 K); a few
    # ulps of slack keep a point that sits exactly on a limit.
    is_quantity(t[1]) && (lo = prevfloat(lo, 4))
    is_quantity(t[2]) && (hi = nextfloat(hi, 4))
    return (lo, hi)
end
function bounds(x, unit = nothing)
    throw(ArgumentError("expected a (low, high) tuple, a range or an integer, got $x"))
end

# ----------------------------------------------------------------------------------
# Resolving user text to rows of the small tables
# ----------------------------------------------------------------------------------

# Compounds matching one user string: InChIKey (any case), molecular formula (exact,
# because "CO" and "Co" differ) or any recorded name (any case).
# One group of acceptable compound ids per requested component. A component is a name,
# formula or InChIKey (see `matching_compounds`), a compound id, or the result of
# `find_compounds` (every compound it lists counts as the same component).
function resolve_group(ds::Dataset, id::Integer)
    1 <= id <= length(ds.compounds) ||
        throw(ArgumentError("compound id $id is out of range 1:$(length(ds.compounds))"))
    return Int32[id]
end
resolve_group(ds::Dataset, text::AbstractString) = matching_compounds(ds, text)
function resolve_group(::Dataset, found::CompoundMatches)
    isempty(found.id) && throw(ArgumentError("no compound in the result of find_compounds"))
    return found.id
end

const ComponentSpec = Union{AbstractString,Integer,CompoundMatches}
resolve_components(ds::Dataset, one::ComponentSpec) = [resolve_group(ds, one)]
function resolve_components(ds::Dataset, list::AbstractVector)
    isempty(list) && throw(ArgumentError("component list is empty"))
    return [resolve_group(ds, item) for item in list]
end

function component_matches(
    ex::ExperimentTable,
    e::Integer,
    groups,
    match::Symbol,
    exact::Bool,
)
    n = Int(ex.ncomp[e])
    hits = 0
    for group in groups
        for i = 1:n
            if ex.components[i][e] in group
                hits += 1
                break
            end
        end
    end
    exact && return hits == length(groups) && n == length(groups)
    return match === :all ? hits == length(groups) : hits > 0
end

# `nothing` when no reference criterion was given, else a mask over the references.
function reference_mask(ds::Dataset, doi, author, source, year)
    all(isnothing, (doi, author, source, year)) && return nothing
    rf = ds.references
    mask = trues(length(rf))
    if doi !== nothing
        wanted = lowercase(doi)
        for r in eachindex(mask)
            mask[r] &= lowercase(rf.doi[r]) == wanted
        end
    end
    if author !== nothing
        needle = lowercase(author)
        for r in eachindex(mask)
            mask[r] &= any(a -> occursin(needle, lowercase(a)), rf.authors[r])
        end
    end
    if source !== nothing
        id = get(ds.sources.index, source, NO_ID)
        id == NO_ID && throw(ArgumentError("unknown source \"$source\""))
        mask .&= rf.source .== id
    end
    if year !== nothing
        lo, hi = bounds(year)
        for r in eachindex(mask)
            mask[r] &= lo <= rf.year[r] <= hi
        end
    end
    return mask
end

function experiment_mask(ds::Dataset, component, match, exact, pure, refs)
    ex = ds.experiments
    groups = component === nothing ? nothing : resolve_components(ds, component)
    mask = trues(length(ex))
    for e in eachindex(mask)
        ok = groups === nothing || component_matches(ex, e, groups, match, exact)
        ok = ok && (pure === nothing || (ex.ncomp[e] == 1) == pure)
        ok = ok && (refs === nothing || refs[ex.reference[e]])
        mask[e] = ok
    end
    return mask
end

# Property criteria: a label (any case), a regular expression or a list of either.
property_matcher(label::AbstractString) = p -> lowercase(p) == lowercase(strip(label))
property_matcher(pattern::Regex) = p -> occursin(pattern, p)
function property_matcher(list::AbstractVector)
    matchers = property_matcher.(list)
    return p -> any(m -> m(p), matchers)
end
# What `measured_properties` returns can be given as it is.
property_matcher(listing::NamedTuple{(:property, :points)}) =
    property_matcher(listing.property)

function property_mask(ds::Dataset, property)
    property === nothing && return trues(length(ds.properties))
    matcher = property_matcher(property)
    mask = BitVector(map(matcher, ds.properties.label))
    any(mask) || throw(ArgumentError("no property matches $(repr(property))"))
    return mask
end

# ----------------------------------------------------------------------------------
# The public filter
# ----------------------------------------------------------------------------------

find_compounds(view::DataView, text::AbstractString; kwargs...) =
    find_compounds(view.dataset, text; kwargs...)

"""
    points(dataset_or_view; kwargs...) -> DataView

Select experimental points. Every keyword is optional and they combine with AND; calling
it on a [`DataView`](@ref) refines that view, so filters can be chained.

- `component`: a name, formula or InChIKey, or a vector of them. Names are matched
  loosely (case, accents, hyphens and spaces are ignored, so `"iso-butane"` finds
  `"isobutane"`; see [`find_compounds`](@ref)); a compound id or the result of
  [`find_compounds`](@ref) is accepted too. With `match = :any`
  (default) a system qualifies if it contains any of them, with `match = :all` if it
  contains all of them. `exact = true` requires the system to consist of exactly the
  listed components (`component = "methane", exact = true` is pure methane).
- `pure`: `true` for single-component systems, `false` for mixtures.
- `property`: a label such as `"Mass density"` (any case), a `Regex`, or a vector.
- `temperature`, `pressure`: `(low, high)`; `nothing` leaves a side open. Plain numbers are
  in K and kPa; Unitful quantities are converted, e.g. `temperature = (20u"°C", 40u"°C")`
  and `pressure = (1u"atm", 2u"atm")`. Points without that condition are excluded when
  the filter is given.
- `doi`, `author` (substring, any case), `source` (e.g. `"thermoml"`), `year`.
- `phase`, `method`: text that the phase or the measurement method contains (any case), a `Regex`
  or a vector of them; [`phases`](@ref) and [`measurement_methods`](@ref) list what there is.
  Points that state no phase (or method) are excluded when the filter is given.
- `fraction`: the amount of a compound, `"methane" => (0.2, 0.4)` (the same forms of limits as
  `temperature`, and a single number), or a vector of such pairs that must all hold. The compound
  is given like in `component`, and is found wherever it sits in each system (`x1`, `x2` or `x3`);
  the numbers are the ones of the source, in the kind of composition it used. `xkind` is text
  that the kind contains (`"mole"`, `"mass"`, any case, a `Regex` or a vector); with `fraction`
  it is the kind of that compound, otherwise any kind of the system.
- `value`, `uncertainty`: `(low, high)` limits on the value of the points and on its uncertainty
  at k = 2 (the column `unc_k2` of [`table`](@ref); a level of confidence is taken to k = 2 with
  `policy`), in the native unit of each property, which makes them useful for one property or for
  properties that share a unit. With `unit = "mW/m/K"` (any unit the exact parser reads), or with
  quantities of a units package (`value = (30, 40) .* u"mW/m/K"`), the limits are converted for
  each property of that dimension, and the other properties are left out; nothing in the
  selection having it is an `ArgumentError`. Points without an uncertainty are excluded when
  `uncertainty` or `relative_uncertainty` is given.
- `state`: limits on a state variable that takes the place of the pressure (see
  [`StateTable`](@ref)): `state = :mass_density => (800, 900)` (plain numbers in the reference
  unit of the quantity, here kg/m3; quantities of a units package are converted,
  `:mass_density => (0.8u"g/cm^3", 0.9u"g/cm^3")`), or a vector of such pairs that must all
  hold. Points without that state are excluded; [`has_state`](@ref) keeps the points that
  have one, and [`STATE_QUANTITIES`](@ref) lists the quantities.
- `method_kind`: where the values come from: `:experimental` (measured), `:evaluated` (a
  critical evaluation of the literature, ThermoML `CriticalEvaluation`) or `:predicted` (ab
  initio, molecular simulation, group contribution, ..., ThermoML `Prediction`), or a list of
  them; every kind when not given. [`fit_data`](@ref) takes only `:experimental` values unless
  told otherwise.
- `limits`: a point given only as an upper or a lower limit of its value (ThermoML `PropLimit`,
  "the solubility is below 1e-5") is left out (`false`, the default), since it is not a value;
  `true` keeps it and `:only` keeps only such points. A selection made again from a selection
  leaves them out too unless `limits` is given again. A table of a selection that has such
  points (or values that are not experimental) has the column `limit` (`"upper"`, `"lower"` or
  `""`) and `method_kind`.
- `relative_uncertainty`: `(low, high)` on the uncertainty at k = 2 divided by the absolute value
  (`(nothing, 0.01)` keeps the points known to 1 % or better, whatever the property). The limits
  of a ratio, here and in `fraction`, may be dimensionless quantities: `(nothing, 2u"percent")`,
  `500u"ppm"`.

A component or property that matches nothing throws an `ArgumentError`, so a typo is
never mistaken for "no data".

Given a `Database` with the compound database attached (the default of [`database`](@ref), see
[`link_compounds!`](@ref)) instead of a dataset, a component can also be a synonym, a CAS number, a PubChem CID, an InChI or a SMILES, and an
ambiguous text is resolved by asking the user (keyword `choose`).
"""
points(ds::Dataset; kwargs...) = points(DataView(ds); kwargs...)

# Evaluated and predicted values and limits are extras that the archive does not have: they are
# looked at after the other filters, over the points that are left, and only when some point
# has them.
function points(view::DataView; method_kind = nothing, limits = false, kwargs...)
    chosen = select_points(view; kwargs...)
    mask = provenance_mask(view.dataset, method_kind, limits)
    mask === nothing && return chosen
    return DataView(chosen.dataset, filter(r -> mask[r], chosen.rows))
end

function select_points(
    view::DataView;
    component = nothing,
    match::Symbol = :any,
    exact::Bool = false,
    pure::Union{Nothing,Bool} = nothing,
    property = nothing,
    temperature = nothing,
    pressure = nothing,
    doi = nothing,
    author = nothing,
    source = nothing,
    year = nothing,
    phase = nothing,
    method = nothing,
    xkind = nothing,
    fraction = nothing,
    value = nothing,
    uncertainty = nothing,
    relative_uncertainty = nothing,
    unit = nothing,
    policy::Symbol = :nominal,
    experiments = nothing,
    state = nothing,
)
    match in (:any, :all) || throw(ArgumentError("match must be :any or :all, got :$match"))
    ds = view.dataset
    m = ds.measurements
    refs = reference_mask(ds, doi, author, source, year)
    experiment_ok = experiment_mask(ds, component, match, exact, pure, refs)
    if experiments !== nothing
        chosen = falses(length(experiment_ok))
        chosen[experiments] .= true
        experiment_ok .&= chosen
    end
    fraction_list = fraction_limits(ds, fraction)
    composition_ok = composition_mask(ds, fraction_list, xkind)
    composition_ok === nothing || (experiment_ok .&= composition_ok)
    extra = extra_filters(
        ds,
        phase,
        method,
        fraction_list,
        value,
        uncertainty,
        relative_uncertainty,
        unit,
        policy,
    )
    property_ok = property_mask(ds, property)
    check_T = temperature !== nothing
    check_P = pressure !== nothing
    tlo, thi = bounds(temperature, NativeTemperature())
    plo, phi = bounds(pressure, NativePressure())
    slimits = state_limits(state)
    state_ok = slimits === nothing ? nothing : state_mask(ds, slimits)
    rows = Int32[]
    # Not the length of the input: a selection of a small part of a large dataset would reserve
    # (and zero) memory for all of it; `push!` grows by doubling.
    sizehint!(rows, min(length(view.rows), MAX_ROWS_HINT))
    for r in view.rows
        experiment_ok[m.experiment[r]] || continue
        property_ok[m.property[r]] || continue
        check_T && !(tlo <= m.temperature[r] <= thi) && continue
        check_P && !(plo <= m.pressure[r] <= phi) && continue
        state_ok === nothing || state_ok[r] || continue
        extra === nothing || extra_ok(extra, m, r) || continue
        push!(rows, r)
    end
    return DataView(ds, rows)
end

"""
    mixture(dataset_or_view, components...; exact = true, kwargs...) -> DataView

Points of the systems made of the given components, in any order: `mixture(db, "nitrogen",
"isobutane")` is the binary nitrogen + isobutane. It is
`points(db; component = [components...], match = :all, exact = true, kwargs...)`, so
components are matched loosely (see [`find_compounds`](@ref)) and every other keyword of
[`points`](@ref) (`property`, `temperature`, ...) can be added. With `exact = false` systems
that contain further components are included.

When nothing is found, a message tells whether the components do occur together with
others, so an empty result can be told apart from a too strict one.
"""
function mixture(source, components...; exact::Bool = true, kwargs...)
    length(components) >= 2 ||
        throw(ArgumentError("a mixture needs at least two components"))
    wanted = collect(components)
    found = points(source; component = wanted, match = :all, exact, kwargs...)
    if isempty(found) && exact
        wider = points(source; component = wanted, match = :all, kwargs...)
        if isempty(wider)
            @info "no system contains all of these components with the given filters" components
        else
            @info "no system consists of exactly these components; $(length(wider)) points belong to systems that also contain others (use exact = false)" components
        end
    end
    return found
end
