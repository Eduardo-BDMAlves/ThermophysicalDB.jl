# Materialising a DataView as columns, the Tables.jl interface and REPL display.

const TABLE_UNITS = (:native, :si)

compound_label(t::CompoundTable, c::Integer) =
    isempty(t.names[c]) ? t.key[c] : t.names[c][1]

function system_label(ds::Dataset, e::Integer)
    ex = ds.experiments
    n = Int(ex.ncomp[e])
    return join((compound_label(ds.compounds, ex.components[i][e]) for i = 1:n), " + ")
end

function kind_label(ds::Dataset, e::Integer)
    ex = ds.experiments
    n = Int(ex.ncomp[e])
    kinds = unique(pool_string(ds.kinds, ex.kinds[i][e]) for i = 1:n)
    return join(filter(!isempty, kinds), " / ")
end

# k = 2 uncertainty of one row: the source's own k when it gave one, otherwise its level
# of confidence. NaN when neither exists; `unsupported` counts levels we refuse to guess.
function k2_uncertainty(unc, k, level, policy)
    isnan(unc) && return (NaN, false)
    isnan(k) || return (unc * 2 / k, false)
    isnan(level) && return (NaN, false)
    try
        return (expanded_uncertainty_k2(unc, level; policy), false)
    catch err
        err isa ArgumentError || rethrow()
        return (NaN, true)
    end
end

"""
    table(view; units = :native, policy = :nominal, quantities = nothing, sortby = nothing,
          rev = false) -> PointTable

Materialise a [`DataView`](@ref) as a [`PointTable`](@ref): the columns of the selection (a
valid Tables.jl table, so `DataFrame(table(v))` works), indexed like a data frame
(`t[:temperature]`, `t[3]`, `t[3, :temperature]`, `t[1:5]`). One row per point, with the columns

`source, doi, year, components, xkind, property, method, phase, temperature, pressure,
x1, x2, x3, value, unit, unc, unc_k, unc_level, unc_k2`.

With `details = true` the table also has what the source says about the data: `purpose`
(purpose of the experiment), `unc_method` (how the uncertainty was evaluated), `digits`,
`temperature_digits` and `pressure_digits` (significant digits, `-1` when not given) and,
for each component `i`, `purityi`, `purity_kindi` and `purity_basisi` from its sample (see
[`sample_table`](@ref)), and `correction`, the evidence of the correction of the data of its
system (see [`data_corrections`](@ref)); `NaN` or `""` where the source does not say.

`units = :native` keeps the unit of the source (kPa, kJ/mol, ...). `units = :si` converts
`value`, `unc`, `unc_k2` and `pressure` (to Pa) and reports the SI unit in `unit`.
`unc_k2` is the uncertainty at `k = 2` (see `coverage_factor` for `policy`); it is `NaN`
where it cannot be derived without inventing data, and a warning counts such rows.
Compositions `x1..x3` are as the source gave them: `xkind` tells what they express. With
`composition = :mass_fraction` (or any other of [`COMPOSITION_SCALES`](@ref)) they are
converted to that scale; `solvent`, `molar_mass`, `compounds`, `density`, `fetch_molar_mass` and `strict`
are those of [`convert_composition`](@ref), `NaN` marks a point that could not be converted
(`details = true` adds `composition_status` with the reason, and a warning counts them).

`mixture = true` adds what a model of a mixture needs to place each point: `compound1`,
`compound2`, `compound3` (the InChIKey of each component of the system, in the order of `x1..x3`;
`""` past the last one), `xphase1`, `xphase2`, `xphase3` (the phase in which the source gives
the amount of each component, such as `"Liquid"` for the liquid of a bubble point; `""` when it
does not say), `property_component` (the component that the property refers to, such as the
one of a mole fraction in a phase; `""` for the whole system), `property_compound` (its identity,
as in `compound1..3`; `""` for the whole system, or when the name matches none of the
compounds of the system) and `phases` (the phases that
coexist in the system of the point, as the source lists them, joined by `"; "`, such as
`"Gas; Crystal"` for the frost point of a gas mixture; `""` when it does not say), `crystals` (the
identities of the components, as in `compound1..3`, whose own crystals are among those phases, joined by
`"; "`; `""` when the source does not say, or for a crystal of several components), `experiment` (a
number that the points of one experiment of a database share) and `given1`, `given2`, `given3` with
`given_kind` (the amounts and their scale as the source gives them, also when `composition` converts
`x1..x3`) and `standard_state` (what an activity or an activity coefficient is relative to, such as
`"Pure compound"` or `"Infinite dilution solute"`; `""` when the source does not say), `reference_state` (what a
difference is relative to, such as `"Pure solvent at the same temperature and pressure"`), and `solvent1`,
`solvent2`, `solvent3` with `solvent_kind`, the composition of the solvent without the solute (in a solubility in
two solvents, for example): the amount of each component of the system and the scale of the source, such as
`"Mass fraction"`, `NaN` and `""` when it does not give one.

With `quantities = Unitful` (or the module of another units package that has an extension,
such as DynamicQuantities) the columns `temperature`, `pressure`, `value`, `unc` and
`unc_k2` hold quantities of that package (`temperature` in K, `pressure` in kPa or Pa for
`units = :si`). A column of quantities has one concrete type, which keeps broadcasting fast,
so the selection must contain a single unit: narrow it with `property` first, or an
`ArgumentError` lists the units found. Dimensionless properties stay plain numbers. The
`unit` column is kept as text.

`unit` asks for the columns `value`, `unc` and `unc_k2` in another unit of the same
quantity, for a selection with a single unit: as text (`unit = "mW/m/K"`,
`"Btu/hr/ft/degF"`, `"mbar"`), which the package reads with exact rational arithmetic
(SI prefixes, compound units and the customary units are understood), or as a unit object of
a loaded units package (`unit = u"mW/m/K"`), which also makes the columns quantities of that
package. The dimensions are checked, and `units = :si` cannot be given at the same time. A
degree of temperature is an interval inside a compound unit; a temperature scale with an
offset (`"degC"`) is refused as the unit of a property.

When `unit` (or `temperature_unit`, `pressure_unit`) is an object of a units package, the
package is asked for the unit as text. If the exact parser of this package reads it, the
conversion is done here, exactly, and the package only receives the converted column; if it
does not (a symbol that is not known here), the units package converts. `temperature_unit`
and `pressure_unit` give the columns `temperature` and `pressure` in any unit of those
quantities, as text (`"degC"`, `"degF"`, `"mK"`, `"bar"`, `"mbar"`, `"psi"`, `"N/m2"`) or as
a unit object; `pressure_unit` cannot be combined with `units = :si`.

`states = true` adds a column for each state variable that the points of the selection state
in place of the pressure (see [`StateTable`](@ref)), named after the quantity
(`mass_density`, `molar_volume`, ...) and in its reference unit (`kg/m3`, `m3/mol`, ...; SI
with `units = :si`), `NaN` where a point does not state it; `states = :mass_density` or a
vector of names adds those columns whether the points have them or not. `state_units` gives
other units to these columns, as `temperature_unit` and `pressure_unit` do to theirs: a
`NamedTuple` or pairs from the name of the column to the unit, as text understood by the exact
parser (`(; mass_density = "g/cm3", molar_volume = "cm3/mol")`) or a unit of a units package; it
cannot be combined with `units = :si`. With `quantities`, the state columns are quantities in
their unit too, and [`column_unit`](@ref) gives the unit of each column as text.

`sortby` sorts the points: a column name (`sortby = :temperature`), a pair with a direction
(`:unc_k2 => :desc`) or a list of them, the first being the most important
(`sortby = [:property, :temperature]`); `rev = true` reverses the keys given without a
direction, and `:relative_unc` (`unc_k2 / abs(value)`) is a key too. The sort is stable, and the
points without a value for a key (`NaN`, empty text) go last. When every key is one of `year`,
`doi`, `source`, `property`, `method`, `phase`, `temperature`, `pressure`, `value`, `unc`,
`unc_k`, `unc_level`, `unc_k2` and `relative_unc`, the points are sorted before the columns are
built, which takes less time and memory. With another key (`components`, `x1`, `database`, a
column of `details = true`, ...) the table is built and then sorted by `sort(t; by)`, and so it
is for a selection of several databases; the result is the same. The selection itself is not
reordered. [`sort`](@ref Base.sort(::ThermophysicalDB.PointTable)) tells more about the keys.
"""
function table(
    view::DataView;
    units::Symbol = :native,
    policy::Symbol = :nominal,
    quantities = nothing,
    sortby = nothing,
    rev::Bool = false,
    unit = nothing,
    temperature_unit = nothing,
    pressure_unit = nothing,
    details::Bool = false,
    composition::Union{Nothing,Symbol} = nothing,
    solvent = nothing,
    molar_mass = nothing,
    compounds = nothing,
    density = nothing,
    fetch_molar_mass::Bool = false,
    strict::Bool = false,
    states = false,
    state_units = nothing,
    mixture::Bool = false,
)
    units in TABLE_UNITS ||
        throw(ArgumentError("units must be one of $(TABLE_UNITS), got :$units"))
    unit === nothing ||
        units === :native ||
        throw(ArgumentError("give `unit` or `units = :si`, not both"))
    pressure_unit === nothing ||
        units === :native ||
        throw(ArgumentError("give `pressure_unit` or `units = :si`, not both"))
    state_units === nothing ||
        units === :native ||
        throw(ArgumentError("give `state_units` or `units = :si`, not both"))
    state_units === nothing ||
        states !== false ||
        throw(ArgumentError("`state_units` needs the state columns: give `states` too"))
    ds = view.dataset
    m, ex, rf, pr = ds.measurements, ds.experiments, ds.references, ds.properties
    rows = view.rows
    n = length(rows)

    backend = unit_backend(quantities)
    chosen = unit === nothing ? nothing : choose_unit(view, unit, backend)
    t_choice =
        temperature_unit === nothing ? nothing :
        choose_native_unit(NativeTemperature(), temperature_unit, backend)
    p_choice =
        pressure_unit === nothing ? nothing :
        choose_native_unit(NativePressure(), pressure_unit, backend)
    s_choices = choose_state_units(state_units, backend)

    factor = ones(length(pr))
    offset = zeros(length(pr))
    unit_of = Vector{String}(undef, length(pr))
    for p = 1:length(pr)
        spec = unit_spec(pr.unit[p])
        if chosen !== nothing && spec !== nothing && spec.native == chosen.native
            factor[p] = chosen.factor
            offset[p] = chosen.offset
            unit_of[p] = chosen.text
        elseif units === :si && spec !== nothing
            factor[p] = spec.to_si
            unit_of[p] = spec.si
        else
            unit_of[p] = pr.unit[p]
        end
    end
    pressure_factor = units === :si ? 1.0e3 : 1.0

    # With keys that can be read from the data the rows are sorted here, so the columns are built
    # in their final order; the view that goes on has its rows out of the ascending order that
    # the set operations of a `DataView` need, and is only used by this function.
    presorted = false
    if sortby !== nothing
        sort_order = sort_keys(sortby, rev)
        if presortable(sort_order)
            ordered = presorted_rows(
                view,
                sort_order,
                factor,
                offset,
                unit_of,
                pressure_factor,
                policy,
            )
            view = DataView(ds, ordered)
            rows = view.rows
            presorted = true
        end
    end

    label = Vector{String}(undef, length(ex))
    kinds = Vector{String}(undef, length(ex))
    seen = falses(length(ex))

    source = Vector{String}(undef, n)
    doi = Vector{String}(undef, n)
    year = Vector{Int16}(undef, n)
    components = Vector{String}(undef, n)
    xkind = Vector{String}(undef, n)
    property = Vector{String}(undef, n)
    method = Vector{String}(undef, n)
    phase = Vector{String}(undef, n)
    temperature = Vector{Float64}(undef, n)
    pressure = Vector{Float64}(undef, n)
    x = ntuple(_ -> Vector{Float64}(undef, n), MAX_COMPONENTS)
    value = Vector{Float64}(undef, n)
    unit = Vector{String}(undef, n)
    unc = Vector{Float64}(undef, n)
    unc_k = Vector{Float64}(undef, n)
    unc_level = Vector{Float64}(undef, n)
    unc_k2 = Vector{Float64}(undef, n)

    unsupported = 0
    for (i, r) in enumerate(rows)
        e = m.experiment[r]
        if !seen[e]
            label[e] = system_label(ds, e)
            kinds[e] = kind_label(ds, e)
            seen[e] = true
        end
        ref = ex.reference[e]
        p = m.property[r]
        f = factor[p]
        source[i] = pool_string(ds.sources, rf.source[ref])
        doi[i] = rf.doi[ref]
        year[i] = rf.year[ref]
        components[i] = label[e]
        xkind[i] = kinds[e]
        property[i] = pr.label[p]
        method[i] = pool_string(ds.methods, m.method[r])
        phase[i] = pool_string(ds.phases, m.phase[r])
        temperature[i] = m.temperature[r]
        pressure[i] =
            pressure_factor == 1.0 ? m.pressure[r] :
            clean_float(m.pressure[r] * pressure_factor)
        for j = 1:MAX_COMPONENTS
            x[j][i] = m.composition[j][r]
        end
        o = offset[p]
        value[i] = scaled_value(m.value[r], f, o)
        unit[i] = unit_of[p]
        unc[i] = f == 1.0 ? m.unc[r] : clean_float(m.unc[r] * f)
        unc_k[i] = m.unc_k[r]
        unc_level[i] = m.unc_level[r]
        u2, bad = k2_uncertainty(m.unc[r], m.unc_k[r], m.unc_level[r], policy)
        unc_k2[i] = f == 1.0 ? u2 : clean_float(u2 * f)
        unsupported += bad
    end
    unsupported > 0 && @warn(
        "unc_k2 is NaN where the level of confidence is not one the package knows",
        rows = unsupported,
    )
    columns = (;
        source,
        doi,
        year,
        components,
        xkind,
        property,
        method,
        phase,
        temperature,
        pressure,
        x1 = x[1],
        x2 = x[2],
        x3 = x[3],
        value,
        unit,
        unc,
        unc_k,
        unc_level,
        unc_k2,
    )
    columns = merge(columns, provenance_columns(view))
    details && (columns = merge(columns, detail_columns(ds, rows)))
    mixture && (columns = merge(columns, mixture_columns(ds, rows)))
    state_unit_of = Dict{Symbol,String}()
    if states !== false
        state_cols = state_columns(view, states, units, s_choices)
        columns = merge(columns, state_cols)
        for name in keys(state_cols)
            code = Int(state_code_of(name))
            state_unit_of[name] =
                haskey(s_choices, code) ? s_choices[code].text :
                units === :si ? STATE_UNIT_SPECS[code].si : STATE_UNIT_SPECS[code].native
        end
    end
    if composition !== nothing
        converted = convert_composition(
            view,
            composition;
            solvent,
            molar_mass,
            compounds,
            density,
            fetch_molar_mass,
            strict,
        )
        warn_unconverted(converted; partial = mixture)
        columns = merge(
            columns,
            (;
                xkind = converted.xkind,
                x1 = clean_floats!(converted.x1),
                x2 = clean_floats!(converted.x2),
                x3 = clean_floats!(converted.x3),
            ),
        )
        details && (columns = merge(columns, (; composition_status = converted.status)))
    end
    if t_choice !== nothing
        columns = merge(
            columns,
            (;
                temperature = clean_floats!(
                    convert_choice(t_choice, NativeTemperature(), temperature),
                ),
            ),
        )
    end
    if p_choice !== nothing
        columns = merge(
            columns,
            (;
                pressure = clean_floats!(
                    convert_choice(p_choice, NativePressure(), pressure),
                ),
            ),
        )
    end
    for choice in Iterators.flatten(((chosen, t_choice, p_choice), values(s_choices)))
        backend === nothing && choice !== nothing && (backend = choice.backend)
    end
    temperature_unit = t_choice === nothing ? "K" : t_choice.text
    pressure_unit = p_choice !== nothing ? p_choice.text : units === :si ? "Pa" : "kPa"
    if backend !== nothing
        columns = attach_units(columns, units, backend, chosen, t_choice, p_choice)
        columns = attach_state_units(columns, units, backend, s_choices)
    end
    result = PointTable(columns, temperature_unit, pressure_unit, 0, state_unit_of)
    return finish_sort(result, sortby, rev, presorted)
end

# The identity of a compound for the columns of a mixture: its InChIKey, or the key of the
# compound table when it has none.
compound_identity(t::CompoundTable, c::Integer) =
    isempty(t.inchikey[c]) ? t.key[c] : t.inchikey[c]

# The columns of `table(...; mixture = true)`: the compound of each component of the system
# (`compound1..3`), the phase in which the source gives the amount of each component
# (`xphase1..3`, `""` when it does not say) and the component that the property refers to
# (`property_component`, a name, `""` for the whole system) and the phases that coexist in the
# system (`phases`, joined by `"; "`).
function mixture_columns(ds::Dataset, rows::AbstractVector{<:Integer})
    ex, m = ds.experiments, ds.measurements
    phase_of = ntuple(
        j -> extra_texts(ds, :experiment, "variable_phase:composition:$j"),
        MAX_COMPONENTS,
    )
    system_phases = extra_texts(ds, :experiment, "phases")
    component_of = extra_texts(ds, :measurement, "property_component")
    standard_of = extra_texts(ds, :measurement, "standard_state")
    reference_of = extra_texts(ds, :measurement, "reference_state")
    n = length(rows)
    compound = ntuple(_ -> Vector{String}(undef, n), MAX_COMPONENTS)
    xphase = ntuple(_ -> Vector{String}(undef, n), MAX_COMPONENTS)
    property_component = Vector{String}(undef, n)
    property_compound = Vector{String}(undef, n)
    standard_state = Vector{String}(undef, n)
    reference_state = Vector{String}(undef, n)
    phases = Vector{String}(undef, n)
    experiment = Vector{Int}(undef, n)
    given = ntuple(_ -> Vector{Float64}(undef, n), MAX_COMPONENTS)
    given_kind = Vector{String}(undef, n)
    kinds = Dict{Int,String}()
    for (i, r) in enumerate(rows)
        e = m.experiment[r]
        phases[i] = system_phases[e]
        experiment[i] = e
        given_kind[i] = get!(() -> kind_label(ds, e), kinds, Int(e))
        nc = Int(ex.ncomp[e])
        for j = 1:MAX_COMPONENTS
            inside = j <= nc && ex.components[j][e] != NO_ID
            compound[j][i] =
                inside ? compound_identity(ds.compounds, ex.components[j][e]) : ""
            xphase[j][i] = inside ? phase_of[j][e] : ""
            given[j][i] = m.composition[j][r]
        end
        property_component[i] = component_of[r]
        property_compound[i] = named_compound(ds, e, component_of[r])
        standard_state[i] = standard_of[r]
        reference_state[i] = reference_of[r]
    end
    return (;
        compound1 = compound[1],
        compound2 = compound[2],
        compound3 = compound[3],
        xphase1 = xphase[1],
        xphase2 = xphase[2],
        xphase3 = xphase[3],
        property_component,
        property_compound,
        phases,
        crystals = crystal_column(ds, rows),
        experiment,
        given1 = given[1],
        given2 = given[2],
        given3 = given[3],
        given_kind,
        standard_state,
        reference_state,
        solvent_columns(ds, rows)...,
    )
end

# The components whose crystals are among the phases of the system of each point (see `mixture_columns`).
function crystal_column(ds::Dataset, rows::AbstractVector{<:Integer})
    cd, m = ds.conditions, ds.measurements
    out = fill("", length(rows))
    # the label of a condition with the role `:phase` is the name of the phase
    crystalline = map(1:length(ds.condition_labels)) do k
        name = pool_string(ds.condition_labels, k)
        startswith(name, "Crystal") && !occursin("intercomponent", name)
    end
    any(crystalline) || return out
    of_experiment = Dict{Int32,String}()
    for i in eachindex(cd.label)
        CONDITION_ROLES[cd.role[i]] === :phase || continue
        CONDITION_SCOPES[cd.scope[i]] === :experiment || continue
        (cd.label[i] == NO_ID || !crystalline[cd.label[i]]) && continue
        cd.component[i] == NO_ID && continue
        key = compound_identity(ds.compounds, cd.component[i])
        known = get(of_experiment, cd.row[i], "")
        of_experiment[cd.row[i]] = isempty(known) ? key : string(known, "; ", key)
    end
    for (q, r) in enumerate(rows)
        out[q] = get(of_experiment, m.experiment[r], "")
    end
    return out
end

const SOLVENT_LABEL = "Solvent: "

# The composition of the solvent of each point (see `mixture_columns`), which the source gives as a condition
# of the experiment or of the point. A point with more than one scale keeps the first.
function solvent_columns(ds::Dataset, rows::AbstractVector{<:Integer})
    cd, ex, m = ds.conditions, ds.experiments, ds.measurements
    n = length(rows)
    amount = ntuple(_ -> fill(NaN, n), MAX_COMPONENTS)
    kind = fill("", n)
    columns = (;
        solvent1 = amount[1],
        solvent2 = amount[2],
        solvent3 = amount[3],
        solvent_kind = kind,
    )
    labels = [
        startswith(l, SOLVENT_LABEL) for
        l in (pool_string(ds.condition_labels, k) for k = 1:length(ds.condition_labels))
    ]
    any(labels) || return columns
    of_experiment, of_point = Dict{Int32,Vector{Int}}(), Dict{Int32,Vector{Int}}()
    for i in eachindex(cd.label)
        cd.label[i] != NO_ID && labels[cd.label[i]] || continue
        owner = CONDITION_SCOPES[cd.scope[i]] === :experiment ? of_experiment : of_point
        push!(get!(() -> Int[], owner, cd.row[i]), i)
    end
    for (q, r) in enumerate(rows)
        e = m.experiment[r]
        for owner in ((of_point, r), (of_experiment, e)),
            i in get(first(owner), Int32(last(owner)), ())

            scale = chopprefix(pool_string(ds.condition_labels, cd.label[i]), SOLVENT_LABEL)
            isempty(kind[q]) && (kind[q] = scale)
            kind[q] == scale || continue
            j = findfirst(j -> ex.components[j][e] == cd.component[i], 1:Int(ex.ncomp[e]))
            j === nothing || (amount[j][q] = cd.value[i])
        end
    end
    return columns
end

# The identity of the compound of the system of experiment `e` that `name` (a name of the source,
# its formula or its InChIKey) is; `""` when it is none of them.
function named_compound(ds::Dataset, e::Integer, name::AbstractString)
    isempty(name) && return ""
    ex, ct = ds.experiments, ds.compounds
    for j = 1:Int(ex.ncomp[e])
        c = ex.components[j][e]
        c == NO_ID && continue
        (name in ct.names[c] || name == ct.formula[c] || name == ct.inchikey[c]) &&
            return compound_identity(ct, c)
    end
    return ""
end

# The units of `STATE_QUANTITIES`; the catalog has those of the archive, where no property is
# given in kJ/kg.
const STATE_UNIT_SPECS = map(
    q -> something(
        unit_spec(q.unit),
        UnitSpec(q.unit, q.unit, replace(q.unit, "kJ" => "J")),
    ),
    STATE_QUANTITIES,
)

# The entries of `state_units`: a `NamedTuple`, a dictionary, a pair or a vector of pairs.
state_unit_entries(x::NamedTuple) = pairs(x)
state_unit_entries(x::AbstractDict) = x
state_unit_entries(x::Pair) = (x,)
state_unit_entries(x::AbstractVector{<:Pair}) = x
state_unit_entries(x) = throw(
    ArgumentError(
        "state_units is a NamedTuple or pairs from a state column to its unit, got $(typeof(x))",
    ),
)

# The unit asked for each state column, by the code of its quantity: the conversion of the
# column from the reference unit of the quantity, as for `value` (see `choose_unit`).
function choose_state_units(state_units, backend)
    choices = Dict{Int,Any}()
    state_units === nothing && return choices
    for (name, unit) in state_unit_entries(state_units)
        code = Int(state_code_of(Symbol(name)))
        haskey(choices, code) &&
            throw(ArgumentError("state_units gives the unit of `$name` twice"))
        choices[code] = spec_choice(STATE_UNIT_SPECS[code], unit, backend)
    end
    return choices
end

# The state columns as quantities: each one has the unit asked for or its reference unit (SI
# with `units = :si`), so each is one broadcast through a function barrier.
function attach_state_units(columns::NamedTuple, units::Symbol, backend, s_choices)
    attached = map(keys(columns)) do name
        column = columns[name]
        name in STATE_QUANTITY_NAMES || return column
        code = Int(state_code_of(name))
        spec = STATE_UNIT_SPECS[code]
        choice = get(s_choices, code, nothing)
        tag = if choice === nothing
            parse_unit(backend, units === :si ? spec.si : spec.unitful)
        elseif choice.tag === nothing   # text, given before the units package was known
            parse_text_unit(backend, choice.text)
        else
            choice.tag
        end
        return attach_unit(backend, column, tag)
    end
    return NamedTuple{keys(columns)}(attached)
end

# The columns of `table(...; states)`, in the order of `STATE_QUANTITIES`.
function state_columns(view::DataView, states, units::Symbol, s_choices = Dict{Int,Any}())
    codes = if states === true
        st = view.dataset.states
        present = falses(length(STATE_QUANTITIES))
        for r in view.rows, j in state_rows(st, r)
            present[st.quantity[j]] = true
        end
        findall(present)
    elseif states isa Union{Symbol,Integer}
        [Int(state_code_of(states))]
    else
        sort!(unique!([Int(state_code_of(s)) for s in states]))
    end
    names = Symbol[STATE_QUANTITIES[c].name for c in codes]
    columns = map(codes) do c
        column = state_column(view, c)
        choice = get(s_choices, c, nothing)
        if choice !== nothing
            f = choice.factor
            column = f == 1.0 ? column : clean_floats!(column .* f)
        elseif units === :si
            f = STATE_UNIT_SPECS[c].to_si
            f == 1.0 || (column = clean_floats!(column .* f))
        end
        column
    end
    return NamedTuple{Tuple(names)}(Tuple(columns))
end

# A value in the unit asked for: `f` is the scale and `o` the offset of the conversion.
@inline scaled_value(x, f, o) =
    f == 1.0 && iszero(o) ? x : clean_float(iszero(o) ? x * f : muladd(x, f, o))

# The unit asked for the temperature or the pressure: as text, converted by the exact
# arithmetic of the package (kelvin and kilopascal are the native units; degC and degF have an
# offset); as a unit object of a units package, the package gives its name as text and, when
# the exact parser reads it, the conversion is the same one; otherwise the package converts.
function choose_native_unit(kind, unit, backend)
    if unit isa Union{AbstractString,Symbol}
        text = String(unit)
        affine = FloatAffine(inv(named_unit(kind, text)))
        tag = backend === nothing ? nothing : parse_text_unit(backend, text)
        return (; affine, text, backend = nothing, tag)
    end
    owner = backend === nothing ? backend_of(unit) : backend
    text = unit_text(owner, unit)
    exact = text === nothing ? nothing : try_named_unit(kind, text)
    affine = exact === nothing ? nothing : FloatAffine(inv(exact))
    return (; affine, text = string(unit), backend = owner, tag = unit)
end

function convert_choice(choice, kind, column::Vector{Float64})
    choice.affine !== nothing && return apply(column, choice.affine)
    return Float64[convert_native(x, kind, choice.tag) for x in column]
end

# The unit asked for the columns `value`, `unc` and `unc_k2`. The selection must have one
# unit of the catalog; `unit` is text (understood by the exact parser, with SI prefixes and
# compound units) or a unit object of a units package, and then the package gives the factor.
function choose_unit(view::DataView, unit, backend)
    ds = view.dataset
    natives = unique(ds.properties.unit[ds.measurements.property[view.rows]])
    isempty(natives) && return nothing
    length(natives) > 1 && throw(
        ArgumentError(
            "`unit` needs a single unit, but the selection mixes " *
            join(map(repr, natives), ", ") *
            "; narrow it with `property` first",
        ),
    )
    spec = unit_spec(only(natives))
    spec === nothing && throw(
        ArgumentError(
            "the unit \"$(only(natives))\" of this selection is not in the catalog, " *
            "so it cannot be converted",
        ),
    )
    return spec_choice(spec, unit, backend)
end

# A unit given as text in the syntax of the exact parser (`"g/cm3"`, `"mPa s"`), as a unit of
# the units package, whose parser wants the exponents and the products written out
# (`"g/cm^3"`, `"mPa*s"`).
parse_text_unit(backend, text::AbstractString) = parse_unit(backend, uparse_syntax(text))

function uparse_syntax(text::AbstractString)
    out = replace(strip(text), r"(?<=[A-Za-zµμΩ])(-?\d+)" => s"^\1")
    return replace(out, r"\s*\*\s*|\s+" => "*")
end

# The conversion of a column in the unit of `spec` into `unit`.
function spec_choice(spec::UnitSpec, unit, backend)
    if unit isa Union{AbstractString,Symbol}
        text = String(unit)
        affine = quantity_affine(spec, text)
        affine === nothing && throw(
            ArgumentError(
                "cannot read \"$text\" as a unit; the manual lists the symbols the package knows",
            ),
        )
        tag = backend === nothing ? nothing : parse_text_unit(backend, text)
        return property_choice(spec, affine, text, nothing, tag)
    end
    owner = backend === nothing ? backend_of(unit) : backend
    # The package gives the unit as text; if the exact parser reads it, everything is done
    # here and the units package only receives the column. If it does not (a symbol it does
    # not know), the units package gives the factor.
    written = unit_text(owner, unit)
    affine = written === nothing ? nothing : quantity_affine(spec, written)
    if affine === nothing
        factor = Float64(backend_factor(owner, parse_unit(owner, spec.unitful), unit))
        return (;
            native = spec.native,
            factor,
            offset = 0.0,
            text = string(unit),
            backend = owner,
            tag = unit,
        )
    end
    return property_choice(spec, affine, string(unit), owner, unit)
end

# `affine` converts the unit asked for into the native unit of the property; the column is
# converted the other way. The uncertainty is an interval and takes the scale only.
function property_choice(spec, affine, text, backend, tag)
    forward = FloatAffine(inv(affine))
    return (;
        native = spec.native,
        factor = forward.scale,
        offset = forward.offset,
        text,
        backend,
        tag,
    )
end

# The text of a unit of the `unit` column in the syntax the units packages read: native
# strings go through the catalog ("kg/m3" is not valid Unitful syntax); SI strings are
# already written for `uparse`.
function backend_unit_text(text::AbstractString, units::Symbol)
    units === :si && return String(text)
    spec = unit_spec(text)
    spec === nothing &&
        throw(ArgumentError("the unit \"$text\" has no equivalent in the catalog"))
    return spec.unitful
end

attach_or_keep(backend, column, ::Nothing) = column
attach_or_keep(backend, column, unit) = attach_unit(backend, column, unit)

# The backend is chosen by the user once per call; the unit is only known at run time (it
# is the unit of the selected property), so every conversion is a call through a function
# barrier, compiled per concrete unit type, and the work is one broadcast per column.
function attach_units(
    columns::NamedTuple,
    units::Symbol,
    backend,
    chosen = nothing,
    t_choice = nothing,
    p_choice = nothing,
)
    present = unique(columns.unit)
    length(present) > 1 && throw(
        ArgumentError(
            "quantities need a single unit, but the selection mixes " *
            join(map(repr, present), ", ") *
            "; narrow it with `property` first",
        ),
    )
    text = isempty(present) ? "" : only(present)
    unit = if chosen !== nothing && text == chosen.text
        chosen.tag
    else
        isempty(text) ? nothing : parse_unit(backend, backend_unit_text(text, units))
    end
    return merge(
        columns,
        (;
            temperature = attach_unit(
                backend,
                columns.temperature,
                t_choice === nothing ? parse_unit(backend, "K") : t_choice.tag,
            ),
            pressure = attach_unit(
                backend,
                columns.pressure,
                if p_choice === nothing
                    parse_unit(backend, units === :si ? "Pa" : "kPa")
                else
                    p_choice.tag
                end,
            ),
            value = attach_or_keep(backend, columns.value, unit),
            unc = attach_or_keep(backend, columns.unc, unit),
            unc_k2 = attach_or_keep(backend, columns.unc_k2, unit),
        ),
    )
end

# ----------------------------------------------------------------------------------
# Tables.jl
# ----------------------------------------------------------------------------------

Tables.istable(::Type{DataView}) = true
Tables.columnaccess(::Type{DataView}) = true
Tables.columns(view::DataView) = parent(table(view))

# ----------------------------------------------------------------------------------
# Display
# ----------------------------------------------------------------------------------

const DISPLAY_COLUMNS = (
    :components => "components",
    :property => "property",
    :temperature => "T [K]",
    :pressure => "p [kPa]",
    :x1 => "x1",
    :x2 => "x2",
    :x3 => "x3",
    :value => "value",
    :unit => "unit",
    :unc_k2 => "U(k=2)",
)

function display_cell(x::AbstractString)
    return length(x) > 34 ? first(x, 33) * "…" : String(x)
end
display_cell(x::Real) = isnan(x) ? "" : string(round(x; sigdigits = 6))
display_cell(x) = isfinite(x) ? display_cell(string(x)) : ""

function Base.show(io::IO, view::DataView)
    return print(io, "DataView(", length(view), " points)")
end

function Base.show(io::IO, ::MIME"text/plain", view::DataView; maxrows::Int = 12)
    total = length(view.dataset.measurements)
    println(io, "DataView: ", length(view), " of ", total, " points")
    isempty(view.rows) && return nothing
    shown = DataView(view.dataset, view.rows[1:min(end, maxrows)])
    print_points(io, table(shown), length(shown), length(view) - length(shown))
    return nothing
end

# The columns `print_points` shows: those of `DISPLAY_COLUMNS` (plus `database` when the table has
# it) with the units of a `PointTable`; a table narrowed to some columns shows every column it
# has, under the same headers.
function display_columns(cols)
    labelled = DISPLAY_COLUMNS
    if cols isa PointTable
        temperature_label = "T [" * getfield(cols, :temperature_unit) * "]"
        pressure_label = "p [" * getfield(cols, :pressure_unit) * "]"
        labelled = map(labelled) do entry
            name = first(entry)
            name === :temperature ? (name => temperature_label) :
            name === :pressure ? (name => pressure_label) : entry
        end
        # the state columns, after the conditions, with their units
        states = sort!(
            [
                name => string(name, " [", unit, "]") for
                (name, unit) in getfield(cols, :state_units)
            ];
            by = entry -> state_code_of(first(entry)),
        )
        if !isempty(states)
            at = findfirst(entry -> first(entry) === :pressure, labelled)
            labelled = (labelled[1:at]..., states..., labelled[(at+1):end]...)
        end
    end
    if all(entry -> haskey(cols, first(entry)), labelled)
        return haskey(cols, :database) ? ((:database => "database"), labelled...) : labelled
    end
    labels = Dict(labelled)
    return Pair{Symbol,String}[
        name => get(labels, name, String(name)) for name in keys(cols)
    ]
end

# Prints `n` rows of a point table (the columns of `display_columns`) and the number of points
# left out.
function print_points(io::IO, cols, n::Integer, hidden::Integer)
    display = display_columns(cols)
    names = first.(display)
    cells = [[display_cell(cols[name][i]) for i = 1:n] for name in names]
    # Columns that are entirely empty (e.g. x3 for binaries) are not worth the width.
    keep = [j for j in eachindex(names) if any(!isempty, cells[j])]
    headers = [last(display[j]) for j in keep]
    widths =
        [max(length(headers[k]), maximum(length, cells[keep[k]])) for k in eachindex(keep)]
    numeric = [cols[names[j]] isa Vector{Float64} for j in keep]
    pad(text, k) = numeric[k] ? lpad(text, widths[k]) : rpad(text, widths[k])
    println(io, join((pad(headers[k], k) for k in eachindex(keep)), "  "))
    println(io, join((repeat("─", widths[k]) for k in eachindex(keep)), "  "))
    for i = 1:n
        println(io, join((pad(cells[keep[k]][i], k) for k in eachindex(keep)), "  "))
    end
    hidden > 0 && println(io, "… and ", hidden, " more points")
    blank = any(j -> any(isempty, cells[j]), keep)
    blank && println(io, "(a blank cell is a value that the source does not give)")
    return nothing
end
