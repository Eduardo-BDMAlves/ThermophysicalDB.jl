# The tie lines of a selection: the measurements of two fluid phases in equilibrium whose compositions
# are both complete. ThermoML stores every mole or mass fraction as a point of its own, so the points of one
# measurement have to be put together before a model can be compared with it.

const MOLE_FRACTION = "Mole fraction"
const MASS_FRACTION = "Mass fraction"
const FRACTIONS = (MOLE_FRACTION, MASS_FRACTION)
# what one measurement of two phases has: fractions, and the pressure or the temperature when it was
# measured instead of being fixed
const TIE_LINE_STATES =
    ("Vapor or sublimation pressure", "Boiling temperature at pressure P")
const TIE_LINE_POINTS = (FRACTIONS..., TIE_LINE_STATES...)

# How far from 1 the fractions of a phase may add up to when the source gives all of them.
const TIE_LINE_SUM_TOLERANCE = 0.01

"""
    TieLines

The tie lines of a selection, from [`tie_lines`](@ref): a table with one row for each measurement of
two fluid phases in equilibrium, and one for each pair of phases when there are three. The columns are

  - `components`, and `compound1`, `compound2`, `compound3` (the InChIKeys);
  - `temperature` (K) and `pressure` (kPa, `NaN` when the source does not give it);
  - `phase1` and `phase2`, and the mole fractions of the components in each: `x1`, `x2`, `x3` in the
    first phase and `y1`, `y2`, `y3` in the second (`NaN` for the third component of a binary). A gas is
    always the second phase;
  - `source`, `doi` and `year`, and `npoints`, how many points of the selection the row has.

`lines.x1` is a column, `lines[3]` a row, and `lines[1:10]`, `lines[lines.temperature .> 300]` and
`filter(row -> row.x1 < 0.2, lines)` are `TieLines` with some of the rows. `DataFrame(lines)` and every
other consumer of Tables.jl take it, and `points(lines)` gives the points of its rows as a selection.
"""
struct TieLines{V,NT<:NamedTuple}
    view::V
    columns::NT
    # the positions in `view` of the points of each row
    rows::Vector{Vector{Int}}
    # the measurements that are not here: without two complete phases, with more than one value for the
    # same fraction, and in mass fractions without the molar masses
    left_out::@NamedTuple{incomplete::Int, repeated::Int, no_molar_mass::Int}
end

"""
    tie_lines(source; filters...) -> TieLines

Put together the points of each measurement of two fluid phases in equilibrium (liquid + gas or
liquid + liquid, of two or three components): one row with the temperature, the pressure and the
complete composition of both phases. `source` is a database or a selection of it, and `filters` are
those of [`points`](@ref).

ThermoML stores each mole fraction that was measured as a point, so a tie line of a ternary is
usually three points: the experiment fixes one mole fraction, and the last one of each phase is what
is missing to 1. A measurement in mass fractions is completed in the same way and then converted to mole
fractions, with the molar masses that the experiment states or those of the compound database.

A measurement of three phases (two liquids and a gas, for example) has one row for each pair of its
complete phases, which are the sides of its triangle in a ternary diagram.

A measurement is left out, and counted in what the table shows, when it does not have two complete
phases, when it has two values for the same fraction, or when it is in mass fractions and a molar mass
is not known. Nothing is interpolated: the rows are what the articles report. Equilibria with a solid are not
tie lines of two fluids and do not count.

```julia
lines = tie_lines(db; component = ["water", "ethanol", "ethyl acetate"], match = :all)
some = filter(row -> 290 < row.temperature < 310, lines)
fit_plan(points(some), NRTL, ["water", "ethanol", "ethyl acetate"])
```

A fit of a model of a mixture makes the same rows by itself, see [`fit_data`](@ref).
"""
tie_lines(db::Database; filters...) = tie_lines(points(db; filters...))
tie_lines(ds::Dataset; filters...) = tie_lines(points(ds; filters...))
function tie_lines(source::Union{DataView,DatabaseView}; filters...)
    view = tie_line_points(isempty(filters) ? source : points(source; filters...))
    isempty(view) && return TieLines(
        view,
        tie_line_columns(nothing, empty_tie_lines()),
        Vector{Int}[],
        (; incomplete = 0, repeated = 0, no_molar_mass = 0),
    )
    t = parent(table(view; mixture = true))
    masses = tie_line_masses(view)
    found = find_tie_lines(
        t,
        t.temperature,
        t.pressure .* 1.0e3,
        compound -> get(masses, compound, NaN),
    )
    return TieLines(view, tie_line_columns(t, found), found.rows, found.left_out)
end

# The points of a selection that can be part of a tie line.
function tie_line_points(v::DataView)
    ds = v.dataset
    wanted = [label in TIE_LINE_POINTS for label in ds.properties.label]
    property = ds.measurements.property
    return DataView(ds, Int32[r for r in v.rows if wanted[property[r]]])
end
tie_line_points(v::DatabaseView) =
    DatabaseView(v.database, v.index, map(tie_line_points, v.parts), v.repeats)

# The molar masses (g/mol) of the compounds of the mass fractions of a selection, by their identity.
tie_line_masses(v::DatabaseView) =
    mapreduce(p -> tie_line_masses(p, compounds_of(v.database)), merge, v.parts)
function tie_line_masses(v::DataView, compounds = nothing)
    ds = v.dataset
    ex, m = ds.experiments, ds.measurements
    in_mass = [label == MASS_FRACTION for label in ds.properties.label]
    any(in_mass) || return Dict{String,Float64}()
    used = unique!(Int32[m.experiment[r] for r in v.rows if in_mass[m.property[r]]])
    ids = unique!(Int32[ex.components[j][e] for e in used for j = 1:Int(ex.ncomp[e])])
    isempty(ids) && return Dict{String,Float64}()
    masses, _ = resolve_molar_masses(ds, sort!(ids), nothing, compounds, false)
    return Dict(compound_identity(ds.compounds, c) => mass for (c, mass) in masses)
end

empty_tie_lines() = (;
    rows = Vector{Int}[],
    measurement = Int[],
    T = Float64[],
    p = Float64[],
    phase1 = String[],
    phase2 = String[],
    x = NTuple{3,Float64}[],
    y = NTuple{3,Float64}[],
)

# The tie lines of the points of the table `t` (made with `mixture = true`), with the temperature `T`
# in K and the pressure `p` in Pa of each point: for each one the points (`rows`), the number of its
# measurement (the pairs of three phases have the same one), the state, the names of the
# phases and the mole fractions in the order of the components of the system. `mass` gives the molar mass
# of a compound (`NaN` when it is not known), for the measurements in mass fractions.
function find_tie_lines(t::NamedTuple, T, p, mass::F = Returns(NaN)) where {F}
    database = haskey(t, :database) ? t.database : nothing
    given = (t.given1, t.given2, t.given3)
    index =
        Dict{Tuple{String,String,String,Int,Float64,Float64,Float64,Float64,Float64},Int}()
    groups = Vector{Int}[]
    for i in eachindex(T)
        t.property[i] in TIE_LINE_POINTS || continue
        isempty(t.compound2[i]) && continue
        has_solid_phase(t.phases[i]) && continue
        key = (
            database === nothing ? "" : database[i],
            t.source[i],
            t.doi[i],
            t.experiment[i],
            T[i],
            p[i],
            given[1][i],
            given[2][i],
            given[3][i],
        )
        g = get!(index, key) do
            push!(groups, Int[])
            length(groups)
        end
        push!(groups[g], i)
    end
    measured = measured_states(t, T, p, given)
    out = empty_tie_lines()
    incomplete = repeated = no_molar_mass = 0
    for rows in groups
        any(i -> t.property[i] in FRACTIONS, rows) || continue
        status, state = measured_equilibrium(t, rows, T, p, mass)
        if status === :ok
            state =
                with_state!(rows, state, measured, state_key(t, first(rows), T, p, given))
            push_tie_lines!(out, t, rows, state)
        elseif status === :repeated
            repeated += 1
        elseif status === :no_molar_mass
            no_molar_mass += 1
        else
            incomplete += 1
        end
    end
    return (; out..., left_out = (; incomplete, repeated, no_molar_mass))
end

# One tie line for each pair of the phases of a measurement. The gas is the last phase, so the pair of two
# liquids comes before those of a liquid and the gas.
function push_tie_lines!(out, t, rows, state)
    number = isempty(out.measurement) ? 1 : last(out.measurement) + 1
    phases = state.phases
    for j in eachindex(phases), k = (j+1):length(phases)
        (phase1, x), (phase2, y) = phases[j], phases[k]
        inside(r) = t.property[r] in TIE_LINE_STATES || t.phase[r] in (phase1, phase2)
        own = filter(inside, rows)
        # two phases that the experiment fixed
        isempty(own) && continue
        push!(out.rows, own)
        push!(out.measurement, number)
        push!(out.T, state.T)
        push!(out.p, state.p)
        push!(out.phase1, phase1)
        push!(out.phase2, phase2)
        push!(out.x, x)
        push!(out.y, y)
    end
    return out
end

# What tells one state of an article, in whichever of its experiments it is.
state_key(t, i, T, p, given) = (
    haskey(t, :database) ? t.database[i] : "",
    t.source[i],
    t.doi[i],
    t.compound1[i],
    t.compound2[i],
    t.compound3[i],
    T[i],
    p[i],
    map(g -> g[i], given),
)

# The measured temperatures and pressures, by their state: an article may report the boiling
# temperatures in one experiment and the compositions of the vapor in another. Each has the value (`NaN`
# when the state has two) and its point.
function measured_states(t, T, p, given)
    # a selection without points
    isempty(T) && return Dict{Tuple{},Tuple{Float64,Int}}()
    K = typeof(state_key(t, 1, T, p, given))
    out = Dict{K,Tuple{Float64,Int}}()
    for i in eachindex(T)
        t.property[i] in TIE_LINE_STATES || continue
        value = t.value[i] * unit_si_factor(t.unit[i])
        key = state_key(t, i, T, p, given)
        out[key] = (haskey(out, key) && first(out[key]) != value ? NaN : value, i)
    end
    return out
end

# Complete the temperature or the pressure of a measurement, adding its point to `rows`.
function with_state!(rows, state, measured, key)
    isfinite(state.T) && isfinite(state.p) && return state
    value, i = get(measured, key, (NaN, 0))
    isfinite(value) || return state
    push!(rows, i)
    isfinite(state.T) || return merge(state, (; T = value))
    return merge(state, (; p = value))
end

# The state of the points `rows` of one measurement: `(:ok, (; T, p, phases))` with the name and the mole
# fractions of each complete phase, a gas the last one, or why it has no tie line.
function measured_equilibrium(t::NamedTuple, rows, T, p, mass::F) where {F}
    i = first(rows)
    # the one scale of the measurement
    scale = t.property[rows[findfirst(r -> t.property[r] in FRACTIONS, rows)]]
    compounds = (t.compound1[i], t.compound2[i], t.compound3[i])
    nc = count(!isempty, compounds)
    fractions = Dict{String,Vector{Float64}}()
    of_phase(name) = get!(() -> fill(NaN, nc), fractions, name)
    for (j, (given, phase)) in
        enumerate(((t.given1, t.xphase1), (t.given2, t.xphase2), (t.given3, t.xphase3)))
        (j <= nc && isfinite(given[i])) || continue
        t.given_kind[i] == scale && !isempty(phase[i]) || return :incomplete, nothing
        of_phase(phase[i])[j] = given[i]
    end
    temperature, pressure = T[i], p[i]
    for r in rows
        value = t.value[r]
        isfinite(value) || return :incomplete, nothing
        if t.property[r] in FRACTIONS
            t.property[r] == scale || return :incomplete, nothing
            j = findfirst(==(t.property_compound[r]), compounds)
            (j === nothing || j > nc || isempty(t.phase[r])) && return :incomplete, nothing
            x = of_phase(t.phase[r])
            isnan(x[j]) || return :repeated, nothing
            x[j] = value
        elseif t.property[r] == TIE_LINE_STATES[1]
            isnan(pressure) || return :repeated, nothing
            pressure = value * unit_si_factor(t.unit[r])
        else
            isnan(temperature) || return :repeated, nothing
            temperature = value
        end
    end
    filter!(complete_phase! ∘ last, fractions)
    length(fractions) >= 2 || return :incomplete, nothing
    if scale == MASS_FRACTION
        M = [mass(compounds[j]) for j = 1:nc]
        all(m -> isfinite(m) && m > 0, M) || return :no_molar_mass, nothing
        foreach(w -> mole_fractions!(w, M), values(fractions))
    end
    names = sort!(collect(keys(fractions)); by = f -> (is_gas_phase(f), f))
    padded(x) = ntuple(j -> j <= nc ? x[j] : NaN, 3)
    phases = [(name, padded(fractions[name])) for name in names]
    return :ok, (; T = temperature, p = pressure, phases)
end

# The mole fractions of a phase from its mass fractions `w`, in place.
function mole_fractions!(w::Vector{Float64}, M::Vector{Float64})
    w ./= M
    w ./= sum(w)
    return w
end

is_gas_phase(phase::AbstractString) =
    startswith(phase, "Gas") || startswith(phase, "Vapor") || startswith(phase, "Air")

# Fill the one fraction that a phase may lack, and say whether the phase is then complete.
function complete_phase!(x::Vector{Float64})
    all(v -> isnan(v) || 0 <= v <= 1, x) || return false
    missing_ = findall(isnan, x)
    isempty(missing_) && return abs(sum(x) - 1) <= TIE_LINE_SUM_TOLERANCE
    length(missing_) == 1 || return false
    # the digits of the source, without the rounding error of the sum
    rest = round(1 - sum(v for v in x if !isnan(v)); digits = 10)
    rest >= 0 || return false
    x[only(missing_)] = rest
    return true
end

function tie_line_columns(t, found)
    first_points = map(first, found.rows)
    of(name, T = String) = t === nothing ? T[] : t[name][first_points]
    columns = (;
        components = of(:components),
        temperature = found.T,
        pressure = found.p ./ 1.0e3,
        phase1 = found.phase1,
        phase2 = found.phase2,
        x1 = [x[1] for x in found.x],
        x2 = [x[2] for x in found.x],
        x3 = [x[3] for x in found.x],
        y1 = [y[1] for y in found.y],
        y2 = [y[2] for y in found.y],
        y3 = [y[3] for y in found.y],
        npoints = map(length, found.rows),
        source = of(:source),
        doi = of(:doi),
        year = of(:year, Int16),
        compound1 = of(:compound1),
        compound2 = of(:compound2),
        compound3 = of(:compound3),
    )
    t !== nothing &&
        haskey(t, :database) &&
        (columns = merge(columns, (; database = of(:database))))
    return columns
end

# ---- a table --------------------------------------------------------------------------------

Base.parent(l::TieLines) = getfield(l, :columns)
Base.length(l::TieLines) = length(getfield(l, :rows))
Base.isempty(l::TieLines) = length(l) == 0
Base.firstindex(::TieLines) = 1
Base.lastindex(l::TieLines) = length(l)
Base.keys(l::TieLines) = keys(parent(l))
Base.propertynames(l::TieLines, private::Bool = false) = keys(l)
Base.getindex(l::TieLines, name::Symbol) = getproperty(l, name)
Base.IteratorEltype(::Type{<:TieLines}) = Base.EltypeUnknown()

function Base.getproperty(l::TieLines, name::Symbol)
    haskey(parent(l), name) || throw(
        ArgumentError(
            "the tie lines have no column :$name; the columns are $(join(string.(':', keys(l)), ", "))",
        ),
    )
    return parent(l)[name]
end

function Base.getindex(l::TieLines, i::Integer)
    1 <= i <= length(l) || throw(BoundsError(l, i))
    return map(c -> c[i], parent(l))
end

Base.getindex(l::TieLines, rows::AbstractVector{<:Integer}) = TieLines(
    getfield(l, :view),
    map(c -> c[rows], parent(l)),
    getfield(l, :rows)[rows],
    getfield(l, :left_out),
)

Base.iterate(l::TieLines, i::Int = 1) = i > length(l) ? nothing : (l[i], i + 1)
Base.filter(f, l::TieLines) = l[findall(f, collect(l))]

Tables.istable(::Type{<:TieLines}) = true
Tables.columnaccess(::Type{<:TieLines}) = true
Tables.columns(l::TieLines) = parent(l)
Tables.schema(l::TieLines) = Tables.schema(parent(l))

"""
    points(lines::TieLines; filters...) -> selection

The points of the rows of `lines`, as a selection of the database that they came from: what
[`fit_plan`](@ref), [`table`](@ref) and the figures take.
"""
function points(l::TieLines; filters...)
    view = getfield(l, :view)
    chosen =
        chosen_points(view, unique!(sort!(reduce(vcat, getfield(l, :rows); init = Int[]))))
    return isempty(filters) ? chosen : points(chosen; filters...)
end

chosen_points(v::DataView, positions) =
    DataView(v.dataset, sort!(Int32.(v.rows[positions])))
function chosen_points(v::DatabaseView, positions)
    index, parts_ = Int[], DataView[]
    offset = 0
    for (k, part) in zip(v.index, v.parts)
        inside = [i - offset for i in positions if offset < i <= offset + length(part)]
        offset += length(part)
        isempty(inside) && continue
        push!(index, k)
        push!(parts_, chosen_points(part, inside))
    end
    return DatabaseView(v.database, index, parts_)
end

const TIE_LINES_SHOWN = 10

function Base.show(io::IO, l::TieLines)
    print(io, "TieLines(", length(l), length(l) == 1 ? " tie line)" : " tie lines)")
end

function Base.show(io::IO, ::MIME"text/plain", l::TieLines)
    n = length(l)
    systems = length(unique(l.components))
    print(io, "TieLines: ", n, n == 1 ? " tie line" : " tie lines")
    n == 0 || print(io, " of ", systems, systems == 1 ? " system" : " systems")
    left = getfield(l, :left_out)
    notes = [
        "$(left.incomplete) without two complete phases" => left.incomplete,
        "$(left.repeated) with repeated values" => left.repeated,
        "$(left.no_molar_mass) without a molar mass" => left.no_molar_mass,
    ]
    shown = [text for (text, count) in notes if count > 0]
    isempty(shown) ||
        print(io, "\nMeasurements left out of the search: ", join(shown, ", "))
    n == 0 && return nothing
    println(io)
    m = min(n, TIE_LINES_SHOWN)
    names = (:components, :temperature, :pressure, :phase1, :x1, :x2, :x3)
    names = (names..., :phase2, :y1, :y2, :y3)
    cells = [
        (v = l[name][i]; v isa AbstractString ? v : display_cell(v)) for
        i = 1:m, name in names
    ]
    heads = [
        name === :temperature ? "T (K)" : name === :pressure ? "p (kPa)" : String(name)
        for name in names
    ]
    PrettyTables.pretty_table(
        io,
        cells;
        column_labels = heads,
        fit_table_in_display_horizontally = false,
    )
    m < n && print(io, "… and ", n - m, " more")
    return nothing
end

# ---- the tie lines of a fit -----------------------------------------------------------------

"""
    tie_line_property(model, gas = false) -> Union{Nothing,String}

The property of `model` that gives the mole fraction of a component in one phase of a tie line, from the
temperature, the pressure, the component, which phase is a gas (`:gas`: 1 for that of the point, 2 for the
other one and 0 for none) and the measured compositions of the two phases (the conditions
`:own1, :own2, ...` of the phase of the point and `:other1, :other2, ...` of the other one), when the second
phase is a `gas` or not. `nothing`, the default, for a model that does not calculate it.
"""
tie_line_property(::AbstractModel, gas::Bool = false) = nothing

own_arg(k::Integer) = Symbol(:own, k)
other_arg(k::Integer) = Symbol(:other, k)

# The tie lines of the points of `d` for a model with the compounds `keys_`: the number of the tie line of
# each point (0 when it has none), its conditions, and the number of the measurement (`link`). A phase of a state of
# three is in two tie lines and its points are compared once: those of the liquids in the pair of liquids, and those
# of the gas in the pair with the first liquid. `nothing` when the model or the table has none.
# `masses()` gives the molar masses of the components, or `nothing`.
function fitted_tie_lines(d::PlotData, model, keys_, masses = Returns(nothing))
    t = parent(d.table)
    (tie_line_property(model) === nothing || !haskey(t, :experiment)) && return nothing
    known = any(==(MASS_FRACTION), t.property) ? masses() : nothing
    mass = known === nothing ? Dict{String,Float64}() : Dict(zip(keys_, known))
    found = find_tie_lines(
        t,
        conditions_si(d, :temperature),
        conditions_si(d, :pressure),
        compound -> get(mass, compound, NaN),
    )
    n, nc = length(d), length(keys_)
    number, link = zeros(Int32, n), zeros(Int32, n)
    T, p = fill(NaN, n), fill(NaN, n)
    gas = fill(NaN, n)
    own, other = [fill(NaN, n) for _ = 1:nc], [fill(NaN, n) for _ = 1:nc]
    for (l, rows) in enumerate(found.rows)
        i = first(rows)
        compounds = filter(!isempty, [t.compound1[i], t.compound2[i], t.compound3[i]])
        place = indexin(compounds, keys_)
        any(isnothing, place) && continue
        with_gas = is_gas_phase(found.phase2[l])
        tie_line_property(model, with_gas) === nothing && continue
        for r in rows
            # a fraction of zero is in the state, but it has no relative deviation
            t.property[r] in FRACTIONS && t.value[r] > 0 || continue
            number[r] == 0 || continue
            number[r], link[r] = l, found.measurement[l]
            T[r], p[r] = found.T[l], found.p[l]
            gas[r] = !with_gas ? 0.0 : t.phase[r] == found.phase2[l] ? 1.0 : 2.0
            mine, theirs =
                t.phase[r] == found.phase1[l] ? (found.x[l], found.y[l]) :
                (found.y[l], found.x[l])
            foreach(c -> c[r] = 0.0, own)
            foreach(c -> c[r] = 0.0, other)
            for (j, k) in enumerate(place)
                own[k][r], other[k][r] = mine[j], theirs[j]
            end
        end
    end
    return (; number, link, T, p, gas, own, other)
end

# Give the points of a tie line that no other property of the model takes (those whose conditions do not
# have the whole composition of a phase) to the tie lines, and put the state of each in `conditions`.
function place_tie_lines!(fitted, conditions, d::PlotData, model, amounts, ties)
    ties === nothing && return fitted
    name = tie_line_property(model)
    T, p = copy(conditions_si(d, :temperature)), copy(conditions_si(d, :pressure))
    for i in eachindex(fitted)
        ties.number[i] == 0 && continue
        if !isempty(fitted[i]) && isfinite(amounts[1][i])
            ties.number[i] = 0
            continue
        end
        fitted[i] = name
        T[i], p[i] = ties.T[i], ties.p[i]
    end
    conditions[:temperature], conditions[:pressure] = T, p
    conditions[:gas] = ties.gas
    for k in eachindex(ties.own)
        conditions[own_arg(k)] = ties.own[k]
        conditions[other_arg(k)] = ties.other[k]
    end
    return fitted
end

# The mass fractions as mole fractions: those of a tie line, whose phase is complete, and those of a binary.
# Returns the columns of the values, copied when they change.
function place_mass_fractions!(fitted, components, d::PlotData, ties, masses, values_)
    property = column(d, :property)
    of_mass = findall(eachindex(fitted)) do i
        property[i] == MASS_FRACTION && !(fitted[i] in ("", SOLUBILITY))
    end
    isempty(of_mass) && return values_
    t = parent(d.table)
    M = masses()
    value, unit, unc = copy.(values_)
    for i in of_mass
        k = Int(components[i])
        if M === nothing || k < 1
            fitted[i] = ""
            continue
        end
        # the molar mass of everything else in the phase
        rest = if ties !== nothing && ties.number[i] > 0
            own = map(c -> c[i], ties.own)
            sum(own[j] * M[j] for j in eachindex(M) if j != k) / (1 - own[k])
        else
            length(M) == 2 ? M[3-k] : NaN
        end
        w, scale = value[i], unit_si_factor(unit[i])
        x = solute_fraction(MASS_FRACTION, w * scale, M[k], rest)
        # (the uncertainty of a small amount may be larger than what is left to 1)
        slope = x * (1 - x) / (w * (1 - w * scale))
        value[i], unit[i], unc[i] = 0 < x < 1 ? x : NaN, "1", unc[i] * slope
    end
    return value, unit, unc
end

# The points of the tie lines of one state are one measurement (see `equilibrium_links`).
function link_tie_lines!(link, ties)
    ties === nothing && return link
    last_ = maximum(link; init = zero(Int32))
    for i in eachindex(link)
        ties.number[i] == 0 || (link[i] = last_ + ties.link[i])
    end
    return link
end
