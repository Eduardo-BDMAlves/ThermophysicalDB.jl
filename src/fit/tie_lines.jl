# The tie lines of a selection: the measurements of two fluid phases in equilibrium whose compositions
# are both complete. ThermoML stores every mole fraction as a point of its own, so the points of one
# measurement have to be put together before a model can be compared with it.

const MOLE_FRACTION = "Mole fraction"
# what one measurement of two phases has: mole fractions, and the pressure or the temperature when
# it was measured instead of being fixed
const TIE_LINE_POINTS =
    (MOLE_FRACTION, "Vapor or sublimation pressure", "Boiling temperature at pressure P")

# How far from 1 the mole fractions of a phase may add up to when the source gives all of them.
const TIE_LINE_SUM_TOLERANCE = 0.01

"""
    TieLines

The tie lines of a selection, from [`tie_lines`](@ref): a table with one row for each measurement of
two fluid phases in equilibrium. The columns are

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
    # the measurements that are not here: with an incomplete phase, with three phases, and with more
    # than one value for the same mole fraction
    left_out::@NamedTuple{incomplete::Int, three_phases::Int, repeated::Int}
end

"""
    tie_lines(source; filters...) -> TieLines

Put together the points of each measurement of two fluid phases in equilibrium (liquid + gas or
liquid + liquid, of two or three components): one row with the temperature, the pressure and the
complete composition of both phases. `source` is a database or a selection of it, and `filters` are
those of [`points`](@ref).

ThermoML stores each mole fraction that was measured as a point, so a tie line of a ternary is
usually three points: the experiment fixes one mole fraction, and the last one of each phase is what
is missing to 1. A measurement is left out, and counted in what the table shows, when one of its phases
is not complete, when three phases are in equilibrium, or when it has two values for the same mole
fraction. Nothing is interpolated: the rows are what the articles report. Equilibria with a solid are not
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
        (; incomplete = 0, three_phases = 0, repeated = 0),
    )
    t = parent(table(view; mixture = true))
    found = find_tie_lines(t, t.temperature, t.pressure .* 1.0e3)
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

empty_tie_lines() = (;
    rows = Vector{Int}[],
    T = Float64[],
    p = Float64[],
    phase1 = String[],
    phase2 = String[],
    x = NTuple{3,Float64}[],
    y = NTuple{3,Float64}[],
)

# The tie lines of the points of the table `t` (made with `mixture = true`), with the temperature `T`
# in K and the pressure `p` in Pa of each point: for each one the points (`rows`), the state, the names of the
# phases and the mole fractions in the order of the components of the system.
function find_tie_lines(t::NamedTuple, T, p)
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
    incomplete = three_phases = repeated = 0
    for rows in groups
        any(i -> t.property[i] == MOLE_FRACTION, rows) || continue
        status, line = tie_line(t, rows, T, p)
        if status === :ok
            line = with_state!(rows, line, measured, state_key(t, first(rows), T, p, given))
            push!(out.rows, rows)
            foreach(name -> push!(out[name], line[name]), keys(line))
        elseif status === :repeated
            repeated += 1
        elseif status === :three_phases
            three_phases += 1
        else
            incomplete += 1
        end
    end
    return (; out..., left_out = (; incomplete, three_phases, repeated))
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
        t.property[i] in TIE_LINE_POINTS[2:3] || continue
        value = t.value[i] * unit_si_factor(t.unit[i])
        key = state_key(t, i, T, p, given)
        out[key] = (haskey(out, key) && first(out[key]) != value ? NaN : value, i)
    end
    return out
end

# Complete the temperature or the pressure of a line, adding its point to `rows`.
function with_state!(rows, line, measured, key)
    isfinite(line.T) && isfinite(line.p) && return line
    value, i = get(measured, key, (NaN, 0))
    isfinite(value) || return line
    push!(rows, i)
    isfinite(line.T) || return merge(line, (; T = value))
    return merge(line, (; p = value))
end

# The tie line of the points `rows` of one measurement: `(:ok, line)`, or why it has none.
function tie_line(t::NamedTuple, rows, T, p)
    i = first(rows)
    compounds = (t.compound1[i], t.compound2[i], t.compound3[i])
    nc = count(!isempty, compounds)
    fractions = Dict{String,Vector{Float64}}()
    of_phase(name) = get!(() -> fill(NaN, nc), fractions, name)
    for (j, (given, phase)) in
        enumerate(((t.given1, t.xphase1), (t.given2, t.xphase2), (t.given3, t.xphase3)))
        (j <= nc && isfinite(given[i])) || continue
        t.given_kind[i] == MOLE_FRACTION && !isempty(phase[i]) ||
            return :incomplete, nothing
        of_phase(phase[i])[j] = given[i]
    end
    temperature, pressure = T[i], p[i]
    for r in rows
        value = t.value[r]
        isfinite(value) || return :incomplete, nothing
        if t.property[r] == MOLE_FRACTION
            j = findfirst(==(t.property_compound[r]), compounds)
            (j === nothing || j > nc || isempty(t.phase[r])) && return :incomplete, nothing
            x = of_phase(t.phase[r])
            isnan(x[j]) || return :repeated, nothing
            x[j] = value
        elseif t.property[r] == TIE_LINE_POINTS[2]
            isnan(pressure) || return :repeated, nothing
            pressure = value * unit_si_factor(t.unit[r])
        else
            isnan(temperature) || return :repeated, nothing
            temperature = value
        end
    end
    (length(fractions) > 2 || count(';', t.phases[i]) > 1) && return :three_phases, nothing
    length(fractions) == 2 && all(complete_phase!, values(fractions)) ||
        return :incomplete, nothing
    first_, second_ = sort!(collect(keys(fractions)); by = f -> (is_gas_phase(f), f))
    padded(x) = ntuple(j -> j <= nc ? x[j] : NaN, 3)
    return :ok,
    (;
        T = temperature,
        p = pressure,
        phase1 = first_,
        phase2 = second_,
        x = padded(fractions[first_]),
        y = padded(fractions[second_]),
    )
end

is_gas_phase(phase::AbstractString) =
    startswith(phase, "Gas") || startswith(phase, "Vapor") || startswith(phase, "Air")

# Fill the one mole fraction that a phase may lack, and say whether the phase is then complete.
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
    chosen = chosen_points(view, sort!(reduce(vcat, getfield(l, :rows); init = Int[])))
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
        "$(left.incomplete) with an incomplete phase" => left.incomplete,
        "$(left.three_phases) with three phases" => left.three_phases,
        "$(left.repeated) with repeated values" => left.repeated,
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
# each point (0 when it has none) and its conditions. `nothing` when the model or the table has none.
function fitted_tie_lines(d::PlotData, model, keys_)
    t = parent(d.table)
    (tie_line_property(model) === nothing || !haskey(t, :experiment)) && return nothing
    found = find_tie_lines(t, conditions_si(d, :temperature), conditions_si(d, :pressure))
    n, nc = length(d), length(keys_)
    number = zeros(Int32, n)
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
            # a mole fraction of zero is in the state, but it has no relative deviation
            t.property[r] == MOLE_FRACTION && t.value[r] > 0 || continue
            number[r] = l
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
    return (; number, T, p, gas, own, other)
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

# The points of one tie line are one measurement (see `equilibrium_links`).
function link_tie_lines!(link, ties)
    ties === nothing && return link
    last_ = maximum(link; init = zero(Int32))
    for i in eachindex(link)
        ties.number[i] == 0 || (link[i] = last_ + ties.number[i])
    end
    return link
end
