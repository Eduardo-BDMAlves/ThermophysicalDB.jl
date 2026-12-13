# State variables other than the pressure (see `StateTable`): lookup, filters and columns.
#
# The table is sorted by the row of the point and holds a few thousand rows, so a selection
# (whose rows are sorted too) is joined with it by one merge of two sorted lists, O(n + k),
# and a single point by binary search, O(log k).

# The unit of a state quantity as a `UnitSpec`, so that limits given as quantities of a units
# package or with a unit as text are converted with the same exact arithmetic as the values.
state_unit_text(unit::AbstractString) = replace(unit, r"([A-Za-z])(\d+)" => s"\1^\2")
state_spec(q::StateQuantity) = UnitSpec(q.unit, state_unit_text(q.unit), q.unit)

"""
    state_unit_factor(unit, q::StateQuantity) -> Float64

The factor that converts a value of the quantity `q` written in `unit` (text) into the
reference unit `q.unit`, from exact rational arithmetic. An `ArgumentError` when `unit` is
not a unit of that quantity.
"""
function state_unit_factor(unit::AbstractString, q::StateQuantity)
    unit == q.unit && return 1.0
    from, to = parse_exact_unit(unit), parse_exact_unit(q.unit)
    from.dim == to.dim || throw(
        ArgumentError(
            "\"$unit\" is not a unit of $(lowercase(q.label)) (reference unit \"$(q.unit)\")",
        ),
    )
    return exact_float(from.scale / to.scale)
end

# The factor of every unit of the pool `state_units` for every quantity that uses it; units of
# another dimension are never paired with a quantity (`add_state!` callers check it).
function state_factors(ds::Dataset)
    st = ds.states
    factors = Dict{Tuple{UInt8,Int32},Float64}()
    for i in eachindex(st.row)
        key = (st.quantity[i], st.unit[i])
        haskey(factors, key) && continue
        factors[key] = state_unit_factor(
            pool_string(ds.state_units, st.unit[i]),
            STATE_QUANTITIES[st.quantity[i]],
        )
    end
    return factors
end

state_code_of(name::Symbol) = state_quantity_code(name)
state_code_of(code::Integer) =
    (1 <= code <= length(STATE_QUANTITIES)) ? UInt8(code) :
    throw(ArgumentError("unknown state quantity code $code"))

"""
    state_column(view, quantity) -> Vector{Float64}

The value of the state `quantity` (a name of [`STATE_QUANTITIES`](@ref), such as
`:mass_density`) of each point of `view`, in the reference unit of the quantity (`kg/m3`,
`m3/mol`, ...), `NaN` where the point does not state it. When a point states it twice, the
first entry is taken.
"""
function state_column(view::DataView, quantity)
    ds = view.dataset
    code = state_code_of(quantity)
    st = ds.states
    out = fill(NaN, length(view.rows))
    isempty(st.row) && return out
    factors = state_factors(ds)
    rows = view.rows
    if issorted(rows)
        # merge of two sorted lists
        j = 1
        k = length(st.row)
        @inbounds for (i, r) in enumerate(rows)
            while j <= k && st.row[j] < r
                j += 1
            end
            j > k && break
            jj = j
            while jj <= k && st.row[jj] == r
                if st.quantity[jj] == code && isnan(out[i])
                    out[i] = st.value[jj] * factors[(code, st.unit[jj])]
                end
                jj += 1
            end
        end
    else
        @inbounds for (i, r) in enumerate(rows)
            for jj in state_rows(st, r)
                st.quantity[jj] == code || continue
                out[i] = st.value[jj] * factors[(code, st.unit[jj])]
                break
            end
        end
    end
    return clean_floats!(out)
end

state_column(ds::Dataset, quantity) = state_column(DataView(ds), quantity)

"""
    has_state(view, quantity = nothing) -> DataView

The points of `view` that state `quantity` (a name of [`STATE_QUANTITIES`](@ref)) as a
state variable, or any state variable when `quantity` is `nothing`.
"""
function has_state(view::DataView, quantity = nothing)
    ds = view.dataset
    st = ds.states
    code = quantity === nothing ? 0x00 : state_code_of(quantity)
    marked = falses(length(ds.measurements))
    for i in eachindex(st.row)
        (code == 0x00 || st.quantity[i] == code) && (marked[st.row[i]] = true)
    end
    return DataView(ds, Int32[r for r in view.rows if marked[r]])
end

has_state(ds::Dataset, quantity = nothing) = has_state(DataView(ds), quantity)

# The limits of `points(...; state = ...)`: one (code, low, high) per quantity, in the
# reference unit. A plain number is in the reference unit; a quantity of a units package is
# converted.
function state_limits(state)
    state === nothing && return nothing
    pairs = state isa Pair ? (state,) : state
    out = Tuple{UInt8,Float64,Float64}[]
    for p in pairs
        p isa Pair || throw(
            ArgumentError(
                "`state` is `quantity => (low, high)` or a vector of them, got $p",
            ),
        )
        code = state_code_of(p.first)
        spec = state_spec(STATE_QUANTITIES[code])
        low, high = quantity_bounds(p.second)
        lo = limit_in_native(low, -Inf, spec, nothing, false)
        hi = limit_in_native(high, Inf, spec, nothing, false)
        is_quantity(low) && (lo = prevfloat(lo, 4))
        is_quantity(high) && (hi = nextfloat(hi, 4))
        push!(out, (code, lo, hi))
    end
    return out
end

# The points of the dataset whose states satisfy every limit (a point without the quantity
# fails), as a mask over the measurements.
function state_mask(ds::Dataset, limits)
    st = ds.states
    n = length(ds.measurements)
    factors = state_factors(ds)
    ok = falses(n)
    for (index, (code, lo, hi)) in enumerate(limits)
        hit = falses(n)
        for i in eachindex(st.row)
            st.quantity[i] == code || continue
            x = st.value[i] * factors[(code, st.unit[i])]
            lo <= x <= hi && (hit[st.row[i]] = true)
        end
        index == 1 ? (ok .= hit) : (ok .&= hit)
    end
    return ok
end

"""
    state_table(x) -> NamedTuple

One row per state variable of a [`Dataset`](@ref), or of the points of a [`DataView`](@ref)
(see [`StateTable`](@ref)). A Tables.jl table with the columns

`measurement, doi, quantity, label, value, unit, digits, reference_value, reference_unit`.

`value` and `unit` are as the source gave them, `digits` their significant digits (`-1` when
not given), and `reference_value` is the same value in `reference_unit`, the reference unit
of the quantity.
"""
function state_table(ds::Dataset; view::Union{Nothing,DataView} = nothing)
    st, m, ex = ds.states, ds.measurements, ds.experiments
    keep = trues(length(st))
    if view !== nothing
        used = falses(length(m))
        for r in view.rows
            used[r] = true
        end
        for i in eachindex(st.row)
            keep[i] = used[st.row[i]]
        end
    end
    ids = findall(keep)
    factors = state_factors(ds)
    quantity(i) = STATE_QUANTITIES[st.quantity[i]]
    return (;
        measurement = st.row[ids],
        doi = String[ds.references.doi[ex.reference[m.experiment[st.row[i]]]] for i in ids],
        quantity = Symbol[quantity(i).name for i in ids],
        label = String[quantity(i).label for i in ids],
        value = st.value[ids],
        unit = String[pool_string(ds.state_units, st.unit[i]) for i in ids],
        digits = Int[st.digits[i] == NO_DIGITS ? -1 : Int(st.digits[i]) for i in ids],
        reference_value = clean_floats!(
            Float64[st.value[i] * factors[(st.quantity[i], st.unit[i])] for i in ids],
        ),
        reference_unit = String[quantity(i).unit for i in ids],
    )
end

state_table(view::DataView) = state_table(view.dataset; view)

"""
    state_of(view) -> Vector{Symbol}

How the thermodynamic state of each point of `view` is defined, by the Gibbs phase rule:
`:Tp` (temperature and pressure), `:Tstate` (temperature and a state variable of the
[`StateTable`](@ref), such as the density), `:saturation` (temperature or pressure with two
or more phases in equilibrium, which need fewer variables; for a mixture the composition
completes them), or `:underdetermined` (not enough is stated to fix the state of a single
phase).
"""
function state_of(view::DataView)
    ds = view.dataset
    m = ds.measurements
    st = ds.states
    out = Vector{Symbol}(undef, length(view.rows))
    meanings = phase_meanings(view)
    # the phases of each experiment: two or more in equilibrium fix the state with fewer variables
    cd = ds.conditions
    first_phase = zeros(Int32, length(ds.experiments))
    multiphase = falses(length(ds.experiments))
    for i in eachindex(cd.row)
        (cd.scope[i] == 1 && cd.role[i] == 3) || continue
        e = cd.row[i]
        if first_phase[e] == NO_ID
            first_phase[e] = cd.label[i]
        elseif cd.label[i] != first_phase[e]
            multiphase[e] = true
        end
    end
    for (i, r) in enumerate(view.rows)
        hasT = !isnan(m.temperature[r])
        hasP = !isnan(m.pressure[r])
        meaning = get(meanings, m.phase[r], nothing)
        saturated =
            multiphase[m.experiment[r]] || (meaning !== nothing && meaning.saturated)
        out[i] =
            hasT && hasP ? :Tp :
            hasT && !isempty(state_rows(st, r)) ? :Tstate :
            saturated && (hasT || hasP) ? :saturation : :underdetermined
    end
    return out
end
