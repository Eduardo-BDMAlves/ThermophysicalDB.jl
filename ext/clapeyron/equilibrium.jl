# The compositions of the phases in equilibrium: the vapor of a bubble point, the liquid of a dew
# point and the two phases of a flash of a binary mixture at a given temperature and pressure.
#
# The archive gives each value that an experiment measured as a point of its own: the temperature
# of a bubble point at a pressure and the composition of its vapor are two points with the same
# conditions. The states that the bubble and dew points of a fit solve are kept in the model of the
# parameters (`states`), so that the composition of a point of the same experiment is read from the
# same solution instead of being solved again; a state that is not there is solved from the start
# of Clapeyron.

# The composition of the phase that a bubble (`saturation = bubble_pressure`, ...) or a dew point
# does not give: the mole fraction of the component `k` (a condition, the position of the component
# in the model) in the vapor of a bubble point or in the liquid of a dew point.
struct PhaseComposition{F} <: Function
    saturation::F
end

function (c::PhaseComposition)(model, x, k, z)
    state = saturation_state(c.saturation, model, x, z, NaN)
    return component_fraction(state === nothing ? nothing : last(state), k)
end

# The composition of a binodal (`binodal.jl`).
struct BinodalComposition <: Function end

# The partial pressure of the component `k` over a liquid of composition `z` at `T`: its mole fraction in the vapor of the
# bubble point times the pressure.
struct PartialPressure <: Function end

function (::PartialPressure)(model, T, k, z)
    state = saturation_state(bubble_pressure, model, T, z, NaN)
    return partial_pressure(state, k)
end

partial_pressure(state, k) =
    state === nothing ? NaN : first(state) * component_fraction(last(state), k)

# The mole fraction of the component `k` of a binary mixture in one phase (`phase = :liquid` or
# `:vapour`) of the flash at the temperature `T` and the pressure `p`.
struct FlashComposition <: Function end

(::FlashComposition)(model, T, p, k; phase = :liquid, guess::Real = NaN) =
    flash_fraction(flash_state(model, T, p, k, guess, phase), k, phase, guess)

# One of two liquids in equilibrium ("Liquid mixture 1"): their numbers in the archive have no order, so a point is
# compared with the liquid of the model that is closer to the measured composition.
const ONE_OF_TWO_LIQUIDS = :one_of_two_liquids

# the phase of a composition, as `clapeyron_phase` with the two liquids apart
composition_phase(phase::AbstractString) =
    startswith(phase, "Liquid mixture") ? ONE_OF_TWO_LIQUIDS : clapeyron_phase(phase)

function component_fraction(w, k)
    j = Int(k)
    (w === nothing || !(1 <= j <= length(w))) && return NaN
    return w[j]
end

# Which of the mole fractions `a` and `b` is closer to the measured one, by the logarithm of x/(1 - x): a model that is far
# from the data gives 0.0003 and 0.96 for liquids measured at 0.02 and 0.37 (water + 1-butanol), and the plain
# distance would compare both of them with the first.
function closest_fraction(a, b, measured)
    level(x) =
        (v = clamp(Float64(Clapeyron.primalval(x)), 1e-12, 1 - 1e-12); log(v / (1 - v)))
    return abs(level(b) - level(measured)) < abs(level(a) - level(measured)) ? b : a
end

function flash_fraction(state, k, phase, guess = NaN)
    state === nothing && return NaN
    a, b = component_fraction(state[1], k), component_fraction(state[2], k)
    phase === ONE_OF_TWO_LIQUIDS && return closest_fraction(a, b, guess)
    return phase === :liquid ? a : b
end

const COMPOSITION_PROPERTIES = (
    ("Bubble vapor mole fraction at temperature", PhaseComposition(bubble_pressure)),
    ("Bubble vapor mole fraction at pressure", PhaseComposition(bubble_temperature)),
    ("Dew liquid mole fraction at temperature", PhaseComposition(dew_pressure)),
    ("Dew liquid mole fraction at pressure", PhaseComposition(dew_temperature)),
)
const FLASH_PROPERTY = "Equilibrium mole fraction"

function register_composition_properties!()
    for (name, f) in COMPOSITION_PROPERTIES
        register_property!(
            MIXTURE,
            name,
            f;
            args = (first(MIXTURE_SATURATION_ARGS[f.saturation]), :component, :composition),
            phased = false,
            unit = "1",
        )
    end
    register_property!(
        MIXTURE,
        "Partial pressure",
        PartialPressure();
        args = (:temperature, :component, :composition),
        phased = false,
        unit = "Pa",
    )
    register_property!(
        MIXTURE,
        FLASH_PROPERTY,
        FlashComposition();
        args = (:temperature, :pressure, :component),
        phased = true,
        unit = "1",
    )
    register_property!(
        MIXTURE,
        TIE_LINE_PROPERTY,
        TieLineComposition();
        args = (:temperature, :pressure, :component, :gas, :tie_line),
        phased = false,
        unit = "1",
    )
    return nothing
end

const MIXTURE_SATURATION_ARGS = Dict{Any,Tuple{Symbol,Symbol}}(
    bubble_pressure => (:temperature, :composition),
    dew_pressure => (:temperature, :composition),
    bubble_temperature => (:pressure, :composition),
    dew_temperature => (:pressure, :composition),
)

is_composition(f) =
    f isa Union{
        PhaseComposition,
        FlashComposition,
        TieLineComposition,
        PartialPressure,
        BinodalComposition,
        ThreePhases,
    }

# The mole fraction of a component in a phase (the property "Mole fraction" of the archive) is the
# composition of the other phase of a bubble or a dew point when the point gives the composition of
# one phase and the temperature or the pressure, and that of a phase of a flash when it gives both
# and no composition.
function ThermophysicalDB.mixture_property(
    m::ClapeyronModel,
    property::AbstractString,
    composition_phase::AbstractString,
    phase::AbstractString,
    has_temperature::Bool,
    has_pressure::Bool,
)
    # an activity is that of a component of the liquid
    property in ACTIVITY_DATA &&
        !(clapeyron_phase(phase) in (:liquid, :stable)) &&
        return nothing
    property == ThermophysicalDB.MASS_FRACTION && return nothing
    property == "Mole fraction" ||
        return ThermophysicalDB.mixture_property(m, property, composition_phase)
    is_mixture(m) || return nothing
    known, own = clapeyron_phase(composition_phase), clapeyron_phase(phase)
    (known === nothing || own === nothing) && return nothing
    if known === own
        # no composition is given: a flash at the temperature and the pressure
        return has_temperature && has_pressure && length(m.components) == 2 ?
               FLASH_PROPERTY : nothing
    end
    bubble = known === :liquid
    has_temperature &&
        return bubble ? COMPOSITION_PROPERTIES[1][1] : COMPOSITION_PROPERTIES[3][1]
    has_pressure &&
        return bubble ? COMPOSITION_PROPERTIES[2][1] : COMPOSITION_PROPERTIES[4][1]
    return nothing
end

ThermophysicalDB.group_rank(m::ClapeyronModel, property::AbstractString) =
    is_mixture(m) &&
    haskey(get(ThermophysicalDB.PROPERTY_REGISTRY, MIXTURE, ()), property) &&
    is_composition(property_spec(MIXTURE, property).f) ? 1 : 0

# ---- the states of a model ------------------------------------------------------------------
# The states that the evaluation of a model of the parameters has solved, by the point: a dictionary
# of a fresh model of a fit (`mixture_model`), filled by its bubble and dew points and read by the
# compositions of the same experiment.
const States = Dict{Any,Any}

model_states(m::ClapeyronModel) = get(m.options, :states, nothing)

saturation_key(f, x, z) = (f, Float64(x), Float64[Float64(v) for v in z])
const FLASH_KINDS = (:flash, :two_liquids)
# The solution of a flash that the next one starts from: the compositions of its phases and `:vle` or `:lle`.
const FlashStart = @NamedTuple{a::Vector{Float64}, b::Vector{Float64}, equilibrium::Symbol}
flash_key(T, p, phase = :liquid) =
    (phase === ONE_OF_TWO_LIQUIDS ? :two_liquids : :flash, Float64(T), Float64(p))

# The last solutions of the points in the fit of the model, which start the solver at other parameters.
model_starts(m::ClapeyronModel) = get(m.options, :starts, nothing)

function ThermophysicalDB.keep_starts!(r::ClapeyronRecipe, m::ClapeyronModel)
    states = model_states(m)
    states === nothing && return nothing
    for (key, state) in states
        if first(key) in FLASH_KINDS
            a, b, equilibrium = state
            r.starts[key] =
                FlashStart((collect(Float64, a), collect(Float64, b), equilibrium))
        end
        is_saturation(first(key)) || continue
        value, liquid, vapour, w = state
        r.starts[key] = (;
            value = Float64(value),
            volumes = (Float64(liquid), Float64(vapour)),
            w = collect(Float64, w),
        )
    end
    return nothing
end

# The bubble or dew point `x`, `z` from its last solution in `starts`, or `nothing`: without one, when the solver does
# not converge from it, and when it goes to another branch (far from the start, or two equal phases).
const CONTINUED = (p0 = 0.5, T0 = 0.05)      # the largest change of ln p and of ln T

function continued_state(f::F, model, x, z, starts, key) where {F}
    start = starts === nothing ? nothing : get(starts, key, nothing)
    start === nothing && return nothing
    solve, method, name = continuation(f, start)
    state = state_or_nothing(solve, model, x, z, method)
    state === nothing && return nothing
    root = Float64(Clapeyron.primalval(first(state)))
    abs(log(root / start.value)) <= getproperty(CONTINUED, name) || return nothing
    return same_phase(Clapeyron.primalval(last(state)), z) ? nothing : state
end

# The solver of Clapeyron of a bubble or a dew point with its start.
continuation(::typeof(bubble_pressure), s) = (
    Clapeyron.bubble_pressure,
    Clapeyron.ChemPotBubblePressure(;
        p0 = s.value,
        y0 = s.w,
        vol0 = s.volumes,
        max_iters = FIT_ITERATIONS,
    ),
    :p0,
)
continuation(::typeof(dew_pressure), s) = (
    Clapeyron.dew_pressure,
    Clapeyron.ChemPotDewPressure(;
        p0 = s.value,
        x0 = s.w,
        vol0 = s.volumes,
        max_iters = FIT_ITERATIONS,
    ),
    :p0,
)
continuation(::typeof(bubble_temperature), s) = (
    Clapeyron.bubble_temperature,
    Clapeyron.ChemPotBubbleTemperature(;
        T0 = s.value,
        y0 = s.w,
        vol0 = s.volumes,
        max_iters = FIT_ITERATIONS,
    ),
    :T0,
)
continuation(::typeof(dew_temperature), s) = (
    Clapeyron.dew_temperature,
    Clapeyron.ChemPotDewTemperature(;
        T0 = s.value,
        x0 = s.w,
        vol0 = s.volumes,
        max_iters = FIT_ITERATIONS,
    ),
    :T0,
)

# The bubble or dew points of a fit, solved as `mixture_loop!` does, with their states kept.
function saturation_loop!(
    out,
    f,
    model,
    args::Tuple,
    nc::Int,
    guess,
    states::States,
    starts = nothing,
)
    nan = convert(eltype(out), NaN)
    @inbounds for i in eachindex(out)
        point = map(c -> c[i], args)
        x = point[1]
        z = [point[1+j] for j = 1:nc]
        start = guess === nothing ? NaN : Float64(guess[i])
        key = saturation_key(f, x, z)
        state = continued_state(f, model, x, z, starts, key)
        state === nothing && (state = try
            saturation_state(f, model, x, z, start)
        catch err
            numerical_failure(err) || rethrow()
            nothing
        end)
        state === nothing || (states[key] = state)
        out[i] = state === nothing ? nan : first(state)
    end
    return out
end

# The compositions of the points of a group, from the states of the model when it has them.
function composition_evaluate!(
    out,
    m::ClapeyronModel,
    f::Union{PhaseComposition,PartialPressure},
    args::Tuple;
    guess = nothing,
    phase = :stable,
)
    nc = length(m.components)
    states = model_states(m)
    nan = convert(eltype(out), NaN)
    saturation = f isa PartialPressure ? bubble_pressure : f.saturation
    @inbounds for i in eachindex(out)
        x, k = args[1][i], args[2][i]
        z = [args[2+j][i] for j = 1:nc]
        key = saturation_key(saturation, x, z)
        state = states === nothing ? nothing : get(states, key, nothing)
        state === nothing &&
            (state = continued_state(saturation, m.model, x, z, model_starts(m), key))
        if state === nothing
            state = try
                saturation_state(saturation, m.model, x, z, NaN)
            catch err
                numerical_failure(err) || rethrow()
                nothing
            end
            state === nothing || states === nothing || (states[key] = state)
        end
        value =
            f isa PartialPressure ? partial_pressure(state, k) :
            component_fraction(state === nothing ? nothing : last(state), k)
        out[i] = isfinite(value) ? value : nan
    end
    return out
end

function composition_evaluate!(
    out,
    m::ClapeyronModel,
    ::FlashComposition,
    args::Tuple;
    guess = nothing,
    phase = :liquid,
)
    states = model_states(m)
    nan = convert(eltype(out), NaN)
    @inbounds for i in eachindex(out)
        T, p, k = args[1][i], args[2][i], args[3][i]
        key = flash_key(T, p, phase)
        state = states === nothing ? nothing : get(states, key, nothing)
        start = guess === nothing ? NaN : Float64(guess[i])
        if state === nothing
            state = continued_flash(m.model, T, p, model_starts(m), key)
            state === nothing && (state = flash_solution(m.model, T, p, k, start, phase))
            state === nothing || states === nothing || (states[key] = state)
        end
        value = flash_fraction(state, k, phase, start)
        out[i] = isfinite(value) ? value : nan
    end
    return out
end

# ---- the flash of a binary mixture ----------------------------------------------------------
# The two phases of a binary mixture at `(T, p)`, `(liquid, vapor)`, or `nothing`; `flash_solution`
# also has the kind of equilibrium that Clapeyron found, `:vle` or `:lle`. They do not depend on the feed, as long
# as it is between them. The flash of Clapeyron starts with the measured composition as the feed (the mole fraction
# `guess` of the component `k`) and, without it or when that finds no two phases, with the equimolar mixture. Where a feed
# is one phase, Clapeyron also gives the composition of the phase that would appear, and the next feed is halfway to it.
const FLASH_FEEDS = 10
# The successive substitutions before the second-order stage of the flash: the default of Clapeyron, which is enough for
# most states and the fastest, and then few of them, since near a critical point they converge to a single phase.
const FLASH_SUBSTITUTIONS = ((; ss_iters = 21, nacc = 5), (; ss_iters = 5, nacc = 0))

function flash_state(model, T, p, k, guess, phase = :unknown)
    solution = flash_solution(model, T, p, k, guess, phase)
    return solution === nothing ? nothing : Base.front(solution)
end

function flash_solution(model, T, p, k, guess, phase)
    equilibrium = phase === ONE_OF_TWO_LIQUIDS ? :lle : :unknown
    primal = Clapeyron.Solvers.primalval(model)
    for substitutions in FLASH_SUBSTITUTIONS, feed in (measured_feed(k, guess), [0.5, 0.5])
        feed === nothing && continue
        found = search_two_phases(primal, T, p, feed, substitutions; equilibrium)
        found === nothing && continue
        z, result = found
        first_try = substitutions === first(FLASH_SUBSTITUTIONS)
        equal = equilibrium_kind(result)
        primal === model && first_try && return with_kind(two_phases(result), equal)
        # once more from the solution: with the parameters of the fit, for their derivatives, and to converge fully
        state = flash_from(model, T, p, z, result, equal)
        state === nothing || return state
    end
    return nothing
end

equilibrium_kind(result) = result.data.vapour_idx == -1 ? :lle : :vle
with_kind(phases, kind::Symbol) = phases === nothing ? nothing : (phases..., kind)

# The flash of the feed `z` from the solution `result`, which gives it the derivatives of the parameters of `model`.
function flash_from(model, T, p, z, result, kind::Symbol)
    method = Clapeyron.MichelsenTPFlash(;
        equilibrium = kind,
        flash_result = result,
        second_order = true,
    )
    return with_kind(two_phases(clapeyron_flash(model, T, p, z, method)), kind)
end

# The flash at `(T, p)` from its last solution in `starts`, or `nothing`: without one, when it finds no two phases from it,
# and when a phase goes farther than `CONTINUED_PHASE` (mole fraction) from it, which can be another equilibrium. The feed is
# halfway between the two phases, and moves with them when it leaves the region of two phases, narrow next to an azeotrope.
const CONTINUED_PHASE = 0.1

function continued_flash(model, T, p, starts, key)
    start = starts === nothing ? nothing : get(starts, key, nothing)
    start === nothing && return nothing
    # the starts have any type: without this one the compiler never ends with the options of the flash
    return continued_flash(model, T, p, start::FlashStart)
end

function continued_flash(model, T, p, start::FlashStart)
    primal = Clapeyron.Solvers.primalval(model)
    z = (start.a .+ start.b) ./ 2
    from = (; x0 = start.a, y0 = start.b)
    found = search_two_phases(primal, T, p, z, from; start.equilibrium)
    found === nothing && return nothing
    z, result = found
    phases = two_phases(result)
    phases === nothing && return nothing
    # the other side of an azeotrope has the same pressure and temperature
    (phases[1][1] > phases[2][1]) == (start.a[1] > start.b[1]) || return nothing
    moved = max(maximum(abs, phases[1] .- start.a), maximum(abs, phases[2] .- start.b))
    moved <= CONTINUED_PHASE || return nothing
    primal === model && return with_kind(phases, start.equilibrium)
    return flash_from(model, T, p, z, result, start.equilibrium)
end

has_only_liquids(model) = false
has_only_liquids(model::Clapeyron.ActivityModel) =
    hasproperty(model, :puremodel) &&
    hasproperty(model.puremodel, :model) &&
    model.puremodel.model isa Clapeyron.IdealModel

# The first feed from `z` on that has two phases, with its flash.
function search_two_phases(model, T, p, z, substitutions; equilibrium = :unknown)
    # an activity model whose pure fluids have no saturation pressure has liquids only
    has_only_liquids(model) && (equilibrium = :lle)
    method =
        Clapeyron.MichelsenTPFlash(; equilibrium, second_order = true, substitutions...)
    for _ = 1:FLASH_FEEDS
        result = clapeyron_flash(model, T, p, z, method)
        result === nothing && return nothing
        two_phases(result) === nothing ||
            return z, settled_flash(model, T, p, z, result, equilibrium)
        a, b = result.compositions
        all(isfinite, a) && all(isfinite, b) || return nothing
        # no other phase would appear
        maximum(abs, a .- b) > SAME_PHASE || return nothing
        z = (a .+ b) ./ 2
    end
    return nothing
end

# The flash of second order can stop before the phases are in equilibrium (in 26 of 144 states of two liquids
# with PC-SAFT, by up to 0.09 in the mole fractions), so it runs again from its result until the compositions stay.
const FLASH_REPEATS = 5
const SETTLED_PHASES = 1.0e-9

function settled_flash(model, T, p, z, result, equilibrium)
    for _ = 1:FLASH_REPEATS
        method = Clapeyron.MichelsenTPFlash(;
            equilibrium,
            flash_result = result,
            second_order = true,
        )
        next = clapeyron_flash(model, T, p, z, method)
        two_phases(next) === nothing && return result
        moved = maximum(
            maximum(abs, a .- b) for (a, b) in zip(next.compositions, result.compositions)
        )
        result = next
        moved < SETTLED_PHASES && break
    end
    return result
end

function measured_feed(k, guess)
    j = Int(k)
    (isfinite(guess) && 0 < guess < 1 && j in (1, 2)) || return nothing
    return j == 1 ? [guess, 1 - guess] : [1 - guess, guess]
end
