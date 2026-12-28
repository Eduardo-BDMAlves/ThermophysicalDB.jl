# Two liquids and a vapor in equilibrium. A binary mixture with three phases has one degree of freedom, so its
# pressure and the three compositions depend on the temperature alone (or its temperature on the pressure). The
# solvers are those of Clapeyron, `VLLE_pressure` and `VLLE_temperature`. The three phases of a ternary are compared
# as tie lines, two at a time (`tie_lines.jl`).

# The pressure (or the temperature) of the three phases, or the mole fraction of a component in one of them. `solve`
# is the solver of Clapeyron.
struct ThreePhases{F} <: Function
    solve::F
    fraction::Bool
end

const THREE_PHASE_PRESSURE = "Three-phase pressure"
const THREE_PHASE_TEMPERATURE = "Three-phase temperature"
const THREE_PHASE_FRACTIONS =
    ("Three-phase mole fraction at temperature", "Three-phase mole fraction at pressure")
const THREE_PHASE_PROPERTIES = Dict(
    THREE_PHASE_PRESSURE => ThreePhases(Clapeyron.VLLE_pressure, false),
    THREE_PHASE_TEMPERATURE => ThreePhases(Clapeyron.VLLE_temperature, false),
    THREE_PHASE_FRACTIONS[1] => ThreePhases(Clapeyron.VLLE_pressure, true),
    THREE_PHASE_FRACTIONS[2] => ThreePhases(Clapeyron.VLLE_temperature, true),
)

function register_three_phases!()
    for (name, f) in THREE_PHASE_PROPERTIES
        given = solves_pressure(f.solve) ? :temperature : :pressure
        register_property!(
            MIXTURE,
            name,
            f;
            args = f.fraction ? (given, :component) : (given,),
            phased = f.fraction,
            unit = f.fraction ? "1" : solves_pressure(f.solve) ? "Pa" : "K",
        )
    end
    return nothing
end

solves_pressure(solve) = solve === Clapeyron.VLLE_pressure

# What a point of a binary with two liquids and a vapor measures. The liquids of an activity model hardly depend on the
# pressure, so its three phases are the two liquids and their bubble point; Clapeyron has no solver of their temperature.
function ThermophysicalDB.three_phase_property(
    m::ClapeyronModel,
    property::AbstractString,
    has_temperature::Bool,
    has_pressure::Bool,
)
    (is_mixture(m) && length(m.components) == 2 && !is_virial(m)) || return nothing
    # the pressures and the temperatures with both conditions, and the fractions of a flash, are other properties
    has_temperature == has_pressure && return nothing
    activity = m.model isa Clapeyron.ActivityModel
    (activity && (has_pressure || has_only_liquids(m.model))) && return nothing
    property == ThermophysicalDB.MOLE_FRACTION &&
        return THREE_PHASE_FRACTIONS[has_temperature ? 1 : 2]
    property == "Vapor or sublimation pressure" &&
        has_temperature &&
        return THREE_PHASE_PRESSURE
    property == "Boiling temperature at pressure P" &&
        has_pressure &&
        return THREE_PHASE_TEMPERATURE
    return nothing
end

# The first two phases are the liquids and the third is the vapor. `value` is the pressure or the temperature.
struct ThreePhaseState{T}
    value::T
    volumes::NTuple{3,T}
    compositions::NTuple{3,Vector{T}}
end

# The start of the solver: the two liquids of a flash near the measured state, and the bubble point of one of them.
# Its own start does not depend on the model and seldom converges.
function three_phase_start(solve, model, x, guess)
    given = isfinite(guess) && guess > 0
    for start in (given ? guess : NaN, pure_start(solve, model, x))
        isfinite(start) || continue
        # a little above the pressure of the three phases (or below their temperature) there are two liquids
        for shift in (1.0, 1.2)
            T, p =
                solves_pressure(solve) ? (x, start * shift) :
                (start / (1 + (shift - 1) / 10), x)
            liquids = flash_state(model, T, p, 1, NaN, ONE_OF_TWO_LIQUIDS)
            liquids === nothing && continue
            for (a, b) in (liquids, reverse(liquids))
                bubble = solves_pressure(solve) ? bubble_pressure : bubble_temperature
                state =
                    saturation_state(bubble, model, x, a, solves_pressure(solve) ? p : T)
                state === nothing && continue
                value, va, vy, y = state
                Ts, ps = solves_pressure(solve) ? (x, value) : (value, x)
                vb = liquid_root(model, ps, Ts, b)
                all(v -> isfinite(v) && v > 0, (va, vb, vy)) || continue
                return value, (va, vb, vy), (a, b, y)
            end
        end
    end
    return nothing
end

liquid_root(model::Clapeyron.ActivityModel, p, T, z) = 1.0      # it has no part in the equilibrium
function liquid_root(model, p, T, z)
    return try
        Clapeyron.volume(model, p, T, z; phase = :liquid)
    catch err
        numerical_failure(err) || rethrow()
        NaN
    end
end

# Without a measured value: the sum of the vapor pressures of the pure fluids, which bounds the pressure of three
# phases with liquids that hardly mix, or the lower of their boiling temperatures.
function pure_start(solve, model, x)
    values_ = try
        pures = Clapeyron.split_pure_model(model)
        solves_pressure(solve) ?
        map(m -> first(Clapeyron.saturation_pressure(m, x)), pures) :
        map(m -> first(Clapeyron.saturation_temperature(m, x)), pures)
    catch err
        numerical_failure(err) || rethrow()
        return NaN
    end
    known = filter(isfinite, values_)
    isempty(known) && return NaN
    return solves_pressure(solve) ? sum(known) : 0.95 * minimum(known)
end

# The three phases of `model` at the temperature or the pressure `x`, or `nothing`.
function three_phase_state(solve, model, x, guess)
    primal = Clapeyron.Solvers.primalval(model)
    start = three_phase_start(solve, primal, x, guess)
    if model isa Clapeyron.ActivityModel
        start === nothing && return nothing
        return activity_three_phases(model, x, first(start))
    end
    solution =
        start === nothing ? nothing : solve_three_phases(solve, primal, x, guess, start)
    # the start of Clapeyron finds some of the points that the one above misses
    solution === nothing &&
        (solution = solve_three_phases(solve, primal, x, guess, nothing))
    solution === nothing && return nothing
    return with_derivatives(solve, model, primal, x, solution...)
end

# The solution of Clapeyron from `start`: the value, the three volumes and the mole fractions of the first component,
# or `nothing` when it has not converged, is far from the measured value or has two equal phases.
function solve_three_phases(solve, model, x, guess, start)
    v0 = nothing
    if start !== nothing
        value, volumes, w = start
        v0 = [log10.(volumes)...; first.(w)...]
        solves_pressure(solve) || pushfirst!(v0, value)
    end
    solution = state_or_nothing((m, c) -> solve(m, c; v0), model, x)
    solution === nothing && return nothing
    value, va, vb, vy, a, b, y = solution
    key = solves_pressure(solve) ? :p0 : :T0
    known = isfinite(guess) && guess > 0
    (known && near_guess(key, (value,), guess) === nothing) && return nothing
    volumes, fractions = (va, vb, vy), (a[1], b[1], y[1])
    all(isfinite, volumes) && all(w -> 0 <= w <= 1, fractions) || return nothing
    vy > max(va, vb) || return nothing
    apart(i, j) =
        abs(fractions[i] - fractions[j]) > SAME_PHASE ||
        abs(volumes[i] / volumes[j] - 1) > SAME_PHASE
    apart(1, 2) && apart(1, 3) && apart(2, 3) || return nothing
    return value, volumes, fractions
end

# The state with the derivatives in the parameters of `model`, by the implicit function theorem on the same
# equations: equal chemical potentials and pressures.
function with_derivatives(solve, model, primal, x, value, volumes, fractions)
    u0 = Float64[log.(volumes)...; fractions...]
    solves_pressure(solve) || push!(u0, value)
    function equations(u, (m,))
        w = ntuple(i -> [u[3+i], 1 - u[3+i]], 3)
        v = ntuple(i -> exp(u[i]), 3)
        F = zeros(Base.promote_eltype(m, u, Float64), length(u))
        spec = solves_pressure(solve) ? Clapeyron.Tspec(x) : Clapeyron.Pspec(x, u[7])
        return Clapeyron.μp_equality(m, F, spec, v, w)
    end
    u =
        model === primal ? u0 :
        Clapeyron.__gradients_for_root_finders(u0, (model,), (primal,), equations)
    v = ntuple(i -> exp(u[i]), 3)
    w = ntuple(i -> [u[3+i], 1 - u[3+i]], 3)
    solved = solves_pressure(solve) ? Clapeyron.pressure(model, v[3], x, w[3]) : u[7]
    return ThreePhaseState(promote(solved, v...)[1], v, w)
end

function activity_three_phases(model, T, p)
    liquids = flash_state(model, T, p, 1, NaN, ONE_OF_TWO_LIQUIDS)
    liquids === nothing && return nothing
    a, b = liquids
    state = saturation_state(bubble_pressure, model, T, a, Float64(Clapeyron.primalval(p)))
    state === nothing && return nothing
    value, va, vy, y = state
    value, v1, v2, _ = promote(value, va, vy, a[1])
    return ThreePhaseState(
        value,
        (v1, v1, v2),
        map(w -> collect(typeof(value), w), (a, b, y)),
    )
end

# The mole fraction of the component `k` in the vapor, or in the liquid that is closer to the measured one: their
# numbers in the archive have no order.
function phase_fraction(state::ThreePhaseState, k, phase, guess)
    j = Int(k)
    j in (1, 2) || return NaN
    a, b, y = map(w -> w[j], state.compositions)
    phase === :vapour && return y
    return closest_fraction(a, b, guess)
end

function (f::ThreePhases)(model, x, k = 0; phase = :liquid, guess::Real = NaN)
    state = three_phase_state(f.solve, model, x, f.fraction ? NaN : guess)
    state === nothing && return NaN
    return f.fraction ? phase_fraction(state, k, phase, guess) : state.value
end

function composition_evaluate!(
    out,
    m::ClapeyronModel,
    f::ThreePhases,
    args::Tuple;
    guess = nothing,
    phase = :stable,
)
    states = model_states(m)
    nan = convert(eltype(out), NaN)
    @inbounds for i in eachindex(out)
        x = args[1][i]
        start = guess === nothing ? NaN : Float64(guess[i])
        key = (:three_phases, solves_pressure(f.solve), Float64(x))
        state = states === nothing ? nothing : get(states, key, nothing)
        if state === nothing
            state = three_phase_state(f.solve, m.model, x, f.fraction ? NaN : start)
            state === nothing || states === nothing || (states[key] = state)
        end
        value =
            state === nothing ? nan :
            f.fraction ? phase_fraction(state, args[2][i], phase, start) : state.value
        out[i] = isfinite(value) ? value : nan
    end
    return out
end
