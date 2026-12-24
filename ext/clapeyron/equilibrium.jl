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

# The mole fraction of the component `k` of a binary mixture in one phase (`phase = :liquid` or
# `:vapour`) of the flash at the temperature `T` and the pressure `p`.
struct FlashComposition <: Function end

(::FlashComposition)(model, T, p, k; phase = :liquid, guess::Real = NaN) =
    flash_fraction(flash_state(model, T, p, k, phase, guess), k, phase)

function component_fraction(w, k)
    j = Int(k)
    (w === nothing || !(1 <= j <= length(w))) && return NaN
    return w[j]
end

flash_fraction(state, k, phase) =
    state === nothing ? NaN : component_fraction(phase === :liquid ? state[1] : state[2], k)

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
        FLASH_PROPERTY,
        FlashComposition();
        args = (:temperature, :pressure, :component),
        phased = true,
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

is_composition(f) = f isa Union{PhaseComposition,FlashComposition}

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
flash_key(T, p) = (:flash, Float64(T), Float64(p))

# The bubble or dew points of a fit, solved as `mixture_loop!` does, with their states kept.
function saturation_loop!(out, f, model, args::Tuple, nc::Int, guess, states::States)
    nan = convert(eltype(out), NaN)
    @inbounds for i in eachindex(out)
        point = map(c -> c[i], args)
        x = point[1]
        z = [point[1+j] for j = 1:nc]
        start = guess === nothing ? NaN : Float64(guess[i])
        state = try
            saturation_state(f, model, x, z, start)
        catch err
            numerical_failure(err) || rethrow()
            nothing
        end
        state === nothing || (states[saturation_key(f, x, z)] = state)
        out[i] = state === nothing ? nan : first(state)
    end
    return out
end

# The compositions of the points of a group, from the states of the model when it has them.
function composition_evaluate!(
    out,
    m::ClapeyronModel,
    f::PhaseComposition,
    args::Tuple;
    guess = nothing,
    phase = :stable,
)
    nc = length(m.components)
    states = model_states(m)
    nan = convert(eltype(out), NaN)
    @inbounds for i in eachindex(out)
        x, k = args[1][i], args[2][i]
        z = [args[2+j][i] for j = 1:nc]
        key = saturation_key(f.saturation, x, z)
        state = states === nothing ? nothing : get(states, key, nothing)
        if state === nothing
            state = try
                saturation_state(f.saturation, m.model, x, z, NaN)
            catch err
                numerical_failure(err) || rethrow()
                nothing
            end
            state === nothing || states === nothing || (states[key] = state)
        end
        value = component_fraction(state === nothing ? nothing : last(state), k)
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
        key = flash_key(T, p)
        state = states === nothing ? nothing : get(states, key, nothing)
        if state === nothing
            start = guess === nothing ? NaN : Float64(guess[i])
            state = flash_state(m.model, T, p, k, phase, start)
            state === nothing || states === nothing || (states[key] = state)
        end
        value = flash_fraction(state, k, phase)
        out[i] = isfinite(value) ? value : nan
    end
    return out
end

# ---- the flash of a binary mixture ----------------------------------------------------------
# The two phases of a binary mixture at `(T, p)`: u = (x₁, y₁), the mole fractions of the first
# component in the liquid and in the vapor, solve the equal fugacities of both components. Newton's
# method starts from the measured mole fraction `guess` of the component `k` in `phase`, with the
# other phase from the fugacity coefficients of the measured one; without it (or when it does not
# converge), the flash of Clapeyron from the equimolar feed. Two phases of the same composition are
# one phase, and the point has no value. A model of dual numbers (a fit with a gradient) is solved
# with its values, and one step of Newton with the dual model gives the derivatives (the implicit
# function theorem).
const FLASH_ITERATIONS = 30
const FLASH_TOLERANCE = 1.0e-10
const SAME_PHASE = 1.0e-6

function flash_residual(model, u, T, p)
    x = [u[1], 1 - u[1]]
    y = [u[2], 1 - u[2]]
    φl = Clapeyron.fugacity_coefficient(model, p, T, x; phase = :liquid, threaded = false)
    φv = Clapeyron.fugacity_coefficient(model, p, T, y; phase = :vapour, threaded = false)
    return log.(x .* φl) .- log.(y .* φv)
end

function flash_state(model, T, p, k, phase, guess)
    primal = Clapeyron.Solvers.primalval(model)
    u = flash_start(primal, Float64(T), Float64(p), k, phase, guess)
    solved = u === nothing ? nothing : flash_newton(primal, u, Float64(T), Float64(p))
    solved === nothing && (solved = clapeyron_flash(primal, Float64(T), Float64(p)))
    solved === nothing && return nothing
    if primal !== model
        solved = flash_derivatives(model, primal, solved, Float64(T), Float64(p))
        solved === nothing && return nothing
    end
    x1, y1 = solved
    return ([x1, 1 - x1], [y1, 1 - y1])
end

# The derivatives of a solved flash in the parameters of a dual model, by the implicit function
# theorem on the state of both phases: the mole fractions and the logarithms of the molar volumes,
# with equal chemical potentials and the pressure of the point in each phase. The volumes are those
# of the stable root at each composition, so no root of a given phase is searched for: at high
# pressure the phase rich in carbon dioxide of carbon dioxide + water is dense, and a root of the
# vapour does not exist there. A step that is not finite leaves the point without a value.
function flash_derivatives(model, primal, u, T, p)
    v = try
        x = [u[1], 1 - u[1]]
        y = [u[2], 1 - u[2]]
        vl = Clapeyron.volume(primal, p, T, x; threaded = false)
        vv = Clapeyron.volume(primal, p, T, y; threaded = false)
        [u[1], u[2], log(vl), log(vv)]
    catch err
        numerical_failure(err) || rethrow()
        return nothing
    end
    all(isfinite, v) || return nothing
    J = ForwardDiff.jacobian(w -> flash_volume_residual(primal, w, T, p), v)
    all(isfinite, J) || return nothing
    F = flash_volume_residual(model, v, T, p)
    step = try
        J \ F
    catch err
        err isa SingularException || rethrow()
        return nothing
    end
    all(isfinite, step) || return nothing
    return [v[1] - step[1], v[2] - step[2]]
end

function flash_volume_residual(model, w, T, p)
    x = (w[1], 1 - w[1])
    y = (w[2], 1 - w[2])
    vl, vv = exp(w[3]), exp(w[4])
    RT = Clapeyron.R̄ * T
    μl = Clapeyron.VT_chemical_potential(model, vl, T, collect(x))
    μv = Clapeyron.VT_chemical_potential(model, vv, T, collect(y))
    return [
        (μl[1] - μv[1]) / RT,
        (μl[2] - μv[2]) / RT,
        Clapeyron.pressure(model, vl, T, collect(x)) / p - 1,
        Clapeyron.pressure(model, vv, T, collect(y)) / p - 1,
    ]
end

function flash_start(model, T, p, k, phase, guess)
    j = Int(k)
    (isfinite(guess) && 0 < guess < 1 && j in (1, 2)) || return nothing
    first_fraction = j == 1 ? guess : 1 - guess
    known = [first_fraction, 1 - first_fraction]
    other = copy(known)
    try
        φk = Clapeyron.fugacity_coefficient(model, p, T, known; phase, threaded = false)
        other_phase = phase === :liquid ? :vapour : :liquid
        for _ = 1:5
            φo = Clapeyron.fugacity_coefficient(
                model,
                p,
                T,
                other;
                phase = other_phase,
                threaded = false,
            )
            other .= known .* φk ./ φo
            other ./= sum(other)
        end
    catch err
        numerical_failure(err) || rethrow()
        return nothing
    end
    all(isfinite, other) || return nothing
    return phase === :liquid ? [known[1], other[1]] : [other[1], known[1]]
end

function flash_newton(model, u, T, p)
    u = copy(u)
    for _ = 1:FLASH_ITERATIONS
        F, J = try
            flash_residual(model, u, T, p),
            ForwardDiff.jacobian(v -> flash_residual(model, v, T, p), u)
        catch err
            numerical_failure(err) || rethrow()
            return nothing
        end
        all(isfinite, F) || return nothing
        maximum(abs, F) <= FLASH_TOLERANCE && return two_phases(u)
        step = try
            J \ F
        catch err
            err isa SingularException || rethrow()
            return nothing
        end
        # keep the mole fractions inside (0, 1)
        λ = 1.0
        while any(v -> !(0 < v < 1), u .- λ .* step) && λ > 1.0e-4
            λ /= 2
        end
        u .-= λ .* step
    end
    return nothing
end

two_phases(u) = abs(u[1] - u[2]) > SAME_PHASE ? u : nothing

function clapeyron_flash(model, T, p)
    result = try
        Clapeyron.tp_flash2(model, p, T, [0.5, 0.5], Clapeyron.MichelsenTPFlash())
    catch err
        numerical_failure(err) || rethrow()
        return nothing
    end
    length(result.compositions) == 2 || return nothing
    liquid = argmin(result.volumes)
    x = result.compositions[liquid]
    y = result.compositions[3-liquid]
    return two_phases([x[1], y[1]])
end
