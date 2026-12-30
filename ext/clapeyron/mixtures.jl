# Models of mixtures: a `ClapeyronModel` of several components. Its properties are those of the
# registry of the family `:clapeyron_mixture`, whose functions take the composition (mole
# fractions in the order of the model) as their last argument; a fit sees it as the conditions
# `:z1, :z2, ...` (see `model_args`). The parameters that a fit of a mixture changes are those
# of the pairs of components (`k12`, `l12`, ...), written into the cross terms of the equation
# on a copy of the model at each evaluation.

const MIXTURE = :clapeyron_mixture

# The conditions of a homogeneous property of a mixture; the composition is always the last one.
const MIXTURE_ARGS = (:pressure, :temperature, :composition)

is_mixture(m::ClapeyronModel) = length(m.components) > 1

# ---- properties ---------------------------------------------------------------------------
# The properties of the data that are, for a mixture, one of two properties of the model,
# chosen by the phase whose composition the source gives: (that of the liquid, that of the vapor).
const SATURATION_TARGETS = Dict{String,NTuple{2,String}}(
    "Vapor or sublimation pressure" => ("Bubble pressure", "Dew pressure"),
    "Boiling temperature at pressure P" => ("Bubble temperature", "Dew temperature"),
)

mixture_supports(property::AbstractString) =
    haskey(get(ThermophysicalDB.PROPERTY_REGISTRY, MIXTURE, ()), property) ||
    haskey(SATURATION_TARGETS, property) ||
    property in ThermophysicalDB.FRACTIONS

# The properties that depend on the kind of the model: an activity model has no temperature of two liquids
# (the composition takes its place) and no fugacity of a solute, and a crystal needs a solid.
function mixture_supports(m::ClapeyronModel, property::AbstractString)
    is_virial(m) && return virial_supports(MIXTURE, property)
    # (an activity model is one of the liquid)
    property == SECOND_VIRIAL && return !(m.model isa Clapeyron.ActivityModel)
    # a solubility, in any of its scales
    property in ThermophysicalDB.SOLUBILITY_SCALES && solid_of(m) !== nothing && return true
    mixture_supports(property) || return false
    # (Clapeyron takes the molar masses of the model for it, and this one has none)
    property == "Speed of sound" && m.model isa Clapeyron.aspenNRTLModel && return false
    property in (SOLID_LIQUID, SOLUBILITY) && return solid_of(m) !== nothing
    return !(property in ThermophysicalDB.HENRY_CONSTANTS) ||
           !(m.model isa Clapeyron.ActivityModel)
end

function ThermophysicalDB.mixture_property(
    m::ClapeyronModel,
    property::AbstractString,
    composition_phase::AbstractString,
)
    is_mixture(m) || return String(property)
    mixture_supports(m, property) || return nothing
    property == LIQUID_LIQUID &&
        m.model isa Clapeyron.ActivityModel &&
        return LIQUID_FRACTION
    targets = get(SATURATION_TARGETS, property, nothing)
    targets === nothing && return mixture_supports(property) ? String(property) : nothing
    phase = clapeyron_phase(composition_phase)
    phase === :liquid && return targets[1]
    phase === :vapour && return targets[2]
    return nothing
end

# The conditions of a property of a mixture: those of its function, with the composition as one
# mole fraction per component (a flash has none).
function mixture_args(m::ClapeyronModel, property::AbstractString)
    spec = property_spec(MIXTURE, property)
    n = length(m.components)
    last(spec.args) === :tie_line && return (
        Base.front(spec.args)...,
        ntuple(ThermophysicalDB.own_arg, n)...,
        ntuple(ThermophysicalDB.other_arg, n)...,
    )
    last(spec.args) === :composition || return spec.args
    return (
        Base.front(spec.args)...,
        ntuple(k -> ThermophysicalDB.composition_arg(k), n)...,
    )
end

function mixture_evaluate(
    m::ClapeyronModel,
    property::AbstractString,
    args::Tuple;
    phase::AbstractString = "",
)
    spec = property_spec(MIXTURE, property)
    if is_composition(spec.f)
        out = Vector{Float64}(undef, 1)
        composition_evaluate!(
            out,
            m,
            spec.f,
            map(a -> [a], args);
            phase = spec.phased ? something(composition_phase(phase), :unknown) : :stable,
        )
        return out[1]
    end
    n = length(m.components)
    length(args) == length(spec.args) - 1 + n || throw(
        DimensionMismatch(
            "$(repr(property)) of a mixture of $n components takes $(length(spec.args) - 1 + n) conditions, got $(length(args))",
        ),
    )
    ph = spec.phased ? phase_of(m, phase) : :stable
    ph === nothing && return NaN
    return mixture_point(spec.f, model_of(m, spec.f), spec.phased, ph, args, n)
end

function mixture_evaluate!(
    out::AbstractVector,
    m::ClapeyronModel,
    property::AbstractString,
    args::Tuple;
    phase::AbstractString = "",
    guess::Union{Nothing,AbstractVector} = nothing,
)
    spec = property_spec(MIXTURE, property)
    n = length(out)
    if is_composition(spec.f)
        ph = spec.phased ? composition_phase(phase) : :stable
        ph === nothing && return fill!(out, NaN)
        return composition_evaluate!(out, m, spec.f, args; guess, phase = ph)
    end
    all(c -> length(c) == n, args) || throw(
        DimensionMismatch(
            "the conditions have $(join(map(length, args), ", ")) values and the output has $n",
        ),
    )
    ph = spec.phased ? phase_of(m, phase) : :stable
    if ph === nothing
        fill!(out, NaN)
        return out
    end
    nc = length(m.components)
    guess === nothing ||
        length(guess) == n ||
        throw(
            DimensionMismatch(
                "the guesses have $(length(guess)) values and the output has $n",
            ),
        )
    # the bubble and dew points of a fit keep their states, for the compositions of the same points
    states = model_states(m)
    states !== nothing &&
        is_saturation(spec.f) &&
        vle_mode(m) === :solve &&
        return saturation_loop!(
            out,
            spec.f,
            m.model,
            args,
            nc,
            guess,
            states,
            model_starts(m),
        )
    excess = excess_part(spec.f)
    excess !== nothing &&
        all(c -> eltype(c) === Float64, args) &&
        return excess_loop!(out, excess, m.model, ph, args, nc)
    if spec.phased
        near = takes_guess(spec.f) ? guess : nothing
        shared = shared_loop!(out, spec.f, m, ph, args, Val(nc); guess = near)
        shared === nothing || return shared
    end
    model = model_of(m, spec.f)
    (guess === nothing || !takes_guess(spec.f)) &&
        return mixture_loop!(out, spec.f, model, spec.phased, ph, args, nc)
    # the bubble and dew points of a fit, from the fugacities at the measured state
    vle_mode(m) === :measured &&
        is_saturation(spec.f) &&
        return mixture_loop!(
            out,
            measured_form(spec.f),
            m.model,
            false,
            ph,
            args,
            nc,
            guess,
        )
    # a solver started from the measured value of each point
    return mixture_loop!(out, spec.f, model, spec.phased, ph, args, nc, guess)
end

# The model that a property is calculated with: the fluid, with the solid when the property is of a crystal.
model_of(m::ClapeyronModel, f) =
    f in (solid_liquid_temperature, crystal_solubility) && solid_of(m) !== nothing ?
    with_solid(m.model, m.components, solid_of(m)) : calculated(m)

# The stability test of Clapeyron (`phase = :stable`) has no value for a multifluid model when a
# component is absent (the second derivatives in its amount are infinite), so an edge of the
# composition (a pure fluid, a binary of a model of five) had no value either. An absent component is
# given as a trace there, which changes the properties by about as much.
const TRACE_FRACTION = 1.0e-12

# One point: the conditions before the composition, and the composition as a vector.
function mixture_point(
    f::F,
    model,
    phased::Bool,
    phase::Symbol,
    point::Tuple,
    n::Int,
    guess::Real = NaN,
) where {F}
    k = length(point) - n
    conditions = ntuple(j -> point[j], k)
    z = [point[k+j] for j = 1:n]
    phased && phase === :stable && replace!(x -> iszero(x) ? x + TRACE_FRACTION : x, z)
    if !isnan(guess)
        return phased ? f(model, conditions..., z; phase, guess) :
               f(model, conditions..., z; guess)
    end
    return phased ? f(model, conditions..., z; phase) : f(model, conditions..., z)
end

function mixture_loop!(
    out,
    f::F,
    model,
    phased::Bool,
    phase::Symbol,
    args::Tuple,
    n::Int,
    guess = nothing,
) where {F}
    nan = convert(eltype(out), NaN)
    @inbounds for i in eachindex(out)
        point = map(c -> c[i], args)
        start = guess === nothing ? NaN : Float64(guess[i])
        out[i] = try
            mixture_point(f, model, phased, phase, point, n, start)
        catch err
            numerical_failure(err) ? nan : rethrow()
        end
    end
    return out
end

# The pressure or temperature of a bubble or a dew point: the first result of Clapeyron's solver
# (which also takes the composition of a pure substance, on its saturation line). The default
# method of Clapeyron (equal chemical potentials) misses ordinary points from its own initial guess
# (for methane + ethane, 3 MPa bubble points at 230 K to 280 K). So the methods are tried in turn
# until one gives a value: with a `guess` (the measured value of the point, in a fit), the default
# method started from it, which found every such point of methane + ethane with Peng-Robinson and
# PC-SAFT; then from the estimate that the fugacities at the measured state give (`estimate`), which
# is closer to the point of the model when the parameters are far from the data; then the default
# method from its own start; then the fugacity method; and last the default method from the volume of the
# liquid (`state_from_liquid`). The result is the whole state of the point
# (the pressure or the temperature, the volumes of the two phases and the composition of the other
# phase), or `nothing`. A root very far from the `guess` is not the measured point, nor is an
# equilibrium of two dense phases (`measured_root`).
function saturation_state(
    solve::F,
    estimate::E,
    method::M,
    key::Symbol,
    model,
    x,
    z,
    guess,
    fallback,
) where {F,E,M}
    if isfinite(guess) && guess > 0
        # a start is a number, also in a fit with dual numbers (where the estimate is one)
        from(start) =
            method(; NamedTuple{(key,)}((Float64(Clapeyron.primalval(start)),))...)
        bubble = solve in (Clapeyron.bubble_pressure, Clapeyron.bubble_temperature)
        near(state) = measured_root(key, state, guess, model, z, bubble)
        state = near(state_or_nothing(solve, model, x, z, from(guess)))
        state === nothing || return state
        start = estimate_or_nan(estimate, model, x, z, guess)
        if isfinite(start) && start > 0
            state = near(state_or_nothing(solve, model, x, z, from(start)))
            state === nothing || return state
        end
        state = near(state_or_nothing(solve, model, x, z, method()))
        state === nothing || return state
        state = near(state_or_nothing(solve, model, x, z, fallback))
        state === nothing || return state
        return near(state_from_liquid(solve, method, key, model, x, z, guess))
    end
    state = state_or_nothing(solve, model, x, z)
    state === nothing || return state
    state = state_or_nothing(solve, model, x, z, fallback)
    state === nothing || return state
    return state_from_liquid(solve, method, key, model, x, z, guess)
end

# How far from the measured value a root may be, as a ratio. Equal chemical potentials have other
# solutions than the measured point: a dense one at 998 MPa for propane + oxygen of GERG-2008 at
# 120 K, measured at 0.5 MPa. A factor of 100 in the pressure is far beyond the error of a model at
# the start of a fit, and close to a factor of 2 in the temperature (ln p is linear in 1/T, with a
# slope near -10 times the boiling temperature).
const FARTHEST_ROOT = (p0 = 100.0, T0 = 2.0)

function near_guess(key::Symbol, state, guess)
    state === nothing && return nothing
    ratio = getproperty(FARTHEST_ROOT, key)
    return guess / ratio <= first(state) <= guess * ratio ? state : nothing
end

# `near_guess`, without the roots whose vapor is as dense as a liquid. When a model has no bubble or dew point close to the
# measured one, the later starts of the solver can end in an equilibrium of two dense phases at a much higher
# pressure: 437 MPa for a dew point of carbon dioxide + toluene measured at 8.6 MPa. The volume of such a vapor was a third of the
# critical volumes of the components, weighted by its mole fractions; that of an upper dew point next to the critical point was 0.85 of them.
# A root close to the measured point stays, whatever its volume: two gases can be in equilibrium at high pressures.
const DENSE_VAPOR = 0.5              # the smallest volume of a vapor, as a share of the critical one
const DENSE_PHASES = 2.0             # a vapor with this many times the volume of its liquid needs no check
const CLOSE_ROOT = (p0 = 2.0, T0 = 1.1)

function measured_root(key::Symbol, state, guess, model, z, bubble::Bool)
    state = near_guess(key, state, guess)
    state === nothing && return nothing
    root, liquid, vapor = map(x -> Float64(Clapeyron.primalval(x)), Tuple(state)[1:3])
    ratio = getproperty(CLOSE_ROOT, key)
    guess / ratio <= root <= guess * ratio && return state
    vapor >= DENSE_PHASES * liquid && return state
    w = bubble ? map(x -> Float64(Clapeyron.primalval(x)), state[4]) : z ./ sum(z)
    # (without the critical points of the components there is nothing to compare with)
    return vapor < DENSE_VAPOR * critical_volume_of(model, w) ? nothing : state
end

# The critical volumes of the pure components, weighted by the mole fractions `w`.
function critical_volume_of(model, w)
    return try
        pure = Clapeyron.split_pure_model(Clapeyron.Solvers.primalval(model))
        sum(
            w[i] * Float64(Clapeyron.crit_pure(pure[i])[3]) for
            i in eachindex(w) if w[i] > 0
        )
    catch err
        numerical_failure(err) || rethrow()
        NaN
    end
end

state_value(state) = state === nothing ? NaN : first(state)

# The iterations of each try at a bubble or a dew point in a fit. Clapeyron allows 1000, which a
# point that the model does not have spends in full (80 ms): for carbon dioxide + methane with
# Peng-Robinson 20 of them already find every point that 1000 find.
# The fugacity methods allow 10,000, which took 2 s and 500 MB for one point of ethanol + water with a CPA.
const FIT_ITERATIONS = 100

function state_or_nothing(solve::F, model, conditions...) where {F}
    return try
        state = solve(model, conditions...)
        isfinite(first(state)) ? state : nothing
    catch err
        numerical_failure(err) || rethrow()
        nothing
    end
end

function estimate_or_nan(estimate::E, model, x, z, guess) where {E}
    return try
        estimate(model, x, z; guess)
    catch err
        numerical_failure(err) || rethrow()
        NaN
    end
end

bubble_pressure(model, T, z; guess::Real = NaN) =
    state_value(saturation_state(bubble_pressure, model, T, z, guess))
saturation_state(::typeof(bubble_pressure), model, T, z, guess::Real) = saturation_state(
    Clapeyron.bubble_pressure,
    measured_bubble_pressure,
    (; start...) ->
        Clapeyron.ChemPotBubblePressure(; start..., max_iters = FIT_ITERATIONS),
    :p0,
    model,
    T,
    z,
    guess,
    Clapeyron.FugBubblePressure(; max_iters = FIT_ITERATIONS),
)
dew_pressure(model, T, z; guess::Real = NaN) =
    state_value(saturation_state(dew_pressure, model, T, z, guess))
function saturation_state(::typeof(dew_pressure), model, T, z, guess::Real)
    state = saturation_state(
        Clapeyron.dew_pressure,
        measured_dew_pressure,
        (; start...) ->
            Clapeyron.ChemPotDewPressure(; start..., max_iters = FIT_ITERATIONS),
        :p0,
        model,
        T,
        z,
        guess,
        Clapeyron.FugDewPressure(; max_iters = FIT_ITERATIONS),
    )
    return isfinite(guess) && guess > 0 ? same_branch(state, model, T, z, Float64(guess)) :
           state
end

# A vapor can have two dew pressures at one temperature (the retrograde region of a gas with a heavier
# component): it begins to condense at the lower one and is a single phase again above the upper one. The solver
# of Clapeyron takes the composition of its first liquid from the lower branch, also when it gets the measured
# pressure, so it gives the lower root. Both roots are equilibria, at different pressures: the smallest Gibbs energy
# does not choose between them. The stability of the vapor does (`upper_side`). A point of the upper branch is
# solved again from the liquid and the volumes of its side. When that has no root, a state of the lower
# branch is not the measured point and is left out, and the point takes the estimate of `measured_dew_pressure`.
const SAME_ROOT = 0.05               # roots closer than this (in ln p) to the measured pressure stay
const SAME_PHASE = 1.0e-3            # a liquid as close as this to the vapor (mole fractions) is the same phase

function same_branch(state, model, T, z, p::Float64)
    found = state === nothing ? NaN : Float64(Clapeyron.primalval(first(state)))
    abs(log(found / p)) <= SAME_ROOT && return state
    side = upper_side(Clapeyron.primalval(model), T, p, z)   # a start is made of numbers, not of dual numbers
    side === nothing && return state
    method = Clapeyron.ChemPotDewPressure(;
        p0 = side.p,
        x0 = side.w,
        vol0 = (side.Vo, side.Vk),
        max_iters = FIT_ITERATIONS,
    )
    upper = state_or_nothing(Clapeyron.dew_pressure, model, T, z, method)
    upper = measured_root(:p0, upper, p, model, z, false)
    if upper !== nothing && !same_phase(Clapeyron.primalval(upper[4]), z)
        # the solver can still go down to the lower root
        root = Float64(Clapeyron.primalval(first(upper)))
        abs(log(root / found)) <= SAME_ROOT || return upper
    end
    # the first search can have given the upper root by itself, farther from the measured pressure
    return found >= side.p ? state : nothing
end

same_phase(w, z) = maximum(k -> abs(w[k] - z[k] / sum(z)), eachindex(z)) <= SAME_PHASE

# The state of the vapor `z` at `(T, p)`, or at the first lower pressure where a liquid can form, when it is on the
# side of the upper dew pressure, and `nothing` when it is on that of the lower one. With the sum S of
# `other_phase`, which is one at both roots and larger between them (a liquid would form), S increases with the
# pressure at the lower root (it is proportional to p for ideal phases) and decreases at the upper one. Above the
# upper root the vapor is stable and soon has no other phase at all, so the pressure goes down in small steps.
const SIDE_STEP = 0.93
const SIDE_STEPS = 15                # down to a third of the measured pressure
# The substitutions go on until the composition does not change: next to the upper root they move slowly, also when
# they are on the way to the phase of the vapor itself, and S has no meaning before the end.
const LIQUID_ITERATIONS = 10
const LIQUID_ROUNDS = 15
const LIQUID_CHANGE = 1.0e-6

function upper_side(model, T, p, z)
    return try
        search_upper_side(model, T, p, z)
    catch err
        numerical_failure(err) || rethrow()
        nothing
    end
end

function search_upper_side(model, T, p, z)
    (isfinite(p) && p > 0) || return nothing
    for _ = 1:SIDE_STEPS
        a = heavy_liquid(model, T, p, z)
        if a !== nothing
            slope = liquid_slope(model, T, p, z, a)
            isnan(slope) || return slope < 0 ? (; p, slope, a.S, a.w, a.Vo, a.Vk) : nothing
        end
        p *= SIDE_STEP
    end
    return nothing
end

# The slope of ln S with ln p from the settled liquid `a` at `(T, p)`: negative next to the upper dew pressure. NaN when
# there is no liquid at a slightly higher pressure.
function liquid_slope(model, T, p, z, a)
    h = 1.0e-3
    b = settled_liquid(model, T, p * (1 + h), z, copy(a.w))
    return b === nothing ? NaN : log(b.S / a.S) / log1p(h)
end

# The same choice for a dew temperature. A line of constant pressure crosses the dew curve twice in the retrograde
# region, and the solver of Clapeyron, which starts from the composition of the lower branch, goes to one root
# or to the other when the parameters change in the last digits: the value jumps by tens of kelvins, and the loss of a
# fit with it. The solver finds the root next to a measured point of the upper side only from a start
# very close to it, which the upper dew pressures at a few temperatures give (`upper_dew_start`).
const LNP_SLOPE = 10.0               # of ln p with ln T along a saturation line, about

function same_branch_temperature(state, model, p, z, T::Float64)
    found = state === nothing ? NaN : Float64(Clapeyron.primalval(first(state)))
    abs(log(found / T)) <= SAME_ROOT / LNP_SLOPE && return state
    numbers = Clapeyron.primalval(model)
    upper_side(numbers, T, p, z) === nothing && return state
    start = upper_dew_start(numbers, p, z, T)
    start === nothing && return nothing
    method = Clapeyron.ChemPotDewTemperature(;
        T0 = start.T,
        x0 = start.x,
        vol0 = start.volumes,
        max_iters = FIT_ITERATIONS,
    )
    upper = state_or_nothing(Clapeyron.dew_temperature, model, p, z, method)
    upper === nothing && return nothing
    root = Float64(Clapeyron.primalval(first(upper)))
    return abs(log(root / start.T)) <= SAME_ROOT / LNP_SLOPE ? upper : nothing
end

# The temperature next to `T` where the upper dew pressure is `p`, with the liquid and the volumes there, by a few steps of
# the secant in ln p and ln T; `nothing` when the upper branch does not reach that pressure.
const START_STEPS = 12
const START_CHANGE = 0.02            # the largest step in ln T
const START_PRESSURE = 1.0e-3        # the distance in ln p from which the solver of the temperature takes over

function upper_dew_start(model, p, z, T)
    before = nothing
    for _ = 1:START_STEPS
        state = saturation_state(dew_pressure, model, T, z, p)
        state === nothing && return nothing
        f = log(first(state) / p)
        abs(f) <= START_PRESSURE &&
            return (; T, x = collect(Float64, state[4]), volumes = (state[2], state[3]))
        slope = before === nothing ? LNP_SLOPE : (f - before.f) / (log(T) - before.lnT)
        before = (; f, lnT = log(T))
        T *= exp(clamp(-f / slope, -START_CHANGE, START_CHANGE))
    end
    return nothing
end

# The liquid that the vapor `z` can form at `(T, p)`, from one of the pure liquids (almost pure: the coefficients
# need an amount of each component): the composition that the vapor gives by itself is close to `z`, and the
# substitutions end in the same phase.
function heavy_liquid(model, T, p, z)
    n = length(z)
    trace = 1.0e-3
    Vk = Clapeyron.volume(model, p, T, z; phase = :vapour)
    isfinite(Vk) || return nothing
    w = z .* Clapeyron.VT_fugacity_coefficient(model, Vk, T, z, p)
    for k = 1:n
        x = fill(trace / (n - 1), n)
        x[k] = 1 - trace
        V = Clapeyron.volume(model, p, T, x; phase = :liquid)
        isfinite(V) || return nothing
        w[k] /= Clapeyron.VT_fugacity_coefficient(model, V, T, x, p)[k]
    end
    all(isfinite, w) || return nothing
    w ./= sum(w)
    return settled_liquid(model, T, p, z, w)
end

# `other_phase` for a liquid from the start `w`, `nothing` when it is the phase of the vapor or does not settle.
function settled_liquid(model, T, p, z, w)
    for _ = 1:LIQUID_ROUNDS
        found = other_phase(model, T, p, z, false; inner = LIQUID_ITERATIONS, w)
        (found === nothing || same_phase(found.w, z)) && return nothing
        change = maximum(k -> abs(found.w[k] - w[k]), eachindex(w))
        w = found.w
        change <= LIQUID_CHANGE && return found
    end
    return nothing
end
bubble_temperature(model, p, z; guess::Real = NaN) =
    state_value(saturation_state(bubble_temperature, model, p, z, guess))
saturation_state(::typeof(bubble_temperature), model, p, z, guess::Real) = saturation_state(
    Clapeyron.bubble_temperature,
    measured_bubble_temperature,
    (; start...) ->
        Clapeyron.ChemPotBubbleTemperature(; start..., max_iters = FIT_ITERATIONS),
    :T0,
    model,
    p,
    z,
    guess,
    Clapeyron.FugBubbleTemperature(; max_iters = FIT_ITERATIONS),
)
dew_temperature(model, p, z; guess::Real = NaN) =
    state_value(saturation_state(dew_temperature, model, p, z, guess))
function saturation_state(::typeof(dew_temperature), model, p, z, guess::Real)
    state = saturation_state(
        Clapeyron.dew_temperature,
        measured_dew_temperature,
        (; start...) ->
            Clapeyron.ChemPotDewTemperature(; start..., max_iters = FIT_ITERATIONS),
        :T0,
        model,
        p,
        z,
        guess,
        Clapeyron.FugDewTemperature(; max_iters = FIT_ITERATIONS),
    )
    return isfinite(guess) && guess > 0 ?
           same_branch_temperature(state, model, p, z, Float64(guess)) : state
end

# The density of a mixture, started from the measured value of a point. Without a phase the volume
# solver of Clapeyron finds the liquid and the vapour roots and keeps the stable one; at some states
# (a gas at 0.6 MPa and 360 K, for propane + carbon dioxide) one of the two searches fails, and the
# point has a value or not depending on the parameters, which puts steps in the loss of a fit and
# stops a search where it starts. A fit has the measured density, the root of the measured phase is
# the one next to it, so the solver starts from it (`vol0`); when that fails, the default search
# runs. The value is still a root of the model.
function near_volume(f::F, model, p, T, z, vol0, phase) where {F}
    ignores_start(model) &&
        return f(model, p, T, z; phase = nearest_phase(model, p, T, z, vol0, phase))
    value = try
        f(model, p, T, z; phase, vol0)
    catch err
        numerical_failure(err) ? NaN : rethrow()
    end
    return isfinite(value) ? value : f(model, p, T, z; phase)
end

# A cubic equation solves its polynomial, and Clapeyron does not use `vol0` in it, nor in a CPA without association,
# which is its cubic part.
ignores_start(model) = false
ignores_start(::Clapeyron.DeltaCubicModel) = true
ignores_start(model::Clapeyron.CPAModel) = !has_association(model.params)

# The phase of the root next to the measured volume, for these equations.
function nearest_phase(model, p, T, z, vol0, phase)
    phase in (:liquid, :vapour) && return phase
    plain, z0 = Clapeyron.primalval(model), Clapeyron.primalval(z)
    p0, T0 = Clapeyron.primalval(p), Clapeyron.primalval(T)
    distance(root) =
        abs(log(max(Clapeyron.volume(plain, p0, T0, z0; phase = root), 0.0) / vol0))
    liquid, vapour = distance(:liquid), distance(:vapour)
    isnan(liquid) && isnan(vapour) && return phase
    return isnan(vapour) || liquid <= vapour ? :liquid : :vapour
end

mixture_volume(model, p, T, z; phase = :unknown, guess::Real = NaN) =
    isnan(guess) ? Clapeyron.volume(model, p, T, z; phase) :
    near_volume(Clapeyron.volume, model, p, T, z, guess, phase)
mixture_mass_density(model, p, T, z; phase = :unknown, guess::Real = NaN) =
    isnan(guess) ? Clapeyron.mass_density(model, p, T, z; phase) :
    near_volume(
        Clapeyron.mass_density,
        model,
        p,
        T,
        z,
        Clapeyron.molecular_weight(model, z) / guess,
        phase,
    )
# `aspenNRTL` has no molar masses, and Clapeyron asks for them: they are those of its pure fluids.
mixture_mass_density(
    model::Clapeyron.aspenNRTLModel,
    p,
    T,
    z;
    phase = :unknown,
    guess::Real = NaN,
) = begin
    M = mixture_molar_mass(model, z) / sum(z)
    M * mixture_molar_density(model, p, T, z; phase, guess = guess / M)
end
mixture_molar_density(model, p, T, z; phase = :unknown, guess::Real = NaN) =
    isnan(guess) ? Clapeyron.molar_density(model, p, T, z; phase) :
    near_volume(Clapeyron.molar_density, model, p, T, z, inv(guess), phase)

# The functions of the registry that start from the measured value of a point.
takes_guess(f) =
    is_saturation(f) ||
    f in (mixture_volume, mixture_mass_density, mixture_molar_density) ||
    f in (liquid_liquid_temperature, solid_liquid_temperature, crystal_solubility)
is_saturation(f) = f in (bubble_pressure, dew_pressure, bubble_temperature, dew_temperature)

# ---- bubble and dew points at the measured state --------------------------------------------
# How a model evaluates the bubble and dew points of a fit: `:solve` (the default) solves each
# point; `:measured` takes them from the fugacities at the measured state (see
# `measured_pressure`), which `fit_pairs` uses for its search.
vle_mode(m::ClapeyronModel) = get(m.options, :vle, :solve)

function ThermophysicalDB.with_vle(m::ClapeyronModel, mode::Symbol)
    mode in (:solve, :measured) || throw(
        ArgumentError(
            "the bubble and dew points are evaluated by :solve or :measured, got $(repr(mode))",
        ),
    )
    return ClapeyronModel(
        m.model,
        m.constructor,
        m.components,
        merge(m.options, (; vle = mode)),
    )
end

# The bubble (`bubble = true`) or dew pressure at the temperature `T` of the mixture `z`, from the
# fugacities at the measured pressure `p`, without a search of the pressure: the fugacity
# coefficients of the phase of known composition at `(p, T)`, a few successive substitutions for
# the composition of the other phase at the same pressure, w = z φ_known / φ_other normalized,
# and the pressure that equal fugacities give, p Σ x K (bubble) or p / Σ y / K (dew), both
# p S with S the sum before normalizing; `steps` repeats it at that pressure. Each step only
# solves volumes at a fixed pressure and temperature, so it fails only where a phase does not
# exist, and costs a small fraction of a solved point. Two phases of the same molar volume (the
# trivial solution, K = 1, of a supercritical state) are one phase, and the point has no value.
# The coefficients take the pressure of the volumes: without it, Clapeyron 0.6.31 multiplies by the
# density where it should divide.
function measured_pressure(model, T, p, z, bubble::Bool; steps::Int = 3, inner::Int = 5)
    (isfinite(p) && p > 0) || return NaN
    # The estimate of the last step that gave one: far from the equilibrium of the model (a point
    # outside its phase envelope) the first step moves the pressure so far that the next one finds
    # no root of the other phase, and the first estimate is the measure of how far the model is.
    estimate = NaN
    for _ = 1:steps
        found = other_phase(model, T, p, z, bubble; inner)
        found === nothing && return estimate
        S, Vo, Vk = found.S, found.Vo, found.Vk
        abs(Vo - Vk) <= 1.0e-4 * abs(Vk) && return estimate
        p = bubble ? p * S : p / S
        estimate = p
    end
    return estimate
end

# The phase in equilibrium with the known phase `z` at `(T, p)`, by `inner` successive substitutions: its
# composition `w`, the sum `S` before normalizing it (one at a bubble or dew point), and the volumes `Vo` of
# that phase and `Vk` of the known one. `nothing` when one of them does not exist.
function other_phase(model, T, p, z, bubble::Bool; inner::Int, w = nothing)
    known, other = bubble ? (:liquid, :vapour) : (:vapour, :liquid)
    Vk = Clapeyron.volume(model, p, T, z; phase = known)
    isfinite(Vk) || return nothing
    φk = Clapeyron.VT_fugacity_coefficient(model, Vk, T, z, p)
    # the other phase starts from the composition that φ of the known phase alone gives (of the
    # element type of the model: dual numbers in a fit with a gradient), without a start `w`
    w = w === nothing ? (bubble ? z .* φk : z ./ φk) : w .* one(eltype(φk))
    w ./= sum(w)
    S = oftype(first(w), NaN)
    Vo = oftype(Vk, NaN)
    for _ = 1:inner
        Vo = Clapeyron.volume(model, p, T, w; phase = other)
        isfinite(Vo) || return nothing
        φo = Clapeyron.VT_fugacity_coefficient(model, Vo, T, w, p)
        w .= z .* φk ./ φo
        S = sum(w)
        w ./= S
    end
    return isfinite(S) && S > 0 ? (; S, w, Vo, Vk) : nothing
end

# The estimate of an upper dew pressure from the state of `upper_side`: S decreases there, so p/S would move away from
# the root. A step of Newton in ln p with the slope of ln S, which is not taken flatter than `FLATTEST_SLOPE`:
# next to the largest S of the vapor the step would have no limit.
const FLATTEST_SLOPE = -0.5

function upper_dew_estimate(model, T, z, side)
    found = other_phase(model, T, side.p, z, false; inner = 5, w = side.w)
    found === nothing && return NaN
    return side.p * exp(-log(found.S) / min(side.slope, FLATTEST_SLOPE))
end

# The bubble or dew temperature at the pressure `p`, from the measured temperature `T`: the
# pressures that the fugacities give at `T` and at a temperature close to it, and the temperature
# where the pressure is `p`, with ln p linear in 1/T between them (the Clausius-Clapeyron form,
# which holds well over a small interval).
function measured_temperature(model, p, T, z, bubble::Bool)
    (isfinite(T) && T > 0) || return NaN
    T2 = T * (1 + 1.0e-3)
    p1 = measured_pressure(model, T, p, z, bubble)
    p2 = measured_pressure(model, T2, p, z, bubble)
    (isfinite(p1) && isfinite(p2) && p1 > 0 && p2 > 0 && p1 != p2) || return NaN
    slope = (log(p2) - log(p1)) / (1 / T2 - 1 / T)
    return inv(1 / T + (log(p) - log(p1)) / slope)
end

measured_bubble_pressure(model, T, z; guess::Real = NaN) =
    measured_pressure(model, T, guess, z, true)
function measured_dew_pressure(model, T, z; guess::Real = NaN)
    (isfinite(guess) && guess > 0) || return NaN
    side = upper_side(Clapeyron.primalval(model), T, Float64(guess), z)
    return side === nothing ? measured_pressure(model, T, guess, z, false) :
           upper_dew_estimate(model, T, z, side)
end
measured_bubble_temperature(model, p, z; guess::Real = NaN) =
    measured_temperature(model, p, guess, z, true)
# Next to the largest temperature or pressure of the dew curve the upper dew pressure changes little, or too much, with
# the temperature, so the distance in ln p gives the one in ln T with the usual slope of a saturation line.
function measured_dew_temperature(model, p, z; guess::Real = NaN)
    (isfinite(guess) && guess > 0) || return NaN
    side = upper_side(Clapeyron.primalval(model), Float64(guess), Float64(p), z)
    side === nothing && return measured_temperature(model, p, guess, z, false)
    return guess * (p / upper_dew_estimate(model, guess, z, side))^(1 / LNP_SLOPE)
end

# The bubble and dew points of a fit that the solver does not find get the estimate of the measured
# state (`measured_pressure`), marked in `estimated`. A point outside the phase envelope of the model
# has no root, from any start (a binary at beta = gamma = 1, or at parameters far from the data); its
# estimate is finite and moves toward the measurement as the model does, so the loss of the point
# changes smoothly with the parameters instead of being the constant `penalty`.
function estimate_missing!(out, estimated, m::ClapeyronModel, property, args, guess)
    spec = property_spec(MIXTURE, property)
    spec.f isa TieLineComposition && return estimate_tie_lines!(out, estimated, m, args)
    (is_saturation(spec.f) && vle_mode(m) === :solve) || return out
    f = measured_form(spec.f)
    nc = length(m.components)
    @inbounds for i in eachindex(out)
        isfinite(out[i]) && continue
        g = Float64(guess[i])
        isfinite(g) || continue
        value = try
            mixture_point(f, m.model, false, :unknown, map(c -> c[i], args), nc, g)
        catch err
            numerical_failure(err) ? NaN : rethrow()
        end
        isfinite(value) || continue
        out[i] = value
        estimated[i] = true
    end
    return out
end

measured_form(f) =
    f === bubble_pressure ? measured_bubble_pressure :
    f === dew_pressure ? measured_dew_pressure :
    f === bubble_temperature ? measured_bubble_temperature : measured_dew_temperature

# The property of the mixture minus the mole-fraction-weighted ones of its pure components at the
# same pressure, temperature and phase: the excess enthalpy, volume and heat capacity (those of an
# ideal mixture are zero).
excess_enthalpy(model, p, T, z; phase = :unknown) =
    mixing_property(model, p, T, z, Clapeyron.enthalpy; phase)
excess_volume(model, p, T, z; phase = :unknown) =
    mixing_property(model, p, T, z, Clapeyron.volume; phase)

excess_heat_capacity(model, p, T, z; phase = :unknown) =
    mixing_property(model, p, T, z, Clapeyron.isobaric_heat_capacity; phase)

# `Clapeyron.mixing` (methods/pT.jl:1123, 0.6.31) with the type of the result left to the
# arithmetic: Clapeyron asserts the type of the conditions, which a model with dual numbers in
# its parameters does not give.
function mixing_property(model, p, T, z, property; phase = :unknown)
    pure = Clapeyron.split_pure_model(model)
    value = property(model, p, T, z; phase)
    for i in eachindex(z)
        value -= z[i] * property(pure[i], p, T; phase)
    end
    return value
end

# The property whose excess a function of the registry is, or `nothing`.
excess_part(f) = nothing
excess_part(::typeof(excess_enthalpy)) = Clapeyron.enthalpy
excess_part(::typeof(excess_volume)) = Clapeyron.volume
excess_part(::typeof(excess_heat_capacity)) = Clapeyron.isobaric_heat_capacity

# `mixing_property` for the points of a group. An experiment measures many compositions at one pressure and temperature, where the
# pure components have the same values, so these are calculated once, and the model is split once.
function excess_loop!(out, property::F, model, phase::Symbol, args::Tuple, n::Int) where {F}
    pure = try
        Clapeyron.split_pure_model(model)
    catch err
        numerical_failure(err) || rethrow()
        return fill!(out, convert(eltype(out), NaN))
    end
    return excess_loop!(out, property, model, pure, phase, args, n)
end

function excess_loop!(
    out::AbstractVector{T},
    property::F,
    model,
    pure,
    phase::Symbol,
    args::Tuple,
    n::Int,
) where {T,F}
    nan = convert(T, NaN)
    known = Dict{Tuple{Float64,Float64},Vector{T}}()
    @inbounds for i in eachindex(out)
        p, temperature = args[1][i], args[2][i]
        z = [args[2+j][i] for j = 1:n]
        phase === :stable && replace!(x -> iszero(x) ? TRACE_FRACTION : x, z)
        out[i] = try
            value = property(model, p, temperature, z; phase)
            parts = get!(known, (p, temperature)) do
                T[property(pure[k], p, temperature; phase) for k = 1:n]
            end
            for k = 1:n
                value -= z[k] * parts[k]
            end
            value
        catch err
            numerical_failure(err) ? nan : rethrow()
        end
    end
    return out
end

# The critical point `(T, p, V)` of the mixture `z`, by Clapeyron. The derivatives in the parameters of a fit come from
# one step of Newton in the two conditions of the point (Heidemann and Khalil, AIChE J. 26 (1980) 769).
function mixture_critical_point(model, z)
    failed = (NaN, NaN, NaN)
    present = findall(>(0), z)
    primal = Clapeyron.Solvers.primalval(model)
    found = try
        Clapeyron.crit_mix(primal, z)
    catch err
        numerical_failure(err) || rethrow()
        failed
    end
    all(isfinite, found) && found[2] > 0 || return failed
    primal === model && return found
    # a pure fluid
    length(present) > 1 ||
        return Clapeyron.crit_pure(Clapeyron.split_pure_model(model)[only(present)])
    T, _, V = Float64.(found)
    reduced, _ = Clapeyron.index_reduction(model, z)
    plain, _ = Clapeyron.index_reduction(primal, z)
    x = z[present] ./ sum(z)
    conditions(m, y) =
        collect(Clapeyron.scaled_mixture_critical_constraint(m, y[1], y[2], x))
    J = ForwardDiff.jacobian(y -> conditions(plain, y), [V, T])
    step = J \ conditions(reduced, [V, T])
    V, T = V - step[1], T - step[2]
    return T, Clapeyron.pressure(reduced, V, T, x), V
end
mixture_critical_temperature(model, z) = mixture_critical_point(model, z)[1]
mixture_critical_pressure(model, z) = mixture_critical_point(model, z)[2]
mixture_critical_volume(model, z) = mixture_critical_point(model, z)[3]

mixture_molar_mass(model, z) = Clapeyron.molecular_weight(model, z)
mixture_molar_mass(model::Clapeyron.aspenNRTLModel, z) =
    sum(Clapeyron.molecular_weight(pure) * n for (pure, n) in zip(model.puremodel.pure, z))

function register_mixture_properties!()
    primitives = (
        ("Molar volume", mixture_volume, "m3/mol"),
        ("Mass density", mixture_mass_density, "kg/m3"),
        ("Amount density", mixture_molar_density, "mol/m3"),
        ("Compressibility factor", Clapeyron.compressibility_factor, "1"),
        ("Isothermal compressibility", Clapeyron.isothermal_compressibility, "1/Pa"),
        ("Isobaric coefficient of expansion", Clapeyron.isobaric_expansivity, "1/K"),
        ("Speed of sound", Clapeyron.speed_of_sound, "m/s"),
        (
            "Molar heat capacity at constant pressure",
            Clapeyron.isobaric_heat_capacity,
            "J/(mol K)",
        ),
        (
            "Molar heat capacity at constant volume",
            Clapeyron.isochoric_heat_capacity,
            "J/(mol K)",
        ),
        ("Joule-Thomson coefficient", Clapeyron.joule_thomson_coefficient, "K/Pa"),
        ("Molar enthalpy", Clapeyron.enthalpy, "J/mol"),
        ("Molar entropy", Clapeyron.entropy, "J/(mol K)"),
        ("Excess molar enthalpy (molar enthalpy of mixing)", excess_enthalpy, "J/mol"),
        ("Excess molar volume", excess_volume, "m3/mol"),
        ("Excess molar heat capacity", excess_heat_capacity, "J/(mol K)"),
    )
    for (name, f, unit) in primitives
        register_property!(MIXTURE, name, f; args = MIXTURE_ARGS, phased = true, unit)
    end
    register_activities!()
    register_condensed!()
    register_henry!()
    for (name, f, args, unit) in (
        ("Bubble pressure", bubble_pressure, (:temperature, :composition), "Pa"),
        ("Dew pressure", dew_pressure, (:temperature, :composition), "Pa"),
        ("Bubble temperature", bubble_temperature, (:pressure, :composition), "K"),
        ("Dew temperature", dew_temperature, (:pressure, :composition), "K"),
        ("Critical temperature", mixture_critical_temperature, (:composition,), "K"),
        ("Critical pressure", mixture_critical_pressure, (:composition,), "Pa"),
        ("Critical molar volume", mixture_critical_volume, (:composition,), "m3/mol"),
    )
        register_property!(MIXTURE, name, f; args, phased = false, unit)
    end
    register_property!(
        MIXTURE,
        "Molar mass",
        mixture_molar_mass;
        args = (:composition,),
        phased = false,
        unit = "kg/mol",
    )
    cp = "Molar heat capacity at constant pressure"
    cv = "Molar heat capacity at constant volume"
    for (name, dependencies, combine, unit) in (
        ("Specific volume", ("Mass density",), inv, "m3/kg"),
        ("Specific heat capacity at constant pressure", (cp, "Molar mass"), /, "J/(kg K)"),
        ("Specific heat capacity at constant volume", (cv, "Molar mass"), /, "J/(kg K)"),
        ("Heat capacity ratio cp/cv", (cp, cv), /, "1"),
        (
            "Adiabatic compressibility",
            ("Mass density", "Speed of sound"),
            (rho, w) -> 1 / (rho * w^2),
            "1/Pa",
        ),
    )
        register_derived!(MIXTURE, name, dependencies, combine; args = MIXTURE_ARGS, unit)
    end
    return nothing
end

# ---- the parameters of the pairs -----------------------------------------------------------
# Where a kind of pair parameter goes in the model. `k` and `l` use the `set_k!` and `set_l!` of
# Clapeyron when the equation has them (the cubics with a van der Waals one-fluid rule, PC-SAFT
# and its variants); otherwise they are a factor `1 - k` on the cross term of the combining rule
# of the equation (the energy for `k`, the size for `l`), the value that `recombine!` gives to a
# cross term that is missing. Any other kind is the name of a pair parameter of the equation (or
# of a submodel, such as the activity model of a mixing rule), set to its value.
const COMBINING_FIELDS = Dict(:k => (:epsilon, :T_tilde, :a), :l => (:sigma, :b))

pair_getter(alias::Symbol) = alias === :k ? Clapeyron.get_k : Clapeyron.get_l
pair_setter(alias::Symbol) = alias === :k ? Clapeyron.set_k! : Clapeyron.set_l!

function has_upstream(model, alias::Symbol)
    K = pair_getter(alias)(model)
    K isa AbstractMatrix || return false
    try
        pair_setter(alias)(deepcopy(model), Matrix{Float64}(K))
        return true
    catch err
        err isa Union{ArgumentError,MethodError} && return false
        # a name that Clapeyron 0.6.32 misses in the association terms of a pair
        err isa UndefVarError && throw(
            ArgumentError(
                "Clapeyron $(pkgversion(Clapeyron)) cannot change the parameters of $(nameof(typeof(model))) for a mixture of associating components ($(sprint(showerror, err; context = :limit => true))); take another equation, such as `PCSAFT`",
            ),
        )
        rethrow()
    end
end

# The `set_k!` of Clapeyron 0.6.32 looks for the `k` of this rule in the wrong place. The rule multiplies the cross
# energy by `1 - k`, which is what the combining rule of the energy does here.
has_upstream(::Clapeyron.SanchezLacombe{Clapeyron.SLKRule}, ::Symbol) = false

function getpath(model, path)
    x = model
    for name in path
        x = getproperty(x, name)
    end
    return x
end

# The path of the pair parameter `name` in the model: in its parameters, or in those of a
# submodel (one or two levels down, and one more through the cubic part of the CPA).
function find_pair_param(model, name::Symbol)
    found = Vector{Symbol}[]
    function look(x, path, depth)
        if hasproperty(x, :params)
            ps = x.params
            if hasproperty(ps, name) &&
               getproperty(ps, name) isa Clapeyron.PairParam &&
               !hasproperty(x, :groups)     # a pair of groups is not a pair of components
                push!(found, [path..., :params, name])
            end
        end
        depth == 0 && return nothing
        x isa Clapeyron.EoSModel || return nothing
        for sub in propertynames(x)
            # the pure model of an activity model has no mixture in it
            sub in (:params, :components, :references, :icomponents, :puremodel) && continue
            y = getproperty(x, sub)
            y isa Clapeyron.EoSModel && look(y, [path..., sub], depth - 1)
        end
        return nothing
    end
    look(model, Symbol[], hasproperty(model, :cubicmodel) ? 3 : 2)
    # `a` and `b` are both parameters of NRTL and cross terms that a cubic computes: the name is the
    # one of the activity model, and the cross terms of the cubic are fitted as `k` and `l`.
    of_activity = filter(path -> :activity in path, found)
    isempty(of_activity) || (found = of_activity)
    isempty(found) && throw(
        ArgumentError(
            "the equation $(nameof(typeof(model))) has no pair parameter $(repr(name)); a pair parameter is `k`, `l` or one of its own (`epsilon`, the `a` of an activity model, ...)",
        ),
    )
    length(found) == 1 || throw(
        ArgumentError(
            "the pair parameter $(repr(name)) is in several places of the model: $(join(join.(found, "."), ", "))",
        ),
    )
    return found[1]
end

function combining_path(model, alias::Symbol)
    params = hasproperty(model, :params) ? model.params : nothing
    for field in COMBINING_FIELDS[alias]
        params !== nothing &&
            hasproperty(params, field) &&
            getproperty(params, field) isa Clapeyron.PairParam &&
            return [:params, field]
    end
    throw(
        ArgumentError(
            "the equation $(nameof(typeof(model))) has no `set_$(alias)!` and no $(join(COMBINING_FIELDS[alias], " or ")) to put `$alias` on; name the pair parameter of the equation instead",
        ),
    )
end

# How the parameter `name` (kind `alias`, components `i` and `j`) is set in `model`; `names` are
# all the names of the fit, to see whether both orders of an asymmetric parameter are fitted.
# The kinds of pair parameters of a multifluid model (GERG-2008, EOS-CG-2021, ...): the four
# parameters of the reducing functions of `AsymmetricMixing` and the factor `F` of the departure
# function of the pair.
const MULTIFLUID_KINDS = (:beta_T, :gamma_T, :beta_v, :gamma_v, :F)

is_multifluid(model) = model isa Clapeyron.MultiFluid
has_asymmetric_mixing(model) =
    is_multifluid(model) && model.mixing isa Clapeyron.AsymmetricMixing
has_empiric_departure(model) =
    is_multifluid(model) && model.departure isa Clapeyron.EmpiricDeparture

# The pair parameters of a multifluid model. Clapeyron keeps `beta_ij` at `(i, j)` and
# `1 / beta_ij` at `(j, i)`, and its reducing functions read only one of the two (the entry below
# the diagonal), so both are written (rule `:reciprocal`); `gamma` is symmetric. The `F` that the
# residual Helmholtz energy uses is the one inside the departure function of the pair (rule
# `:departure`), which a pair without a departure function does not have.
function multifluid_setting(model, name::Symbol, alias::Symbol, i::Int, j::Int)
    if alias in (:beta_T, :beta_v, :gamma_T, :gamma_v)
        has_asymmetric_mixing(model) || throw(
            ArgumentError(
                "the mixing rule $(nameof(typeof(model.mixing))) of the multifluid model has no $(repr(alias)); it is a parameter of `AsymmetricMixing` (GERG-2008, EOS-CG-2021)",
            ),
        )
        rule = startswith(String(alias), "beta") ? :reciprocal : :value
        return PairParameter(name, alias, i, j, rule, [:mixing, :params, alias], true)
    end
    has_empiric_departure(model) && departure_entries(model, i, j) != () || throw(
        ArgumentError(
            "the pair ($i, $j) of the multifluid model has no departure function, so `F` does nothing; fit the parameters of its reducing functions (`beta_T`, `gamma_T`, `beta_v`, `gamma_v`)",
        ),
    )
    return PairParameter(
        name,
        alias,
        i,
        j,
        :departure,
        [:departure, :params, :parameters],
        true,
    )
end

# The stored entries of the departure function of the pair `(i, j)` (one, or one per order), as
# positions in the nonzeros of the sparse matrix of departure functions.
function departure_entries(model, i::Int, j::Int)
    S = model.departure.params.parameters.values
    rows = Clapeyron.SparseArrays.rowvals(S)
    found = Int[]
    for (a, b) in ((i, j), (j, i)), k in Clapeyron.SparseArrays.nzrange(S, b)
        rows[k] == a && push!(found, k)
    end
    return Tuple(found)
end

# The association between the sites of two components, when the model has values for it.
const ASSOCIATION_KINDS = (:epsilon_assoc, :bondvol)

function association_setting(model, name::Symbol, alias::Symbol, i::Int, j::Int)
    p =
        hasproperty(model, :params) && hasproperty(model.params, alias) ?
        getproperty(model.params, alias) : nothing
    p isa Clapeyron.AssocParam && !isempty(association_entries(p, i, j)) || throw(
        ArgumentError(
            "the sites of the components $i and $j have no $(repr(alias)) in $(nameof(typeof(model))); a combining rule of `assoc_options` gives it",
        ),
    )
    return PairParameter(name, alias, i, j, :association, [:params, alias], true)
end

function pair_setting(model, name::Symbol, alias::Symbol, i::Int, j::Int, names)
    n = length(model)
    alias in ASSOCIATION_KINDS && return association_setting(model, name, alias, i, j)
    is_multifluid(model) &&
        alias in MULTIFLUID_KINDS &&
        return multifluid_setting(model, name, alias, i, j)
    is_multifluid(model) &&
        alias in (:k, :l) &&
        throw(
            ArgumentError(
                "a multifluid model ($(nameof(typeof(model.mixing))) mixing) has no `$alias`; its pair parameters are `beta_T`, `gamma_T`, `beta_v`, `gamma_v` and the `F` of a departure function (`pairs = (:beta_T, :gamma_T)` in `default_parameters`)",
            ),
        )
    if alias in (:k, :l)
        model isa Clapeyron.ActivityModel && throw(
            ArgumentError(
                "an activity model ($(nameof(typeof(model)))) has no `$alias`; its pair parameters are in `parameter_catalogue(model)`",
            ),
        )
        setting =
            has_upstream(model, alias) ?
            PairParameter(name, alias, i, j, :upstream, Symbol[], true) :
            PairParameter(name, alias, i, j, :combining, combining_path(model, alias), true)
        pair_acts(model, setting) || throw(
            ArgumentError(
                "`$alias` does nothing in $(nameof(typeof(model))) with the mixing rule $(nameof(typeof(mixing_of(model)))), which does not use that cross term; `parameter_catalogue(model)` has the parameters that it uses",
            ),
        )
        return setting
    end
    activity = activity_of(model)
    if alias === :A && activity isa Union{Clapeyron.MargulesModel,Clapeyron.VanLaarModel}
        n == 2 || throw(ArgumentError("$(nameof(typeof(activity))) is for two components"))
        own = activity === model ? Symbol[] : [part_path(model, :mixing)..., :activity]
        return PairParameter(name, alias, i, j, :entry, [own..., :params, name], false)
    end
    path = find_pair_param(model, alias)
    values = getpath(model, path).values
    symmetric =
        !(ThermophysicalDB.pair_name(alias, j, i, n) in names) &&
        values[i, j] == values[j, i]
    return PairParameter(name, alias, i, j, :value, path, symmetric)
end

function mixture_problem(
    data::FitData,
    model::ClapeyronModel,
    parameters;
    fixed = (),
    loss = HuberLoss(),
    deviation = PropertyDeviations(),
    penalty::Real = 1.0e3,
)
    parameters isa NamedTuple || throw(
        ArgumentError(
            "the parameters of a mixture are a `NamedTuple` of parameters of its pairs or components (`(k12 = (0.0, -0.3, 0.3),)`), got $(typeof(parameters))",
        ),
    )
    isempty(parameters) && throw(ArgumentError("there are no parameters to fit"))
    n = length(model.components)
    given = collect(keys(parameters))
    settings = PairParameter[]
    specs = Tuple{Float64,Float64,Float64}[]
    # the parameters of the components, after those of the pairs
    places = Pair{Symbol,OwnParameter}[]
    for name in given
        place = component_place(model.model, name)
        place === nothing || push!(places, name => place)
    end
    names = [filter(n -> !any(p -> first(p) === n, places), given); first.(places)]
    for name in names[1:(length(names)-length(places))]
        parsed = ThermophysicalDB.parse_pair_name(name, n)
        parsed === nothing && throw(
            ArgumentError(
                "a fit of a mixture changes the parameters of the pairs of components (`k12`, `l12`, `epsilon12`, ... with the positions of the components in the model, see `pair_parameter`) and of each component (`segment_1`, `acentricfactor_2`, ..., see `parameter_catalogue`), got $(repr(name))",
            ),
        )
        alias, i, j = parsed
        push!(settings, pair_setting(model.model, name, alias, i, j, names))
        push!(specs, bounds_of(name, parameters[name]))
    end
    for (name, _) in places
        push!(specs, bounds_of(name, parameters[name]))
    end
    space = ParameterSpace([p => s for (p, s) in zip(names, specs)]; fixed)
    recipe = ClapeyronRecipe(
        model,
        nothing,
        Tuple(names),
        places,
        settings,
        isempty(places) ? Tuple{PairParameter,Float64}[] : kept_pairs(model.model),
    )
    return FitProblem(data, recipe, space; loss, deviation, penalty)
end

# The `k` and `l` of the pairs of a model, for a fit of the parameters of its components.
function kept_pairs(model)
    kept = Tuple{PairParameter,Float64}[]
    n = length(model)
    (is_multifluid(model) || model isa Clapeyron.ActivityModel) && return kept
    for alias in (:l, :k), i = 1:n, j = (i+1):n
        setting = try
            pair_setting(model, ThermophysicalDB.pair_name(alias, i, j, n), alias, i, j, ())
        catch err
            err isa ArgumentError || rethrow()
            continue        # the equation does not use this one
        end
        push!(kept, (setting, pair_value(model, setting)))
    end
    return kept
end

# The order in which the kinds are set: the sizes (`l`) first, since the combining rule of the
# energy of some equations (SAFT-VR Mie) uses the cross size.
# The association comes last: Clapeyron calculates it again when it recombines the others.
kind_order(alias::Symbol) =
    alias === :l ? 1 : alias === :k ? 2 : alias in ASSOCIATION_KINDS ? 4 : 3

# The model of the parameters `θ` (in the order of the recipe): a copy of the template, with the
# element type of the parameters, and the pairs set in it.
function mixture_model(r::ClapeyronRecipe, θ::AbstractVector)
    template = r.template
    if eltype(θ) <: ForwardDiff.Dual && is_multifluid(template.model)
        # the mixing rule and the departure of a multifluid model with parameters of the type
        # of the fit (`multifluid_duals.jl`); the template stays as it is
        model = dual_multifluid(eltype(θ), template.model)
        model === nothing && throw(
            ArgumentError(
                "the mixing rule $(nameof(typeof(template.model.mixing))) and the departure $(nameof(typeof(template.model.departure))) of this multifluid model have no parameters that can carry dual numbers: use a solver without derivatives",
            ),
        )
        return with_pairs(r, template, model, θ)
    end
    if eltype(θ) <: ForwardDiff.Dual
        # a copy with parameters of the type of the fit: promoted by Clapeyron, or in the twins
        # of the extension (`twins.jl`) for the parts that Clapeyron fixes to `Float64`
        has_twin(template.model) || throw(
            ArgumentError(
                "the parameters of $(nameof(typeof(template.model))) have a fixed `Float64` type in Clapeyron and the extension has no twin of it, so a fit of its pairs has no derivatives: use a solver without derivatives (the default chain of `fit_parameters` picks them, or `NLopt.LN_BOBYQA()`)",
            ),
        )
        return with_pairs(r, template, dual_twin(eltype(θ), template.model), θ)
    end
    # the parameters are usually `Float64`, the element type of the model
    copy_ = deepcopy(template.model)
    model = eltype(θ) === Float64 ? copy_ : Clapeyron.promote_model(eltype(θ), copy_)
    return with_pairs(r, template, model, θ)
end

# The pairs of the recipe set in `model` (a copy of the template), as a model of the package.
function with_pairs(r::ClapeyronRecipe, template::ClapeyronModel, model, θ::AbstractVector)
    if !isempty(r.own)
        for (k, (_, own)) in enumerate(r.own)
            set_own!(model, own, θ[length(r.pairs)+k])
        end
        recombine_model!(model)
        set_all_pairs!(model, first.(r.kept), convert(Vector{eltype(θ)}, last.(r.kept)))
    end
    set_all_pairs!(model, r.pairs, θ)
    # a fresh model has no solved states yet
    return ClapeyronModel(
        model,
        template.constructor,
        template.components,
        merge(template.options, (; states = States(), r.starts)),
    )
end

function set_all_pairs!(model, pairs, θ)
    order = sortperm(pairs; by = p -> kind_order(p.alias), alg = Base.Sort.MergeSort)
    k = 1
    while k <= length(order)
        first_pair = pairs[order[k]]
        stop = k
        while stop < length(order) && same_target(pairs[order[stop+1]], first_pair)
            stop += 1
        end
        set_pairs!(model, pairs, order[k:stop], θ)
        k = stop + 1
    end
    return model
end

same_target(a::PairParameter, b::PairParameter) =
    a.alias === b.alias && a.rule === b.rule && a.path == b.path

function set_pairs!(model, pairs, which, θ)
    p = pairs[which[1]]
    T = eltype(θ)
    if p.rule === :upstream
        K = Matrix{T}(pair_getter(p.alias)(model))
        for w in which
            q = pairs[w]
            K[q.i, q.j] = θ[w]
            K[q.j, q.i] = θ[w]
        end
        pair_setter(p.alias)(model, K)
        # (Clapeyron calculates the cross terms again, those of the association too)
        finite_association!(model)
    elseif p.rule === :combining
        P = getpath(model, p.path)
        for w in which
            q = pairs[w]
            P.ismissingvalues[q.i, q.j] = true
            P.ismissingvalues[q.j, q.i] = true
        end
        recombine_model!(model)
        for w in which
            q = pairs[w]
            factor = 1 - θ[w]
            P.values[q.i, q.j] *= factor
            P.values[q.j, q.i] *= factor
            P.ismissingvalues[q.i, q.j] = false
            P.ismissingvalues[q.j, q.i] = false
        end
    elseif p.rule === :reciprocal
        P = getpath(model, p.path)
        for w in which
            q = pairs[w]
            P.values[q.i, q.j] = θ[w]
            P.values[q.j, q.i] = inv(θ[w])
            P.ismissingvalues[q.i, q.j] = false
            P.ismissingvalues[q.j, q.i] = false
        end
    elseif p.rule === :entry
        getpath(model, p.path).values[1] = θ[only(which)]
    elseif p.rule === :association
        P = getpath(model, p.path)
        for w in which
            q = pairs[w]
            Clapeyron.raw_values(P)[association_entries(P, q.i, q.j)] .= θ[w]
        end
    elseif p.rule === :departure && model.departure isa GenericEmpiricDeparture
        # the factors of a model of dual numbers are apart from the departure functions
        for w in which
            q = pairs[w]
            for k in departure_entries(model, q.i, q.j)
                model.departure.F[k] = θ[w]
            end
        end
    elseif p.rule === :departure
        values = Clapeyron.SparseArrays.nonzeros(getpath(model, p.path).values)
        for w in which
            q = pairs[w]
            for k in departure_entries(model, q.i, q.j)
                old = values[k]
                values[k] = typeof(old)(old.polexpgauss, θ[w])
            end
        end
    else
        P = getpath(model, p.path)
        for w in which
            q = pairs[w]
            P.values[q.i, q.j] = θ[w]
            P.ismissingvalues[q.i, q.j] = false
            if q.symmetric
                P.values[q.j, q.i] = θ[w]
                P.ismissingvalues[q.j, q.i] = false
            end
        end
    end
    return model
end

# The value of a pair parameter in a model, as the fit counts it: the `k` or `l` that the cross
# term has against the combining rule, or the value of the parameter.
function pair_value(model, setting::PairParameter)
    i, j = setting.i, setting.j
    setting.rule === :upstream && return Float64(pair_getter(setting.alias)(model)[i, j])
    if setting.rule === :departure
        values = Clapeyron.SparseArrays.nonzeros(getpath(model, setting.path).values)
        return Float64(values[first(departure_entries(model, i, j))].F)
    end
    P = getpath(model, setting.path)
    setting.rule === :entry && return Float64(P.values[1])
    setting.rule === :association &&
        return Float64(Clapeyron.raw_values(P)[first(association_entries(P, i, j))])
    setting.rule in (:value, :reciprocal) && return Float64(P.values[i, j])
    copy_ = deepcopy(model)
    Q = getpath(copy_, setting.path)
    Q.ismissingvalues[i, j] = Q.ismissingvalues[j, i] = true
    recombine_model!(copy_)
    return 1 - Float64(P.values[i, j] / Q.values[i, j])
end

# The kinds that `default_parameters` gives without `pairs`: the four parameters of the reducing
# functions of a multifluid model, the parameters of the activity model when there is one, the `k`
# of any other.
function default_pair_kinds(model)
    has_asymmetric_mixing(model) && return (:beta_T, :gamma_T, :beta_v, :gamma_v)
    activity = activity_of(model)
    activity === nothing || return activity_parameters_or_throw(activity).fitted
    mixing_of(model) isa Clapeyron.PPR78RuleModel && throw(
        ArgumentError(
            predictive_message(model, "PPR78Rule takes the `k` of each pair from groups"),
        ),
    )
    return (:k,)
end

# The pairs (i, j) that a kind has: both orders for the parameters of an activity model, which are
# not symmetric.
function pairs_of_kind(activity, kind::Symbol, n::Int)
    both =
        activity !== nothing &&
        !(activity isa Clapeyron.FloryHugginsModel) &&
        !(kind in (:k, :l)) &&
        !(kind in ASSOCIATION_KINDS)
    return [(i, j) for i = 1:n for j = 1:n if i < j || (both && i != j)]
end

# The parameters that an activity model holds (the non-randomness `c` of NRTL) are fitted in the pairs where
# the package gave their start, because the model had none: one value for both orders of the pair.
function open_others(m::ClapeyronModel, activity)
    entries = Pair{Symbol,Any}[]
    origins = get(m.options, :pair_origins, Dict{Symbol,Symbol}())
    (activity === nothing || isempty(origins)) && return entries
    p = activity_parameters(activity)
    p === nothing && return entries
    n = length(m.components)
    for kind in p.others, i = 1:n, j = (i+1):n
        haskey(p.start, kind) || continue
        name = ThermophysicalDB.pair_name(kind, i, j, n)
        get(origins, name, :none) === :package || continue
        setting = pair_setting(m.model, name, kind, i, j, [name])
        push!(
            entries,
            name => activity_spec(activity, p, kind, pair_value(m.model, setting)),
        )
    end
    return entries
end

# The parameters of the pairs that a plan may free: `k`, `l`, the cross association and all those of the activity
# model, one value for both orders of the pair for those that the model holds by default.
function ThermophysicalDB.pair_candidates(m::ClapeyronModel)
    (is_mixture(m) && !is_multifluid(m.model)) || return Symbol[]
    m.model isa Clapeyron.SecondVirialModel && return Symbol[]
    activity = activity_of(m.model)
    known = activity === nothing ? nothing : activity_parameters(activity)
    activity !== nothing && known === nothing && return Symbol[]
    others = known === nothing ? () : known.others
    kinds = Symbol[default_pair_kinds(m.model)..., others..., :k, :l, ASSOCIATION_KINDS...]
    n = length(m.components)
    return [
        ThermophysicalDB.pair_name(kind, i, j, n) for kind in unique!(kinds) for
        (i, j) in pairs_of_kind(activity, kind, n) if i < j || !(kind in others)
    ]
end

function mixture_default_parameters(m::ClapeyronModel; pairs = nothing)
    pairs === nothing &&
        m.model isa Clapeyron.SecondVirialModel &&
        return virial_mixture_defaults(m)
    kinds =
        pairs === nothing ? default_pair_kinds(m.model) :
        pairs isa Symbol ? (pairs,) : Tuple(Symbol.(pairs))
    isempty(kinds) && throw(ArgumentError("pairs names at least one kind (:k, :l, ...)"))
    n = length(m.components)
    names = Symbol[]
    entries = Pair{Symbol,Any}[]
    activity = activity_of(m.model)
    for kind in kinds, (i, j) in pairs_of_kind(activity, kind, n)
        push!(names, ThermophysicalDB.pair_name(kind, i, j, n))
    end
    for kind in kinds, (i, j) in pairs_of_kind(activity, kind, n)
        name = ThermophysicalDB.pair_name(kind, i, j, n)
        setting = pair_setting(m.model, name, kind, i, j, names)
        x0 = pair_value(m.model, setting)
        isfinite(x0) || (x0 = 0.0)
        spec = if kind in (:k, :l)
            (clamp(x0, -0.9, 0.9), -0.9, 0.9)
        elseif setting.rule === :association
            own_spec(m.model, kind, x0)
        elseif setting.rule in (:reciprocal, :departure) || kind in (:gamma_T, :gamma_v)
            # beta and gamma are factors near one (GERG-2008 has them from about 0.7 to 1.6) and
            # F weights a departure function fitted with F = 1 or a value of the same order
            lower, upper = setting.rule === :departure ? (-4.0, 4.0) : (0.25, 4.0)
            (clamp(x0, lower, upper), lower, upper)
        elseif activity !== nothing
            p = activity_parameters_or_throw(activity)
            haskey(p.width, kind) ? activity_spec(activity, p, kind, x0) :
            either_side(x0, SPREAD, 0.0)
        else
            either_side(x0, SPREAD, 0.0)
        end
        push!(entries, name => spec)
    end
    pairs === nothing && append!(entries, open_others(m, activity))
    return (; parameters = NamedTuple(entries), fixed = ())
end

# ---- the fit of pair parameters in two stages ------------------------------------------------
# The same problem with the bubble and dew points from the fugacities at the measured state. A
# point without a value there is one whose phase does not exist at the measured state, a failure of
# the model and not of a solver, so it counts as at least `penalty` percent: with the low penalty
# that a solved fit needs, a search would rather lose most points than fit them.
function measured_problem(problem::FitProblem; penalty::Real = 100.0)
    r = problem.build
    recipe = ClapeyronRecipe(
        ThermophysicalDB.with_vle(r.template, :measured),
        r.estimation,
        r.names,
        r.own,
        r.pairs,
        r.kept,
    )
    return FitProblem(
        problem.data,
        recipe,
        problem.space,
        problem.loss,
        problem.deviation,
        max(problem.penalty, Float64(penalty)),
        problem.balance,
        problem.lagrangian,
    )
end

# The same problem with the bounds of the free parameters narrowed to `fraction` of their width
# around `θ` (the free values), which makes a solver without derivatives start with small steps.
function narrowed_problem(problem::FitProblem, θ::AbstractVector, fraction::Real)
    s = problem.space
    names = ThermophysicalDB.parameter_names(s)
    entries = Pair{Symbol,Tuple{Float64,Float64,Float64}}[]
    fixed = Symbol[]
    for (k, name) in enumerate(names)
        lo, hi = s.lower[k], s.upper[k]
        if s.fixed[k]
            push!(fixed, name)
            push!(entries, name => (s.initial[k], lo, hi))
        else
            v = Float64(θ[s.free_index[k]])
            δ = fraction * (hi - lo)
            push!(entries, name => (v, max(lo, v - δ), min(hi, v + δ)))
        end
    end
    space = ParameterSpace(entries; fixed)
    return FitProblem(
        problem.data,
        problem.build,
        space,
        problem.loss,
        problem.deviation,
        problem.penalty,
        problem.balance,
        problem.lagrangian,
    )
end

# The problem where the default solver looks for its start.
ThermophysicalDB.search_problem(
    problem::FitProblem{<:ClapeyronRecipe};
    penalty::Real = 100.0,
) =
    isempty(problem.build.pairs) ||
    length(ThermophysicalDB.free_initial(problem.space)) >
    length(ThermophysicalDB.HALTON_PRIMES) ? nothing : measured_problem(problem; penalty)

# The problem with the balance of the groups of a result of the same data.
balanced_as(problem::FitProblem, result::FitResult) =
    isempty(result.problem.balance) ? problem :
    ThermophysicalDB.with_balance(problem, result.problem.balance)

function ThermophysicalDB.fit_pairs(
    problem::FitProblem{<:ClapeyronRecipe};
    optimizer = :robust,
    grid::Integer = 7,
    maxiters::Integer = 200,
    polish::Integer = 30,
    search_penalty::Real = 100.0,
    kwargs...,
)
    isempty(problem.build.pairs) && throw(
        ArgumentError(
            "fit_pairs fits the pair parameters of a mixture; this problem has none",
        ),
    )
    grid >= 1 || throw(ArgumentError("grid is at least 1, got $grid"))
    # the default solver has the two stages of this function inside it
    if optimizer === :robust || optimizer === nothing
        return ThermophysicalDB.fit_parameters(
            problem;
            optimizer,
            grid,
            search_penalty,
            maxiters,
            kwargs...,
        )
    end
    isempty(problem.lagrangian) || throw(
        ArgumentError(
            "a fit with constraints (`fixed` or `conditions` of `fit_plan`) uses the default solver",
        ),
    )
    quick = measured_problem(problem; penalty = search_penalty)
    s = problem.space
    candidates = ThermophysicalDB.start_candidates(
        ThermophysicalDB.free_lower(s),
        ThermophysicalDB.free_upper(s),
        ThermophysicalDB.free_initial(s),
        Int(grid),
    )
    losses = [Float64(ThermophysicalDB.objective(quick, θ)) for θ in candidates]
    best = candidates[argmin(map(l -> isfinite(l) ? l : Inf, losses))]
    searched = ThermophysicalDB.fit_parameters(
        quick;
        optimizer,
        initial = best,
        maxiters,
        kwargs...,
    )
    # The search may end where the measured state is a poor stand-in for the solved points (the
    # dew points close to the critical point of the mixture, or a group of densities that a few
    # bubble points cannot balance). The polish starts from the search or from the start of the
    # problem, whichever has the lower loss with the points solved.
    θ0 = ThermophysicalDB.free_initial(s)
    # the balance of the groups (`balance = :auto`) that the search ended with stays in the problem
    problem = balanced_as(problem, searched)
    solved(θ) = (l = Float64(ThermophysicalDB.objective(problem, θ)); isfinite(l) ? l : Inf)
    start = solved(θ0) < solved(searched.θ) ? θ0 : searched.θ
    polish > 0 || return FitResult(
        problem,
        start,
        searched.retcode,
        searched.solution;
        history = searched.history,
    )
    final = ThermophysicalDB.fit_parameters(
        narrowed_problem(problem, start, 0.02);
        optimizer,
        maxiters = polish,
        kwargs...,
    )
    return FitResult(
        balanced_as(problem, final),
        final.θ,
        final.retcode,
        final.solution;
        history = final.history,
    )
end
