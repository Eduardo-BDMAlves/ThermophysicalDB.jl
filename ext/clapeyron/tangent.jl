# ---- derivatives of a fit of pairs for the equations that carry no dual numbers -------------
# The parameters of the cubics and of CPA have a fixed `Float64` type in Clapeyron, so a gradient
# cannot go through them as dual numbers. In a fit of pairs the model of dual parameters is the
# model at their values with the models a small step away in each parameter (`Tangents`), and the
# derivative of each calculated value is made from those:
#
#  - a bubble or a dew point by the implicit function theorem: the state `u` of the point (the
#    pressure or the temperature and the composition of the other phase) solves F(u, θ) = 0, the
#    equal fugacities, so du/dθ = -(∂F/∂u)⁻¹ ∂F/∂θ, with ∂F/∂u by dual numbers in the state (which
#    the volume solver of Clapeyron takes, by the same theorem) and ∂F/∂θ by central differences
#    of F at the same state, which solves only the two volumes, from those of the point. The
#    volumes are not unknowns of F: the pressure of a liquid is so stiff in its volume (a
#    derivative of 1e6 in the logarithms) that the system with them loses every digit;
#  - any other value by central differences of the value itself, each solver started from the
#    value at the parameters (a few iterations).

const ForwardDiff = ThermophysicalDB.ForwardDiff

# The relative step of the central differences in the parameters, of a parameter of 0.1 at least
# (a `k` of 0). The volumes and the points are solved to about 1e-10, so a smaller step leaves
# noise in the derivatives: 1e-6 of the `b` of NRTL (which moves τ = a + b/T by 1e-8) is 2 % off.
const TANGENT_STEP = 1.0e-4
const TANGENT_FLOOR = 0.1

# How close the state solved again for the derivatives must be to the value.
const SAME_STATE = 1.0e-7

struct Tangents{D<:ForwardDiff.Dual}
    θ::Vector{D}
    plus::Vector{Any}
    minus::Vector{Any}
    step::Vector{Float64}
end

# The model of the dual parameters `θ` for a model that cannot carry them.
function tangent_model(r::ClapeyronRecipe, θ::AbstractVector{<:ForwardDiff.Dual})
    θ0 = Float64[ForwardDiff.value(x) for x in θ]
    base = mixture_model(r, θ0)
    step = [TANGENT_STEP * max(abs(x), TANGENT_FLOOR) for x in θ0]
    shifted(j, sign) =
        mixture_model(r, [k == j ? θ0[k] + sign * step[k] : θ0[k] for k in eachindex(θ0)]).model
    tangents = Tangents(
        collect(θ),
        Any[shifted(j, 1) for j in eachindex(θ0)],
        Any[shifted(j, -1) for j in eachindex(θ0)],
        step,
    )
    return ClapeyronModel(
        base.model,
        base.constructor,
        base.components,
        merge(base.options, (; tangents)),
    )
end

has_tangents(m::ClapeyronModel) = haskey(m.options, :tangents)

without_tangents(m::ClapeyronModel) = ClapeyronModel(
    m.model,
    m.constructor,
    m.components,
    Base.structdiff(m.options, NamedTuple{(:tangents,)}),
)

# The dual number of the value `v` with the derivatives `d` in the parameters of `t`.
function with_derivatives(::Type{D}, v::Real, d::AbstractVector, t::Tangents) where {D}
    tag = ForwardDiff.tagtype(D)
    partials = sum(d[j] * ForwardDiff.partials(t.θ[j]) for j in eachindex(d))
    return ForwardDiff.Dual{tag}(Float64(v), partials)
end

# The values of a property with their derivatives in the parameters (`evaluate_near!` of a model
# with tangents). Conditions that depend on the parameters (the pressure of a point that states its
# density) are taken at their values.
function tangent_evaluate!(
    out::AbstractVector{D},
    m::ClapeyronModel,
    property::AbstractString,
    args::Tuple,
    guess;
    phase::AbstractString = "",
    estimated::Union{Nothing,AbstractVector{Bool}} = nothing,
) where {D}
    t = m.options.tangents
    primal = without_tangents(m)
    plain = map(c -> Float64[ForwardDiff.value(x) for x in c], args)
    n = length(out)
    values = Vector{Float64}(undef, n)
    marked = estimated === nothing ? fill(false, n) : estimated
    if guess === nothing
        mixture_evaluate!(values, primal, property, plain; phase)
        fill!(marked, false)
    else
        ThermophysicalDB.evaluate_near!(
            values,
            primal,
            property,
            plain,
            guess;
            phase,
            estimated = marked,
        )
    end
    spec = property_spec(MIXTURE, property)
    ph = spec.phased ? something(clapeyron_phase(phase), :unknown) : :stable
    nc = length(m.components)
    d = Vector{Float64}(undef, length(t.θ))
    for i in eachindex(out)
        v = values[i]
        if !isfinite(v)
            out[i] = D(NaN)
            continue
        end
        point = map(c -> c[i], plain)
        f = marked[i] ? measured_form(spec.f) : spec.f
        # the differences start where the value started: from the measured value, as in the fit
        start = guess === nothing ? v : Float64(guess[i])
        solved =
            !marked[i] && (
                is_saturation(spec.f) ?
                saturation_derivatives!(d, spec.f, m.model, t, point, nc, v) :
                is_composition(spec.f) &&
                composition_derivatives!(d, spec.f, primal, t, point, nc, ph)
            )
        solved || difference_derivatives!(
            d,
            f,
            t,
            spec.phased && !marked[i],
            ph,
            point,
            nc,
            start,
        )
        out[i] = with_derivatives(D, v, d, t)
    end
    return out
end

# Central differences of one value, each solver started from `start`.
function difference_derivatives!(
    d,
    f::F,
    t::Tangents,
    phased,
    ph,
    point,
    nc,
    start,
) where {F}
    from = takes_start(f) ? start : NaN
    for j in eachindex(d)
        d[j] =
            (
                difference_value(f, t.plus[j], phased, ph, point, nc, from) -
                difference_value(f, t.minus[j], phased, ph, point, nc, from)
            ) / (2 * t.step[j])
    end
    return d
end

takes_start(f) =
    takes_guess(f) || f in (
        measured_bubble_pressure,
        measured_dew_pressure,
        measured_bubble_temperature,
        measured_dew_temperature,
    )
takes_start(::FlashComposition) = true

# The value of one point for a model a step away in a parameter (`NaN` where it has none).
function difference_value(f::F, model, phased, ph, point, nc, start) where {F}
    return try
        Float64(mixture_point(f, model, phased, ph, point, nc, start))
    catch err
        numerical_failure(err) ? NaN : rethrow()
    end
end

function difference_value(f::FlashComposition, model, phased, ph, point, nc, start)
    return try
        Float64(f(model, point...; phase = ph, guess = start))
    catch err
        numerical_failure(err) ? NaN : rethrow()
    end
end

# The derivatives of a bubble or a dew point by the implicit function theorem; `false` when the
# point cannot be taken that way (a component that is absent, a state that the solver does not
# find again), and the caller goes by differences.
function saturation_derivatives!(d, f, model, t::Tangents, point, nc, v; output::Int = 0)
    bubble = f === bubble_pressure || f === bubble_temperature
    at_temperature = f === bubble_pressure || f === dew_pressure
    x = point[1]
    z = [Float64(point[1+k]) for k = 1:nc]
    z ./= sum(z)
    all(>(0), z) || return false
    solve, method, key = saturation_solver(f)
    state = try
        solve(model, x, z, method(; NamedTuple{(key,)}((v,))..., max_iters = FIT_ITERATIONS))
    catch err
        numerical_failure(err) || rethrow()
        return false
    end
    s, vl, vv, w = state
    # the same state as the value (near a critical point, a start can reach another solution)
    (isfinite(s) && abs(s - v) <= SAME_STATE * abs(v)) || return false
    (isfinite(vl) && isfinite(vv) && all(isfinite, w) && all(>(0), w)) || return false
    u = vcat(log(s), w)
    F(u, eos) = equilibrium_residual(eos, u, x, z, vl, vv, bubble, at_temperature)
    J = try
        ForwardDiff.jacobian(u -> F(u, model), u)
    catch err
        numerical_failure(err) || rethrow()
        return false
    end
    dF = similar(u, length(u), length(d))
    for j in eachindex(d)
        dF[:, j] .= (F(u, t.plus[j]) .- F(u, t.minus[j])) ./ (2 * t.step[j])
    end
    du = try
        -(J \ dF)
    catch err
        err isa SingularException || rethrow()
        return false
    end
    all(isfinite, du) || return false
    # u[1] is the logarithm of the pressure or the temperature, u[1+k] the mole fraction of k
    output == 0 ? (d .= s .* view(du, 1, :)) : (d .= view(du, 1 + output, :))
    return true
end

# The derivatives of the composition of a phase in equilibrium, from the state that the model of
# the values solved (`primal`, whose states hold it): the implicit function theorem on the bubble
# or dew point, or on the flash. `false` when the state is not there.
function composition_derivatives!(
    d,
    f::PhaseComposition,
    primal,
    t::Tangents,
    point,
    nc,
    ph,
)
    states = model_states(primal)
    states === nothing && return false
    x, k = point[1], Int(point[2])
    z = [Float64(point[2+j]) for j = 1:nc]
    state = get(states, saturation_key(f.saturation, x, z), nothing)
    state === nothing && return false
    return saturation_derivatives!(
        d,
        f.saturation,
        primal.model,
        t,
        (x, z...),
        nc,
        Float64(first(state));
        output = k,
    )
end

function composition_derivatives!(d, ::FlashComposition, primal, t::Tangents, point, nc, ph)
    states = model_states(primal)
    states === nothing && return false
    T, p, k = Float64(point[1]), Float64(point[2]), Int(point[3])
    state = get(states, flash_key(T, p), nothing)
    state === nothing && return false
    u = [Float64(state[1][1]), Float64(state[2][1])]
    J = try
        ForwardDiff.jacobian(v -> flash_residual(primal.model, v, T, p), u)
    catch err
        numerical_failure(err) || rethrow()
        return false
    end
    dF = similar(u, 2, length(d))
    for j in eachindex(d)
        dF[:, j] .=
            (flash_residual(t.plus[j], u, T, p) .- flash_residual(t.minus[j], u, T, p)) ./
            (2 * t.step[j])
    end
    du = try
        -(J \ dF)
    catch err
        err isa SingularException || rethrow()
        return false
    end
    all(isfinite, du) || return false
    # the first component of the phase, and the other one with the opposite sign
    d .= (k == 1 ? 1 : -1) .* view(du, ph === :liquid ? 1 : 2, :)
    return true
end

# The solver of Clapeyron of a bubble or dew point, its method started from a value, and the name
# of that start.
saturation_solver(f) =
    f === bubble_pressure ?
    (Clapeyron.bubble_pressure, Clapeyron.ChemPotBubblePressure, :p0) :
    f === dew_pressure ? (Clapeyron.dew_pressure, Clapeyron.ChemPotDewPressure, :p0) :
    f === bubble_temperature ?
    (Clapeyron.bubble_temperature, Clapeyron.ChemPotBubbleTemperature, :T0) :
    (Clapeyron.dew_temperature, Clapeyron.ChemPotDewTemperature, :T0)

# The equations of a bubble or a dew point: the composition of the other phase sums to one and the
# fugacities are equal. `u` is the logarithm of the pressure (or of the temperature) and the
# composition `w` of the phase that is not given; `x` is the temperature (or the pressure), `z` the
# composition that the point gives and `vl`, `vv` the volumes of the liquid and of the vapour at
# the point, which start the volume solver.
function equilibrium_residual(model, u, x, z, vl, vv, bubble::Bool, at_temperature::Bool)
    s = exp(u[1])
    p, T = at_temperature ? (s, x) : (x, s)
    w = u[2:end]
    liquid, vapour = bubble ? (z, w) : (w, z)
    φl = Clapeyron.fugacity_coefficient(
        model,
        p,
        T,
        liquid;
        phase = :liquid,
        vol0 = vl,
        threaded = false,
    )
    φv = Clapeyron.fugacity_coefficient(
        model,
        p,
        T,
        vapour;
        phase = :vapour,
        vol0 = vv,
        threaded = false,
    )
    return vcat(sum(w) - 1, log.(liquid .* φl) .- log.(vapour .* φv))
end
