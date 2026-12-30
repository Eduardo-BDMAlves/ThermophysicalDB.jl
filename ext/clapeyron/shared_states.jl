# The states that the properties of a fit share.
#
# The archive has the density, the heat capacity and the speed of sound of a fluid at the same pressure and
# temperature, and the same state again in several articles. Each of these properties needs the volume, which is a
# search of a root, and then one explicit formula. The model that a fit builds for its parameters keeps each
# volume that it finds, and each saturation of a pure fluid, so that the next point at the same state reads it.
#
# A kept volume has the element type of the parameters: with dual numbers it carries its derivative, so the
# gradient of a fit is the same as without this file.

# The volumes and the saturations of one model with `N` components. A saturation is `(value, V_liquid, V_vapor)`, under
# whether it was solved at a temperature, and that temperature or pressure.
struct SharedStates{M,T,N}
    model::M
    volumes::Dict{Tuple{Float64,Float64,NTuple{N,Float64},Symbol},T}
    # from the measured density of a point (`near_volume`): the root next to it, for any phase
    near::Dict{Tuple{Float64,Float64,NTuple{N,Float64},Symbol},T}
    saturations::Dict{Tuple{Bool,Float64},NTuple{3,T}}
end

SharedStates{M,T,N}(model::M) where {M,T,N} =
    SharedStates{M,T,N}(model, Dict(), Dict(), Dict())

# The shared states of the model `m` for values of type `T`, or `nothing`: only a model that a fit builds keeps
# states, since its parameters do not change, and only an equation in the volume has them.
function shared_states(m::ClapeyronModel, ::Type{T}, ::Val{N}) where {T,N}
    states = model_states(m)
    (states === nothing || takes_virial(m) || !in_volume(m.model)) && return nothing
    kept = get(states, (:shared, T, N), nothing)
    # (the options of a model can go to a copy with other parameters)
    kept isa SharedStates{typeof(m.model),T,N} && kept.model === m.model && return kept
    fresh = SharedStates{typeof(m.model),T,N}(m.model)
    states[(:shared, T, N)] = fresh
    return fresh
end

# Whether Clapeyron calculates the properties of `model` at a pressure from its volume and no other way.
in_volume(model) = Clapeyron.has_a_res(model)
in_volume(
    ::Union{Clapeyron.ActivityModel,Clapeyron.CompositeModel,Clapeyron.GibbsBasedModel},
) = false

# ---- the properties of a state with a known volume --------------------------------------------
# The function `(model, V, p, T, z) -> value` of a property of the registry, or `nothing` for one that is not
# explicit in the volume. The values are those of the function of the registry, which finds `V` first.
at_volume(f) = nothing
at_volume(::Union{typeof(Clapeyron.volume),typeof(mixture_volume)}) =
    (model, V, p, T, z) -> V
at_volume(::Union{typeof(Clapeyron.mass_density),typeof(mixture_mass_density)}) =
    (model, V, p, T, z) -> Clapeyron.VT_mass_density(model, V, T, z)
at_volume(::Union{typeof(Clapeyron.molar_density),typeof(mixture_molar_density)}) =
    (model, V, p, T, z) -> Clapeyron.VT_molar_density(model, V, T, z)
at_volume(::typeof(Clapeyron.compressibility_factor)) =
    (model, V, p, T, z) -> p * V / (sum(z) * Clapeyron.Rgas(model) * T)
at_volume(::typeof(Clapeyron.gibbs_free_energy)) =
    (model, V, p, T, z) -> Clapeyron.VT_gibbs_energy(model, V, T, z, p)
for (f, at) in (
    (:isothermal_compressibility, :VT_isothermal_compressibility),
    (:isobaric_expansivity, :VT_isobaric_expansivity),
    (:speed_of_sound, :VT_speed_of_sound),
    (:isobaric_heat_capacity, :VT_isobaric_heat_capacity),
    (:isochoric_heat_capacity, :VT_isochoric_heat_capacity),
    (:joule_thomson_coefficient, :VT_joule_thomson_coefficient),
    (:enthalpy, :VT_enthalpy),
    (:entropy, :VT_entropy),
    (:helmholtz_free_energy, :VT_helmholtz_energy),
    (:internal_energy, :VT_internal_energy),
)
    @eval at_volume(::typeof(Clapeyron.$f)) =
        (model, V, p, T, z) -> Clapeyron.$at(model, V, T, z)
end

# The amounts that Clapeyron gets: its own default for a pure fluid, and the vector of `mixture_point`.
state_amounts(z::NTuple{1,Float64}, ::Symbol) = Clapeyron.SA[1.0]
state_amounts(z::NTuple{N,Float64}, phase::Symbol) where {N} =
    phase === :stable ? [iszero(x) ? TRACE_FRACTION : x for x in z] : collect(z)

# How far, in ln V, the kept root may be from the measured volume of another point to be the root next to it too.
const SAME_VOLUME = 0.05

# The values of a group from the shared volumes. `args` are the pressures, the temperatures and, for a mixture, the mole
# fractions of the `N` components. With `guess`, the measured values of a density, the root next to each one.
function shared_volume_loop!(
    out::AbstractVector{T},
    f::F,
    at::G,
    model,
    phase::Symbol,
    args::Tuple,
    shared::SharedStates{<:Any,T,N},
    guess = nothing,
) where {T,F,G,N}
    nan = convert(T, NaN)
    p, temperature = args[1], args[2]
    @inbounds for i in eachindex(out)
        z = ntuple(k -> N == 1 ? 1.0 : Float64(args[2+k][i]), Val(N))
        key = (Float64(p[i]), Float64(temperature[i]), z, phase)
        x = state_amounts(z, phase)
        out[i] = try
            V =
                guess === nothing || isnan(guess[i]) ?
                default_volume!(shared.volumes, key, model, x) :
                nearest_volume!(
                    shared.near,
                    key,
                    model,
                    x,
                    measured_volume(f, model, x, Float64(guess[i])),
                )
            isfinite(V) ? convert(T, at(model, V, key[1], key[2], x)) : nan
        catch err
            numerical_failure(err) ? nan : rethrow()
        end
    end
    return out
end

function default_volume!(volumes::Dict{K,T}, key::K, model, x) where {K,T}
    V = get(volumes, key, nothing)
    V === nothing || return V
    found = convert(T, Clapeyron.volume(model, key[1], key[2], x; phase = key[4]))
    volumes[key] = found
    return found
end

function nearest_volume!(volumes::Dict{K,T}, key::K, model, x, vol0::Float64) where {K,T}
    V = get(volumes, key, nothing)
    V !== nothing &&
        abs(log(Float64(Clapeyron.primalval(V)) / vol0)) <= SAME_VOLUME &&
        return V
    found =
        convert(T, near_volume(Clapeyron.volume, model, key[1], key[2], x, vol0, key[4]))
    # (without a value there is nothing to keep)
    isfinite(found) && found > 0 && (volumes[key] = found)
    return found
end

# The volume of the measured value of a density, as the functions of the registry start from it.
const VolumeFunction = Union{typeof(Clapeyron.volume),typeof(mixture_volume)}
const MolarDensityFunction =
    Union{typeof(Clapeyron.molar_density),typeof(mixture_molar_density)}
const MassDensityFunction =
    Union{typeof(Clapeyron.mass_density),typeof(mixture_mass_density)}

is_density(f) = f isa Union{VolumeFunction,MolarDensityFunction,MassDensityFunction}

measured_volume(::VolumeFunction, model, x, guess) = guess
measured_volume(::MolarDensityFunction, model, x, guess) = inv(guess)
measured_volume(::MassDensityFunction, model, x, guess) =
    Float64(Clapeyron.primalval(Clapeyron.molecular_weight(model, x))) / guess

# ---- the saturation of a pure fluid -------------------------------------------------------------
# The function `(model, T, state) -> value` of a property of the saturation line and the solver of its state,
# or `nothing`.
from_saturation(f) = nothing
from_saturation(::typeof(saturation_pressure)) =
    (Clapeyron.saturation_pressure, (model, T, state) -> state[1])
from_saturation(::typeof(saturation_temperature)) =
    (Clapeyron.saturation_temperature, (model, p, state) -> state[1])
from_saturation(::typeof(enthalpy_vap)) =
    (Clapeyron.saturation_pressure, saturation_enthalpy)
from_saturation(::typeof(entropy_vap)) = (
    Clapeyron.saturation_pressure,
    (model, T, state) -> saturation_enthalpy(model, T, state) / T,
)
from_saturation(::typeof(saturation_heat_capacity)) =
    (Clapeyron.saturation_pressure, saturation_heat_capacity_at)

function shared_saturation_loop!(
    out::AbstractVector{T},
    solve::S,
    from::F,
    model,
    given,
    shared::SharedStates{<:Any,T},
) where {T,S,F}
    nan = convert(T, NaN)
    at_temperature = solve === Clapeyron.saturation_pressure
    @inbounds for i in eachindex(out)
        x = Float64(given[i])
        key = (at_temperature, x)
        out[i] = try
            state = get(shared.saturations, key, nothing)
            if state === nothing
                value, liquid, vapor = pure_saturation(solve, model, x)
                state = (convert(T, value), convert(T, liquid), convert(T, vapor))
                shared.saturations[key] = state
            end
            convert(T, from(model, x, state))
        catch err
            numerical_failure(err) ? nan : rethrow()
        end
    end
    return out
end

# ---- the groups of a fit --------------------------------------------------------------------------
# The values of the function `f` at the points of a group from the shared states, or `nothing` when `f` or the model
# has none. A point that states its density has a pressure that depends on the parameters, so its state is not shared.
function shared_loop!(
    out::AbstractVector{T},
    f::F,
    m::ClapeyronModel,
    phase::Symbol,
    args::Tuple,
    n::Val{N};
    guess = nothing,
) where {T,F,N}
    all(c -> eltype(c) === Float64, args) || return nothing
    saturation = N == 1 && length(args) == 1 ? from_saturation(f) : nothing
    at = at_volume(f)
    volume = at !== nothing && length(args) == (N == 1 ? 2 : 2 + N)
    (saturation === nothing && !volume) && return nothing
    shared = shared_states(m, T, n)
    shared === nothing && return nothing
    volume && return shared_volume_loop!(out, f, at, m.model, phase, args, shared, guess)
    return shared_saturation_loop!(out, saturation..., m.model, args[1], shared)
end
