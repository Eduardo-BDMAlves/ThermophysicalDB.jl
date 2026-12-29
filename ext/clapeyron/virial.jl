# ---- the virial equations ------------------------------------------------------------------------
# An equation cut at the second virial coefficient, `p v / (R T) = 1 + B(T) / v`, describes a gas of low or
# moderate density and has no liquid. Clapeyron has two with a `B` of their own, from the critical
# constants and the acentric factor (`AbbottVirial` and `TsonopoulosVirial`), and one that takes the `B` of
# any other equation (`EoSVirial2`). In a model of the package the last one is that other equation, with its
# parameters, its pairs and its starts, and an option which says that the properties are those of its virial.

const SECOND_VIRIAL = "2nd virial coefficient"

# The equation that `EoSVirial2` makes of `model`, with the components and the molar masses, which that one
# does not have and a mass density needs.
struct EquationVirial{I,M} <: Clapeyron.SecondVirialModel
    components::Vector{String}
    idealmodel::I
    model::M
end
EquationVirial(model) = EquationVirial(model.components, Clapeyron.idealmodel(model), model)

Clapeyron.second_virial_coefficient_impl(v::EquationVirial, T, z = Clapeyron.SA[1.0]) =
    Clapeyron.second_virial_coefficient_impl(v.model, T, z)
Clapeyron.mw(v::EquationVirial) = Clapeyron.mw(v.model)
Clapeyron.molecular_weight(v::EquationVirial, z) = Clapeyron.molecular_weight(v.model, z)
Clapeyron.Rgas(v::EquationVirial) = Clapeyron.Rgas(v.model)

takes_virial(m::ClapeyronModel) = haskey(m.options, :virial)
is_virial(m::ClapeyronModel) = takes_virial(m) || m.model isa Clapeyron.SecondVirialModel

# The equation that gives the properties of `m`: its own or the virial of it.
calculated(m::ClapeyronModel) = takes_virial(m) ? EquationVirial(m.model) : m.model

virial_of(m::ClapeyronModel) = ClapeyronModel(
    m.model,
    m.constructor,
    m.components,
    merge(m.options, (; virial = true)),
)

"""
    ClapeyronModel(EoSVirial2, components; model = PCSAFT, kwargs...)
    ClapeyronModel(EoSVirial2(equation); molar_mass = :pubchem)

The gas that the second virial coefficient of another equation describes. `model` is the constructor of that
equation and the other keywords are its own. The parameters are those of the equation: `m.model` is the
equation, and `EoSVirial2(m.model)` its virial in Clapeyron.
"""
function ThermophysicalDB.ClapeyronModel(
    ::Type{Clapeyron.EoSVirial2},
    components::AbstractVector{<:AbstractString};
    model = nothing,
    kwargs...,
)
    needs_equation(model)
    return virial_of(ClapeyronModel(model, components; kwargs...))
end

function ThermophysicalDB.ClapeyronModel(virial::Clapeyron.EoSVirial2; kwargs...)
    virial.idealmodel === Clapeyron.idealmodel(virial.model) || throw(
        ArgumentError(
            "the ideal gas of `EoSVirial2` is not that of its equation; give it to the equation, `EoSVirial2(PCSAFT(components; idealmodel = ReidIdeal))`",
        ),
    )
    return virial_of(ClapeyronModel(virial.model; kwargs...))
end

needs_equation(model) =
    model === nothing && throw(
        ArgumentError(
            "`EoSVirial2` takes the second virial coefficient of another equation: name it in `model`, for example `model = PCSAFT`",
        ),
    )

# The phase of Clapeyron for the phase of the data; `nothing` for one that the equation does not have.
function phase_of(m::ClapeyronModel, phase::AbstractString)
    ph = clapeyron_phase(phase)
    return ph === :liquid && is_virial(m) ? nothing : ph
end

ThermophysicalDB.describes_phase(m::ClapeyronModel, phase::AbstractString) =
    !is_virial(m) || phase_of(m, phase) !== nothing

# How far a series cut at `B` goes, as a share of the critical pressure.
const VIRIAL_REDUCED_PRESSURE = 0.5

# A point that the source calls a fluid, and not a gas, may be a liquid: it also has to be below the dew pressure, from
# the vapor pressures of Wilson, `ln(p / Pc) = 5.373 (1 + ω) (1 - Tc / T)`, and the law of Raoult.
function ThermophysicalDB.pressure_limit(m::ClapeyronModel)
    is_virial(m) || return nothing
    constants = corresponding_constants(m.model)
    return function (phase, T, x)
        z = isempty(x) ? [1.0] : x
        highest = VIRIAL_REDUCED_PRESSURE * sum(z .* getindex.(constants, 2))
        (clapeyron_phase(phase) === :vapour || all(c -> T >= first(c), constants)) &&
            return highest
        vapor = map(((Tc, pc, ω),) -> pc * exp(5.373 * (1 + ω) * (1 - Tc / T)), constants)
        return min(highest, 1 / sum(z ./ vapor))
    end
end

# The critical temperature and pressure and the acentric factor of each component.
corresponding_constants(model::Clapeyron.SecondVirialModel) = collect(
    zip(model.params.Tc.values, model.params.Pc.values, model.params.acentricfactor.values),
)
corresponding_constants(model) = map(Clapeyron.split_pure_model(model)) do pure
    try
        Tc, pc, _ = Clapeyron.crit_pure(pure)
        (Float64(Tc), Float64(pc), Float64(Clapeyron.acentric_factor(pure)))
    catch err
        numerical_failure(err) || rethrow()
        (NaN, NaN, NaN)
    end
end

# The properties of one homogeneous fluid, the molar mass and `B`: without a liquid there is no saturation, no
# critical point and no activity.
function virial_supports(family::Symbol, property::AbstractString)
    property in (SECOND_VIRIAL, "Molar mass") && return true
    spec = get(get(ThermophysicalDB.PROPERTY_REGISTRY, family, ()), property, nothing)
    return spec !== nothing && spec.phased && !is_composition(spec.f)
end

second_virial(model, T) = Clapeyron.second_virial_coefficient(model, T)
second_virial(model, T, z) = Clapeyron.second_virial_coefficient(model, T, z) / sum(z)

function register_virial!()
    register_property!(
        FAMILY,
        SECOND_VIRIAL,
        second_virial;
        args = (:temperature,),
        phased = false,
        unit = "m3/mol",
    )
    register_property!(
        MIXTURE,
        SECOND_VIRIAL,
        second_virial;
        args = (:temperature, :composition),
        phased = false,
        unit = "m3/mol",
    )
    return nothing
end

# The parameters of the components of a mixture of an equation with a `B` of its own: its cross terms follow
# from them, with no parameter of the pairs.
function virial_mixture_defaults(m::ClapeyronModel; spread::Real = SPREAD)
    widths = (Tc = TC_SPREAD, Pc = PC_SPREAD, acentricfactor = spread)
    entries = Pair{Symbol,Any}[]
    for i in eachindex(m.components), (name, width) in pairs(widths)
        x = getproperty(m.model.params, name).values[i]
        push!(entries, Symbol(name, '_', i) => virial_spec(name, x, width))
    end
    return (; parameters = NamedTuple(entries), fixed = ())
end

# (the acentric factor of a small molecule is close to zero, on either side)
virial_spec(name::Symbol, x::Real, width::Real) =
    name === :acentricfactor ?
    (Float64(x), x - max(0.1, width * abs(x)), x + max(0.1, width * abs(x))) :
    around(x, width)

function virial_defaults(m::ClapeyronModel; spread::Real = SPREAD)
    widths = (Tc = TC_SPREAD, Pc = PC_SPREAD, acentricfactor = spread)
    parameters = map(keys(widths), values(widths)) do name, width
        name => virial_spec(name, only(getproperty(m.model.params, name).values), width)
    end
    return (; parameters = NamedTuple(parameters), fixed = ())
end
