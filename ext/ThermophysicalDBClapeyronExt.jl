# Models of Clapeyron.jl for the fits and the figures. Loaded when the user runs `using Clapeyron`.
#
# A `ClapeyronModel` is an `AbstractModel` that works in SI. The properties that it gives are in the
# registry of the family `:clapeyron` (see `register_property!`); every property of the registry is
# a primitive of the equation of state. The phase of a point comes from the data: the liquid
# and the gas ask for their own root of the volume, a fluid or a point without a phase takes the
# stable one, and a solid is not a state of these equations (the value is `NaN`).
module ThermophysicalDBClapeyronExt

using Clapeyron: Clapeyron
using ThermophysicalDB:
    ThermophysicalDB,
    ClapeyronModel,
    property_spec,
    register_derived!,
    register_property!,
    registered_properties

const FAMILY = :clapeyron

# ---- phase ------------------------------------------------------------------------------
"""
    clapeyron_phase(phase) -> Symbol or nothing

The phase of Clapeyron (`:liquid`, `:vapour`, `:stable`) for the phase that the data give; `nothing`
for a phase that these equations do not describe (crystals, glass, liquid crystals).
"""
function clapeyron_phase(phase::AbstractString)
    isempty(phase) && return :stable
    p = lowercase(phase)
    (occursin("crystal", p) || occursin("glass", p)) && return nothing
    occursin("+", p) && return :stable                       # "Liquid + Vapor (saturated)"
    (
        startswith(p, "liquid") ||
        startswith(p, "metastable liquid") ||
        startswith(p, "solution")
    ) && return :liquid
    (
        startswith(p, "vapor") ||
        startswith(p, "vapour") ||
        occursin("gas", p) ||
        startswith(p, "air")
    ) && return :vapour
    return :stable                                           # "Fluid (supercritical or subcritical phases)"
end

# ---- constructors -----------------------------------------------------------------------
function ThermophysicalDB.ClapeyronModel(
    constructor,
    components::AbstractVector{<:AbstractString};
    kwargs...,
)
    names = String.(components)
    model = constructor(names; kwargs...)
    return wrap(model, constructor, names, NamedTuple(kwargs))
end

function ThermophysicalDB.ClapeyronModel(model::Clapeyron.EoSModel)
    return wrap(model, typeof(model).name.wrapper, String.(model.components), (;))
end

function wrap(model, constructor, names, options)
    length(names) == 1 || throw(
        ArgumentError(
            "ClapeyronModel takes one component for now (got $(length(names))); mixtures are not supported yet",
        ),
    )
    return ClapeyronModel(model, constructor, names, options)
end

# ---- evaluation -------------------------------------------------------------------------
ThermophysicalDB.model_args(::ClapeyronModel, property::AbstractString) =
    property_spec(FAMILY, property).args

ThermophysicalDB.supports_property(::ClapeyronModel, property::AbstractString) =
    haskey(get(ThermophysicalDB.PROPERTY_REGISTRY, FAMILY, ()), property)

function ThermophysicalDB.evaluate(
    m::ClapeyronModel,
    property::AbstractString,
    args...;
    phase::AbstractString = "",
)
    spec = property_spec(FAMILY, property)
    spec.phased || return spec.f(m.model, args...)
    ph = clapeyron_phase(phase)
    ph === nothing && return NaN
    return spec.f(m.model, args...; phase = ph)
end

function ThermophysicalDB.evaluate!(
    out::AbstractVector,
    m::ClapeyronModel,
    property::AbstractString,
    args::Tuple;
    phase::AbstractString = "",
)
    spec = property_spec(FAMILY, property)
    n = length(out)
    all(c -> length(c) == n, args) || throw(
        DimensionMismatch(
            "the conditions have $(join(map(length, args), ", ")) values and the output has $n",
        ),
    )
    ph = spec.phased ? clapeyron_phase(phase) : :stable
    if ph === nothing
        fill!(out, NaN)
        return out
    end
    return evaluate_loop!(out, spec.f, m.model, spec.phased, ph, args)
end

# The loop is a function of its own so that it is compiled for the function of the property.
function evaluate_loop!(
    out,
    f::F,
    model,
    phased::Bool,
    phase::Symbol,
    args::Tuple,
) where {F}
    @inbounds for i in eachindex(out)
        point = map(c -> c[i], args)
        out[i] = phased ? f(model, point...; phase) : f(model, point...)
    end
    return out
end

# ---- the primitives -----------------------------------------------------------------------
saturation_pressure(model, T) = first(Clapeyron.saturation_pressure(model, T))
saturation_temperature(model, p) = first(Clapeyron.saturation_temperature(model, p))
entropy_vap(model, T) = Clapeyron.enthalpy_vap(model, T) / T
molar_mass(model) = Clapeyron.molecular_weight(model)
critical_temperature(model) = first(Clapeyron.crit_pure(model))
critical_pressure(model) = Clapeyron.crit_pure(model)[2]
critical_volume(model) = Clapeyron.crit_pure(model)[3]
normal_boiling_temperature(model) = saturation_temperature(model, 101325.0)

# The signatures of Clapeyron are `f(model, p, T; phase)`, the order of the default arguments.
function __init__()
    primitives = (
        ("Molar volume", Clapeyron.volume, "m3/mol"),
        ("Mass density", Clapeyron.mass_density, "kg/m3"),
        ("Amount density", Clapeyron.molar_density, "mol/m3"),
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
        ("Molar Gibbs energy", Clapeyron.gibbs_free_energy, "J/mol"),
        ("Molar Helmholtz energy", Clapeyron.helmholtz_free_energy, "J/mol"),
        ("Molar internal energy", Clapeyron.internal_energy, "J/mol"),
    )
    for (name, f, unit) in primitives
        register_property!(FAMILY, name, f; unit)
    end
    # Properties of the saturation line: no phase.
    register_property!(
        FAMILY,
        "Vapor or sublimation pressure",
        saturation_pressure;
        args = (:temperature,),
        unit = "Pa",
    )
    register_property!(
        FAMILY,
        "Boiling temperature at pressure P",
        saturation_temperature;
        args = (:pressure,),
        unit = "K",
    )
    register_property!(
        FAMILY,
        "Molar enthalpy of vaporization or sublimation",
        Clapeyron.enthalpy_vap;
        args = (:temperature,),
        unit = "J/mol",
    )
    register_property!(
        FAMILY,
        "Molar entropy of vaporization or sublimation",
        entropy_vap;
        args = (:temperature,),
        unit = "J/(mol K)",
    )
    # Properties without conditions (a number of the substance).
    for (name, f, unit) in (
        ("Molar mass", molar_mass, "kg/mol"),
        ("Critical temperature", critical_temperature, "K"),
        ("Critical pressure", critical_pressure, "Pa"),
        ("Critical molar volume", critical_volume, "m3/mol"),
        ("Normal boiling temperature", normal_boiling_temperature, "K"),
    )
        register_property!(FAMILY, name, f; args = (), phased = false, unit)
    end
    register_derived_properties!()
    return nothing
end

# The properties that the core composes once, from the primitives above (M3 of the design).
function register_derived_properties!()
    cp = "Molar heat capacity at constant pressure"
    cv = "Molar heat capacity at constant volume"
    register_derived!(FAMILY, "Specific volume", ("Mass density",), inv; unit = "m3/kg")
    register_derived!(
        FAMILY,
        "Specific heat capacity at constant pressure",
        (cp, "Molar mass"),
        /;
        unit = "J/(kg K)",
    )
    register_derived!(
        FAMILY,
        "Specific heat capacity at constant volume",
        (cv, "Molar mass"),
        /;
        unit = "J/(kg K)",
    )
    register_derived!(
        FAMILY,
        "Heat capacity at constant pressure per volume",
        (cp, "Amount density"),
        *;
        unit = "J/(m3 K)",
    )
    register_derived!(
        FAMILY,
        "Heat capacity at constant volume per volume",
        (cv, "Amount density"),
        *;
        unit = "J/(m3 K)",
    )
    register_derived!(FAMILY, "Heat capacity ratio cp/cv", (cp, cv), /; unit = "1")
    register_derived!(
        FAMILY,
        "Adiabatic compressibility",
        ("Mass density", "Speed of sound"),
        (rho, w) -> 1 / (rho * w^2);
        unit = "1/Pa",
    )
    register_derived!(
        FAMILY,
        "Thermal pressure coefficient",
        ("Isobaric coefficient of expansion", "Isothermal compressibility"),
        /;
        unit = "Pa/K",
    )
    # Critical properties: no conditions.
    register_derived!(
        FAMILY,
        "Critical density",
        ("Molar mass", "Critical molar volume"),
        /;
        args = (),
        unit = "kg/m3",
    )
    register_derived!(
        FAMILY,
        "Critical specific volume",
        ("Critical molar volume", "Molar mass"),
        /;
        args = (),
        unit = "m3/kg",
    )
    register_derived!(
        FAMILY,
        "Critical compressibility factor",
        ("Critical pressure", "Critical molar volume", "Critical temperature"),
        (p, V, T) -> p * V / (Clapeyron.R̄ * T);
        args = (),
        unit = "1",
    )
    return nothing
end

end # module
