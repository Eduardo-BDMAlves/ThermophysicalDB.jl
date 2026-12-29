# Models that give calculated values at the conditions of the points: the first layer of the
# fits. The core knows no equation of state; a package that has models (Clapeyron, ...) adds
# methods of `evaluate` and `evaluate!` in an extension.

"""
    AbstractModel

A model that calculates properties at given conditions. A model type adds methods of
[`evaluate`](@ref) (one point), or of [`evaluate!`](@ref) (many points at once, the one that the
figures and the fits call), for the properties it knows, and says in [`model_args`](@ref) which
conditions each property takes. **A model works in SI**: conditions in kelvin, pascal and
(mole fractions), and values in the coherent SI unit of the property (kg/m3, Pa, J/(kg K), ...);
the figures and the fits convert from and to the units of the data. A plain function is also
accepted by the figures; wrap it in a [`FunctionModel`](@ref) to give it a name for a property.
"""
abstract type AbstractModel end

# The conditions a property takes when nothing says otherwise: `f(p, T)`.
const DEFAULT_MODEL_ARGS = (:pressure, :temperature)

"""
    model_args(model, property) -> Tuple{Vararg{Symbol}}

The conditions that `model` takes for `property`, in the order of the arguments of
[`evaluate`](@ref): `(:pressure, :temperature)` (the default, a property of one phase),
`(:temperature,)` (a property on the saturation line) or `(:temperature, :x1)` (an equilibrium of a
mixture). Temperature is in kelvin and pressure in pascal. A model of a mixture with
[`model_components`](@ref) takes the composition as `:z1, :z2, ...`, the mole fractions of its
components in its own order (`(:pressure, :temperature, :z1, :z2)` for a binary).
"""
model_args(::AbstractModel, ::AbstractString) = DEFAULT_MODEL_ARGS

"""
    supports_property(model, property) -> Bool

Whether `model` can give `property`. [`fit_data`](@ref) uses it to keep, when no `property` is
given, only the properties of the data that the model knows. The default is `true` (a model
that does not know a property fails when it is asked for it); a model type with a list of
properties, such as [`ClapeyronModel`](@ref), answers for it.
"""
supports_property(::AbstractModel, ::AbstractString) = true

"""
    state_pressure(model, density, temperature, composition = ()) -> Real

The pressure (Pa) that `model` gives at an amount density (mol/m3) and a temperature (K), with
`composition` the mole fractions `x1, x2, ...` of the conditions of the point (empty for a pure
fluid). A point that states its density in place of the pressure (see [`StateTable`](@ref)) is
evaluated at this pressure, so that every property of a model of `(p, T)` can be compared with it.
The default is `NaN`: the model cannot place such a point, and [`fit_data`](@ref) leaves it out.
An equation of state, such as [`ClapeyronModel`](@ref), gives `p(ρ, T)` explicitly.
"""
state_pressure(::AbstractModel, density, temperature, composition = ()) = NaN

"""
    state_molar_mass(model) -> Float64

The molar mass (kg/mol) with which a mass density or a specific volume stated for a point becomes
an amount density for `model`: that of a pure fluid, `NaN` (the default) otherwise.
"""
state_molar_mass(::AbstractModel) = NaN

"""
    model_components(model) -> Union{Nothing,Vector{String}}

The components of `model`, in its own order, when it is a model of a mixture whose properties
depend on the composition: [`fit_data`](@ref) then places each point by the amounts of these
components (the conditions `:z1, :z2, ...`, mole fractions in this order, see
[`model_args`](@ref)). `nothing` (the default) for a model of one substance, which takes the
compositions as the table has them.
"""
model_components(::AbstractModel) = nothing

"""
    mixture_property(model, property, composition_phase) -> Union{Nothing,String}

The property of `model` that a point of the data of `property` measures, for a mixture whose
amounts the source gives in `composition_phase` (`"Liquid"`, `"Gas"`, ...; the phase of the
point when the source does not say). The vapor pressure of a mixture whose liquid composition
is known is its bubble pressure, and the one of a known vapor its dew pressure: a model of
mixtures answers `"Bubble pressure"` or `"Dew pressure"`. `nothing` leaves the point out. The
default is `property`.
"""
mixture_property(::AbstractModel, property::AbstractString, ::AbstractString) =
    String(property)

"""
    mixture_property(model, property, composition_phase, phase, has_temperature, has_pressure)
        -> Union{Nothing,String}

[`mixture_property`](@ref) of a point whose own phase is `phase` (the phase of the value) and
whose temperature or pressure may be what was measured (`has_temperature`, `has_pressure`: whether
the point gives them as conditions). A mole fraction in the vapor of a point that gives the
temperature and the liquid is the vapor of a bubble point at that temperature; one at a given
temperature and pressure is the composition of a phase of a flash. The default is the method of
three arguments.
"""
mixture_property(
    model::AbstractModel,
    property::AbstractString,
    composition_phase::AbstractString,
    ::AbstractString,
    ::Bool,
    ::Bool,
) = mixture_property(model, property, composition_phase)

"""
    sublimation_property(model, property) -> String

The property of `model` that a point of the saturation line measures when its phase is a solid:
the archive has the pressures of vaporization and of sublimation under one name. `""` leaves the point
out, for a model that has no solid. The default is `property`: a correlation can be of either line.
"""
sublimation_property(::AbstractModel, property::AbstractString) = String(property)

"""
    group_rank(model, property) -> Int

The order in which a fit evaluates the groups of `property`: those of a lower rank first. A model
whose values of one property come from the states solved for another (the composition of the
vapor of a bubble point, from the bubble point that a temperature of the same experiment solves)
ranks the first one higher, so that the states are there when it is evaluated. `0` by default.
"""
group_rank(::AbstractModel, ::AbstractString) = 0

# The keywords of `table` with which the compositions of the points become the mole fractions of `model`
# (the solvent of a molality, for a model of a solution).
composition_options(::AbstractModel) = (;)

# Whether `model` describes the composition `x`, mole fractions of its components: `false` leaves the
# point out of a fit (a pure solvent, in a model of its solutions).
takes_composition(::AbstractModel, x) = true

# Whether `model` describes the phase of a point (a name of ThermoML, `""` when the source gives none): `false` leaves
# the point out of a fit (a liquid, for an equation of the gas).
describes_phase(::AbstractModel, phase) = true

# Whether `model` calculates `property` (one of its own) in a phase: `false` leaves the points out of a fit, such as the
# heat capacity of a crystal, for an equation of the fluid.
calculates_in_phase(::AbstractModel, property, phase) = true

# The highest pressure (Pa) that `model` describes, as a function of the phase, the temperature and the mole fractions
# (empty for a pure fluid), or `nothing` without a limit. The points above it stay out of a fit, unless the user chose the pressures.
pressure_limit(::AbstractModel) = nothing

# Whether the solubility of a crystal in a fluid of this phase is one of the model.
takes_solubility(::AbstractModel, phase) = true

# The values `column` of the condition `name` of the points for `property` of `model`, which may fill the
# ones that the data do not state (the pressure of an activity coefficient) or take out points that it
# cannot calculate (`NaN`). `temperature()` gives the temperatures of the points.
adapt_condition(
    ::AbstractModel,
    property::AbstractString,
    name::Symbol,
    column,
    temperature,
) = column

# The InChIKeys of the components of `model`, from their names in the compound database.
component_keys_of(model::AbstractModel) =
    [component_inchikey(c) for c in model_components(model)]

# The points of the database `source` that a plan of `model` takes, `components` by name or key.
plan_points(source, ::AbstractModel, components) =
    points(source; component = components, exact = true, match = :all)

# The condition that holds the mole fraction of the component `k` of a model of a mixture.
composition_arg(k::Integer) = Symbol(:z, k)

# Whether a condition is an amount of a component: `:x1..:x3` (as in the table) or `:z1, :z2,
# ...` (mole fractions in the order of the model).
function is_composition_arg(a::Symbol)
    a in (:x1, :x2, :x3) && return true
    s = String(a)
    return length(s) >= 2 && s[1] == 'z' && all(isdigit, SubString(s, 2))
end

"""
    takes_states(model) -> Bool

Whether [`state_pressure`](@ref) is defined for `model`: [`fit_data`](@ref) then reads the
density stated by the points that have no pressure. `false` by default.
"""
takes_states(::AbstractModel) = false

"""
    evaluate(model, property, args...; phase = "") -> Real

The value of `property` that `model` gives at one point, in SI (see [`model_args`](@ref) for
the arguments). `phase` is the phase of the point, as the data give
it, for the models that have a root for each phase (the liquid and the vapour volume of an
equation of state).

A model type defines this method, or [`evaluate!`](@ref), or both.
"""
function evaluate(
    model::AbstractModel,
    property::AbstractString,
    args...;
    phase::AbstractString = "",
)
    throw(
        ArgumentError(
            "the model of type $(typeof(model)) gives no value of $(repr(property)): it defines no `evaluate` method for it",
        ),
    )
end

"""
    evaluate!(out, model, property, args::Tuple; phase = "") -> out

The values of `property` that `model` gives at many points: `args` is a tuple with one vector of
conditions for each argument (see [`model_args`](@ref)), and the result, in SI, is written in `out`. The
default calls [`evaluate`](@ref) for each point, and a point where the model is not defined (a
`DomainError`) is a `NaN`; any other error goes up. A model type that can do better (reuse the
work of points with the same temperature, or use threads) defines its own method.
"""
function evaluate!(
    out::AbstractVector,
    model::AbstractModel,
    property::AbstractString,
    args::Tuple;
    phase::AbstractString = "",
)
    return apply_pointwise!(out, (c...) -> evaluate(model, property, c...; phase), args)
end

"""
    evaluate_near!(out, model, property, args::Tuple, guess::AbstractVector; phase = "",
                   estimated = nothing) -> out

[`evaluate!`](@ref) with the measured value of each point at hand: a model whose value comes from an
iterative solver (a bubble or a dew point, or the density of a mixture) starts it from `guess` (in
SI), which is where the root is when the model describes the point. The value is still the one of
the model; only the start of the search changes. A fit calls this with the measured values of its
points; the default ignores `guess`.

`estimated`, a vector of `Bool` of the length of `out`, asks for an estimate where the model has no
value: a model may then put in `out` an approximation of the value where its solver finds none (a
bubble point of a mixture outside the phase envelope of the model, from the fugacities at the
measured state) and set `estimated` to `true` there. The loss of a fit asks for it, so that such a
point pulls the parameters toward the data instead of adding a constant `penalty`; the reports
([`fit_residuals`](@ref), the statistics of [`group_report`](@ref)) do not, and count those points
apart. The default gives no estimate (`estimated` all `false`).
"""
function evaluate_near!(
    out::AbstractVector,
    model::AbstractModel,
    property::AbstractString,
    args::Tuple,
    guess::AbstractVector;
    phase::AbstractString = "",
    estimated::Union{Nothing,AbstractVector{Bool}} = nothing,
)
    estimated === nothing || fill!(estimated, false)
    return evaluate!(out, model, property, args; phase)
end

# The values of `f` at the points; `f` is an argument so that the loop is compiled for it.
function apply_pointwise!(out::AbstractVector, f::F, args::Tuple) where {F}
    n = length(out)
    all(c -> length(c) == n, args) || throw(
        DimensionMismatch(
            "the conditions have $(join(map(length, args), ", ")) values and the output has $n",
        ),
    )
    nan = convert(eltype(out), NaN)
    @inbounds for i in eachindex(out)
        out[i] = try
            f(map(c -> c[i], args)...)
        catch err
            err isa DomainError ? nan : rethrow()
        end
    end
    return out
end

"""
    FunctionModel(f; args = (:pressure, :temperature))
    FunctionModel("Mass density" => f, "Heat capacity at constant pressure" => (g, (:temperature,)); args)

A model made of functions. With one function `f`, it is the model of every property, called as
`f(p, T)` (pressure in pascal, temperature in kelvin) or with the conditions that `args` names.
With pairs, each property has its own function, or a pair `(function, args)` when its conditions
are not the default ones; this is the way to give a model of several properties to a fit.
"""
struct FunctionModel{F} <: AbstractModel
    default::F
    default_args::Tuple{Vararg{Symbol}}
    by_property::Dict{String,Tuple{Any,Tuple{Vararg{Symbol}}}}
end

FunctionModel(f::Function; args = DEFAULT_MODEL_ARGS) = FunctionModel{typeof(f)}(
    f,
    Tuple(Symbol.(args)),
    Dict{String,Tuple{Any,Tuple{Vararg{Symbol}}}}(),
)

function FunctionModel(first::Pair, rest::Pair...; args = DEFAULT_MODEL_ARGS)
    by_property = Dict{String,Tuple{Any,Tuple{Vararg{Symbol}}}}()
    for (property, spec) in (first, rest...)
        f, a =
            spec isa Tuple ? (spec[1], Tuple(Symbol.(spec[2]))) :
            (spec, Tuple(Symbol.(args)))
        by_property[String(property)] = (f, a)
    end
    return FunctionModel{Nothing}(nothing, Tuple(Symbol.(args)), by_property)
end

function function_of(m::FunctionModel, property::AbstractString)
    haskey(m.by_property, property) && return m.by_property[property]
    m.default === nothing && throw(
        ArgumentError(
            "the model has functions for $(join(repr.(sort!(collect(keys(m.by_property)))), ", ")), not for $(repr(property))",
        ),
    )
    return (m.default, m.default_args)
end

model_args(m::FunctionModel, property::AbstractString) = function_of(m, property)[2]

evaluate(m::FunctionModel, property::AbstractString, args...; phase::AbstractString = "") =
    function_of(m, property)[1](args...)

evaluate!(
    out::AbstractVector,
    m::FunctionModel,
    property::AbstractString,
    args::Tuple;
    phase::AbstractString = "",
) = apply_pointwise!(out, function_of(m, property)[1], args)

# The factor that takes a value written in `unit` to the coherent SI unit of its dimension
# (1000 for "kPa" or "g/cm3", 1e-3 for "mPa s").
function unit_si_factor(unit::AbstractString)
    isempty(unit) && return 1.0
    parsed = try
        parse_exact_unit(unit)
    catch err
        err isa ArgumentError || rethrow()
        throw(
            ArgumentError(
                "cannot convert the unit $(repr(unit)) of the data to SI: $(err.msg)",
            ),
        )
    end
    return exact_float(parsed.scale)
end
