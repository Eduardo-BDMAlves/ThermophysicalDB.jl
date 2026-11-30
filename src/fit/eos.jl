# The registry of the properties that a family of models can calculate, and the model of an
# equation of state of Clapeyron.jl. The core does not depend on Clapeyron: the type is here, and
# the extension `ThermophysicalDBClapeyronExt` (loaded with `using Clapeyron`) adds its constructors
# and its methods of `evaluate`, `evaluate!` and `model_args`.

"""
    PropertySpec

How a family of models calculates one property: the `name` of the property as the archive writes
it, the conditions `args` that it takes (see [`model_args`](@ref)), the function `f(model, args...;
phase)` that gives the value in SI (`f(model, args...)` when `phased` is false, for the properties
of a saturation state, which have no phase), and the SI `unit` as text. Registered with
[`register_property!`](@ref).
"""
struct PropertySpec{F}
    name::String
    args::Tuple{Vararg{Symbol}}
    f::F
    phased::Bool
    unit::String
end

# family => (property name => spec). The extension of a family fills its part when it loads.
const PROPERTY_REGISTRY = Dict{Symbol,Dict{String,PropertySpec}}()

"""
    register_property!(family, name, f; args = (:pressure, :temperature), phased = args == (:pressure, :temperature), unit = "")

Teach the models of `family` (`:clapeyron`) to calculate the property `name` with
`f(model, args...; phase)`, which returns the value in SI. Registering again replaces the earlier
entry, so a package or a script can add a property that the extension does not have (or correct
one). [`registered_properties`](@ref) lists them.
"""
function register_property!(
    family::Symbol,
    name::AbstractString,
    f;
    args::Tuple{Vararg{Symbol}} = DEFAULT_MODEL_ARGS,
    phased::Bool = args == DEFAULT_MODEL_ARGS,
    unit::AbstractString = "",
)
    spec = PropertySpec(String(name), args, f, phased, String(unit))
    get!(() -> Dict{String,PropertySpec}(), PROPERTY_REGISTRY, family)[spec.name] = spec
    return spec
end

# A property that is a combination of other properties of the family, evaluated at the same
# conditions and phase.
struct DerivedFunction{S<:Tuple,P<:Tuple,C}
    specs::S
    picks::P
    combine::C
end

function (d::DerivedFunction)(model, conditions...; phase = :stable)
    values = map(d.specs, d.picks) do spec, idx
        c = map(i -> conditions[i], idx)
        spec.phased ? spec.f(model, c...; phase) : spec.f(model, c...)
    end
    return d.combine(values...)
end

"""
    register_derived!(family, name, dependencies, combine; args = (:pressure, :temperature), unit = "")

Register a property that is composed of others: its value is `combine(values...)`, where `values`
are those of the registered properties `dependencies` (names) at the same conditions and phase.
Every dependency takes some of the conditions `args` (the molar mass takes none). So a property
is written once for every family of models: the volumetric heat capacity is the molar one times
the amount density, the specific volume is the inverse of the mass density.
"""
function register_derived!(
    family::Symbol,
    name::AbstractString,
    dependencies,
    combine;
    args::Tuple{Vararg{Symbol}} = DEFAULT_MODEL_ARGS,
    unit::AbstractString = "",
)
    specs = map(d -> property_spec(family, d), Tuple(dependencies))
    for spec in specs
        all(in(args), spec.args) || throw(
            ArgumentError(
                "$(repr(spec.name)) takes the conditions $(spec.args), which $(repr(name)) $(args) does not have",
            ),
        )
    end
    picks = map(spec -> map(a -> findfirst(==(a), args)::Int, spec.args), specs)
    return register_property!(
        family,
        name,
        DerivedFunction(specs, picks, combine);
        args,
        phased = any(spec -> spec.phased, specs),
        unit,
    )
end

"""
    registered_properties(family) -> Vector{String}

The names of the properties that the models of `family` calculate, sorted.
"""
registered_properties(family::Symbol) =
    sort!(collect(keys(get(PROPERTY_REGISTRY, family, ()))))

"""
    property_spec(family, name) -> PropertySpec

The [`PropertySpec`](@ref) of the property `name` of `family`; an `ArgumentError` that lists the
registered names when there is none.
"""
function property_spec(family::Symbol, name::AbstractString)
    table = get(PROPERTY_REGISTRY, family, nothing)
    spec = table === nothing ? nothing : get(table, name, nothing)
    spec === nothing && throw(
        ArgumentError(
            "the models of $family give no value of $(repr(name)); they give: $(join(registered_properties(family), ", "))",
        ),
    )
    return spec
end

"""
    ClapeyronModel(constructor, components; kwargs...)
    ClapeyronModel(model)

A model of [Clapeyron.jl](https://github.com/ClapeyronThermo/Clapeyron.jl) for the fits and the
figures. `constructor` is the type of the equation (`PCSAFT`, `SAFTVRMie`, `PR`, `SRK`, `GERG2008`,
...) and `components` the names (or the groups) that it takes; `kwargs` go to the constructor of
Clapeyron (`userlocations`, `idealmodel`, `alpha`, ...). `ClapeyronModel(model)` wraps a model
that was already built. It is an [`AbstractModel`](@ref): it works in SI and gives the properties
that [`registered_properties`](@ref)`(:clapeyron)` lists, with the phase of the point.

The constructors and the methods of this type are added when Clapeyron is loaded
(`using Clapeyron`).
"""
struct ClapeyronModel{M,C,O<:NamedTuple} <: AbstractModel
    model::M
    constructor::C
    components::Vector{String}
    options::O
end

function Base.show(io::IO, m::ClapeyronModel)
    print(io, "ClapeyronModel(", nameof(typeof(m.model)), ", ", m.components, ")")
end

"""
    ClapeyronRecipe

The function that a [`FitProblem`](@ref) of a [`ClapeyronModel`](@ref) uses to build the model
from the parameters: it takes the `template` model, sets the fitted parameters of the equation on
a copy (with the element type of the parameters, so that it is differentiated with dual numbers)
and returns a new [`ClapeyronModel`](@ref). `estimation` is the description of the parameters
that Clapeyron's own estimation uses (`EstimationModel`), and `names` their names in the
[`ParameterSpace`](@ref). It is made by `FitProblem(data, model, parameters)`; the method that
calls it is added by the extension of Clapeyron.
"""
struct ClapeyronRecipe{T<:ClapeyronModel,E}
    template::T
    estimation::E
    names::Tuple{Vararg{Symbol}}
end

Base.show(io::IO, r::ClapeyronRecipe) =
    print(io, "ClapeyronRecipe(", r.template, ", ", r.names, ")")
