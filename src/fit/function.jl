# The function of a fit: the layer between a fitted model and the code of the user. A model works
# in SI and is called through `evaluate(model, property, conditions...)`; a `FittedFunction`
# wraps it so that the result of a fit can be used as `f(p, T)`, in a broadcast or with units.

"""
    FittedFunction

A property of a model (usually the result of a fit) as a function of the conditions. Build it
with [`property_function`](@ref); it is called as

```julia
f(p, T)         # pascal and kelvin, in SI: a Float64 in the SI unit of the property
f(p, T, z)      # the same, with the composition as in Clapeyron: `z` is ignored for one component
f(1u"MPa", 300u"K")   # quantities of Unitful, DynamicQuantities or FlexUnits
f.(p, T)        # many points: `f` broadcasts like a scalar
```

The conditions are the ones that the model takes for the property (`f.args`, pressure and
temperature by default). Plain numbers are SI, as in every model of the package. With
quantities the conditions are converted and the result is a quantity in the unit of the data the
function was fitted to (`f.unit`); plain numbers and quantities cannot be mixed in one call.

The fields are `model`, `property`, `phase` (the phase of the points, which the models with a
root for each phase need), `args`, `unit` (the unit of the data, `""` when it is not known) and
`to_si` (the factor from that unit to SI).
"""
struct FittedFunction{M<:AbstractModel,N,E}
    model::M
    property::String
    phase::String
    args::NTuple{N,Symbol}
    unit::String
    to_si::Float64
    direct::E
end

function FittedFunction(
    model::AbstractModel,
    property::AbstractString,
    phase::AbstractString,
    args::NTuple{N,Symbol},
    unit::AbstractString,
    to_si::Real,
) where {N}
    return FittedFunction(
        model,
        String(property),
        String(phase),
        args,
        String(unit),
        Float64(to_si),
        direct_function(model, String(property), String(phase)),
    )
end

# What a call runs. For a model made of functions it is the function itself, found once here, so
# a call does not look the property up (a call of `f` costs what the function of the user costs);
# any other model goes through `evaluate`.
direct_function(m::FunctionModel, property::String, phase::String) =
    function_of(m, property)[1]
direct_function(m::AbstractModel, property::String, phase::String) =
    (conditions...) -> evaluate(m, property, conditions...; phase)

function Base.show(io::IO, f::FittedFunction)
    print(io, "FittedFunction(", repr(f.property))
    isempty(f.phase) || print(io, ", ", repr(f.phase))
    print(io, "; (", join(f.args, ", "), ")")
    isempty(f.unit) || print(io, " -> ", f.unit)
    print(io, ")")
end

# `f.(p, T)` is one call for each point, not a call with the vectors.
Base.broadcastable(f::FittedFunction) = Ref(f)

"""
    property_function(model, property; phase = "", unit = "", args = nothing) -> FittedFunction
    property_function(result::FitResult, property; phase = nothing) -> FittedFunction
    property_function(result::FitResult) -> FittedFunction

The function `f(p, T)` of one `property` of a model, to use the result of a fit (or a reference
model) without going through [`evaluate`](@ref): `f = property_function(result)` and then
`f(101325, 300.0)`, `f.(p, T)` or `f(1u"atm", 27u"°C")` (see [`FittedFunction`](@ref)).

With a [`FitResult`](@ref), the property and its phase, the conditions and the unit are those of
the points that were fitted; `property` can be left out when the fit has a single property and
phase, and `phase` is needed only when the property was fitted in more than one. `result(p, T)`
is the same function: a `FitResult` is callable (as the solution of a differential equation is),
and the function is made when the fit finishes, so a call costs nothing more than `f(p, T)`.

With a model (for example a reference such as `IAPWS95()` of Clapeyron, in the same way as the
fitted one, to compare them) `unit` is the unit of the values (`"kg/m3"`) that quantities
returned by `f` use; leave it out to get only plain numbers in SI. `args` overrides the
conditions that the model takes (see [`model_args`](@ref)).
"""
function property_function(
    model::AbstractModel,
    property::AbstractString;
    phase::AbstractString = "",
    unit::AbstractString = "",
    args = nothing,
)
    names = args === nothing ? model_args(model, property) : Tuple(Symbol.(args))
    return FittedFunction(
        model,
        String(property),
        String(phase),
        names,
        String(unit),
        unit_si_factor(unit),
    )
end

function property_function(
    result::FitResult,
    property::AbstractString;
    phase::Union{Nothing,AbstractString} = nothing,
)
    groups = result.problem.data.groups
    hits = [g for g in groups if g.property == property]
    isempty(hits) && throw(
        ArgumentError(
            "the fit has no points of $(repr(property)); it has " *
            join(unique(repr(g.property) for g in groups), ", "),
        ),
    )
    if phase !== nothing
        hits = [g for g in hits if g.phase == phase]
        isempty(hits) && throw(
            ArgumentError(
                "the fit has no points of $(repr(property)) in the phase $(repr(phase)); " *
                "it has " *
                join(unique(repr(g.phase) for g in groups if g.property == property), ", "),
            ),
        )
    end
    phases = unique(g.phase for g in hits)
    length(phases) == 1 || throw(
        ArgumentError(
            "the points of $(repr(property)) are of several phases ($(join(repr.(phases), ", "))); " *
            "give `phase = ...`",
        ),
    )
    g = hits[1]
    return FittedFunction(result.model, g.property, g.phase, g.args, g.unit, g.to_si)
end

function property_function(result::FitResult; kwargs...)
    result.callable === nothing || (isempty(kwargs) && return result.callable)
    groups = result.problem.data.groups
    properties = unique(g.property for g in groups)
    length(properties) == 1 || throw(
        ArgumentError(
            "the fit has several properties ($(join(repr.(properties), ", "))); " *
            "name one: `property_function(result, \"...\")`",
        ),
    )
    return property_function(result, properties[1]; kwargs...)
end

# The function of a fit with one property and phase, made when the result is (see `FitResult`), so
# that `result(p, T)` calls it directly; `nothing` when the fit has several.
function default_function(problem::FitProblem, model::AbstractModel)
    groups = problem.data.groups
    isempty(groups) && return nothing
    g = first(groups)
    all(x -> x.property == g.property && x.phase == g.phase, groups) || return nothing
    return FittedFunction(model, g.property, g.phase, g.args, g.unit, g.to_si)
end

# `result(p, T)`, like the solution of a differential equation that interpolates: the fit is
# the function. A fit of several properties says which one to ask for.
(result::FitResult)(conditions...) = call_result(result.callable, result, conditions)
call_result(f::FittedFunction, result, conditions) = f(conditions...)
call_result(::Nothing, result, conditions) = property_function(result)

# A figure takes the result of a fit as its fitted model, which has every property: the data of the
# figure say which one.
evaluated_model(result::FitResult) = result.model
model_label(result::FitResult) = model_label(result.model)

# ----------------------------------------------------------------------------------
# The calls
# ----------------------------------------------------------------------------------

# plain numbers: SI, no conversion and no allocation of its own
function (f::FittedFunction{M,N})(conditions::Vararg{Real,N}) where {M,N}
    return f.direct(conditions...)
end

# the composition, as Clapeyron takes it, for a fit of one component
function (f::FittedFunction{M,2})(p::Real, T::Real, z) where {M}
    f.args == (:pressure, :temperature) || throw(
        ArgumentError(
            "the function takes the conditions ($(join(f.args, ", "))), not a composition",
        ),
    )
    single_component(z) || throw(
        ArgumentError(
            "the function was fitted for one component, so the composition `z` must be " *
            "`nothing`, 1 or a vector with a single 1; got $(repr(z))",
        ),
    )
    return f(p, T)
end

single_component(::Nothing) = true
single_component(z::Real) = z ≈ 1
single_component(z::AbstractVector{<:Real}) = length(z) == 1 && z[1] ≈ 1
single_component(z) = false

# quantities of a units package: converted to SI, and the result has the unit of the data
function (f::FittedFunction{M,N})(conditions::Vararg{Any,N}) where {M,N}
    mixed = count(c -> c isa Real, conditions)
    mixed == 0 || throw(
        ArgumentError(
            "give the conditions of the function either all as plain numbers (SI) or all as " *
            "quantities, not both",
        ),
    )
    isempty(f.unit) && throw(
        ArgumentError(
            "the function does not know the unit of $(repr(f.property)), so it gives no " *
            "quantity; give plain numbers (pascal, kelvin) or set `unit` in `property_function`",
        ),
    )
    si = map(si_condition, f.args, conditions)
    y = f.direct(si...) / f.to_si
    backend = backend_of(first(conditions))
    unit = parse_unit(backend, backend_unit_text(f.unit, :native))
    return attach_unit(backend, [Float64(y)], unit)[1]
end

si_condition(name::Symbol, x) =
    name === :pressure ? 1.0e3 * native_value(x, NativePressure()) :
    name === :temperature ? native_value(x, NativeTemperature()) :
    throw(
        ArgumentError(
            "the condition $(name) cannot be a quantity: give it as a plain number " *
            "(and the others as plain numbers too)",
        ),
    )
