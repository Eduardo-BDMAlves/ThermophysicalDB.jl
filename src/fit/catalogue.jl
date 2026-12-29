# The catalogue of the parameters of an equation: every number that a fit can change, where it is
# in the model, its value and the bounds of a fit. The extension of Clapeyron fills it.

"""
    CatalogueEntry

One parameter in the [`ParameterCatalogue`](@ref) of a model: its `name` in a [`FitProblem`](@ref),
the `part` of the model it belongs to (`:residual`, `:alpha`, `:translation`, `:ideal`, `:mixing` or
`:activity`), its `value`, the `lower` and `upper` bounds that a fit starts with, and `default`,
whether [`default_parameters`](@ref) fits it. `origin` is where the value comes from: `:clapeyron`
(its parameter files), `:given` (a file or a value that the user gave to the constructor),
`:fitted` (a fit of the pure fluid, given as `pures` to [`fit_plan`](@ref)), `:ions` (the first stage of a fit of salts), `:groups` (a group
contribution method), `:unifac` (the activity coefficients of UNIFAC), `:dilution` (the activity
coefficients measured at infinite dilution), `:two_liquids` (the equal activities of two measured liquids), `:regression` (a linear regression of the data), `:reid` (the curve of
`ReidIdeal`, for a component that the model of the ideal gas has no values for), `:measured` (heat capacities
measured in the ideal gas), `:combining` (the CR-1 rule for the association between two components) or `:package` (a start of this
package, for a parameter without a value).
"""
struct CatalogueEntry
    name::Symbol
    part::Symbol
    value::Float64
    lower::Float64
    upper::Float64
    default::Bool
    origin::Symbol
end

CatalogueEntry(name, part, value, lower, upper, default) =
    CatalogueEntry(name, part, value, lower, upper, default, :clapeyron)

const ORIGIN_TEXT = Dict(
    :clapeyron => "Clapeyron",
    :given => "given by the user",
    :fitted => "fit of the pure fluid",
    :ions => "fit of the ions",
    :package => "default of the package",
    :groups => "group contribution",
    :reid => "heat capacity of Reid",
    :measured => "data of the ideal gas",
    :unifac => "UNIFAC",
    :dilution => "measured infinite dilution",
    :two_liquids => "measured two liquids",
    :regression => "linear regression of the data",
    :combining => "CR-1 rule, `assoc_options` sets another",
)

"""
    ParameterCatalogue

The parameters that a fit can change in a model, from [`parameter_catalogue`](@ref): a vector of
[`CatalogueEntry`](@ref).
"""
struct ParameterCatalogue <: AbstractVector{CatalogueEntry}
    model::String
    entries::Vector{CatalogueEntry}
end

Base.size(c::ParameterCatalogue) = size(c.entries)
Base.getindex(c::ParameterCatalogue, i::Int) = c.entries[i]

function Base.show(io::IO, ::MIME"text/plain", c::ParameterCatalogue)
    println(io, "Parameters of ", c.model, " (* fitted by default)")
    width = maximum(e -> length(String(e.name)), c.entries; init = 4)
    for e in c.entries
        println(
            io,
            e.default ? " * " : "   ",
            rpad(e.name, width + 2),
            rpad(e.part, 13),
            rpad(round(e.value; sigdigits = 6), 14),
            "[",
            round(e.lower; sigdigits = 4),
            ", ",
            round(e.upper; sigdigits = 4),
            "]  ",
            ORIGIN_TEXT[e.origin],
        )
    end
    return nothing
end

"""
    parameter_catalogue(model) -> ParameterCatalogue

Every parameter that a fit can change in `model` (a [`ClapeyronModel`](@ref)), with its value, its
bounds and the part of the model it belongs to: the equation itself, the alpha function, the volume
translation, the ideal gas, the mixing rule or the activity model. A parameter that does not change
the equation is not in it: the `k` of a mixing rule that takes the cross energy from an activity
model (Huron-Vidal, MHV1, ...), for instance, which is found by changing it and not from a list.

The names are the ones that `FitProblem(data, model, parameters)` takes. Those of a part other than
the equation start with it: `alpha_M`, `translation_v_shift`, `ideal_a`; the parameters of a pair end
with the positions of the components: `k12`, `a12` and `a21` of NRTL. In a mixture a parameter of one
component ends with `_` and its position: `segment_1`, `acentricfactor_2`, `translation_v_shift_1`.
A parameter whose value is zero has no bounds of its own, except a volume shift: a fit of it needs
them.
"""
function parameter_catalogue end

# What a `FitPlan` shows of a model: every parameter that a fit can change, and its submodels as
# `name => text`. The extension of Clapeyron adds the methods of its models.
plan_catalogue(model) = CatalogueEntry[]

# The coefficients of the ideal gas of a model that a fit changes by default, as `name => (initial,
# lower, upper)`; none for a model without them.
ideal_parameters(model) = (;)

# The model with the coefficients of its ideal gas fitted to `groups`, heat capacities of the ideal gas.
with_measured_ideal(model, groups) = model
plan_submodels(model) = Pair{Symbol,String}[]
