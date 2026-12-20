# The catalogue of the parameters of an equation: every number that a fit can change, where it is
# in the model, its value and the bounds of a fit. The extension of Clapeyron fills it.

"""
    CatalogueEntry

One parameter in the [`ParameterCatalogue`](@ref) of a model: its `name` in a [`FitProblem`](@ref),
the `part` of the model it belongs to (`:residual`, `:alpha`, `:translation`, `:ideal`, `:mixing` or
`:activity`), its `value`, the `lower` and `upper` bounds that a fit starts with, and `default`,
whether [`default_parameters`](@ref) fits it.
"""
struct CatalogueEntry
    name::Symbol
    part::Symbol
    value::Float64
    lower::Float64
    upper::Float64
    default::Bool
end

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
            "]",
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
with the positions of the components: `k12`, `a12` and `a21` of NRTL.
"""
function parameter_catalogue end
