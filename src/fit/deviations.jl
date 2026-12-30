# The deviation of each property of a fit. A bubble pressure and an activity coefficient at infinite
# dilution, which goes from 0.1 to 1e5, do not need the same measure of a difference.

# The names of the activity properties. The archive has the first and the last; the coefficients of a
# component at infinite dilution are a property of their own in a fit (`place_activities!`).
const ACTIVITY_COEFFICIENT = "Activity coefficient"
const INFINITE_DILUTION = "Activity coefficient at infinite dilution"
const RELATIVE_ACTIVITY = "(Relative) activity"

# The properties that take the logarithm even next to a `default` of the user: `ln(exp / calc)` of an activity coefficient is the
# difference of the excess chemical potentials over RT.
const LOG_PROPERTIES = (ACTIVITY_COEFFICIENT, INFINITE_DILUTION)

"""
    PropertyDeviations(property => deviation, ...; default = :auto)

The deviation of each property of a fit: a [`DeviationSpec`](@ref) (or its kind, `:log`) for each
property named, and `default` for the others. `default = :auto` is the logarithm `ln(exp / calc)` for a positive
property ([`positive_property`](@ref ThermophysicalDB.positive_property)) and `:asinh` for one that can
change sign, such as an excess enthalpy or a virial coefficient, which may have no logarithm: it is the logarithm far
from zero and a difference close to it, with a scale from the measured values of each group. The relative deviation
`(exp - calc) / exp` has no bound where the model is above the data but never passes 100 % where it is below, so it
pulls the model down; the logarithm weighs half and twice the value alike, and both are the same for small deviations.
With another `default`, the activity coefficients still take `:log` unless they are named.

It is what the keyword `deviation` of a fit ([`fit_plan`](@ref), [`fit_model`](@ref),
[`FitProblem`](@ref)) becomes. The keyword takes any of these:

```julia
deviation = DeviationSpec(:log)                                   # the same for every property
deviation = Dict("Mass density" => DeviationSpec(:smape))         # for one, the others by default
deviation = Dict("Mass density" => :smape, "Bubble pressure" => :log)
deviation = PropertyDeviations("Mass density" => :smape; default = DeviationSpec(:log))
```

How much a deviation counts is another choice, the `loss` ([`HuberLoss`](@ref) by default, or
[`SquaredLoss`](@ref)), and any loss goes with any deviation. The deviations are added in their unit,
percent by default. An `:absolute` one has the unit of the property in SI instead, so in a fit of several properties give its
group a weight (`group_weights`, or `balance = :auto`).
"""
struct PropertyDeviations
    # (`nothing` is the automatic one of each property)
    default::Union{Nothing,DeviationSpec}
    of::Dict{String,DeviationSpec}
end

PropertyDeviations(entries::Pair...; default = :auto) = PropertyDeviations(
    default === :auto ? nothing : deviation_entry(default),
    merge(
        Dict{String,DeviationSpec}(p => DeviationSpec(:log) for p in LOG_PROPERTIES),
        Dict{String,DeviationSpec}(
            String(name) => deviation_entry(spec) for (name, spec) in entries
        ),
    ),
)

deviation_entry(spec::DeviationSpec) = spec
deviation_entry(kind::Symbol) = DeviationSpec(kind)
deviation_entry(x) = throw(
    ArgumentError(
        "the deviation of a property is a `DeviationSpec` or its kind (`:log`), got $(repr(x))",
    ),
)

"""
    property_deviations(deviation) -> PropertyDeviations

The [`PropertyDeviations`](@ref) of what the user gave as the `deviation` of a fit: one
[`DeviationSpec`](@ref) for every property, or `property => deviation` pairs (one, a collection or a
dictionary).
"""
property_deviations(d::PropertyDeviations) = d
property_deviations(d::Union{DeviationSpec,Symbol}) =
    PropertyDeviations(deviation_entry(d), Dict{String,DeviationSpec}())
property_deviations(d::Pair) = PropertyDeviations(d)
function property_deviations(d)
    entries = d isa Union{AbstractDict,Tuple,AbstractVector} ? collect(d) : [d]
    all(e -> e isa Pair && first(e) isa AbstractString, entries) || throw(
        ArgumentError(
            "`deviation` is a `DeviationSpec` for every property or a dictionary of the name of a property to its deviation, got $(repr(d))",
        ),
    )
    return PropertyDeviations(entries...)
end

# The deviation of the group of a property. Asked once for each group, before the loop over its points.
deviation_of(d::DeviationSpec, ::AbstractString) = d
function deviation_of(d::PropertyDeviations, property::AbstractString)
    haskey(d.of, property) && return d.of[property]
    d.default === nothing || return d.default
    return DeviationSpec(positive_property(property) ? :log : :asinh)
end

# The names of the user that no group of the data has: a mistake that would otherwise do nothing.
function unknown_deviations(d::PropertyDeviations, data)
    names = Set(g.property for g in data.groups)
    return sort!([p for p in keys(d.of) if !(p in names) && !(p in LOG_PROPERTIES)])
end

# Whether each group enters the pooled statistics: the absolute deviation of a property has its own unit,
# and does not add up with those of the others in percent.
function pooled_groups(d, properties)
    absolute = [deviation_of(d, p).kind === :absolute for p in properties]
    return all(absolute) ? absolute : .!absolute
end
