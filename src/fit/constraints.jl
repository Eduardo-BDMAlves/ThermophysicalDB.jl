# Equality constraints of a fit by the augmented Lagrangian: the values that the user fixes and the
# conditions on what the model calculates (the critical point of the whole equation, say).

"""
    FitConstraint

An equality constraint of a [`FitProblem`](@ref): the free parameter `name` (`parameter` true), or the
property `name` that the model calculates at the conditions `at` and the `phase`, equal to `target`.
Its violation is divided by `scale`, the size of the target. [`fit_plan`](@ref) makes them from `fixed`
and `conditions`.
"""
struct FitConstraint
    name::String
    parameter::Bool
    target::Float64
    scale::Float64
    at::Tuple{Vararg{Float64}}
    phase::String
end

size_of(x::Real) = iszero(x) ? 1.0 : abs(Float64(x))

parameter_constraint(name::Symbol, target::Real, scale::Real = size_of(target)) =
    FitConstraint(String(name), true, Float64(target), Float64(scale), (), "")

# A condition of the user: `property => value`, or `(; property, value, at, phase)`.
property_constraint(c::Pair{<:AbstractString,<:Real}) =
    FitConstraint(first(c), false, Float64(last(c)), size_of(last(c)), (), "")
function property_constraint(c::NamedTuple)
    haskey(c, :property) && haskey(c, :value) || throw(condition_error(c))
    unknown = setdiff(keys(c), (:property, :value, :at, :phase))
    isempty(unknown) || throw(condition_error(c))
    at = get(c, :at, ())
    return FitConstraint(
        c.property,
        false,
        Float64(c.value),
        size_of(c.value),
        at isa Real ? (Float64(at),) : Tuple(Float64.(at)),
        get(c, :phase, ""),
    )
end
property_constraint(c) = throw(condition_error(c))
condition_error(c) = ArgumentError(
    "a condition is `property => value` or `(; property, value, at = (...), phase = \"\")`, in SI, got $(repr(c))",
)

property_constraints(c::Union{Pair,NamedTuple}) = [property_constraint(c)]
property_constraints(c) = FitConstraint[property_constraint(x) for x in c]

"""
    AugmentedLagrangian

The equality constraints of a [`FitProblem`](@ref) with the `multipliers` and the `weight` that
[`fit_parameters`](@ref) has in the current round. The loss that the solvers minimize is

```math
L(θ) = f(θ) + \\sum_i \\frac{μ}{2} \\left( c_i(θ) + \\frac{λ_i}{μ} \\right)^2
```

with ``f`` the loss of the points ([`objective`](@ref)) and ``c_i`` the relative violations. Each
constraint is one more residual, so that the Gauss-Newton stages take them as they take the points.
"""
struct AugmentedLagrangian
    constraints::Vector{FitConstraint}
    multipliers::Vector{Float64}
    weight::Float64
end

AugmentedLagrangian(constraints = FitConstraint[]) =
    AugmentedLagrangian(constraints, zeros(length(constraints)), 1.0)

Base.isempty(a::AugmentedLagrangian) = isempty(a.constraints)
