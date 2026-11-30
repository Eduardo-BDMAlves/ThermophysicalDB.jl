# Runs a fit with a solver of Optimization.jl. Loaded when the user runs `using Optimization`.
module ThermophysicalDBOptimizationExt

using Optimization: Optimization
using ThermophysicalDB:
    ThermophysicalDB, FitProblem, FitResult, free_initial, free_lower, free_upper, objective

const SciMLBase = Optimization.SciMLBase

# The differentiation that a solver needs, from what the solver says it requires: none for the
# derivative-free ones, one derivative (gradient) for BFGS and the like, and the Hessian for the
# Newton ones, which takes a `SecondOrder` type (forward over forward by default).
function automatic_ad(optimizer, ad)
    needs_hessian = SciMLBase.requireshessian(optimizer)
    needs_gradient = SciMLBase.requiresgradient(optimizer)
    if ad === :auto
        needs_hessian || needs_gradient || return nothing
        ad = Optimization.AutoForwardDiff()
    end
    ad === nothing && return nothing
    if needs_hessian && !is_second_order(ad)
        return second_order(ad)
    end
    return ad
end

const DI = Optimization.OptimizationBase.DifferentiationInterface

is_second_order(ad) = ad isa DI.SecondOrder
second_order(ad) = DI.SecondOrder(ad, ad)

function ThermophysicalDB.fit_backend(
    ::Val{:optimization},
    problem::FitProblem;
    optimizer = nothing,
    ad = :auto,
    subset::Symbol = :train,
    bounds::Bool = true,
    initial = nothing,
    maxiters::Integer = 1000,
    kwargs...,
)
    optimizer === nothing && throw(
        ArgumentError(
            "give the solver: `optimizer = ...` (for instance `OptimizationOptimJL.LBFGS()` after `using OptimizationOptimJL`)",
        ),
    )
    θ0 = initial === nothing ? free_initial(problem.space) : Vector{Float64}(initial)
    length(θ0) == length(free_initial(problem.space)) || throw(
        DimensionMismatch(
            "`initial` has $(length(θ0)) values and there are $(length(free_initial(problem.space))) free parameters",
        ),
    )
    loss(θ, _) = objective(problem, θ; subset)
    adtype = automatic_ad(optimizer, ad)
    f =
        adtype === nothing ? Optimization.OptimizationFunction(loss) :
        Optimization.OptimizationFunction(loss, adtype)
    lower, upper = free_lower(problem.space), free_upper(problem.space)
    use_bounds = bounds && (any(isfinite, lower) || any(isfinite, upper))
    op = if use_bounds
        Optimization.OptimizationProblem(f, θ0; lb = lower, ub = upper)
    else
        Optimization.OptimizationProblem(f, θ0)
    end
    solution = Optimization.solve(op, optimizer; maxiters, kwargs...)
    return FitResult(problem, solution.u, Symbol(solution.retcode), solution)
end

end
