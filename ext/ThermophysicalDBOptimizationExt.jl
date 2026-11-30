# Runs a fit with a solver of Optimization.jl. Loaded when the user runs `using Optimization`.
module ThermophysicalDBOptimizationExt

using Optimization: Optimization
using ThermophysicalDB:
    ThermophysicalDB, FitProblem, FitResult, free_initial, free_lower, free_upper, objective

function ThermophysicalDB.fit_parameters(
    problem::FitProblem;
    optimizer = nothing,
    ad = Optimization.AutoForwardDiff(),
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
    f =
        ad === nothing ? Optimization.OptimizationFunction(loss) :
        Optimization.OptimizationFunction(loss, ad)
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
