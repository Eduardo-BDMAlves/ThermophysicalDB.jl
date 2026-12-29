# The backend `:optimization` of `fit_parameters`: a fit with a solver of Optimization.jl.

const SciMLBase = Optimization.SciMLBase

# The differentiation that a solver needs, from what the solver says it requires: none for the
# derivative-free ones, one derivative (gradient) for BFGS and the like, and the Hessian for the
# Newton ones, which takes a `SecondOrder` type (forward over forward by default).
function automatic_ad(optimizer, ad, hint::Symbol = :forward)
    needs_hessian = SciMLBase.requireshessian(optimizer)
    needs_gradient = SciMLBase.requiresgradient(optimizer)
    if ad === :auto
        needs_hessian || needs_gradient || return nothing
        hint === :finite && throw(no_derivatives_error(optimizer))
        ad = Optimization.AutoForwardDiff()
    end
    ad === nothing && return nothing
    ad isa Symbol && throw(
        ArgumentError("ad is :auto, nothing or a backend of ADTypes, got $(repr(ad))"),
    )
    if needs_hessian && !is_second_order(ad)
        return second_order(ad)
    end
    return ad
end

const DI = Optimization.OptimizationBase.DifferentiationInterface

# Keywords that some solvers need to behave well on a fit, unless the user gives them.
#
# - The solvers of PRIMA (`BOBYQA`, `LINCOA`, ...) need the first trust-region radius `rhobeg` to
#   be at most half of the narrowest bound interval. The default (1, in the units of the search)
#   is larger than that for bounds around the literature values, and PRIMA prints a warning and
#   corrects it; the radius is given here instead, a quarter of the narrowest interval. (The Linux
#   binaries of PRIMA crash on glibc 2.41 and newer, PRIMA.jl issue #25, so the documentation
#   uses the BOBYQA of NLopt.)
# - The algorithms of NLopt (`NLopt.LN_BOBYQA()`, ...) have no stopping tolerance by default and
#   always spend `maxiters` evaluations, returning `MaxIters` even when the search has converged.
#   A relative tolerance on the loss gives them the stop that PRIMA has through `rhoend`; on the
#   families of the tutorial it gives the same losses, in a fraction of the evaluations.
const PRIMA_SOLVERS = (:BOBYQA, :LINCOA, :COBYLA, :UOBYQA, :NEWUOA)
const NLOPT_RELTOL = 1.0e-10

is_nlopt(solver) = nameof(parentmodule(typeof(solver))) === :NLopt

function solver_defaults(solver, lower, upper, use_bounds, kwargs)
    if is_nlopt(solver)
        haskey(kwargs, :reltol) && return (;)
        return (; reltol = NLOPT_RELTOL)
    end
    (use_bounds && nameof(typeof(solver)) in PRIMA_SOLVERS && !haskey(kwargs, :rhobeg)) ||
        return (;)
    widths = filter(isfinite, upper .- lower)
    isempty(widths) && return (;)
    return (; rhobeg = min(1.0, minimum(widths) / 4))
end

# A model that cannot carry dual numbers has no derivatives: the package computes no finite
# differences, which put the noise of the solvers inside the loss in the search and cost one
# evaluation of the model per parameter at every iteration. Such a fit takes a solver without
# derivatives.
no_derivatives_error(optimizer) = ArgumentError(
    "this model cannot carry dual numbers, so it has no derivatives and $(nameof(typeof(optimizer))) needs them: use the default solver (`optimizer = :robust`, which picks solvers without derivatives for it) or one without derivatives (`NLopt.LN_BOBYQA()`, `NOMADOpt()`, `CMAEvolutionStrategyOpt()`)",
)

is_second_order(ad) = ad isa DI.SecondOrder
second_order(ad) = DI.SecondOrder(ad, ad)

# The size of each parameter, to search in `θ / s`: the absolute value of the initial value, or
# the width of the bounds (1 without them) when it is zero.
function parameter_scale(θ0, lower, upper, scale)
    scale === :none && return ones(length(θ0))
    if scale isa AbstractVector
        length(scale) == length(θ0) && all(s -> isfinite(s) && s > 0, scale) || throw(
            ArgumentError("`scale` needs one positive number for each free parameter"),
        )
        return Vector{Float64}(scale)
    end
    scale === :auto ||
        throw(ArgumentError("scale is :auto, :none or a vector, got $(repr(scale))"))
    return map(eachindex(θ0)) do i
        a = abs(θ0[i])
        span = upper[i] - lower[i]
        a > 0 ? a : (isfinite(span) && span > 0 ? span : 1.0)
    end
end

# What the callback of the solver records and decides during one fit.
mutable struct Recorder
    problem::Union{Nothing,FitProblem}     # nothing: a problem of Optimization.jl
    history::Union{Nothing,FitHistory}
    scale::Vector{Float64}
    level::Symbol
    has_validation::Bool
    user::Any
    segment::Int
    # The rules that stop the fit, and what they have seen. A solver inside a box (`Fminbox` of
    # Optim) runs `maxiters` iterations in each of its outer rounds, so the limit is there as well.
    monitor::FitMonitor
    # the last evaluations of the problem, which the solvers of the package share with the history
    memo::FitMemo
end

Recorder(problem, history, scale, level, has_validation, user, segment, monitor) = Recorder(
    problem,
    history,
    scale,
    level,
    has_validation,
    user,
    segment,
    monitor,
    FitMemo(),
)

# One iteration of the solver: record it and say whether to stop (the early stop by validation
# or the stagnation). `state` has the point `u`, the gradient `grad` and, for the solvers of
# Optim.jl, the state of the solver in `original` (with the step `alpha` of the line search).
function record!(r::Recorder, state, loss)
    iteration = state.iter
    # A new segment starts at the point where the last one ended: it is not recorded twice. Only the
    # solvers of Optim count their iterations (with their state in `original`); NLopt gives 0 always.
    r.segment > 1 && iteration == 0 && state.original !== nothing && return false
    θ = state.u .* r.scale
    watch_loss!(r.monitor, loss)
    h = r.history
    if h !== nothing
        push!(h.iteration, isempty(h.iteration) ? 0 : h.iteration[end] + 1)
        push!(h.round, 0)
        push!(h.loss, loss)
        push!(h.parameters, θ)
        grad = state.grad
        push!(h.gradient_norm, grad isa AbstractVector ? norm(grad) : NaN)
        original = state.original
        push!(
            h.step,
            original !== nothing && hasproperty(original, :alpha) ?
            Float64(original.alpha) : NaN,
        )
        problem = r.problem
        if r.level === :full && problem !== nothing
            push!(h.group_losses, copy(evaluation!(r.memo, problem, θ).group_losses))
            validation =
                r.has_validation ? objective(problem, θ; subset = :validation) : NaN
            push!(h.validation, validation)
            r.has_validation && watch_validation!(() -> copy(θ), r.monitor, validation)
        else
            push!(h.group_losses, Float64[])
            push!(h.validation, NaN)
        end
    end
    user = r.user !== nothing && r.user(state, loss) === true
    return should_stop!(r.monitor) || user
end

function fit_backend(
    ::Val{:optimization},
    problem::FitProblem;
    optimizer = :robust,
    ad = :auto,
    subset::Symbol = :train,
    bounds::Bool = true,
    initial = nothing,
    maxiters::Integer = 1000,
    history::Symbol = :auto,
    scale = :auto,
    keep_best::Symbol = :final,
    patience::Union{Nothing,Integer} = nothing,
    stagnation::Union{Nothing,NamedTuple} = nothing,
    restarts::Integer = 0,
    fallback = nothing,
    callback = nothing,
    kwargs...,
)
    if optimizer === :robust || optimizer === nothing || optimizer isa SolverChain
        (fallback === nothing && restarts == 0 && stagnation === nothing) || throw(
            ArgumentError(
                "`fallback`, `restarts` and `stagnation` are for a solver given as `optimizer`: the default one (`:robust`) restarts and changes the solver by itself",
            ),
        )
        return robust_fit(
            problem;
            chain = optimizer isa SolverChain ? optimizer : SolverChain(),
            ad,
            subset,
            bounds,
            initial,
            maxiters,
            history,
            scale,
            keep_best,
            patience,
            callback,
            kwargs...,
        )
    end
    optimizer isa Symbol && throw(
        ArgumentError(
            "optimizer is :robust or a solver of Optimization.jl, got $(repr(optimizer))",
        ),
    )
    history === :auto && (history = :full)
    history in (:full, :basic, :none) || throw(
        ArgumentError("history is :auto, :full, :basic or :none, got $(repr(history))"),
    )
    θ0 = start_values(problem, initial)
    has_validation = npoints(problem.data, :validation) > 0
    hint = differentiation_hint(problem.build)
    hint === :finite &&
        SciMLBase.requiresgradient(optimizer) &&
        throw(no_derivatives_error(optimizer))
    rules = StopRules(;
        keep_best,
        patience,
        stagnation,
        restarts = fallback === nothing ? restarts : max(restarts, 1),
        maxiters,
        validated = has_validation && history === :full,
    )
    lower, upper = free_lower(problem.space), free_upper(problem.space)
    s = parameter_scale(θ0, lower, upper, scale)
    loss(z, _) = augmented_objective(problem, z .* s; subset)
    use_bounds = bounds && (any(isfinite, lower) || any(isfinite, upper))
    function make(solver, u0)
        chosen = automatic_ad(solver, ad, hint)
        f =
            chosen === nothing ? Optimization.OptimizationFunction(loss) :
            Optimization.OptimizationFunction(loss, chosen)
        return use_bounds ?
               Optimization.OptimizationProblem(f, u0; lb = lower ./ s, ub = upper ./ s) :
               Optimization.OptimizationProblem(f, u0)
    end
    recorder = Recorder(
        problem,
        history === :none ? nothing : FitHistory(problem),
        s,
        history,
        has_validation && history === :full,
        callback,
        1,
        FitMonitor(rules),
    )
    monitor = recorder.monitor
    monitor.restarts_left = Int(restarts)      # without the one that stands for `fallback`
    cb = (state, l) -> record!(recorder, state, l)
    solver = optimizer
    u = θ0 ./ s
    remaining = Int(maxiters)
    solution = nothing
    while true
        forget!(monitor)
        solution = Optimization.solve(
            make(solver, u),
            solver;
            maxiters = remaining,
            callback = cb,
            solver_defaults(solver, lower ./ s, upper ./ s, use_bounds, kwargs)...,
            kwargs...,
        )
        u = solution.u
        remaining = Int(maxiters) - monitor.iterations
        (monitor.stop === :stagnation && remaining > 0) || break
        h = recorder.history
        at = h === nothing || isempty(h.iteration) ? 0 : h.iteration[end]
        if use_restart!(monitor)
            h === nothing || push!(h.events, (; iteration = at, kind = :restart))
        elseif fallback !== nothing && solver !== fallback
            solver = fallback
            h === nothing || push!(h.events, (; iteration = at, kind = :switch))
        else
            break
        end
        recorder.segment += 1
    end
    h = recorder.history
    if monitor.stop in (:validation, :stagnation) && h !== nothing
        push!(
            h.events,
            (; iteration = isempty(h.iteration) ? 0 : h.iteration[end], kind = :stop),
        )
    end
    θ = u .* s
    keep_best === :validation && monitor.best !== nothing && (θ = monitor.best)
    retcode = something(stop_retcode(monitor.stop), Symbol(solution.retcode))

    return FitResult(problem, θ, retcode, solution; history = h)
end
