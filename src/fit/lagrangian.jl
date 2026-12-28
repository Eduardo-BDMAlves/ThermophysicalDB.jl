# The rounds of the augmented Lagrangian of a fit (see `constraints.jl`).

# The same problem with other constraints, or with the multipliers and the weight of a round.
with_constraints(p::FitProblem, constraints::Vector{FitConstraint}) =
    with_lagrangian(p, AugmentedLagrangian(constraints))
with_lagrangian(p::FitProblem, a::AugmentedLagrangian) =
    FitProblem(p.data, p.build, p.space, p.loss, p.deviation, p.penalty, p.balance, a)

"""
    constraint_violations(problem, θ) -> Vector

The relative violation `(value - target) / scale` of each constraint of `problem` at the free
parameters `θ`. A property without a value counts as a violation of 1.
"""
function constraint_violations(p::FitProblem, θ::AbstractVector{T}) where {T<:Real}
    constraints = p.lagrangian.constraints
    out = Vector{T}(undef, length(constraints))
    model = all(c -> c.parameter, constraints) ? nothing : build_model(p, θ)
    values = parameter_values(p.space, θ)
    for (k, c) in enumerate(constraints)
        x =
            model === nothing || c.parameter ? getproperty(values, Symbol(c.name)) :
            evaluate(model, c.name, c.at...; phase = c.phase)
        v = (x - c.target) / c.scale
        out[k] = isfinite(v) ? v : one(T)
    end
    return out
end

# The residuals of the constraints: half the sum of their squares is their part of the loss.
function constraint_residuals(p::FitProblem, θ::AbstractVector)
    a = p.lagrangian
    root = sqrt(a.weight)
    return root .* (constraint_violations(p, θ) .+ a.multipliers ./ a.weight)
end

# What the solvers minimize: the loss of the points and the terms of the constraints.
function augmented_objective(p::FitProblem, θ::AbstractVector; subset::Symbol = :train)
    f = objective(p, θ; subset)
    isempty(p.lagrangian) && return f
    return f + sum(abs2, constraint_residuals(p, θ)) / 2
end

function augmented_residuals(p::FitProblem, θ::AbstractVector; subset::Symbol = :train)
    r = fit_residuals(p, θ; subset)
    isempty(p.lagrangian) || append!(r, constraint_residuals(p, θ))
    return r
end

# A violation of 1 % costs as much as this many times the loss at the start; the violation where a
# constraint is met; the rounds; and the factor of the weight after a round that did not take the
# violation down to a quarter.
const CONSTRAINT_START = 1.0
const CONSTRAINT_TOLERANCE = 1.0e-6
const CONSTRAINT_ROUNDS = 12
const CONSTRAINT_GROWTH = 10.0

# The rounds of the augmented Lagrangian: `fit(problem)` is the first fit, `refit(problem, θ)` goes on
# from `θ` with new multipliers. The result is that of the problem where the fixed parameters are no
# variables any more, with exactly the values of the user, so that its statistics count only the free
# ones.
function constrained_fit(
    fit,
    refit,
    problem::FitProblem,
    θ0::Vector{Float64},
    subset::Symbol,
)
    constraints = problem.lagrangian.constraints
    f0 = objective(problem, θ0; subset)
    μ = 2 * CONSTRAINT_START * (isfinite(f0) ? max(f0, 1.0) : 1.0) / 0.01^2
    λ = zeros(length(constraints))
    previous = Inf
    result = fit(with_lagrangian(problem, AugmentedLagrangian(constraints, copy(λ), μ)))
    violations = constraint_violations(result.problem, result.θ)
    for round = 2:CONSTRAINT_ROUNDS
        worst = maximum(abs, violations)
        λ .+= μ .* violations
        worst <= CONSTRAINT_TOLERANCE && break
        worst > previous / 4 && (μ *= CONSTRAINT_GROWTH)
        previous = worst
        a = AugmentedLagrangian(constraints, copy(λ), μ)
        log_step("conditions, round $round: relative violation $(brief(worst))")
        next = refit(with_lagrangian(result.problem, a), result.θ)
        # read once: a check of `result.history` does not narrow it
        earlier, latest = result.history, next.history
        history =
            earlier === nothing || latest === nothing ? nothing :
            append_round(earlier, latest, 0)
        result = with_history(next, history)
        violations = constraint_violations(result.problem, result.θ)
    end
    met = maximum(abs, violations) <= CONSTRAINT_TOLERANCE
    met ||
        @warn "the fit does not meet its constraints: $(join(("$(c.name) (relative violation $(round(v; sigdigits = 2)))" for (c, v) in zip(constraints, violations) if abs(v) > CONSTRAINT_TOLERANCE), ", "))"
    rows = [
        (;
            name = c.name,
            kind = c.parameter ? :parameter : :property,
            target = c.target,
            value = c.target + v * c.scale,
            violation = v,
            multiplier = l,
        ) for (c, v, l) in zip(constraints, violations, λ)
    ]
    reduced, θ = without_fixed_values(result.problem, result.θ)
    return FitResult(
        reduced,
        θ,
        met ? result.retcode : :ConstraintViolation,
        result.solution;
        history = result.history,
        constraints = rows,
    )
end

# The problem and the vector of the parameters without the parameters that a constraint fixes: they
# keep the value of the constraint. The conditions on properties stay.
function without_fixed_values(p::FitProblem, θ::Vector{Float64})
    s = p.space
    names = parameter_names(s)
    targets =
        Dict(Symbol(c.name) => c.target for c in p.lagrangian.constraints if c.parameter)
    isempty(targets) && return p, θ
    specs = map(enumerate(names)) do (i, name)
        x = get(targets, name, s.initial[i])
        name => (x, min(s.lower[i], x), max(s.upper[i], x))
    end
    fixed = [n for (i, n) in enumerate(names) if s.fixed[i] || haskey(targets, n)]
    kept = [k for (k, n) in enumerate(free_names(s)) if !haskey(targets, n)]
    rest = filter(c -> !c.parameter, p.lagrangian.constraints)
    problem = FitProblem(
        p.data,
        p.build,
        ParameterSpace(specs; fixed),
        p.loss,
        p.deviation,
        p.penalty,
        p.balance,
        AugmentedLagrangian(rest),
    )
    return problem, θ[kept]
end

"""
    constraint_report(result) -> Vector{NamedTuple}

The constraints of the fit of a [`FitResult`](@ref) (the values of `fixed` and the `conditions` of
[`fit_plan`](@ref)): the `name`, the `kind` (`:parameter` or `:property`), the `target`, the `value` that
the search reached, the relative `violation` and the `multiplier` of Lagrange. The multiplier says what
a constraint costs: the loss of the points changes by about `-multiplier * δ` when the target rises by `δ`
times its size, so one near zero hardly changes the fit.
"""
constraint_report(r::FitResult) = r.constraints
