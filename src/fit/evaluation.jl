# One evaluation of the model of a fit gives everything that a solver asks at the same parameters: the loss,
# the residuals of the points, the loss of each group and the number of points without a value. The solvers
# asked for them one by one, each with a model of its own and every point calculated again.

"""
    FitEvaluation

What the model of the free parameters `θ` gives on the points of one subset: the `loss` (with the
constraints), the `residuals` (half the sum of their squares is the loss), the `group_losses` without
the balance and the number of points without a value of the model, `missing`. `deviations` are those of the
points times the square root of what they count, and `weights` those of the loss (`loss_weight`): the
sum of `weights .* deviations .^ 2 / 2` has the gradient of the loss, and is never below it for a
Huber loss (iteratively reweighted least squares).
"""
struct FitEvaluation
    θ::Vector{Float64}
    subset::Symbol
    loss::Float64
    residuals::Vector{Float64}
    deviations::Vector{Float64}
    weights::Vector{Float64}
    group_losses::Vector{Float64}
    missing::Int
    # the model, with the states that it solved for the points
    model::Any
end

function FitEvaluation(p::FitProblem, θ::Vector{Float64}, subset::Symbol)
    data = p.data
    model = build_model(p, θ)
    residuals = Vector{Float64}(undef, npoints(data, subset))
    deviations, weights = similar(residuals), similar(residuals)
    group_losses = zeros(length(data.groups))
    loss = 0.0
    lost = 0
    k = 0
    for (i, g) in enumerate(data.groups)
        range = subset_range(g, subset)
        n = length(range)
        n == 0 && continue
        estimated = Vector{Bool}(undef, n)
        calc = group_calculated(g, model, range, Float64; estimated)
        balance = isempty(p.balance) ? 1.0 : p.balance[i]
        spec = deviation_of(p.deviation, g.property)
        out = (; residuals, deviations, weights)
        total, missed = add_residuals!(out, k, p, g, range, calc, estimated, spec, balance)
        k += n
        lost += missed
        group_losses[i] = g.scale * (data.mean ? total / n : total)
        # (the order of the products of `group_loss`, for the same last digit)
        loss += balance * g.scale * (data.mean ? total / n : total)
    end
    if !isempty(p.lagrangian)
        extra = constraint_residuals(p, θ)
        loss += sum(abs2, extra) / 2
        append!(residuals, extra)
        append!(deviations, extra)
        append!(weights, ones(length(extra)))
    end
    return FitEvaluation(
        copy(θ),
        subset,
        loss,
        residuals,
        deviations,
        weights,
        group_losses,
        lost,
        model,
    )
end

# The residuals of the points of a group after the first `k`, the sum of their losses and how many have no
# value of the model. A function of its own, compiled for the loss of the problem.
function add_residuals!(out, k::Int, p, g, range, calc, estimated, spec, balance)
    n = length(range)
    factor = unit_factor(spec)
    c = balance * g.scale * (p.data.mean ? 1 / n : 1.0)
    weighted = !isempty(g.weights)
    total = 0.0
    lost = 0
    @inbounds for j = 1:n
        q = range[j]
        r = factor * deviation_value(spec.kind, g.y[q], calc[j], spec.alpha, spec.epsilon)
        spec.absolute_value && (r = abs(r))
        lost += estimated[j] || !isfinite(r)
        v = isnan(r) ? p.penalty : r
        w = weighted ? g.weights[q] : 1.0
        total += w * loss_value(p.loss, v)
        root = sqrt(c * w)
        out.residuals[k+j] = root * residual_value(p.loss, v)
        out.deviations[k+j] = root * v
        out.weights[k+j] = loss_weight(p.loss, v)
    end
    return total, lost
end

# The weight of a deviation `v` in the reweighted least squares: the derivative of its loss over `v`.
loss_weight(::SquaredLoss, v::Float64) = 1.0
loss_weight(l::HuberLoss, v::Float64) = abs(v) <= l.delta ? 1.0 : l.delta / abs(v)
function loss_weight(l::AbstractLoss, v::Float64)
    # (at zero both go to zero: the limit is taken next to it)
    x = abs(v) < 1.0e-8 ? 1.0e-8 : v
    return max(ForwardDiff.derivative(y -> loss_value(l, y), x) / x, 0.0)
end

"""
    keep_starts!(build, model)

Keep the bubble and dew points that the `model` of a fit solved, in the function `build` that makes its models, as
the starts of the solver for the same points at other parameters. The solver then stays on the branch of the
last solution, needs fewer tries, and loses fewer points between two steps. Nothing by default: a model without
iterative states has nothing to keep.

The starts change only at the parameters that a solver takes, never at a trial, so that the loss is
one function of the parameters in the search of a step.
"""
keep_starts!(build, model) = nothing

"""
    fresh_starts(problem)

The same problem without the starts of an earlier fit, so that a fit gives the same result each time.
"""
fresh_starts(p::FitProblem) = FitProblem(
    p.data,
    fresh_starts(p.build),
    p.space,
    p.loss,
    p.deviation,
    p.penalty,
    p.balance,
    p.lagrangian,
)
fresh_starts(build) = build
fresh_starts(r::ClapeyronRecipe) =
    ClapeyronRecipe(r.template, r.estimation, r.names, r.own, r.pairs, r.kept)

# The last evaluations of one problem, so that the solver, its history and the count of the points without a
# value share them.
const MEMO_LENGTH = 4

struct FitMemo
    last::Vector{FitEvaluation}
end

FitMemo() = FitMemo(FitEvaluation[])

# The evaluation at `θ` when it is one of the last ones, or `nothing`.
function known_evaluation(memo::FitMemo, θ::Vector{Float64}, subset::Symbol)
    k = findfirst(e -> e.subset === subset && e.θ == θ, memo.last)
    return k === nothing ? nothing : memo.last[k]
end

function evaluation!(
    memo::FitMemo,
    p::FitProblem,
    θ::Vector{Float64},
    subset::Symbol = :train,
)
    known = known_evaluation(memo, θ, subset)
    known === nothing || return known
    e = FitEvaluation(p, θ, subset)
    length(memo.last) >= MEMO_LENGTH && popfirst!(memo.last)
    push!(memo.last, e)
    return e
end
