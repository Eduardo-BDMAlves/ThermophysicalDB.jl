# The balance of the groups of a fit: how much each property and phase counts in the loss, made
# from the uncertainty of the measurements and from how far the model is from the data.

# ----------------------------------------------------------------------------------
# The balance of the groups
# ----------------------------------------------------------------------------------

"""
    group_scales(problem, θ; subset = :train) -> NamedTuple

The two parts of the relative scale of each group (`σ²` of its points) that the balance of
[`fit_parameters`](@ref) uses, at the parameters `θ`:

  - `measurement`: the standard uncertainty of the measurements, the median of the relative
    uncertainty of the points divided by `k = 2` (`NaN` when the data have none);
  - `model`: how far the model is from the data, `1.4826` times the median of `|log(calculated /
    measured)|`, or of the deviation `:asinh` of [`DeviationSpec`](@ref) for a property that can change
    sign (`NaN` for a group with fewer than $BALANCE_MIN_POINTS points, where it would be an estimate of a
    handful of numbers).

The median of the absolute value is a robust scale: a few outliers do not change it, and, being
taken from the logarithm, a deviation of `+20 %` and one of `-20 %` weigh the same. It keeps the
offset of the model (a model that is `20 %` high everywhere has a model scale of about `0.2`),
which the spread around the median would hide.
"""
function group_scales(p::FitProblem, θ::AbstractVector{<:Real}; subset::Symbol = :train)
    model = build_model(p, θ)
    n = length(p.data.groups)
    measurement = fill(NaN, n)
    modelled = fill(NaN, n)
    for (i, g) in enumerate(p.data.groups)
        range = subset_range(g, subset)
        isempty(range) && continue
        known = filter(isfinite, g.uncertainty[range])
        isempty(known) || (measurement[i] = median!(known) / 2)
        length(range) >= BALANCE_MIN_POINTS || continue
        calc = group_calculated(g, model, range, Float64)
        logs = Float64[]
        # a property that changes sign has no logarithm
        signed = !positive_property(g.property)
        spec = with_scale(DeviationSpec(:asinh), g.y)
        for (j, c) in zip(range, calc)
            y = g.y[j]
            (isfinite(c) && isfinite(y)) || continue
            if signed
                push!(logs, abs(deviation_value(spec, y, c)))
            elseif y != 0
                push!(logs, c > 0 && y > 0 ? abs(log(c / y)) : abs((c - y) / y))
            end
        end
        length(logs) >= BALANCE_MIN_POINTS && (modelled[i] = 1.4826 * median!(logs))
    end
    return (; measurement, model = modelled)
end

# The balance that the scales ask for: `1 / σ²` of each group, with `σ² = u² + s²` (`u` the
# measurement part, `s` the model part, either one when the other is missing), at least the floor,
# normalized to a geometric mean of 1 after being kept within `[1/sqrt(R), sqrt(R)]`, so that the
# weights of two groups are at most a factor `R` apart. A group with no scale at all keeps 1.
#
# With the number of points of each group (`counts`), a group of fewer than `BALANCE_MIN_POINTS` has a
# limit: it has no `s`, so its `σ` is too small and its weight would be the largest of all. It counts at most as
# the mean group (1), and its weight is then its share of `BALANCE_MIN_POINTS`: 4 points of 10 count at most 0.4.
function balance_target(scales, ratio::Real, counts = nothing)
    n = length(scales.measurement)
    sigma = fill(NaN, n)
    for i = 1:n
        u, s = scales.measurement[i], scales.model[i]
        parts = (isfinite(u) ? u^2 : 0.0) + (isfinite(s) ? s^2 : 0.0)
        (isfinite(u) || isfinite(s)) && (sigma[i] = max(sqrt(parts), BALANCE_SIGMA_FLOOR))
    end
    known = findall(isfinite, sigma)
    target = ones(n)
    isempty(known) && return target
    logs = -2 .* log.(sigma[known])
    centre = sum(logs) / length(logs)
    half = log(ratio) / 2
    # Clamped to [1/sqrt(R), sqrt(R)] and normalized again, so that the geometric mean is 1.
    clamped = clamp.(logs .- centre, -half, half)
    target[known] .= exp.(clamped .- sum(clamped) / length(clamped))
    return counts === nothing ? target : limit_small_groups!(target, counts)
end

# The limit of the groups with few points. The other weights stay as they are; with no larger group to compare with, all do.
function limit_small_groups!(target, counts)
    any(>=(BALANCE_MIN_POINTS), counts) || return target
    for (i, c) in enumerate(counts)
        c < BALANCE_MIN_POINTS || continue
        target[i] = min(target[i], 1.0) * max(c, 1) / BALANCE_MIN_POINTS
    end
    return target
end

# The rounds of the balance, the same for every fit: the scales of the groups at the last result
# (`target(result)` gives the weights they ask for and the scales), mixed with the weights so far
# in the logarithm by `damping`, and the fit again with them (`refit(result, weights, scales, round)`).
function run_balance(
    refit,
    result,
    groups::Vector{FitGroup};
    rounds::Int,
    damping::Float64,
    target,
)
    rounds >= 1 || throw(ArgumentError("balance_rounds must be at least 1, got $rounds"))
    0 < damping <= 1 || throw(ArgumentError("balance_damping is in (0, 1], got $damping"))
    weights = ones(length(groups))
    for round = 1:rounds
        log_step("balance of the groups, round $round of $rounds")
        wanted, scales = target(result)
        earlier, before = weights, result
        weights = exp.((1 - damping) .* log.(weights) .+ damping .* log.(wanted))
        log_weights(groups, weights, earlier, scales)
        result = refit(result, weights, scales, round)
        log_round(before, result, round)
    end
    return result
end

# The box of a round of the balance from the history of the last two rounds: in each round, the
# parameters of the evaluations whose loss is within `HISTORY_TOLERANCE` (relative) of the best of
# that round (the losses of two rounds have different weights, so each is compared with its own
# best), their hull widened by `HISTORY_MARGIN` of its width on each side, never narrower than
# `HISTORY_FLOOR` of the bounds of the problem (or of the value, for an unbounded parameter), and
# inside those bounds.
const HISTORY_ROUNDS = 2
const HISTORY_TOLERANCE = 0.05
const HISTORY_MARGIN = 0.5
const HISTORY_FLOOR = 0.05
# a parameter within this fraction of the width of the box from one of its sides is at that side
const HISTORY_SIDE = 1.0e-6

function history_box(
    h::FitHistory,
    θ::AbstractVector,
    lower::AbstractVector,
    upper::AbstractVector,
)
    isempty(h.round) && return nothing
    n = length(θ)
    lo, hi = Vector{Float64}(θ), Vector{Float64}(θ)
    newest = maximum(h.round)
    for r = max(newest-HISTORY_ROUNDS+1, 0):newest
        best = Inf
        for i in eachindex(h.round)
            h.round[i] == r && isfinite(h.loss[i]) && (best = min(best, h.loss[i]))
        end
        isfinite(best) || continue
        limit = best + HISTORY_TOLERANCE * abs(best)
        for i in eachindex(h.round)
            (h.round[i] == r && h.loss[i] <= limit) || continue
            x = h.parameters[i]
            length(x) == n || continue
            for j = 1:n
                isfinite(x[j]) || continue
                lo[j] = min(lo[j], x[j])
                hi[j] = max(hi[j], x[j])
            end
        end
    end
    for j = 1:n
        span = upper[j] - lower[j]
        floor = HISTORY_FLOOR * (isfinite(span) ? span : max(abs(θ[j]), 1.0e-3))
        width = max(hi[j] - lo[j], floor)
        centre = (lo[j] + hi[j]) / 2
        half = (1 + 2HISTORY_MARGIN) * width / 2
        lo[j] = max(lower[j], min(centre - half, θ[j]))
        hi[j] = min(upper[j], max(centre + half, θ[j]))
    end
    return lo, hi
end

# The ratio of the option `balance_ratio`.
function balance_ratio_of(ratio)
    ratio === :auto && return BALANCE_AUTOMATIC_RATIO
    (ratio isa Real && ratio > 1) || throw(
        ArgumentError(
            "balance_ratio is :auto or a number larger than 1, got $(repr(ratio))",
        ),
    )
    return Float64(ratio)
end

# A group in a round of the balance.
const BalanceRow = NamedTuple{
    (:round, :property, :phase, :region, :n, :weight, :sigma_measurement, :sigma_model),
    Tuple{Int,String,String,Symbol,Int,Float64,Float64,Float64},
}

"""
    balance_report(result) -> Vector{NamedTuple}

The balance of the groups that [`fit_parameters`](@ref) (a [`FitResult`](@ref)), [`fit_departure`](@ref) or
[`fit_helmholtz`](@ref) used in each round (`balance = :auto`): for
each round and group, the `property`, the `phase`, the `region`, the number of training points `n`, the `weight`
(the multiplier that the balance put on the loss of the group, a geometric mean of 1 over
the groups before the limit of those with few points; round 0 is the fit without balance) and the two parts of the scale it came from,
`sigma_measurement` and `sigma_model` (relative, see [`group_scales`](@ref); `NaN` when a part
was not available). The multipliers of `fit_data(...; group_weights = ...)` are on top of the
balance and are not in this table.
"""
function balance_report(r::FitResult)
    h = r.history
    h === nothing && throw(ArgumentError("this result has no history of the fit"))
    rows = BalanceRow[]
    for k in eachindex(h.weights), (i, (property, phase, region)) in enumerate(h.groups)
        group = r.problem.data.groups[i]
        push!(
            rows,
            (;
                round = k - 1,
                property,
                phase,
                region,
                n = length(subset_range(group, :train)),
                weight = h.weights[k][i],
                sigma_measurement = h.sigma_measurement[k][i],
                sigma_model = h.sigma_model[k][i],
            ),
        )
    end
    return rows
end

# The losses of each group (before the balance, but with the multipliers of the groups) at `θ`.
function group_loss_vector(p::FitProblem, θ::AbstractVector{<:Real}, subset::Symbol)
    model = build_model(p, θ)
    return [
        group_loss(
            g,
            model,
            p.loss,
            subset_range(g, subset),
            deviation_of(p.deviation, g),
            p.penalty,
            p.data.mean,
            Float64,
        ) for g in p.data.groups
    ]
end

"""
    with_balance(problem, weights) -> FitProblem

The same problem with `weights` (one number for each group) multiplying the loss of the groups,
over the multipliers of the data. [`fit_parameters`](@ref) does it by itself with `balance = :auto`.
"""
function with_balance(p::FitProblem, weights::AbstractVector{<:Real})
    length(weights) == length(p.data.groups) || throw(
        DimensionMismatch(
            "$(length(weights)) weights for $(length(p.data.groups)) groups of the data",
        ),
    )
    return FitProblem(
        p.data,
        p.build,
        p.space,
        p.loss,
        p.deviation,
        p.penalty,
        Vector{Float64}(weights),
        p.lagrangian,
    )
end
