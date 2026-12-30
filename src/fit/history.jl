# What happens during a fit: the history that a solver leaves (loss, gradient, step, parameters,
# the loss of each group), and the balance of the groups that is made from it.

"""
    FitHistory

The record of a fit, made by the callback of the solver (see [`fit_parameters`](@ref)): one entry
for each iteration of `iteration` (counted over the whole fit, restarts and rounds of the balance
included), in the vectors

  - `loss`: the loss that the solver minimizes (the balanced one, see `balance`);
  - `validation`: the loss of the validation points (`NaN` without them or when not recorded), the
    curve that tells an overfit from a fit that still improves;
  - `gradient_norm`: the norm of the gradient in the scaled parameters (`NaN` for a solver
    without gradient), the number that must go to zero at a minimum;
  - `step`: the length of the step of the line search (`NaN` for a solver that has none): a
    step that shrinks to nothing while the loss does not fall is a search that is stuck;
  - `round`: the round of the balance of the groups (0 is the fit without it);
  - `parameters`: the free parameters `θ` at each iteration (`names` says which is which);
  - `group_losses`: the loss of each group (the order of `groups`) at each iteration, before the
    balance, so that the groups can be compared with each other.

`events` lists what the fit did besides iterating, as `(iteration, kind)` with `kind` one of
`:restart` (the solver started again from where it was, with the memory of its steps erased),
`:switch` (it changed to the fallback solver) and `:stop` (the validation or the stagnation
ended it). `weights` has the balance of each round (one number for each group, the first round is
all ones), `sigma_measurement` and `sigma_model` the two parts of the scale of each group that
the balance used (see [`balance_report`](@ref)). [`plot_history`](@ref) draws it.
"""
struct FitHistory
    names::Tuple
    groups::Vector{Tuple{String,String,Symbol}}
    iteration::Vector{Int}
    round::Vector{Int}
    loss::Vector{Float64}
    validation::Vector{Float64}
    gradient_norm::Vector{Float64}
    step::Vector{Float64}
    parameters::Vector{Vector{Float64}}
    group_losses::Vector{Vector{Float64}}
    events::Vector{NamedTuple{(:iteration, :kind),Tuple{Int,Symbol}}}
    weights::Vector{Vector{Float64}}
    sigma_measurement::Vector{Vector{Float64}}
    sigma_model::Vector{Vector{Float64}}
end

function FitHistory(problem)
    return FitHistory(
        free_names(problem.space),
        [(g.property, g.phase, g.region) for g in problem.data.groups],
        Int[],
        Int[],
        Float64[],
        Float64[],
        Float64[],
        Float64[],
        Vector{Float64}[],
        Vector{Float64}[],
        NamedTuple{(:iteration, :kind),Tuple{Int,Symbol}}[],
        [ones(length(problem.data.groups))],
        [fill(NaN, length(problem.data.groups))],
        [fill(NaN, length(problem.data.groups))],
    )
end

Base.length(h::FitHistory) = length(h.iteration)

function Base.show(io::IO, h::FitHistory)
    kinds = [e.kind for e in h.events]
    print(
        io,
        "FitHistory(",
        length(h),
        " iterations, ",
        length(h.weights) - 1,
        " rounds of balance",
        isempty(kinds) ? "" : string(", events: ", join(kinds, ", ")),
        ")",
    )
end

# The history of a later round appended to the one of the rounds before: the iterations go on
# counting and the entries are marked with the round.
function append_round(a::FitHistory, b::FitHistory, round::Int)
    offset = isempty(a.iteration) ? 0 : a.iteration[end] + 1
    return FitHistory(
        a.names,
        a.groups,
        vcat(a.iteration, b.iteration .+ offset),
        vcat(a.round, fill(round, length(b))),
        vcat(a.loss, b.loss),
        vcat(a.validation, b.validation),
        vcat(a.gradient_norm, b.gradient_norm),
        vcat(a.step, b.step),
        vcat(a.parameters, b.parameters),
        vcat(a.group_losses, b.group_losses),
        vcat(
            a.events,
            [(; iteration = e.iteration + offset, kind = e.kind) for e in b.events],
        ),
        a.weights,
        a.sigma_measurement,
        a.sigma_model,
    )
end

# The same history with the balance of one more round.
function with_round(h::FitHistory, weights, sigma_measurement, sigma_model)
    return FitHistory(
        h.names,
        h.groups,
        h.iteration,
        h.round,
        h.loss,
        h.validation,
        h.gradient_norm,
        h.step,
        h.parameters,
        h.group_losses,
        h.events,
        vcat(h.weights, [weights]),
        vcat(h.sigma_measurement, [sigma_measurement]),
        vcat(h.sigma_model, [sigma_model]),
    )
end

# ----------------------------------------------------------------------------------
# The constants of the balance of the groups
# ----------------------------------------------------------------------------------

# A group with fewer points than this has no estimate of how far the model is from the data:
# the scale of the group comes from the uncertainty of its measurements alone.
const BALANCE_MIN_POINTS = 10

# The largest ratio between the weights of two groups that the balance allows by itself.
const BALANCE_AUTOMATIC_RATIO = 1.0e4

# The smallest scale (relative) that a group can have: 0.01 % is below the best density of the
# literature, and keeps a group with a very small uncertainty from taking the whole fit.
const BALANCE_SIGMA_FLOOR = 1.0e-4
