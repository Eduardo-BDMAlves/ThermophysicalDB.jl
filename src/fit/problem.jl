# The parameters of a fit and the problem that puts the data, the model and the parameters
# together. The optimizers (an extension) only see a plain vector of the free parameters, its
# bounds and the function `objective`.

"""
    ParameterSpace(; name = initial, name = (initial, lower, upper), ...)

The parameters of a model for a fit, in the order given: the initial value of each one, and its
bounds. A number is a parameter without bounds; a tuple `(initial, lower, upper)` has them
(`lower < upper`, and the initial value inside). `fixed` names the parameters that the fit does
not change (they stay at the initial value, and the optimizers do not see them), which is the
way to fit only some of them: fitting all the parameters of an equation of state to the density
of one liquid does not determine them (see the identifiability in the statistics of the fit).

    space = ParameterSpace(
        segment = (2.0, 1.0, 5.0),
        sigma = (3.5, 2.5, 4.5),
        epsilon = (180.0, 100.0, 400.0),
        epsilon_assoc = (2500.0, 1000.0, 4000.0);
        fixed = (:epsilon_assoc,),
    )

The names can also be made by a program, as a vector of pairs (the coefficients of a polynomial
whose degree the user chooses, say):
`ParameterSpace([Symbol("a", i) => (0.0, -1.0, 1.0) for i in 0:2]; fixed = ())`.

[`free_initial`](@ref), [`free_lower`](@ref) and [`free_upper`](@ref) give the vectors of the free
parameters, and [`parameter_values`](@ref) turns such a vector into a `NamedTuple` of all the
parameters, which is what the function that builds the model of a [`FitProblem`](@ref) receives.
"""
struct ParameterSpace{N,names}
    initial::NTuple{N,Float64}
    lower::NTuple{N,Float64}
    upper::NTuple{N,Float64}
    fixed::NTuple{N,Bool}
    # The position of each parameter among the free ones; 0 for a fixed one.
    free_index::NTuple{N,Int}
end

ParameterSpace(first::Pair, rest::Pair...; fixed = ()) =
    ParameterSpace([first, rest...]; fixed)

function ParameterSpace(pairs::AbstractVector{<:Pair}; fixed = ())
    names = Tuple(Symbol(first(p)) for p in pairs)
    allunique(names) ||
        throw(ArgumentError("the names of the parameters must be different"))
    return ParameterSpace(; fixed, NamedTuple{names}(Tuple(last(p) for p in pairs))...)
end

function ParameterSpace(; fixed = (), kwargs...)
    names = keys(kwargs)
    isempty(names) && throw(ArgumentError("a parameter space needs at least one parameter"))
    fixed_names = fixed isa Symbol ? (fixed,) : Tuple(Symbol.(fixed))
    for f in fixed_names
        f in names || throw(
            ArgumentError(
                "the fixed parameter $(repr(f)) is not one of $(join(repr.(names), ", "))",
            ),
        )
    end
    initial = Float64[]
    lower = Float64[]
    upper = Float64[]
    for (name, spec) in pairs(kwargs)
        x0, lo, hi = if spec isa Real
            Float64(spec), -Inf, Inf
        elseif spec isa Tuple && length(spec) == 3 && all(x -> x isa Real, spec)
            Float64.(spec)
        else
            throw(
                ArgumentError(
                    "the parameter $(repr(name)) is a number or a tuple (initial, lower, upper), got $(repr(spec))",
                ),
            )
        end
        isfinite(x0) ||
            throw(ArgumentError("the initial value of $(repr(name)) must be finite"))
        lo < hi || throw(
            ArgumentError("the bounds of $(repr(name)) need lower < upper, got ($lo, $hi)"),
        )
        lo <= x0 <= hi || throw(
            ArgumentError(
                "the initial value of $(repr(name)) is $x0, outside its bounds ($lo, $hi)",
            ),
        )
        push!(initial, x0)
        push!(lower, lo)
        push!(upper, hi)
    end
    is_fixed = Tuple(n in fixed_names for n in names)
    all(is_fixed) &&
        throw(ArgumentError("all the parameters are fixed: there is nothing to fit"))
    position = 0
    free_index = Tuple(is_fixed[i] ? 0 : (position += 1) for i in eachindex(names))
    N = length(names)
    return ParameterSpace{N,names}(
        Tuple(initial),
        Tuple(lower),
        Tuple(upper),
        is_fixed,
        free_index,
    )
end

parameter_names(::ParameterSpace{N,names}) where {N,names} = names

"""
    free_names(space) -> Tuple{Vararg{Symbol}}

The names of the parameters that the fit changes, in the order of the vector of
[`free_initial`](@ref).
"""
free_names(s::ParameterSpace) =
    Tuple(n for (n, f) in zip(parameter_names(s), s.fixed) if !f)

nfree(s::ParameterSpace) = count(!, s.fixed)

_free(values::NTuple, s::ParameterSpace) =
    collect(v for (v, f) in zip(values, s.fixed) if !f)

"""
    free_initial(space) -> Vector{Float64}

The initial values of the free parameters, as the vector that an optimizer starts from (the
order is that of [`free_names`](@ref)).
"""
free_initial(s::ParameterSpace) = _free(s.initial, s)

"""
    free_lower(space) -> Vector{Float64}

The lower bounds of the free parameters (`-Inf` for a parameter without a lower bound), in the
order of [`free_names`](@ref).
"""
free_lower(s::ParameterSpace) = _free(s.lower, s)

"""
    free_upper(space) -> Vector{Float64}

The upper bounds of the free parameters (`Inf` for a parameter without an upper bound), in the
order of [`free_names`](@ref).
"""
free_upper(s::ParameterSpace) = _free(s.upper, s)

"""
    parameter_values(space, θ) -> NamedTuple

All the parameters as a `NamedTuple`: the values of the vector `θ` of the free parameters, and
the initial value for the fixed ones. The element type of the result is the one of `θ` (a dual
number when the loss is differentiated).
"""
function parameter_values(
    s::ParameterSpace{N,names},
    θ::AbstractVector{T},
) where {N,names,T<:Real}
    length(θ) == nfree(s) || throw(
        DimensionMismatch(
            "the vector has $(length(θ)) values and there are $(nfree(s)) free parameters",
        ),
    )
    values =
        ntuple(i -> s.free_index[i] == 0 ? T(s.initial[i]) : θ[s.free_index[i]], Val(N))
    return NamedTuple{names}(values)
end

function Base.show(io::IO, s::ParameterSpace)
    print(io, "ParameterSpace(")
    for (i, n) in enumerate(parameter_names(s))
        i > 1 && print(io, ", ")
        print(io, n, " = ", s.initial[i])
        isfinite(s.lower[i]) || isfinite(s.upper[i]) ?
        print(io, " in [", s.lower[i], ", ", s.upper[i], "]") : nothing
        s.fixed[i] && print(io, " (fixed)")
    end
    print(io, ")")
end

"""
    FitProblem(data, build, space; loss = HuberLoss(), deviation = PropertyDeviations(),
               penalty = 1e3)

A fit: the points ([`fit_data`](@ref)), the function `build` that makes a model from the
parameters, and the parameters ([`ParameterSpace`](@ref)). `build(p)` receives a `NamedTuple` with
every parameter (see [`parameter_values`](@ref)) and returns an [`AbstractModel`](@ref); it must
accept numbers of any element type, because the optimizers differentiate through it with dual
numbers. For a model that keeps its parameters in arrays, build the arrays with the element type
of the parameters (`[p.segment]`, not `Float64[...]`).

`deviation` is how the difference between a measured and a calculated value is taken, one for every
property or one for each ([`PropertyDeviations`](@ref)), and `loss` how much it counts.

[`objective`](@ref) is the loss that an optimizer minimizes, on the training points by default.
"""
struct FitProblem{B,L<:AbstractLoss,S<:ParameterSpace}
    data::FitData
    build::B
    space::S
    loss::L
    deviation::PropertyDeviations
    penalty::Float64
    # The balance of the groups (one number for each; empty is 1), set by `fit_parameters` with
    # `balance = :auto`, see `with_balance`.
    balance::Vector{Float64}
    # The equality constraints with their multipliers (none by default), see `AugmentedLagrangian`.
    lagrangian::AugmentedLagrangian
end

FitProblem(
    data,
    build,
    space,
    loss,
    deviation,
    penalty::Float64,
    balance::Vector{Float64},
) = FitProblem(data, build, space, loss, deviation, penalty, balance, AugmentedLagrangian())

FitProblem(
    data::FitData,
    build,
    space::ParameterSpace;
    loss::AbstractLoss = HuberLoss(),
    deviation = PropertyDeviations(),
    penalty::Real = 1.0e3,
) = FitProblem(
    data,
    build,
    space,
    loss,
    property_deviations(deviation),
    Float64(penalty),
    Float64[],
)

FitProblem(data, build, space, loss, deviation, penalty::Float64) =
    FitProblem(data, build, space, loss, deviation, penalty, Float64[])

function Base.show(io::IO, p::FitProblem)
    print(io, "FitProblem(", p.data, "; ", p.space, ")")
end

"""
    build_model(problem, θ) -> AbstractModel

The model that `problem` builds for the free parameters `θ`.
"""
function build_model(p::FitProblem, θ::AbstractVector{<:Real})
    m = p.build(parameter_values(p.space, θ))
    m isa AbstractModel || throw(
        ArgumentError(
            "the function that builds the model returned a $(typeof(m)), not an AbstractModel",
        ),
    )
    return m
end

"""
    objective(problem, θ; subset = :train) -> Real

The loss of the model of the free parameters `θ` on the points of `subset` (see
[`fit_loss`](@ref)); the element type of the result is the one of `θ`. This is the function that
the optimizers minimize; the validation and the test are evaluated with `subset = :validation`
and `:test`.
"""
function objective(
    p::FitProblem,
    θ::AbstractVector{T};
    subset::Symbol = :train,
) where {T<:Real}
    return fit_loss(
        p.data,
        build_model(p, θ);
        loss = p.loss,
        subset,
        deviation = p.deviation,
        penalty = p.penalty,
        T,
        balance = p.balance,
    )
end

"""
    subset_losses(problem, θ) -> NamedTuple

The loss of the parameters `θ` in the training, validation and test points, `(; train,
validation, test)`; `nothing` for a subset without points.
"""
function subset_losses(p::FitProblem, θ::AbstractVector{<:Real})
    value(s) = npoints(p.data, s) == 0 ? nothing : objective(p, θ; subset = s)
    return (; train = value(:train), validation = value(:validation), test = value(:test))
end

# ----------------------------------------------------------------------------------
# The result of a fit and the function that runs it (the optimizers are in an extension)
# ----------------------------------------------------------------------------------

"""
    FitResult

What [`fit_parameters`](@ref) returns: the `problem`, the vector `θ` of the free parameters, the
`parameters` as a `NamedTuple` (the fixed ones included), the `losses` of the training,
validation and test points (`nothing` for a subset without points), the `retcode` of the
optimizer (a `Symbol`, `:Success` when it converged) and the `solution` that the optimizer
returned. [`build_model`](@ref) of the problem and `θ` gives the fitted model. `history` is the
[`FitHistory`](@ref) that the fit recorded (`nothing` when the backend does not record one); with
`balance = :auto` the `problem` is the one with the final balance of the groups.
"""
struct FitResult{P<:FitProblem,N<:NamedTuple,L<:NamedTuple,M<:AbstractModel,F}
    problem::P
    θ::Vector{Float64}
    parameters::N
    losses::L
    retcode::Symbol
    solution::Any
    history::Union{Nothing,FitHistory}
    model::M
    callable::F
    # what each constraint reached (see `constraint_report`)
    constraints::Vector{NamedTuple}
end

function FitResult(
    problem::FitProblem,
    θ::AbstractVector,
    retcode::Symbol,
    solution;
    history::Union{Nothing,FitHistory} = nothing,
    constraints::Vector = NamedTuple[],
)
    θ = Vector{Float64}(θ)
    model = build_model(problem, θ)       # built once: `result(p, T)` and `build_model` reuse it
    return FitResult(
        problem,
        θ,
        parameter_values(problem.space, θ),
        subset_losses(problem, θ),
        retcode,
        solution,
        history,
        model,
        default_function(problem, model),
        convert(Vector{NamedTuple}, constraints),
    )
end

# The same result with another history (the model and the losses are not evaluated again).
with_history(r::FitResult, history::Union{Nothing,FitHistory}) = FitResult(
    r.problem,
    r.θ,
    r.parameters,
    r.losses,
    r.retcode,
    r.solution,
    history,
    r.model,
    r.callable,
    r.constraints,
)

"""
    build_model(result) -> AbstractModel

The fitted model of a [`FitResult`](@ref).
"""
build_model(r::FitResult) = r.model

Base.show(io::IO, r::FitResult) =
    print(io, "FitResult(", r.retcode, ", ", r.parameters, ")")

"""
    group_report(problem, θ; subset = :train) -> Vector{NamedTuple}
    group_report(problem, model; subset = :train)
    group_report(result::FitResult; subset = :train)

How the model of the parameters `θ` does in each group (property and phase) of the data: its
`region` (`:near_critical` for the points near the critical point, `:all` for the others), the number of points `n`, the `weight` that the balance of the groups gave it (1 without it, see
`balance` in [`fit_parameters`](@ref)), the `loss` of the group (the term it adds to
[`objective`](@ref)), the mean
deviation `bias` (signed: an offset of the model), the root mean square `rms`, the mean absolute deviation `mean_abs`, the
largest one `max_abs` and the number of points where the model gives no value (`missing`), in the
unit of the deviation of the problem (percent by default). `estimated` counts the points where the
model has no value but an estimate of it (a bubble or a dew point outside its phase envelope, see
[`evaluate_near!`](@ref)): the loss takes the estimate, the statistics leave those points out and
`missing` counts them. The total loss hides how a fit shares
the error among the properties: a fit of two properties can lower the total and make one of them
worse, and this is where it shows. Compare the parameters of the literature with the fitted ones:

```julia
group_report(problem, free_initial(problem.space))   # where the fit started
group_report(result)                                  # where it ended
```
"""
function group_report(p::FitProblem, model::AbstractModel; subset::Symbol = :train)
    return map(enumerate(p.data.groups)) do (i, g)
        range = subset_range(g, subset)
        n = length(range)
        balance = isempty(p.balance) ? 1.0 : p.balance[i]
        n == 0 && return (;
            property = g.property,
            phase = g.phase,
            region = g.region,
            n,
            weight = balance,
            loss = NaN,
            bias = NaN,
            rms = NaN,
            mean_abs = NaN,
            max_abs = NaN,
            missing = 0,
            estimated = 0,
        )
        estimated = Vector{Bool}(undef, n)
        calc = group_calculated(g, model, range, Float64; estimated)
        spec = deviation_of(p.deviation, g)
        dev = deviation!(Vector{Float64}(undef, n), view(g.y, range), calc, spec)
        dev[estimated] .= NaN     # the statistics are those of the values of the model
        finite = filter(isfinite, dev)
        k = length(finite)
        (;
            property = g.property,
            phase = g.phase,
            region = g.region,
            n,
            weight = balance,
            loss = group_loss(
                g,
                model,
                p.loss,
                range,
                spec,
                p.penalty,
                p.data.mean,
                Float64,
                balance,
            ),
            bias = k == 0 ? NaN : sum(finite) / k,
            rms = k == 0 ? NaN : sqrt(sum(abs2, finite) / k),
            mean_abs = k == 0 ? NaN : sum(abs, finite) / k,
            max_abs = k == 0 ? NaN : maximum(abs, finite),
            missing = n - k,
            estimated = count(estimated),
        )
    end
end

function group_report(p::FitProblem, θ::AbstractVector{<:Real}; subset::Symbol = :train)
    return group_report(p, build_model(p, θ); subset)
end

group_report(r::FitResult; subset::Symbol = :train) = group_report(r.problem, r.θ; subset)

"""
    bound_report(problem, θ) -> Vector{NamedTuple}
    bound_report(result::FitResult)

Where each free parameter is in its bounds: `name`, `value`, `lower`, `upper` and `status`, which
is `:lower` or `:upper` when the value is within `1e-3` of the width of the bounds from that
bound, and `:inside` otherwise (also without finite bounds). A parameter at a bound is a sign
that the data want more than the bounds allow, or that the model is being forced to a compromise
that the parameter alone cannot give. [`fit_parameters`](@ref) warns when it happens.
"""
function bound_report(p::FitProblem, θ::AbstractVector{<:Real})
    names, lo, hi = free_names(p.space), free_lower(p.space), free_upper(p.space)
    return map(eachindex(θ)) do i
        span = hi[i] - lo[i]
        tol = isfinite(span) ? 1.0e-3 * span : NaN
        status = if !isfinite(tol)
            :inside
        elseif θ[i] - lo[i] <= tol
            :lower
        elseif hi[i] - θ[i] <= tol
            :upper
        else
            :inside
        end
        (; name = names[i], value = Float64(θ[i]), lower = lo[i], upper = hi[i], status)
    end
end

bound_report(r::FitResult) = bound_report(r.problem, r.θ)

"""
    point_loss(problem, group) -> Function
    point_loss(problem, property) -> Function

The loss of one point of a group of the data ([`FitGroup`](@ref ThermophysicalDB.FitGroup)), or of the first group of `property`, as a function `(calculated, measured) -> loss` of the values in SI: the
deviation of [`FitProblem`](@ref)`.deviation`, the loss of the problem, and the `penalty` for a
value that the model does not give (`NaN`). It is what [`objective`](@ref) adds up point by
point, in the form that the estimation of other packages (the `EstimationData` of Clapeyron)
takes, so that a backend that is not ours minimizes the same function.
"""
function point_loss(p::FitProblem, property::AbstractString)
    k = findfirst(g -> g.property == property, p.data.groups)
    k === nothing && throw(ArgumentError("the problem has no points of $(repr(property))"))
    return point_loss(p, p.data.groups[k])
end

function point_loss(p::FitProblem, g::FitGroup)
    spec, loss, penalty = deviation_of(p.deviation, g), p.loss, p.penalty
    factor = unit_factor(spec)
    return function (calculated, measured)
        r = factor * deviation_value(spec, measured, calculated)
        spec.absolute_value && (r = abs(r))
        return loss_value(loss, isnan(r) ? penalty : r)
    end
end

"""
    fit_parameters(problem; backend = :optimization, balance = :auto, kwargs...) -> FitResult

Fit the free parameters of `problem` ([`FitProblem`](@ref)) by minimizing [`objective`](@ref).
The fit warns when a parameter ends at a bound of the [`ParameterSpace`](@ref) (see
[`bound_report`](@ref)); [`group_report`](@ref) shows how the result is shared among the properties.
`backend` chooses who runs the minimization; the problem, the parameters, the bounds, the split
of the data and the [`FitResult`](@ref) are the same for all of them, and the other keywords
are those of the backend:

  - `:optimization` (default): the solvers of [Optimization.jl](https://docs.sciml.ai/Optimization/stable/),
    with automatic differentiation through the whole model. Without `optimizer` the default chain of
    solvers runs (`optimizer = :robust`, below); a solver given as `optimizer` runs alone.
    Keywords: `optimizer`, `ad`, `subset`, `bounds`, `initial`, `maxiters`, the ones of the
    history and of the search (below) and the ones of `Optimization.solve`.
  - `:least_squares`: a damped Gauss-Newton search (Levenberg-Marquardt) for a model whose
    derivatives in the parameters are known exactly, the departure functions of
    [`departure_problem`](@ref); see below.
  - `:clapeyron`: the estimation of Clapeyron.jl (`EstimationData`, `EstimationProblem`) for a
    problem of a [`ClapeyronModel`](@ref), with a solver of your choice and no Optimization.jl;
    loaded with `using Clapeyron`. Keywords: `solver`, `subset`, `bounds`, `initial`.

# The balance of the groups

A fit of several properties adds one loss for each group (a property in a phase), and the sum
only says something useful if the groups count in a way that makes sense: a property that the
model describes to 0.1 % and one that it describes to 5 % do not carry the same information, and a
fit that adds them with the same weight is led by whichever has the larger deviations. With
`balance = :auto` (the default) the weights of the groups are made from the data and from the fit itself,
by reweighting (the iteratively reweighted least squares of statistics). `balance = :none` fits once, with
the same weight for every group; it is also what a problem that already has its weights
([`with_balance`](@ref)) and a fit of one group do. The steps are:

 1. The fit runs without balance (round 0). This is the warm start: the balance is only
    estimated at parameters that are already reasonable, so that a bad initial guess cannot make a
    group take the fit by being badly described at first.
 2. The scale of each group is `σ² = u² + s²` ([`group_scales`](@ref)): `u` is the standard
    uncertainty of its measurements (the median relative uncertainty over `k = 2`, so that the
    uncertainties of different properties become comparable as fractions of their values: 3 % of a
    heat capacity and 0.05 % of a density are on the same footing), and `s` is how far the model is
    from the data (`1.4826` times the median of `|log(calculated / measured)|`, robust to
    outliers). A group with fewer than $BALANCE_MIN_POINTS points has no `s`: it is weighted by the uncertainty of its
    measurements alone. `σ` is never smaller than $(BALANCE_SIGMA_FLOOR * 100) % (the floor).
 3. The weight of a group is `1 / σ²` over the geometric mean of all of them, so that the groups
    that the model describes best, and measured with the smallest uncertainty, count more. The
    ratio of the weights of two groups is kept below `balance_ratio` (`:auto` is $(BALANCE_AUTOMATIC_RATIO), a
    safety limit that rarely acts; give a number to bound it, `10` lets the best group count at
    most ten times the worst). A group with fewer than $BALANCE_MIN_POINTS points counts at most as the mean
    group, times its share of $BALANCE_MIN_POINTS points (4 points aim at 0.4 or less): without an `s` its
    weight would be the largest of all, and a handful of points would lead the fit.
 4. The new weight is mixed with the old one in the logarithm (`balance_damping`, `0.5` by default,
    `1` takes the new one whole) and the fit runs again from the last parameters. There are
    `balance_rounds` rounds (`3` by default). `maxiters` bounds each round.

The weights that you give to the properties (`group_weights` of [`fit_data`](@ref)) stay on top:
they multiply the balance, so a property that you ask to count more always counts more than the
balance alone would give. [`balance_report`](@ref) lists the weights and the scales of each round,
and `group_report(result)` has the final `weight` of each group. The balance has a cost that is worth
knowing: the properties that the model fits best dominate, and a bad model of one property makes
it count less, which is what a fit with uncertainties does, but it can hide a deficiency of the
model that the plain sum would show; compare the `group_report` with and without it.

# The default solver

With `optimizer = :robust` (the default, the same as `SolverChain()`; a [`SolverChain`](@ref) with
other stages is given as `optimizer`) the fit is a chain of solvers that recovers by itself
where one solver alone stops, and that never returns parameters with a higher loss than the start.
It is slower than one solver that works, and finds a result where one solver fails:

 1. The start. The loss is evaluated at the initial values: an error there is a mistake in the
    model or in the data, and it ends the fit. A problem of pair parameters of a mixture
    ([`search_problem`](@ref)) first searches a grid of `grid` values of each parameter (`7`) and
    with a solver without derivatives, with the bubble and dew points taken from the fugacities at
    the measured state, which costs milliseconds; the best point that this search finds is a
    candidate of the real problem, which decides. When the model has no value for more than
    2 % of the points at the start, a coarser grid over the bounds looks for a better one. The
    measured state can lead to another basin than the start of the problem, so after the chain
    from the candidate the chain runs from the start too, and the lower loss stays. When the
    model carries dual numbers the order is the other: the chain from the start first, and the
    search only when that chain does not confirm its result or leaves more than 2 % of the points
    without a value (stage `:from_search`).
 2. The chain, of stages of growing order. When the model carries dual numbers (with the implicit
    derivatives of the bubble and dew points of a fit of pairs), a damped Gauss-Newton on the
    residuals of the points by automatic differentiation ([`LevenbergMarquardtStage`](@ref)),
    then BOBYQA of NLopt, which confirms the result without derivatives. A tensor
    method ([`TensorGaussNewtonStage`](@ref): steps of higher order from the past Jacobians) runs only
    when those two do not confirm each other or the first one fails. When the model carries no dual numbers, a Gauss-Newton on residuals interpolated from the
    evaluations ([`InterpolatedGaussNewtonStage`](@ref)) and BOBYQA. BOBYQA needs two parameters.
    NOMAD and CMA-ES are the fallbacks, run only when those stages fail or do not confirm one
    another; no stage computes finite differences. Each starts
    from the best point so far, and the chain goes around until a stage of each other kind has
    found nothing better than the last stage that lowered the loss (a relative gain below `1e-6`). A
    stage that fails (the model cannot carry dual numbers, a line search that breaks) is not tried
    again. Parameters where the model has no value or throws an error of its
    equations (`DomainError`, ...) get a loss higher than any seen, so that a solver goes back.
 3. The probes. Where a point loses its solution the loss has a step, and a local solver stops in
    front of it. Both sides of each parameter are tried at 2 %, 5 % and 10 % of its bounds. From a better
    point the chain runs again, at most three times.
 4. The global search. When nothing moved from the start, or more than 2 % of the points still have
    no value, DIRECT-L of NLopt looks over the whole box (`60` evaluations per parameter, without
    random numbers: a fit gives one result), and the chain runs from what it finds.
    `global_search = :always` runs it in every fit, `:never` in none. A search that would take more than
    `global_time` seconds (`600`), from the time of one evaluation, is skipped with a warning.

A fit whose free parameters do not change the loss at all ends at once, with a warning and the retcode
`:NoEffect`.

The loss of a problem whose points are solved by iterative solvers (bubble and dew points,
`differentiation_hint` is `:finite`) is noisy in its last digits: its solvers stop at a relative
change of `1e-7` in the loss or `1e-5` in the parameters, and its history is `:basic` unless
`history = :full` is given (that evaluates the model twice at each iteration). `maxiters` bounds
all the iterations and evaluations of the chain; a solver without derivatives takes at most `50`
evaluations per parameter at a time, and starts again from where it stopped. `result.solution` is a
[`RobustSolution`](@ref) with what each stage did, and the number of points without a value at the
start and at the end. The options `fallback`,
`restarts` and `stagnation` belong to a solver given as `optimizer`.

# The start of each bubble and dew point

The solver of a bubble or a dew point starts from the measured value the first time. Then it starts from the
last solution of the same point (its value, volumes and composition) at the parameters that the fit took, and goes back
to the measured value when that has no solution. The point stays on its branch and is solved in fewer tries.

# Points without a value of the model

The loss alone judges a result. A point that the model cannot solve counts by an estimate from the
measured state (bubble and dew points) or by the `penalty`, so parameters that lose some points are
taken when the whole loss is lower. The points are lost where the equation has no solution, or where the
solver of Clapeyron does not find it (next to the critical point of a mixture, for instance), and the
search only went through parameters that lead there. A fit says it and does not undo it: the result in the
REPL and the end of the log have a table of the *problems of the fit*, with the number of these points in each group
and their conditions, the parameters at a bound, the solvers that failed and a search that ended too
early; a warning comes when more than 2 % of the points were lost. When they matter, try another start
(`initial`), other bounds, another solver, or a larger weight of the property (`group_weights` of
[`fit_data`](@ref)). The deviations of [`group_report`](@ref) are those of the points with a value.

# The `:optimization` backend with a solver

`optimizer` is a solver of Optimization.jl (`using OptimizationOptimJL` for `LBFGS()`, `BFGS()`,
`IPNewton()`, `Newton()`, `NelderMead()`, ...; `OptimizationBBO` and `OptimizationMetaheuristics`
for the heuristic ones).

`ad` is the automatic differentiation through the whole model. With `ad = :auto` (default) it
follows from what the solver requires: none for a derivative-free solver, `AutoForwardDiff()`
(needs `using ForwardDiff`) for a solver of gradient, and for a solver that needs the Hessian
(`Newton()`, `NewtonTrustRegion()`, `IPNewton()`) a second-order type, forward over forward
(`DifferentiationInterface.SecondOrder(AutoForwardDiff(), AutoForwardDiff())`). A first-order type
given as `ad` is wrapped the same way when the solver needs the Hessian; a second-order type
(for example forward over reverse, for many parameters) is used as it is; `ad = nothing` uses
no differentiation. `bounds = false` leaves the bounds of the [`ParameterSpace`](@ref) out,
which the derivative-free `NelderMead()` and the plain `Newton()` need. `initial` replaces the
initial values of the free parameters; other keywords go to `Optimization.solve`.

The fit records a [`FitHistory`](@ref) (`result.history`, drawn by [`plot_history`](@ref)) and
searches in scaled parameters, with these keywords:

  - `history = :full` (default) records the loss, the gradient, the step, the parameters, the
    loss of each group and the validation loss at each iteration (the last two cost one more
    evaluation of the model per iteration); `:basic` leaves those two out and `:none` records
    nothing.
  - `scale = :auto` (default) searches in `θ / s` with `s` the size of each initial value (its
    absolute value, or the width of its bounds when it is zero), so that parameters that differ by
    orders of magnitude (a segment number of 2 and a dispersion energy of 250 K) take steps of the
    same relative size, which is what the quasi-Newton solvers need to work well. `:none` searches in
    the parameters themselves and a vector gives `s`.
  - `keep_best = :final` (default) returns the last iterate; `:validation` returns the one with
    the smallest validation loss, which is the cure for a fit that overfits the training points
    while it keeps lowering their loss. `patience = 50` stops the search after that many iterations
    without a new best validation loss (early stopping; it needs validation points and `history
    != :none`).
  - `stagnation = (window = 25, tolerance = 1e-9)` finds a search that is stuck: the loss has
    fallen by less than `tolerance` (relative) in the last `window` iterations without the solver
    declaring convergence. The search is then restarted from where it is (`restarts` times, `0` by
    default: it only ends), which erases the memory of the steps that a quasi-Newton solver
    (`LBFGS`) keeps and that goes bad on a curved valley; when the restarts do not
    improve the loss, the `fallback` solver (another `optimizer`, for instance a derivative-free
    one) takes over from the same point. The restarts and the switch are in the `events` of the
    history. This is a small polyalgorithm: a solver after another, each one doing what it is good at.

# The `:least_squares` backend

The stopping rules are the ones of the other backend, with the same names and meaning: `history`,
`keep_best`, `patience`, `stagnation`, `restarts`, and `subset`, `initial`, `callback` and `maxiters`
(`30` by default). It also takes `ridge` (`0`: the weight of half the squared distance of the
parameters from the start of the problem, which keeps those that the data do not determine where
they started; it is in the `loss` of the history and not in the `losses` of the result),
`tolerance` (`1e-8`: the fit converged when a step changes the loss or the parameters by less,
relative) and `verbose`. A search where no step lowers the loss is restarted like one that
stagnates (`restarts`), and ends with the retcode `:Stalled`. `result.solution` has the standard errors of the
parameters (`stderror`), the number of `points` and how many of them the model gives no value at
(`unsolved`). The parameters have no bounds.

`warn_bounds = false` turns off the warning about the parameters that ended at a bound
([`bound_report`](@ref) has them; [`compare_fits`](@ref) uses it and counts them in its table).
"""
function fit_parameters(problem::FitProblem; log = nothing, kwargs...)
    problem = fresh_starts(problem)
    log === nothing && return fit_in_rounds(problem; kwargs...)
    return with_fit_log(l -> fit_in_rounds(problem; log = l, kwargs...), log)
end

# The fit with the rounds of the balance and of the constraints.
function fit_in_rounds(
    problem::FitProblem;
    backend::Symbol = :optimization,
    balance::Symbol = isempty(problem.balance) ? :auto : :none,
    balance_ratio = :auto,
    balance_rounds::Integer = 3,
    balance_damping::Real = 0.5,
    warn_bounds::Bool = true,
    kwargs...,
)
    balance in (:none, :auto) ||
        throw(ArgumentError("balance is :none or :auto, got $(repr(balance))"))
    fit(p) =
        balance === :none ? fit_backend(Val(backend), p; kwargs...) :
        balanced_fit(
            backend,
            p,
            balance_ratio_of(balance_ratio),
            Int(balance_rounds),
            Float64(balance_damping);
            kwargs...,
        )
    result = if isempty(problem.lagrangian)
        fit(problem)
    else
        backend === :optimization || throw(
            ArgumentError(
                "a fit with constraints uses the backend :optimization, got $(repr(backend))",
            ),
        )
        # the later rounds go on from the last parameters, with the balance of the first one
        refit(p, θ) =
            fit_backend(Val(backend), p; merge(NamedTuple(kwargs), (; initial = θ))...)
        θ0 = start_values(problem, get(kwargs, :initial, nothing))
        constrained_fit(fit, refit, problem, θ0, get(kwargs, :subset, :train))
    end
    (warn_bounds && get(kwargs, :bounds, true) !== false) && warn_at_bounds(result)
    return result
end

# The fit with the balance of the groups: the fit without it, then rounds that reweight the
# groups from the scales at the last parameters and fit again from there.
function balanced_fit(
    backend,
    problem,
    ratio,
    rounds,
    damping;
    callback = nothing,
    kwargs...,
)
    # a callback that stops the search stops the fit, and not only its round
    stopped = Ref(false)
    watch(state, loss) = (stopped[] = callback(state, loss) === true)
    kwargs = callback === nothing ? kwargs : (; kwargs..., callback = watch)
    result = fit_backend(Val(backend), problem; kwargs...)
    (stopped[] || result.retcode === :NoEffect) && return result
    # one group alone has nothing to be balanced with
    subset = get(kwargs, :subset, :train)
    count(g -> !isempty(subset_range(g, subset)), problem.data.groups) > 1 || return result
    return run_balance(
        result,
        problem.data.groups;
        rounds,
        damping,
        target = r -> begin
            scales = group_scales(r.problem, r.θ)
            counts = [length(subset_range(g, subset)) for g in r.problem.data.groups]
            (balance_target(scales, ratio, counts), scales)
        end,
    ) do previous, weights, scales, round
        stopped[] && return previous
        options = merge(NamedTuple(kwargs), (; initial = previous.θ))
        balanced = with_balance(problem, weights)
        next = refit_in_history_box(backend, balanced, previous, options)
        # read once: a check of `next.history` does not narrow it
        history, latest = previous.history, next.history
        joined =
            history === nothing || latest === nothing ? nothing :
            with_round(
                append_round(history, latest, round),
                weights,
                scales.measurement,
                scales.model,
            )
        return with_history(next, joined)
    end
end

# A round of the balance in the box of the parameters that the last two rounds found good (see
# `history_box`): the fit again from the last parameters, with the bounds of that box. When the
# result ends at a side of the box that is not a bound of the problem, the box was too tight, and
# the fit goes on from there with the bounds of the problem. The result is that of the problem.
function refit_in_history_box(backend, balanced::FitProblem, previous::FitResult, options)
    lower, upper = free_lower(balanced.space), free_upper(balanced.space)
    # the backend :least_squares has no bounds
    box =
        previous.history === nothing ||
        get(options, :bounds, true) === false ||
        backend === :least_squares ? nothing :
        history_box(previous.history, previous.θ, lower, upper)
    box === nothing && return fit_backend(Val(backend), balanced; options...)
    narrowed = with_bounds(balanced, box...)
    next = fit_backend(Val(backend), narrowed; options...)
    if at_inner_side(next.θ, box..., lower, upper)
        log_note(
            CURRENT_LOG[],
            "a parameter ended at a side of the box of the last rounds: again with the bounds of the problem",
        )
        again = fit_backend(Val(backend), balanced; merge(options, (; initial = next.θ))...)
        # read once: a check of `next.history` does not narrow it
        first_part, second_part = next.history, again.history
        history =
            first_part === nothing || second_part === nothing ? nothing :
            append_round(first_part, second_part, 0)
        return with_history(again, history)
    end
    return FitResult(
        balanced,
        next.θ,
        next.parameters,
        next.losses,
        next.retcode,
        next.solution,
        next.history,
        next.model,
        next.callable,
        next.constraints,
    )
end

# whether a parameter ended at a side of the box `lo`, `hi` that is inside the bounds `lower`,
# `upper` of the problem
function at_inner_side(θ, lo, hi, lower, upper)
    for j in eachindex(θ)
        tol = HISTORY_SIDE * (hi[j] - lo[j])
        (lo[j] > lower[j] && θ[j] <= lo[j] + tol) && return true
        (hi[j] < upper[j] && θ[j] >= hi[j] - tol) && return true
    end
    return false
end

# The problem with the bounds `lower`, `upper` of its free parameters.
function with_bounds(p::FitProblem, lower::AbstractVector, upper::AbstractVector)
    s = p.space
    lo = ntuple(
        i -> s.free_index[i] == 0 ? s.lower[i] : Float64(lower[s.free_index[i]]),
        length(s.lower),
    )
    hi = ntuple(
        i -> s.free_index[i] == 0 ? s.upper[i] : Float64(upper[s.free_index[i]]),
        length(s.upper),
    )
    space = typeof(s)(s.initial, lo, hi, s.fixed, s.free_index)
    return FitProblem(
        p.data,
        p.build,
        space,
        p.loss,
        p.deviation,
        p.penalty,
        p.balance,
        p.lagrangian,
    )
end

# A warning for the parameters that the search left at a bound.
function warn_at_bounds(result::FitResult)
    stuck = filter(r -> r.status !== :inside, bound_report(result))
    isempty(stuck) && return nothing
    list = join(("$(r.name) ($(r.status) bound, $(r.value))" for r in stuck), ", ")
    @warn "the fit ended at a bound of the parameters: $list. The data ask for more than the bounds allow, or a compromise that the parameter cannot give alone; widen the bound to see which, and `group_report(result)` shows how the loss is shared among the properties"
    return nothing
end

"""
    fit_backend(Val(name), problem; kwargs...) -> FitResult

The method that a backend of [`fit_parameters`](@ref) adds for its `name` (a package extension).
"""
function fit_backend(::Val{B}, ::FitProblem; kwargs...) where {B}
    hint = if B === :clapeyron
        " (load it with `using Clapeyron`)"
    else
        ""
    end
    throw(
        ArgumentError(
            "the backend $(repr(B)) of the fit is not available$hint; the backends are :optimization, :least_squares and :clapeyron",
        ),
    )
end
