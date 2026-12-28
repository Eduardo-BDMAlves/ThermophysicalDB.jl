# The chain of solvers of the default fit (`optimizer = :robust`), as an algorithm of
# Optimization.jl: a sequence of stages of growing order (a damped Gauss-Newton, Newton, Chebyshev)
# that ends in solvers without derivatives, each one from the best point of the ones before.

"""
    ChainStage

One solver of a [`SolverChain`](@ref). The stages of the package are
[`LevenbergMarquardtStage`](@ref), [`NewtonStage`](@ref), [`ChebyshevStage`](@ref) and
[`SolverStage`](@ref), which runs any algorithm of Optimization.jl inside the chain.

A new stage is a subtype with methods of `ThermophysicalDB.stage_name(stage)` (a `Symbol`, the
name in [`RobustSolution`](@ref)), `ThermophysicalDB.stage_kind(stage)` (a `Symbol`: the chain
ends when a stage of each other kind confirms the result of a stage) and
`ThermophysicalDB.stage_solve!(stage, search, lower, upper, step, maxiters)`, which minimizes
`search.loss` (a callable of the scaled parameters that keeps the best point it has seen) inside
`lower`, `upper`, records each iteration with `ThermophysicalDB.record_iteration!` and returns a
message (empty when the stage ran to its end, the reason otherwise: a stage with a message is not
tried again).
"""
abstract type ChainStage end

"""
    LevenbergMarquardtStage()

The damped Gauss-Newton search on the residuals of the points (one for each point, so that half
the sum of their squares is the [`objective`](@ref)), with their Jacobian by dual numbers. The first
stage of the default chain of a model with derivatives; a problem of Optimization.jl without
residuals skips it.
"""
struct LevenbergMarquardtStage <: ChainStage end

"""
    NewtonStage()

Newton's method on the loss (order 2): the gradient and the Hessian by dual numbers (forward over
forward), damped towards the gradient until the step lowers the loss (a trust region).
"""
struct NewtonStage <: ChainStage end

"""
    ChebyshevStage()

Chebyshev's method on the loss (order 3): the Newton step `s` corrected by the third derivative,
`s - H⁻¹ T[s, s] / 2`, with `T[s, s]`, the gradient of the second derivative of the loss along `s`,
by dual numbers (three levels). It converges faster than Newton near the minimum; a step that does
not lower the loss is replaced by the Newton step.
"""
struct ChebyshevStage <: ChainStage end

"""
    SolverStage(solver; name)

An algorithm of Optimization.jl as a stage of a [`SolverChain`](@ref) (`OptimizationOptimJL.LBFGS()`,
`NLopt.LN_NELDERMEAD()`, ...), or one of the solvers that the package sets up by name: `:lbfgs`,
`:bobyqa`, `:sbplx`, `:cobyla` (NLopt, without derivatives), `:nomad` (NOMAD, mesh adaptive direct
search), `:cmaes` (CMA-ES, with a fixed seed) and `:global_direct` (DIRECT-L of NLopt over the whole box). `name` is the name in [`RobustSolution`](@ref).
"""
struct SolverStage{A} <: ChainStage
    solver::A
    name::Symbol
end

SolverStage(solver::Symbol; name::Symbol = solver) = SolverStage{Symbol}(solver, name)
SolverStage(solver; name::Symbol = Symbol(lowercase(string(nameof(typeof(solver)))))) =
    SolverStage{typeof(solver)}(solver, name)

# A stage that runs only when the ones before it do not confirm their result (`run_chain!`): Newton
# and Chebyshev in the default chain, whose nested dual numbers take minutes to compile for an equation
# of state and rarely lower what Levenberg-Marquardt found.
struct OnDemandStage{S<:ChainStage} <: ChainStage
    stage::S
end

is_on_demand(::ChainStage) = false
is_on_demand(::OnDemandStage) = true
unwrap_stage(s::ChainStage) = s
unwrap_stage(s::OnDemandStage) = s.stage

stage_name(s::OnDemandStage) = stage_name(s.stage)
stage_kind(s::OnDemandStage) = stage_kind(s.stage)
stage_name(::LevenbergMarquardtStage) = :levenberg_marquardt
stage_name(::NewtonStage) = :newton
stage_name(::ChebyshevStage) = :chebyshev
stage_name(s::SolverStage) = s.name

# The kind of a stage: Gauss-Newton and Newton are both of order 2.
stage_kind(::LevenbergMarquardtStage) = :second
stage_kind(::NewtonStage) = :second
stage_kind(::ChebyshevStage) = :third
# NOMAD and CMA-ES are fallbacks: they run when a stage before them fails or leaves points without a
# value, not to confirm a result (see `run_chain!`).
stage_kind(s::SolverStage) =
    s.solver isa Symbol ?
    (
        s.solver === :lbfgs ? :first :
        s.solver === :global_direct ? :global :
        s.solver in (:nomad, :cmaes) ? :fallback : :free
    ) : SciMLBase.requiresgradient(s.solver) ? :first : :free

is_fallback(stage::ChainStage) = stage_kind(stage) === :fallback

# Whether the stage differentiates the loss.
uses_gradient(::ChainStage) = true
uses_gradient(s::SolverStage) = stage_kind(s) === :first

"""
    SolverChain(stages::ChainStage...; global_search = :auto, grid = 7)

The default solver of [`fit_parameters`](@ref) (`optimizer = :robust` is `SolverChain()`), also an
algorithm of Optimization.jl: `solve(problem, SolverChain())` on an `OptimizationProblem` with or
without bounds.

Each stage starts from the best point of the ones before, and the chain goes around its stages
until a stage of each other kind (order 2, order 3, a gradient, without derivatives) has confirmed
the result of the last stage that lowered the loss. A stage that fails (a model without dual
numbers in a stage with derivatives, for example) is not tried again. Then the result is probed on
both sides of each parameter, where a solver can stop in front of a step of the loss (a point that
loses its solution), and the chain runs again from a better probe. A search that gets nowhere from
the start ends with DIRECT over the whole box (`global_search = :auto`; `:always`, `:never`).

Without stages, the chain is the one of the problem: for a model with derivatives
[`LevenbergMarquardtStage`](@ref) and BOBYQA of NLopt, which confirms its result without
derivatives (with one parameter, [`InterpolatedGaussNewtonStage`](@ref)), and [`NewtonStage`](@ref)
and [`ChebyshevStage`](@ref) only when they do not confirm each other or Levenberg-Marquardt
fails; for a model without them (its parameters cannot carry dual numbers)
[`InterpolatedGaussNewtonStage`](@ref) and BOBYQA. BOBYQA needs two parameters. NOMAD and CMA-ES
follow as fallbacks, run only when the stages before them fail or do not confirm one another. No
stage computes finite differences.
`grid` is the number of values of each parameter in the search of the start of a fit of pairs
(see [`search_problem`](@ref)).
"""
struct SolverChain{S<:Union{Nothing,Vector{ChainStage}}} <:
       SciMLBase.AbstractOptimizationAlgorithm
    stages::S
    global_search::Symbol
    grid::Int
    function SolverChain(stages::S, global_search::Symbol, grid::Int) where {S}
        global_search in (:auto, :always, :never) || throw(
            ArgumentError(
                "global_search is :auto, :always or :never, got $(repr(global_search))",
            ),
        )
        grid >= 1 || throw(ArgumentError("grid is at least 1, got $grid"))
        return new{S}(stages, global_search, grid)
    end
end

SolverChain(stages::ChainStage...; global_search::Symbol = :auto, grid::Integer = 7) =
    SolverChain(isempty(stages) ? nothing : ChainStage[stages...], global_search, Int(grid))

function Base.show(io::IO, c::SolverChain)
    print(io, "SolverChain(")
    c.stages === nothing ? print(io, "stages of the problem") :
    join(io, (stage_name(s) for s in c.stages), " → ")
    return print(io, ")")
end

SciMLBase.allowsbounds(::SolverChain) = true
SciMLBase.allowscallback(::SolverChain) = true
SciMLBase.requiresgradient(::SolverChain) = false

# The stages of a problem: `hint` is the differentiation of its model. With derivatives,
# Levenberg-Marquardt and a stage without derivatives to confirm it, and the stages of higher order
# only when that does not happen; without, the Gauss-Newton search on interpolated
# residuals and BOBYQA (NLopt; it needs two parameters). Then the fallbacks, each more robust and
# more expensive than the one before: NOMAD and CMA-ES.
function default_stages(hint::Symbol, n::Int)
    fallbacks = ChainStage[SolverStage(:nomad), SolverStage(:cmaes)]
    bobyqa = n >= 2 ? ChainStage[SolverStage(:bobyqa)] : ChainStage[]
    hint === :forward && return ChainStage[
        LevenbergMarquardtStage(),
        (n>=2 ? bobyqa : (InterpolatedGaussNewtonStage(),))...,
        OnDemandStage(NewtonStage()),
        OnDemandStage(ChebyshevStage()),
        fallbacks...,
    ]
    return ChainStage[InterpolatedGaussNewtonStage(), bobyqa..., fallbacks...]
end

chain_stages(c::SolverChain, hint::Symbol, n::Int) =
    c.stages === nothing ? default_stages(hint, n) : c.stages

# ---- what a stage optimizes ---------------------------------------------------------------------

# A function of Optimization.jl, `f(θ, p)`, as the target of a chain (a `FitProblem` is the other).
struct FunctionTarget{F,P}
    f::F
    p::P
end

target_loss(t::FitProblem, θ, subset::Symbol) = augmented_objective(t, θ; subset)
target_loss(t::FunctionTarget, θ, ::Symbol) = t.f(θ, t.p)

# The stages for a function of Optimization.jl, which has no residuals for the Gauss-Newton stages:
# Newton and Chebyshev lead the default chain.
function function_stages(stages::Vector{ChainStage})
    has_residuals(st) = st isa Union{LevenbergMarquardtStage,InterpolatedGaussNewtonStage}
    kept = filter(!has_residuals, stages)
    return ChainStage[
        map(unwrap_stage, filter(is_on_demand, kept));
        filter(!is_on_demand, kept)
    ]
end

# The residuals whose half sum of squares is the loss, or `nothing`.
target_residuals(t::FitProblem, θ, subset::Symbol) = augmented_residuals(t, θ; subset)
target_residuals(::FunctionTarget, θ, ::Symbol) = nothing

"""
    fit_residuals(problem, θ; subset = :train) -> Vector

One residual for each point of `subset`, so that half the sum of their squares is the
[`objective`](@ref) of the parameters `θ`: the deviation of the point times the square root of its
weight, of the balance and of the multiplier of its group (and of `1/n` when the groups count by
their mean). For a loss other than [`SquaredLoss`](@ref) the residual is the signed square root of
twice the loss of the deviation. The element type is the one of `θ`.
"""
function fit_residuals(
    p::FitProblem,
    θ::AbstractVector{T};
    subset::Symbol = :train,
) where {T}
    model = build_model(p, θ)
    data = p.data
    out = T[]
    sizehint!(out, npoints(data, subset))
    for (i, g) in enumerate(data.groups)
        range = subset_range(g, subset)
        n = length(range)
        n == 0 && continue
        calc = group_calculated(g, model, range, T; estimated = Vector{Bool}(undef, n))
        spec = deviation_of(p.deviation, g.property)
        factor = unit_factor(spec)
        c = (isempty(p.balance) ? 1.0 : p.balance[i]) * g.scale * (data.mean ? 1 / n : 1.0)
        weighted = !isempty(g.weights)
        for k = 1:n
            r =
                factor *
                deviation_value(spec.kind, g.y[range[k]], calc[k], spec.alpha, spec.epsilon)
            spec.absolute_value && (r = abs(r))
            v = isnan(r) ? T(p.penalty) : r
            w = weighted ? c * g.weights[range[k]] : c
            push!(out, sqrt(w) * residual_value(p.loss, v))
        end
    end
    return out
end

# The residual of a deviation `v`: `residual_value(loss, v)^2 / 2 == loss_value(loss, v)`.
residual_value(::SquaredLoss, v) = v
residual_value(l::HuberLoss, v) =
    abs(v) <= l.delta ? v : sign(v) * sqrt(2 * l.delta * (abs(v) - l.delta / 2))
residual_value(l::AbstractLoss, v) = sign(v) * sqrt(2 * loss_value(l, v))

# ---- the stages with derivatives ----------------------------------------------------------------

# Iterations of one stage with derivatives.
const TAYLOR_ITERATIONS = 50

"""
    record_iteration!(search, z, gradient, iteration) -> Bool

Record an iteration of a stage of a [`SolverChain`](@ref) at the scaled parameters `z`, with the
loss of the best point; `true` when the fit must stop (the budget, the validation, the caller).
"""
function record_iteration!(s, z, gradient, iteration::Int)
    state = (; u = z, iter = iteration, grad = gradient, original = nothing)
    return record!(s.recorder, state, s.loss.best) || finished(s)
end

# The gradient of the loss in the scaled parameters; `nothing` where it is not a number.
function loss_gradient(g, z)
    d = ForwardDiff.gradient(g, z)
    return all(isfinite, d) ? d : nothing
end

# The gradient and the Hessian of the loss in one pass of dual numbers (forward over forward);
# `nothing` where they are not numbers. The Hessian is made exactly symmetric.
function loss_derivatives(g, z::Vector{Float64})
    result = ForwardDiff.DiffResults.HessianResult(z)
    result = ForwardDiff.hessian!(result, g, z)
    gr = copy(ForwardDiff.DiffResults.gradient(result))
    H = ForwardDiff.DiffResults.hessian(result)
    (all(isfinite, gr) && all(isfinite, H)) || return nothing
    return gr, (H .+ H') ./ 2
end

# The third derivative of the loss contracted twice with `s`, T[s, s] = ∇(sᵀ ∇²L s): the gradient
# of the second derivative of the loss along `s`, by three levels of dual numbers. `nothing` where
# it is not a number.
function loss_third(g, z::Vector{Float64}, s::Vector{Float64})
    along(x) = ForwardDiff.derivative(
        a -> ForwardDiff.derivative(b -> g(x .+ (a + b) .* s), zero(a)),
        zero(eltype(x)),
    )
    T = ForwardDiff.gradient(along, z)
    return all(isfinite, T) ? T : nothing
end

# Whether the model has a value at the scaled parameters `z` for as many points as at the best point
# before the stage: a step that loses points is shortened, as one that raises the loss.
keeps_points(s, z) =
    s.lost < 0 ||
    unsolved_points(s.loss.problem, z .* s.loss.scale, s.loss.subset) <= s.lost

# The loss fell by less than the tolerance (relative) at an iteration: the stage has converged. A
# loss from iterative solvers has noise in its last digits.
converged(previous, current, s) =
    previous - current <=
    (s.noisy ? ROBUST_NOISE : ROBUST_GAIN) * abs(previous) + ROBUST_ZERO

function stage_solve!(
    st::Union{NewtonStage,ChebyshevStage},
    s,
    lower,
    upper,
    step,
    maxiters,
)
    g = s.loss
    z = clamp.(g.θ ./ g.scale, lower, upper)
    current = g(z)
    previous = current
    μ = 0.0
    third = st isa ChebyshevStage
    for iteration = 1:min(maxiters, TAYLOR_ITERATIONS)
        derivatives = loss_derivatives(g, z)
        derivatives === nothing && return "the gradient or the Hessian is not a number"
        gr, H = derivatives
        size_H = max(maximum(abs, diag(H)), 1.0e-12)
        accepted = false
        for _ = 1:DAMPING_TRIALS
            C = cholesky!(Symmetric(H + (μ * size_H) * I); check = false)
            if !issuccess(C)
                μ = max(DAMPING_UP * μ, DAMPING_START)
                continue
            end
            newton = -(C \ gr)
            steps = if third
                T = loss_third(g, z, newton)
                T === nothing ? (newton,) : (newton .- (C \ T) ./ 2, newton)
            else
                (newton,)
            end
            for d in steps
                trial = clamp.(z .+ d, lower, upper)
                l = g(trial)
                if improves(current, l) && keeps_points(s, trial)
                    previous, current, z = current, l, trial
                    accepted = true
                    break
                end
            end
            accepted && break
            μ = max(DAMPING_UP * μ, DAMPING_START)
        end
        accepted || return ""
        μ = μ / DAMPING_DOWN < DAMPING_MIN ? 0.0 : μ / DAMPING_DOWN
        record_iteration!(s, z, gr, iteration) && return ""
        converged(previous, current, s) && return ""
    end
    return ""
end

function stage_solve!(::LevenbergMarquardtStage, s, lower, upper, step, maxiters)
    g = s.loss
    residuals(z) = target_residuals(g.problem, z .* g.scale, g.subset)
    z = clamp.(g.θ ./ g.scale, lower, upper)
    r = residuals(z)
    r === nothing && return "the problem has no residuals"
    current = g(z)
    previous = current
    μ = DAMPING_START
    for iteration = 1:min(maxiters, TAYLOR_ITERATIONS)
        J = ForwardDiff.jacobian(residuals, z)
        r = residuals(z)
        (all(isfinite, J) && all(isfinite, r)) || return "the Jacobian is not a number"
        accepted = false
        for _ = 1:DAMPING_TRIALS
            d, _ = damped_step(J, r, z, z, 0.0, μ)
            trial = clamp.(z .+ d, lower, upper)
            l = g(trial)
            if improves(current, l) && keeps_points(s, trial)
                previous, current, z = current, l, trial
                accepted = true
                μ = max(μ / DAMPING_DOWN, DAMPING_MIN)
                break
            end
            μ *= DAMPING_UP
        end
        accepted || return ""
        record_iteration!(s, z, J' * r, iteration) && return ""
        converged(previous, current, s) && return ""
    end
    return ""
end

# ---- the chain as an algorithm of Optimization.jl -----------------------------------------------

function SciMLBase.__solve(
    prob::SciMLBase.OptimizationProblem,
    alg::SolverChain,
    args...;
    maxiters::Union{Nothing,Integer} = nothing,
    callback = nothing,
    kwargs...,
)
    θ0 = Vector{Float64}(prob.u0)
    n = length(θ0)
    lower = prob.lb === nothing ? fill(-Inf, n) : Vector{Float64}(prob.lb)
    upper = prob.ub === nothing ? fill(Inf, n) : Vector{Float64}(prob.ub)
    budget = maxiters === nothing ? 1000 : Int(maxiters)
    s = parameter_scale(θ0, lower, upper, :auto)
    lo, hi = search_box(θ0, lower, upper, s)
    guarded = GuardedLoss(FunctionTarget(prob.f.f, prob.p), s, :train, θ0)
    recorder = Recorder(
        nothing,
        nothing,
        s,
        :none,
        false,
        nothing,
        1,
        FitMonitor(StopRules(; maxiters = budget)),
    )
    search = RobustSearch(
        guarded,
        lower ./ s,
        upper ./ s,
        :forward,
        false,
        :auto,
        recorder,
        function_stages(chain_stages(alg, :forward, n)),
        budget,
        empty(eltype(fieldtype(RobustSolution, :stages))[]),
        false,
        -1,
        copy(θ0),
        nothing,
    )
    callback === nothing || (
        recorder.user =
            (state, l) -> callback(state, l) === true && (search.stopped = true)
    )
    time = @elapsed begin
        guarded(θ0 ./ s)
        confirmed = run_probed_chain!(search, lo, hi)
        if (
            alg.global_search === :always ||
            alg.global_search === :auto &&
            !any_gain(search) &&
            all(isfinite, lower) &&
            all(isfinite, upper)
        ) && !finished(search)
            run_stage!(
                search,
                SolverStage(:global_direct);
                maxiters = min(remaining(search), ROBUST_GLOBAL * (n + 1)),
                lower = lo ./ s,
                upper = hi ./ s,
            ) && (
                confirmed = run_probed_chain!(search, lo, hi; step = ROBUST_CHECK_STEP)
            )
        end
    end
    retcode =
        search.stopped ? SciMLBase.ReturnCode.Terminated :
        confirmed ? SciMLBase.ReturnCode.Success :
        remaining(search) <= 0 ? SciMLBase.ReturnCode.MaxIters :
        SciMLBase.ReturnCode.Stalled
    stats = SciMLBase.OptimizationStats(;
        iterations = recorder.monitor.iterations,
        time,
        fevals = guarded.evaluations,
    )
    return SciMLBase.build_solution(
        SciMLBase.DefaultOptimizationCache(prob.f, prob.p),
        alg,
        guarded.θ,
        guarded.best;
        retcode,
        original = RobustSolution(search.stages, 0, 0),
        stats,
    )
end
