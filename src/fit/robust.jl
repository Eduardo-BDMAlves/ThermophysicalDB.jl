# The default solver of a fit (`optimizer = :robust`): a chain of solvers of Optimization.jl that
# recovers by itself from a bad start, from points that the model cannot calculate and from a solver
# that fails or gets stuck, and that never returns parameters worse than the start.

"""
    RobustSolution

How the `:robust` solver of [`fit_parameters`](@ref) reached its result, in `result.solution`:
`stages` has one row for each solver that ran, with its `method`, the `loss` before and after it, the
number of `evaluations` or iterations that it recorded, and its `status` (`:improved`, `:confirmed`
when it found nothing better, `:failed` with the `message` of its error). `unsolved` is the number of
points that the model has no value for at the result, and `unsolved_start` at the start.
"""
struct RobustSolution
    stages::Vector{
        @NamedTuple{
            method::Symbol,
            before::Float64,
            loss::Float64,
            evaluations::Int,
            status::Symbol,
            message::String,
        },
    }
    unsolved_start::Int
    unsolved::Int
end

function Base.show(io::IO, ::MIME"text/plain", s::RobustSolution)
    println(io, "RobustSolution: $(length(s.stages)) stages")
    for r in s.stages
        println(
            io,
            "  ",
            rpad(r.method, 27),
            rpad(r.status, 11),
            round(r.before; sigdigits = 6),
            " -> ",
            round(r.loss; sigdigits = 6),
            " (",
            r.evaluations,
            ")",
            isempty(r.message) ? "" : ": $(r.message)",
        )
    end
    return print(
        io,
        "  points without a value: $(s.unsolved_start) at the start, $(s.unsolved) at the end",
    )
end

# A stage that lowers the loss by less than this (relative) confirms the result of the one before.
const ROBUST_GAIN = 1.0e-6
# A loss below this is zero: the deviations are at the precision of the numbers.
const ROBUST_ZERO = 1.0e-16
improves(before, after) =
    isfinite(before) ? before - after > ROBUST_GAIN * abs(before) + ROBUST_ZERO :
    isfinite(after)
# The relative tolerance of a loss that comes from iterative solvers (bubble and dew points), whose
# last digits are noise and whose evaluations are expensive.
const ROBUST_NOISE = 1.0e-7
# and the relative change of the parameters (scaled) that such a loss can tell.
const ROBUST_NOISE_STEP = 1.0e-5
# The share of points without a value from which the search is taken as in trouble.
const ROBUST_UNSOLVED = 0.02
# The solvers of the chain run at most this many times in all.
const ROBUST_STAGES = 20
# The first step of a solver that checks a result, in the scaled parameters.
const ROBUST_CHECK_STEP = 0.02
# Values per parameter of the grid of starts that a search in trouble looks at.
const ROBUST_GRID = 3
# The distances of the probes around a result, as fractions of the bounds, and how many times the
# chain starts again from a better one.
const ROBUST_PROBES = (0.02, 0.05, 0.1)
const ROBUST_CROSSINGS = 3
# Evaluations of one stage of a solver without derivatives for each free parameter.
const ROBUST_EVALUATIONS = 50
# Evaluations of the global search for each free parameter.
const ROBUST_GLOBAL = 60
# the longest global search (s, estimated) that a fit starts by itself
const ROBUST_GLOBAL_TIME = 600.0
# how far the parameters move to see whether they change the loss (shares of their box)
const ROBUST_EFFECT = (0.1, 0.37)

"""
    search_problem(problem; penalty) -> Union{Nothing,FitProblem}

A cheaper problem whose minimum is close to the one of `problem`, where the `:robust` solver of
[`fit_parameters`](@ref) looks for its start, or `nothing`. The pair parameters of a mixture have
one: the bubble and dew points from the fugacities at the measured state ([`with_vle`](@ref)).
"""
search_problem(problem::FitProblem; penalty::Real = 100.0) = nothing

# The radical inverse of `i` in base `b` (the `i`-th value of a Halton sequence).
function radical_inverse(i::Int, b::Int)
    f, r = 1.0, 0.0
    while i > 0
        f /= b
        r += f * (i % b)
        i ÷= b
    end
    return r
end

const HALTON_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)

# The candidates of the start: the initial values, and a grid of `m` values of each free
# parameter (`n ≤ 3`) or `m^3` points of a Halton sequence (`n > 3`), inside the bounds.
function start_candidates(
    lo::Vector{Float64},
    hi::Vector{Float64},
    θ0::Vector{Float64},
    m::Int,
)
    n = length(lo)
    all(isfinite, lo) && all(isfinite, hi) || throw(
        ArgumentError(
            "the grid of the start needs finite bounds on every free parameter (`fit_pairs`)",
        ),
    )
    points = [θ0]
    unit(k) = (k - 0.5) / m                 # cell centres, away from the bounds
    if n <= 3
        for idx in Iterators.product(ntuple(_ -> 1:m, n)...)
            push!(points, [lo[j] + unit(idx[j]) * (hi[j] - lo[j]) for j = 1:n])
        end
    else
        n <= length(HALTON_PRIMES) || throw(
            ArgumentError(
                "the grid of the start has at most $(length(HALTON_PRIMES)) free parameters",
            ),
        )
        for i = 1:(m^3)
            push!(
                points,
                [
                    lo[j] + radical_inverse(i, HALTON_PRIMES[j]) * (hi[j] - lo[j]) for
                    j = 1:n
                ],
            )
        end
    end
    return points
end

# The bounds, with a side that is infinite at the size of the parameter from its start: where the
# grid and the global search look.
function search_box(θ0::Vector{Float64}, lower, upper, scale)
    lo = [isfinite(l) ? l : θ - s for (l, θ, s) in zip(lower, θ0, scale)]
    hi = [isfinite(u) ? u : θ + s for (u, θ, s) in zip(upper, θ0, scale)]
    return lo, hi
end

# Errors of a model at parameters where its equations have no solution.
is_numerical_error(err) =
    err isa Union{
        DomainError,
        DivideError,
        OverflowError,
        InexactError,
        SingularException,
        PosDefException,
    }

# The loss of the search: a number at any parameters (`ceiling` where the model has none), that
# keeps the best point that it has seen.
mutable struct GuardedLoss{P}
    const problem::P                    # a `FitProblem` or a `FunctionTarget`
    const scale::Vector{Float64}
    const subset::Symbol
    best::Float64
    θ::Vector{Float64}
    worst::Float64
    evaluations::Int
    const memo::FitMemo
end

GuardedLoss(problem, scale, subset, θ0; memo = FitMemo()) =
    GuardedLoss(problem, scale, subset, Inf, copy(θ0), 0.0, 0, memo)

function (g::GuardedLoss)(z::AbstractVector{T}, _ = nothing) where {T}
    l = raw_loss(g, z)
    return isfinite(l) ? l : T(ceiling(g))
end

# The loss at the scaled parameters `z`, `NaN` where the model has none (for the solvers that
# take such a point as outside the domain, NOMAD), noted when it is the best.
function raw_loss(g::GuardedLoss, z::AbstractVector{T}) where {T}
    θ = z .* g.scale
    g.evaluations += 1
    l = try
        target_loss(g, θ)
    catch err
        is_numerical_error(err) || rethrow()
        T(NaN)
    end
    # dual numbers come only from the solvers with a gradient, whose iterates are noted as numbers
    T === Float64 && isfinite(l) && note!(g, θ, l)
    return l
end

target_loss(g::GuardedLoss, θ) = target_loss(g.problem, θ, g.subset)
# the residuals, the points without a value and the losses of the groups at `θ` come with it
target_loss(g::GuardedLoss{<:FitProblem}, θ::Vector{Float64}) =
    evaluation!(g.memo, g.problem, θ, g.subset).loss

ceiling(g::GuardedLoss) = 10 * max(g.worst, 1.0)

function note!(g::GuardedLoss, θ::AbstractVector, l::Real)
    g.worst = max(g.worst, l)
    if l < g.best
        g.best = l
        g.θ = collect(Float64, θ)
    end
    return g
end

# The deviations of each group at `θ` (or of a model), `nothing` where the model cannot be calculated.
function deviation_rows(problem::FitProblem, θ, subset::Symbol)
    return try
        group_report(problem, θ; subset)
    catch err
        is_numerical_error(err) || rethrow()
        nothing
    end
end

deviation_rows(::FunctionTarget, θ, ::Symbol) = nothing

# The number of points of the subset that the model has no value for at `θ`.
unsolved_points(::GuardedLoss{<:FunctionTarget}, θ::Vector{Float64}) = 0
function unsolved_points(g::GuardedLoss{<:FitProblem}, θ::Vector{Float64})
    return try
        evaluation!(g.memo, g.problem, θ, g.subset).missing
    catch err
        is_numerical_error(err) || rethrow()
        npoints(g.problem.data, g.subset)
    end
end

const NLOPT_METHODS = (;
    bobyqa = NLopt.LN_BOBYQA,
    sbplx = NLopt.LN_SBPLX,
    cobyla = NLopt.LN_COBYLA,
    global_direct = NLopt.GN_DIRECT_L,     # without random numbers: a fit gives one result
)

# The solver `method` for a search in the box `lo`, `hi`; `step` is the length of its first step
# (`nothing`: the one of the solver).
robust_solver(solver, lo, hi, step, noisy::Bool) = solver

function robust_solver(method::Symbol, lo, hi, step, noisy::Bool)
    method === :lbfgs && return OptimizationOptimJL.LBFGS()
    method === :nomad && return OptimizationNOMAD.NOMADOpt()
    method === :cmaes && return OptimizationCMAEvolutionStrategy.CMAEvolutionStrategyOpt()
    solver = NLopt.Opt(NLOPT_METHODS[method], length(lo))
    noisy && NLopt.xtol_rel!(solver, ROBUST_NOISE_STEP)
    if step !== nothing
        widths = hi .- lo
        NLopt.initial_step!(solver, [w > 0 ? min(step, w / 4) : step for w in widths])
    end
    return solver
end

# One search of the chain, over the stages that it has run.
mutable struct RobustSearch{G<:GuardedLoss}
    const loss::G
    const lower::Vector{Float64}        # scaled
    const upper::Vector{Float64}
    const hint::Symbol
    # the loss comes from iterative solvers (bubble and dew points): its last digits are noise
    const noisy::Bool
    const ad::Any
    const recorder::Recorder
    const chain::Vector{ChainStage}
    const maxiters::Int
    const stages::Vector{eltype(fieldtype(RobustSolution, :stages))}
    stopped::Bool                       # by the caller
    # the points without a value at the best point (-1: not known)
    lost::Int
    # the parameters of the last table of the log
    const shown::Vector{Float64}
    const log::Union{Nothing,FitLog}
end

remaining(s::RobustSearch) = s.maxiters - s.recorder.monitor.iterations

# A row of the stages, in the log as well, with the parameters and the deviations when they are not
# those of the last table.
function push_stage!(s::RobustSearch, row)
    push!(s.stages, row)
    log_stage_end!(s.log, row)
    log_state!(s, "after $(row.method)", s.loss.θ)
    return s.stages
end

const SHOWN_CHANGE = 1.0e-5

function log_state!(s::RobustSearch, title::String, θ::Vector{Float64})
    log, problem = s.log, s.loss.problem
    log isa FitLog || return nothing
    problem isa FitProblem || return nothing
    (takes_lines(log) && !log.inner) || return nothing
    # the last digits, which a stage that confirms the result changes, are not worth a table
    all(((x, y),) -> isapprox(x, y; rtol = SHOWN_CHANGE), zip(θ, s.shown)) && return nothing
    rows = deviation_rows(problem, θ, s.loss.subset)
    log_tables(log, problem, title, θ, s.shown, rows, s.loss.subset)
    copyto!(s.shown, θ)
    return nothing
end

# The names of the values of an iteration in the file: the parameters and, when the history has
# them, the losses of the groups, by the position of the group.
function iteration_columns(s::RobustSearch)
    problem, r = s.loss.problem, s.recorder
    problem isa FitProblem || return String[]
    names = collect(String, string.(free_names(problem.space)))
    records_groups(r) && append!(names, ("loss_$i" for i in eachindex(problem.data.groups)))
    return names
end

records_groups(r::Recorder) = r.level === :full && r.history !== nothing

# The bar of the log follows the iterations of a search; the inner search of the start has its
# own count, so it only names its stage.
function follow_log!(s::RobustSearch, user)
    log = s.log
    log === nothing && return user
    monitor_of() = s.recorder.monitor
    return (state, l) -> begin
        iteration, r = monitor_of().iterations, s.recorder
        θ = state.u .* r.scale
        history = r.history
        # the recorder has just added this iteration to the history
        values =
            history !== nothing && records_groups(r) ? [θ; history.group_losses[end]] : θ
        log_values!(log, iteration, l, values)
        log_iteration!(log, iteration, s.loss.best)
        user === nothing ? false : user(state, l)
    end
end

# Whether the fit must end now, whatever the stages that are left.
finished(s::RobustSearch) =
    s.stopped || remaining(s) <= 0 || s.recorder.monitor.stop === :validation

# A solver without derivatives that is slow in a narrow valley gains from a new start, so one stage
# does not take the whole budget.
stage_budget(s::RobustSearch, stage::ChainStage) =
    uses_gradient(stage) ? remaining(s) :
    min(remaining(s), ROBUST_EVALUATIONS * (length(s.loss.θ) + 1))

# Run one stage from the best point, and say whether it lowered the loss.
function run_stage!(
    s::RobustSearch,
    stage::ChainStage;
    step = nothing,
    maxiters::Int = stage_budget(s, stage),
    lower = s.lower,
    upper = s.upper,
)
    g, r = s.loss, s.recorder
    log_stage_start!(s.log, stage_name(stage))
    log_columns!(s.log, iteration_columns(s))
    before, θ_before = g.best, copy(g.θ)
    s.lost < 0 && (s.lost = unsolved_points(g, g.θ))
    counted = r.monitor.iterations
    # the solvers of NLopt and the stages of the chain end by their own tolerances
    r.monitor = with_window(r.monitor, stage_kind(stage) === :first ? STAGNATION_WINDOW : 0)
    forget!(r.monitor)
    if !isempty(s.stages) && r.history !== nothing && !isempty(r.history.iteration)
        push!(r.history.events, (; iteration = r.history.iteration[end], kind = :switch))
    end
    message = try
        stage_solve!(stage, s, lower, upper, step, maxiters)
    catch err
        err isa InterruptException && rethrow()
        first(sprint(showerror, err), 300)
    end
    r.segment += 1
    improved = improves(before, g.best)
    status = improved ? :improved : isempty(message) ? :confirmed : :failed
    if improved
        # a lower loss with more points without a value is not better: those points count by their
        # estimate, so a stage would trade the points for it
        lost = unsolved_points(g, g.θ)
        if lost > s.lost
            message = "it left $(lost - s.lost) more points without a value"
            g.θ, g.best = θ_before, before
            improved, status = false, :lost
        else
            s.lost = lost
        end
    end
    push_stage!(
        s,
        (;
            method = stage_name(stage),
            before,
            loss = g.best,
            evaluations = r.monitor.iterations - counted,
            status,
            message,
        ),
    )
    return improved
end

# A solver of Optimization.jl.
function stage_solve!(stage::SolverStage, s::RobustSearch, lower, upper, step, maxiters)
    g, r = s.loss, s.recorder
    gradient = uses_gradient(stage)
    callback = (state, l) -> begin
        # inside a box the solvers of Optim report the loss plus the barrier of the bounds, so the
        # loss of their iterates is calculated here
        record!(r, state, gradient ? g(state.u) : l)
    end
    solver = robust_solver(stage.solver, lower, upper, step, s.noisy)
    solver isa OptimizationNOMAD.NOMADOpt &&
        return nomad_solve!(solver, s, lower, upper, maxiters)
    solver isa OptimizationCMAEvolutionStrategy.CMAEvolutionStrategyOpt &&
        return cmaes_solve!(solver, s, lower, upper, step, maxiters, callback)
    # a derivative that the model cannot carry fails here, and the next solver needs none
    chosen = automatic_ad(solver, s.ad, s.hint)
    f =
        chosen === nothing ? Optimization.OptimizationFunction(g) :
        Optimization.OptimizationFunction(g, chosen)
    u0 = clamp.(g.θ ./ g.scale, lower, upper)
    box = any(isfinite, lower) || any(isfinite, upper)
    problem =
        box ? Optimization.OptimizationProblem(f, u0; lb = lower, ub = upper) :
        Optimization.OptimizationProblem(f, u0)
    options =
        !gradient && is_nlopt(solver) ?
        (; reltol = s.noisy ? ROBUST_NOISE : NLOPT_RELTOL, abstol = ROBUST_ZERO) : (;)
    solution = Optimization.solve(problem, solver; maxiters, callback, options...)
    gradient && g(Vector{Float64}(solution.u))
    return ""
end

# The best of some candidates, as one stage.
function run_candidates!(s::RobustSearch, method::Symbol, candidates)
    g = s.loss
    before, counted = g.best, g.evaluations
    for θ in candidates
        g(θ ./ g.scale)
    end
    s.lost = -1
    improved = improves(before, g.best)
    push_stage!(
        s,
        (;
            method,
            before,
            loss = g.best,
            evaluations = g.evaluations - counted,
            status = improved ? :improved : :confirmed,
            message = "",
        ),
    )
    return improved
end

# The grid of the start over the whole box.
run_grid!(s::RobustSearch, lo, hi, θ0, m::Int) =
    length(θ0) <= length(HALTON_PRIMES) &&
    run_candidates!(s, :grid, start_candidates(lo, hi, θ0, m))

# Both sides of each parameter at some distances of the result. The loss has a step where a point
# loses its solution, and a solver stops in front of it although the loss is lower behind. A lower
# loss with fewer points that have a value is not better: the points that are lost count by their
# estimate, so the search would trade the points for it.
function run_probes!(s::RobustSearch, lo, hi)
    g = s.loss
    θ, before = copy(g.θ), g.best
    lost = unsolved_points(g, θ)
    trial = GuardedLoss(g.problem, g.scale, g.subset, θ; g.memo)
    better = Tuple{Float64,Vector{Float64}}[]
    for j in eachindex(θ), δ in ROBUST_PROBES, side in (-1, 1)
        x = θ[j] + side * δ * (hi[j] - lo[j])
        lo[j] <= x <= hi[j] || continue
        candidate = copy(θ)
        candidate[j] = x
        l = trial(candidate ./ g.scale)
        improves(before, l) && push!(better, (l, candidate))
    end
    sort!(better; by = first)
    k = findfirst(c -> unsolved_points(g, c[2]) <= lost, better)
    k === nothing || (note!(g, better[k][2], better[k][1]); s.lost = -1)
    push_stage!(
        s,
        (;
            method = :probes,
            before,
            loss = g.best,
            evaluations = trial.evaluations,
            status = k === nothing ? :confirmed : :improved,
            message = "",
        ),
    )
    return k !== nothing
end

# The chain, again from each better point that the probes find; a chain that loses points on the way
# is undone.
function run_probed_chain!(s::RobustSearch, lo, hi; step = nothing)
    g = s.loss
    confirmed = run_chain!(s; step)
    for _ = 1:ROBUST_CROSSINGS
        finished(s) && break
        run_probes!(s, lo, hi) || break
        θ, best = copy(g.θ), g.best
        lost = unsolved_points(g, θ)
        confirmed = run_chain!(s; step = ROBUST_CHECK_STEP)
        if unsolved_points(g, g.θ) > lost
            g.θ, g.best = θ, best
            s.lost = lost
            log_note(s.log, "these stages left more points without a value: undone")
            log_state!(s, "the parameters from before these stages", g.θ)
            break
        end
    end
    return confirmed
end

# Each stage from the result of the one before, until a stage of each other kind has confirmed the
# result of the last stage that lowered the loss (or, when none did, every kind has confirmed the
# start); the stages on demand, and then the fallbacks, only when that does not happen. Returns
# whether the result was confirmed.
function run_chain!(s::RobustSearch; step = nothing)
    # a stage that failed (a model without dual numbers, for instance) is not tried again
    failed = Set(r.method for r in s.stages if r.status === :failed)
    alive = ChainStage[st for st in s.chain if !(stage_name(st) in failed)]
    stages = filter(st -> !is_fallback(st) && !is_on_demand(st), alive)
    confirmed = run_stages!(s, stages; step)
    # the stages of higher order: when the others did not confirm one another, or when the ones with
    # derivatives failed and only a solver without them is left
    on_demand = ChainStage[unwrap_stage(st) for st in alive if is_on_demand(st)]
    if !isempty(on_demand) && (!confirmed || !any(uses_gradient, stages)) && !finished(s)
        append!(stages, on_demand)
        confirmed = run_stages!(s, stages; step = ROBUST_CHECK_STEP)
    end
    confirmed && return true
    # the fallbacks, each more robust and more expensive than the one before: one that does not
    # lower the loss confirms the result, and the stages before it go on from one that does
    for fallback in filter(is_fallback, alive)
        finished(s) && return false
        improved =
            run_stage!(s, fallback; step = isempty(stages) ? step : ROBUST_CHECK_STEP)
        s.stages[end].status === :failed && continue
        improved || return true
        isempty(stages) || run_stages!(s, stages; step = ROBUST_CHECK_STEP) && return true
    end
    return false
end

# The stages in turn, from the best point, until a stage of each other kind has confirmed the
# result of the last one that lowered the loss; a stage that fails leaves `stages`.
function run_stages!(s::RobustSearch, stages::Vector{ChainStage}; step = nothing)
    isempty(stages) && return false
    improver = :none                    # the kind of the last stage that lowered the loss
    confirmed = Set{Symbol}()
    k = 0
    for stage = 1:ROBUST_STAGES
        (finished(s) || isempty(stages)) && return false
        k = mod1(k + 1, length(stages))
        current = stages[k]
        improved = run_stage!(s, current; step = stage == 1 ? step : ROBUST_CHECK_STEP)
        if s.stages[end].status === :failed
            deleteat!(stages, k)
            k -= 1
            continue
        end
        kind = stage_kind(current)
        if improved
            improver = kind
            empty!(confirmed)
        else
            push!(confirmed, kind)
        end
        all(st -> (q = stage_kind(st); q === improver || q in confirmed), stages) &&
            return true
    end
    return false
end

# The start from a cheaper problem (`search_problem`): a grid and one solver without derivatives.
# The parameters are a candidate of the real problem, which decides.
function start_from!(
    s::RobustSearch,
    quick::FitProblem,
    θ0,
    lo,
    hi,
    grid::Int,
    maxiters::Int,
)
    g = s.loss
    inner = GuardedLoss(quick, g.scale, g.subset, θ0)
    search = RobustSearch(
        inner,
        s.lower,
        s.upper,
        :finite,
        true,
        s.ad,
        Recorder(
            quick,
            nothing,
            g.scale,
            :none,
            false,
            nothing,
            1,
            FitMonitor(StopRules(; maxiters)),
            inner.memo,
        ),
        default_stages(:finite, length(θ0)),
        maxiters,
        empty(s.stages),
        false,
        -1,
        copy(θ0),
        s.log,
    )
    search.recorder.user = follow_log!(search, nothing)
    s.log === nothing || (s.log.inner = true)
    inner(θ0 ./ g.scale)
    run_grid!(search, lo, hi, θ0, grid)
    run_stage!(search, first(search.chain))
    s.log === nothing || (s.log.inner = false)
    before = g.best
    g(inner.θ ./ g.scale)
    s.lost = -1
    evaluations = inner.evaluations
    push_stage!(
        s,
        (;
            method = :search,
            before,
            loss = g.best,
            evaluations,
            status = improves(before, g.best) ? :improved : :confirmed,
            message = "",
        ),
    )
    return nothing
end

# The chain again from the start `θ0` of the problem, after a chain from the candidate of the
# search; the lower of the two results stays. Returns whether the result that stays was confirmed.
function run_from_start!(s::RobustSearch, θ0::Vector{Float64}, lo, hi, confirmed::Bool)
    g = s.loss
    θ, best = copy(g.θ), g.best
    g.best, g.θ = Inf, copy(θ0)
    log_note(s.log, "again from the start of the problem")
    copyto!(s.shown, θ0)
    g(θ0 ./ g.scale)
    s.lost = -1
    from_start = g.best
    again = run_probed_chain!(s, lo, hi)
    kept = g.best < best
    kept || ((g.θ, g.best) = (θ, best))
    s.lost = -1
    push_stage!(
        s,
        (;
            method = :from_start,
            before = from_start,
            loss = g.best,
            evaluations = 0,
            status = kept ? :improved : :confirmed,
            message = kept ?
                      "the start of the problem reached a lower loss than the search" :
                      "the search reached the lower loss",
        ),
    )
    return kept ? again : confirmed
end

# With derivatives the chain runs from the start of the problem first, and the search (a cheaper
# problem, `search_problem`) only when that chain did not confirm its result or left many points
# without a value: on ethanol + water (PR + MHV1 + NRTL) Levenberg-Marquardt from the start ends in
# 11 iterations where the search (545 evaluations) leads to a worse basin. The lower of the two
# results stays. Returns whether the result that stays was confirmed.
function run_from_search!(
    s::RobustSearch,
    quick::FitProblem,
    θ0::Vector{Float64},
    lo,
    hi,
    grid::Int,
    maxiters::Int,
    confirmed::Bool,
)
    g = s.loss
    θ, best = copy(g.θ), g.best
    g.best, g.θ = Inf, copy(θ0)
    log_note(s.log, "again from a search at the measured states")
    copyto!(s.shown, θ0)
    start_from!(s, quick, θ0, lo, hi, grid, maxiters)
    from_search = g.best
    again = run_probed_chain!(s, lo, hi; step = ROBUST_CHECK_STEP)
    kept = g.best < best
    kept || ((g.θ, g.best) = (θ, best))
    s.lost = -1
    push_stage!(
        s,
        (;
            method = :from_search,
            before = from_search,
            loss = g.best,
            evaluations = 0,
            status = kept ? :improved : :confirmed,
            message = kept ?
                      "the search reached a lower loss than the start of the problem" :
                      "the start of the problem reached the lower loss",
        ),
    )
    return kept ? again : confirmed
end

function robust_fit(
    problem::FitProblem;
    ad = :auto,
    subset::Symbol = :train,
    bounds::Bool = true,
    initial = nothing,
    maxiters::Integer = 1000,
    history::Symbol = :auto,
    scale = :auto,
    keep_best::Symbol = :final,
    patience::Union{Nothing,Integer} = nothing,
    callback = nothing,
    log = nothing,
    chain::SolverChain = SolverChain(),
    global_search::Symbol = chain.global_search,
    grid::Integer = chain.grid,
    search_penalty::Real = 100.0,
    global_time::Real = ROBUST_GLOBAL_TIME,
)
    # `:full` evaluates the model twice at each iteration, too much for solved points
    history === :auto &&
        (history = differentiation_hint(problem.build) === :finite ? :basic : :full)
    history in (:full, :basic, :none) || throw(
        ArgumentError("history is :auto, :full, :basic or :none, got $(repr(history))"),
    )
    global_search in (:auto, :always, :never) || throw(
        ArgumentError(
            "global_search is :auto, :always or :never, got $(repr(global_search))",
        ),
    )
    grid >= 1 || throw(ArgumentError("grid is at least 1, got $grid"))
    global_time >= 0 ||
        throw(ArgumentError("global_time is a time in seconds, got $global_time"))
    θ0 = start_values(problem, initial)
    n = length(θ0)
    n > 0 || throw(ArgumentError("every parameter of the problem is fixed"))
    lower, upper = free_lower(problem.space), free_upper(problem.space)
    bounds || (lower = fill(-Inf, n); upper = fill(Inf, n))
    s = parameter_scale(θ0, lower, upper, scale)
    lo, hi = search_box(θ0, lower, upper, s)
    validated = npoints(problem.data, :validation) > 0 && history === :full
    rules = StopRules(; keep_best, patience, maxiters, validated)
    # `initial` is a start that somebody chose (a round of the balance, another fit)
    quick =
        initial === nothing ? search_problem(problem; penalty = search_penalty) : nothing
    guarded = GuardedLoss(problem, s, subset, θ0)
    recorder = Recorder(
        problem,
        history === :none ? nothing : FitHistory(problem),
        s,
        history,
        validated,
        nothing,
        1,
        FitMonitor(rules),
        guarded.memo,
    )
    search = RobustSearch(
        guarded,
        lower ./ s,
        upper ./ s,
        differentiation_hint(problem.build),
        differentiation_hint(problem.build) === :finite || quick !== nothing,
        ad,
        recorder,
        chain_stages(chain, differentiation_hint(problem.build), n),
        Int(maxiters),
        empty(eltype(fieldtype(RobustSolution, :stages))[]),
        false,
        -1,
        copy(θ0),
        fit_log(log),
    )
    callback === nothing || (
        recorder.user =
            (state, l) -> callback(state, l) === true && (search.stopped = true)
    )
    recorder.user = follow_log!(search, recorder.user)

    initial === nothing && log_step("preparing the solver (a new session compiles it here)")
    # A mistake in the model or in the data shows here, where it is not taken as a failure of a solver.
    guarded(θ0 ./ s)
    lost_start = unsolved_points(guarded, θ0)
    log_start!(search.log, problem, Int(maxiters), lost_start)
    # (a start without any value says nothing of the parameters)
    if initial === nothing &&
       lost_start < npoints(problem.data, subset) &&
       !has_effect(problem, s, subset, θ0, lo, hi, guarded.best)
        @warn "no free parameter changes the loss ($(join(free_names(problem.space), ", "))), so there is nothing to fit: the model does not use them for these data, and `parameter_catalogue(model)` has the ones that it uses"
        log_finish!(search.log, :NoEffect, guarded.best, lost_start)
        return FitResult(
            problem,
            θ0,
            :NoEffect,
            RobustSolution(search.stages, lost_start, lost_start);
            history = recorder.history,
        )
    end
    in_trouble(lost) = lost > ROBUST_UNSOLVED * npoints(problem.data, subset)
    # (a chain with stages of the user runs only those, unless it asks for the parcels)
    asked = chain.stages === nothing || chain.parcels isa Int ? chain.parcels : 0
    count = initial === nothing ? parcel_count(asked, problem, subset, search.hint) : 0
    count > 0 && start_from_parcels!(search, θ0, lo, hi, count)
    if quick !== nothing && search.hint === :forward
        # with derivatives: the start of the problem first, the search only when needed
        confirmed = run_probed_chain!(search, lo, hi)
        lost = unsolved_points(guarded, guarded.θ)
        if (!confirmed || in_trouble(lost)) && !finished(search)
            confirmed = run_from_search!(
                search,
                quick,
                θ0,
                lo,
                hi,
                Int(grid),
                min(Int(maxiters), 200),
                confirmed,
            )
        end
    else
        if quick !== nothing
            start_from!(search, quick, θ0, lo, hi, Int(grid), min(Int(maxiters), 200))
        elseif in_trouble(lost_start)
            run_grid!(search, lo, hi, θ0, ROBUST_GRID)
        end
        confirmed = run_probed_chain!(
            search,
            lo,
            hi;
            step = quick === nothing ? nothing : ROBUST_CHECK_STEP,
        )
        # The search may lead to another basin than the start of the problem (the measured state
        # is a poor stand-in for the solved points near a critical point, or at a pure feed): the
        # chain runs from the start too, and the lower loss wins.
        if quick !== nothing && !finished(search)
            confirmed = run_from_start!(search, θ0, lo, hi, confirmed)
        end
    end

    # Nothing moved from the start, or points are still lost: look at the whole box once.
    lost = unsolved_points(guarded, guarded.θ)
    needed =
        global_search === :always || (
            global_search === :auto &&
            quick === nothing &&         # its grid has seen the whole box
            (in_trouble(lost) || (initial === nothing && !any_gain(search)))
        )
    if needed && !finished(search)
        budget = min(remaining(search), ROBUST_GLOBAL * (n + 1))
        affordable =
            global_search === :always ||
            affordable_global(problem, guarded.θ, subset, budget, global_time)
        if affordable && run_stage!(
            search,
            SolverStage(:global_direct);
            maxiters = budget,
            lower = lo ./ s,
            upper = hi ./ s,
        )
            confirmed = run_probed_chain!(search, lo, hi; step = ROBUST_CHECK_STEP)
            lost = unsolved_points(guarded, guarded.θ)
        end
    end

    θ = guarded.θ
    monitor = recorder.monitor
    if keep_best === :validation && monitor.best !== nothing
        θ = monitor.best
        lost = unsolved_points(guarded, θ)
    end
    in_trouble(lost - lost_start) &&
        @warn "the model has no value for $lost of $(npoints(problem.data, subset)) points at the fitted parameters ($lost_start at the start); they count in the loss by their estimate or by the `penalty`: `group_report(result)` says in which properties"
    retcode =
        search.stopped ? :Terminated :
        monitor.stop === :validation ? :EarlyStopped :
        confirmed ? :Success : remaining(search) <= 0 ? :MaxIters : :Stalled
    log_state!(search, "the parameters of the result", θ)
    log_finish!(search.log, retcode, objective(problem, θ; subset), lost)
    return FitResult(
        problem,
        θ,
        retcode,
        RobustSolution(search.stages, lost_start, lost);
        history = recorder.history,
    )
end

# Whether the free parameters change the loss at all: it is compared with `reference`, the loss at `θ0`, at
# states where all of them moved. The first one that differs is enough, so this costs one evaluation.
function has_effect(problem, scale, subset, θ0::Vector{Float64}, lo, hi, reference)
    trial = GuardedLoss(problem, scale, subset, θ0)
    for share in ROBUST_EFFECT
        # to the side with more room
        θ = map(θ0, lo, hi) do x, l, h
            x + (h - x >= x - l ? share : -share) * (h - l)
        end
        trial(θ ./ scale) == reference || return true
    end
    return false
end

# Whether the global search fits in `limit` seconds, from the time of one evaluation; a warning when not.
function affordable_global(problem, θ, subset, evaluations::Int, limit::Real)
    seconds_each = @elapsed objective(problem, θ; subset)
    expected = evaluations * seconds_each
    expected <= limit && return true
    @warn "the global search was skipped: its $evaluations evaluations would take about $(max(1, round(Int, expected / 60))) min, more than the $(round(Int, limit / 60)) min of `global_time`; `global_search = :always` runs it"
    return false
end

any_gain(s::RobustSearch) = any(r -> r.status === :improved, s.stages)

function start_values(problem::FitProblem, initial)
    n = nfree(problem.space)
    initial === nothing && return Vector{Float64}(free_initial(problem.space))
    length(initial) == n || throw(
        DimensionMismatch(
            "`initial` has $(length(initial)) values and there are $n free parameters",
        ),
    )
    return Vector{Float64}(initial)
end
