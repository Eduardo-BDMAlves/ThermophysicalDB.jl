# The backend `:least_squares` of `fit_parameters`: a damped Gauss-Newton search (Levenberg-Marquardt)
# for the models whose derivatives in the parameters are known exactly, with the stopping rules,
# the history and the balance of the groups of every other fit.

"""
    LeastSquaresSystem(residuals!, group, points)

The loss of a [`FitProblem`](@ref) on one subset as a sum of squares, for the backend
`:least_squares` of [`fit_parameters`](@ref). `residuals!(r, J, θ)` fills the residuals, one for
each point, so that `sum(abs2, r) / 2` is the [`objective`](@ref) of the problem, and their Jacobian
in the free parameters when `J` is not `nothing`; it returns how many points have no value of the
model. `group` has the group of the data that each residual belongs to.

A model gets the backend by a method of `ThermophysicalDB.least_squares_system(problem, subset)`
for its `build` that returns one of these.
"""
struct LeastSquaresSystem{F}
    residuals!::F
    group::Vector{Int}
end

Base.length(s::LeastSquaresSystem) = length(s.group)

least_squares_system(problem::FitProblem, ::Symbol) = throw(
    ArgumentError(
        "the backend :least_squares needs a model with exact derivatives in its parameters (the departure functions of `departure_problem`), got a problem of $(nameof(typeof(problem.build))); use `backend = :optimization`",
    ),
)

# The damping of the first step, and how many times a step is shortened before the search gives up.
const DAMPING_START = 1.0e-3
const DAMPING_MIN = 1.0e-12
const DAMPING_UP = 4.0
const DAMPING_DOWN = 3.0
const DAMPING_TRIALS = 12
# The window of the stop by stagnation when the caller gives none.
const LEAST_SQUARES_WINDOW = 5

# The step of the damped normal equations, solved by a QR of the stacked system (a normal matrix
# would square the condition number): `J' r` with the ridge to the anchor and the damping scaled
# by the columns of `J` (Marquardt). Also the decrease of the loss that the linear model expects.
function damped_step(J, r, θ, anchor, ridge, μ)
    n = length(θ)
    sr = sqrt(ridge)
    squares = vec(sum(abs2, J; dims = 1))
    d = sqrt.(max.(squares, 1.0e-12 * max(1.0, maximum(squares; init = 0.0))))
    A = [J; sr * Matrix{Float64}(I, n, n); sqrt(μ) * Diagonal(d)]
    b = [-r; -sr .* (θ .- anchor); zeros(n)]
    step = A \ b
    before = (sum(abs2, r) + ridge * sum(abs2, θ .- anchor)) / 2
    after = (sum(abs2, r .+ J * step) + ridge * sum(abs2, θ .+ step .- anchor)) / 2
    return step, before - after
end

# The loss of each group before the balance, from the residuals.
function residual_group_losses(r, group::Vector{Int}, balance::Vector{Float64}, n::Int)
    losses = zeros(n)
    for (q, g) in enumerate(group)
        losses[g] += abs2(r[q]) / 2
    end
    isempty(balance) || (losses ./= balance)
    return losses
end

# The standard errors of the parameters from the Jacobian at the end and the variance of the
# residuals; `NaN` where the data do not determine them.
function least_squares_errors(r, J, ridge)
    m, n = size(J)
    m > n || return fill(NaN, n)
    s2 = sum(abs2, r) / (m - n)
    C = cholesky!(Symmetric(J' * J + ridge * I); check = false)
    issuccess(C) || return fill(NaN, n)
    return sqrt.(max.(diag(inv(C)) .* s2, 0.0))
end

function fit_backend(
    ::Val{:least_squares},
    problem::FitProblem;
    subset::Symbol = :train,
    bounds::Bool = true,
    initial = nothing,
    maxiters::Integer = 30,
    tolerance::Real = 1.0e-8,
    ridge::Real = 0.0,
    history::Symbol = :auto,
    keep_best::Symbol = :final,
    patience::Union{Nothing,Integer} = nothing,
    stagnation::Union{Nothing,NamedTuple} = nothing,
    restarts::Integer = 0,
    callback = nothing,
    verbose::Bool = false,
)
    ridge >= 0 || throw(ArgumentError("ridge is not negative, got $ridge"))
    maxiters >= 1 || throw(ArgumentError("maxiters is at least 1, got $maxiters"))
    tolerance > 0 || throw(ArgumentError("tolerance is positive, got $tolerance"))
    history === :auto && (history = :full)
    history in (:full, :basic, :none) || throw(
        ArgumentError("history is :auto, :full, :basic or :none, got $(repr(history))"),
    )
    space = problem.space
    bounds &&
        (any(isfinite, free_lower(space)) || any(isfinite, free_upper(space))) &&
        throw(
            ArgumentError(
                "the backend :least_squares has no bounds: give the parameters as numbers, or `bounds = false`",
            ),
        )
    # the ridge pulls to the start of the problem, also in the later rounds of the balance
    anchor = free_initial(space)
    θ = initial === nothing ? copy(anchor) : Vector{Float64}(initial)
    length(θ) == length(anchor) || throw(
        DimensionMismatch(
            "`initial` has $(length(θ)) values and there are $(length(anchor)) free parameters",
        ),
    )
    system = least_squares_system(problem, subset)
    m, n = length(system), length(θ)
    m > 0 || throw(
        ArgumentError("there are no points in the subset $(repr(subset)) of the data"),
    )
    watched = history === :full && npoints(problem.data, :validation) > 0
    validation = watched ? least_squares_system(problem, :validation) : nothing
    rules = StopRules(;
        keep_best,
        patience,
        stagnation,
        restarts,
        maxiters,
        validated = watched,
        stalls = true,
        default = (LEAST_SQUARES_WINDOW, Float64(tolerance)),
    )
    monitor = FitMonitor(rules)
    record = history === :none ? nothing : FitHistory(problem)
    λ = Float64(ridge)
    total(r, θ) = (sum(abs2, r) + λ * sum(abs2, θ .- anchor)) / 2

    r, J, trial_r = zeros(m), zeros(m, n), zeros(m)
    unsolved = system.residuals!(r, J, θ)
    current = total(r, θ)
    isfinite(current) || throw(
        ArgumentError("the loss at the start of the fit is $current: give another start"),
    )
    rv = validation === nothing ? Float64[] : zeros(length(validation))
    μ = DAMPING_START
    moved = 0.0
    iteration = 0
    fresh, converged = true, false
    event!(kind, iteration) =
        record === nothing || push!(record.events, (; iteration, kind))
    retcode::Symbol = :none
    while retcode === :none
        if fresh
            # a new iterate: what the history keeps and what the rules see
            fresh = false
            gradient = J' * r .+ λ .* (θ .- anchor)
            watch_loss!(monitor, current)
            held_out = NaN
            if validation !== nothing
                validation.residuals!(rv, nothing, θ)
                held_out = sum(abs2, rv) / 2
                watch_validation!(() -> copy(θ), monitor, held_out)
            end
            if record !== nothing
                push!(record.iteration, iteration)
                push!(record.round, 0)
                push!(record.loss, current)
                push!(record.validation, held_out)
                push!(record.gradient_norm, norm(gradient))
                push!(record.step, iteration == 0 ? NaN : moved)
                push!(record.parameters, copy(θ))
                push!(
                    record.group_losses,
                    history === :full ?
                    residual_group_losses(
                        r,
                        system.group,
                        problem.balance,
                        length(problem.data.groups),
                    ) : Float64[],
                )
            end
            verbose &&
                @info "fit_parameters (:least_squares)" iteration loss = current validation =
                    held_out damping = μ unsolved
            if converged
                retcode = :Success
                break
            end
            state = (; iter = iteration, u = θ, grad = gradient)
            if callback !== nothing && callback(state, current) === true
                retcode = :Stopped
                event!(:stop, iteration)
                break
            end
            if should_stop!(monitor)
                if monitor.stop === :stagnation && use_restart!(monitor)
                    μ = DAMPING_START        # longer steps again
                    event!(:restart, iteration)
                else
                    # a stagnation that the caller did not ask about is the convergence
                    retcode =
                        monitor.stop === :stagnation && stagnation === nothing ? :Success :
                        something(stop_retcode(monitor.stop), :Failure)
                    monitor.stop === :maxiters || event!(:stop, iteration)
                    break
                end
            end
        end

        # the longest step that lowers the loss
        accepted = false
        next, next_loss = θ, current
        expected = NaN                 # the decrease that the linear model gives the first step
        for trial = 1:DAMPING_TRIALS
            step, decrease = damped_step(J, r, θ, anchor, λ, μ)
            trial == 1 && (expected = decrease)
            next = θ .+ step
            system.residuals!(trial_r, nothing, next)
            next_loss = total(trial_r, next)
            if isfinite(next_loss) && next_loss < current
                accepted = true
                break
            end
            μ *= DAMPING_UP
        end
        if !accepted
            # a minimum: the linear model expects no decrease either, or the loss is at the
            # precision of the evaluation, next to that of the start
            system.residuals!(trial_r, nothing, anchor)
            at_minimum =
                expected <= max(tolerance, 1.0e-6) * current ||
                current <= tolerance * total(trial_r, anchor)
            if at_minimum
                retcode = :Success
            elseif use_restart!(monitor)
                event!(:restart, iteration)        # the damping stays: shorter steps are tried
            else
                retcode = :Stalled
                event!(:stop, iteration)
            end
            continue
        end
        decrease = current - next_loss
        moved = norm(next .- θ)
        θ = next
        iteration += 1
        unsolved = system.residuals!(r, J, θ)
        current = total(r, θ)
        fresh = true
        # a heavily damped step is short by itself: only a free one that changes nothing converged
        converged =
            μ <= 1 && (
                decrease <= tolerance * max(current, eps()) ||
                moved <= tolerance * (norm(θ) + tolerance)
            )
        μ = max(μ / DAMPING_DOWN, DAMPING_MIN)
    end
    if keep_best === :validation && monitor.best !== nothing && monitor.best != θ
        θ = monitor.best
        unsolved = system.residuals!(r, J, θ)
    end
    solution = (; stderror = least_squares_errors(r, J, λ), points = m, unsolved)
    return FitResult(problem, θ, retcode, solution; history = record)
end
