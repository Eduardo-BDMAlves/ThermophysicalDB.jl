# When a fit stops and which iterate it returns: the rules that every fit of the package shares
# (the solvers of Optimization.jl, the least-squares search and the empirical Helmholtz equations),
# so that an option means the same everywhere and a change reaches all of them.

# The smallest relative decrease and the window of `stagnation` when the caller gives none of them.
const STAGNATION_WINDOW = 25
const STAGNATION_TOLERANCE = 1.0e-9

# The rules of one fit: return the iterate of the lowest validation loss (`keep_best`), stop after
# `patience` iterations without a new one, take as stuck a search whose lowest loss fell by less
# than `tolerance` (relative) in `window` iterations (0: not watched), and start it again at most
# `restarts` times.
struct StopRules
    keep_best::Bool
    patience::Union{Nothing,Int}
    window::Int
    tolerance::Float64
    restarts::Int
    maxiters::Int
end

# `validated` says whether the validation points are watched, and `stalls` whether the search can
# tell by itself that it is stuck, so that `restarts` has a use without `stagnation`. `default` is
# the window and the tolerance without `stagnation`.
function StopRules(;
    keep_best::Symbol = :final,
    patience::Union{Nothing,Integer} = nothing,
    stagnation::Union{Nothing,NamedTuple} = nothing,
    restarts::Integer = 0,
    maxiters::Integer = typemax(Int),
    validated::Bool = true,
    stalls::Bool = false,
    default::Tuple{Int,Float64} = (0, 0.0),
)
    keep_best in (:final, :validation) ||
        throw(ArgumentError("keep_best is :final or :validation, got $(repr(keep_best))"))
    (keep_best === :validation || patience !== nothing) &&
        !validated &&
        throw(
            ArgumentError(
                "`keep_best = :validation` and `patience` need validation points (`fit_data(...; split = ...)`) and `history = :full`",
            ),
        )
    patience === nothing ||
        patience >= 1 ||
        throw(ArgumentError("patience is at least 1, got $patience"))
    restarts >= 0 || throw(ArgumentError("restarts is not negative, got $restarts"))
    restarts > 0 &&
        stagnation === nothing &&
        !stalls &&
        throw(
            ArgumentError(
                "`restarts` and `fallback` act when the search stagnates: give `stagnation = (window = 25, tolerance = 1e-9)`",
            ),
        )
    window, tolerance = default
    if stagnation !== nothing
        check_stagnation(stagnation)
        window = Int(get(stagnation, :window, STAGNATION_WINDOW))
        tolerance = Float64(get(stagnation, :tolerance, STAGNATION_TOLERANCE))
    end
    return StopRules(
        keep_best === :validation,
        patience === nothing ? nothing : Int(patience),
        window,
        tolerance,
        Int(restarts),
        Int(maxiters),
    )
end

# The fields of `stagnation`, checked where it is given.
function check_stagnation(s::NamedTuple)
    unknown = filter(k -> !(k in (:window, :tolerance)), keys(s))
    isempty(unknown) || throw(
        ArgumentError(
            "`stagnation` has the fields `window` and `tolerance`, got $(join(unknown, ", "))",
        ),
    )
    get(s, :window, 1) >= 1 ||
        throw(ArgumentError("the window of `stagnation` is at least 1, got $(s.window)"))
    get(s, :tolerance, 0.0) >= 0 || throw(
        ArgumentError("the tolerance of `stagnation` is not negative, got $(s.tolerance)"),
    )
    return s
end

# What a fit has seen so far. `best` is the iterate of the lowest validation loss (whatever the
# search keeps as one), `lowest` the lowest loss after each iteration since the last restart, and
# `stop` why the fit should end (`:none`, `:validation`, `:maxiters` or `:stagnation`).
mutable struct FitMonitor
    const rules::StopRules
    best_validation::Float64
    best::Any
    since_best::Int
    const lowest::Vector{Float64}
    iterations::Int
    restarts_left::Int
    stop::Symbol
end

FitMonitor(rules::StopRules) =
    FitMonitor(rules, Inf, nothing, 0, Float64[], 0, rules.restarts, :none)

# One more iteration with the loss that the search minimizes.
function watch_loss!(m::FitMonitor, loss::Real)
    m.iterations += 1
    before = isempty(m.lowest) ? Inf : m.lowest[end]
    push!(m.lowest, isfinite(loss) ? min(before, Float64(loss)) : before)
    return m
end

# The validation loss of the iterate that `iterate()` copies (called only for a new best).
function watch_validation!(iterate, m::FitMonitor, validation::Real)
    if validation < m.best_validation
        m.best_validation = validation
        m.best = iterate()
        m.since_best = 0
    else
        m.since_best += 1
    end
    return m
end

out_of_patience(m::FitMonitor) =
    m.rules.patience !== nothing && m.since_best >= m.rules.patience

# The lowest loss is compared, not the last one: a solver without derivatives reports every trial,
# most of them worse than the best.
function stagnated(m::FitMonitor)
    n, window = length(m.lowest), m.rules.window
    (window > 0 && n > window) || return false
    before, now = m.lowest[n-window], m.lowest[n]
    isfinite(before) || return false
    return before - now <= m.rules.tolerance * max(abs(before), floatmin(Float64))
end

# Whether the fit should end (or start again, for `:stagnation`) after the last iteration.
function should_stop!(m::FitMonitor)
    out_of_patience(m) && (m.stop = :validation)
    m.iterations > m.rules.maxiters && (m.stop = :maxiters)
    stagnated(m) && (m.stop = :stagnation)
    return m.stop !== :none
end

# The same monitor with another window of stagnation.
function with_window(m::FitMonitor, window::Int)
    r = m.rules
    tolerance = window == 0 || r.tolerance > 0 ? r.tolerance : STAGNATION_TOLERANCE
    rules = StopRules(r.keep_best, r.patience, window, tolerance, r.restarts, r.maxiters)
    return FitMonitor(
        rules,
        m.best_validation,
        m.best,
        m.since_best,
        m.lowest,
        m.iterations,
        m.restarts_left,
        m.stop,
    )
end

# The memory of the search since the last restart, erased; the best iterate stays.
function forget!(m::FitMonitor)
    empty!(m.lowest)
    m.stop = :none
    return m
end

# One of the restarts that are left, if any.
function use_restart!(m::FitMonitor)
    m.restarts_left > 0 || return false
    m.restarts_left -= 1
    forget!(m)
    return true
end

# The code that a result gives for the reason of a stop (`nothing` when the rules did not end it).
stop_retcode(stop::Symbol) =
    stop === :validation ? :EarlyStopped :
    stop === :stagnation ? :Stagnated : stop === :maxiters ? :MaxIters : nothing
