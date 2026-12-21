# The log of a fit: what the solver is doing while it runs, apart from the log of the database
# (`audit.log`, the permanent changes to the data on disk).

"""
    FitLog(; level = :normal, io = stderr, file = nothing, progress = :auto, every = 10)

What a fit reports while it runs, given to [`fit_model`](@ref) and [`fit_parameters`](@ref) as
`log`. It is separate from the log of the database (`audit.log`), which records only the changes
to the data on disk.

  - `level`: `:quiet` (nothing), `:normal` (one line at the start, at the end of each stage of the
    solver and at the end of the fit) or `:verbose` (also every `every` iterations).
  - `io`: where the lines go (`stderr` by default, like the progress of the downloads).
  - `file`: the path of a text file that also gets every line, with the time of day; a fit appends
    to it.
  - `progress`: a bar of the iterations of the fit against `maxiters`, with the stage and the best
    loss (`:auto`: when `io` is a terminal and `level` is not `:quiet`; `true`, `false`).

`log = :normal` (and the other levels) is short for `FitLog(; level)`.
"""
mutable struct FitLog
    const level::Symbol
    const io::IO
    const file::Union{Nothing,String}
    const progress::Bool
    const every::Int
    bar::Union{Nothing,ProgressMeter.Progress}
    started::Float64
    stage_started::Float64
    stage::String
    # the stages of the search of the start (`search_problem`) are its own lines
    inner::Bool
end

function FitLog(;
    level::Symbol = :normal,
    io::IO = stderr,
    file::Union{Nothing,AbstractString} = nothing,
    progress = :auto,
    every::Integer = 10,
)
    level in (:quiet, :normal, :verbose) ||
        throw(ArgumentError("level is :quiet, :normal or :verbose, got $(repr(level))"))
    progress in (:auto, true, false) ||
        throw(ArgumentError("progress is :auto, true or false, got $(repr(progress))"))
    every >= 1 || throw(ArgumentError("every is at least 1, got $every"))
    bar = progress === :auto ? (io isa Base.TTY && level !== :quiet) : progress
    file === nothing || mkpath(dirname(abspath(file)))
    return FitLog(
        level,
        io,
        file === nothing ? nothing : String(file),
        bar,
        Int(every),
        nothing,
        time(),
        time(),
        "",
        false,
    )
end

# The log of the keyword `log`: `nothing` is none.
fit_log(::Nothing) = nothing
fit_log(log::FitLog) = log
fit_log(level::Symbol) = level === :none ? nothing : FitLog(; level)
fit_log(x) = throw(
    ArgumentError("log is a FitLog, :quiet, :normal, :verbose or nothing, got $(repr(x))"),
)

# One line of the log, on `io` and in the file.
function log_line(log::FitLog, text::AbstractString)
    log.level === :quiet && return nothing
    if log.bar !== nothing
        # the line goes above the bar, which is drawn again at its next update
        print(log.io, "\r\e[K")
    end
    println(log.io, text)
    if log.file !== nothing
        open(log.file, "a") do f
            println(f, Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS"), "  ", text)
        end
    end
    return nothing
end

seconds(t) = string(round(t; digits = t < 10 ? 2 : 1), " s")
short(x::Real) = isfinite(x) ? string(round(x; sigdigits = 6)) : string(x)

# The start of a fit: what it fits, with how many points, and the budget.
function log_start!(log, problem::FitProblem, maxiters::Int, lost::Int)
    log === nothing && return nothing
    log.started = time()
    names = join(string.(free_names(problem.space)), ", ")
    log_line(
        log,
        "fit: $(npoints(problem.data, :train)) points in $(length(problem.data.groups)) groups, " *
        "free parameters $names, at most $maxiters iterations" *
        (lost > 0 ? "; $lost points without a value at the start" : ""),
    )
    if log.progress && log.level !== :quiet
        log.bar = ProgressMeter.Progress(
            maxiters;
            desc = "fit ",
            output = log.io,
            dt = 0.5,
            barlen = 30,
        )
    end
    return nothing
end

function log_stage_start!(log, name::Symbol)
    log === nothing && return nothing
    log.stage = string(name)
    log.stage_started = time()
    return nothing
end

# An iteration of the solver: the bar, and a line every `every` iterations when verbose.
function log_iteration!(log, iteration::Int, loss::Real)
    log === nothing && return nothing
    bar = log.bar
    bar === nothing || ProgressMeter.update!(
        bar,
        min(iteration, bar.n);
        desc = "fit $(log.stage) $(short(loss)) ",
    )
    log.level === :verbose &&
        iteration % log.every == 0 &&
        log_line(log, "    iteration $iteration: loss $(short(loss))")
    return nothing
end

function log_stage_end!(log, row)
    log === nothing && return nothing
    text = string(
        log.inner ? "    search: " : "  ",
        rpad(row.method, log.inner ? 12 : 20),
        rpad(row.status, 10),
        short(row.before),
        " -> ",
        short(row.loss),
        "  (",
        row.evaluations,
        " iterations, ",
        seconds(time() - log.stage_started),
        ")",
        isempty(row.message) ? "" : ": $(row.message)",
    )
    log_line(log, text)
    return nothing
end

function log_finish!(log, retcode::Symbol, loss::Real, lost::Int)
    log === nothing && return nothing
    bar = log.bar
    if bar !== nothing
        ProgressMeter.finish!(bar)
        log.bar = nothing
    end
    log_line(
        log,
        "fit: $retcode, loss $(short(loss)) in $(seconds(time() - log.started))" *
        (lost > 0 ? ", $lost points without a value" : ""),
    )
    return nothing
end
