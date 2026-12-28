# The log of a fit: what the solver is doing while it runs, apart from the log of the database
# (`audit.log`, the permanent changes to the data on disk).

"""
    FitLog(; level = :normal, io = stderr, file = nothing, progress = :auto, every = 10)

What a fit reports while it runs, given to [`fit_model`](@ref) and [`fit_parameters`](@ref) as
`log`. It is separate from the log of the database (`audit.log`), which records only the changes
to the data on disk.

  - `level`: `:quiet` (nothing), `:normal` (a line for each step before the fit, at the start and at
    the end of each stage of the solver, at each round of the balance and at the end of the fit) or
    `:verbose` (also every `every` iterations).
  - `io`: where the lines go (`stderr` by default, like the progress of the downloads).
  - `file`: the path of a text file that also gets every line, with the time of day; a fit appends
    to it.
  - `progress`: a line at the bottom that moves while the fit works, with what it does now, the time
    since it began and, once the solver runs, a bar of its iterations against `maxiters` and the best
    loss (`:auto`: when `io` is a terminal and `level` is not `:quiet`; `true`, `false`). Another
    thread draws it, so the time also moves during a long calculation; Julia started with a single
    thread draws it only between the iterations.

`log = :normal` (and the other levels) is short for `FitLog(; level)`.
"""
mutable struct FitLog
    const level::Symbol
    const io::IO
    const file::Union{Nothing,String}
    const progress::Bool
    const every::Int
    # the line at the bottom: a spinner before the solver, then the bar of its iterations
    bar::Union{Nothing,ProgressMeter.Progress,ProgressMeter.ProgressUnknown}
    # when the work and its present fit (a round of the balance is a fit) began
    began::Float64
    started::Float64
    stage_started::Float64
    stage::String
    loss::Float64
    # the stages of the search of the start (`search_problem`) are its own lines
    inner::Bool
    # the fit and the task that moves the clock write in turns
    const lock::ReentrantLock
    # where ProgressMeter draws, before the text goes to `io` at once
    const canvas::IOBuffer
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
        time(),
        "",
        NaN,
        false,
        ReentrantLock(),
        IOBuffer(),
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
    @lock log.lock begin
        # the line goes above the bar, which is drawn again at its next update
        clear_bar(log)
        write_now(log.io, String(text) * "\n")
    end
    if log.file !== nothing
        open(log.file, "a") do f
            println(f, Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS"), "  ", text)
        end
    end
    return nothing
end

clear_bar(log::FitLog) = log.bar === nothing || write_now(log.io, "\r\e[K")

# A write to a terminal waits for the event loop of Julia, which a long calculation in the main
# thread holds: the task of the line at the bottom would stop at its first drawing. The streams of
# `Core` write without that wait.
function write_now(io::IO, text::String)
    if io isa Base.TTY && io === stderr
        write(Core.stderr, text)
    elseif io isa Base.TTY && io === stdout
        write(Core.stdout, text)
    else
        write(io, text)
        flush(io)
    end
    return nothing
end

# A sleep of the thread, since `sleep` waits for the same event loop. The garbage collector does not
# wait for the thread meanwhile (`gc_safe`).
@static if Sys.iswindows()
    thread_sleep(s::Real) = @ccall gc_safe = true Sleep(round(UInt32, 1000s)::UInt32)::Cvoid
else
    thread_sleep(s::Real) =
        @ccall gc_safe = true usleep(round(UInt32, 1.0e6s)::UInt32)::Cint
end

# ---- the line at the bottom -------------------------------------------------------------------

const CLOCK_INTERVAL = 0.5      # seconds between two drawings of the line
const CLOCK_NAP = 0.02          # seconds that the thread of the line sleeps before it serves other tasks

# The time since the start of the work, as `1:05`.
function clock(t::Real)
    minutes, s = divrem(floor(Int, t), 60)
    return string(minutes, ":", lpad(s, 2, '0'))
end

canvas(log::FitLog) = IOContext(
    log.canvas,
    :displaysize => displaysize(log.io),
    :color => get(log.io, :color, false),
)

spinner(log::FitLog) = ProgressMeter.ProgressUnknown(;
    desc = "fit",
    spinner = true,
    output = canvas(log),
    dt = 0.0,
)

iteration_bar(log::FitLog, maxiters::Int) = ProgressMeter.Progress(
    maxiters;
    desc = "fit ",
    output = canvas(log),
    dt = CLOCK_INTERVAL / 2,
    barlen = 30,
)

# Draw the line again: what the fit does now and, in the bar, the time and the best loss. The
# spinner of ProgressMeter has a clock of its own.
function draw_bar!(log::FitLog)
    bar = log.bar
    if bar isa ProgressMeter.ProgressUnknown
        ProgressMeter.next!(bar; step = 0, desc = "fit: $(log.stage)")
    elseif bar isa ProgressMeter.Progress
        loss = isnan(log.loss) ? "" : " $(short(log.loss))"
        elapsed = clock(time() - log.began)
        ProgressMeter.update!(bar; desc = "fit $elapsed $(log.stage)$loss ")
    end
    write_now(log.io, String(take!(log.canvas)))
    return nothing
end

# The threads other than the one that calculates: the main task of a script runs in the pool `:interactive`, and the code of the
# REPL may run in either one.
clock_pool() =
    Threads.threadpool() === :default && Threads.nthreads(:interactive) > 0 ? :interactive :
    :default

# Messages of the package (`@info`, `@warn`) go above the line at the bottom too.
struct AboveBar{L<:CoreLogging.AbstractLogger} <: CoreLogging.AbstractLogger
    logger::L
    log::FitLog
end
CoreLogging.min_enabled_level(l::AboveBar) = CoreLogging.min_enabled_level(l.logger)
CoreLogging.shouldlog(l::AboveBar, args...) = CoreLogging.shouldlog(l.logger, args...)
CoreLogging.catch_exceptions(l::AboveBar) = CoreLogging.catch_exceptions(l.logger)
function CoreLogging.handle_message(l::AboveBar, args...; kwargs...)
    @lock l.log.lock begin
        clear_bar(l.log)
        CoreLogging.handle_message(l.logger, args...; kwargs...)
    end
end

# The log of the fit that is running, for the steps that do not take it as an argument.
const CURRENT_LOG = ScopedValue{Union{Nothing,FitLog}}(nothing)

"""
    with_fit_log(f, log)

Run `f(log)` with `log` (as [`fit_log`](@ref) reads it) as the log of the fit, which
[`log_step`](@ref) writes in, and with the line at the bottom moving until `f` ends. A fit inside
another one with the same log goes on with its line.

`f` is called through `invokelatest`, so that the compiler does not see it from here: Julia would
otherwise compile the whole fit, a minute or more in a new session, before the line is drawn.
"""
function with_fit_log(@nospecialize(f), log)
    log = fit_log(log)
    log === CURRENT_LOG[] && return invokelatest(f, log)
    return with(CURRENT_LOG => log) do
        log === nothing || !log.progress || log.level === :quiet ? invokelatest(f, log) :
        with_bar(f, log)
    end
end

# The task that draws the line while the fit works.
function move_clock(log::FitLog, working::Threads.Atomic{Bool})
    while working[]
        @lock log.lock (working[] && draw_bar!(log))
        for _ = 1:round(Int, CLOCK_INTERVAL/CLOCK_NAP)
            working[] || break
            thread_sleep(CLOCK_NAP)
            yield()
        end
    end
end

function with_bar(@nospecialize(f), log::FitLog)
    log.began = time()
    log.stage, log.loss = "starting (a new session compiles the code first)", NaN
    log.bar = spinner(log)
    # the first drawing here: the task would wait for the compiler if `f` came first
    draw_bar!(log)
    working = Threads.Atomic{Bool}(true)
    # with a single thread the sleep of the task would stop the fit
    several = Threads.nthreads(:default) + Threads.nthreads(:interactive) > 1
    several && Threads.@spawn clock_pool() move_clock(log, working)
    try
        return CoreLogging.with_logger(
            () -> invokelatest(f, log),
            AboveBar(CoreLogging.current_logger(), log),
        )
    finally
        # the task sees it at its next turn; nothing waits for it
        @lock log.lock begin
            working[] = false
            clear_bar(log)
            log.bar = nothing
        end
    end
end

# A step of the work before the solver, or a round of the balance.
function log_step(text::AbstractString)
    log = CURRENT_LOG[]
    log === nothing && return nothing
    @lock log.lock (log.stage = text)
    log_line(log, "fit: $text")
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
    log.bar === nothing || @lock log.lock begin
        log.bar, log.loss = iteration_bar(log, maxiters), NaN
    end
    return nothing
end

function log_stage_start!(log, name::Symbol)
    log === nothing && return nothing
    @lock log.lock (log.stage = string(name))
    log.stage_started = time()
    log_line(
        log,
        string(
            log.inner ? "    search: " : "  ",
            rpad(name, log.inner ? 12 : 27),
            "started",
        ),
    )
    return nothing
end

# An iteration of the solver: the bar, and a line every `every` iterations when verbose.
function log_iteration!(log, iteration::Int, loss::Real)
    log === nothing && return nothing
    @lock log.lock begin
        bar = log.bar
        log.loss = loss
        if bar isa ProgressMeter.Progress
            # a full bar would end the line, and the fit goes on
            bar.counter = min(iteration, bar.n - 1)
            draw_bar!(log)
        end
    end
    log.level === :verbose &&
        iteration % log.every == 0 &&
        log_line(log, "    iteration $iteration: loss $(short(loss))")
    return nothing
end

function log_stage_end!(log, row)
    log === nothing && return nothing
    text = string(
        log.inner ? "    search: " : "  ",
        rpad(row.method, log.inner ? 12 : 27),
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
    log_line(
        log,
        "fit: $retcode, loss $(short(loss)) in $(seconds(time() - log.started))" *
        (lost > 0 ? ", $lost points without a value" : ""),
    )
    return nothing
end
