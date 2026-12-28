# The log of a fit: what the solver is doing while it runs, apart from the log of the database
# (`audit.log`, the permanent changes to the data on disk).

# One of the places where a log goes (`io`, the file): whether it has a line, and whether the next one
# begins a section, after an empty line.
mutable struct LogTarget
    written::Bool
    gap::Bool
end

end_section!(t::LogTarget) = (t.gap = t.written; nothing)

# What goes before the next line.
function begin_line!(t::LogTarget)
    gap = t.gap ? "\n" : ""
    t.written, t.gap = true, false
    return gap
end

"""
    FitLog(; level = :normal, io = stderr, file = nothing, progress = :auto, every = 10)

What a fit reports while it runs, given to [`fit_model`](@ref) and [`fit_parameters`](@ref) as
`log`. It is separate from the log of the database (`audit.log`), which records only the changes
to the data on disk.

  - `level`: `:quiet` (nothing), `:normal` (a line for each step before the fit, at the start and at
    the end of each stage of the solver, at each round of the balance and at the end of the fit) or
    `:verbose` (also every `every` iterations).
  - `io`: where the lines go (`stderr` by default, like the progress of the downloads).
  - `file`: the path of a text file that gets the whole history of the fit, with the time of day; a
    fit appends to it. Besides the lines of `io` it has every iteration of every solver at any level
    but `:quiet` (the loss, the parameters and the loss of each group of data), and the messages of
    the package (`@info`, `@warn`).
  - `progress`: a line at the bottom that moves while the fit works, with what it does now, the time
    since it began and, once the solver runs, a bar of its iterations against `maxiters` and the best
    loss (`:auto`: when `io` is a terminal and `level` is not `:quiet`; `true`, `false`). Another
    thread draws it, so the time also moves during a long calculation; Julia started with a single
    thread draws it only between the iterations.

After each stage of the solver that changes the parameters, the log has a table of them and one of the
deviations of each group; after each round of the balance, the weights and where they come from; and at
the end the parameters and the deviations before and after the fit.

The sections of the log (the steps before the fit, the parameters, the data, the initial model, each
round of the balance, a message of the package) have an empty line between them.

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
    # the names of the columns of the iterations in the file
    columns::Vector{String}
    const screen::LogTarget
    const record::LogTarget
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
        String[],
        LogTarget(false, false),
        LogTarget(false, false),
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

# One line of the log, on `io` and in the file (or in one of them).
function log_line(
    log::FitLog,
    text::AbstractString;
    on_screen::Bool = true,
    in_file::Bool = true,
)
    log.level === :quiet && return nothing
    @lock log.lock begin
        if on_screen
            # the line goes above the bar, which is drawn again at its next update
            clear_bar(log)
            write_now(log.io, string(begin_line!(log.screen), text, "\n"))
        end
        if in_file && log.file !== nothing
            open(log.file, "a") do f
                time_of_day = Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS")
                println(f, begin_line!(log.record), time_of_day, "  ", text)
            end
        end
    end
    return nothing
end

"""
    log_section(log)

End a section of the `log`: its next line comes after an empty one. Nothing is written until then, so
two calls together leave a single empty line, and a log does not begin with one.
"""
log_section(::Nothing) = nothing
function log_section(log::FitLog)
    @lock log.lock (end_section!(log.screen); end_section!(log.record))
    return nothing
end

# The empty line at the end of a fit: it separates the log from what the REPL prints, and from the
# next fit in the same file.
function close_log(log::FitLog)
    @lock log.lock begin
        log.screen.written && write_now(log.io, "\n")
        log.file !== nothing && log.record.written && open(println, log.file, "a")
        for t in (log.screen, log.record)
            t.written = t.gap = false
        end
    end
    return nothing
end

# Whether the log takes the tables of the fit.
takes_lines(::Nothing) = false
takes_lines(log::FitLog) = log.level !== :quiet

# To the first column, and the line erased. A carriage return does not do it: the terminal of Windows
# drops one that follows an end of line of the same thread, also when another thread has drawn the line
# at the bottom in between, and the text would go after that line.
const FIRST_COLUMN = "\e[1G"
const ERASE_LINE = FIRST_COLUMN * "\e[2K"

clear_bar(log::FitLog) = log.bar === nothing || write_now(log.io, ERASE_LINE)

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
    tinit = log.began,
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
    write_now(log.io, replace(String(take!(log.canvas)), '\r' => FIRST_COLUMN))
    return nothing
end

# The threads other than the one that calculates: the main task of a script runs in the pool `:interactive`, and the code of the
# REPL may run in either one.
clock_pool() =
    Threads.threadpool() === :default && Threads.nthreads(:interactive) > 0 ? :interactive :
    :default

# Messages of the package (`@info`, `@warn`) go above the line at the bottom, and to the file.
struct FitMessages{L<:CoreLogging.AbstractLogger} <: CoreLogging.AbstractLogger
    logger::L
    log::FitLog
    # the text of a message for the file, with the limits of `maxlog`
    text::IOBuffer
    writer::CoreLogging.ConsoleLogger
end

function FitMessages(logger::CoreLogging.AbstractLogger, log::FitLog)
    text = IOBuffer()
    writer = CoreLogging.ConsoleLogger(
        text,
        CoreLogging.BelowMinLevel;
        meta_formatter = message_label,
        show_limited = false,
    )
    return FitMessages(logger, log, text, writer)
end

# The label of a message in the file, without the path of the code that sends it.
message_label(level, args...) =
    (:normal, level == CoreLogging.Warn ? "Warning:" : string(level, ":"), "")

CoreLogging.min_enabled_level(l::FitMessages) = CoreLogging.min_enabled_level(l.logger)
CoreLogging.shouldlog(l::FitMessages, args...) = CoreLogging.shouldlog(l.logger, args...)
CoreLogging.catch_exceptions(l::FitMessages) = CoreLogging.catch_exceptions(l.logger)
function CoreLogging.handle_message(l::FitMessages, args...; kwargs...)
    log = l.log
    @lock log.lock begin
        # the messages go to `stderr`: another `io` does not have them, nor an empty line for them
        above = log.bar !== nothing || log.io === stderr
        if above
            clear_bar(log)
            log.screen.written && write_now(log.io, "\n")
        end
        CoreLogging.handle_message(l.logger, args...; kwargs...)
        above && (log.screen.written = log.screen.gap = true)
        log.file === nothing && return nothing
        CoreLogging.handle_message(l.writer, args...; kwargs...)
        lines = split(String(take!(l.text)), '\n'; keepempty = false)
        end_section!(log.record)
        foreach(line -> log_line(log, line; on_screen = false), lines)
        end_section!(log.record)
    end
    return nothing
end

# The log of the fit that is running, for the steps that do not take it as an argument.
const CURRENT_LOG = ScopedValue{Union{Nothing,FitLog}}(nothing)

"""
    with_fit_log(f, log)

Run `f(log)` with `log` (as `fit_log` reads it) as the log of the fit, which
`log_step` writes in, and with the line at the bottom moving until `f` ends. A fit inside
another one with the same log goes on with its line.

`f` is called through `invokelatest`, so that the compiler does not see it from here: Julia would
otherwise compile the whole fit, a minute or more in a new session, before the line is drawn.
"""
function with_fit_log(@nospecialize(f), log)
    log = fit_log(log)
    log === CURRENT_LOG[] && return invokelatest(f, log)
    return with(CURRENT_LOG => log) do
        takes_lines(log) || return invokelatest(f, log)
        messages = FitMessages(CoreLogging.current_logger(), log)
        result = CoreLogging.with_logger(messages) do
            log.progress ? with_bar(f, log) : invokelatest(f, log)
        end
        close_log(log)
        return result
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
        return invokelatest(f, log)
    finally
        # the task sees it at its next turn; nothing waits for it
        @lock log.lock begin
            working[] = false
            clear_bar(log)
            log.bar = nothing
        end
    end
end

"""
    log_part(k, n, name)

The title of the fit `k` of the `n` that make a fit in stages (a pure fluid, the mixture), in the log of
the fit that is running.
"""
function log_part(k::Integer, n::Integer, name::AbstractString)
    log = CURRENT_LOG[]
    takes_lines(log) || return nothing
    log_section(log)
    log_line(log, "=== fit $k of $n: $name ===")
    return log_section(log)
end

# A step of the work before the solver, or a round of the balance.
function log_step(text::AbstractString)
    log = CURRENT_LOG[]
    log === nothing && return nothing
    @lock log.lock begin
        log.stage = text
        # the bar, with its iterations and its loss, is that of the fit before this step
        log.bar isa ProgressMeter.Progress && (log.bar = spinner(log))
    end
    log_line(log, "fit: $text")
    return nothing
end

seconds(t) = string(round(t; digits = t < 10 ? 2 : 1), " s")
# `round` leaves the noise of its division in a small number (`1.8618800000000002e-18`): the digits
# are those of a `BigFloat`.
rounded(x::Real, digits::Int) = Float64(round(BigFloat(x); sigdigits = digits))
short(x::Real) = isfinite(x) ? string(rounded(x, 6)) : string(x)

# A remark between the stages of the solver.
log_note(::Nothing, ::AbstractString) = nothing
log_note(log::FitLog, text::AbstractString) = log_line(log, "  " * text)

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
    # the names of the columns of the iterations in the file
    if takes_lines(log) && log.file !== nothing
        for (i, g) in enumerate(problem.data.groups)
            text = "  loss_$i: the loss of $(g.property), $(brief_phase(g)), without its balance"
            log_line(log, text; on_screen = false)
        end
    end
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

# The iterations of a stage in the file, as a table: the loss of the iteration and the values of
# `log.columns` (the parameters, then the losses of the groups when the fit records them).
const ITERATION_WIDTH = 12

iteration_row(log::FitLog, first_ones, values) = string(
    log.inner ? "      " : "    ",
    lpad(first_ones[1], 9),
    lpad(first_ones[2], ITERATION_WIDTH + 2),
    (
        lpad(v, max(ITERATION_WIDTH, textwidth(c)) + 2) for
        (c, v) in zip(log.columns, values)
    )...,
)

function log_columns!(log, columns::Vector{String})
    (takes_lines(log) && log.file !== nothing) || return nothing
    log.columns = columns
    header = iteration_row(log, ("iteration", "loss"), columns)
    return log_line(log, header; on_screen = false)
end

function log_values!(log, iteration::Int, loss::Real, values)
    (takes_lines(log) && log.file !== nothing) || return nothing
    row = iteration_row(log, (iteration, short(loss)), (short(v) for v in values))
    return log_line(log, row; on_screen = false)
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
        # the file has the table of the iterations
        log_line(log, "    iteration $iteration: loss $(short(loss))"; in_file = false)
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
    log_section(log)
    return nothing
end
