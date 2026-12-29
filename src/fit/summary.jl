# What a fit is about to use, written in its log before the solver starts: the model and its
# parameters, the statistics of each group of the data, and how far the initial model is from them.

# ---- the statistics of the data ---------------------------------------------------------------

# The smallest and the largest finite value, or `nothing` when there is none.
function value_range(values)
    lo, hi = Inf, -Inf
    for v in values
        isfinite(v) || continue
        lo, hi = min(lo, v), max(hi, v)
    end
    return lo <= hi ? (Float64(lo), Float64(hi)) : nothing
end

"""
    data_summary(data::FitData) -> Vector{NamedTuple}

The statistics of each group of the data of a fit, over its training, validation and test points:
`property`, `phase`, `region`, the number of points `n` and of each subset (`train`, `validation`,
`test`), the number of `articles`, the ranges `(lowest, highest)` of the `temperature` (K), of the
`pressure` (Pa), of the other conditions (`others`, `name => range`) and of the `values` in the `unit`
of the group, the median expanded relative `uncertainty` (`k = 2`, a fraction, `NaN` when the data
have none) and the `weight` that the user and the critical region give to the group. A range is
`nothing` for a condition that the group does not have.
"""
function data_summary(data::FitData)
    return map(data.groups) do g
        range_of(name) = (
            i = findfirst(==(name), g.args);
            i === nothing ? nothing : value_range(g.conditions[i])
        )
        others = [
            String(a) => r for a in g.args if !(a in (:temperature, :pressure)) for
            r in (range_of(a),) if r !== nothing
        ]
        known = filter(isfinite, g.uncertainty)
        counts = map(s -> length(subset_range(g, s)), FIT_SUBSETS)
        (;
            property = g.property,
            phase = g.phase,
            region = g.region,
            n = length(g),
            train = counts[1],
            validation = counts[2],
            test = counts[3],
            articles = length(unique(g.reference)),
            temperature = range_of(:temperature),
            pressure = range_of(:pressure),
            others,
            values = value_range(v / g.to_si for v in g.y),
            unit = g.unit,
            uncertainty = isempty(known) ? NaN : median!(known),
            weight = get(data.group_weights, g.property, 1.0) * (
                g.region === :near_critical ?
                region_weight(data.critical_region, g.property) : 1.0
            ),
        )
    end
end

# ---- the text ---------------------------------------------------------------------------------

brief(x::Real) = isfinite(x) ? String(chopsuffix(string(rounded(x, 4)), ".0")) : "-"

# The unit of a row, `[kg/m3]`, written as in the headers (`T [K]`).
bracketed(unit::AbstractString) = isempty(unit) ? "-" : "[$unit]"

# The phase without its explanation, `Fluid (supercritical or subcritical phases)`.
brief_phase(g) = phase_label(replace(g.phase, r" \(.*\)$" => ""), g.region)

interval_text(::Nothing, factor = 1.0) = "-"
function interval_text((lo, hi)::Tuple, factor = 1.0)
    a, b = brief(lo * factor), brief(hi * factor)
    return a == b ? a : string(a, " to ", b)
end

# Lines with the columns of `rows` aligned under `header`: the text to the left, the numbers to the
# right (`left` is the number of columns of text). A column without any value is left out.
function aligned(header::Vector{String}, rows::Vector{Vector{String}}, left::Int)
    kept = [j for j in eachindex(header) if any(r -> r[j] != "-", rows)]
    widths =
        [maximum(r -> textwidth(r[j]), rows; init = textwidth(header[j])) for j in kept]
    line(r) = rstrip(
        join(((j <= left ? rpad : lpad)(r[j], w) for (j, w) in zip(kept, widths)), "  "),
    )
    return [line(header); map(line, rows)]
end

function data_lines(data::FitData)
    rows = data_summary(data)
    header = [
        "property",
        "phase",
        "points",
        "train/val/test",
        "articles",
        "T [K]",
        "p [kPa]",
        "other conditions",
        "values",
        "unit",
        "uncertainty [%]",
        "weight",
    ]
    table = map(rows) do r
        String[
            r.property,
            brief_phase(r),
            string(r.n),
            join((r.train, r.validation, r.test), "/"),
            string(r.articles),
            interval_text(r.temperature),
            interval_text(r.pressure, 1.0e-3),
            isempty(r.others) ? "-" :
            join((string(name, " ", interval_text(x)) for (name, x) in r.others), ", "),
            interval_text(r.values),
            bracketed(r.unit),
            brief(100 * r.uncertainty),
            brief(r.weight),
        ]
    end
    articles = length(unique(Iterators.flatten(g.reference for g in data.groups)))
    total = string(
        "data: ",
        join((npoints(data, s) for s in FIT_SUBSETS), " training, ", " validation and "),
        " test points of $articles articles, in $(length(rows)) groups",
    )
    return [total; "  " .* aligned(header, table, 2)]
end

# The deviations of each group (`rows` of `group_report`) as a table.
function deviation_lines(problem::FitProblem, rows)
    header =
        ["property", "phase", "points", "AAD", "bias", "max", "unit", "without a value"]
    table = map(rows) do r
        String[
            r.property,
            brief_phase(r),
            string(r.n),
            brief(r.mean_abs),
            brief(r.bias),
            brief(r.max_abs),
            deviation_unit(problem, r.property),
            string(r.missing),
        ]
    end
    return aligned(header, table, 2)
end

deviation_unit(problem::FitProblem, property) =
    bracketed(last(deviation_text(deviation_of(problem.deviation, property))))

# The deviations of the initial model from the training points of each group. A model that cannot be
# calculated there does not stop the fit: the solver has its own ways out.
start_lines(problem::FitProblem, rows) = [
    "initial model: its deviation from the training points"
    "  " .* deviation_lines(problem, rows)
]

# The change of a value, in percent of the one before.
change_text(x, before) =
    before == x ? "0" : iszero(before) ? "-" : brief(100 * (x - before) / abs(before))

bound_text(status::Symbol) = status === :inside ? "-" : "at the $status bound"

# The free parameters `θ` as a table, with the values that they had `before`.
function parameter_lines(problem::FitProblem, θ, before)
    table = map(bound_report(problem, θ), before) do r, x
        String[
            string(r.name),
            short(r.value),
            short(x),
            change_text(r.value, x),
            bound_text(r.status),
        ]
    end
    return aligned(["parameter", "value", "before", "change [%]", "bound"], table, 1)
end

# The parameters and the deviations of the groups in the middle of a fit.
function log_tables(log::FitLog, problem::FitProblem, title, θ, before, rows, subset)
    log_section(log)
    log_line(log, "    $title")
    foreach(l -> log_line(log, "      " * l), parameter_lines(problem, θ, before))
    log_section(log)
    log_line(log, "    $title: the deviation from the $(SUBSET_NAMES[subset]) points")
    lines =
        rows === nothing ? ["the model cannot be calculated there"] :
        deviation_lines(problem, rows)
    foreach(l -> log_line(log, "      " * l), lines)
    return log_section(log)
end

const SUBSET_NAMES = (; train = "training", validation = "validation", test = "test")

# The parameters before and after a round of the balance; a fit without a vector of parameters (the
# coefficients of a Helmholtz equation) has no such table.
log_round(before, after, round::Int) = nothing
function log_round(before::FitResult, after::FitResult, round::Int)
    log = CURRENT_LOG[]
    log isa FitLog || return nothing
    takes_lines(log) || return nothing
    log_section(log)
    log_line(log, "  the parameters after round $round of the balance, and before it")
    lines = parameter_lines(after.problem, after.θ, before.θ)
    foreach(l -> log_line(log, "    " * l), lines)
    return log_section(log)
end

"""
    log_result(log, problem, θ, start, rows; title, solution = nothing, retcode = :Success)

Write in the `log` what a fit did to the `problem`: its free parameters, from `start` to `θ`, with their
bounds (nothing without a `start`), and the deviations of each group before (`rows`, those of the
initial model that [`log_summary`](@ref) returns) and after the fit, `θ` or a model. The deviations are
those of the training points; the validation and the test points have their mean. The problems of the
fit come last ([`problem_lines`](@ref)), with those that the `solution` and the `retcode` tell.
"""
function log_result(
    log,
    problem::FitProblem,
    θ,
    start,
    rows;
    title::AbstractString = "result",
    solution = nothing,
    retcode::Symbol = :Success,
)
    log isa FitLog || return nothing
    takes_lines(log) || return nothing
    log_section(log)
    if start !== nothing
        log_line(log, "$title: the parameters before and after the fit")
        header = ["parameter", "start", "final", "change [%]", "lower", "upper", "bound"]
        table = map(bound_report(problem, θ), start) do r, x
            String[
                string(r.name),
                short(x),
                short(r.value),
                change_text(r.value, x),
                isfinite(r.lower) ? short(r.lower) : "-",
                isfinite(r.upper) ? short(r.upper) : "-",
                bound_text(r.status),
            ]
        end
        foreach(l -> log_line(log, "  " * l), aligned(header, table, 1))
        log_section(log)
    end
    after = map(s -> deviation_rows(problem, θ, s), FIT_SUBSETS)
    log_line(log, "$title: the deviations before and after the fit")
    lines = result_lines(problem, rows, after...)
    foreach(l -> log_line(log, "  " * l), lines)
    log_section(log)
    problems = problem_lines(problem, θ; rows, solution, retcode)
    foreach(l -> log_line(log, l), problems)
    return log_section(log)
end

# ---- the problems of a fit ---------------------------------------------------------------------

# The training points of a group that the `model` has no value for, by their place in the group: those that count by
# an estimate, and those whose deviation is not a number.
function points_without_value(problem::FitProblem, g::FitGroup, model)
    range = subset_range(g, :train)
    estimated = Vector{Bool}(undef, length(range))
    calc = group_calculated(g, model, range, Float64; estimated)
    spec = deviation_of(problem.deviation, g.property)
    dev = deviation!(Vector{Float64}(undef, length(range)), view(g.y, range), calc, spec)
    return [q for (j, q) in enumerate(range) if estimated[j] || !isfinite(dev[j])]
end

# Where the points `lost` of a group are: the ranges of its conditions.
function conditions_text(g::FitGroup, lost)
    texts = map(g.args, g.conditions) do name, values
        range = value_range(view(values, lost))
        name === :temperature ? string("T ", interval_text(range), " K") :
        name === :pressure ? string("p ", interval_text(range, 1.0e-3), " kPa") :
        string(name, " ", interval_text(range))
    end
    return join(texts, ", ")
end

"""
    problem_lines(problem, θ; rows = nothing, solution = nothing, retcode = :Success) -> Vector{String}

What did not go well in a fit, as the table that its log and the result in the REPL show under the
deviations, one problem in each row: the training points without a value of the model, for each group and
with their conditions; the parameters at a bound; the parameters of the pairs of a mixture that the
data do not determine; the solvers that failed; and a search that ended before
it was confirmed. A fit without problems has no lines. `θ` are the free parameters of the result, or its model, and `rows` the
[`group_report`](@ref) of the start.
"""
function problem_lines(
    problem::FitProblem,
    θ;
    rows = nothing,
    solution = nothing,
    retcode::Symbol = :Success,
)
    table = missing_rows(problem, θ, rows)
    lost = !isempty(table)
    if θ isa AbstractVector
        for r in bound_report(problem, θ)
            r.status === :inside && continue
            bound = short(r.status === :lower ? r.lower : r.upper)
            push!(
                table,
                ["at a bound", string(r.name), "$(r.status) bound, $bound", "-", "-"],
            )
        end
    end
    if solution isa RobustSolution
        failed =
            unique(r.method => r.message for r in solution.stages if r.status === :failed)
        for (name, message) in failed
            push!(table, ["solver failed", string(name), brief_message(message), "-", "-"])
        end
    end
    if θ isa Vector{Float64} && solution isa RobustSolution
        for (name, reason) in undetermined_parameters(problem, θ)
            push!(table, ["poorly determined", string(name), reason, "-", "-"])
        end
    end
    retcode === :Success || push!(
        table,
        ["search not confirmed", "whole fit", "it ended as :$retcode", "-", "-"],
    )
    isempty(table) && return String[]
    lines = ["problems of the fit"]
    header = ["problem", "where", "details", "points", "at the start"]
    append!(lines, "  " .* aligned(header, table, 3))
    lost && push!(
        lines,
        "  a point without a value counts by an estimate or by the penalty: the equation, or its solver, has no solution there",
    )
    return lines
end

# The first line of an error, short enough for a table.
brief_message(message::AbstractString) = first(first(eachsplit(message, '\n')), 80)

# The points without a value, one row of the table of the problems for each group that has some.
function missing_rows(problem::FitProblem, θ, rows)
    model = θ isa AbstractVector ? build_model(problem, θ) : θ
    table = Vector{String}[]
    for (i, g) in enumerate(problem.data.groups)
        lost = points_without_value(problem, g, model)
        isempty(lost) && continue
        n = length(subset_range(g, :train))
        push!(
            table,
            [
                "without a value",
                "$(g.property), $(brief_phase(g))",
                conditions_text(g, lost),
                "$(length(lost)) of $n",
                rows === nothing ? "-" : string(rows[i].missing),
            ],
        )
    end
    return table
end

result_lines(::FitProblem, rows, ::Nothing, validation, test) =
    ["the model cannot be calculated at the training points"]
function result_lines(problem::FitProblem, rows, train, validation, test)
    header = [
        "property",
        "phase",
        "points",
        "AAD before",
        "AAD",
        "bias",
        "max",
        "AAD validation",
        "AAD test",
        "unit",
        "without a value",
    ]
    aad(r, i) = r === nothing ? "-" : brief(r[i].mean_abs)
    table = map(eachindex(train)) do i
        r = train[i]
        String[
            r.property,
            brief_phase(r),
            string(r.n),
            aad(rows, i),
            brief(r.mean_abs),
            brief(r.bias),
            brief(r.max_abs),
            aad(validation, i),
            aad(test, i),
            deviation_unit(problem, r.property),
            string(r.missing),
        ]
    end
    return aligned(header, table, 2)
end

# The loss and the deviation of a problem: the deviation of most properties, and the properties that
# have another one.
function loss_line(problem::FitProblem)
    names = unique(g.property for g in problem.data.groups)
    texts =
        [join(deviation_text(deviation_of(problem.deviation, p)), " in ") for p in names]
    kinds = sort!(unique(texts); by = t -> count(==(t), texts), rev = true)
    others =
        [string("; ", t, " for ", join(names[texts .== t], ", ")) for t in kinds[2:end]]
    return string("loss: ", problem.loss, " of ", kinds[1], others...)
end

# ---- in the log -------------------------------------------------------------------------------

"""
    log_summary(log, problem, start; title, details = String[])

Write in the `log` of a fit what it is about to use: the `title`, the `details` (lines of text, such
as the parameters of a plan), the statistics of the data of the `problem`, its loss, and the
deviations of the initial model `start` (its parameters, or a model), which it returns for
[`log_result`](@ref) (`nothing` without them). Nothing is calculated for a log that writes nothing.
"""
function log_summary(
    log,
    problem::FitProblem,
    start;
    title::AbstractString,
    details::AbstractVector{<:AbstractString} = String[],
)
    (log isa FitLog && log.level !== :quiet) || return nothing
    write_lines(lines) = foreach(l -> log_line(log, "  " * l), lines)
    log_section(log)
    log_line(log, "fit: $title")
    indented(l::AbstractString) = startswith(l, ' ')
    for (k, l) in enumerate(details)
        # a part of the plan begins at a heading, or after the indented lines of another one
        starts = !indented(l) && (endswith(l, ':') || (k > 1 && indented(details[k-1])))
        starts && log_section(log)
        write_lines((l,))
    end
    log_section(log)
    write_lines(data_lines(problem.data))
    log_section(log)
    write_lines((loss_line(problem),))
    log_section(log)
    # apart, since the first evaluation of a model takes the longest
    rows = nothing
    if start === nothing
        write_lines(("initial model: none, the equation starts without coefficients",))
    else
        log_step("calculating the initial model (a new session compiles it here)")
        rows = deviation_rows(problem, start, :train)
        write_lines(
            rows === nothing ?
            ["initial model: it cannot be calculated at the training points"] :
            start_lines(problem, rows),
        )
    end
    log_section(log)
    return rows
end

# A problem with the data of a fit whose solver has no `FitProblem`, for the deviations of `model`.
model_problem(data::FitData, model::AbstractModel; options...) =
    FitProblem(data, Returns(model), ParameterSpace(; unused = 1.0); options...)

# The lines of a plan that are not of its data: the parts of the model, the parameters, the
# conditions and the balance.
function plan_details(plan::FitPlan; balance::Symbol = :auto, balance_rounds::Integer = 3)
    io = IOBuffer()
    show_submodels(io, plan)
    show_left_out(io, plan.data, plan.left_out)
    show_parameters(io, plan)
    println(io)
    groups = count(g -> !isempty(subset_range(g, :train)), plan.data.groups)
    println(
        io,
        "  balance of the groups: ",
        balance === :none ? "none" :
        groups > 1 ? "$balance_rounds rounds after the first fit" :
        "none, the data have one group",
    )
    return [chopprefix(l, "  ") for l in eachline(seekstart(io))]
end

plan_details(plan::HelmholtzPlan) =
    [chopprefix(l, "  ") for l in eachline(IOBuffer(sprint(show_equation, plan)))]

# The weights of a round of the balance and where they come from, and why the loss is another one from
# here. The scales are fractions, `NaN` when a group has none.
function log_weights(groups, weights, earlier, scales)
    log = CURRENT_LOG[]
    log isa FitLog || return nothing
    (takes_lines(log) && !isempty(groups)) || return nothing
    log_line(
        log,
        "  new weights, from the uncertainty of the data and the deviation of the model",
    )
    header = [
        "property",
        "phase",
        "uncertainty (k = 1) [%]",
        "model deviation [%]",
        "weight before",
        "weight",
    ]
    table = map(eachindex(groups)) do i
        String[
            groups[i].property,
            brief_phase(groups[i]),
            brief(100 * scales.measurement[i]),
            brief(100 * scales.model[i]),
            brief(earlier[i]),
            brief(weights[i]),
        ]
    end
    foreach(l -> log_line(log, "    " * l), aligned(header, table, 2))
    log_line(log, "  the loss has other weights now: do not compare it with the one before")
    log_section(log)
    return nothing
end
