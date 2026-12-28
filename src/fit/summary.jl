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

brief(x::Real) =
    isfinite(x) ? String(chopsuffix(string(round(x; sigdigits = 4)), ".0")) : "-"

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
        "T / K",
        "p / kPa",
        "other conditions",
        "values",
        "unit",
        "uncertainty / %",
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
            isempty(r.unit) ? "-" : r.unit,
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

# The deviations of the initial model from the training points of each group. A model that cannot be
# calculated there does not stop the fit: the solver has its own ways out.
start_lines(::FitProblem, ::Nothing) =
    ["initial model: none, the equation starts without coefficients"]
function start_lines(problem::FitProblem, start)
    rows = try
        group_report(problem, start)
    catch err
        is_numerical_error(err) || rethrow()
        return ["initial model: it cannot be calculated at the training points"]
    end
    header =
        ["property", "phase", "points", "AAD", "bias", "max", "without a value", "unit"]
    table = map(rows) do r
        unit = last(deviation_text(deviation_of(problem.deviation, r.property)))
        String[
            r.property,
            brief_phase(r),
            string(r.n),
            brief(r.mean_abs),
            brief(r.bias),
            brief(r.max_abs),
            string(r.missing),
            unit,
        ]
    end
    return [
        "initial model: its deviation from the training points"
        "  " .* aligned(header, table, 2)
    ]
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
deviations of the initial model `start` (its parameters, or a model). Nothing is calculated for a log
that writes nothing.
"""
function log_summary(
    log,
    problem::FitProblem,
    start;
    title::AbstractString,
    details = String[],
)
    (log === nothing || log.level === :quiet) && return nothing
    write_lines(lines) = foreach(l -> log_line(log, "  " * l), lines)
    log_line(log, "fit: $title")
    write_lines(details)
    write_lines(data_lines(problem.data))
    write_lines([loss_line(problem)])
    # apart, since the first evaluation of a model takes the longest
    start === nothing ||
        log_step("calculating the initial model (a new session compiles it here)")
    write_lines(start_lines(problem, start))
    return nothing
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

# The weights of a round of the balance, and why the loss is another one from here.
function log_weights(groups, weights)
    log = CURRENT_LOG[]
    (log === nothing || log.level === :quiet || isempty(groups)) && return nothing
    name(i) = "$(groups[i].property), $(brief_phase(groups[i]))"
    low, high = argmin(weights), argmax(weights)
    log_line(
        log,
        "  new weights, from the uncertainty of the data and the deviation of the model: " *
        "$(brief(weights[low])) ($(name(low))) to $(brief(weights[high])) ($(name(high)))",
    )
    log_line(log, "  the loss has other weights now: do not compare it with the one before")
    return nothing
end
