# The report of a fit: how a model does on each property of the data, next to the models that it is
# compared with, as a table that a person reads and that a table package takes.

"""
    FitReport

What [`fit_report`](@ref) returns: the deviation of a fitted model from the points of one subset of
the data, for each property (and phase), next to the baselines that it is compared with.

It is a table (it follows the interface of Tables.jl, so `DataFrame(report)` works): one row for
each group of the data, with its `property`, `phase` and number of points `n`, and for the fitted
model and each baseline the columns `mean_abs_<label>`, `bias_<label>` and `max_abs_<label>`.
`report.summary` has one row for each entry (`label`, `nparams`, the `rms_train`,
`rms_validation` and `rms_test` of the pooled points, and the criteria `aic` and `bic` of the
fitted model) and `report.title` the sentence that heads the printed table. Printed, it shows
both tables and says what each number is. [`table_string`](@ref) gives them as text, Markdown,
HTML or LaTeX.

# What each number is for

- **AAD** (mean absolute deviation): the typical size of the error, in the unit of the deviation
  (percent by default). It is the first number to read.
- **bias**: the mean *signed* deviation. A scatter averages to zero; a bias that does not is an
  offset of the model (or of a reference of the data), which a better correlation can remove.
- **max**: the worst point. A correlation is used up to the edges of its data, so the largest
  deviation tells how far to trust it.
- **RMS** (root mean square of the pooled points): like the AAD, but a large deviation weighs
  more. Least squares minimizes it, and comparing the RMS of the training, validation and test
  points is the check for overfitting: a validation RMS far above the training one means that the
  model learned the noise of the points it saw.
- **AIC** and **BIC**: a model with more parameters always fits the training points better, so
  the error alone cannot say how many parameters are worth having. For Gaussian errors,
  ``\\mathrm{AIC} = n\\ln(\\mathrm{SSE}/n) + 2k`` and ``\\mathrm{BIC} = n\\ln(\\mathrm{SSE}/n) + k\\ln n``,
  with ``n`` points, ``k`` free parameters and ``\\mathrm{SSE}`` the sum of the squared deviations
  of the training points. The first term is the fit and the second a price for each parameter
  (BIC's is larger when ``n > 7``). The lower value is the better trade; only differences between
  models fitted to the same points mean something (a difference below 2 is a tie), and the
  points of one article are not independent, so they are a guide and not a test.
"""
struct FitReport
    name::String
    retcode::Symbol
    subset::Symbol
    deviation::String
    labels::Vector{String}
    rows::Vector{NamedTuple}
    summary::Vector{NamedTuple}
    title::String
    unit::String
end

Tables.istable(::Type{FitReport}) = true
Tables.rowaccess(::Type{FitReport}) = true
Tables.rows(r::FitReport) = r.rows
Tables.schema(r::FitReport) = Tables.schema(r.rows)

# How the deviation of a problem reads, and its unit.
function deviation_text(spec)
    formula = Dict(
        :relative => "(exp - calc) / exp",
        :log => "ln(exp / calc)",
        :asinh => "asinh(exp / 2s) - asinh(calc / 2s)",
        :smape => "2 |exp - calc| / (|exp| + |calc|)",
        :smae => "smooth absolute relative error",
        :srl => "smooth relative error",
        :absolute => "exp - calc",
    )[spec.kind]
    unit = spec.kind === :absolute ? "unit of the property" : DEVIATION_UNIT_TEXT[spec.unit]
    return formula, unit
end

# The same for the deviations of a fit: the groups of the data with the same one are named together, and
# the unit is that of the pooled statistics.
function deviation_text(deviations::PropertyDeviations, properties)
    names = unique(properties)
    texts = [deviation_text(deviation_of(deviations, p)) for p in names]
    allequal(texts) && return first(texts)
    parts = map(unique(texts)) do text
        having = names[findall(==(text), texts)]
        string(first(text), " in ", last(text), " (", join(having, ", "), ")")
    end
    pooled = findfirst(pooled_groups(deviations, names))
    return join(parts, "; "), last(texts[something(pooled, 1)])
end

const DEVIATION_UNIT_TEXT =
    (percent = "%", fraction = "-", permille = "per mille", ppm = "ppm", ppb = "ppb")

label_symbol(label::AbstractString) = replace(String(label), r"[^A-Za-z0-9]+" => "_")

# A baseline is `nothing`, a model, `:initial` (the start of the fit: the parameters of the
# literature, when the problem was built from them), or a collection of `name => model`.
function baseline_entries(problem::FitProblem, baseline)
    baseline === nothing && return Pair{String,Any}[]
    entries = if baseline isa AbstractModel
        [("baseline" => baseline)]
    elseif baseline === :initial
        [("initial" => :initial)]
    elseif baseline isa Pair
        [baseline]
    elseif baseline isa NamedTuple
        [String(k) => v for (k, v) in pairs(baseline)]
    elseif baseline isa Union{AbstractVector,Tuple,AbstractDict}
        collect(baseline)
    else
        throw(
            ArgumentError(
                "a baseline is a model, `:initial` or a `name => model` pair, got $(repr(baseline))",
            ),
        )
    end
    all(e -> e isa Pair, entries) ||
        throw(ArgumentError("the baselines are `name => model` pairs"))
    return map(entries) do (name, what)
        model = what === :initial ? build_model(problem, free_initial(problem.space)) : what
        model isa AbstractModel || throw(
            ArgumentError(
                "a baseline is a model, `:initial` or a `name => model` pair, got $(repr(what))",
            ),
        )
        String(name) => model
    end
end

# The pooled root mean square of the three subsets of a model.
function pooled_rms(data::FitData, model, spec)
    return map((:train, :validation, :test)) do s
        root_mean_square(pooled_deviation(data, model, s, spec)...)
    end
end

"""
    fit_report(result::FitResult; baseline = nothing, subset = :auto, name = "fit") -> FitReport

The table of a fit: for each property (and phase) of the data, the number of points and the
mean absolute deviation `mean_abs` (AAD), the signed mean deviation `bias` and the largest
absolute deviation `max_abs` of the fitted model, in the points of `subset` (`:auto` is `:test`
if the data have test points and `:train` otherwise). The deviation is the one of the problem
(`(exp - calc)/exp` in percent by default, `ln(exp/calc)` for the activity coefficients) and may be another for each
property ([`PropertyDeviations`](@ref)); the title names them. A property with an `:absolute` deviation next
to others in percent is in the table, and stays out of the pooled RMS, AIC and BIC, which cannot add up its unit.

`baseline` puts other models next to the fitted one, on the same points, so that the table shows
what fitting gained, and also what it did not. It is a model, a `name => model` pair, a
collection of them (a vector of pairs or a `NamedTuple`), or `:initial`, the model of the start of
the fit (the parameters of the literature when the problem started from them):

```julia
fit_report(result; baseline = :initial)
fit_report(result; baseline = ["original" => ClapeyronModel(PCSAFT, ["methanol"]),
                               "reference" => ClapeyronModel(SingleFluid, ["methanol"])])
```

A baseline is not fitted: it only gives the values to compare, and the information criteria are
not calculated for it. A property that a model cannot calculate counts as missing (`-`), not as
zero. A `FitResult` printed in the REPL shows this table.
"""
function fit_report(
    r::FitResult;
    baseline = nothing,
    subset::Symbol = :auto,
    name::AbstractString = "fit",
)
    p = r.problem
    data = p.data
    used = subset === :auto ? (npoints(data, :test) == 0 ? :train : :test) : subset
    entries = Pair{String,Any}["fitted"=>build_model(r)]
    append!(entries, baseline_entries(p, baseline))
    labels = first.(entries)
    allunique(labels) ||
        throw(ArgumentError("the names of the models of the report must be different"))
    reports = [group_report(p, last(e); subset = used) for e in entries]
    rows = map(eachindex(first(reports))) do i
        g = first(reports)[i]
        cols = Pair{Symbol,Any}[
            :property=>g.property,
            :phase=>g.phase,
            :region=>g.region,
            :n=>g.n,
        ]
        for (label, rep) in zip(labels, reports)
            key = label_symbol(label)
            push!(cols, Symbol(:mean_abs_, key) => rep[i].mean_abs)
            push!(cols, Symbol(:bias_, key) => rep[i].bias)
            push!(cols, Symbol(:max_abs_, key) => rep[i].max_abs)
        end
        NamedTuple(cols)
    end
    k = nfree(p.space)
    sse, n = pooled_deviation(data, last(first(entries)), :train, p.deviation)
    nll = n == 0 || sse == 0 ? NaN : n * log(sse / n)
    summary = map(enumerate(entries)) do (i, (label, model))
        rms = pooled_rms(data, model, p.deviation)
        (;
            label,
            nparams = i == 1 ? k : 0,
            rms_train = rms[1],
            rms_validation = rms[2],
            rms_test = rms[3],
            aic = i == 1 ? nll + 2k : NaN,
            bic = i == 1 ? nll + k * log(max(n, 1)) : NaN,
        )
    end
    properties = [g.property for g in data.groups]
    formula, unit = deviation_text(p.deviation, properties)
    same = allequal(deviation_text(deviation_of(p.deviation, q)) for q in properties)
    title = "$(name): deviation $(formula)$(same ? " [$(unit)]" : ""), points of the $(used) subset"
    return FitReport(
        String(name),
        r.retcode,
        used,
        formula,
        labels,
        rows,
        summary,
        title,
        unit,
    )
end

# ---- printing -------------------------------------------------------------------------------

fmt_number(x) =
    x === nothing || (x isa Real && isnan(x)) ? "-" : string(round(x; sigdigits = 3))
fmt_count(x) = string(x)

# One place for the options of the table package, so that every table of the package looks alike.
function print_table(
    io::IO,
    matrix,
    column_labels;
    title = "",
    backend = :text,
    left::Int = 1,
    kwargs...,
)
    options = (;
        column_labels,
        title,
        alignment = [i <= left ? :l : :r for i = 1:size(matrix, 2)],
        backend,
        kwargs...,
    )
    if backend === :text
        options = merge(
            options,
            (;
                fit_table_in_display_horizontally = false,
                fit_table_in_display_vertically = false,
            ),
        )
    end
    return PrettyTables.pretty_table(io, matrix; options...)
end

function report_matrix(r::FitReport)
    keys_ = [label_symbol(l) for l in r.labels]
    matrix = Matrix{String}(undef, length(r.rows), 3 + 3 * length(keys_))
    for (i, row) in enumerate(r.rows)
        matrix[i, 1] = row.property
        matrix[i, 2] = phase_label(row.phase, row.region)
        matrix[i, 3] = fmt_count(row.n)
        for (j, key) in enumerate(keys_)
            matrix[i, 3+3*(j-1)+1] = fmt_number(row[Symbol(:mean_abs_, key)])
            matrix[i, 3+3*(j-1)+2] = fmt_number(row[Symbol(:bias_, key)])
            matrix[i, 3+3*(j-1)+3] = fmt_number(row[Symbol(:max_abs_, key)])
        end
    end
    top = Any["", "", ""]
    for l in r.labels
        push!(top, PrettyTables.MultiColumn(3, l))
    end
    bottom = ["property", "phase", "n"]
    for _ in r.labels
        append!(bottom, ["AAD", "bias", "max"])
    end
    return matrix, [top, bottom]
end

function summary_matrix(r::FitReport)
    matrix = Matrix{String}(undef, length(r.summary), 6)
    for (i, s) in enumerate(r.summary)
        matrix[i, 1] = s.label
        matrix[i, 2] = fmt_number(s.rms_train)
        matrix[i, 3] = fmt_number(s.rms_validation)
        matrix[i, 4] = fmt_number(s.rms_test)
        matrix[i, 5] = fmt_number(s.aic)
        matrix[i, 6] = fmt_number(s.bic)
    end
    return matrix, ["", "RMS train", "RMS validation", "RMS test", "AIC", "BIC"]
end

const REPORT_NOTES = """
AAD: mean absolute deviation; bias: mean signed deviation (an offset of the model); max: largest absolute deviation.
RMS: root mean square of the pooled points of the subset. AIC and BIC (lower is better) compare models on the same training points; a baseline is not fitted, so it has none."""

function Base.show(io::IO, ::MIME"text/plain", r::FitReport)
    matrix, labels = report_matrix(r)
    print_table(io, matrix, labels; title = r.title, left = 2)
    matrix, labels = summary_matrix(r)
    print_table(io, matrix, labels; left = 1)
    print(io, REPORT_NOTES)
    return nothing
end

Base.show(io::IO, r::FitReport) = print(
    io,
    "FitReport(",
    r.name,
    ", ",
    length(r.rows),
    " groups, ",
    length(r.labels),
    " models)",
)

"""
    table_string(report; backend = :text) -> String
    table_string(comparison; backend = :text)

The tables of a [`FitReport`](@ref) or a [`FitComparison`](@ref) as text. `backend` is `:text`
(what the REPL shows), `:markdown`, `:html` or `:latex`: the last one is the table of a paper.
"""
function table_string(r::FitReport; backend::Symbol = :text)
    io = IOBuffer()
    matrix, labels = report_matrix(r)
    print_table(io, matrix, labels; title = r.title, backend, left = 2)
    println(io)
    matrix, labels = summary_matrix(r)
    print_table(io, matrix, labels; backend)
    return String(take!(io))
end

function Base.show(io::IO, ::MIME"text/plain", r::FitResult)
    println(io, "FitResult (", r.retcode, ")")
    for (name, value) in pairs(r.parameters)
        println(io, "  ", rpad(name, 14), " = ", value)
    end
    println(io)
    show(io, MIME("text/plain"), fit_report(r))
    problems = problem_lines(r.problem, r.θ; r.solution, r.retcode)
    isempty(problems) || print(io, "\n\n", join(problems, "\n"))
    return nothing
end
