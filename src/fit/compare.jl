# The comparison of several models (equations of state, say) on the same data: every one is fitted
# with the same points, split, weights and loss, and the table puts them side by side.

"""
    FitComparison

What [`compare_fits`](@ref) and [`fit_families`](@ref) return. `names` are the models,
`results` their [`FitResult`](@ref) (`nothing` for a model whose fit failed, with the message in
`errors`), `seconds` the time of each fit, and `summary` a vector of `NamedTuple`s, one for each
model, with the number of fitted parameters `nparams`, the `retcode`, the number of parameters that
ended at a bound `at_bound` (see [`bound_report`](@ref); the comparison does not warn about them,
the table has them), the `seconds`, the loss of
the training, validation and test points (`loss_train`, `loss_validation`, `loss_test`; without the
balance of the groups, which each model has its own), the
root mean square deviation of the pooled points of each subset (`rms_train`, ...; in the unit
of the deviation, percent by default) and the information criteria `aic` and `bic` of the
training points.

`properties` is the table by property: for each model and each group of the data, the points
`n` and the `mean_abs`, `bias` and `max_abs` deviation (see [`group_report`](@ref)) in `subset`.
[`fitted_models`](@ref) gives the models for [`plot_comparison`](@ref).

The information criteria are those of a Gaussian error, `AIC = n ln(SSE/n) + 2k` and
`BIC = n ln(SSE/n) + k ln n`, with the sum `SSE` of the squared deviations of the training
points and `k` the free parameters. The error alone always favours the model with more
parameters; these add a price for each one, so the lowest value is the model that explains the
points best for the parameters that it spends (see [`FitReport`](@ref) for what each number of the
tables is for). They are a guide when the models have the same points, not a test (the points of
one reference are not independent).
"""
struct FitComparison
    names::Vector{String}
    results::Vector{Any}
    errors::Vector{String}
    seconds::Vector{Float64}
    summary::Vector{NamedTuple}
    properties::Vector{NamedTuple}
    subset::Symbol
end

"""
    fitted_models(comparison) -> Vector{AbstractModel}

The fitted model of each entry of a [`FitComparison`](@ref) that did not fail, with their names
in `comparison.names` (`fitted_names`), ready for `plot_comparison(data; model = fitted_models(c),
labels = fitted_names(c))`.
"""
fitted_models(c::FitComparison) = [build_model(r) for r in c.results if r !== nothing]

"""
    fitted_names(comparison) -> Vector{String}

The names of the models of [`fitted_models`](@ref).
"""
fitted_names(c::FitComparison) = [n for (n, r) in zip(c.names, c.results) if r !== nothing]

function comparison_matrices(c::FitComparison)
    rows = map(c.summary) do s
        [
            s.name,
            string(s.nparams),
            string(s.retcode),
            fmt_number(s.rms_train),
            fmt_number(s.rms_validation),
            fmt_number(s.rms_test),
            fmt_number(s.aic),
            fmt_number(s.bic),
            string(s.at_bound),
            fmt_number(s.seconds),
        ]
    end
    summary = permutedims(reduce(hcat, rows))
    summary_labels = [
        "model",
        "params",
        "retcode",
        "RMS train",
        "RMS validation",
        "RMS test",
        "AIC",
        "BIC",
        "at bound",
        "seconds",
    ]
    names = unique(String[r.name for r in c.properties])
    groups = unique((r.property, r.phase, r.region) for r in c.properties)
    by = Matrix{String}(undef, length(groups), 3 + length(names))
    for (i, (property, phase, region)) in enumerate(groups)
        by[i, 1] = property
        by[i, 2] = phase_label(phase, region)
        by[i, 3] = "-"
        for (j, name) in enumerate(names)
            k = findfirst(
                r ->
                    r.name == name &&
                    r.property == property &&
                    r.phase == phase &&
                    r.region === region,
                c.properties,
            )
            by[i, 3] = k === nothing ? by[i, 3] : string(c.properties[k].n)
            by[i, 3+j] = k === nothing ? "-" : fmt_number(c.properties[k].mean_abs)
        end
    end
    return summary, summary_labels, by, ["property", "phase", "n", names...]
end

const COMPARISON_NOTES = """
RMS: root mean square of the pooled deviations of the subset (training, validation, test), in the unit of the deviation. AIC and BIC (lower is better) are those of the training points; a reference (retcode Reference) is not fitted and has none.
at bound: free parameters that ended at a bound. The second table is the mean absolute deviation (AAD) of each property in the subset of the comparison."""

function Base.show(io::IO, ::MIME"text/plain", c::FitComparison)
    summary, summary_labels, by, by_labels = comparison_matrices(c)
    print_table(
        io,
        summary,
        summary_labels;
        title = "Comparison of $(length(c.names)) models, same points, split and loss",
    )
    print_table(
        io,
        by,
        by_labels;
        title = "Mean absolute deviation, subset $(c.subset)",
        left = 2,
    )
    print(io, COMPARISON_NOTES)
    return nothing
end

function table_string(c::FitComparison; backend::Symbol = :text)
    io = IOBuffer()
    summary, summary_labels, by, by_labels = comparison_matrices(c)
    print_table(io, summary, summary_labels; backend)
    println(io)
    print_table(io, by, by_labels; backend, left = 2)
    return String(take!(io))
end

fmt(x) = x === nothing || (x isa Real && isnan(x)) ? "-" : string(round(x; sigdigits = 4))

# The sum of squares and the number of finite deviations of the points of a subset, without the groups
# whose unit is another (`pooled_groups`).
function pooled_deviation(data::FitData, model, subset::Symbol, spec)
    sse, n = 0.0, 0
    inside = pooled_groups(spec, [g.property for g in data.groups])
    for (r, counts) in zip(fit_residuals(data, model; subset, deviation = spec), inside)
        counts || continue
        for x in r
            isfinite(x) || continue
            sse += x * x
            n += 1
        end
    end
    return sse, n
end

root_mean_square(sse, n) = n == 0 ? NaN : sqrt(sse / n)

# The loss of a fit with the groups of its problem as they were given: each model has its own balance, so
# the losses that the fits minimized do not compare.
plain_loss(r::FitResult, problem::FitProblem, subset::Symbol) =
    npoints(problem.data, subset) == 0 ? NaN : Float64(objective(problem, r.θ; subset))

"""
    compare_fits(problems; subset = :test, options = Dict(), kwargs...) -> FitComparison

Fits each [`FitProblem`](@ref) of `problems` (a vector of `name => problem` pairs, or a
`NamedTuple`) and puts them side by side in a [`FitComparison`](@ref). The problems must have the
same `data` (one `fit_data` result), so that the points, the split, the weights of the points and the loss
are the same for every model; the problem of each model has its own parameters. The balance of the groups
is made for each model; `balance = :none` fits all of them with the same weight for every group. `kwargs` go to
[`fit_parameters`](@ref) for all the models, and `options[name]` (a `NamedTuple`) adds to them for
one model, for example its own `optimizer`. `derivative_free` is a solver without derivatives
(`NLopt.LN_BOBYQA()` of `OptimizationNLopt`, `NelderMead()`) for the models that cannot carry dual
numbers (`differentiation_hint` is `:finite`); without it they get the default chain, which picks solvers
without derivatives for them. The package computes no finite differences. A fit that throws is
not the end of the comparison: its entry has the retcode `:Failed` and the message in `errors`.

`baseline` adds references that are not fitted, on the same points, to the table (retcode
`:Reference`): a model, a `name => model` pair or a collection of them (as in [`fit_report`](@ref)),
or `:initial`, the start of each fit (`"PC-SAFT (initial)"`, the parameters of the literature when
the problems began from them), which shows what fitting gained over the original parameters.

The table is made in `subset` (`:test` if the data have test points, `:train` otherwise).
Equations that carry no dual number (the CPA, the cubics and their activity models) cannot take a
solver with a gradient. The `BOBYQA()` of `OptimizationPRIMA` is the same algorithm as the one of
NLopt, but an exception in its C code ends the Julia session, and its Linux binaries crash on glibc
2.41 and newer (PRIMA.jl issue #25).
"""
function compare_fits(
    problems;
    subset::Symbol = :test,
    options = Dict(),
    derivative_free = nothing,
    baseline = nothing,
    kwargs...,
)
    entries =
        problems isa NamedTuple ? [String(k) => v for (k, v) in pairs(problems)] :
        collect(problems)
    isempty(entries) && throw(ArgumentError("there are no problems to compare"))
    all(e -> last(e) isa FitProblem, entries) ||
        throw(ArgumentError("`problems` are `name => FitProblem` pairs"))
    data = last(first(entries)).data
    all(e -> last(e).data === data, entries) || throw(
        ArgumentError(
            "the problems must have the same data (one `fit_data` result): the comparison needs the same points, split and weights for every model",
        ),
    )
    names = [String(first(e)) for e in entries]
    allunique(names) || throw(ArgumentError("the names of the models must be different"))
    used = subset === :test && npoints(data, :test) == 0 ? :train : subset
    results, errors, seconds = Any[], String[], Float64[]
    for (name, problem) in entries
        extra = get(options, name, (;))
        # A model that cannot carry dual numbers goes to the derivative-free solver, if given.
        if derivative_free !== nothing &&
           !haskey(extra, :optimizer) &&
           differentiation_hint(problem.build) === :finite
            extra = merge(extra, (; optimizer = derivative_free))
        end
        local result = nothing
        message = ""
        t = @elapsed try
            result = fit_parameters(problem; warn_bounds = false, kwargs..., extra...)
        catch err
            message = first(sprint(showerror, err), 400)
        end
        push!(results, result)
        push!(errors, message)
        push!(seconds, t)
    end
    summary = NamedTuple[]
    table = NamedTuple[]
    for (i, (name, problem)) in enumerate(entries)
        r = results[i]
        spec = problem.deviation
        if r === nothing
            push!(
                summary,
                (;
                    name,
                    nparams = nfree(problem.space),
                    retcode = :Failed,
                    at_bound = 0,
                    seconds = seconds[i],
                    loss_train = NaN,
                    loss_validation = NaN,
                    loss_test = NaN,
                    rms_train = NaN,
                    rms_validation = NaN,
                    rms_test = NaN,
                    aic = NaN,
                    bic = NaN,
                ),
            )
            continue
        end
        model = build_model(r)
        pooled(s) = pooled_deviation(data, model, s, spec)
        sse, n = pooled(:train)
        k = nfree(problem.space)
        nll = n == 0 || sse == 0 ? NaN : n * log(sse / n)
        push!(
            summary,
            (;
                name,
                nparams = k,
                retcode = r.retcode,
                at_bound = count(b -> b.status !== :inside, bound_report(r)),
                seconds = seconds[i],
                loss_train = plain_loss(r, problem, :train),
                loss_validation = plain_loss(r, problem, :validation),
                loss_test = plain_loss(r, problem, :test),
                rms_train = root_mean_square(sse, n),
                rms_validation = root_mean_square(pooled(:validation)...),
                rms_test = root_mean_square(pooled(:test)...),
                aic = nll + 2k,
                bic = nll + k * log(max(n, 1)),
            ),
        )
        for row in group_report(r; subset = used)
            push!(
                table,
                (;
                    name,
                    row.property,
                    row.phase,
                    row.region,
                    row.n,
                    row.mean_abs,
                    row.bias,
                    row.max_abs,
                ),
            )
        end
    end
    # the references: models that are not fitted, on the same points
    first_problem = last(first(entries))
    references = if baseline === :initial
        # the start of each fit: the parameters of the literature, when the problem began there
        [
            "$(n) (initial)" => build_model(prob, free_initial(prob.space)) for
            (n, prob) in entries
        ]
    else
        baseline_entries(first_problem, baseline)
    end
    for (name, model) in references
        name in names && throw(
            ArgumentError("the baseline $(repr(name)) repeats a model of the comparison"),
        )
        rms = pooled_rms(data, model, first_problem.deviation)
        push!(
            summary,
            (;
                name,
                nparams = 0,
                retcode = :Reference,
                at_bound = 0,
                seconds = NaN,
                loss_train = NaN,
                loss_validation = NaN,
                loss_test = NaN,
                rms_train = rms[1],
                rms_validation = rms[2],
                rms_test = rms[3],
                aic = NaN,
                bic = NaN,
            ),
        )
        for row in group_report(first_problem, model; subset = used)
            push!(
                table,
                (;
                    name,
                    row.property,
                    row.phase,
                    row.region,
                    row.n,
                    row.mean_abs,
                    row.bias,
                    row.max_abs,
                ),
            )
        end
    end
    return FitComparison(names, results, errors, seconds, summary, table, used)
end

"""
    fit_families(data, models; critical = nothing, parameters = Dict(), subset = :test,
                 loss = HuberLoss(), deviation = PropertyDeviations(), penalty = 1000.0,
                 options = Dict(), derivative_free = nothing, kwargs...) -> FitComparison

Fits several families of equations of state to the same `data` and compares them, see
[`compare_fits`](@ref). `models` are `name => ClapeyronModel` pairs (`"PC-SAFT" =>
ClapeyronModel(PCSAFT, ["methanol"]; ...)`); the parameters of each are [`default_parameters`](@ref)
of the model, with the `critical` constants (a [`CriticalConstants`](@ref)) fixing `Tc` and `Pc`
of the cubic equations and of the CPA. `parameters[name]` replaces them for one model with a
`NamedTuple` `(; parameters, fixed)` of your own. Every family fits the same data, with the same
loss: what changes is the equation, which is what the comparison is for.
"""
function fit_families(
    data::FitData,
    models;
    critical = nothing,
    parameters = Dict(),
    subset::Symbol = :test,
    loss = HuberLoss(),
    deviation = PropertyDeviations(),
    penalty::Real = 1.0e3,
    options = Dict(),
    derivative_free = nothing,
    baseline = nothing,
    kwargs...,
)
    entries =
        models isa NamedTuple ? [String(k) => v for (k, v) in pairs(models)] :
        collect(models)
    problems = Pair{String,FitProblem}[]
    for (name, model) in entries
        name = String(name)
        given = get(parameters, name, nothing)
        chosen = given === nothing ? default_parameters(model; critical) : given
        problem = FitProblem(
            data,
            model,
            chosen.parameters;
            fixed = get(chosen, :fixed, ()),
            loss,
            deviation,
            penalty,
        )
        push!(problems, name => problem)
    end
    return compare_fits(problems; subset, options, derivative_free, baseline, kwargs...)
end
