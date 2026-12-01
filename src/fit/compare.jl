# The comparison of several models (equations of state, say) on the same data: every one is fitted
# with the same points, split, weights and loss, and the table puts them side by side.

"""
    FitComparison

What [`compare_fits`](@ref) and [`fit_families`](@ref) return. `names` are the models,
`results` their [`FitResult`](@ref) (`nothing` for a model whose fit failed, with the message in
`errors`), `seconds` the time of each fit, and `summary` a vector of `NamedTuple`s, one for each
model, with the number of fitted parameters `nparams`, the `retcode`, the `seconds`, the loss of
the training, validation and test points (`loss_train`, `loss_validation`, `loss_test`), the
root mean square deviation of the pooled points of each subset (`rms_train`, ...; in the unit
of the deviation, percent by default) and the information criteria `aic` and `bic` of the
training points.

`properties` is the table by property: for each model and each group of the data, the points
`n` and the `mean_abs`, `bias` and `max_abs` deviation (see [`group_report`](@ref)) in `subset`.
[`fitted_models`](@ref) gives the models for [`plot_comparison`](@ref).

The information criteria are those of a Gaussian error, `AIC = n ln(SSE/n) + 2k` and
`BIC = n ln(SSE/n) + k ln n`, with the sum `SSE` of the squared deviations of the training
points and `k` the free parameters: the lowest value is the model that explains the points
best for the parameters that it spends. They are a guide when the models have the same points,
not a test (the points of one reference are not independent).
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

function Base.show(io::IO, ::MIME"text/plain", c::FitComparison)
    println(
        io,
        "FitComparison of ",
        length(c.names),
        " models (deviations in the subset ",
        c.subset,
        ")",
    )
    width = maximum(length, c.names; init = 5)
    println(
        io,
        rpad("model", width),
        "  params  retcode           rms_train  rms_validation  rms_test   AIC        BIC      seconds",
    )
    for s in c.summary
        println(
            io,
            rpad(s.name, width),
            lpad(s.nparams, 8),
            "  ",
            rpad(string(s.retcode), 16),
            lpad(fmt(s.rms_train), 10),
            lpad(fmt(s.rms_validation), 16),
            lpad(fmt(s.rms_test), 10),
            lpad(fmt(s.aic), 10),
            lpad(fmt(s.bic), 11),
            lpad(fmt(s.seconds), 9),
        )
    end
end

fmt(x) = x === nothing || (x isa Real && isnan(x)) ? "-" : string(round(x; sigdigits = 4))

# The sum of squares and the number of finite deviations of the points of a subset.
function pooled_deviation(data::FitData, model, subset::Symbol, spec)
    sse, n = 0.0, 0
    for r in fit_residuals(data, model; subset, deviation = spec), x in r
        isfinite(x) || continue
        sse += x * x
        n += 1
    end
    return sse, n
end

root_mean_square(sse, n) = n == 0 ? NaN : sqrt(sse / n)

"""
    compare_fits(problems; subset = :test, options = Dict(), kwargs...) -> FitComparison

Fits each [`FitProblem`](@ref) of `problems` (a vector of `name => problem` pairs, or a
`NamedTuple`) and puts them side by side in a [`FitComparison`](@ref). The problems must have the
same `data` (one `fit_data` result), so that the points, the split, the weights and the loss are
the same for every model; the problem of each model has its own parameters. `kwargs` go to
[`fit_parameters`](@ref) for all the models, and `options[name]` (a `NamedTuple`) adds to them for
one model, for example its own `optimizer`. `derivative_free` is a solver without derivatives
(`BOBYQA()` of `OptimizationPRIMA`, `NelderMead()`) for the models that cannot carry dual
numbers (`differentiation_hint` is `:finite`): it needs no finite differences, which cost one
evaluation of the model for each parameter at every iteration, and it respects the bounds. A fit that throws is not the end of the
comparison: its entry has the retcode `:Failed` and the message in `errors`.

The table is made in `subset` (`:test` if the data have test points, `:train` otherwise).
Equations that carry no dual number (the CPA, the acentric factor and the translation of the
cubics) need `derivative_free = BOBYQA()` (`using OptimizationPRIMA`) or `using FiniteDiff`.
"""
function compare_fits(
    problems;
    subset::Symbol = :test,
    options = Dict(),
    derivative_free = nothing,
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
            result = fit_parameters(problem; kwargs..., extra...)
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
        nan_if_none(x) = x === nothing ? NaN : x
        push!(
            summary,
            (;
                name,
                nparams = k,
                retcode = r.retcode,
                seconds = seconds[i],
                loss_train = nan_if_none(r.losses.train),
                loss_validation = nan_if_none(r.losses.validation),
                loss_test = nan_if_none(r.losses.test),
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
                 loss = SquaredLoss(), deviation = DeviationSpec(), penalty = 1000.0,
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
    loss = SquaredLoss(),
    deviation = DeviationSpec(),
    penalty::Real = 1.0e3,
    options = Dict(),
    derivative_free = nothing,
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
    return compare_fits(problems; subset, options, derivative_free, kwargs...)
end
