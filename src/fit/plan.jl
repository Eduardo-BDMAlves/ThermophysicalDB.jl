# The automatic fit of a model: a plan of what is fitted to which data (`fit_plan`), which the user
# may look at and change, and its fit (`fit_model`).

"""
    FitPlan

What [`fit_model`](@ref) fits: the `model`, the `data` (a [`FitData`](@ref), with the units, the
groups by property and phase and the split), the `parameters` (`name => (initial, lower, upper)`),
the names in `fixed`, the `optimizer` (a [`SolverChain`](@ref)) and the `options` of the
[`FitProblem`](@ref) (`loss`, `deviation`, `penalty`). Made by [`fit_plan`](@ref) and changed by
[`edit_plan`](@ref); it shows as a table of the data and of the parameters.
"""
struct FitPlan{M<:AbstractModel,B,P<:NamedTuple,O<:NamedTuple}
    model::M
    # what builds the model of the parameters: the model itself when it knows its parameters (an
    # equation of state of Clapeyron), or a function of the `NamedTuple` of the parameters
    build::B
    data::FitData
    parameters::P
    fixed::Tuple{Vararg{Symbol}}
    optimizer::SolverChain
    options::O
end

"""
    fit_plan(source, model; parameters = :auto, fixed = (), pairs = nothing,
             split = (0.7, 0.15, 0.15), optimizer = SolverChain(), loss = SquaredLoss(),
             deviation = DeviationSpec(), penalty = :auto, filters...) -> FitPlan
    fit_plan(source, eos, components; mixing, activity, alpha, translation, idealmodel,
             kwargs...) -> FitPlan

The plan of a fit of `model` (an [`AbstractModel`](@ref) that knows its parameters, such as a
[`ClapeyronModel`](@ref), or a function of the `NamedTuple` of the parameters that returns the
model, with `parameters` given) to the points of `source` (a database or a selection of it), without fitting anything yet:

  - the data: every property of the points that the model can calculate, with the units of the
    package, in groups by property and phase, split into training, validation and test points
    ([`fit_data`](@ref); `split = nothing` keeps them all for training). A database is first
    narrowed to the points of exactly the components of the model; `filters` (`temperature =
    (250.0, 400.0)`, `property = [...]`, `outliers = ...`, and the other keywords of
    [`fit_data`](@ref) and [`points`](@ref)) narrow them further.
  - the parameters: by default the ones of [`default_parameters`](@ref) (the own parameters of a
    pure substance, the pairs of a mixture, of the kinds in `pairs`), with their bounds; or a
    `NamedTuple` of `name => (initial, lower, upper)`. `fixed` names the ones that keep their
    initial value.
  - the solver: the default chain ([`SolverChain`](@ref)), which picks its stages by what the model
    can differentiate.
  - `penalty = :auto` is `100` (percent) for a mixture, whose bubble and dew points may have no
    value, and `1000` otherwise.

With an equation of state of Clapeyron the model is built from its constructor and the names of
the components, with the submodels that are given (`mixing = MHV1Rule`, `activity = NRTL`,
`alpha = TwuAlpha`, `translation = PenelouxTranslation`, `idealmodel = ReidIdeal`) and the molar
masses of Clapeyron.

The plan shows the data and the parameters; [`edit_plan`](@ref) changes it and [`fit_model`](@ref)
runs it.
"""
function fit_plan(source, build; parameters = :auto, kwargs...)
    parameters isa NamedTuple || throw(
        ArgumentError(
            "a model given as a function of its parameters needs `parameters`, a NamedTuple of name => (initial, lower, upper)",
        ),
    )
    start = map(p -> p isa Real ? Float64(p) : Float64(first(p)), parameters)
    model = build(start)
    model isa AbstractModel || throw(
        ArgumentError(
            "the function of the parameters returned a $(typeof(model)), not a model",
        ),
    )
    return fit_plan(source, model; build, parameters, kwargs...)
end

function fit_plan(
    source,
    model::AbstractModel;
    build = model,
    parameters = :auto,
    fixed = (),
    pairs = nothing,
    split = (0.7, 0.15, 0.15),
    optimizer::SolverChain = SolverChain(),
    loss::AbstractLoss = SquaredLoss(),
    deviation::DeviationSpec = DeviationSpec(),
    penalty = :auto,
    filters...,
)
    components = model_components(model)
    mixture = components !== nothing && length(components) > 1
    # the components by their keys when the model names them otherwise (`component_keys`)
    wanted = get(filters, :component_keys, components)
    selected =
        source isa Database && wanted !== nothing ?
        points(source; component = wanted, exact = true, match = :all) : source
    data = fit_data(selected, model; split, filters...)
    npoints(data, :train) > 0 || throw(
        ArgumentError(
            "there are no points of $(components === nothing ? "the model" : join(components, " + ")) that the model can calculate in the source (with these filters)",
        ),
    )
    chosen, defaults_fixed = if parameters === :auto
        d = pairs === nothing ? default_parameters(model) : default_parameters(model; pairs)
        d.parameters, Tuple(Symbol.(d.fixed))
    else
        parameters isa NamedTuple || throw(
            ArgumentError(
                "parameters is :auto or a NamedTuple of name => (initial, lower, upper)",
            ),
        )
        parameters, ()
    end
    names = fixed isa Symbol ? (fixed,) : Tuple(Symbol.(fixed))
    for f in names
        f in keys(chosen) || throw(
            ArgumentError(
                "the fixed parameter $(repr(f)) is not one of $(join(repr.(keys(chosen)), ", "))",
            ),
        )
    end
    penalty === :auto && (penalty = mixture ? 100.0 : 1.0e3)
    penalty isa Real ||
        throw(ArgumentError("penalty is :auto or a number, got $(repr(penalty))"))
    options = (; loss, deviation, penalty = Float64(penalty))
    return FitPlan(
        model,
        build,
        data,
        chosen,
        Tuple(unique((defaults_fixed..., names...))),
        optimizer,
        options,
    )
end

function Base.show(io::IO, ::MIME"text/plain", plan::FitPlan)
    println(io, "FitPlan of ", plan.model)
    d = plan.data
    println(
        io,
        "  data: ",
        npoints(d, :train),
        " training, ",
        npoints(d, :validation),
        " validation and ",
        npoints(d, :test),
        " test points in ",
        length(d.groups),
        " groups",
    )
    for g in d.groups
        counts = map(s -> length(subset_range(g, s)), (:train, :validation, :test))
        println(
            io,
            "    ",
            rpad(g.property, 36),
            rpad(g.phase, 10),
            lpad(sum(counts), 6),
            "  (",
            join(counts, "/"),
            ")",
        )
    end
    println(io, "  parameters:")
    for (name, spec) in pairs(plan.parameters)
        start, lower, upper = spec isa Real ? (spec, -Inf, Inf) : spec
        println(
            io,
            "    ",
            rpad(name, 14),
            name in plan.fixed ? "fixed at " * short(start) :
            "from " * short(start) * " in [" * short(lower) * ", " * short(upper) * "]",
        )
    end
    return print(io, "  solver: ", plan.optimizer)
end

Base.show(io::IO, plan::FitPlan) = print(
    io,
    "FitPlan(",
    plan.model,
    "; ",
    npoints(plan.data, :train),
    " points, ",
    count(n -> !(n in plan.fixed), keys(plan.parameters)),
    " free parameters)",
)

"""
    edit_plan(plan; drop = (), fix = (), free = (), bounds = (), optimizer, options...) -> FitPlan

A copy of `plan` with some changes:

  - `drop`: the properties whose groups leave the data (`"Bubble pressure"`), or `property =>
    phase` pairs for one phase only.
  - `fix`: names of parameters that keep their initial value, or `name => value` to fix one at
    another value.
  - `free`: names of fixed parameters that the fit may change.
  - `bounds`: `name => (lower, upper)`.
  - `optimizer`: another [`SolverChain`](@ref); `options`: `loss`, `deviation` or `penalty`.
"""
function edit_plan(
    plan::FitPlan;
    drop = (),
    fix = (),
    free = (),
    bounds = (),
    optimizer::SolverChain = plan.optimizer,
    options...,
)
    data = plan.data
    drop isa Union{AbstractString,Pair} && (drop = (drop,))
    if !isempty(drop)
        dropped(g) = any(drop) do d
            d isa Pair ? g.property == first(d) && g.phase == last(d) : g.property == d
        end
        groups = [g for g in data.groups if !dropped(g)]
        isempty(groups) && throw(ArgumentError("`drop` leaves no data in the plan"))
        data = FitData(
            groups,
            data.references,
            data.reference_subset,
            data.split_by,
            data.mean,
            data.skipped,
            data.screening,
        )
    end
    parameters = Dict{Symbol,Any}(pairs(plan.parameters))
    order = collect(keys(plan.parameters))
    known(name) =
        haskey(parameters, name) || throw(
            ArgumentError(
                "$(repr(name)) is not a parameter of the plan: $(join(repr.(order), ", "))",
            ),
        )
    spec(name) = (p = parameters[name]; p isa Real ? (Float64(p), -Inf, Inf) : p)
    fixed = Set{Symbol}(plan.fixed)
    for f in (fix isa Union{Symbol,Pair} ? (fix,) : fix)
        name = Symbol(f isa Pair ? first(f) : f)
        known(name)
        if f isa Pair
            _, lower, upper = spec(name)
            value = Float64(last(f))
            parameters[name] = (value, min(lower, value - 1), max(upper, value + 1))
        end
        push!(fixed, name)
    end
    for f in (free isa Symbol ? (free,) : free)
        known(Symbol(f))
        delete!(fixed, Symbol(f))
    end
    for b in (bounds isa Pair ? (bounds,) : bounds)
        name = Symbol(first(b))
        known(name)
        start, _, _ = spec(name)
        lower, upper = Float64.(last(b))
        lower < upper ||
            throw(ArgumentError("the bounds of $(repr(name)) need lower < upper"))
        parameters[name] = (clamp(start, lower, upper), lower, upper)
    end
    chosen = NamedTuple{Tuple(order)}(Tuple(parameters[n] for n in order))
    return FitPlan(
        plan.model,
        plan.build,
        data,
        chosen,
        Tuple(n for n in order if n in fixed),
        optimizer,
        merge(plan.options, values(options)),
    )
end

"""
    fit_problem(plan) -> FitProblem

The [`FitProblem`](@ref) of a [`FitPlan`](@ref).
"""
fit_problem(plan::FitPlan) =
    plan.build isa AbstractModel ?
    FitProblem(
        plan.data,
        plan.build,
        plan.parameters;
        fixed = plan.fixed,
        plan.options...,
    ) :
    FitProblem(
        plan.data,
        plan.build,
        ParameterSpace(; fixed = plan.fixed, plan.parameters...);
        plan.options...,
    )

"""
    fit_model(plan; log = :normal, kwargs...) -> FitResult
    fit_model(source, model; log = :normal, kwargs...) -> FitResult
    fit_model(source, eos, components; mixing, activity, alpha, translation, idealmodel,
              log = :normal, kwargs...) -> FitResult

Fit a model with everything chosen by the package: the plan of [`fit_plan`](@ref) (the keywords
that it takes go to it), run by [`fit_parameters`](@ref) with the solver of the plan. `log` is
what the fit reports while it runs ([`FitLog`](@ref): a line for each stage of the solver and a
bar of its iterations; `:verbose`, `:quiet`, or a `FitLog` that also writes a file), apart from
the log of the database. Other keywords (`maxiters`, `balance = :auto`, `initial`, ...) go to
[`fit_parameters`](@ref).

```julia
using ThermophysicalDB, Clapeyron
db = database()
result = fit_model(db, PR, ["ethanol", "water"]; mixing = MHV1Rule, activity = NRTL,
                   temperature = (280.0, 420.0))
group_report(result)
```
"""
function fit_model(plan::FitPlan; log = :normal, kwargs...)
    return fit_parameters(
        fit_problem(plan);
        optimizer = plan.optimizer,
        log = fit_log(log),
        kwargs...,
    )
end

# The keywords that `fit_model` gives to `fit_parameters`; the others go to `fit_plan`.
const FIT_KEYWORDS = (
    :maxiters,
    :initial,
    :balance,
    :balance_ratio,
    :balance_rounds,
    :balance_damping,
    :subset,
    :bounds,
    :history,
    :scale,
    :keep_best,
    :patience,
    :callback,
    :ad,
    :global_search,
    :grid,
    :search_penalty,
)

function fit_model(source, model; log = :normal, kwargs...)
    fit_kwargs = (k => v for (k, v) in pairs(kwargs) if k in FIT_KEYWORDS)
    plan_kwargs = (k => v for (k, v) in pairs(kwargs) if !(k in FIT_KEYWORDS))
    return fit_model(fit_plan(source, model; plan_kwargs...); log, fit_kwargs...)
end
