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
    # the properties that the plan left out by itself (the critical point, see `fit_plan`)
    left_out::Vector{String}
    # every parameter that a fit can change in the model, and the names of those whose value the
    # user gave to the plan
    catalogue::Vector{CatalogueEntry}
    given::Tuple{Vararg{Symbol}}
    # the parameters that the user fixed, constraints of the fit, and the conditions on properties
    held::Tuple{Vararg{Symbol}}
    conditions::Vector{FitConstraint}
end

"""
    fit_plan(source, model; parameters = :auto, fixed = (), pairs = nothing,
             split = (0.7, 0.15, 0.15), critical_point = :auto, optimizer = SolverChain(),
             loss = SquaredLoss(),
             deviation = DeviationSpec(), penalty = :auto, filters...) -> FitPlan
    fit_plan(source, eos, components; mixing, activity, alpha, translation, idealmodel,
             free = nothing, fixed = (), conditions = (), kwargs...) -> FitPlan

The plan of a fit of `model` (an [`AbstractModel`](@ref) that knows its parameters, such as a
[`ClapeyronModel`](@ref), or a function of the `NamedTuple` of the parameters that returns the
model, with `parameters` given) to the points of `source` (a database or a selection of it), without fitting anything yet:

  - the data: every property of the points that the model can calculate, with the units of the
    package, in groups by property and phase, split into training, validation and test points
    ([`fit_data`](@ref); `split = nothing` keeps them all for training). A database is first
    narrowed to the points of exactly the components of the model; `filters` (`temperature =
    (250.0, 400.0)`, `property = [...]`, `outliers = ...`, and the other keywords of
    [`fit_data`](@ref) and [`points`](@ref)) narrow them further.
  - `critical_point`: whether the critical temperature, pressure and density are data of the fit.
    `:auto` leaves them out for the SAFT equations and the CPA: an analytic equation cannot meet
    both the critical point and the liquid, and since every property counts the same, a few critical
    points would outweigh thousands of densities (for ethanol with PC-SAFT, four critical pressures
    took the deviation of the density from 0.7 % to 4.4 %). `true` keeps them, `false` leaves them
    out for any model; naming one of them in `property` also keeps them. The plan shows what it
    left out.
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
`alpha = TwuAlpha`, `translation = PenelouxTranslation`, `idealmodel = ReidIdeal`, `cubicmodel` and
`assoc_options` where the equation takes them) and the molar masses of Clapeyron. A model that
Clapeyron does not have needs its methods of Clapeyron first; then it goes here like any other.
`ConstantTranslation` has no values in Clapeyron: its shift starts at zero.

Any parameter of the equation and of its submodels can be fitted ([`parameter_catalogue`](@ref) has
their names):

  - `free`: the parameters that the fit changes, and no others: names (`(:c1, :bondvol)`), or names
    with a start or with `(initial, lower, upper)` (`(; c1 = (0.7, 0.0, 2.0))`). Without it, those of
    [`default_parameters`](@ref).
  - `fixed`: names that keep the value of the model, or names with a value (`(; a = 0.85)`).
  - `conditions`: values of what the whole model calculates, in SI: `property => value`, or
    `(; property, value, at, phase)` for a property at a state (`at = (pressure, temperature)`).

What the user fixes and the conditions are equality constraints of an augmented Lagrangian
([`AugmentedLagrangian`](@ref)): the fit runs in rounds, each from the last, until every constraint is
met within a relative $(CONSTRAINT_TOLERANCE); `maxiters` is for each round. A fixed parameter then takes
exactly its value. [`constraint_report`](@ref) has the multipliers, which say what each constraint costs.
A parameter that the user does not name and that is not fitted is a constant of the model, not a
constraint.

```julia
fit_plan(db, CPA, ["ethanol"]; translation = ConstantTranslation, idealmodel = ReidIdeal,
         free = (:c1, :epsilon_assoc, :bondvol, :translation_v_shift), fixed = (a = 0.85, b = 4.9e-5))
```

This holds the critical point of the whole equation, association included:

```julia
fit_plan(db, CPA, ["ethanol"]; idealmodel = ReidIdeal,
         conditions = ("Critical temperature" => 514.8, "Critical pressure" => 6.149e6))
```

The plan shows every parameter with its value and where it comes from: the user, the files of
Clapeyron or a default of this package.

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
    free = nothing,
    fixed = (),
    conditions = (),
    pairs = nothing,
    split = (0.7, 0.15, 0.15),
    critical_point::Union{Bool,Symbol} = :auto,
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
    critical_point isa Bool ||
        critical_point === :auto ||
        throw(
            ArgumentError(
                "critical_point is :auto, true or false, got $(repr(critical_point))",
            ),
        )
    data = fit_data(selected, model; split, filters...)
    keep_critical =
        critical_point === :auto ?
        fits_critical_point(model) ||
        names_critical_property(get(filters, :property, nothing)) : critical_point === true
    left_out = String[]
    if !keep_critical
        left_out =
            unique(g.property for g in data.groups if g.property in CRITICAL_PROPERTIES)
        data = without_groups(data, g -> g.property in CRITICAL_PROPERTIES)
    end
    npoints(data, :train) > 0 || throw(
        ArgumentError(
            "there are no points of $(components === nothing ? "the model" : join(components, " + ")) that the model can calculate in the source (with these filters)$(isempty(left_out) ? "" : "; the critical point was left out, `critical_point = true` keeps it")",
        ),
    )
    # the names of a function of parameters are its own, not those of the model that it returns
    catalogue = build isa AbstractModel ? plan_catalogue(build) : CatalogueEntry[]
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
    selection = PlanSelection(chosen, defaults_fixed, catalogue)
    free === nothing || select_only!(selection, chosen_names(free))
    for (name, value) in chosen_names(fixed)
        free !== nothing &&
            any(p -> first(p) === name, chosen_names(free)) &&
            throw(
                ArgumentError(
                    "the parameter $(repr(name)) is both in `free` and in `fixed`",
                ),
            )
        fix!(selection, name, value)
    end
    needs_scale(selection)
    penalty === :auto && (penalty = mixture ? 100.0 : 1.0e3)
    penalty isa Real ||
        throw(ArgumentError("penalty is :auto or a number, got $(repr(penalty))"))
    options = (; loss, deviation, penalty = Float64(penalty))
    return FitPlan(
        model,
        build,
        data,
        selected_parameters(selection)...,
        optimizer,
        options,
        left_out,
        catalogue,
        Tuple(selection.given),
        Tuple(selection.held),
        checked_conditions(conditions, model),
    )
end

# The conditions of the user, each on a property that the model has.
function checked_conditions(conditions, model)
    found = property_constraints(conditions)
    for c in found
        isfinite(c.target) ||
            throw(ArgumentError("the condition on $(repr(c.name)) needs a finite value"))
        evaluate(model, c.name, c.at...; phase = c.phase)     # an error of a wrong name or `at`
    end
    return found
end

# The parameters of a plan while they are chosen: `name => (initial, lower, upper)` in order, the
# fixed ones, and the ones whose value the user gave.
struct PlanSelection
    order::Vector{Symbol}
    specs::Dict{Symbol,NTuple{3,Float64}}
    fixed::Set{Symbol}
    given::Vector{Symbol}
    held::Vector{Symbol}
    catalogue::Vector{CatalogueEntry}
end

spec_of(p::Real) = (Float64(p), -Inf, Inf)
spec_of(p::NTuple{3,Real}) = Float64.(p)
spec_of(p) = throw(
    ArgumentError(
        "a parameter is a start or a tuple (initial, lower, upper), got $(repr(p))",
    ),
)

PlanSelection(parameters::NamedTuple, fixed, catalogue, given = Symbol[], held = Symbol[]) =
    PlanSelection(
        collect(keys(parameters)),
        Dict{Symbol,NTuple{3,Float64}}(k => spec_of(p) for (k, p) in pairs(parameters)),
        Set{Symbol}(fixed),
        collect(Symbol, given),
        collect(Symbol, held),
        catalogue,
    )

# `(parameters, fixed)` for the plan.
selected_parameters(s::PlanSelection) = (
    NamedTuple{Tuple(s.order)}(Tuple(s.specs[n] for n in s.order)),
    Tuple(n for n in s.order if n in s.fixed),
)

# Names, or names with a value: `name => value` for each, `nothing` for a name alone.
chosen_names(x::Symbol) = Pair{Symbol,Any}[x=>nothing]
chosen_names(x::Pair) = Pair{Symbol,Any}[Symbol(first(x))=>last(x)]
chosen_names(x::NamedTuple) = Pair{Symbol,Any}[k => v for (k, v) in pairs(x)]
chosen_names(x) = reduce(vcat, map(chosen_name, collect(x)); init = Pair{Symbol,Any}[])
chosen_name(x::Union{Symbol,Pair}) = chosen_names(x)
chosen_name(x) = chosen_names(Symbol(x))

# A parameter of the model that is not in the selection yet comes from the catalogue, fixed.
function select!(s::PlanSelection, name::Symbol)
    haskey(s.specs, name) && return s
    k = findfirst(e -> e.name === name, s.catalogue)
    if k === nothing
        names = unique([s.order; [e.name for e in s.catalogue]])
        throw(
            ArgumentError(
                "$(repr(name)) is not a parameter of the model; it has $(join(repr.(names), ", "))",
            ),
        )
    end
    e = s.catalogue[k]
    push!(s.order, name)
    s.specs[name] = (e.value, e.lower, e.upper)
    push!(s.fixed, name)
    return s
end

function free!(s::PlanSelection, name::Symbol, spec)
    select!(s, name)
    delete!(s.fixed, name)
    filter!(!=(name), s.held)
    spec === nothing && return s
    _, lower, upper = s.specs[name]
    s.specs[name] =
        spec isa Real ? (Float64(spec), min(lower, spec), max(upper, spec)) : spec_of(spec)
    given!(s, name)
    return s
end

# Only the parameters of `names` are free.
function select_only!(s::PlanSelection, names)
    foreach(n -> push!(s.fixed, n), s.order)
    empty!(s.held)
    foreach(((name, spec),) -> free!(s, name, spec), names)
    return s
end

function fix!(s::PlanSelection, name::Symbol, value)
    select!(s, name)
    push!(s.fixed, name)
    name in s.held || push!(s.held, name)
    value === nothing && return s
    value isa Real || throw(
        ArgumentError(
            "the value of the fixed parameter $(repr(name)) is a number, got $(repr(value))",
        ),
    )
    _, lower, upper = s.specs[name]
    s.specs[name] = (Float64(value), min(lower, value - 1), max(upper, value + 1))
    given!(s, name)
    return s
end

given!(s::PlanSelection, name::Symbol) = name in s.given || push!(s.given, name)

# A free parameter that starts at zero without bounds has no size for the steps of the solver.
function needs_scale(s::PlanSelection)
    for name in s.order
        start, lower, upper = s.specs[name]
        name in s.fixed ||
            !iszero(start) ||
            isfinite(upper - lower) ||
            !in_catalogue(s, name) ||
            throw(
                ArgumentError(
                    "the parameter $(repr(name)) is zero in the model, which gives no bounds for it: `free = ($name = (initial, lower, upper),)`",
                ),
            )
    end
    return s
end

in_catalogue(s::PlanSelection, name::Symbol) = any(e -> e.name === name, s.catalogue)

# The properties of the critical point.
const CRITICAL_PROPERTIES = (
    "Critical temperature",
    "Critical pressure",
    "Critical density",
    "Critical molar volume",
    "Critical specific volume",
    "Critical compressibility factor",
)

names_critical_property(::Nothing) = false
names_critical_property(p::AbstractString) = p in CRITICAL_PROPERTIES
names_critical_property(p) = any(x -> x isa AbstractString && x in CRITICAL_PROPERTIES, p)

# A copy of the data without the groups that `dropped` takes.
without_groups(data::FitData, dropped) = FitData(
    [g for g in data.groups if !dropped(g)],
    data.references,
    data.reference_subset,
    data.split_by,
    data.mean,
    data.skipped,
    data.screening,
)

function Base.show(io::IO, ::MIME"text/plain", plan::FitPlan)
    println(io, "FitPlan of ", plan.model)
    submodels = plan_submodels(plan.model)
    isempty(submodels) || println(
        io,
        "  submodels: ",
        join((string(k, " = ", v) for (k, v) in submodels), ", "),
    )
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
    isempty(plan.left_out) || println(
        io,
        "    left out: ",
        join(plan.left_out, ", "),
        " (`critical_point = true` keeps them)",
    )
    println(io, "  parameters:")
    rest = [e for e in plan.catalogue if !haskey(plan.parameters, e.name)]
    names = [collect(Symbol, keys(plan.parameters)); [e.name for e in rest]]
    width = maximum(n -> length(String(n)), names; init = 12) + 2
    # the free ones first
    for wanted in (true, false), (name, spec) in pairs(plan.parameters)
        (name in plan.fixed) == wanted && continue
        start, lower, upper = spec
        text =
            wanted ?
            "from " * short(start) * " in [" * short(lower) * ", " * short(upper) * "]" :
            (name in plan.held ? "constrained to " : "fixed at ") * short(start)
        println(io, "    ", rpad(name, width), text, origin_text(plan, name))
    end
    for e in rest
        text = "fixed at " * short(e.value)
        println(io, "    ", rpad(e.name, width), text, origin_text(plan, e.name))
    end
    for (k, c) in enumerate(plan.conditions)
        k == 1 && println(io, "  conditions:")
        at = isempty(c.at) ? "" : " at (" * join(short.(c.at), ", ") * ")"
        println(io, "    ", c.name, at, " = ", short(c.target))
    end
    return print(io, "  solver: ", plan.optimizer)
end

# Where the value (the start of a free parameter) comes from.
function origin_text(plan::FitPlan, name::Symbol)
    name in plan.given && return "  (given by the user)"
    k = findfirst(e -> e.name === name, plan.catalogue)
    return k === nothing ? "" : "  (" * ORIGIN_TEXT[plan.catalogue[k].origin] * ")"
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
  - `fix`: names of parameters (any of [`parameter_catalogue`](@ref)) that keep their initial value, or `name => value` to fix one at
    another value.
  - `free`: names of parameters that the fit may change, or `name => (initial, lower, upper)`; the
    others stay as they are.
  - `bounds`: `name => (lower, upper)`.
  - `conditions`: those of [`fit_plan`](@ref), in place of the ones of the plan.
  - `optimizer`: another [`SolverChain`](@ref); `options`: `loss`, `deviation` or `penalty`.
"""
function edit_plan(
    plan::FitPlan;
    drop = (),
    fix = (),
    free = (),
    bounds = (),
    conditions = nothing,
    optimizer::SolverChain = plan.optimizer,
    options...,
)
    data = plan.data
    drop isa Union{AbstractString,Pair} && (drop = (drop,))
    if !isempty(drop)
        dropped(g) = any(drop) do d
            d isa Pair ? g.property == first(d) && g.phase == last(d) : g.property == d
        end
        data = without_groups(data, dropped)
        isempty(data.groups) && throw(ArgumentError("`drop` leaves no data in the plan"))
    end
    selection =
        PlanSelection(plan.parameters, plan.fixed, plan.catalogue, plan.given, plan.held)
    foreach(((name, value),) -> fix!(selection, name, value), chosen_names(fix))
    foreach(((name, spec),) -> free!(selection, name, spec), chosen_names(free))
    for (name, limits) in chosen_names(bounds)
        select!(selection, name)
        lower, upper = Float64.(limits)
        lower < upper ||
            throw(ArgumentError("the bounds of $(repr(name)) need lower < upper"))
        start = first(selection.specs[name])
        selection.specs[name] = (clamp(start, lower, upper), lower, upper)
    end
    needs_scale(selection)
    return FitPlan(
        plan.model,
        plan.build,
        data,
        selected_parameters(selection)...,
        optimizer,
        merge(plan.options, values(options)),
        plan.left_out,
        plan.catalogue,
        Tuple(selection.given),
        Tuple(selection.held),
        conditions === nothing ? plan.conditions :
        checked_conditions(conditions, plan.model),
    )
end

"""
    fit_problem(plan) -> FitProblem

The [`FitProblem`](@ref) of a [`FitPlan`](@ref).
"""
function fit_problem(plan::FitPlan)
    specs, constraints = constrained_parameters(plan)
    held = Set(Symbol(c.name) for c in constraints)
    fixed = Tuple(n for n in plan.fixed if !(n in held))
    problem = plan_problem(plan.data, plan.build, specs; fixed, plan.options...)
    append!(constraints, plan.conditions)
    return isempty(constraints) ? problem : with_constraints(problem, constraints)
end

# The problem of a plan from its `build`: a function of the parameters here; a model that is its own
# recipe (`ClapeyronModel`) has a method in its extension.
plan_problem(data::FitData, build, specs::NamedTuple; fixed = (), options...) =
    FitProblem(data, build, ParameterSpace(; fixed, specs...); options...)

# The parameters of the plan for its problem, and the constraints of those that the user fixed: they
# are variables near their value. One that is zero without bounds has no size to search in, and stays
# out of the search.
const HELD_WIDTH = 0.1
function constrained_parameters(plan::FitPlan)
    constraints = FitConstraint[]
    specs = Dict{Symbol,NTuple{3,Float64}}(pairs(plan.parameters))
    for name in plan.held
        x, lower, upper = specs[name]
        width = iszero(x) ? HELD_WIDTH * (upper - lower) : HELD_WIDTH * abs(x)
        isfinite(width) || continue
        push!(constraints, parameter_constraint(name, x, iszero(x) ? width : abs(x)))
        specs[name] = (x, x - width, x + width)
    end
    names = keys(plan.parameters)
    return NamedTuple{names}(Tuple(specs[n] for n in names)), constraints
end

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
