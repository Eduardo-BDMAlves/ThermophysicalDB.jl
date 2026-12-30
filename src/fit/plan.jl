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
    # why the plan left a parameter of a pair fixed (see `determined_parameters`)
    reasons::Dict{Symbol,String}
end

# The points of a selection of the user for a model of `components`. A model of a pure substance takes
# only those of its substance, and the user is told how many stay out; for a mixture `fit_data` leaves out
# the points with other compounds.
selection_points(source, components) = source
function selection_points(view::DatabaseView, components)
    length(components) == 1 || return view
    kept = compound_points(view, components)
    if kept === nothing
        @warn "the compound $(repr(only(components))) was not found in the selection, so all its $(length(view)) points are used; `component_keys = [...]` gives its InChIKey"
        return view
    end
    left = length(view) - length(kept)
    left == 0 ||
        @info "$left of the $(length(view)) points of the selection are not of pure $(only(components)) and stay out of the fit"
    return kept
end

# The points of a pure compound by its name in the data or by its InChIKey; `nothing` when neither is known.
# The selection keeps the repeated points that it has.
function compound_points(view::DatabaseView, components)
    for names in (() -> components, () -> component_inchikey.(components; online = false))
        try
            return points(
                view;
                component = names(),
                exact = true,
                match = :all,
                duplicate = true,
            )
        catch err
            err isa ArgumentError || rethrow()
        end
    end
    return nothing
end

"""
    PROPERTY_WEIGHTS

The weights of the properties in a [`fit_plan`](@ref) when the user gives none for them; a property that is not
here counts 1. The variables that bound the vapor-liquid equilibrium weigh the most: the pressures of the bubble and
dew points, then their temperatures. An equation of state seldom reproduces the speed of sound and the expansion
coefficient with the parameters of the other properties, so they weigh little. The weights are a choice of this package, not values from
the literature. The balance of the groups multiplies them.
"""
const PROPERTY_WEIGHTS = Dict{String,Float64}(
    "Bubble pressure" => 100.0,
    "Dew pressure" => 100.0,
    "Bubble temperature" => 30.0,
    "Dew temperature" => 30.0,
    "Mass density" => 10.0,
    "Molar heat capacity at constant pressure" => 10.0,
    "Molar heat capacity at saturation pressure" => 10.0,
    "Vapor or sublimation pressure" => 5.0,
    "Speed of sound" => 0.3,
    "Isobaric coefficient of expansion" => 0.1,
)

# The weights `given` by the user on top of the `known` ones; `:mean` and `:sum` have no weights by property.
merged_weights(known, given) = given isa AbstractDict ? merge(known, given) : given

"""
    fit_plan(source, model; parameters = :auto, fixed = (), pairs = nothing,
             split = (0.7, 0.15, 0.15), critical_point = :auto, optimizer = SolverChain(),
             loss = HuberLoss(),
             deviation = PropertyDeviations(), penalty = :auto, filters...) -> FitPlan
    fit_plan(source, eos, components; mixing, activity, alpha, translation, idealmodel,
             pures = (), sites = (), groups = :auto, ideal = :auto,
             free = nothing, fixed = (), conditions = (), kwargs...) -> FitPlan

The plan of a fit of `model` (an [`AbstractModel`](@ref) that knows its parameters, such as a
[`ClapeyronModel`](@ref), or a function of the `NamedTuple` of the parameters that returns the
model, with `parameters` given) to the points of `source` (a database or a selection of it), without fitting anything yet:

  - the data: every property of the points that the model can calculate, with the units of the
    package, in groups by property and phase, split into training, validation and test points
    ([`fit_data`](@ref); `split = nothing` keeps them all for training). A database is first
    narrowed to the points of exactly the components of the model. A selection
    (`points(db; ...)`, with any filters) keeps its filters, and for a pure substance the points of other
    compounds in it stay out, with a message that says how many; `filters` (`temperature =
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
    `NamedTuple` of `name => (initial, lower, upper)`. Without `pairs` or `free`, a mixture also frees the other
    parameters of its pairs that the data determine: `k`, `l`, the energy and the volume of the cross
    association, and all those of an activity model. The plan measures how much each of them changes
    the points at the start, and leaves out one whose effect is small, or almost that of the
    others, or that has too few points; the plan shows the reason.
    `free` and `pairs` name the free ones instead, and nothing is measured. `fixed` names the ones that keep their
    initial value.
  - the solver: the default chain ([`SolverChain`](@ref)), which picks its stages by what the model
    can differentiate.
  - `group_weights`: the weights of the properties, those of [`ThermophysicalDB.PROPERTY_WEIGHTS`](@ref) by
    default (100 for bubble and dew pressures, 30 for their temperatures, 10 for densities and heat
    capacities, 5 for the vapor pressure of a pure fluid, 0.3 for the speed of sound, 0.1 for the expansion
    coefficient, 1 for the others). A dictionary changes only the properties that it names, and
    `:mean` gives 1 to all.
  - `penalty = :auto` is `100` (percent) for a mixture, whose bubble and dew points may have no
    value, and `1000` otherwise.

With an equation of state of Clapeyron the model is built from its constructor and the names of
the components, with the submodels that are given (`mixing = MHV1Rule`, `activity = NRTL`,
`alpha = TwuAlpha`, `translation = PenelouxTranslation`, `idealmodel = ReidIdeal`, `cubicmodel` and
`assoc_options` where the equation takes them). `solid = SolidHfus` adds the crystals of a mixture, for
its solid-liquid equilibrium temperatures and solubilities. The molar masses are those of the compound database
attached to `source`; Clapeyron gives them for a component that is not there, and for a multifluid
equation, whose molar masses are part of it. A model that Clapeyron does not have needs its methods of Clapeyron first; then it goes here like any other.
`ConstantTranslation` has no values in Clapeyron: its shift starts at zero.

A mixture can take the fits of its pure fluids: `pures` are their results (of [`fit_model`](@ref))
or their models, and the model of the mixture takes all their parameters (those of the equation, the
alpha function, the translation and the ideal gas), shown in the plan as "fit of the pure fluid". They
are not fitted again unless `free` names them (`a_1`, `Vc_2`, ...). The fits must have the equation
and the submodels of the mixture (an `ArgumentError` says which part differs); a component without a
fit keeps the values of Clapeyron or of the files of the user. `sites` adds association sites to
components (`sites = ("carbon dioxide" => (e = 1,),)`, the solvation of carbon dioxide by water in
the CPA). A new site associates with the opposite site of each component that associates with itself,
starting from half its energy and its volume (the modified CR-1 rule), unless the files give that pair:

```julia
co2 = fit_model(db, CPA, ["carbon dioxide"]; cubicmodel = PR, alpha = tcTwuAlpha, ...)
water = fit_model(db, CPA, ["water"]; cubicmodel = PR, alpha = tcTwuAlpha, ...)
fit_plan(db, CPA, ["carbon dioxide", "water"]; cubicmodel = PR, alpha = tcTwuAlpha, ...,
         pures = (co2, water), sites = ("carbon dioxide" => (e = 1,),),
         free = (:k12, :epsilon_assoc12, :bondvol12))
```

Two components that associate with themselves also associate with each other: without a published volume for the pair,
the plan starts from the CR-1 rule (the mean of the energies and the geometric mean of the volumes), where
Clapeyron would leave the pair without bonds. `assoc_options` chooses another rule, or none
(`AssocOptions(combining = :nocombining)`).

A component that Clapeyron has no parameters for starts from a group contribution method, and a pair
without parameters from UNIFAC (modified, Dortmund). Both are starts only: the parameters of the groups
are not fitted, and no value of UNIFAC is data of the fit. With `using GCIdentifier` the groups come from
the structure of the compound in the compound database; `groups` gives them by hand:

  - `SAFTVRMie` starts from the averages of SAFT-γ Mie, `PCSAFT`, `PCPSAFT` and `sPCSAFT` from those of
    the homosegmented gc-PCP-SAFT, and the cubics (`PR`, `PR78`, `RK`, `SRK`) from the critical point
    of Joback, with the acentric factor of Lee and Kesler. `ReidIdeal` takes the heat
    capacity of Joback. For another equation, give `userlocations`.
  - the `k` of a pair, or the parameters of its activity model (NRTL, Wilson, UNIQUAC, ...), start from
    the values whose activity coefficients are closest to those of UNIFAC between 298 K and 348 K. A
    pair keeps its published parameters, and starts as usual when UNIFAC does not have its groups.
    Activity coefficients measured at infinite dilution in the training points take the place of UNIFAC, and
    without them the equal activities of the two liquids measured at one temperature do. The latter also
    replace published parameters that leave more of those points without two liquids.
  - `groups = :none` turns both off, and `groups = ("hexane" => ["CH3" => 2, "CH2" => 4],)` gives the
    groups of a component in the list of the method of its equation, also in place of the parameters
    that Clapeyron has. A `NamedTuple` gives those of each method:
    `"hexane" => (; SAFTgammaMie = [...], UNIFAC = [...])` (also `gcPCPSAFT` and `Joback`).

```julia
using GCIdentifier
fit_plan(db, SAFTVRMie, ["2,2,4-trimethylpentane"])        # no parameters in Clapeyron
```

The plan shows these values as "group contribution" and "UNIFAC".

An equation without an `idealmodel` of yours takes `ReidIdeal` when its data have heat capacities or speeds of
sound, because the default of Clapeyron (`BasicIdeal`) has the heat capacity of a monatomic gas, and the
fit would put that error in the parameters of the equation. It stays with `BasicIdeal`, with a warning, when
a component has no values for `ReidIdeal`. `idealmodel = BasicIdeal` keeps it on purpose.

The ideal gas of a pure fluid is fitted too, when its model has coefficients of each substance
(`ReidIdeal`, `ShomateIdeal`, `AlyLeeIdeal` or `PPDSIdeal`, chosen with `idealmodel`):

  - with heat capacities measured in the ideal gas (phase `"Ideal gas"`), the coefficients are fitted
    to them alone, and they are fixed while the equation is fitted to the other data. The plan shows
    them as "data of the ideal gas";
  - without them, the coefficients are fitted with the equation to the heat capacities and speeds of
    sound of the real fluid. The model is then accurate for those data, but the heat capacity of its
    ideal gas also takes part of the error of the equation: it is not a measurement of the ideal gas.
    The fit changes three coefficients (`ideal_a`, `ideal_b` and `ideal_c` of Reid and Shomate;
    `ideal_A`, `ideal_B` and `ideal_D` of Aly-Lee; `ideal_B`, `ideal_C` and `ideal_D` of PPDS);
  - `ideal = :fixed` keeps the coefficients of the model. With a `free` of your own the fit changes
    only those parameters, and `ideal = :fit` adds the coefficients of the ideal gas to them; `free`
    and `fixed` also take the coefficients by name;
  - a model without values for the substance starts from the curve of Reid, or from the groups of
    Joback;
  - in a mixture the coefficients are those of the pure fluids (`pures`, or
    `stages = :pures_then_pairs`).

Points of the ideal gas are calculated with the ideal gas of the model alone. Enthalpies and entropies
have a reference state of their own, so they stay out of a fit of the ideal gas unless `property` names
them.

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

A solution of salts takes the names of the salts, or the solvents and the ions apart (the salts are then
those of one cation and one anion that have data), with an equation of electrolytes (`ePCSAFT`,
`eSAFTVRMie`, `SAFTVREMie`; see [`ElectrolyteModel`](@ref)). `stage` chooses the parameters: `:salts` (the
default), the pair of the cation and the anion of each salt, or `:ions`, the pairs of the solvent and each
ion. The data of salts fix the sum of their ions, so in each group of salts that share ions one ion, an
anion, keeps its value.

```julia
fit_plan(db, ePCSAFT, ["water", "sodium chloride"])
fit_plan(db, ePCSAFT, ["water"], ["sodium", "potassium", "chloride"]; stage = :ions)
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
    loss::AbstractLoss = HuberLoss(),
    deviation = PropertyDeviations(),
    penalty = :auto,
    ideal::Symbol = :auto,
    default_ideal = nothing,
    filters...,
)
    ideal in (:auto, :fit, :fixed) ||
        throw(ArgumentError("`ideal` is :auto, :fit or :fixed, got $(repr(ideal))"))
    components = model_components(model)
    mixture = components !== nothing && length(components) > 1
    # the components by their keys when the model names them otherwise (`component_keys`)
    wanted = get(filters, :component_keys, components)
    log_step("selecting the points")
    selected =
        wanted === nothing ? source :
        source isa Database ? plan_points(source, model, wanted) :
        selection_points(source, wanted)
    critical_point isa Bool ||
        critical_point === :auto ||
        throw(
            ArgumentError(
                "critical_point is :auto, true or false, got $(repr(critical_point))",
            ),
        )
    log_step("preparing the data")
    group_weights = merged_weights(
        PROPERTY_WEIGHTS,
        get(filters, :group_weights, Dict{String,Float64}()),
    )
    data = fit_data(selected, model; split, filters..., group_weights)
    log_step("choosing the parameters")
    keep_critical =
        critical_point === :auto ?
        fits_critical_point(model) ||
        names_critical_property(get(filters, :property, nothing)) : critical_point === true
    left_out = copy(data.left_out)
    if !keep_critical
        append!(
            left_out,
            unique(g.property for g in data.groups if g.property in CRITICAL_PROPERTIES),
        )
        data = without_groups(data, g -> g.property in CRITICAL_PROPERTIES)
    end
    ideal_specs = (;)
    if parameters === :auto
        # the ideal gas of the model when the user chose none and the data depend on its heat capacity
        if default_ideal !== nothing && needs_ideal(data)
            other = default_ideal()
            build === model && other !== nothing && (build = other)
            other === nothing || (model = other)
        end
        gas =
            ideal_choice(model, data, ideal, free, fixed, get(filters, :property, nothing))
        build === model && (build = gas.model)
        model, data, ideal_specs = gas.model, gas.data, gas.specs
        append!(left_out, gas.notes)
        started = measured_start(model, data)
        build === model && (build = started)
        model = started
    end
    npoints(data, :train) > 0 || throw(
        ArgumentError(
            "there are no points of $(components === nothing ? "the model" : join(components, " + ")) that the model can calculate in the source (with these filters)$(!any(in(CRITICAL_PROPERTIES), left_out) ? "" : "; the critical point was left out, `critical_point = true` keeps it")",
        ),
    )
    # the names of a function of parameters are its own, not those of the model that it returns
    catalogue = build isa AbstractModel ? plan_catalogue(build) : CatalogueEntry[]
    chosen, defaults_fixed = if parameters === :auto
        d = pairs === nothing ? default_parameters(model) : default_parameters(model; pairs)
        merge(d.parameters, ideal_specs), Tuple(Symbol.(d.fixed))
    else
        parameters isa NamedTuple || throw(
            ArgumentError(
                "parameters is :auto or a NamedTuple of name => (initial, lower, upper)",
            ),
        )
        parameters, ()
    end
    selection = PlanSelection(chosen, defaults_fixed, catalogue)
    if free !== nothing
        asked = chosen_names(free)
        more = [k => nothing for k in keys(ideal_specs) if !any(p -> first(p) === k, asked)]
        select_only!(selection, [asked; more])
    elseif !isempty(ideal_specs) && all(is_ideal_group, data.groups)
        # only the ideal gas has data: the equation keeps its values
        select_only!(selection, [k => nothing for k in keys(ideal_specs)])
    end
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
    penalty === :auto && (penalty = mixture ? 100.0 : 1.0e3)
    penalty isa Real ||
        throw(ArgumentError("penalty is :auto or a number, got $(repr(penalty))"))
    deviation = property_deviations(deviation)
    unknown = unknown_deviations(deviation, data)
    isempty(unknown) ||
        @warn "`deviation` names $(join(repr.(unknown), ", ")), which the data of the plan do not have; they have $(join(repr.(unique(g.property for g in data.groups)), ", "))"
    options = (; loss, deviation, penalty = Float64(penalty))
    reasons =
        parameters === :auto && pairs === nothing && free === nothing ?
        free_determined!(selection, data, build, options) : Dict{Symbol,String}()
    needs_scale(selection)
    notify_region(data)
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
        reasons,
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

# Free the parameters of the pairs that the data determine, from their effects at the start of the fit, and return why the
# others stay fixed. What the user fixed stays as it is. Without derivatives in the parameters, or without
# candidates other than the default ones, the selection does not change.
function free_determined!(s::PlanSelection, data::FitData, build, options)
    none = Dict{Symbol,String}()
    build isa AbstractModel || return none
    candidates = filter(n -> in_catalogue(s, n) && !(n in s.held), pair_candidates(build))
    first_ones = filter(n -> n in s.order && !(n in s.fixed), candidates)
    (isempty(first_ones) || length(candidates) == length(first_ones)) && return none
    trial = PlanSelection(
        copy(s.order),
        copy(s.specs),
        copy(s.fixed),
        copy(s.given),
        copy(s.held),
        s.catalogue,
    )
    foreach(n -> select!(trial, n), candidates)
    # (a parameter that is zero in the model has no bounds, and no size for its effect)
    filter!(candidates) do n
        _, lower, upper = trial.specs[n]
        isfinite(upper - lower) && upper > lower
    end
    others = Tuple(n for n in trial.order if !(n in candidates))
    specs = NamedTuple{Tuple(trial.order)}(Tuple(trial.specs[n] for n in trial.order))
    problem = plan_problem(data, build, specs; fixed = others, options...)
    differentiation_hint(problem.build) === :forward || return none
    log_step("measuring what the data say of each parameter of the pairs")
    names = collect(Symbol, free_names(problem.space))
    effects = start_effects(problem, collect(Float64, free_initial(problem.space)))
    chosen, reasons =
        determined_parameters(names, effects, first_ones, npoints(data, :train))
    if isempty(chosen)
        @warn "the points show no effect of the parameters of the pairs at the start, so the plan keeps the default ones: $(join(first_ones, ", "))"
        return none
    end
    foreach(n -> free!(s, n, nothing), chosen)
    foreach(n -> n in s.order && push!(s.fixed, n), keys(reasons))
    return reasons
end

# The properties of the critical point.
const CRITICAL_PROPERTIES = (
    "Critical temperature",
    "Critical pressure",
    "Critical density",
    "Critical molar volume",
    "Critical specific volume",
    "Critical compressibility factor",
)

# ---- the ideal gas in a plan ---------------------------------------------------------------------

# The properties that depend on the heat capacity of the ideal gas.
const CALORIC_PROPERTIES = (
    "Molar heat capacity at constant pressure",
    "Molar heat capacity at constant volume",
    "Specific heat capacity at constant pressure",
    "Specific heat capacity at constant volume",
    "Molar heat capacity at saturation pressure",
    "Speed of sound",
    "Adiabatic compressibility",
    "Joule-Thomson coefficient",
)
# Those with a reference state, which is not that of the model: the coefficients would follow the
# difference between the two.
const REFERENCE_PROPERTIES = ("Molar enthalpy", "Molar entropy")

# The heat capacities, which say the same in the ideal gas at any pressure.
const IDEAL_PROPERTIES = CALORIC_PROPERTIES[1:4]

is_ideal_group(g::FitGroup) = lowercase(g.phase) == "ideal gas"
is_ideal_name(name::Symbol) = startswith(String(name), "ideal_")
names_ideal(names) = any(p -> is_ideal_name(first(p)), chosen_names(names))

# What a plan does with the ideal gas of the model: with heat capacities measured in the ideal gas,
# its coefficients are fitted to them alone and fixed; without them, the fit of the equation changes
# them (`specs`) when some training point depends on them. The coefficients that the user names are
# the choice of the user, and then the points of the ideal gas are data like the others. `notes` says
# what is not in the data of the fit, with the reason.
function ideal_choice(model, data::FitData, ideal::Symbol, free, fixed, property)
    notes = String[]
    mine = (free !== nothing && names_ideal(free)) || names_ideal(fixed)
    specs = mine || ideal === :fixed ? (;) : ideal_parameters(model)
    ideal === :fit &&
        !mine &&
        isempty(specs) &&
        throw(
            ArgumentError(
                "the ideal gas of $(model) has no coefficients to fit; those with coefficients of one substance are ReidIdeal, ShomateIdeal, AlyLeeIdeal and PPDSIdeal (in a mixture they come from the fits of the pure fluids, `pures` or `stages = :pures_then_pairs`)",
            ),
        )
    measured = filter(is_measured_ideal, data.groups)
    if !isempty(specs) && !isempty(measured) && !all(is_ideal_group, data.groups)
        model = with_measured_ideal(model, measured)
        n = sum(length, measured)
        push!(
            notes,
            "$n heat capacities of the ideal gas (its coefficients are fixed to them)",
        )
        data = without_groups(data, is_measured_ideal)
        specs = (;)
    elseif !isempty(specs) && !uses_ideal(data, ideal, free)
        specs = (;)
    end
    fitted = mine || !isempty(specs)
    left(g) =
        (is_ideal_group(g) && !fitted) ||
        (fitted && property === nothing && g.property in REFERENCE_PROPERTIES)
    for g in data.groups
        left(g) || continue
        reason =
            fitted ? "relative to a reference state" : "nothing in the fit changes them"
        push!(notes, "$(g.property), $(g.phase) ($reason)")
    end
    isempty(notes) || (data = without_groups(data, left))
    return (; model, data, specs, notes)
end

# Whether the fit of the equation changes the coefficients of the ideal gas, when they have no data
# of their own: the user asked for it, or did not choose the parameters and a point depends on them.
function uses_ideal(data::FitData, ideal::Symbol, free)
    ideal === :fit && return true
    free === nothing || return false
    return needs_ideal(data)
end

# Whether a training point depends on the heat capacity of the ideal gas.
needs_ideal(data::FitData) = any(data.groups) do g
    g.property in CALORIC_PROPERTIES && !isempty(subset_range(g, :train))
end

is_measured_ideal(g::FitGroup) =
    is_ideal_group(g) && g.property in IDEAL_PROPERTIES && :temperature in g.args

names_critical_property(::Nothing) = false
names_critical_property(p::AbstractString) = p in CRITICAL_PROPERTIES
names_critical_property(p) = any(x -> x isa AbstractString && x in CRITICAL_PROPERTIES, p)

# A copy of the data without the groups that `dropped` takes.
without_groups(data::FitData, dropped) =
    with_groups(data, [g for g in data.groups if !dropped(g)])

with_groups(data::FitData, groups) = with_fields(data; groups)

function Base.show(io::IO, ::MIME"text/plain", plan::FitPlan)
    println(io, "FitPlan of ", plan.model)
    show_submodels(io, plan)
    show_data(io, plan.data, plan.left_out)
    return show_parameters(io, plan)
end

function show_submodels(io::IO, plan::FitPlan)
    submodels = plan_submodels(plan.model)
    isempty(submodels) || println(
        io,
        "  submodels: ",
        join((string(k, " = ", v) for (k, v) in submodels), ", "),
    )
    return nothing
end

# The parameters, the conditions and the solver of the plan.
function show_parameters(io::IO, plan::FitPlan)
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
        reason = wanted ? "" : reason_text(plan, name)
        println(io, "    ", rpad(name, width), text, origin_text(plan, name), reason)
    end
    for e in rest
        text = "fixed at " * short(e.value)
        reason = reason_text(plan, e.name)
        println(io, "    ", rpad(e.name, width), text, origin_text(plan, e.name), reason)
    end
    for (k, c) in enumerate(plan.conditions)
        k == 1 && println(io, "  conditions:")
        at = isempty(c.at) ? "" : " at (" * join(short.(c.at), ", ") * ")"
        println(io, "    ", c.name, at, " = ", short(c.target))
    end
    return print(io, "  solver: ", plan.optimizer)
end

# Why the plan did not free a parameter of a pair.
reason_text(plan::FitPlan, name::Symbol) =
    haskey(plan.reasons, name) ? ": " * plan.reasons[name] : ""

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

# The data without the groups of `drop`: properties, `property => phase` or `property => region`.
function dropped_groups(data::FitData, drop)
    drop isa Union{AbstractString,Pair} && (drop = (drop,))
    isempty(drop) && return data
    dropped(g) = any(drop) do d
        d isa Pair || return g.property == d
        g.property == first(d) && last(d) == (last(d) isa Symbol ? g.region : g.phase)
    end
    left = without_groups(data, dropped)
    isempty(left.groups) && throw(ArgumentError("`drop` leaves no data in the plan"))
    return left
end

# The data of a plan without the groups of `drop` and with other weights or another critical region.
function weighted_plan_data(plan, drop, group_weights, critical_region)
    data = dropped_groups(plan.data, drop)
    group_weights === nothing &&
        critical_region === plan.data.critical_region &&
        return data
    critical_region isa Union{Nothing,CriticalRegion} || throw(
        ArgumentError(
            "critical_region is a CriticalRegion or nothing, got $(repr(critical_region))",
        ),
    )
    weights = merged_weights(data.group_weights, group_weights)
    return with_weights(data, plan.model, weights, critical_region)
end

"""
    edit_plan(plan; drop = (), group_weights, critical_region, fix = (), free = (), bounds = (), optimizer, options...) -> FitPlan

A copy of `plan` with some changes:

  - `drop`: the properties whose groups leave the data (`"Bubble pressure"`), or `property =>
    phase` pairs for one phase only, or `property => :near_critical` for the points near the critical point.
  - `group_weights`: other weights of the properties, `Dict("Speed of sound" => 2.0)`; those that it does not name
    keep the weight of the plan. `:mean` gives 1 to all.
  - `critical_region`: another [`CriticalRegion`](@ref), or `nothing` to leave the points near the critical
    point with the others. Without a `point` it keeps the one of the plan.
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
    group_weights = nothing,
    critical_region = group_weights === :sum ? nothing : plan.data.critical_region,
    fix = (),
    free = (),
    bounds = (),
    conditions = nothing,
    optimizer::SolverChain = plan.optimizer,
    options...,
)
    data = weighted_plan_data(plan, drop, group_weights, critical_region)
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
    # (what the user fixes or frees is no longer a choice of the plan)
    touched = first.([chosen_names(fix); chosen_names(free)])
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
        filter(((name, _),) -> !(name in touched), plan.reasons),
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
    fit_model(source, eos, components; stages = :pures_then_pairs, pure_options = (;),
              kwargs...) -> NamedTuple

Fit a model with everything chosen by the package: the plan of [`fit_plan`](@ref) (the keywords
that it takes go to it), run by [`fit_parameters`](@ref) with the solver of the plan. `log` is
what the fit reports while it runs ([`FitLog`](@ref): first a summary of what it uses, with the
parameters, the statistics of each group of the data and the deviations of the initial model, then a
line for each stage of the solver and a bar of its iterations; `:verbose`, `:quiet`, or a `FitLog` that also writes a file), apart from
the log of the database. Other keywords (`maxiters`, `balance = :none`, `initial`, ...) go to
[`fit_parameters`](@ref).

```julia
using ThermophysicalDB, Clapeyron
db = database()
result = fit_model(db, PR, ["ethanol", "water"]; mixing = MHV1Rule, activity = NRTL,
                   temperature = (280.0, 420.0))
group_report(result.mixture)
result.pures                                # the fits of ethanol and of water, made first
```

`stages` says what the fit of a mixture changes, and in which order:

  - `:pures_then_pairs` (default): each pure fluid is fitted alone first (with its own points and the submodels of the
    mixture), then the mixture takes those fits (`pures` of [`fit_plan`](@ref)) and fits its pairs. A pure fluid
    without points keeps the parameters of Clapeyron.
  - `:recombine`: the same, and then a last fit frees together the parameters that every stage fitted, from
    where the stages ended, to the points of the mixture and of the pure fluids.
  - `:pairs`: only the pairs, with the pure fluids of Clapeyron or of `pures`. It is the default of an activity model,
    of a `CompositeModel` and of `EoSVirial2`, whose pure fluids have no parameters of the equation to fit, and of
    the multifluid models, whose pure fluids have reference equations.
  - `:joint`: the parameters of the pure fluids and of the pairs in one fit, from the values of Clapeyron. It is
    not recommended: many parameters far from their values make up for one another, and the search is long and
    can end in a poor minimum.

A pure fluid already in `pures` (a fit or a model) is not fitted again. `pure_options` are keywords of the fits of the pure fluids: one
`NamedTuple` for all, or `name => NamedTuple` for each (`"water" => (free = (:a, :b, :Vc),)`); the
keywords of the solver (`log`, `maxiters`, `balance`, ...) go to every stage, the others only to
the mixture. The result of `:pures_then_pairs` and `:recombine` is `(; pures, mixture, joint)`: the fits of
the pure fluids in the order of `components` (`nothing` for one without points), the fit of the mixture, and the
last fit of everything (`nothing` without it). The other two give one [`FitResult`](@ref).

```julia
r = fit_model(db, CPA, ["methanol", "water"]; stages = :recombine,
              pure_options = (free = (:a, :b, :c1, :epsilon_assoc, :bondvol),),
              free = (:k12,))
group_report(r.mixture)
```

Solutions of salts (see [`fit_plan`](@ref)) are fitted in stages by default: first the pairs of the solvent
and each ion, to the data of every salt together, then the pair of the cation and the anion of each salt,
with the first ones fixed. One salt, or salts without a common ion, have only the second stage. The result
is `(; ions, salts, joint)`, with `nothing` for a stage that was not run; `stages = :together`, or `free`,
makes a single fit and returns its `FitResult`, and `stages = :ions_then_salts` is an error when the first
stage cannot be run.

```julia
r = fit_model(db, ePCSAFT, ["water"], ["sodium", "potassium", "chloride", "bromide"])
group_report(r.salts)
```

The Helmholtz equation of a pure fluid and the pairs of a multifluid model are fitted by the same function,
with the solvers made for them ([`fit_helmholtz`](@ref) and [`fit_multifluid`](@ref)):

```julia
water = fit_model(db, SingleFluid, ["water"])                       # a FitResult
fit_model(db, EOS_CG, ["propane", "carbon dioxide"])                # a MultifluidFit
fit_model(db, EOS_CG, ["propane", "carbon dioxide"]; pures = (propane,))
fit_model(db, EOS_CG, ["propane", "carbon dioxide"]; stages = :pures_then_pairs)
```

  - `SingleFluid` ([`HelmholtzPlan`](@ref)) starts from the equation of Clapeyron with its coefficients and its
    critical point. A fluid without one starts from the structure of propane ([`helmholtz_template`](@ref)),
    with the critical point of the user (`critical`) or of the data, and the acentric factor (`acentric`), the
    molar mass (`molar_mass`) and the ideal gas (`idealmodel`) of the user, of Clapeyron or of the groups of the
    molecule. `terms` gives other terms, and the options of [`HelmholtzOptions`](@ref) go by their flat names
    (`stability = true`). The result is that of the fit; the log has the loss of the start beside it, and
    `plan.model` is the equation of the start, to compare them (`group_report(water.problem, plan.model)`).
  - `GERG2008`, `EOS_CG` and `EOS_LNG` ([`MultifluidPlan`](@ref)) fit every pair with data, or the `pairs` that
    the user names (`pairs = [("methane", "propane")]`), also those with published values: the reducing
    functions from those values, then the departure function. `losses` has the loss of each pair before and
    after its fit. The other keywords are those of [`fit_multifluid`](@ref) and the filters of the points.
    `free`, `fixed`, `conditions`, or `pairs` with the names of parameters (`(:beta_T, :gamma_T)`), make the
    plan of those parameters instead, a [`FitPlan`](@ref).
  - A component that the base model does not have comes from `pures` (a fit of `SingleFluid`, a
    [`MultifluidPure`](@ref) or a model), or from the equation of Clapeyron. `stages = :pures_then_pairs`
    fits those not in `pures` first, and returns `(; pures, mixture, joint)`.
"""
function fit_model(plan::FitPlan; log = :normal, kwargs...)
    return with_fit_log(log) do l
        problem = fit_problem(plan)
        start = start_values(problem, get(kwargs, :initial, nothing))
        rows = log_summary(
            l,
            problem,
            start;
            title = string(plan.model),
            details = plan_details(plan; balance_options(kwargs)...),
        )
        result = fit_parameters(problem; optimizer = plan.optimizer, log = l, kwargs...)
        # a condition on a parameter takes it out of the free ones of the result
        names = free_names(problem.space)
        kept =
            [something(findfirst(==(n), names)) for n in free_names(result.problem.space)]
        log_result(
            l,
            result.problem,
            result.θ,
            start[kept],
            rows;
            result.solution,
            result.retcode,
        )
        result
    end
end

# The keywords of the balance that the user gave, for the summary.
balance_options(kwargs) =
    (; (k => v for (k, v) in pairs(kwargs) if k in (:balance, :balance_rounds))...)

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
    :global_time,
)

function fit_model(source, model; log = :normal, kwargs...)
    fit_kwargs = (k => v for (k, v) in pairs(kwargs) if k in FIT_KEYWORDS)
    plan_kwargs = (k => v for (k, v) in pairs(kwargs) if !(k in FIT_KEYWORDS))
    return with_fit_log(log) do l
        fit_model(fit_plan(source, model; plan_kwargs...); log = l, fit_kwargs...)
    end
end
