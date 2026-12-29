# `fit_plan` and `fit_model` for the equations that have solvers of their own: the Helmholtz equation
# of a pure fluid (`SingleFluid`) and the multifluid models (`GERG2008`, `EOS_CG`, `EOS_LNG`).

const MULTIFLUID_BASE = Dict{Any,Symbol}(
    Clapeyron.GERG2008 => :GERG2008,
    Clapeyron.EOS_CG => :EOS_CG,
    Clapeyron.EOS_LNG => :EOS_LNG,
)

# Which of these plans the equation of the user takes: `:fluid`, `:multifluid`, or `:none` for the plan
# of the parameters. A choice of single parameters of the pairs (`free = (:beta_T_12,)`, `pairs =
# (:beta_T, :gamma_T)`) is a fit of those parameters, by the common solver.
function equation_kind(eos, components, kwargs)
    eos === Clapeyron.SingleFluid && return :fluid
    haskey(MULTIFLUID_BASE, eos) || return :none
    length(components) == 1 && return :fluid
    any(k -> haskey(kwargs, k), (:free, :fixed, :conditions, :parameters)) && return :none
    chosen = get(kwargs, :pairs, nothing)
    (chosen isa Symbol || (chosen !== nothing && all(p -> p isa Symbol, chosen))) &&
        return :none
    return :multifluid
end

# ---- the equation of a pure fluid ---------------------------------------------------------------

# The files of GERG-2008, which `SingleFluid` does not read by itself.
const GERG2008_FILES = (;
    userlocations = String["@REMOVEDEFAULTS", "@DB/Empiric/GERG2008/pures"],
    coolprop_userlocations = false,
)

# The equation of Clapeyron for the fluid of that name and where it comes from, or `nothing` twice:
# that of `SingleFluid` (with CoolProp loaded, the reference equations of its fluids), and then the
# shorter equation of GERG-2008.
function known_fluid(name::AbstractString)
    for (options, from) in (
        ((;), "the equation of Clapeyron"),
        (
            GERG2008_FILES,
            "the equation of GERG-2008 (`using CoolProp` gives the reference one)",
        ),
    )
        try
            return Clapeyron.SingleFluid(String(name); verbose = false, options...), from
        catch err
            err isa InterruptException && rethrow()
        end
    end
    return nothing, nothing
end

# The critical point, the acentric factor, the molar mass and the ideal gas that start the equation of a
# fluid that has none: the parameters of Peng-Robinson and of the heat capacity of Reid in Clapeyron, or
# those of the groups of the molecule (Joback).
function fluid_estimates(name, idealmodel, groups, source)
    m = try
        plan_model(Clapeyron.PR, [name], (; idealmodel); groups, source)
    catch err
        err isa InterruptException && rethrow()
        return nothing
    end
    p = m.model.params
    Tc, pc = Float64(p.Tc.values[1]), Float64(p.Pc.values[1])
    ω = Float64(m.model.alpha.params.acentricfactor.values[1])
    # the critical compressibility factor of Lee and Kesler (1975)
    Zc = 0.2905 - 0.085ω
    origin =
        haskey(m.options, :group_components) ? "group contribution (Joback)" :
        "the files of Clapeyron"
    return (;
        T = Tc,
        p = pc,
        rho = pc / (Zc * Clapeyron.R̄ * Tc),
        acentric = ω,
        Mw = Float64(p.Mw.values[1]),
        ideal = m.model.idealmodel,
        origin,
    )
end

needed(x, name, what) =
    x === nothing ?
    throw(
        ArgumentError(
            "there is no $what of $(repr(name)): Clapeyron has no equation or parameters for it, and its groups are not known; give it to `fit_plan`",
        ),
    ) : x

# The start of a fluid without an equation (`helmholtz_template`), with what the user and the data give
# and the estimates for the rest.
function new_fluid(
    name,
    source,
    key,
    terms;
    critical,
    acentric,
    molar_mass,
    idealmodel,
    groups,
    birge_limit,
)
    values_, origin = resolve_critical(source, critical, birge_limit, (; component = key))
    keyed = ThermophysicalDB.keyed_source(source, [name], [key])
    estimate = fluid_estimates(name, idealmodel, groups, keyed)
    guess(field) = estimate === nothing ? nothing : getproperty(estimate, field)
    compounds = ThermophysicalDB.source_compounds(source)
    mass_origin = "given by the user"
    if molar_mass === nothing
        mass =
            compounds === nothing ? NaN : ThermophysicalDB.exact_molar_mass(compounds, key)
        mass_origin = isfinite(mass) ? "the compound database" : "the files of Clapeyron"
        molar_mass = isfinite(mass) ? mass : needed(guess(:Mw), name, "molar mass")
    end
    ω = acentric === nothing ? needed(guess(:acentric), name, "acentric factor") : acentric
    known = critical_values(values_, molar_mass)
    start = (;
        T = known.T === nothing ? needed(guess(:T), name, "critical temperature") : known.T,
        p = known.p === nothing ? needed(guess(:p), name, "critical pressure") : known.p,
        rho = known.rho === nothing ? needed(guess(:rho), name, "critical density") :
              known.rho,
    )
    ideal = idealmodel isa Clapeyron.EoSModel ? idealmodel : guess(:ideal)
    fluid = ThermophysicalDB.helmholtz_template(
        name;
        critical = start,
        molar_mass,
        acentric = ω,
        ideal,
        structure = terms === nothing ? :propane_lemmon2009 : terms,
    )
    origins = Pair{String,String}[
        "start"=>"no equation in Clapeyron: $(terms === nothing ? "the structure of propane (Lemmon et al., 2009)" : terms isa Symbol ? terms : "the terms of the user"), zero coefficients",
        "molar mass"=>mass_origin,
        "acentric factor"=>acentric===nothing ? estimate.origin : "given by the user",
        "ideal gas"=>idealmodel isa Clapeyron.EoSModel ? "given by the user" :
                     estimate===nothing ? "constant heat capacity, 4 R" : estimate.origin,
    ]
    return fluid, values_, origin, origins
end

# The start of a fluid that has an equation: the equation itself. Its critical point is imposed unless
# the user gives another; only what the user gives changes the reducing parameters, since the
# coefficients of the start belong to those of the equation.
function known_start(fluid, critical)
    given = critical_values(critical, fluid.properties.Mw)
    chosen = (; (k => v for (k, v) in pairs(given) if v !== nothing)...)
    origin = map(v -> v === nothing ? :equation : :given, given)
    return merge((; p = fluid.properties.Pc), chosen), origin
end

function helmholtz_plan(
    source,
    components;
    terms = nothing,
    critical = nothing,
    acentric = nothing,
    molar_mass = nothing,
    idealmodel = Clapeyron.ReidIdeal,
    groups = :auto,
    birge_limit::Real = 3.0,
    component_keys = nothing,
    property = nothing,
    maxiters = nothing,
    kwargs...,
)
    name = String(only(components))
    key = component_keys === nothing ? name : String(only(component_keys))
    # `seed` is that of the split of the data, as in every plan
    is_option(k) = k !== :seed && ThermophysicalDB.is_helmholtz_option(k)
    changes = (; (k => v for (k, v) in pairs(kwargs) if is_option(k))...)
    filters = (; (k => v for (k, v) in pairs(kwargs) if !is_option(k))...)
    maxiters === nothing || (changes = merge((; iterations = maxiters), changes))
    fluid, from = known_fluid(name)
    known = fluid !== nothing
    if !known
        fluid, imposed, critical_origin, origins = new_fluid(
            name,
            source,
            key,
            terms;
            critical,
            acentric,
            molar_mass,
            idealmodel,
            groups,
            birge_limit,
        )
        start = ThermophysicalDB.HelmholtzTerms(fluid)
    else
        imposed, critical_origin = known_start(fluid, critical)
        start =
            terms === nothing ? ThermophysicalDB.HelmholtzTerms(fluid) :
            terms isa Symbol ? ThermophysicalDB.HelmholtzTerms(terms) : terms
        origins = Pair{String,String}[
            "start"=>terms===nothing ? "$from, with its coefficients" :
                     "the terms of the user",
            "molar mass"=>"the equation",
            "ideal gas"=>"the equation",
        ]
    end
    all_three = !any(==(:fitted), values(critical_origin))
    defaults = (;
        balance = :auto,
        critical = isempty(imposed) ? nothing : imposed,
        critical_point = all_three,
        # an equation of the literature describes the saturation line: its rows are in the fit at once
        saturation = ThermophysicalDB.SaturationOptions(;
            from_start = known && terms === nothing,
        ),
    )
    # the non-analytic terms are singular at the critical point, and are not part of its conditions
    # the coefficients that the data do not determine stay as published, as in `fit_departure`
    known &&
        terms === nothing &&
        (defaults = merge(defaults, (; ridge = 1.0e-4, ridge_to = :start)))
    all_three &&
        start.counts[4] > 0 &&
        (defaults = merge(defaults, (; fixed = (:nonanalytic,))))
    options = ThermophysicalDB.update_options(
        ThermophysicalDB.HelmholtzOptions();
        merge(defaults, changes)...,
    )
    model = ClapeyronModel(fluid; molar_mass = :clapeyron)
    data, left_out = helmholtz_data(source, model, key, property, options, filters)
    ThermophysicalDB.notify_region(data)
    return ThermophysicalDB.HelmholtzPlan(
        name,
        model,
        start,
        data,
        options,
        critical_origin,
        origins,
        left_out,
    )
end

# The points of the fluid that the solver has rows for, and what stays out, with the reason.
function helmholtz_data(source, model, key, property, options, filters)
    selected =
        source isa ThermophysicalDB.Database ?
        ThermophysicalDB.plan_points(source, model, [key]) :
        ThermophysicalDB.selection_points(source, [key])
    asked =
        property === nothing ? nothing : property isa AbstractString ? [property] : property
    if asked !== nothing
        bad = [p for p in asked if helmholtz_row_spec(p) === nothing]
        isempty(bad) || throw(
            ArgumentError(
                "the fit of a Helmholtz equation has no rows for $(join(repr.(bad), ", "))",
            ),
        )
    end
    data = ThermophysicalDB.fit_data(
        selected,
        model;
        (asked === nothing ? (;) : (; property = asked))...,
        split = (0.7, 0.15, 0.15),
        filters...,
    )
    fit_ideal = options.ideal.mode === :fit
    left_out = copy(data.left_out)
    function reason(g)
        helmholtz_row_spec(g.property) === nothing && return "no rows for it"
        !fit_ideal &&
            ThermophysicalDB.is_ideal_group(g) &&
            return "`ideal = :fit` fits the ideal gas"
        return nothing
    end
    for g in data.groups
        why = reason(g)
        why === nothing || push!(
            left_out,
            g.property * (isempty(g.phase) ? "" : ", " * g.phase) * " ($why)",
        )
    end
    data = ThermophysicalDB.without_groups(data, g -> reason(g) !== nothing)
    ThermophysicalDB.npoints(data, :train) > 0 || throw(
        ArgumentError(
            "there are no points of $(repr(key)) that a Helmholtz equation can be fitted to in the source (with these filters)",
        ),
    )
    return data, left_out
end

# The model of the coefficients of a fitted equation, with everything else of it: what makes the result
# of the fit a `FitResult`, with the reports and the figures of every other.
struct HelmholtzRecipe{F<:Clapeyron.SingleFluid}
    terms::ThermophysicalDB.HelmholtzTerms{Float64}
    fluid::F
end

(r::HelmholtzRecipe)(p::NamedTuple) = ClapeyronModel(
    ThermophysicalDB.helmholtz_fluid(
        ThermophysicalDB.with_coefficients(r.terms, collect(Float64, values(p))),
        r.fluid,
    );
    molar_mass = :clapeyron,
)

const HelmholtzResult = FitResult{<:FitProblem{<:HelmholtzRecipe}}

ThermophysicalDB.balance_report(r::HelmholtzResult) =
    ThermophysicalDB.balance_report(r.solution)
ThermophysicalDB.equation_spec(r::HelmholtzResult; kwargs...) =
    ThermophysicalDB.equation_spec(r.solution; kwargs...)

const HELMHOLTZ_RETCODES = Dict(
    :converged => :Success,
    :budget => :MaxIters,
    :stalled => :Stalled,
    :stagnation => :Stagnated,
    :patience => :EarlyStopped,
)

# The problem that a fitted equation solves. Its loss is that of the multifluid fits: it does not
# follow the points that the robust fit left aside.
function helmholtz_problem(plan, fit)
    free = free_mask(fit.terms, plan.options.constraints.fixed)
    names = Tuple(Symbol(:n, k) for k in eachindex(fit.terms.n))
    space = ParameterSpace(;
        fixed = Tuple(n for (n, f) in zip(names, free) if !f),
        NamedTuple{names}(Tuple(fit.terms.n))...,
    )
    return FitProblem(
        plan.data,
        HelmholtzRecipe(fit.terms, fit.fluid),
        space;
        loss = HuberLoss(1.0),
        penalty = 10.0,
    )
end

# The equation that the fit starts from.
start_model(plan) = ClapeyronModel(
    ThermophysicalDB.helmholtz_fluid(plan.terms, plan.model.model);
    molar_mass = :clapeyron,
)

# The loss of the equation that the fit starts from, as `result.losses.train` measures that of the fit:
# the user compares them. `nothing` for a structure without coefficients.
function start_loss(plan, problem)
    all(iszero, plan.terms.n) && return nothing
    (; loss, penalty) = problem
    return Float64(
        ThermophysicalDB.fit_loss(
            plan.data,
            start_model(plan);
            subset = :train,
            loss,
            penalty,
        ),
    )
end

function helmholtz_result(plan, fit)
    problem = helmholtz_problem(plan, fit)
    return FitResult(
        problem,
        free_initial(problem.space),
        get(HELMHOLTZ_RETCODES, fit.stop, fit.stop),
        fit,
    )
end

ThermophysicalDB.fit_model(
    plan::ThermophysicalDB.HelmholtzPlan;
    log = :normal,
    options...,
) = ThermophysicalDB.with_fit_log(l -> helmholtz_fit(plan, l; options...), log)

function helmholtz_fit(
    plan::ThermophysicalDB.HelmholtzPlan,
    log;
    maxiters = nothing,
    options...,
)
    maxiters === nothing || (options = merge((; iterations = maxiters), values(options)))
    isempty(options) || (plan = ThermophysicalDB.edit_plan(plan; options...))
    started = time()
    log === nothing || ThermophysicalDB.log_line(
        log,
        "fit: $(plan.name), $(ThermophysicalDB.npoints(plan.data, :train)) points in $(length(plan.data.groups)) groups, $(length(plan.terms)) coefficients of a Helmholtz equation",
    )
    start = all(iszero, plan.terms.n) ? nothing : start_model(plan)
    rows = ThermophysicalDB.log_summary(
        log,
        ThermophysicalDB.model_problem(
            plan.data,
            plan.model;
            loss = HuberLoss(1.0),
            penalty = 10.0,
        ),
        start;
        title = "Helmholtz equation of $(plan.name)",
        details = ThermophysicalDB.plan_details(plan),
    )
    fit = ThermophysicalDB.fit_helmholtz(
        plan.data,
        plan.terms,
        plan.model.model;
        options = plan.options,
    )
    fit = ThermophysicalDB.with_fields(fit; plan.critical_origin)
    result = helmholtz_result(plan, fit)
    # the solver leaves out the points where the equation has no root, so they do not show in its cost
    for row in ThermophysicalDB.group_report(result)
        row.missing == 0 ||
            @warn "fit_model: the equation of $(plan.name) gives no value at $(row.missing) of the $(row.n) training points of $(row.property); more `iterations` or `stability = true` can help"
    end
    if log !== nothing
        before, after = start_loss(plan, result.problem), result.losses.train
        text(l) = l === nothing ? "-" : ThermophysicalDB.short(l)
        ThermophysicalDB.log_line(
            log,
            "fit: $(result.retcode), loss $(text(before)) -> $(text(after)) in $(fit.iterations) iterations, $(ThermophysicalDB.seconds(time() - started))",
        )
        ThermophysicalDB.log_result(log, result.problem, result.model, nothing, rows)
    end
    return result
end

# ---- the pairs of a multifluid model --------------------------------------------------------------

# Whether the base model has the equation of the fluid.
function base_has_fluid(base::Symbol, name::AbstractString)
    try
        ClapeyronModel(MultifluidSpec([name]; base))
        return true
    catch err
        err isa InterruptException && rethrow()
        return false
    end
end

# The pure fluids that the user gives, by the names of the components: `MultifluidPure`, the results of
# `fit_model` and `fit_helmholtz`, or models of Clapeyron.
given_pure(p::ThermophysicalDB.MultifluidPure) = p
function given_pure(r::FitResult)
    model = pure_model(r)
    return ThermophysicalDB.MultifluidPure(
        only(Clapeyron.component_list(model)),
        model;
        source = "this package, fit_model",
    )
end
given_pure(f::ThermophysicalDB.HelmholtzFit) = ThermophysicalDB.MultifluidPure(
    only(Clapeyron.component_list(f.fluid)),
    f.fluid;
    source = "this package, fit_helmholtz",
)
given_pure(m) = ThermophysicalDB.MultifluidPure(
    only(Clapeyron.component_list(pure_model(m))),
    pure_model(m);
    source = "given by the user",
)

pure_tuple(pures) = pures isa Union{Tuple,AbstractVector} ? Tuple(pures) : (pures,)

# The components that neither the base model nor `pures` has.
missing_fluids(base, components, pures) =
    [n for n in components if !any(p -> p.name == n, pures) && !base_has_fluid(base, n)]

# The pure fluids of the description: those of the user, and the equations of Clapeyron for the
# components that the base model does not have.
function multifluid_pures(base, components, pures)
    list = collect(ThermophysicalDB.MultifluidPure, map(given_pure, pure_tuple(pures)))
    origins = Pair{String,String}[p.name=>p.source for p in list]
    for name in missing_fluids(base, components, list)
        fluid, equation = known_fluid(name)
        fluid === nothing && throw(
            ArgumentError(
                "$(base) has no equation for $(repr(name)) and Clapeyron has none either: fit one with `fit_model(source, SingleFluid, [$(repr(name))])` and give it in `pures`, or use `stages = :pures_then_pairs`",
            ),
        )
        from = "$equation, not in $base"
        push!(list, ThermophysicalDB.MultifluidPure(name, fluid; source = from))
        push!(origins, name => from)
    end
    return list, origins
end

# The keywords of the fit of the pairs, with their values when the user gives none.
const MULTIFLUID_DEFAULTS = (;
    reducing = :robust,
    departure = true,
    joint = true,
    estimate = :linear,
    min_points = 20,
    split = (0.5, 0.25, 0.25),
    split_by = :stratified,
    seed = 1,
    loss = HuberLoss(1.0),
    penalty = 10.0,
    ridge = 1.0e-3,
    structure = :gerg2008_generalized,
    maxiters = nothing,
    data_options = (;),
    fit_options = (;),
    reducing_options = (;),
)
# Those of `fit_data` that are not filters of the points, which every stage takes.
const MULTIFLUID_DATA_KEYWORDS = (
    :shuffle,
    :group_weights,
    :outliers,
    :disputed,
    :weights,
    :missing_uncertainty,
    :uncertainty_floor,
    :weight_ratio,
    :method_kind,
)

function multifluid_plan(
    source,
    base::Symbol,
    components;
    pures = (),
    pairs = nothing,
    property = ["Vapor or sublimation pressure", "Mass density"],
    component_keys = nothing,
    kwargs...,
)
    names = collect(String, components)
    list, origins = multifluid_pures(base, names, pures)
    spec = MultifluidSpec(names; base, pures = list)
    in_options(k) = haskey(MULTIFLUID_DEFAULTS, k)
    solver(k) = !in_options(k) && k in ThermophysicalDB.FIT_KEYWORDS
    of_data(k) = k in MULTIFLUID_DATA_KEYWORDS
    part(keep) = (; (k => v for (k, v) in Base.pairs(kwargs) if keep(k))...)
    options = merge(MULTIFLUID_DEFAULTS, part(in_options))
    options = merge(
        options,
        (;
            data_options = merge(options.data_options, part(of_data)),
            fit_options = merge(options.fit_options, part(solver)),
            properties = property isa AbstractString ? [String(property)] :
                         collect(String, property),
            component_keys = component_keys === nothing ? nothing :
                             collect(String, component_keys),
        ),
    )
    filters = part(k -> !(in_options(k) || solver(k) || of_data(k)))
    isempty(filters) || (source = ThermophysicalDB.points(source; filters...))
    keys_ = options.component_keys === nothing ? names : options.component_keys
    wanted = pairs === nothing ? nothing : ThermophysicalDB.selected_pairs(spec, pairs)
    rows = map(ThermophysicalDB.multifluid_pairs(spec)) do r
        i, j = findfirst(==(r.a), names), findfirst(==(r.b), names)
        (;
            r.a,
            r.b,
            points = length(system_points(source, keys_[[i, j]], options.properties)),
            r.origin,
            r.departure,
            selected = wanted === nothing || minmax(r.a, r.b) in wanted,
        )
    end
    any(r -> r.selected && r.points >= options.min_points, rows) || throw(
        ArgumentError(
            "no pair of $(join(names, ", ")) has $(options.min_points) points or more in the source (with these filters); `min_points` changes the limit",
        ),
    )
    wider = sum(
        set -> length(system_points(source, keys_[set], options.properties)),
        component_sets(length(names), 3);
        init = 0,
    )
    return ThermophysicalDB.MultifluidPlan(source, spec, rows, wider, options, origins)
end

function ThermophysicalDB.fit_model(
    plan::ThermophysicalDB.MultifluidPlan;
    log = :normal,
    options...,
)
    if !isempty(options)
        solver = (;
            (
                k => v for (k, v) in pairs(options) if
                !haskey(plan.options, k) && k in ThermophysicalDB.FIT_KEYWORDS
            )...
        )
        rest = (; (k => v for (k, v) in pairs(options) if !haskey(solver, k))...)
        fit_options = merge(plan.options.fit_options, solver)
        plan = ThermophysicalDB.edit_plan(plan; fit_options, rest...)
    end
    return ThermophysicalDB.fit_multifluid(
        plan.source,
        plan.spec;
        pairs = [(p.a, p.b) for p in plan.pairs if p.selected],
        log,
        plan.options...,
    )
end

# The pure fluids that the base model does not have are fitted first, then the pairs with them.
function staged_multifluid(source, base, components; pures, pure_options, log, kwargs...)
    names = collect(String, components)
    given = map(given_pure, pure_tuple(pures))
    keys_ = get(kwargs, :component_keys, nothing)
    missing_ones = missing_fluids(base, names, given)
    parts = length(missing_ones) + 1
    fits = map(missing_ones) do name
        ThermophysicalDB.log_part(findfirst(==(name), missing_ones), parts, name)
        keyed =
            keys_ === nothing ? (;) :
            (; component_keys = [keys_[findfirst(==(name), names)]])
        ThermophysicalDB.fit_model(
            source,
            Clapeyron.SingleFluid,
            [name];
            log,
            keyed...,
            options_of(pure_options, name)...,
        )
    end
    ThermophysicalDB.log_part(parts, parts, join(names, " + "))
    mixture = ThermophysicalDB.fit_model(
        multifluid_plan(source, base, names; pures = (given..., fits...), kwargs...);
        log,
    )
    return (; pures = Tuple(fits), mixture, joint = mixture.joint)
end

# The plans and the fits of these equations, from the methods of the constructors (`plan.jl`).
function equation_plan(kind, source, eos, components; kwargs...)
    kind === :fluid && return helmholtz_plan(source, components; kwargs...)
    return multifluid_plan(source, MULTIFLUID_BASE[eos], components; kwargs...)
end

function equation_fit(
    kind,
    source,
    eos,
    components;
    stages::Symbol = :pairs,
    pure_options = (;),
    log = :normal,
    kwargs...,
)
    stages in (:pairs, :pures_then_pairs) || throw(
        ArgumentError(
            "`stages` of a multifluid model is `:pairs` or `:pures_then_pairs`, got $(repr(stages)): the equation of each pure fluid has a solver of its own, which cannot fit the pairs",
        ),
    )
    if stages === :pures_then_pairs
        kind === :multifluid ||
            throw(ArgumentError("`stages = :pures_then_pairs` is for a mixture"))
        return staged_multifluid(
            source,
            MULTIFLUID_BASE[eos],
            components;
            pures = get(kwargs, :pures, ()),
            pure_options,
            log,
            (k => v for (k, v) in pairs(kwargs) if k !== :pures)...,
        )
    end
    isempty(pure_options) ||
        throw(ArgumentError("`pure_options` goes with `stages = :pures_then_pairs`"))
    plan = equation_plan(kind, source, eos, components; kwargs...)
    return ThermophysicalDB.fit_model(plan; log)
end
