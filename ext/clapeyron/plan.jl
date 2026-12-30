# `fit_plan` and `fit_model` from the constructor of an equation of state of Clapeyron and the
# names of the components.

# The keywords of a constructor of Clapeyron that the plan takes: the submodels and the values of
# the parameters (`userlocations`).
const SOLID_KEYWORDS = (:solid, :solid_userlocations)
const PLAN_SUBMODELS = (
    :model,
    :mixing,
    :activity,
    :alpha,
    :translation,
    :idealmodel,
    :cubicmodel,
    :radial_dist,
    :puremodel,
    :assoc_options,
    :reference_state,
    :userlocations,
    :mixing_userlocations,
    :activity_userlocations,
    :alpha_userlocations,
    :translation_userlocations,
    :ideal_userlocations,
    :pure_userlocations,
    :verbose,
    :saturation,
    :liquid,
    :gas,
    :saturation_userlocations,
    :liquid_userlocations,
    SOLID_KEYWORDS...,
)

# The parameters that Clapeyron has no values for, with the value that the package gives.
function package_values(chosen, n::Int)
    get(chosen, :translation, nothing) === Clapeyron.ConstantTranslation &&
    !haskey(chosen, :translation_userlocations) || return (;), ()
    return (; translation_userlocations = (; v_shift = zeros(n))), (:translation_v_shift,)
end

# The molar masses of the components from the compound database attached to the source of the data, in
# place of those of the files of Clapeyron: a mass density is converted with the molar mass of the
# substance of the data. A value of the user stays, and so does that of a component that the database
# does not have, and those of a multifluid model, which are part of its equation.
function set_compound_masses!(model, components, source)
    compounds = ThermophysicalDB.source_compounds(source)
    compounds === nothing && return model
    is_multifluid(model) && return model
    params = params_at(model, Symbol[])
    params !== nothing && hasproperty(params, :Mw) || return model
    Mw = params.Mw
    Mw isa Clapeyron.SingleParam && origin_of(Mw) in (:clapeyron, :groups) || return model
    for (i, name) in enumerate(components)
        key = ThermophysicalDB.source_key(source, name)
        mass = ThermophysicalDB.exact_molar_mass(compounds, key)
        isfinite(mass) && (Mw.values[i] = mass)
    end
    return model
end

function plan_model(
    eos,
    components,
    submodels;
    pures = (),
    sites = (),
    groups = :auto,
    source = nothing,
    check_ideal::Bool = true,
)
    # (`SPUNG` has no list of its components, so no model of the package can be made from it)
    eos === Clapeyron.SPUNG && throw(
        ArgumentError(
            predictive_message(:SPUNG, "it is predictive, from a reference fluid"),
        ),
    )
    # the equation whose second virial coefficient `EoSVirial2` takes
    if eos === Clapeyron.EoSVirial2
        equation = get(submodels, :model, nothing)
        needs_equation(equation)
        rest = Base.structdiff(submodels, (; model = nothing))
        return virial_of(
            plan_model(
                equation,
                components,
                rest;
                pures,
                sites,
                groups,
                source,
                check_ideal,
            ),
        )
    end
    solid = plan_solid(components, submodels)
    chosen = (;
        (
            k => v for
            (k, v) in pairs(submodels) if v !== nothing && !(k in SOLID_KEYWORDS)
        )...
    )
    chosen, started = with_groups(eos, components, chosen, pures, groups, source)
    if !isempty(pures) || !isempty(sites)
        chosen = with_pures(eos, components, chosen, pures, sites, check_ideal)
    end
    extra, names = package_values(chosen, length(components))
    built = eos(collect(String, components); chosen..., extra...)
    # (`XiangDeiters`, `PropaneRef`, ...: the equation comes out ready, from the critical point or from an article)
    built isa Clapeyron.SingleFluid && throw(
        ArgumentError(
            "$(nameof(eos)) makes a finished Helmholtz equation and has no parameters of a component to fit; calculate with it as `ClapeyronModel($(nameof(eos))(...))`, or fit the terms of an equation with `SingleFluid`",
        ),
    )
    combined = Tuple{Int,Int}[]
    if eos isa Type && !haskey(chosen, :assoc_options)
        combined = pairs_without_association(built)
        isempty(combined) || (
            built = eos(
                collect(String, components);
                chosen...,
                extra...,
                assoc_options = combining_options(built.assoc_options),
            )
        )
    end
    m = ClapeyronModel(built; molar_mass = :clapeyron)
    set_compound_masses!(m.model, m.components, source)
    # what the catalogue needs to tell the origin of each value
    known = Dict{Symbol,Any}()
    solid === nothing || (known[:solid] = solid)
    isempty(names) || (known[:package_values] = names)
    isempty(started) || (known[:group_components] = Tuple(started))
    isempty(pures) || (
        known[:fitted_components] =
            Tuple(only(Clapeyron.component_list(pure_model(r))) for r in pures)
    )
    if !isempty(known)
        m = ClapeyronModel(
            m.model,
            m.constructor,
            m.components,
            merge(m.options, (; known...)),
        )
    end
    m = check_fittable(with_others(with_unifac(m, groups, source)))
    return with_combined_origin(m, combined)
end

# The association between two components that associate with themselves. Clapeyron combines nothing by default
# (`combining = :nocombining`): without a published volume for the pair the two do not bond with each other, and the
# `k` of a fit has to make up for the bonds that are not there. The plan starts such a pair from the CR-1
# rule, the mean energy and the geometric mean of the volumes; the published values of a pair stay.
const PLAN_COMBINING = :cr1

# The pairs of components that both associate with themselves and have no volume of association between them, in a
# model that has no combining rule for it.
function pairs_without_association(model)
    found = Tuple{Int,Int}[]
    hasproperty(model, :params) && hasproperty(model, :assoc_options) || return found
    # (ADPCSAFT and DAPT associate without a volume)
    has_association(model.params) && hasproperty(model.params, :bondvol) || return found
    options, volume = model.assoc_options, model.params.bondvol
    options isa Clapeyron.AssocOptions && options.combining === :nocombining || return found
    # (an equation of groups has the sites of its groups, not of the components)
    volume isa Clapeyron.AssocParam && volume.components == model.components || return found
    values_ = Clapeyron.raw_values(volume)
    bonds(i, j) = any(k -> values_[k] > 0, association_entries(volume, i, j))
    n = length(model.components)
    append!(
        found,
        (i, j) for i = 1:n for j = (i+1):n if bonds(i, i) && bonds(j, j) && !bonds(i, j)
    )
    return found
end

combining_options(o::Clapeyron.AssocOptions) = Clapeyron.AssocOptions(;
    (f => getfield(o, f) for f in fieldnames(Clapeyron.AssocOptions))...,
    combining = PLAN_COMBINING,
)

# The catalogue says that the volumes of the pairs `combined` come from the rule.
function with_combined_origin(m::ClapeyronModel, combined)
    isempty(combined) && return m
    n = length(m.components)
    before = get(m.options, :pair_origins, Dict{Symbol,Symbol}())
    origins = Dict{Symbol,Symbol}(
        ThermophysicalDB.pair_name(:bondvol, i, j, n) => :combining for (i, j) in combined
    )
    return ClapeyronModel(
        m.model,
        m.constructor,
        m.components,
        merge(m.options, (; pair_origins = merge(before, origins))),
    )
end

# The solid of a mixture (`solid = SolidHfus`), built by Clapeyron for the components that have parameters of it, as
# the options of the model keep it (`split_solid`). A solvent whose crystal never forms often has none.
function plan_solid(components, submodels)
    solid = get(submodels, :solid, nothing)
    solid === nothing && return nothing
    length(components) > 1 || throw(
        ArgumentError(
            "`solid` is for the crystals of a mixture; for the sublimation of a pure fluid give the model, `ClapeyronModel(CompositeModel(...; fluid, solid))`",
        ),
    )
    names = collect(String, components)
    locations = something(get(submodels, :solid_userlocations, nothing), String[])
    build(; options...) = last(
        split_solid(
            Clapeyron.CompositeModel(names; fluid = Clapeyron.BasicIdeal, options...),
        ),
    )
    if solid isa Clapeyron.EoSModel
        # the solid of a fit of one component, for example
        own = Clapeyron.component_list(solid)
        issubset(own, names) || throw(
            ArgumentError(
                "the solid is of $(join(own, ", ")), and the mixture has $(join(names, ", "))",
            ),
        )
        own == names || return build(; solid, mapping = [[(n, 1)] => (n, 1) for n in own])
    end
    # a model already built, or a table of values, which is of all the components
    (solid isa Clapeyron.EoSModel || !(locations isa AbstractVector)) &&
        return build(; solid, solid_userlocations = locations)
    known = filter(name -> has_solid_parameters(solid, name, locations), names)
    length(known) in (0, length(names)) &&
        return build(; solid, solid_userlocations = locations)
    @info "no crystal of $(join(setdiff(names, known), ", ")): Clapeyron has no parameters of its solid (`solid_userlocations` gives them)"
    return build(;
        solid = solid(known; userlocations = locations),
        mapping = [[(name, 1)] => (name, 1) for name in known],
    )
end

function has_solid_parameters(solid, name, locations)
    try
        solid([name]; userlocations = locations)
        return true
    catch err
        nameof(typeof(err)) === :MissingException || rethrow()
        return false
    end
end

# The model of a plan and, when the user chose no ideal gas, the keyword of `fit_plan` that builds the same
# model with `ReidIdeal`, for data that depend on the heat capacity of the ideal gas.
function plan_model_and_ideal(eos, components, submodels; pures = (), kwargs...)
    correlation =
        plan_correlation(eos, components, submodels, get(kwargs, :source, nothing))
    correlation === nothing || return correlation, (;)
    get(submodels, :idealmodel, nothing) === nothing ||
        return plan_model(eos, components, submodels; pures, kwargs...), (;)
    with_ideal(ideal) =
        try
            plan_model(
                eos,
                components,
                (; submodels..., idealmodel = ideal);
                pures,
                kwargs...,
                check_ideal = false,
            )
        catch err
            err isa MissingException || rethrow()
            @warn "a component has no values for $(nameof(ideal)), so the ideal gas stays the default of the equation: its heat capacities and speeds of sound are not accurate; give `idealmodel` or `ideal_userlocations`"
            nothing
        end
    # the ideal gas of the fits of the pure fluids is that of the mixture
    ideals = [ideal_type(pure_model(r)) for r in pures]
    found = findfirst(i -> i !== nothing && i !== Clapeyron.BasicIdeal, ideals)
    model = found === nothing ? nothing : with_ideal(ideals[found])
    model === nothing || return model, (;)
    model = plan_model(eos, components, submodels; pures, kwargs..., check_ideal = false)
    ideal_type(model.model) === Clapeyron.BasicIdeal && found === nothing ||
        return model, (;)
    return model, (; default_ideal = () -> with_ideal(Clapeyron.ReidIdeal))
end

# The constructor of the ideal gas of an equation; `nothing` for a model without one (that of an activity
# model is in its pure fluids).
ideal_type(model) =
    hasproperty(model, :idealmodel) && model.idealmodel !== nothing ?
    Base.typename(typeof(model.idealmodel)).wrapper : nothing

function split_submodels(kwargs)
    submodels = (; (k => v for (k, v) in pairs(kwargs) if k in PLAN_SUBMODELS)...)
    rest = (;
        (
            k => v for
            (k, v) in pairs(kwargs) if !(k in PLAN_SUBMODELS || k in PURE_KEYWORDS)
        )...
    )
    pure = (; (k => v for (k, v) in pairs(kwargs) if k in PURE_KEYWORDS)...)
    return submodels, rest, pure
end

function ThermophysicalDB.fit_plan(
    source,
    eos::Union{Type{<:Clapeyron.EoSModel},Function},
    components::AbstractVector{<:AbstractString};
    kwargs...,
)
    is_electrolyte(eos) &&
        return electrolyte_plan(source, eos, components, nothing; kwargs...)
    kind = equation_kind(eos, components, kwargs)
    kind === :none || return equation_plan(kind, source, eos, components; kwargs...)
    submodels, rest, pure = split_submodels(kwargs)
    keys_ = get(rest, :component_keys, nothing)
    ThermophysicalDB.log_step("building the model")
    structures = ThermophysicalDB.keyed_source(source, components, keys_)
    model, ideal =
        plan_model_and_ideal(eos, components, submodels; pure..., source = structures)
    return ThermophysicalDB.fit_plan(source, model; ideal..., rest...)
end

ThermophysicalDB.fit_model(
    source,
    eos::Union{Type{<:Clapeyron.EoSModel},Function},
    components::AbstractVector{<:AbstractString};
    log = :normal,
    kwargs...,
) = ThermophysicalDB.with_fit_log(log) do l
    model_fit(source, eos, components; log = l, kwargs...)
end

function model_fit(
    source,
    eos,
    components;
    stages::Union{Nothing,Symbol} = nothing,
    pure_options = (;),
    joint::Union{Nothing,Bool} = nothing,
    kwargs...,
)
    kind = equation_kind(eos, components, kwargs)
    if kind !== :none
        # the joint fit of the pairs of a multifluid model is on unless the user turns it off
        kind === :multifluid && joint !== nothing && (kwargs = (; kwargs..., joint))
        chosen = something(stages, :pairs)
        return equation_fit(
            kind,
            source,
            eos,
            components;
            stages = chosen,
            pure_options,
            kwargs...,
        )
    end
    is_electrolyte(eos) && return electrolyte_fit(
        source,
        eos,
        components,
        nothing;
        stages = something(stages, :auto),
        joint = joint === true,
        kwargs...,
    )
    joint === nothing || throw(
        ArgumentError(
            "`joint` is for salts and multifluid models; for a mixture give `stages = :recombine` (a last fit of everything) or `stages = :joint` (everything at once)",
        ),
    )
    check_stages(stages, components)
    stages = something(stages, default_stages(eos, components))
    submodels, rest, pure = split_submodels(kwargs)
    stages === :joint &&
        return joint_fit(source, eos, components, submodels, rest, pure, pure_options)
    if stages in (:pures_then_pairs, :recombine)
        return staged_fit(
            source,
            eos,
            components,
            submodels,
            rest,
            pure,
            pure_options,
            stages === :recombine,
        )
    end
    isempty(pure_options) || throw(
        ArgumentError(
            "`pure_options` goes with `stages` that fit the pure fluids: `:pures_then_pairs`, `:recombine` or `:joint`",
        ),
    )
    keys_ = get(rest, :component_keys, nothing)
    ThermophysicalDB.log_step("building the model")
    structures = ThermophysicalDB.keyed_source(source, components, keys_)
    model, ideal =
        plan_model_and_ideal(eos, components, submodels; pure..., source = structures)
    return ThermophysicalDB.fit_model(source, model; ideal..., rest...)
end

# ---- a mixture in stages ----------------------------------------------------------------------
# What a fit of a mixture changes, and in which order (`stages`).
const MIXTURE_STAGES = (:pures_then_pairs, :recombine, :pairs, :joint)

function check_stages(stages, components)
    stages === nothing && return nothing
    stages in MIXTURE_STAGES || throw(
        ArgumentError(
            "`stages` is :pures_then_pairs (each pure fluid, then the pairs), :recombine (the same, then everything together), :pairs (only the pairs) or :joint (everything at once), got $(repr(stages))",
        ),
    )
    length(components) > 1 ||
        throw(ArgumentError("`stages = $(repr(stages))` is for a mixture"))
    return nothing
end

# Without `stages`, the pure fluids of a mixture come first. An activity model, a second virial coefficient taken from
# another equation and a `CompositeModel` (of correlations, or of a fluid and a solid) have no parameters of the
# equation in their pure fluids, and only their pairs are fitted.
default_stages(eos, components) =
    length(components) > 1 && fits_pures(eos) ? :pures_then_pairs : :pairs
fits_pures(eos) = !(
    eos isa Type &&
    eos <: Union{Clapeyron.ActivityModel,Clapeyron.EoSVirial2,Clapeyron.CompositeModel}
)

# The points of the mixture and of each of its pure fluids, for a fit that changes the parameters of both: the
# plan of a mixture takes from a database only the points of exactly its components. A selection of the user
# keeps the points that it has.
whole_source(source, components, component_keys) = source
function whole_source(db::ThermophysicalDB.Database, components, component_keys)
    names = collect(String, something(component_keys, components))
    found = []
    for component in (names, ([name] for name in names)...)
        try
            push!(found, ThermophysicalDB.points(db; component, exact = true, match = :all))
        catch err
            err isa ArgumentError || rethrow()      # a compound that the database does not have
        end
    end
    return isempty(found) ? db : reduce(union, found)
end

# A pure fluid without points keeps the parameters of Clapeyron.
has_no_points(err) = err isa ArgumentError && startswith(err.msg, "there are no points")

# Each pure fluid without a fit in `pures` is fitted alone (with its own points, the submodels of
# the mixture, the keywords of the solver and those of `pure_options`), then the mixture with
# those fits (`pures`), and with `:recombine` once more with the free parameters of every stage
# together, from where the stages ended.
const STAGE_KEYWORDS = (ThermophysicalDB.FIT_KEYWORDS..., :log)

options_of(options::NamedTuple, name) = options
function options_of(options, name)
    for (component, given) in options
        String(component) == name && return given
    end
    return (;)
end

# The key of the component `k` in the data, for the fit of that pure fluid.
key_of(::Nothing, k) = (;)
key_of(component_keys, k) = (; component_keys = [component_keys[k]])

# The part of `groups` that is of one component.
groups_of(groups::Symbol, name) = groups
groups_of(groups, name) = Tuple(g for g in groups if String(first(g)) == name)

# The fits or models of pure fluids that the user gave, by the name of the component.
function given_pures(pure)
    given = Dict{String,Any}()
    for r in get(pure, :pures, ())
        given[only(Clapeyron.component_list(pure_model(r)))] = r
    end
    return given
end

# Every parameter in one fit from the values of Clapeyron: those that the fit of each pure fluid would change (but
# of the ones in `pures`, which keep theirs), and those of the pairs.
function joint_fit(source, eos, components, submodels, rest, pure, pure_options)
    given = given_pures(pure)
    options = (; (k => v for (k, v) in pairs(rest) if !(k in STAGE_KEYWORDS))...)
    free = Pair{Symbol,Any}[]
    add!(plan, suffix) = append!(
        free,
        Symbol(name, suffix) => spec for
        (name, spec) in pairs(plan.parameters) if !(name in plan.fixed)
    )
    add!(
        ThermophysicalDB.fit_plan(
            source,
            eos,
            components;
            submodels...,
            pure...,
            options...,
        ),
        "",
    )
    keys_ = get(rest, :component_keys, nothing)
    for (k, name) in enumerate(components)
        haskey(given, name) && continue
        plan = try
            ThermophysicalDB.fit_plan(
                source,
                eos,
                [String(name)];
                Base.structdiff(submodels, NamedTuple{SOLID_KEYWORDS})...,
                key_of(keys_, k)...,
                groups = groups_of(get(pure, :groups, :auto), name),
                options_of(pure_options, name)...,
            )
        catch err
            has_no_points(err) || rethrow()
            continue
        end
        add!(plan, "_$k")
    end
    return ThermophysicalDB.fit_model(
        whole_source(source, components, keys_),
        eos,
        components;
        stages = :pairs,
        submodels...,
        pure...,
        (; (k => v for (k, v) in pairs(rest) if k !== :free)...)...,
        free = (; free...),
    )
end

function staged_fit(source, eos, components, submodels, rest, pure, pure_options, joint)
    given = given_pures(pure)
    solver = (; (k => v for (k, v) in pairs(rest) if k in STAGE_KEYWORDS)...)
    names = collect(String, components)
    missing_ones = filter(name -> !haskey(given, name), names)
    parts = length(missing_ones) + 1 + joint
    keys_ = get(rest, :component_keys, nothing)
    pures = map(enumerate(names)) do (k, name)
        haskey(given, name) && return given[name]
        ThermophysicalDB.log_part(findfirst(==(name), missing_ones), parts, name)
        try
            return ThermophysicalDB.fit_model(
                source,
                eos,
                [name];
                Base.structdiff(submodels, NamedTuple{SOLID_KEYWORDS})...,
                solver...,
                key_of(keys_, k)...,
                groups = groups_of(get(pure, :groups, :auto), name),
                options_of(pure_options, name)...,
            )
        catch err
            has_no_points(err) || rethrow()
            @warn "there are no points of pure $name to fit, so it keeps the parameters of Clapeyron"
            return nothing
        end
    end
    fitted = Tuple(r for r in pures if r !== nothing)
    sites = (; (k => v for (k, v) in pairs(pure) if k !== :pures)...)
    ThermophysicalDB.log_part(length(missing_ones) + 1, parts, join(names, " + "))
    mixture = ThermophysicalDB.fit_model(
        source,
        eos,
        components;
        stages = :pairs,
        submodels...,
        sites...,
        rest...,
        pures = fitted,
    )
    together = nothing
    if joint
        free = joint_parameters(mixture, pures)
        mixture_options = (; (k => v for (k, v) in pairs(rest) if k !== :free)...)
        ThermophysicalDB.log_part(parts, parts, "the pure fluids and the pairs together")
        together = ThermophysicalDB.fit_model(
            whole_source(source, components, keys_),
            eos,
            components;
            stages = :pairs,
            submodels...,
            sites...,
            mixture_options...,
            pures = fitted,
            free,
        )
    end
    return (; pures = Tuple(pures), mixture, joint = together)
end

# The free parameters of a fit, from their fitted values, with their bounds; `suffix` is the
# position of a pure fluid in the mixture (`a` of the second one is `a_2`).
function free_parameters(r::ThermophysicalDB.FitResult, suffix = nothing)
    s = r.problem.space
    return [
        (suffix === nothing ? n : Symbol(n, "_", suffix)) =>
            (Float64(r.parameters[n]), s.lower[i], s.upper[i]) for
        (i, n) in enumerate(keys(r.parameters)) if !s.fixed[i]
    ]
end

function joint_parameters(mixture, pures)
    free = free_parameters(mixture)
    for (k, r) in enumerate(pures)
        r isa ThermophysicalDB.FitResult && append!(free, free_parameters(r, k))
    end
    return (; free...)
end

# ---- the fitted pure fluids in a mixture ------------------------------------------------------
# `pures` are fits of the pure fluids (or their models) whose parameters the model of the mixture
# takes; `sites` adds association sites to components (the solvation of carbon dioxide by water in
# the CPA: `"carbon dioxide" => (e = 1,)`). Clapeyron writes each pure model to its own files
# (`export_model`: the equation, its alpha function, translation and ideal gas), and the constructor of
# the mixture reads them as `userlocations` of each part, before the files of the user.
const PURE_KEYWORDS = (:pures, :sites, :groups)
# the name of the files of the fitted pure fluids, by which the catalogue tells their origin
const PURE_FILES = "fittedpure"
# the name of the files of the pure fluids that were not fitted (see `complete_pures`)
const KEPT_FILES = "keptpure"

pure_model(r::ThermophysicalDB.FitResult) = pure_model(r.model)
pure_model(m::ClapeyronModel) = m.model
pure_model(m::Clapeyron.EoSModel) = m
pure_model(x) = throw(
    ArgumentError(
        "`pures` takes the results of fits of pure fluids (`fit_model`) or their models, got $(typeof(x))",
    ),
)

# The parts of a model of Clapeyron, by the keyword of the constructor that gives their values.
function part_keywords(model)
    cubic = hasproperty(model, :cubicmodel) ? model.cubicmodel : model
    keywords = Dict{Symbol,Symbol}()
    for (field, keyword) in (
        (:alpha, :alpha_userlocations),
        (:translation, :translation_userlocations),
        (:mixing, :mixing_userlocations),
        (:activity, :activity_userlocations),
    )
        hasproperty(cubic, field) &&
            getproperty(cubic, field) isa Clapeyron.EoSModel &&
            (keywords[nameof(typeof(getproperty(cubic, field)))] = keyword)
    end
    hasproperty(model, :idealmodel) &&
        (keywords[nameof(typeof(model.idealmodel))] = :ideal_userlocations)
    return keywords
end

# The name of the part of a file written by `export_model(model, prefix)`: Clapeyron names it
# by the `summary` of the part, which carries the module (`Clapeyron.CPA`) where Clapeyron is not
# imported.
function file_part(file, prefix)
    part = chop(last(split(basename(file), prefix * "_"; limit = 2)); tail = 4)
    return Symbol(last(split(part, '.')))
end

has_rows(file) = count(!isempty, eachline(file)) > 3

# The parts that the model of the mixture and a pure model must share.
function part_names(model)
    cubic = hasproperty(model, :cubicmodel) ? model.cubicmodel : model
    names = Pair{Symbol,Symbol}[:equation=>nameof(typeof(model))]
    hasproperty(model, :cubicmodel) && push!(names, :cubicmodel => nameof(typeof(cubic)))
    for field in (:alpha, :translation)
        hasproperty(cubic, field) &&
            push!(names, field => nameof(typeof(getproperty(cubic, field))))
    end
    hasproperty(model, :idealmodel) &&
        push!(names, :idealmodel => nameof(typeof(model.idealmodel)))
    return names
end

# They may have another ideal gas when the user chose none (`check_ideal = false`): each pure fluid has the
# one that its own data ask for.
function check_same_parts(pure, mixture, name, check_ideal::Bool)
    for ((part, a), (_, b)) in zip(part_names(pure), part_names(mixture))
        part === :idealmodel && !check_ideal && continue
        a === b || throw(
            ArgumentError(
                "the fit of $(name) has $(part) = $(a) and the mixture $(b): give the mixture the submodels of the fits of its pure fluids",
            ),
        )
    end
end

function add_locations(chosen, files::Dict{Symbol,Vector{String}})
    out = Dict{Symbol,Any}(pairs(chosen))
    for (keyword, list) in files
        given = get(out, keyword, String[])
        given isa AbstractString && (given = [given])
        given isa AbstractVector || throw(
            ArgumentError(
                "with `pures` or `sites`, `$(keyword)` must be files (a vector of paths), not $(typeof(given))",
            ),
        )
        out[keyword] = vcat(list, given)
    end
    return (; out...)
end

# The files of a pure model, by the keyword of the constructor that reads them.
function write_pure!(files, model, prefix, location)
    Clapeyron.export_model(model, prefix; location)
    keywords = part_keywords(model)
    for file in readdir(location; join = true)
        has_rows(file) || continue
        keyword = get(keywords, file_part(file, prefix), :userlocations)
        keyword === :ideal_userlocations && drop_calculated!(file)
        push!(get!(files, keyword, String[]), file)
    end
    return files
end

# A fitted fluid without association has no numbers of sites in its files. When the files of the equation do not
# have the fluid either (carbon dioxide in the CPA), Clapeyron stops the mixture because it does not know them:
# they are zero. The names of the sites are those of the files of the equation (`n_H`, `n_e`).
function write_no_sites!(files, eos, model, location)
    hasproperty(model, :sites) && all(iszero, only(model.sites.n_sites)) || return files
    columns = site_columns(eos)
    isempty(columns) && return files
    table = (;
        species = Clapeyron.component_list(model),
        (column => [0] for column in columns)...,
    )
    file = Clapeyron.ParamTable(:like, table; name = "nosites", location)
    push!(get!(files, :userlocations, String[]), file)
    return files
end

# The columns of the numbers of sites in the files of Clapeyron for an equation. The third line has the header.
function site_columns(eos)
    columns = Symbol[]
    for file in Clapeyron.flattenfilepaths(Clapeyron.default_locations(eos), String[])
        header = split(Clapeyron.getline(file, 3), ',')
        union!(columns, Symbol.(filter(startswith("n_"), strip.(header))))
    end
    return columns
end

# The files of a pure cubic have `a` and `b`, which the constructor calculates from the critical point when no
# component has them and needs for all when one has them. So the components without a fit write theirs too, with
# the values that they have without the files.
function complete_pures(eos, others, chosen, files, dir)
    complete = Dict(k => copy(v) for (k, v) in files)
    for (k, name) in enumerate(others)
        location = mkpath(joinpath(dir, "kept$k"))
        write_pure!(complete, eos([name]; chosen...), KEPT_FILES, location)
    end
    return complete
end

function with_pures(eos, components, chosen, pures, sites, check_ideal)
    dir = mktempdir()
    files = Dict{Symbol,Vector{String}}()
    fitted = Dict{String,Any}()
    for r in pures
        model = pure_model(r)
        names = Clapeyron.component_list(model)
        length(names) == 1 || throw(
            ArgumentError(
                "`pures` takes models of one component, got one of $(length(names))",
            ),
        )
        name = only(names)
        name in components ||
            throw(ArgumentError("$(name) of `pures` is not a component of the mixture"))
        haskey(fitted, name) && throw(ArgumentError("$(name) is twice in `pures`"))
        fitted[name] = model
        location = mkpath(joinpath(dir, "pure$(length(fitted))"))
        write_pure!(files, model, PURE_FILES, location)
        any(s -> first(s) == name, sites) || write_no_sites!(files, eos, model, location)
    end
    if !isempty(sites)
        table = site_table(components, sites)
        push!(
            get!(files, :userlocations, String[]),
            Clapeyron.ParamTable(:like, table; name = "sites", location = dir),
        )
    end
    given = chosen
    chosen = add_locations(given, files)
    mixture = try
        eos(collect(String, components); chosen...)
    catch err
        others = setdiff(collect(String, components), keys(fitted))
        err isa MissingException && !isempty(fitted) && !isempty(others) || rethrow()
        chosen = add_locations(given, complete_pures(eos, others, given, files, dir))
        eos(collect(String, components); chosen...)
    end
    for (name, model) in fitted
        check_same_parts(model, mixture, name, check_ideal)
    end
    isempty(sites) && return chosen
    cross = solvation_table(mixture, components, sites, chosen)
    cross === nothing && return chosen
    file = Clapeyron.ParamTable(:assoc, cross; name = "solvation", location = dir)
    return add_locations(chosen, Dict(:userlocations => [file]))
end

# Clapeyron writes the coefficients of Reid and Shomate twice, one by one and together (`coeffs`), and reads the
# second as a parameter that every component needs: a component whose values come from the files of Clapeyron
# has only the first.
function drop_calculated!(file)
    text = read(file, String)
    occursin("species,a,b,c,d,e,coeffs", text) || return file
    # the values together are the only ones between quotes: "(a, b, c, d, e)"
    write(file, replace(text, ",coeffs" => "", r",\"\([^\"]*\)\"" => ""))
    return file
end

# The sites of `sites` as the columns `n_<site>` of a table of single parameters.
function site_table(components, sites)
    given = Dict{String,Any}(String(first(s)) => last(s) for s in sites)
    for name in keys(given)
        name in components ||
            throw(ArgumentError("$(name) of `sites` is not a component of the mixture"))
    end
    names = sort!(unique!([Symbol(k) for v in values(given) for k in keys(v)]))
    species = [c for c in components if haskey(given, c)]
    columns =
        [Symbol("n_", s) => [Int(get(given[c], s, 0)) for c in species] for s in names]
    return (; species, columns...)
end

# The start of the association between a site of `sites` and the opposite site of another
# component that associates with itself (the modified CR-1 rule: half the energy of that component
# and its volume), for the pairs that the files do not give.
function solvation_table(mixture, components, sites, chosen)
    location = mktempdir()
    Clapeyron.export_model(mixture, "mixture"; location)
    files = filter(
        f -> startswith(basename(f), "assocdata") && has_rows(f),
        readdir(location; join = true),
    )
    rows = NamedTuple[]
    for file in files, line in Iterators.drop(eachline(file), 3)
        isempty(line) && continue
        f = split(line, ',')
        push!(
            rows,
            (;
                species1 = String(f[1]),
                species2 = String(f[2]),
                site1 = String(f[3]),
                site2 = String(f[4]),
                epsilon_assoc = parse(Float64, f[5]),
                bondvol = parse(Float64, f[6]),
            ),
        )
    end
    has(a, sa, b, sb) = any(
        r ->
            (r.species1, r.site1, r.species2, r.site2) == (a, sa, b, sb) ||
            (r.species1, r.site1, r.species2, r.site2) == (b, sb, a, sa),
        rows,
    )
    out = NamedTuple[]
    for (name, given) in sites, site in keys(given)
        a, sa = String(name), String(site)
        for r in rows
            r.species1 == r.species2 && r.species1 != a || continue
            for (mine, theirs) in ((r.site1, r.site2), (r.site2, r.site1))
                mine == sa || continue
                # `a` takes the place of the site `mine` of the other component, so it bonds with
                # the opposite site `theirs`
                has(a, sa, r.species1, theirs) && continue
                push!(
                    out,
                    (;
                        species1 = r.species1,
                        species2 = a,
                        site1 = theirs,
                        site2 = sa,
                        epsilon_assoc = r.epsilon_assoc / 2,
                        bondvol = r.bondvol,
                    ),
                )
            end
        end
    end
    isempty(out) && return nothing
    unique!(out)
    return (;
        species1 = [r.species1 for r in out],
        species2 = [r.species2 for r in out],
        site1 = [r.site1 for r in out],
        site2 = [r.site2 for r in out],
        epsilon_assoc = [r.epsilon_assoc for r in out],
        bondvol = [r.bondvol for r in out],
    )
end
