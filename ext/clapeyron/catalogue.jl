# ---- the catalogue of the parameters of a model (parameter_catalogue) -----------------------

# The parts of a model whose parameters of one component are named with a prefix.
const PART_PREFIXES = (alpha = :alpha, translation = :translation, ideal = :idealmodel)

# Where the submodel `sub` of a cubic is: in the model, or in the cubic part of the CPA.
function part_path(model, sub::Symbol)
    hasproperty(model, sub) && return [sub]
    hasproperty(model, :cubicmodel) &&
        hasproperty(model.cubicmodel, sub) &&
        return [:cubicmodel, sub]
    return nothing
end

# The parameters at `path` (a submodel, or the equation for an empty path); `nothing` without them,
# or when they belong to groups and not to components.
function params_at(model, path)
    part = getpath(model, path)
    hasproperty(part, :params) && !hasproperty(part, :groups) || return nothing
    return part.params
end

# Where the parameter `name` of the component `i` is, when it is one of a submodel: the two names
# without a prefix (`acentricfactor`, `Vc`), or a name with the prefix of its part. `nothing` when
# the model has none.
function own_place(model, name::Symbol, i::Int)
    if haskey(OWN_PARAMETERS, name)
        return place_in(model, part_path(model, OWN_PARAMETERS[name]), name, i)
    end
    text = String(name)
    for (prefix, sub) in pairs(PART_PREFIXES)
        head = string(prefix, '_')
        startswith(text, head) || continue
        return place_in(model, part_path(model, sub), Symbol(chopprefix(text, head)), i)
    end
    return nothing
end

function place_in(model, path, param::Symbol, i::Int)
    path === nothing && return nothing
    params = params_at(model, path)
    params !== nothing && hasproperty(params, param) || return nothing
    is_component(getproperty(params, param), i) || return nothing
    return OwnParameter(path, param, i, get(DEFAULT_FACTORS, param, 1.0))
end

# The same for a pure substance, where the parameters of the equation itself are set by the
# estimation of Clapeyron: an error for a name of a submodel that the model does not have.
function own_parameter(model, name::Symbol)
    own = own_place(model, name, 1)
    # the cubic part of the CPA has a critical pressure and the CPA has none
    if own === nothing &&
       hasproperty(model, :cubicmodel) &&
       !hasproperty(model.params, name)
        own = place_in(model, [:cubicmodel], name, 1)
    end
    # the estimation of Clapeyron recombines the model after it sets them, which fails for these
    own === nothing &&
        needs_own_recombine(model) &&
        (own = place_in(model, Symbol[], name, 1))
    own === nothing && haskey(OWN_PARAMETERS, name) || return own
    throw(
        ArgumentError(
            "the parameter $(repr(name)) belongs to the $(OWN_PARAMETERS[name]) of the equation, which $(nameof(typeof(model))) does not have",
        ),
    )
end

# The place of `name` of a component of a mixture, `segment_1`: a parameter of a submodel, of the
# equation, or of the cubic part of the CPA. `nothing` when the name is not one.
function component_place(model, name::Symbol)
    m = match(r"^(.+)_([0-9]+)$", String(name))
    m === nothing && return nothing
    base, i = Symbol(m.captures[1]::SubString{String}),
    parse(Int, m.captures[2]::SubString{String})
    1 <= i <= length(model) || return nothing
    is_multifluid(model) && return nothing
    own = own_place(model, base, i)
    own === nothing || return own
    for path in equation_paths(model)
        own = place_in(model, path, base, i)
        own === nothing || return own
    end
    return nothing
end

equation_paths(model) =
    hasproperty(model, :cubicmodel) ? [Symbol[], [:cubicmodel]] : [Symbol[]]

# Whether `p` has a number for the component `i`: one for each component, the diagonal of the pairs,
# or the association of the sites of the component (with one value: those of a component with
# several are parameters of the equation that a fit does not reach).
is_component(p, i::Int) = false
is_component(p::Clapeyron.SingleParam, i::Int) =
    eltype(p.values) <: AbstractFloat && i <= length(p.values)
is_component(p::Clapeyron.PairParam, i::Int) =
    eltype(p.values) <: AbstractFloat && i <= size(p.values, 1)
is_component(p::Clapeyron.AssocParam, i::Int) =
    allequal(Clapeyron.raw_values(p)[k] for k in association_entries(p, i, i)) &&
    !isempty(association_entries(p, i, i))

# The positions of the association of the sites of `i` with those of `j` in the stored values.
function association_entries(p::Clapeyron.AssocParam, i::Int, j::Int)
    v = p.values
    return findall(v.indices) do index
        a, b, _, _ = Clapeyron.Compressed4DMatrices.idx_to_ijab(index)
        return (a, b) == (i, j) || (a, b) == (j, i)
    end
end

own_param(model, own::OwnParameter) =
    getproperty(getpath(model, own.path).params, own.param)

own_value(model, own::OwnParameter) =
    Float64(component_value(own_param(model, own), own.i)) / own.factor
component_value(p::Clapeyron.SingleParam, i::Int) = p.values[i]
component_value(p::Clapeyron.PairParam, i::Int) = p.values[i, i]
component_value(p::Clapeyron.AssocParam, i::Int) =
    Clapeyron.raw_values(p)[first(association_entries(p, i, i))]

# The parameter set in the model, which still has to be recombined.
set_own!(model, own::OwnParameter, x) =
    set_component!(own_param(model, own), own.i, x * own.factor)
function set_component!(p::Clapeyron.SingleParam, i::Int, x)
    p.values[i] = x
    p.ismissingvalues[i] = false
    return nothing
end
function set_component!(p::Clapeyron.PairParam, i::Int, x)
    p.values[i, i] = x
    p.ismissingvalues[i, i] = false
    return nothing
end
function set_component!(p::Clapeyron.AssocParam, i::Int, x)
    Clapeyron.raw_values(p)[association_entries(p, i, i)] .= x
    return nothing
end

# The mixing rule of a model, which the CPA has in its cubic part; `nothing` without one.
function mixing_of(model)
    path = part_path(model, :mixing)
    return path === nothing ? nothing : getpath(model, path)
end

# The activity model that a model is, or that its mixing rule holds; `nothing` without one.
function activity_of(model)
    model isa Clapeyron.ActivityModel && return model
    mixing = mixing_of(model)
    (hasproperty(mixing, :activity) && mixing.activity isa Clapeyron.ActivityModel) ||
        return nothing
    return mixing.activity
end

# A number that changes when the equation does: the Helmholtz energy at a dense state, or the
# excess Gibbs energy of an activity model.
const PROBE_PRESSURE = 1.0e5

function probe(model, V = probe_volume(model))
    n = length(model)
    # not an equimolar mixture, where the effects of two parameters could cancel
    z = [Float64(i) for i = 1:n] ./ (n * (n + 1) / 2)
    T = probe_temperature(model)
    model isa Clapeyron.ActivityModel &&
        return Float64(Clapeyron.excess_gibbs_free_energy(model, PROBE_PRESSURE, T, z))
    return Float64(Clapeyron.eos(model, V, T, z))
end

function probe_volume(model)
    model isa Clapeyron.ActivityModel && return NaN
    n = length(model)
    z = [Float64(i) for i = 1:n] ./ (n * (n + 1) / 2)
    return 3 * least_volume(model, probe_temperature(model), z)
end

# The covolume of the equation. A virial equation has none, and takes a volume of the order of that of a liquid.
function least_volume(model, T, z)
    b = Float64(Clapeyron.lb_volume(model, T, z))
    return iszero(b) ? 1.0e-4 * sum(z) : b
end

function probe_temperature(model)
    hasproperty(model, :params) && hasproperty(model.params, :Tc) || return 300.0
    return 0.7 * minimum(model.params.Tc.values)
end

# Whether `change!(copy of model)` changes the equation.
function acts(change!::F, model) where {F}
    # at the same state before and after: the covolume may change too
    V = probe_volume(model)
    before = probe(model, V)
    changed = deepcopy(model)
    change!(changed)
    after = probe(changed, V)
    return !isapprox(before, after; rtol = 1.0e-10)
end

function own_acts(model, own::OwnParameter)
    x = own_value(model, own)
    isfinite(x) || return false
    step =
        !iszero(x) ? 0.1 * abs(x) :
        own.param === :v_shift ? 0.1 * volume_scale(model) : 1.0e-3
    return acts(model) do m
        set_own!(m, own, x + step)
        recombine_model!(m)
    end
end

# The covolume of an equimolar mixture (m3/mol).
volume_scale(model) =
    least_volume(model, probe_temperature(model), fill(1 / length(model), length(model)))

# The check is for the equations whose mixing rule decides it, the cubics and the CPA; the cross terms of
# the others always enter the equation.
function pair_acts(model, setting::PairParameter)
    model isa Union{Clapeyron.CubicModel,Clapeyron.CPAModel} && setting.alias in (:k, :l) ||
        return true
    x = pair_value(model, setting)
    return acts(m -> set_pairs!(m, [setting], 1:1, [x + 0.1]), model)
end

# The pair parameters of the activity models with parameters of components: the kinds that a fit
# changes by default, the other kinds, and for each kind the start of a pair without a value and
# the half width of its bounds.
struct ActivityParameters
    fitted::Tuple{Vararg{Symbol}}
    others::Tuple{Vararg{Symbol}}
    start::Dict{Symbol,Float64}
    width::Dict{Symbol,Float64}
end

activity_parameters(::Clapeyron.ActivityModel) = nothing
activity_parameters(::Clapeyron.NRTLModel) = ActivityParameters(
    (:a, :b),
    (:c,),
    Dict(:c => 0.3),
    Dict(:a => 20.0, :b => 6000.0, :c => 0.29),
)
# tau = t0 + t1/T + t2 ln T + t3 T, and the non-randomness is a0 + a1 T
activity_parameters(::Clapeyron.aspenNRTLModel) = ActivityParameters(
    (:t0, :t1),
    (:t2, :t3, :a0, :a1),
    Dict(:a0 => 0.3),
    Dict(:t0 => 20.0, :t1 => 6000.0, :t2 => 4.0, :t3 => 0.04, :a0 => 0.29, :a1 => 1.0e-3),
)
activity_parameters(::Clapeyron.WilsonModel) =
    ActivityParameters((:g,), (), Dict(), Dict(:g => 4.0e4))
activity_parameters(::Clapeyron.UNIQUACModel) =
    ActivityParameters((:a,), (), Dict(), Dict(:a => 4000.0))
activity_parameters(::Clapeyron.MargulesModel) =
    ActivityParameters((:A,), (), Dict(), Dict(:A => 10.0))
# chi = a + b/T, the same for both orders of a pair: Clapeyron reads the one of the first component
activity_parameters(::Clapeyron.FloryHugginsModel) =
    ActivityParameters((:a, :b), (), Dict(), Dict(:a => 10.0, :b => 4000.0))
# van Laar is 0/0 at A12 = A21 = 0 and has a pole between two values of opposite signs, so its
# bounds stay on the side of the start (see `activity_spec`)
activity_parameters(::Clapeyron.VanLaarModel) =
    ActivityParameters((:A,), (), Dict(:A => 1.0), Dict(:A => 10.0))

function activity_parameters_or_throw(activity)
    p = activity_parameters(activity)
    p === nothing && throw(
        ArgumentError(
            "the activity model $(nameof(typeof(activity))) has no parameters of the pairs of components to fit (those of UNIFAC and COSMO-SAC belong to groups and surface segments)",
        ),
    )
    return p
end

# The activity models whose parameters of a pair must have the same sign.
one_sign(::Clapeyron.ActivityModel) = false
one_sign(::Clapeyron.VanLaarModel) = true
const ONE_SIGN_EDGE = 1.0e-3

# (initial, lower, upper) of a pair parameter of an activity model.
function activity_spec(activity, p::ActivityParameters, kind::Symbol, x0::Float64)
    start = isfinite(x0) && !iszero(x0) ? x0 : get(p.start, kind, 0.0)
    width = p.width[kind]
    lower, upper = start - width, start + width
    if one_sign(activity) && !iszero(start)
        edge = copysign(ONE_SIGN_EDGE, start)
        start > 0 ? (lower = max(lower, edge)) : (upper = min(upper, edge))
    end
    return (start, lower, upper)
end

# (initial, lower, upper) of a parameter of any sign: at least `least` on each side.
function either_side(x::Float64, spread::Real, least::Real)
    width = max(Float64(spread) * abs(x), Float64(least))
    return (x, x - width, x + width)
end

# (initial, lower, upper) of the parameter `name` of a component whose value is `x`. A value of zero
# says nothing of the size of the parameter: only a volume shift has bounds then.
function own_spec(model, name::Symbol, x::Float64; spread::Real = SPREAD)
    name === :sigma && return around(x, diameter_spread(spread))
    name === :Tc && return around(x, TC_SPREAD)
    name === :Pc && return around(x, PC_SPREAD)
    name === :lambda_r && return around(x, spread; lower = 6.5, upper = 4x)
    name === :acentricfactor && return (x, -1.0, 2.0)
    name === :bondvol &&
        1.0e-4 < x < 0.5 &&
        return around(x, spread; lower = 1.0e-6, upper = 1.0)
    # (the `a` and `b` of an ideal gas are coefficients of a polynomial)
    name in SIZE_PARAMETERS &&
        x > 0 &&
        !(model isa Clapeyron.IdealModel) &&
        return around(x, spread)
    if iszero(x)
        name === :translation_v_shift || return (0.0, -Inf, Inf)
        return either_side(0.0, spread, 0.3 * volume_scale(model))
    end
    return either_side(x, spread, 0.0)
end

# The parameters of the component `i` in the parameters at `path`, as `name => (initial, lower,
# upper)`, only those that change the equation (a translation computed from the critical constants
# writes over its own shift, and a cubic calculates its `a` and `b`).
function component_entries(model, path, i::Int, prefix::Symbol; spread::Real = SPREAD)
    entries = Pair{Symbol,NTuple{3,Float64}}[]
    # `A12` and `A21` are of the pair, not of a component
    model isa Union{Clapeyron.MargulesModel,Clapeyron.VanLaarModel} && return entries
    params = path === nothing ? nothing : params_at(model, path)
    params === nothing && return entries
    for param in propertynames(params)
        param === :Mw && continue
        own = place_in(model, path, param, i)
        own === nothing && continue
        # the diagonal of the pairs of an activity model is zero by definition
        model isa Clapeyron.ActivityModel &&
            getproperty(params, param) isa Clapeyron.PairParam &&
            continue
        is_calculated(getproperty(params, param), i) && continue
        is_shared(model, path, getproperty(params, param)) && continue
        own_acts(model, own) || continue
        name =
            prefix === Symbol("") || haskey(OWN_PARAMETERS, param) ? param :
            Symbol(prefix, '_', param)
        spec = own_spec(model, name, own_value(model, own); spread)
        if prefix === :ideal && length(model) == 1
            spec = something(ideal_spec(ideal_part(model), param), spec)
        end
        push!(entries, name => spec)
    end
    return entries
end

# Whether Clapeyron calculated the value for the component from other parameters (the `a` and `b` of
# a cubic): those are the ones to fit.
is_calculated(p::Clapeyron.SingleParam, i::Int) =
    p.ismissingvalues[i] && !iszero(p.values[i])
is_calculated(p::Clapeyron.PairParam, i::Int) =
    p.ismissingvalues[i, i] && !iszero(p.values[i, i])
is_calculated(p, i::Int) = false

# Whether the parameter of a submodel is the same object as one of the equation (the `c1` of the CPA
# and of its alpha function).
is_shared(model, path, p) = any(equation_paths(model)) do other
    other == path && return false
    length(other) >= length(path) && return false
    params = params_at(model, other)
    return params !== nothing &&
           any(n -> getproperty(params, n) === p, propertynames(params))
end

# Those of the submodel of `prefix` of a pure substance, without the names that have no prefix.
own_entries(model, prefix::Symbol; spread::Real = SPREAD) = filter!(
    e -> !haskey(OWN_PARAMETERS, first(e)),
    component_entries(model, part_path(model, PART_PREFIXES[prefix]), 1, prefix; spread),
)

# Every parameter of the component `i`: of the equation, of the cubic part of the CPA and of the
# submodels, as (name, part, spec).
function all_entries(model, i::Int)
    found = Tuple{Symbol,Symbol,NTuple{3,Float64}}[]
    seen = Set{Symbol}()
    function add(path, prefix, part)
        for (name, spec) in component_entries(model, path, i, prefix)
            name in seen && continue
            push!(seen, name)
            push!(found, (name, part, spec))
        end
    end
    for path in equation_paths(model)
        add(path, Symbol(""), :residual)
    end
    for (prefix, sub) in pairs(PART_PREFIXES)
        add(part_path(model, sub), prefix, prefix)
    end
    return found
end

# Where the value of a parameter comes from: the files of Clapeyron, or the user (a file of theirs,
# or a value given to the constructor, which has no file).
const CLAPEYRON_FILES = pkgdir(Clapeyron)
function origin_of(p)
    files = hasproperty(p, :sourcecsvs) ? p.sourcecsvs : nothing
    (files === nothing || isempty(files)) && return :given
    any(f -> occursin(PURE_FILES, basename(f)), files) && return :fitted
    any(f -> occursin(GROUP_FILES, basename(f)), files) && return :groups
    any(f -> occursin(IDEAL_FILES, basename(f)), files) && return :reid
    return all(f -> startswith(f, CLAPEYRON_FILES), files) ? :clapeyron : :given
end

# The origin of a parameter of a component; `package_values` in the options of the model are the
# parameters whose value this package gave to the constructor (`plan_model`).
function own_origin(m::ClapeyronModel, name::Symbol, own)
    own === nothing && return :clapeyron
    base = is_mixture(m) ? Symbol(replace(String(name), r"_[0-9]+$" => "")) : name
    base in get(m.options, :package_values, ()) && return :package
    name in get(m.options, :measured_ideal, ()) && return :measured
    origin = origin_of(own_param(m.model, own))
    # the files are of the parameter and not of each component, and some components of a mixture may
    # not be in the files of the fits or of the groups
    component = m.components[own.i]
    origin === :fitted &&
        !(component in get(m.options, :fitted_components, (component,))) &&
        (origin = component in get(m.options, :group_components, ()) ? :groups : :clapeyron)
    origin === :groups &&
        !(component in get(m.options, :group_components, (component,))) &&
        (origin = :clapeyron)
    return origin
end

# The place of a parameter of a pure substance, also of the equation itself.
function pure_place(model, name::Symbol)
    own = own_place(model, name, 1)
    own === nothing || return own
    for path in equation_paths(model)
        own = place_in(model, path, name, 1)
        own === nothing || return own
    end
    return nothing
end

# Clapeyron calculates the `a` and `b` of a cubic from `Tc` and `Pc`, and does it again only when
# they are marked as missing, which it loses for `a` (0.6.31): a model with another `Tc` kept the `a`
# of the first one. This is the model with the mark on every value that follows from `Tc` and `Pc`.
function with_calculated_ab(m::ClapeyronModel)
    model = m.model
    model isa Clapeyron.CubicModel &&
    hasproperty(model.params, :Pc) &&
    model.params.a isa Clapeyron.PairParam || return m
    diagonal = [CartesianIndex(i, i) for i = 1:length(model)]
    marked = deepcopy(model)
    fields = (:a, :b)
    for f in fields
        getproperty(marked.params, f).ismissingvalues[diagonal] .= true
    end
    calculated = deepcopy(marked)
    recombine_model!(calculated)
    for f in fields
        p, c = getproperty(marked.params, f), getproperty(calculated.params, f)
        for k in diagonal
            # a value that the user gave stays as it is
            p.ismissingvalues[k] = isapprox(p.values[k], c.values[k]; rtol = 1.0e-10)
        end
    end
    return ClapeyronModel(marked, m.constructor, m.components, m.options)
end

function ThermophysicalDB.parameter_catalogue(m::ClapeyronModel)
    m = with_calculated_ab(m)
    entries =
        is_correlation(m) ? correlation_catalogue(m) :
        is_mixture(m) ? mixture_catalogue(m) : pure_catalogue(m)
    return ThermophysicalDB.ParameterCatalogue(
        string(ThermophysicalDB.model_label(m), " of ", join(m.components, " + ")),
        entries,
    )
end

catalogue_entry(name, part, spec, default, origin) =
    ThermophysicalDB.CatalogueEntry(name, part, spec..., default, origin)

part_of(name::Symbol) =
    name === :acentricfactor ? :alpha :
    name === :Vc ? :translation :
    something(
        findfirst(
            p -> startswith(String(name), string(p, '_')),
            (; (p => p for p in keys(PART_PREFIXES))...),
        ),
        :residual,
    )

function pure_catalogue(m::ClapeyronModel)
    entries = ThermophysicalDB.CatalogueEntry[]
    known = Set{Symbol}()
    m.model isa Clapeyron.EoSModel && !is_multifluid(m.model) || return entries
    if has_family(m.model)
        defaults = ThermophysicalDB.default_parameters(m)
        for (name, spec) in pairs(defaults.parameters)
            push!(known, name)
            origin = own_origin(m, name, pure_place(m.model, name))
            push!(
                entries,
                catalogue_entry(
                    name,
                    part_of(name),
                    spec,
                    !(name in defaults.fixed),
                    origin,
                ),
            )
        end
    end
    for (name, part, spec) in all_entries(m.model, 1)
        name in known && continue
        origin = own_origin(m, name, pure_place(m.model, name))
        push!(entries, catalogue_entry(name, part, spec, false, origin))
    end
    return entries
end

function mixture_catalogue(m::ClapeyronModel)
    entries = ThermophysicalDB.CatalogueEntry[]
    activity = activity_of(m.model)
    known = activity === nothing ? nothing : activity_parameters(activity)
    # an activity model of groups has no parameters of pairs of components
    defaults = activity !== nothing && known === nothing ? () : default_pair_kinds(m.model)
    kinds = collect(Symbol, defaults)
    known === nothing || append!(kinds, known.others)
    is_multifluid(m.model) || activity === m.model || append!(kinds, (:k, :l))
    hasproperty(m.model, :params) &&
        has_association(m.model.params) &&
        append!(kinds, ASSOCIATION_KINDS)
    opened = first.(open_others(m, activity))
    for kind in unique!(kinds)
        specs = try
            mixture_default_parameters(m; pairs = kind).parameters
        catch err
            err isa ArgumentError || rethrow()
            continue        # the equation does not use this kind
        end
        part =
            activity !== nothing && !(kind in (:k, :l)) ? :activity :
            is_multifluid(m.model) || m.model isa Clapeyron.CubicModel ? :mixing : :residual
        for (name, spec) in pairs(specs)
            origin = get(get(m.options, :pair_origins, (;)), name) do
                pair_origin(m.model, name, kind, first(spec), keys(specs))
            end
            fitted = kind in defaults || name in opened
            push!(entries, catalogue_entry(name, part, spec, fitted, origin))
        end
    end
    # the parameters of each component; an activity model and a multifluid model have none here but
    # those of the activity model itself (the `r` and `q` of UNIQUAC)
    is_multifluid(m.model) && return entries
    for i = 1:length(m.components), (name, part, spec) in all_entries(m.model, i)
        full = Symbol(name, '_', i)
        origin = own_origin(m, full, component_place(m.model, full))
        push!(entries, catalogue_entry(full, part, spec, false, origin))
    end
    return entries
end

# The origin of a pair parameter: `k` and `l` follow from the cross terms of Clapeyron, and a start
# that is not the value of the model is one of this package.
function pair_origin(model, name::Symbol, kind::Symbol, start::Float64, names)
    kind in (:k, :l) && return :clapeyron
    _, i, j = ThermophysicalDB.parse_pair_name(name, length(model))
    setting = pair_setting(model, name, kind, i, j, names)
    isequal(pair_value(model, setting), start) || return :package
    (isempty(setting.path) || setting.rule === :departure) && return :clapeyron
    return origin_of(getpath(model, setting.path))
end

ThermophysicalDB.plan_catalogue(m::ClapeyronModel) =
    ThermophysicalDB.parameter_catalogue(m).entries

# The submodels of the equation, by the keywords of the constructors of Clapeyron.
function ThermophysicalDB.plan_submodels(m::ClapeyronModel)
    found = Pair{Symbol,String}[]
    for (prefix, path) in correlation_parts(m.model)
        prefix === Symbol("") ||
            push!(found, prefix => string(nameof(typeof(getpath(m.model, path)))))
    end
    hasproperty(m.model, :cubicmodel) &&
        push!(found, :cubicmodel => string(nameof(typeof(m.model.cubicmodel))))
    for sub in (:alpha, :translation, :mixing, :idealmodel)
        path = part_path(m.model, sub)
        path === nothing ||
            push!(found, sub => string(nameof(typeof(getpath(m.model, path)))))
    end
    activity = activity_of(m.model)
    activity === nothing ||
        activity === m.model ||
        push!(found, :activity => string(nameof(typeof(activity))))
    return found
end
