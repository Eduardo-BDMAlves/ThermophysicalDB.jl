# ---- the catalogue of the parameters of a model (parameter_catalogue) -----------------------

# The parts of a model whose parameters of one component are named with a prefix.
const PART_PREFIXES = (alpha = :alpha, translation = :translation, ideal = :idealmodel)

# Where a parameter of a submodel is, as (submodel, name), or `nothing` when `name` is not one:
# the two names without a prefix (`acentricfactor`, `Vc`), or a name with the prefix of its part.
function own_parameter(model, name::Symbol)
    haskey(OWN_PARAMETERS, name) && return OWN_PARAMETERS[name]
    text = String(name)
    for (prefix, sub) in pairs(PART_PREFIXES)
        head = string(prefix, '_')
        startswith(text, head) || continue
        param = Symbol(chopprefix(text, head))
        return has_single(model, sub, param) ? (sub, param) : nothing
    end
    return nothing
end

function has_single(model, sub::Symbol, param::Symbol)
    hasproperty(model, sub) || return false
    part = getproperty(model, sub)
    hasproperty(part, :params) && hasproperty(part.params, param) || return false
    return is_single(getproperty(part.params, param))
end

is_single(p) = p isa Clapeyron.SingleParam && eltype(p.values) <: AbstractFloat

# The activity model that a model is, or that its mixing rule holds; `nothing` without one.
function activity_of(model)
    model isa Clapeyron.ActivityModel && return model
    hasproperty(model, :mixing) || return nothing
    mixing = model.mixing
    (hasproperty(mixing, :activity) && mixing.activity isa Clapeyron.ActivityModel) ||
        return nothing
    return mixing.activity
end

# A number that changes when the equation does: the Helmholtz energy at a dense state, or the
# excess Gibbs energy of an activity model.
const PROBE_PRESSURE = 1.0e5

function probe(model)
    n = length(model)
    # not an equimolar mixture, where the effects of two parameters could cancel
    z = [Float64(i) for i = 1:n] ./ (n * (n + 1) / 2)
    T = probe_temperature(model)
    model isa Clapeyron.ActivityModel &&
        return Float64(Clapeyron.excess_gibbs_free_energy(model, PROBE_PRESSURE, T, z))
    V = 3 * Clapeyron.lb_volume(model, T, z)
    return Float64(Clapeyron.eos(model, V, T, z))
end

function probe_temperature(model)
    hasproperty(model, :params) && hasproperty(model.params, :Tc) || return 300.0
    return 0.7 * minimum(model.params.Tc.values)
end

# Whether `change!(copy of model)` changes the equation.
function acts(change!::F, model) where {F}
    before = probe(model)
    changed = deepcopy(model)
    change!(changed)
    after = probe(changed)
    return !isapprox(before, after; rtol = 1.0e-10)
end

function own_acts(model, (sub, name)::Tuple{Symbol,Symbol})
    return acts(model) do m
        values = getproperty(getproperty(m, sub).params, name).values
        values[1] += iszero(values[1]) ? 1.0e-3 : 0.1 * abs(values[1])
        Clapeyron.recombine!(m)
    end
end

# The check is for the equations whose mixing rule decides it, the cubics; the cross terms of the
# others always enter the equation.
function pair_acts(model, setting::PairParameter)
    model isa Clapeyron.CubicModel && setting.alias in (:k, :l) || return true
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
    Dict(:a => 10.0, :b => 3000.0, :c => 0.25),
)
# tau = t0 + t1/T + t2 ln T + t3 T, and the non-randomness is a0 + a1 T
activity_parameters(::Clapeyron.aspenNRTLModel) = ActivityParameters(
    (:t0, :t1),
    (:t2, :t3, :a0, :a1),
    Dict(:a0 => 0.3),
    Dict(:t0 => 10.0, :t1 => 3000.0, :t2 => 2.0, :t3 => 0.02, :a0 => 0.25, :a1 => 1.0e-3),
)
activity_parameters(::Clapeyron.WilsonModel) =
    ActivityParameters((:g,), (), Dict(), Dict(:g => 2.0e4))
activity_parameters(::Clapeyron.UNIQUACModel) =
    ActivityParameters((:a,), (), Dict(), Dict(:a => 2000.0))
activity_parameters(::Clapeyron.MargulesModel) =
    ActivityParameters((:A,), (), Dict(), Dict(:A => 5.0))
# van Laar is 0/0 at A12 = A21 = 0 and has a pole between two values of opposite signs, so its
# bounds stay on the side of the start (see `activity_spec`)
activity_parameters(::Clapeyron.VanLaarModel) =
    ActivityParameters((:A,), (), Dict(:A => 1.0), Dict(:A => 5.0))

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

# The parameters of one component in the submodel of `prefix`, as `name => (initial, lower, upper)`,
# only those that change the equation (a translation computed from the critical constants writes over
# its own shift). A coefficient that is zero is left out: the correlation does not use it.
function own_entries(model, prefix::Symbol; spread::Real = 0.5)
    sub = PART_PREFIXES[prefix]
    entries = Pair{Symbol,NTuple{3,Float64}}[]
    (hasproperty(model, sub) && hasproperty(getproperty(model, sub), :params)) ||
        return entries
    params = getproperty(model, sub).params
    for name in propertynames(params)
        name in (:Mw, :acentricfactor, :Vc, :Tc, :Pc) && continue
        p = getproperty(params, name)
        is_single(p) && length(p.values) == 1 || continue
        x = Float64(p.values[1])
        (isfinite(x) && !iszero(x) && own_acts(model, (sub, name))) || continue
        push!(entries, Symbol(prefix, '_', name) => either_side(x, spread, 0.0))
    end
    return entries
end

function ThermophysicalDB.parameter_catalogue(m::ClapeyronModel)
    entries = is_mixture(m) ? mixture_catalogue(m) : pure_catalogue(m)
    return ThermophysicalDB.ParameterCatalogue(
        string(ThermophysicalDB.model_label(m), " of ", join(m.components, " + ")),
        entries,
    )
end

catalogue_entry(name, part, spec, default) =
    ThermophysicalDB.CatalogueEntry(name, part, spec..., default)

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
    if m.model isa Clapeyron.EoSModel && has_family(m.model)
        defaults = ThermophysicalDB.default_parameters(m)
        for (name, spec) in pairs(defaults.parameters)
            push!(known, name)
            push!(
                entries,
                catalogue_entry(name, part_of(name), spec, !(name in defaults.fixed)),
            )
        end
    end
    for prefix in keys(PART_PREFIXES), (name, spec) in own_entries(m.model, prefix)
        name in known || push!(entries, catalogue_entry(name, prefix, spec, false))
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
            push!(entries, catalogue_entry(name, part, spec, kind in defaults))
        end
    end
    return entries
end
