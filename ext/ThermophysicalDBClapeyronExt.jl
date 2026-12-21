# Models of Clapeyron.jl for the fits and the figures. Loaded when the user runs `using Clapeyron`.
#
# A `ClapeyronModel` is an `AbstractModel` that works in SI. The properties that it gives are in the
# registry of the family `:clapeyron` (see `register_property!`); every property of the registry is
# a primitive of the equation of state. The phase of a point comes from the data: the liquid
# and the gas ask for their own root of the volume, a fluid or a point without a phase takes the
# stable one, and a solid is not a state of these equations (the value is `NaN`).
module ThermophysicalDBClapeyronExt

using Clapeyron: Clapeyron
using LinearAlgebra: norm, svd
using ThermophysicalDB:
    ThermophysicalDB,
    ClapeyronModel,
    ClapeyronRecipe,
    DeviationSpec,
    FitData,
    FitGroup,
    FitProblem,
    FitResult,
    MultifluidDeparture,
    MultifluidPair,
    MultifluidSpec,
    PairParameter,
    ParameterSpace,
    SquaredLoss,
    StopRules,
    FitMonitor,
    forget!,
    free_initial,
    free_lower,
    free_upper,
    out_of_patience,
    parameter_values,
    point_loss,
    property_spec,
    register_derived!,
    register_property!,
    registered_properties,
    stagnated,
    use_restart!,
    watch_loss!,
    watch_validation!

const FAMILY = :clapeyron

include("clapeyron/helmholtz.jl")
include("clapeyron/helmholtz_fit.jl")
include("clapeyron/helmholtz_refine.jl")
include("clapeyron/helmholtz_saturation.jl")
include("clapeyron/mixtures.jl")
include("clapeyron/equilibrium.jl")
include("clapeyron/catalogue.jl")
include("clapeyron/tangent.jl")
include("clapeyron/plan.jl")
include("clapeyron/multifluid.jl")
include("clapeyron/coolprop_json.jl")
include("clapeyron/departure_fit.jl")
include("clapeyron/multifluid_fit.jl")

# ---- phase ------------------------------------------------------------------------------
"""
    clapeyron_phase(phase) -> Symbol or nothing

The phase of Clapeyron (`:liquid`, `:vapour`, `:stable`) for the phase that the data give; `nothing`
for a phase that these equations do not describe (crystals, glass, liquid crystals).
"""
function clapeyron_phase(phase::AbstractString)
    isempty(phase) && return :stable
    p = lowercase(phase)
    (occursin("crystal", p) || occursin("glass", p)) && return nothing
    occursin("+", p) && return :stable                       # "Liquid + Vapor (saturated)"
    (
        startswith(p, "liquid") ||
        startswith(p, "metastable liquid") ||
        startswith(p, "solution")
    ) && return :liquid
    (
        startswith(p, "vapor") ||
        startswith(p, "vapour") ||
        occursin("gas", p) ||
        startswith(p, "air")
    ) && return :vapour
    return :stable                                           # "Fluid (supercritical or subcritical phases)"
end

# ---- constructors -----------------------------------------------------------------------
function ThermophysicalDB.ClapeyronModel(
    constructor,
    components::AbstractVector{<:AbstractString};
    molar_mass = :pubchem,
    database = nothing,
    kwargs...,
)
    names = String.(components)
    model = constructor(names; kwargs...)
    set_molar_mass!(model, names, molar_mass, database)
    return wrap(model, constructor, names, NamedTuple(kwargs))
end

function ThermophysicalDB.ClapeyronModel(
    model::Clapeyron.EoSModel;
    molar_mass = :pubchem,
    database = nothing,
)
    names = String.(model.components)
    set_molar_mass!(model, names, molar_mass, database)
    return wrap(model, typeof(model).name.wrapper, names, (;))
end

# The critical point and the saturation pressure of the model, for the regions of the statistics of a fit.
function ThermophysicalDB.region_context(m::ClapeyronModel)
    try
        Tc, pc, _ = Clapeyron.crit_pure(m.model)
        saturation = function (T)
            try
                return Float64(first(Clapeyron.saturation_pressure(m.model, T)))
            catch
                return NaN
            end
        end
        (isfinite(Tc) && isfinite(pc)) || return nothing
        return (; Tc = Float64(Tc), pc = Float64(pc), saturation)
    catch
        return nothing
    end
end

# The molar mass of the components goes into the parameters of the equation (`Mw`, in g/mol), where
# Clapeyron reads it for the mass densities, and so every route to a mass quantity uses it.
function set_molar_mass!(model, names, source, database)
    source === :clapeyron && return model
    masses = if source === :pubchem
        [ThermophysicalDB.component_molar_mass(n; database) for n in names]
    elseif source isa Real
        fill(Float64(source), length(names))
    elseif source isa AbstractVector{<:Real} && length(source) == length(names)
        Float64.(source)
    else
        throw(
            ArgumentError(
                "molar_mass is :pubchem, :clapeyron, a number (kg/mol) or one number per component, got $(repr(source))",
            ),
        )
    end
    all(m -> isfinite(m) && m > 0, masses) ||
        throw(ArgumentError("the molar mass has to be positive (kg/mol), got $masses"))
    hasproperty(model, :params) && hasproperty(model.params, :Mw) || throw(
        ArgumentError(
            "the equation $(nameof(typeof(model))) has no molar mass parameter to set; use `molar_mass = :clapeyron`",
        ),
    )
    model.params.Mw.values .= 1000 .* masses
    return model
end

wrap(model, constructor, names, options) =
    ClapeyronModel(model, constructor, names, options)

# The name of the model in the legend of a figure that compares several: the equation.
ThermophysicalDB.model_label(m::ClapeyronModel) = string(nameof(typeof(m.model)))

# ---- evaluation -------------------------------------------------------------------------
ThermophysicalDB.model_args(m::ClapeyronModel, property::AbstractString) =
    is_mixture(m) ? mixture_args(m, property) : property_spec(FAMILY, property).args

ThermophysicalDB.supports_property(m::ClapeyronModel, property::AbstractString) =
    is_mixture(m) ? mixture_supports(property) :
    haskey(get(ThermophysicalDB.PROPERTY_REGISTRY, FAMILY, ()), property)

# A point that states its density is placed at the pressure of the equation there, p(V, T) explicit.
ThermophysicalDB.takes_states(::ClapeyronModel) = true

ThermophysicalDB.state_molar_mass(m::ClapeyronModel) =
    length(m.model) == 1 ? Float64(Clapeyron.molecular_weight(m.model)) : NaN

ThermophysicalDB.state_pressure(m::ClapeyronModel, density, temperature, composition = ()) =
    state_pressure(m.model, density, temperature, composition)

# The mole numbers of the components from the mole fractions of the conditions: all of them
# (`z1, z2, ...`, in the order of the model) or all but the last (`x1, x2, ...`).
function state_moles(model, composition::Tuple)
    n = length(model)
    n == 1 && return [1.0]
    length(composition) == n && return collect(composition)
    length(composition) == n - 1 || return nothing
    return [composition..., 1 - sum(composition)]
end

function state_pressure(model, density, temperature, composition::Tuple)
    z = state_moles(model, composition)
    z === nothing && return NaN
    return try
        Clapeyron.pressure(model, 1 / density, temperature, z)
    catch err
        numerical_failure(err) ? NaN : rethrow()
    end
end

function ThermophysicalDB.evaluate(
    m::ClapeyronModel,
    property::AbstractString,
    args...;
    phase::AbstractString = "",
)
    is_mixture(m) && return mixture_evaluate(m, property, args; phase)
    spec = property_spec(FAMILY, property)
    spec.phased || return spec.f(m.model, args...)
    ph = clapeyron_phase(phase)
    ph === nothing && return NaN
    return spec.f(m.model, args...; phase = ph)
end

function ThermophysicalDB.evaluate_near!(
    out::AbstractVector,
    m::ClapeyronModel,
    property::AbstractString,
    args::Tuple,
    guess::AbstractVector;
    phase::AbstractString = "",
    estimated::Union{Nothing,AbstractVector{Bool}} = nothing,
)
    estimated === nothing || fill!(estimated, false)
    is_mixture(m) || return ThermophysicalDB.evaluate!(out, m, property, args; phase)
    has_tangents(m) &&
        return tangent_evaluate!(out, m, property, args, guess; phase, estimated)
    mixture_evaluate!(out, m, property, args; phase, guess)
    estimated === nothing || estimate_missing!(out, estimated, m, property, args, guess)
    return out
end

function ThermophysicalDB.evaluate!(
    out::AbstractVector,
    m::ClapeyronModel,
    property::AbstractString,
    args::Tuple;
    phase::AbstractString = "",
)
    is_mixture(m) &&
        has_tangents(m) &&
        return tangent_evaluate!(out, m, property, args, nothing; phase)
    is_mixture(m) && return mixture_evaluate!(out, m, property, args; phase)
    spec = property_spec(FAMILY, property)
    n = length(out)
    all(c -> length(c) == n, args) || throw(
        DimensionMismatch(
            "the conditions have $(join(map(length, args), ", ")) values and the output has $n",
        ),
    )
    ph = spec.phased ? clapeyron_phase(phase) : :stable
    if ph === nothing
        fill!(out, NaN)
        return out
    end
    return evaluate_loop!(out, spec.f, m.model, spec.phased, ph, args)
end

# The loop is a function of its own so that it is compiled for the function of the property.
function evaluate_loop!(
    out,
    f::F,
    model,
    phased::Bool,
    phase::Symbol,
    args::Tuple,
) where {F}
    nan = convert(eltype(out), NaN)
    @inbounds for i in eachindex(out)
        point = map(c -> c[i], args)
        out[i] = try
            phased ? f(model, point...; phase) : f(model, point...)
        catch err
            numerical_failure(err) ? nan : rethrow()
        end
    end
    return out
end

# A search tries parameters at which a solver of Clapeyron does not converge (or, in 0.6.29, at which
# the retry of `saturation_pressure` of the SAFT-VR Mie calls `x0_sat_pure_crit(model)`, a method that
# does not exist). Those points have no value (`NaN`, which the loss counts as the `penalty`) and the
# search goes on. A `MethodError` of a function that is not Clapeyron's is a mistake of the call, and
# it stops the fit. The root finder of the fugacity method of a bubble or a dew point (Roots.jl)
# throws an `ArgumentError` when its interval does not bracket a root. A solver that runs in a task
# (the volume solver of a multifluid model) wraps its error in a `TaskFailedException`.
numerical_failure(err::TaskFailedException) = numerical_failure(err.task.exception)
numerical_failure(err) =
    err isa
    Union{DomainError,ErrorException,BoundsError,InexactError,OverflowError,DivideError} ||
    nameof(typeof(err)) === :SingularException ||
    (err isa ArgumentError && occursin("bracketing", err.msg)) ||
    (err isa MethodError && parentmodule(err.f) === Clapeyron)

# ---- the parameters of a fit ----------------------------------------------------------------
# The factor of a parameter is the number that Clapeyron multiplies it by to have it in SI: the
# diameter `sigma` of the SAFT equations is fitted in angstrom and stored in metre.
const DEFAULT_FACTORS = (; sigma = 1.0e-10)

# (initial, lower, upper) of a parameter given as a number or as a tuple.
function bounds_of(name, spec)
    if spec isa Real
        return Float64(spec), -Inf, Inf
    elseif spec isa Tuple && length(spec) == 3 && all(x -> x isa Real, spec)
        return Float64.(spec)
    end
    throw(
        ArgumentError(
            "the parameter $(repr(name)) is a number or a tuple (initial, lower, upper), got $(repr(spec))",
        ),
    )
end

# The parameters as `(names, specs, dicts)`: the names and the (initial, lower, upper) for the
# `ParameterSpace`, and the dictionaries of the estimation of Clapeyron.
function parameter_entries(parameters::NamedTuple, factors)
    entries = map(collect(pairs(parameters))) do (name, spec)
        x0, lo, hi = bounds_of(name, spec)
        factor = Float64(get(factors, name, get(DEFAULT_FACTORS, name, 1.0)))
        dict = Dict{Symbol,Any}(
            :param => name,
            :guess => x0,
            :lower => lo,
            :upper => hi,
            :factor => factor,
        )
        name, (x0, lo, hi), dict
    end
    return first.(entries), getindex.(entries, 2), last.(entries)
end

function parameter_entries(parameters::AbstractVector{<:AbstractDict}, factors)
    entries = map(parameters) do given
        dict = Dict{Symbol,Any}(Symbol(k) => v for (k, v) in given)
        haskey(dict, :param) || throw(
            ArgumentError("each parameter of Clapeyron needs a `:param` (its name)"),
        )
        haskey(dict, :guess) || throw(
            ArgumentError(
                "the parameter $(repr(dict[:param])) needs a `:guess` (the initial value)",
            ),
        )
        name = Symbol(get(dict, :name, dict[:param]))
        lo, hi = get(dict, :lower, -Inf), get(dict, :upper, Inf)
        haskey(dict, :factor) ||
            !haskey(DEFAULT_FACTORS, name) ||
            (dict[:factor] = DEFAULT_FACTORS[name])
        name, bounds_of(name, (dict[:guess], lo, hi)), dict
    end
    return first.(entries), getindex.(entries, 2), last.(entries)
end

parameter_entries(parameters, factors) = throw(
    ArgumentError(
        "the parameters are a `NamedTuple` (`(segment = (2.0, 1.0, 5.0), ...)`) or a vector of the dictionaries of Clapeyron's estimation, got $(typeof(parameters))",
    ),
)

# The parameters that sit in a submodel of the equation: where they are, as (submodel, name).
# Clapeyron's `EstimationModel` cannot set them (v0.6.29, `recursive_getparam` is not defined),
# so the recipe sets them itself. `acentricfactor` is the one of the alpha function of the
# cubics; `Vc` is the critical volume of the volume translation, from which Clapeyron computes
# the shift of the Peneloux translation.
const OWN_PARAMETERS = Dict{Symbol,Tuple{Symbol,Symbol}}(
    :acentricfactor => (:alpha, :acentricfactor),
    :Vc => (:translation, :Vc),
)

function ThermophysicalDB.FitProblem(
    data::FitData,
    model::ClapeyronModel,
    parameters;
    fixed = (),
    factors = (;),
    loss = SquaredLoss(),
    deviation = DeviationSpec(),
    penalty::Real = 1.0e3,
)
    is_mixture(model) &&
        return mixture_problem(data, model, parameters; fixed, loss, deviation, penalty)
    names, specs, dicts = parameter_entries(parameters, factors)
    places = [own_parameter(model.model, n) for n in names]
    is_own = places .!== nothing
    order = vcat(findall(!, is_own), findall(is_own))
    names, specs, dicts, places = names[order], specs[order], dicts[order], places[order]
    own = Pair{Symbol,Tuple{Symbol,Symbol}}[
        n => place for (n, place) in zip(names, places) if place !== nothing
    ]
    for (n, (sub, _)) in own
        hasproperty(model.model, sub) || throw(
            ArgumentError(
                "the parameter $(repr(n)) belongs to the $(sub) of the equation, which $(nameof(typeof(model.model))) does not have",
            ),
        )
    end
    space = ParameterSpace([n => s for (n, s) in zip(names, specs)]; fixed)
    estimation =
        count(!, is_own) == 0 ? nothing :
        Clapeyron.EstimationModel(model.model, dicts[1:count(!, is_own)])
    recipe = ClapeyronRecipe(model, estimation, Tuple(names), own)
    return FitProblem(data, recipe, space; loss, deviation, penalty)
end

# ---- the parameters of each family --------------------------------------------------------
# (initial, lower, upper) around a value, `spread` being the relative width of the bounds.
around(x, spread; lower = nothing, upper = nothing) = (
    Float64(x),
    lower === nothing ? Float64(x) * (1 - spread) : Float64(lower),
    upper === nothing ? Float64(x) * (1 + spread) : Float64(upper),
)

has_association(params) =
    hasproperty(params, :epsilon_assoc) &&
    !isempty(Clapeyron.raw_values(params.epsilon_assoc))

has_family(model) =
    hasproperty(model, :params) &&
    (:segment in propertynames(model.params) || :Tc in propertynames(model.params))

function family_of(model)
    names = propertynames(model.params)
    :segment in names && return :saft
    (:c1 in names && :epsilon_assoc in names) && return :cpa
    (:Tc in names && :Pc in names) && return :cubic
    throw(
        ArgumentError(
            "no default parameters for $(nameof(typeof(model))); give the parameters of `FitProblem` yourself",
        ),
    )
end

function ThermophysicalDB.default_parameters(
    m::ClapeyronModel;
    critical = nothing,
    free_critical::Bool = false,
    spread::Real = 0.5,
    free = (),
    pairs = nothing,
)
    is_mixture(m) && return mixture_default_parameters(m; pairs)
    spread > 0 || throw(ArgumentError("spread must be positive"))
    model = m.model
    params = model.params
    parameters = Pair{Symbol,Any}[]
    fixed = Symbol[]
    family = family_of(model)
    free = Symbol.(free isa Symbol ? (free,) : free)
    if family === :saft
        push!(parameters, :segment => around(params.segment[1], spread))
        push!(parameters, :sigma => around(params.sigma[1] / 1.0e-10, spread / 2))
        push!(parameters, :epsilon => around(params.epsilon[1], spread))
        if hasproperty(params, :lambda_r)
            push!(
                parameters,
                :lambda_r => around(
                    params.lambda_r[1],
                    spread;
                    lower = 6.5,
                    upper = 4params.lambda_r[1],
                ),
            )
            push!(parameters, :lambda_a => around(params.lambda_a[1], spread))
            push!(fixed, :lambda_a)
        end
    elseif family === :cpa
        push!(parameters, :a => around(params.a[1], spread))
        push!(parameters, :b => around(params.b[1], spread))
        push!(parameters, :c1 => around(params.c1[1], spread))
        tc =
            critical !== nothing && critical.temperature !== nothing ?
            critical.temperature.value : params.Tc[1]
        push!(parameters, :Tc => around(tc, 0.1))
        free_critical || :Tc in free || push!(fixed, :Tc)
    else
        tc =
            critical !== nothing && critical.temperature !== nothing ?
            critical.temperature.value : params.Tc[1]
        pc =
            critical !== nothing && critical.pressure !== nothing ?
            critical.pressure.value : params.Pc[1]
        push!(parameters, :Tc => around(tc, 0.1))
        push!(parameters, :Pc => around(pc, 0.3))
        for n in (:Tc, :Pc)
            free_critical || n in free || push!(fixed, n)
        end
        if hasproperty(model, :alpha) &&
           hasproperty(model.alpha, :params) &&
           hasproperty(model.alpha.params, :acentricfactor) &&
           own_acts(model, OWN_PARAMETERS[:acentricfactor])
            ω = model.alpha.params.acentricfactor[1]
            push!(parameters, :acentricfactor => (Float64(ω), -0.5, 1.5))
        end
        if hasproperty(model, :translation) &&
           hasproperty(model.translation, :params) &&
           hasproperty(model.translation.params, :Vc) &&
           own_acts(model, OWN_PARAMETERS[:Vc])
            push!(parameters, :Vc => around(model.translation.params.Vc[1], spread))
        end
        # the parameters of an alpha function with its own (Twu, Mathias-Copeman, ...), and the
        # shift of a translation that is not computed from others
        append!(parameters, own_entries(model, :alpha; spread))
        append!(parameters, own_entries(model, :translation; spread))
    end
    if has_association(params)
        push!(parameters, :epsilon_assoc => around(params.epsilon_assoc.values[1], spread))
        # The association volume is dimensionless in PC-SAFT and CPA (between 0 and 1) and in
        # m3 in SAFT-VR Mie, whose values are tiny: the absolute bounds are for the first.
        κ = params.bondvol.values[1]
        push!(
            parameters,
            :bondvol =>
                1.0e-4 < κ < 0.5 ? around(κ, spread; lower = 1.0e-4, upper = 0.5) :
                around(κ, spread),
        )
    end
    return (; parameters = NamedTuple(parameters), fixed = Tuple(fixed))
end

# A model can carry dual numbers when all the parameters of Clapeyron have the type that
# `promote_model` asks for; the CPA keeps `Float64` in the fields of its parameters, and the
# parameters of the submodels are set by the recipe on `Float64` fields.
function carries_duals(model)
    # Clapeyron 0.6.30 cannot promote every part of a model (the ancillaries of a multifluid)
    promoted = try
        Clapeyron.promote_model(Float32, model)
    catch err
        err isa MethodError || rethrow()
        return false
    end
    params = hasproperty(promoted, :params) ? promoted.params : nothing
    params === nothing && return true
    for name in propertynames(params)
        p = getproperty(params, name)
        T = if p isa Clapeyron.SingleParam || p isa Clapeyron.PairParam
            eltype(p.values)
        elseif p isa Clapeyron.AssocParam
            eltype(Clapeyron.raw_values(p))
        else
            continue
        end
        T === Float32 || return false
    end
    return true
end

# The bubble and dew points of Clapeyron take the derivative in the parameters by the implicit
# function theorem (0.6.30): solved with numbers, then one linear system for the dual part, so the
# gradient of a fit of pairs of PC-SAFT costs 1.6 evaluations of the loss. A model whose
# parameters have a fixed `Float64` type (the cubics, CPA) has the same derivatives in a fit of pairs
# from the models a small step away in each parameter (`tangent_model`), and goes by finite
# differences otherwise.
ThermophysicalDB.differentiation_hint(r::ClapeyronRecipe) =
    isempty(r.own) && (!isempty(r.pairs) || carries_duals(r.template.model)) ? :forward :
    :finite

# The model of the parameters `p` (a `NamedTuple` of every parameter, in the order of the
# recipe): a copy of the template with the element type of the parameters, so that the dual
# numbers of the automatic differentiation go through the equation.
function (r::ClapeyronRecipe)(p::NamedTuple)
    keys(p) == r.names ||
        throw(ArgumentError("the parameters are $(keys(p)), the recipe is for $(r.names)"))
    θ = collect(values(p))
    isempty(r.pairs) || return mixture_model(r, θ)
    template = r.template
    nown = length(r.own)
    nclapeyron = length(θ) - nown
    if isempty(r.own)
        promoted = Clapeyron.promote_model(eltype(θ), template.model)
        model = promoted === template.model ? deepcopy(promoted) : promoted
        r.estimation === nothing || Clapeyron._set_eos_parameters!(model, r.estimation, θ)
    else
        model = deepcopy(template.model)
        r.estimation === nothing ||
            Clapeyron._set_eos_parameters!(model, r.estimation, θ[1:nclapeyron])
        for (k, (_, (sub, name))) in enumerate(r.own)
            getproperty(getproperty(model, sub).params, name).values[1] = θ[nclapeyron+k]
        end
        Clapeyron.recombine!(model)
    end
    return ClapeyronModel(
        model,
        template.constructor,
        template.components,
        template.options,
    )
end

# ---- the backend of Clapeyron's estimation --------------------------------------------------
# The points of a group as the `EstimationData` of Clapeyron: the method gives the value of the
# property (in SI, with the phase of the group), the loss is that of the problem, and the weight of
# a point makes the sum the one of `objective`.
function estimation_method(spec, phase)
    phase === nothing && return (model, c...) -> (NaN,)
    spec.phased && return (model, c...) -> (spec.f(model, c...; phase),)
    return (model, c...) -> (spec.f(model, c...),)
end

# The method of a group with points that state their density: the last input is that density
# (`NaN` for a point with its pressure), and the pressure `ip` of such a point is that of the
# equation at the state, so it follows the parameters.
function estimation_method(spec, phase, args::Tuple)
    base = estimation_method(spec, phase)
    ip = findfirst(==(:pressure), args)
    it = findfirst(==(:temperature), args)
    xs = Tuple(j for (j, a) in enumerate(args) if a in (:x1, :x2, :x3))
    return function (model, c...)
        conds = Base.front(c)
        ρ = last(c)
        isfinite(ρ) || return base(model, conds...)
        p = state_pressure(model, ρ, conds[it], map(j -> conds[j], xs))
        return base(model, ntuple(j -> j == ip ? p : conds[j], length(conds))...)
    end
end

function group_estimation_data(g::FitGroup, range, loss, mean::Bool, balance::Real)
    spec = property_spec(FAMILY, g.property)
    phase = spec.phased ? clapeyron_phase(g.phase) : :stable
    columns = map(c -> collect(view(c, range)), g.conditions)
    states = ThermophysicalDB.has_states(g, range)
    inputs = NamedTuple{g.args}(columns)
    states && (inputs = merge(inputs, (; state_density = g.density[range])))
    table = merge(inputs, (; out_value = g.y[range]))
    n = length(range)
    weight = balance * g.scale * (mean ? 1 / n : 1.0)
    return Clapeyron.EstimationData(
        table,
        states ? estimation_method(spec, phase, g.args) : estimation_method(spec, phase),
        loss;
        data_weights = isempty(g.weights) ? fill(weight, n) : weight .* g.weights[range],
        normalize = false,
    )
end

function clapeyron_estimation(problem::FitProblem, recipe::ClapeyronRecipe, subset::Symbol)
    loss = point_loss(problem)
    datas = Clapeyron.EstimationData[]
    for (i, g) in enumerate(problem.data.groups)
        range = ThermophysicalDB.subset_range(g, subset)
        balance = isempty(problem.balance) ? 1.0 : problem.balance[i]
        isempty(range) ||
            push!(datas, group_estimation_data(g, range, loss, problem.data.mean, balance))
    end
    isempty(datas) && throw(
        ArgumentError("there are no points in the subset $(repr(subset)) of the data"),
    )
    return Clapeyron.EstimationProblem(recipe.estimation, datas; concrete = false)
end

function ThermophysicalDB.fit_backend(
    ::Val{:clapeyron},
    problem::FitProblem;
    solver = nothing,
    subset::Symbol = :train,
    bounds::Bool = true,
    initial = nothing,
)
    recipe = problem.build
    recipe isa ClapeyronRecipe || throw(
        ArgumentError(
            "the backend :clapeyron fits a problem of a `ClapeyronModel`: `FitProblem(data, ClapeyronModel(...), parameters)`",
        ),
    )
    isempty(recipe.own) || throw(
        ArgumentError(
            "the backend :clapeyron cannot fit $(join(repr.(first.(recipe.own)), ", ")), which sit in a submodel of the equation (an upstream limitation of `EstimationModel`); use the backend :optimization",
        ),
    )
    isempty(recipe.pairs) || throw(
        ArgumentError(
            "the backend :clapeyron does not fit the parameters of pairs of components; use the backend :optimization",
        ),
    )
    solver === nothing && throw(
        ArgumentError(
            "give the solver: `solver = (f, x0, lower, upper) -> parameters`, a function that minimizes `f` from `x0` inside the bounds",
        ),
    )
    space = problem.space
    θ0 = initial === nothing ? free_initial(space) : Vector{Float64}(initial)
    length(θ0) == length(free_initial(space)) || throw(
        DimensionMismatch(
            "`initial` has $(length(θ0)) values and there are $(length(free_initial(space))) free parameters",
        ),
    )
    objective_of_all = Clapeyron.EstimationUtils.objective_function(
        clapeyron_estimation(problem, recipe, subset),
    )
    f(θ) = objective_of_all(collect(values(parameter_values(space, θ))))
    lower = bounds ? free_lower(space) : fill(-Inf, length(θ0))
    upper = bounds ? free_upper(space) : fill(Inf, length(θ0))
    θ = solver(f, θ0, lower, upper)
    θ isa AbstractVector{<:Real} || throw(
        ArgumentError(
            "the solver returns the vector of the parameters, got a $(typeof(θ))",
        ),
    )
    return FitResult(problem, θ, :Success, nothing)
end

# ---- the primitives -----------------------------------------------------------------------
saturation_pressure(model, T) = first(Clapeyron.saturation_pressure(model, T))
saturation_temperature(model, p) = first(Clapeyron.saturation_temperature(model, p))
entropy_vap(model, T) = Clapeyron.enthalpy_vap(model, T) / T
molar_mass(model) = Clapeyron.molecular_weight(model)
critical_temperature(model) = first(Clapeyron.crit_pure(model))
critical_pressure(model) = Clapeyron.crit_pure(model)[2]
critical_volume(model) = Clapeyron.crit_pure(model)[3]
normal_boiling_temperature(model) = saturation_temperature(model, 101325.0)

# The signatures of Clapeyron are `f(model, p, T; phase)`, the order of the default arguments.
function __init__()
    primitives = (
        ("Molar volume", Clapeyron.volume, "m3/mol"),
        ("Mass density", Clapeyron.mass_density, "kg/m3"),
        ("Amount density", Clapeyron.molar_density, "mol/m3"),
        ("Compressibility factor", Clapeyron.compressibility_factor, "1"),
        ("Isothermal compressibility", Clapeyron.isothermal_compressibility, "1/Pa"),
        ("Isobaric coefficient of expansion", Clapeyron.isobaric_expansivity, "1/K"),
        ("Speed of sound", Clapeyron.speed_of_sound, "m/s"),
        (
            "Molar heat capacity at constant pressure",
            Clapeyron.isobaric_heat_capacity,
            "J/(mol K)",
        ),
        (
            "Molar heat capacity at constant volume",
            Clapeyron.isochoric_heat_capacity,
            "J/(mol K)",
        ),
        ("Joule-Thomson coefficient", Clapeyron.joule_thomson_coefficient, "K/Pa"),
        ("Molar enthalpy", Clapeyron.enthalpy, "J/mol"),
        ("Molar entropy", Clapeyron.entropy, "J/(mol K)"),
        ("Molar Gibbs energy", Clapeyron.gibbs_free_energy, "J/mol"),
        ("Molar Helmholtz energy", Clapeyron.helmholtz_free_energy, "J/mol"),
        ("Molar internal energy", Clapeyron.internal_energy, "J/mol"),
    )
    for (name, f, unit) in primitives
        register_property!(FAMILY, name, f; unit)
    end
    # Properties of the saturation line: no phase.
    register_property!(
        FAMILY,
        "Vapor or sublimation pressure",
        saturation_pressure;
        args = (:temperature,),
        unit = "Pa",
    )
    register_property!(
        FAMILY,
        "Boiling temperature at pressure P",
        saturation_temperature;
        args = (:pressure,),
        unit = "K",
    )
    register_property!(
        FAMILY,
        "Molar enthalpy of vaporization or sublimation",
        Clapeyron.enthalpy_vap;
        args = (:temperature,),
        unit = "J/mol",
    )
    register_property!(
        FAMILY,
        "Molar entropy of vaporization or sublimation",
        entropy_vap;
        args = (:temperature,),
        unit = "J/(mol K)",
    )
    # Properties without conditions (a number of the substance).
    for (name, f, unit) in (
        ("Molar mass", molar_mass, "kg/mol"),
        ("Critical temperature", critical_temperature, "K"),
        ("Critical pressure", critical_pressure, "Pa"),
        ("Critical molar volume", critical_volume, "m3/mol"),
        ("Normal boiling temperature", normal_boiling_temperature, "K"),
    )
        register_property!(FAMILY, name, f; args = (), phased = false, unit)
    end
    register_derived_properties!()
    register_mixture_properties!()
    register_composition_properties!()
    return nothing
end

# The properties that the core composes once, from the primitives above (M3 of the design).
function register_derived_properties!()
    cp = "Molar heat capacity at constant pressure"
    cv = "Molar heat capacity at constant volume"
    register_derived!(FAMILY, "Specific volume", ("Mass density",), inv; unit = "m3/kg")
    register_derived!(
        FAMILY,
        "Specific heat capacity at constant pressure",
        (cp, "Molar mass"),
        /;
        unit = "J/(kg K)",
    )
    register_derived!(
        FAMILY,
        "Specific heat capacity at constant volume",
        (cv, "Molar mass"),
        /;
        unit = "J/(kg K)",
    )
    register_derived!(
        FAMILY,
        "Heat capacity at constant pressure per volume",
        (cp, "Amount density"),
        *;
        unit = "J/(m3 K)",
    )
    register_derived!(
        FAMILY,
        "Heat capacity at constant volume per volume",
        (cv, "Amount density"),
        *;
        unit = "J/(m3 K)",
    )
    register_derived!(FAMILY, "Heat capacity ratio cp/cv", (cp, cv), /; unit = "1")
    register_derived!(
        FAMILY,
        "Adiabatic compressibility",
        ("Mass density", "Speed of sound"),
        (rho, w) -> 1 / (rho * w^2);
        unit = "1/Pa",
    )
    register_derived!(
        FAMILY,
        "Thermal pressure coefficient",
        ("Isobaric coefficient of expansion", "Isothermal compressibility"),
        /;
        unit = "Pa/K",
    )
    # Critical properties: no conditions.
    register_derived!(
        FAMILY,
        "Critical density",
        ("Molar mass", "Critical molar volume"),
        /;
        args = (),
        unit = "kg/m3",
    )
    register_derived!(
        FAMILY,
        "Critical specific volume",
        ("Critical molar volume", "Molar mass"),
        /;
        args = (),
        unit = "m3/kg",
    )
    register_derived!(
        FAMILY,
        "Critical compressibility factor",
        ("Critical pressure", "Critical molar volume", "Critical temperature"),
        (p, V, T) -> p * V / (Clapeyron.R̄ * T);
        args = (),
        unit = "1",
    )
    return nothing
end

end # module
