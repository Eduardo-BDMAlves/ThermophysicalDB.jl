# Models of Clapeyron.jl for the fits and the figures. Loaded when the user runs `using Clapeyron`.
#
# A `ClapeyronModel` is an `AbstractModel` that works in SI. The properties that it gives are in the
# registry of the family `:clapeyron` (see `register_property!`); every property of the registry is
# a primitive of the equation of state. The phase of a point comes from the data: the liquid
# and the gas ask for their own root of the volume, a fluid or a point without a phase takes the
# stable one, and a solid is not a state of these equations (the value is `NaN`).
module ThermophysicalDBClapeyronExt

using Clapeyron: Clapeyron
using LinearAlgebra: ColumnNorm, norm, qr, svd
using ThermophysicalDB:
    ThermophysicalDB,
    ClapeyronModel,
    ClapeyronRecipe,
    OwnParameter,
    PropertyDeviations,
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
    HuberLoss,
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
const ForwardDiff = ThermophysicalDB.ForwardDiff

include("clapeyron/helmholtz.jl")
include("clapeyron/helmholtz_fit.jl")
include("clapeyron/helmholtz_refine.jl")
include("clapeyron/helmholtz_saturation.jl")
include("clapeyron/starts.jl")
include("clapeyron/mixtures.jl")
include("clapeyron/multifluid_duals.jl")
include("clapeyron/twins.jl")
include("clapeyron/twin_methods.jl")
include("clapeyron/twin_rules.jl")
include("clapeyron/tie_lines.jl")
include("clapeyron/three_phases.jl")
include("clapeyron/equilibrium.jl")
include("clapeyron/ideal.jl")
include("clapeyron/groups.jl")
include("clapeyron/activity.jl")
include("clapeyron/condensed.jl")
include("clapeyron/binodal.jl")
include("clapeyron/henry.jl")
include("clapeyron/correlations.jl")
include("clapeyron/catalogue.jl")
include("clapeyron/virial.jl")
include("clapeyron/fittable.jl")
include("clapeyron/plan.jl")
include("clapeyron/electrolytes.jl")
include("clapeyron/multifluid.jl")
include("clapeyron/coolprop_json.jl")
include("clapeyron/helmholtz_template.jl")
include("clapeyron/departure_fit.jl")
include("clapeyron/multifluid_fit.jl")
include("clapeyron/equation_plans.jl")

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

# Whether the points are of the ideal gas, which is a part of the equation and not one of its phases.
is_ideal_gas(phase::AbstractString) = lowercase(phase) == "ideal gas"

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
    is_correlation(model) &&
        return wrap_correlation(model, constructor, names, molar_mass, database)
    set_molar_mass!(model, names, molar_mass, database)
    return wrap(model, constructor, names, NamedTuple(kwargs))
end

function ThermophysicalDB.ClapeyronModel(
    model::Clapeyron.EoSModel;
    molar_mass = :pubchem,
    database = nothing,
)
    names = String.(Clapeyron.component_list(model))
    is_correlation(model) && return wrap_correlation(
        model,
        typeof(model).name.wrapper,
        names,
        molar_mass,
        database,
    )
    if has_mixture_solid(model)
        # the solid of a mixture goes to the options, and the model is the fluid
        fluid, solid = split_solid(model)
        set_molar_mass!(fluid, names, molar_mass, database)
        return wrap(fluid, typeof(fluid).name.wrapper, names, (; solid))
    end
    set_molar_mass!(model, names, molar_mass, database)
    return wrap(model, typeof(model).name.wrapper, names, (;))
end

# The critical point and the saturation pressure of the model, for the regions of the statistics of a fit.
# A cubic, or an equation with a cubic part, has its critical temperature as a parameter, and so has a Helmholtz
# equation of a pure fluid.
function ThermophysicalDB.model_critical_temperature(m::ClapeyronModel)
    is_mixture(m) && return NaN
    model = m.model
    model isa Clapeyron.SingleFluid && return Float64(model.properties.Tc)
    hasproperty(model, :params) && hasproperty(model.params, :Tc) || return NaN
    return Float64(first(model.params.Tc.values))
end

function ThermophysicalDB.region_context(m::ClapeyronModel)
    # an equation with no liquid takes the critical point of its parameters
    if m.model isa Clapeyron.SecondVirialModel
        params = m.model.params
        length(params.Tc.values) == 1 || return nothing
        return (; Tc = params.Tc.values[1], pc = params.Pc.values[1], saturation = _ -> NaN)
    end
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
    is_mixture(m) ? mixture_args(m, property) :
    property_spec(is_correlation(m) ? CORRELATION : FAMILY, property).args

ThermophysicalDB.supports_property(m::ClapeyronModel, property::AbstractString) =
    is_virial(m) ? virial_supports(is_mixture(m) ? MIXTURE : FAMILY, property) :
    is_mixture(m) ? mixture_supports(m, property) :
    is_correlation(m) ? correlation_supports(m, property) :
    haskey(get(ThermophysicalDB.PROPERTY_REGISTRY, FAMILY, ()), property)

# A point that states its density is placed at the pressure of the equation there, p(V, T) explicit.
ThermophysicalDB.takes_states(m::ClapeyronModel) = !is_correlation(m)

# An analytic equation with an association or a chain term does not meet the critical point and the
# liquid at once; in a cubic the critical constants are parameters, fixed by default.
ThermophysicalDB.fits_critical_point(m::ClapeyronModel) =
    !(m.model isa Union{Clapeyron.SAFTModel,Clapeyron.CPAModel})

ThermophysicalDB.state_molar_mass(m::ClapeyronModel) =
    is_correlation(m) ? get(m.options, :correlation_mass, NaN) :
    length(m.model) == 1 ? Float64(Clapeyron.molecular_weight(m.model)) : NaN

ThermophysicalDB.state_pressure(m::ClapeyronModel, density, temperature, composition = ()) =
    state_pressure(calculated(m), density, temperature, composition)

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
    is_correlation(m) && return correlation_evaluate(m, property, args; phase)
    spec = property_spec(FAMILY, property)
    spec.phased || return spec.f(calculated(m), args...)
    ph = phase_of(m, phase)
    ph === nothing && return NaN
    is_ideal_gas(phase) && return spec.f(ideal_part(m.model), args...; phase = ph)
    return spec.f(calculated(m), args...; phase = ph)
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
    is_mixture(m) || return pure_evaluate_near!(out, m, property, args, guess; phase)
    mixture_evaluate!(out, m, property, args; phase, guess)
    estimated === nothing || estimate_missing!(out, estimated, m, property, args, guess)
    return out
end

# The densities of a pure fluid from the root next to each value of `guess` (`NaN`: the root of the phase, or the
# stable one). The other properties do not use the measured values.
function pure_evaluate_near!(out, m, property, args, guess; phase)
    default() = ThermophysicalDB.evaluate!(out, m, property, args; phase)
    (is_correlation(m) || is_ideal_gas(phase)) && return default()
    f = property_spec(FAMILY, property).f
    ph = phase_of(m, phase)
    model = calculated(m)
    (is_density(f) && ph !== nothing && length(args) == 2 && in_volume(model)) ||
        return default()
    all(isnan, guess) && return default()
    length(guess) == length(out) && all(c -> length(c) == length(out), args) || throw(
        DimensionMismatch(
            "the conditions have $(join(map(length, args), ", ")) values, the guesses $(length(guess)) and the output $(length(out))",
        ),
    )
    shared = shared_loop!(out, f, m, ph, args, Val(1); guess)
    shared === nothing || return shared
    return near_density_loop!(out, f, model, ph, args, guess)
end

function near_density_loop!(out, f::F, model, phase::Symbol, args, guess) where {F}
    nan = convert(eltype(out), NaN)
    z = Clapeyron.SA[1.0]
    @inbounds for i in eachindex(out)
        p, T, value = args[1][i], args[2][i], Float64(guess[i])
        out[i] = try
            isnan(value) ? f(model, p, T; phase) :
            near_volume(f, model, p, T, z, measured_volume(f, model, z, value), phase)
        catch err
            numerical_failure(err) ? nan : rethrow()
        end
    end
    return out
end

function ThermophysicalDB.evaluate!(
    out::AbstractVector,
    m::ClapeyronModel,
    property::AbstractString,
    args::Tuple;
    phase::AbstractString = "",
)
    is_mixture(m) && return mixture_evaluate!(out, m, property, args; phase)
    is_correlation(m) && return correlation_evaluate!(out, m, property, args; phase)
    spec = property_spec(FAMILY, property)
    n = length(out)
    all(c -> length(c) == n, args) || throw(
        DimensionMismatch(
            "the conditions have $(join(map(length, args), ", ")) values and the output has $n",
        ),
    )
    ph = spec.phased ? phase_of(m, phase) : :stable
    if ph === nothing
        fill!(out, NaN)
        return out
    end
    spec.phased &&
        is_ideal_gas(phase) &&
        return evaluate_loop!(out, spec.f, ideal_part(m.model), true, ph, args)
    # a number of the substance is the same at every point
    isempty(args) &&
        n > 1 &&
        return fill!(
            out,
            only(
                evaluate_loop!(
                    similar(out, 1),
                    spec.f,
                    calculated(m),
                    spec.phased,
                    ph,
                    args,
                ),
            ),
        )
    shared = shared_loop!(out, spec.f, m, ph, args, Val(1))
    shared === nothing || return shared
    return evaluate_loop!(out, spec.f, calculated(m), spec.phased, ph, args)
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
# Clapeyron 0.6.31 and 0.6.32 return `oftype(TT, NaN)` with `TT` a type in
# `critical_vsat_extrapolation` (the start of a saturation pressure near the critical point, where
# the extrapolation has no value): `convert(DataType, NaN)` throws, where Clapeyron means no value.
numerical_failure(err::TaskFailedException) = numerical_failure(err.task.exception)
numerical_failure(err) =
    err isa
    Union{DomainError,ErrorException,BoundsError,InexactError,OverflowError,DivideError} ||
    nameof(typeof(err)) === :SingularException ||
    (err isa ArgumentError && occursin("bracketing", err.msg)) ||
    (err isa MethodError && parentmodule(err.f) === Clapeyron) ||
    type_of_nan(err)

type_of_nan(err) =
    err isa MethodError &&
    err.f === convert &&
    length(err.args) == 2 &&
    err.args[1] isa Type &&
    err.args[1] <: Type &&
    err.args[2] isa AbstractFloat &&
    isnan(err.args[2])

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
# the shift of the Peneloux translation. In the CPA these submodels are those of its cubic part.
const OWN_PARAMETERS = (acentricfactor = :alpha, Vc = :translation)

function ThermophysicalDB.FitProblem(
    data::FitData,
    model::ClapeyronModel,
    parameters;
    fixed = (),
    factors = (;),
    loss = HuberLoss(),
    deviation = PropertyDeviations(),
    penalty::Real = 1.0e3,
)
    is_correlation(model) &&
        return correlation_problem(data, model, parameters; fixed, loss, deviation, penalty)
    model = with_calculated_ab(model)
    is_mixture(model) &&
        return mixture_problem(data, model, parameters; fixed, loss, deviation, penalty)
    hasproperty(model.model, :idealmodel) &&
        model.model.idealmodel isa Clapeyron.CPLNGEstIdeal &&
        throw(
            ArgumentError(
                "Clapeyron $(pkgversion(Clapeyron)) cannot change the parameters of an equation with CPLNGEstIdeal; take `idealmodel = ReidIdeal`",
            ),
        )
    names, specs, dicts = parameter_entries(parameters, factors)
    places = [own_parameter(model.model, n) for n in names]
    is_own = places .!== nothing
    order = vcat(findall(!, is_own), findall(is_own))
    names, specs, dicts, places = names[order], specs[order], dicts[order], places[order]
    own = Pair{Symbol,OwnParameter}[
        n => place for (n, place) in zip(names, places) if place !== nothing
    ]
    space = ParameterSpace([n => s for (n, s) in zip(names, specs)]; fixed)
    estimation =
        count(!, is_own) == 0 ? nothing :
        Clapeyron.EstimationModel(
            model.model,
            dicts[1:count(!, is_own)];
            # Clapeyron sets every parameter of the name in the model and its submodels, and Reid has
            # an `a` and a `b` like the CPA; those of the ideal gas are `ideal_a`, ...
            ignorefield = [:idealmodel],
        )
    recipe = ClapeyronRecipe(model, estimation, Tuple(names), own)
    return FitProblem(data, recipe, space; loss, deviation, penalty)
end

ThermophysicalDB.plan_problem(
    data::FitData,
    model::ClapeyronModel,
    specs::NamedTuple;
    options...,
) = FitProblem(data, model, specs; options...)

# ---- the parameters of each family --------------------------------------------------------
# The default width of the bounds: from a quarter of the value to four times it. A narrower one stopped fits at a bound
# often, with the parameters of the library as the center.
const SPREAD = 3.0
# those of the critical temperature and pressure, which are measured, and of the diameter of a segment, whose cube is
# the volume that `SPREAD` is for
const TC_SPREAD = 0.2
const PC_SPREAD = 0.6
diameter_spread(spread) = cbrt(1 + spread) - 1

# (initial, lower, upper) around a value that keeps its sign: between the value divided and multiplied by
# `1 + spread`.
function around(x, spread; lower = nothing, upper = nothing)
    near, far = minmax(Float64(x) / (1 + spread), Float64(x) * (1 + spread))
    return (
        Float64(x),
        lower === nothing ? near : Float64(lower),
        upper === nothing ? far : Float64(upper),
    )
end

# The names of the number, the size and the energy of the segments: the equations call them `sigma` and
# `epsilon`, except LJSAFT (`b`, `T_tilde`) and that of Sanchez and Lacombe (`vol`, `epsilon`). `b` and
# `vol` are volumes in m3/mol.
const SEGMENT_PARAMETERS = (:segment, :sigma, :vol, :b, :epsilon, :T_tilde)

# The parameters of a component that are sizes and energies, which keep their sign.
const SIZE_PARAMETERS =
    (SEGMENT_PARAMETERS..., :a, :c1, :Vc, :lambda_a, :epsilon_assoc, :theta_c)

has_association(params) =
    hasproperty(params, :epsilon_assoc) &&
    !isempty(Clapeyron.raw_values(params.epsilon_assoc))

has_family(model) =
    hasproperty(model, :params) &&
    (:segment in propertynames(model.params) || :Tc in propertynames(model.params))

function family_of(model)
    # a composite model has its parameters in its parts
    names = hasproperty(model, :params) ? propertynames(model.params) : ()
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
    spread::Real = SPREAD,
    free = (),
    pairs = nothing,
)
    is_correlation(m) && return correlation_defaults(m)
    check_fittable(m)
    is_mixture(m) && return mixture_default_parameters(m; pairs)
    spread > 0 || throw(ArgumentError("spread must be positive"))
    m.model isa Clapeyron.SecondVirialModel && return virial_defaults(m; spread)
    model = m.model
    params = model.params
    parameters = Pair{Symbol,Any}[]
    fixed = Symbol[]
    family = family_of(model)
    free = Symbol.(free isa Symbol ? (free,) : free)
    if family === :saft
        for name in SEGMENT_PARAMETERS
            own = place_in(model, Symbol[], name, 1)
            own === nothing && continue
            # (`segment` is in the parameters of the equations for water only, which do not use it)
            name === :segment && !own_acts(model, own) && continue
            push!(
                parameters,
                name => around(
                    own_value(model, own),
                    name === :sigma ? diameter_spread(spread) : spread,
                ),
            )
        end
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
        # (an alpha function other than that of the CPA does not use `c1`)
        own_acts(model, OwnParameter(Symbol[], :c1, 1, 1.0)) &&
            push!(parameters, :c1 => around(params.c1[1], spread))
        tc =
            critical !== nothing && critical.temperature !== nothing ?
            critical.temperature.value : params.Tc[1]
        push!(parameters, :Tc => around(tc, TC_SPREAD))
        free_critical || :Tc in free || push!(fixed, :Tc)
        append_parts!(parameters, model, spread)
    else
        tc =
            critical !== nothing && critical.temperature !== nothing ?
            critical.temperature.value : params.Tc[1]
        pc =
            critical !== nothing && critical.pressure !== nothing ?
            critical.pressure.value : params.Pc[1]
        push!(parameters, :Tc => around(tc, TC_SPREAD))
        push!(parameters, :Pc => around(pc, PC_SPREAD))
        for n in (:Tc, :Pc)
            free_critical || n in free || push!(fixed, n)
        end
        append_parts!(parameters, model, spread)
    end
    if has_association(params)
        push!(parameters, :epsilon_assoc => around(params.epsilon_assoc.values[1], spread))
        # The association volume is dimensionless in PC-SAFT and CPA (between 0 and 1) and in
        # m3 in SAFT-VR Mie, whose values are tiny: the absolute bounds are for the first.
        # The equations of double association have the angle of the bond (`theta_c`, in degrees) instead.
        if hasproperty(params, :bondvol)
            κ = params.bondvol.values[1]
            push!(
                parameters,
                :bondvol =>
                    1.0e-4 < κ < 0.5 ? around(κ, spread; lower = 1.0e-6, upper = 1.0) :
                    around(κ, spread),
            )
        elseif hasproperty(params, :theta_c)
            push!(
                parameters,
                :theta_c => around(params.theta_c.values[1], spread; upper = 180.0),
            )
        end
    end
    # an equation with no other parameter than the critical constants is fitted by them
    length(fixed) == length(parameters) && empty!(fixed)
    return (; parameters = NamedTuple(parameters), fixed = Tuple(fixed))
end

# The parameters of the alpha function and of the translation of a cubic, or of the cubic part of
# the CPA, that a fit changes by default.
function append_parts!(parameters, model, spread::Real)
    for name in keys(OWN_PARAMETERS)
        own = own_place(model, name, 1)
        own !== nothing && own_acts(model, own) || continue
        push!(parameters, name => own_spec(model, name, own_value(model, own); spread))
    end
    # the parameters of an alpha function with its own (Twu, Mathias-Copeman, ...), and the shift
    # of a translation that is not computed from others
    for prefix in (:alpha, :translation), (name, spec) in own_entries(model, prefix; spread)
        # (the package gives `ConstantTranslation` a shift of zero as its start)
        iszero(first(spec)) && name !== :translation_v_shift && continue
        push!(parameters, name => spec)
    end
    return parameters
end

# A model can carry dual numbers when all the parameters of Clapeyron have the type that
# `promote_model` asks for; the CPA keeps `Float64` in the fields of its parameters, and the
# parameters of the submodels are set by the recipe on `Float64` fields.
function carries_duals(model)
    # Clapeyron 0.6.31 cannot promote every part of a model (the ancillaries of a multifluid)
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
# function theorem: solved with numbers, then one linear system for the dual part, so the
# gradient of a fit of pairs of PC-SAFT costs 1.6 evaluations of the loss. A model whose
# parameters have a fixed `Float64` type in Clapeyron (the cubics and their parts, the activity
# models, CPA, several SAFT variants) carries the dual numbers in the twins of the extension
# (`twins.jl`); the pairs of a multifluid model in its generic mixing rule and departure
# (`multifluid_duals.jl`). A model with a part that has neither has no derivative in its
# parameters, and its fit goes to the solvers without derivatives: the package computes no finite
# differences.
ThermophysicalDB.differentiation_hint(r::ClapeyronRecipe) =
    is_multifluid(r.template.model) ?
    (isempty(r.own) && multifluid_pairs_only(r) ? :forward : :finite) :
    (twin_carries_duals(r.template.model) ? :forward : :finite)

# whether the parameters of `model` can hold dual numbers: in the model itself (promoted by
# Clapeyron) or in twins
twin_carries_duals(model) = needs_twin(model) ? has_twin(model) : carries_duals(model)

# A fit of the pairs of a multifluid model carries dual numbers in the generic mixing rule and
# departure of the extension (`multifluid_duals.jl`), when the model has them.
multifluid_pairs_only(r::ClapeyronRecipe) =
    is_multifluid(r.template.model) &&
    !isempty(r.pairs) &&
    all(p -> p.alias in MULTIFLUID_KINDS, r.pairs)

# The model of the parameters `p` (a `NamedTuple` of every parameter, in the order of the
# recipe): a copy of the template with the element type of the parameters, so that the dual
# numbers of the automatic differentiation go through the equation.
function (r::ClapeyronRecipe)(p::NamedTuple)
    keys(p) == r.names ||
        throw(ArgumentError("the parameters are $(keys(p)), the recipe is for $(r.names)"))
    θ = collect(values(p))
    is_mixture(r.template) && return mixture_model(r, θ)
    template = r.template
    nown = length(r.own)
    nclapeyron = length(θ) - nown
    model = if eltype(θ) === Float64
        deepcopy(template.model)
    elseif needs_twin(template.model)
        # the parts whose parameters Clapeyron fixes to `Float64` in twins (`twins.jl`)
        has_twin(template.model) || throw(
            ArgumentError(
                "the parameters of $(nameof(typeof(template.model))) have a fixed `Float64` type in Clapeyron and the extension has no twin of it: use a solver without derivatives",
            ),
        )
        dual_twin(eltype(θ), template.model)
    else
        promoted = Clapeyron.promote_model(eltype(θ), template.model)
        promoted === template.model ? deepcopy(promoted) : promoted
    end
    r.estimation === nothing || set_estimated!(model, r.estimation, θ[1:nclapeyron])
    for (k, (_, own)) in enumerate(r.own)
        set_own!(model, own, θ[nclapeyron+k])
    end
    isempty(r.own) || is_correlation(template) || recombine_model!(model)
    return ClapeyronModel(
        model,
        template.constructor,
        template.components,
        # a fresh model has no solved states yet
        is_correlation(template) ? template.options :
        merge(template.options, (; states = States())),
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
    method = if is_ideal_gas(g.phase) && spec.phased
        (model, c...) -> (spec.f(ideal_part(model), c...; phase),)
    elseif states
        estimation_method(spec, phase, g.args)
    else
        estimation_method(spec, phase)
    end
    return Clapeyron.EstimationData(
        table,
        method,
        loss;
        data_weights = isempty(g.weights) ? fill(weight, n) : weight .* g.weights[range],
        normalize = false,
    )
end

function clapeyron_estimation(problem::FitProblem, recipe::ClapeyronRecipe, subset::Symbol)
    datas = Clapeyron.EstimationData[]
    for (i, g) in enumerate(problem.data.groups)
        range = ThermophysicalDB.subset_range(g, subset)
        balance = isempty(problem.balance) ? 1.0 : problem.balance[i]
        isempty(range) || push!(
            datas,
            group_estimation_data(
                g,
                range,
                point_loss(problem, g),
                problem.data.mean,
                balance,
            ),
        )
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
saturation_pressure(model, T) =
    first(pure_saturation(Clapeyron.saturation_pressure, model, T))
saturation_temperature(model, p) =
    first(pure_saturation(Clapeyron.saturation_temperature, model, p))
function enthalpy_vap(model, T)
    value = try
        Clapeyron.enthalpy_vap(model, T)
    catch err
        numerical_failure(err) || rethrow()
        NaN
    end
    (isfinite(value) || !Clapeyron.has_a_res(model)) && return value
    return saturation_enthalpy(
        model,
        T,
        pure_saturation(Clapeyron.saturation_pressure, model, T),
    )
end
# The same from the state `(p, V_liquid, V_vapor)` of the saturation at `T`.
saturation_enthalpy(model, T, state) =
    Clapeyron.VT_enthalpy_res(model, state[3], T) -
    Clapeyron.VT_enthalpy_res(model, state[2], T)
entropy_vap(model, T) = enthalpy_vap(model, T) / T

# The heat capacity of the saturated liquid along its saturation line, `T (dS/dT)` there:
# `C = Cp - T (∂V/∂T)_p (dp/dT)`, with the slope of the vapour pressure of Clapeyron's equation, `ΔS / ΔV`.
# Rowlinson and Swinton, Liquids and Liquid Mixtures, 3rd ed., 1982, chapter 2.
function saturation_heat_capacity(model, T; phase = :liquid)
    phase in (:liquid, :stable, :unknown) || return oftype(float(T), NaN)
    return saturation_heat_capacity_at(
        model,
        T,
        pure_saturation(Clapeyron.saturation_pressure, model, T),
    )
end
function saturation_heat_capacity_at(model, T, state)
    _, vl, vv = state
    isfinite(vl) && isfinite(vv) || return vl * oftype(float(T), NaN)
    slope =
        (Clapeyron.VT_entropy(model, vv, T) - Clapeyron.VT_entropy(model, vl, T)) /
        (vv - vl)
    expansion = vl * Clapeyron.VT_isobaric_expansivity(model, vl, T)
    return Clapeyron.VT_isobaric_heat_capacity(model, vl, T) - T * expansion * slope
end
sublimation_pressure(model, T) = first(Clapeyron.sublimation_pressure(model, T))
# The start of this pressure for the ice of IAPWS-06 fails in Clapeyron 0.6.32 (a name that is not defined); the
# solver takes the start as an argument, the ancillary equation of the ice.
sublimation_pressure(
    model::Clapeyron.CompositeModel{<:Clapeyron.EoSModel,Clapeyron.IAPWS06},
    T,
) = first(
    Clapeyron.sublimation_pressure(
        model,
        T,
        Clapeyron.IsoGibbsSublimationPressure(; p0 = Clapeyron.x0_iapws06_sub(T)),
    ),
)
sublimation_temperature(model, p) = first(Clapeyron.sublimation_temperature(model, p))

# Whether Clapeyron calculates the sublimation of `model`: a `CompositeModel` with a fluid and a solid that
# has an equation of its own. A solid of the enthalpy of fusion or of a solubility product gives solubilities
# only, relative to the liquid.
has_sublimation(model) = false
has_sublimation(model::Clapeyron.CompositeModel) =
    model.fluid !== nothing &&
    model.solid !== nothing &&
    !(model.solid isa Union{Clapeyron.SolidHfusModel,Clapeyron.SolidKsModel})

const SUBLIMATION_PROPERTIES = Dict(
    "Vapor or sublimation pressure" => "Sublimation pressure",
    "Boiling temperature at pressure P" => "Sublimation temperature",
)

# The points of sublimation enter a fit only with a solid in the model. Clapeyron has no enthalpy of
# sublimation, so its points stay out.
ThermophysicalDB.sublimation_property(m::ClapeyronModel, property::AbstractString) =
    has_sublimation(m.model) ? get(SUBLIMATION_PROPERTIES, property, "") : ""

# A property of a state needs the phase of the point, and these equations have no crystal and no glass; those of
# an equilibrium do not depend on it. The correlations choose their points themselves.
function ThermophysicalDB.calculates_in_phase(
    m::ClapeyronModel,
    property::AbstractString,
    phase::AbstractString,
)
    is_correlation(m) && return true
    family = is_mixture(m) ? MIXTURE : FAMILY
    return !property_spec(family, property).phased || clapeyron_phase(phase) !== nothing
end

molar_mass(model) = Clapeyron.molecular_weight(model)
critical_temperature(model) = Clapeyron.crit_pure(model)[1]
critical_pressure(model) = Clapeyron.crit_pure(model)[2]
critical_volume(model) = Clapeyron.crit_pure(model)[3]

normal_boiling_temperature(model) = saturation_temperature(model, 101325.0)

include("clapeyron/shared_states.jl")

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
        "Sublimation pressure",
        sublimation_pressure;
        args = (:temperature,),
        unit = "Pa",
    )
    register_property!(
        FAMILY,
        "Sublimation temperature",
        sublimation_temperature;
        args = (:pressure,),
        unit = "K",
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
        enthalpy_vap;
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
    register_property!(
        FAMILY,
        "Molar heat capacity at saturation pressure",
        saturation_heat_capacity;
        args = (:temperature,),
        phased = true,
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
    register_three_phases!()
    register_correlations!()
    register_virial!()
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
