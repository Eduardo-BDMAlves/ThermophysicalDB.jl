# Models of Clapeyron.jl for the fits and the figures. Loaded when the user runs `using Clapeyron`.
#
# A `ClapeyronModel` is an `AbstractModel` that works in SI. The properties that it gives are in the
# registry of the family `:clapeyron` (see `register_property!`); every property of the registry is
# a primitive of the equation of state. The phase of a point comes from the data: the liquid
# and the gas ask for their own root of the volume, a fluid or a point without a phase takes the
# stable one, and a solid is not a state of these equations (the value is `NaN`).
module ThermophysicalDBClapeyronExt

using Clapeyron: Clapeyron
using ThermophysicalDB:
    ThermophysicalDB,
    ClapeyronModel,
    ClapeyronRecipe,
    DeviationSpec,
    FitData,
    FitGroup,
    FitProblem,
    FitResult,
    ParameterSpace,
    SquaredLoss,
    free_initial,
    free_lower,
    free_upper,
    parameter_values,
    point_loss,
    property_spec,
    register_derived!,
    register_property!,
    registered_properties

const FAMILY = :clapeyron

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

function wrap(model, constructor, names, options)
    length(names) == 1 || throw(
        ArgumentError(
            "ClapeyronModel takes one component for now (got $(length(names))); mixtures are not supported yet",
        ),
    )
    return ClapeyronModel(model, constructor, names, options)
end

# The name of the model in the legend of a figure that compares several: the equation.
ThermophysicalDB.model_label(m::ClapeyronModel) = string(nameof(typeof(m.model)))

# ---- evaluation -------------------------------------------------------------------------
ThermophysicalDB.model_args(::ClapeyronModel, property::AbstractString) =
    property_spec(FAMILY, property).args

ThermophysicalDB.supports_property(::ClapeyronModel, property::AbstractString) =
    haskey(get(ThermophysicalDB.PROPERTY_REGISTRY, FAMILY, ()), property)

function ThermophysicalDB.evaluate(
    m::ClapeyronModel,
    property::AbstractString,
    args...;
    phase::AbstractString = "",
)
    spec = property_spec(FAMILY, property)
    spec.phased || return spec.f(m.model, args...)
    ph = clapeyron_phase(phase)
    ph === nothing && return NaN
    return spec.f(m.model, args...; phase = ph)
end

function ThermophysicalDB.evaluate!(
    out::AbstractVector,
    m::ClapeyronModel,
    property::AbstractString,
    args::Tuple;
    phase::AbstractString = "",
)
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
    @inbounds for i in eachindex(out)
        point = map(c -> c[i], args)
        out[i] = phased ? f(model, point...; phase) : f(model, point...)
    end
    return out
end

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
    names, specs, dicts = parameter_entries(parameters, factors)
    space = ParameterSpace([n => s for (n, s) in zip(names, specs)]; fixed)
    estimation = Clapeyron.EstimationModel(model.model, dicts)
    recipe = ClapeyronRecipe(model, estimation, Tuple(names))
    return FitProblem(data, recipe, space; loss, deviation, penalty)
end

# The model of the parameters `p` (a `NamedTuple` of every parameter, in the order of the
# recipe): a copy of the template with the element type of the parameters, so that the dual
# numbers of the automatic differentiation go through the equation.
function (r::ClapeyronRecipe)(p::NamedTuple)
    keys(p) == r.names ||
        throw(ArgumentError("the parameters are $(keys(p)), the recipe is for $(r.names)"))
    θ = collect(values(p))
    template = r.template
    promoted = Clapeyron.promote_model(eltype(θ), template.model)
    model = promoted === template.model ? deepcopy(promoted) : promoted
    Clapeyron._set_eos_parameters!(model, r.estimation, θ)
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

function group_estimation_data(g::FitGroup, range, loss, mean::Bool, balance::Real)
    spec = property_spec(FAMILY, g.property)
    phase = spec.phased ? clapeyron_phase(g.phase) : :stable
    columns = map(c -> collect(view(c, range)), g.conditions)
    table = merge(NamedTuple{g.args}(columns), (; out_value = g.y[range]))
    n = length(range)
    weight = balance * g.scale * (mean ? 1 / n : 1.0)
    return Clapeyron.EstimationData(
        table,
        estimation_method(spec, phase),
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
