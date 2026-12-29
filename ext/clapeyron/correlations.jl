# The correlations of Clapeyron for a pure fluid: the saturation pressure (Antoine, DIPPR 101, Lee and Kesler), the
# volume of the saturated liquid (Rackett, Yamada and Gunn, COSTALD, DIPPR 105) and the melting temperature and
# enthalpy of fusion of a crystal (`SolidHfus`). Each is a model that a fit takes alone, or as a part of a
# `CompositeModel`, whose parameters have the name of their part: `saturation_A`, `liquid_Zc`, `solid_Tm`.
#
# The equations are those of Clapeyron. No equation joins the parts, so each one follows its own data.

const SaturationCorrelation = Union{
    Clapeyron.AntoineEqSatModel,
    Clapeyron.DIPPR101SatModel,
    Clapeyron.LeeKeslerSatModel,
}
const LiquidCorrelation =
    Union{Clapeyron.RackettLiquidModel,Clapeyron.COSTALDModel,Clapeyron.DIPPR105LiquidModel}
const Correlation = Union{SaturationCorrelation,LiquidCorrelation,Clapeyron.SolidHfusModel}

# The parameters that a fit changes by default. The others (the critical constants, the exponent `E` of DIPPR 101) are
# in the catalogue, and `free` takes them.
fitted_coefficients(::Clapeyron.AntoineEqSatModel) = (:A, :B, :C)
fitted_coefficients(::Clapeyron.DIPPR101SatModel) = (:A, :B, :C, :D)
fitted_coefficients(::Clapeyron.LeeKeslerSatModel) = (:acentricfactor,)
fitted_coefficients(::Clapeyron.RackettLiquidModel) = (:Zc,)
fitted_coefficients(::Clapeyron.COSTALDModel) = (:Vc, :acentricfactor)
fitted_coefficients(::Clapeyron.DIPPR105LiquidModel) = (:A, :B, :D)
fitted_coefficients(::Clapeyron.SolidHfusModel) = (:Tm, :Hfus)

const RANGE_PARAMETERS = (:Tmin, :Tmax)
# what a fit cannot change: the range of the correlation, and what its equation does not use (that of Yamada and Gunn
# has its `Zc` from the acentric factor when Clapeyron builds it)
unused_parameters(part) = RANGE_PARAMETERS
unused_parameters(::Union{Clapeyron.AntoineEqSatModel,Clapeyron.DIPPR101SatModel}) =
    (RANGE_PARAMETERS..., :Pc)
unused_parameters(::Clapeyron.RackettLiquidModel) = (:acentricfactor,)

# ---- the parts of a model ----------------------------------------------------------------------
# The correlations of a model, as (prefix of the names of their parameters, path); empty for an equation of state.
correlation_parts(model) = Tuple{Symbol,Vector{Symbol}}[]
correlation_parts(::Correlation) = [(Symbol(""), Symbol[])]
function correlation_parts(model::Clapeyron.CompositeModel)
    found = Tuple{Symbol,Vector{Symbol}}[]
    model.fluid isa Clapeyron.FluidCorrelation || return found
    for (prefix, path) in (
        (:saturation, [:fluid, :saturation]),
        (:liquid, [:fluid, :liquid]),
        (:solid, [:solid]),
    )
        getpath(model, path) isa Correlation && push!(found, (prefix, path))
    end
    return found
end

is_correlation(model) = !isempty(correlation_parts(model))
is_correlation(m::ClapeyronModel) = is_correlation(m.model)

# ---- properties --------------------------------------------------------------------------------
const CORRELATION = :clapeyron_correlation
const FUSION_PROPERTIES =
    ("Normal melting temperature", "Molar enthalpy of transition or fusion")

# The temperature at which the correlation gives the pressure `p`: that of the solver of Clapeyron with plain numbers,
# and one step of Newton with those of the model, for the derivatives in its parameters.
# The solver starts at 0.7 of the critical temperature, which can be outside the range of the correlation, so it gets
# the equation without its range.
const RANGE_MARGIN = 0.02

function correlation_temperature(correlation, p)
    model = without_range(correlation)
    primal = Clapeyron.Solvers.primalval(model)
    T = first(Clapeyron.saturation_temperature(primal, Clapeyron.Solvers.primalval(p)))
    isfinite(T) || return NaN
    distance(m, T) = log(first(Clapeyron.saturation_pressure(m, T)) / p)
    slope = ForwardDiff.derivative(t -> distance(primal, t), T)
    within_range(correlation, T) || return NaN
    return T - distance(model, T) / slope
end

has_range(model) = hasproperty(model.params, :Tmin)

function without_range(model)
    has_range(model) || return model
    open = deepcopy(model)
    open.params.Tmin.values[1] = 0
    open.params.Tmax.values[1] = Inf
    return open
end

# with a margin, since a measured boiling temperature at the end of the range can be calculated a little outside
within_range(model, T) =
    !has_range(model) ||
    (1 - RANGE_MARGIN) * model.params.Tmin.values[1] <=
    T <=
    (1 + RANGE_MARGIN) * model.params.Tmax.values[1]

correlation_boiling_temperature(model) = correlation_temperature(model, 101325.0)

liquid_volume(model, T) = Clapeyron.volume(model, 101325.0, T; phase = :liquid)
melting_temperature(model) = model.params.Tm.values[1]
enthalpy_of_fusion(model) = model.params.Hfus.values[1]

# the kind of part that gives each property
const CORRELATION_TYPE = Dict{String,Type}(
    "Vapor or sublimation pressure" => SaturationCorrelation,
    "Boiling temperature at pressure P" => SaturationCorrelation,
    "Normal boiling temperature" => SaturationCorrelation,
    "Molar volume" => LiquidCorrelation,
    "Mass density" => LiquidCorrelation,
    "Amount density" => LiquidCorrelation,
    "Normal melting temperature" => Clapeyron.SolidHfusModel,
    "Molar enthalpy of transition or fusion" => Clapeyron.SolidHfusModel,
)

function register_correlations!()
    for (name, f, args, unit) in (
        ("Vapor or sublimation pressure", saturation_pressure, (:temperature,), "Pa"),
        ("Boiling temperature at pressure P", correlation_temperature, (:pressure,), "K"),
        ("Normal boiling temperature", correlation_boiling_temperature, (), "K"),
        ("Molar volume", liquid_volume, (:temperature,), "m3/mol"),
        ("Mass density", liquid_volume, (:temperature,), "kg/m3"),
        ("Amount density", liquid_volume, (:temperature,), "mol/m3"),
        ("Normal melting temperature", melting_temperature, (), "K"),
        ("Molar enthalpy of transition or fusion", enthalpy_of_fusion, (), "J/mol"),
    )
        register_property!(CORRELATION, name, f; args, phased = false, unit)
    end
    return nothing
end

# The part of the model that gives `property`, or `nothing`.
function correlation_of(model, property::AbstractString)
    kind = get(CORRELATION_TYPE, property, nothing)
    kind === nothing && return nothing
    for (_, path) in correlation_parts(model)
        part = getpath(model, path)
        part isa kind && return part
    end
    return nothing
end

correlation_supports(m::ClapeyronModel, property::AbstractString) =
    correlation_of(m.model, property) !== nothing

# a value from what the function of the registry gives: a density from the volume
function from_volume(m::ClapeyronModel, property::AbstractString)
    property == "Amount density" && return inv
    property == "Mass density" || return identity
    M = correlation_mass(m)
    return v -> M / v
end

function correlation_evaluate!(out, m::ClapeyronModel, property, args::Tuple; phase = "")
    spec = property_spec(CORRELATION, property)
    part = correlation_of(m.model, property)
    is_liquid =
        !(part isa LiquidCorrelation) || clapeyron_phase(phase) in (:liquid, :stable)
    (part === nothing || !is_liquid) && return fill!(out, NaN)
    evaluate_loop!(out, spec.f, part, false, :stable, args)
    convert_value = from_volume(m, property)
    return convert_value === identity ? out : map!(convert_value, out, out)
end

function correlation_evaluate(m::ClapeyronModel, property, args::Tuple; phase = "")
    spec = property_spec(CORRELATION, property)
    part = correlation_of(m.model, property)
    part === nothing && return NaN
    part isa LiquidCorrelation &&
        !(clapeyron_phase(phase) in (:liquid, :stable)) &&
        return NaN
    return from_volume(m, property)(spec.f(part, args...))
end

# The molar mass (kg/mol) of the substance, for its mass densities. No correlation has it among its parameters.
function correlation_mass(m::ClapeyronModel)
    M = get(m.options, :correlation_mass, NaN)
    isfinite(M) || throw(
        ArgumentError(
            "the molar mass of $(only(m.components)) is not known; give `molar_mass` (kg/mol) to `ClapeyronModel`",
        ),
    )
    return M
end

function known_correlation_mass(name, source, database)
    source isa Real && return Float64(source)
    source isa AbstractVector{<:Real} && return Float64(only(source))
    source === :clapeyron ||
        return Float64(ThermophysicalDB.component_molar_mass(name; database))
    return try
        params = Clapeyron.getparams([name], ["properties/molarmass.csv"])
        params["Mw"].values[1] / 1000
    catch err
        nameof(typeof(err)) === :MissingException || rethrow()
        NaN
    end
end

function wrap_correlation(model, constructor, names, molar_mass, database, options = (;))
    length(names) == 1 || throw(
        ArgumentError(
            "a correlation is fitted for one substance at a time, got $(join(names, " + ")); fit each one and join them in a `CompositeModel`",
        ),
    )
    mass = known_correlation_mass(only(names), molar_mass, database)
    return wrap(model, constructor, names, (; options..., correlation_mass = mass))
end

# ---- the points ----------------------------------------------------------------------------------
# These volumes do not depend on the pressure. At 1 MPa a liquid far from its critical point has changed by about
# 0.1 %, and the points above it are left out, unless the user chose the range of pressure.
const LIQUID_PRESSURE_LIMIT = 1.0e6

# The critical temperature in the correlation of a kind, above which it has no value.
function critical_limit(m::ClapeyronModel, kind)
    for (_, path) in correlation_parts(m.model)
        part = getpath(m.model, path)
        part isa kind || continue
        # the `C` of DIPPR 105 is the critical temperature
        part isa Clapeyron.DIPPR105LiquidModel && return part.params.C.values[1]
        return part.params.Tc.values[1]
    end
    return Inf
end

function correlation_targets(m::ClapeyronModel, d, all_pressures::Bool, targets)
    property, phase =
        ThermophysicalDB.column(d, :property), ThermophysicalDB.column(d, :phase)
    T, p = ThermophysicalDB.conditions_si(d, :temperature),
    ThermophysicalDB.conditions_si(d, :pressure)
    t = parent(d.table)
    out = targets === nothing ? String.(property) : targets
    limits = Dict(
        kind => critical_limit(m, kind) for
        kind in (SaturationCorrelation, LiquidCorrelation)
    )
    high = other = above = 0
    for i in eachindex(out)
        kind = get(CORRELATION_TYPE, out[i], nothing)
        correlation_supports(m, out[i]) || continue
        kind === LiquidCorrelation &&
            clapeyron_phase(phase[i]) !== :liquid &&
            (out[i] = ""; continue)
        if T[i] >= get(limits, kind, Inf)
            above += 1
            out[i] = ""
        elseif kind === LiquidCorrelation
            all_pressures || !(p[i] > LIQUID_PRESSURE_LIMIT) || (high += 1; out[i] = "")
        elseif out[i] == last(FUSION_PROPERTIES) && haskey(t, :phases)
            # a transition between two crystals is not a fusion
            occursin("Liquid", t.phases[i]) || (other += 1; out[i] = "")
        end
    end
    high == 0 ||
        @info "$high points of the liquid above $(LIQUID_PRESSURE_LIMIT / 1e6) MPa stay out: the correlation does not depend on the pressure (`pressure = (0, Inf)` keeps them)"
    above == 0 ||
        @info "$above points at the critical temperature of the correlation or above it stay out: it has no value there"
    other == 0 || @info "$other enthalpies of transitions between crystals stay out"
    return out
end

ThermophysicalDB.pure_targets(m::ClapeyronModel, d, all_pressures::Bool) =
    if is_correlation(m)
        saturation = correlation_supports(m, "Vapor or sublimation pressure")
        targets = saturation ? ThermophysicalDB.sublimation_targets(d, m) : nothing
        correlation_targets(m, d, all_pressures, targets)
    else
        ThermophysicalDB.described_targets(
            ThermophysicalDB.sublimation_targets(d, m),
            m,
            d,
            all_pressures,
        )
    end

ThermophysicalDB.needs_phases(m::ClapeyronModel) =
    correlation_supports(m, last(FUSION_PROPERTIES))

# ---- the parameters ------------------------------------------------------------------------------
part_name(prefix::Symbol, name::Symbol) =
    prefix === Symbol("") ? name : Symbol(prefix, '_', name)

# The parameters of the correlations of a model: (name, place, whether a fit changes it by default).
function correlation_places(model)
    found = Tuple{Symbol,OwnParameter,Bool}[]
    for (prefix, path) in correlation_parts(model)
        part = getpath(model, path)
        default = fitted_coefficients(part)
        names = propertynames(part.params)
        for name in (default..., setdiff(names, default)...)
            name in unused_parameters(part) && continue
            own = OwnParameter(path, name, 1, 1.0)
            push!(found, (part_name(prefix, name), own, name in default))
        end
    end
    return found
end

# The coefficients of a regression are strongly correlated, so their values say little about how far they can go.
function correlation_spec(part, name::Symbol, x::Float64)
    name === :Tc && return around(x, TC_SPREAD)
    name === :Pc && return around(x, PC_SPREAD)
    name === :Zc && return (x, 0.1, 0.5)
    name === :Vc && return around(x, 1.0)
    name === :acentricfactor && return (x, -1.0, 2.0)
    name === :Tm && return around(x, 0.4)
    name === :Hfus && return around(x, SPREAD)
    part isa Clapeyron.DIPPR105LiquidModel &&
        return around(x, name === :C ? TC_SPREAD : SPREAD)
    part isa Clapeyron.AntoineEqSatModel &&
        return name === :B ? around(x, SPREAD; upper = 8x) : around(x, SPREAD)
    iszero(x) && return (0.0, -Inf, Inf)
    return (x, x - 10abs(x), x + 10abs(x))
end

correlation_specs(m::ClapeyronModel) = [
    (
        name,
        own,
        correlation_spec(getpath(m.model, own.path), own.param, own_value(m.model, own)),
        default,
    ) for (name, own, default) in correlation_places(m.model)
]

function correlation_defaults(m::ClapeyronModel)
    specs = filter(last, correlation_specs(m))
    return (;
        parameters = NamedTuple(name => spec for (name, _, spec, _) in specs),
        fixed = (),
    )
end

function correlation_catalogue(m::ClapeyronModel)
    started = get(m.options, :data_starts, ())
    # the values of a plan without files of the user are of Clapeyron, also those that it calculates
    from_clapeyron = get(m.options, :from_clapeyron, false)
    origin(name, own) =
        name in started ? :regression :
        from_clapeyron ? :clapeyron : origin_of(own_param(m.model, own))
    return ThermophysicalDB.CatalogueEntry[
        catalogue_entry(name, :residual, spec, default, origin(name, own)) for
        (name, own, spec, default) in correlation_specs(m)
    ]
end

# ---- the problem ---------------------------------------------------------------------------------
function correlation_problem(data, m::ClapeyronModel, parameters; fixed, options...)
    m = with_data_range(m, data)
    names, specs, _ = parameter_entries(parameters, (;))
    places = Dict(name => own for (name, own, _) in correlation_places(m.model))
    unknown = setdiff(names, keys(places))
    isempty(unknown) || throw(
        ArgumentError(
            "$(join(repr.(unknown), ", ")) is not a parameter of this model; it has $(join(sort!(collect(keys(places))), ", "))",
        ),
    )
    own = Pair{Symbol,OwnParameter}[n => places[n] for n in names]
    space = ParameterSpace([n => s for (n, s) in zip(names, specs)]; fixed)
    recipe = ClapeyronRecipe(m, nothing, Tuple(names), own)
    return FitProblem(data, recipe, space; options...)
end

# The temperatures and the values of the points of a kind of correlation, with every property as the first one:
# (T, p) of the saturation, and (T, molar volume) of a liquid.
function correlation_points(m::ClapeyronModel, data, kind)
    T, y = Float64[], Float64[]
    for g in data.groups
        get(CORRELATION_TYPE, g.property, nothing) === kind || continue
        if g.property == "Boiling temperature at pressure P"
            append!(T, g.y)
            append!(y, g.conditions[1])
        elseif g.property == "Normal boiling temperature"
            append!(T, g.y)
            append!(y, fill(101325.0, length(g)))
        else
            append!(T, g.conditions[1])
            # the density and the volume are each the inverse of the other
            append!(y, map(from_volume(m, g.property), g.y))
        end
    end
    return T, y
end

# The range of temperature of a correlation is that of its data, since Clapeyron gives no value outside of it.
function with_data_range(m::ClapeyronModel, data)
    model = deepcopy(m.model)
    for (_, path) in correlation_parts(model)
        part = getpath(model, path)
        has_range(part) || continue
        kind = part isa SaturationCorrelation ? SaturationCorrelation : LiquidCorrelation
        T, _ = correlation_points(m, data, kind)
        isempty(T) && continue
        part.params.Tmin.values[1], part.params.Tmax.values[1] = extrema(T)
    end
    return ClapeyronModel(model, m.constructor, m.components, m.options)
end

# ---- a substance without coefficients in Clapeyron -------------------------------------------------
# The coefficients of these equations have a linear regression, which starts the fit.
const NO_COEFFICIENTS = Dict{Any,Tuple}(
    Clapeyron.AntoineEqSat => (:A, :B, :C),
    Clapeyron.DIPPR101Sat => (:A, :B, :C, :D, :E),
    Clapeyron.DIPPR105Liquid => (:A, :B, :C, :D),
    Clapeyron.SolidHfus => (:Tm, :Hfus),
)

# A part of a model and whether its coefficients still have to come from the data.
function build_part(constructor, name, locations)
    constructor isa Clapeyron.EoSModel && return constructor, false
    try
        return constructor([name]; userlocations = locations), false
    catch err
        nameof(typeof(err)) === :MissingException &&
        haskey(NO_COEFFICIENTS, constructor) &&
        isempty(locations) || rethrow()
    end
    table = (; (c => [1.0] for c in NO_COEFFICIENTS[constructor])...)
    if constructor === Clapeyron.SolidHfus
        table = (; table..., CpSL = [0.0])
    else
        table = (; table..., Tmin = [0.0], Tmax = [Inf])
    end
    # Clapeyron does not read its own files next to a table
    if constructor !== Clapeyron.SolidHfus
        critical = Clapeyron.getparams([name], ["properties/critical.csv"])
        for key in ("Tc", "Pc")
            haskey(critical, key) || throw(
                ArgumentError(
                    "Clapeyron has no critical point of $name, which $(nameof(constructor)) needs; give `userlocations`",
                ),
            )
        end
        Tc, Pc = critical["Tc"].values[1], critical["Pc"].values[1]
        table =
            constructor === Clapeyron.DIPPR105Liquid ? (; table..., C = [Tc]) :
            (; table..., Tc = [Tc], Pc = [Pc])
    end
    return constructor([name]; userlocations = table), true
end

is_correlation_type(eos) = eos isa Type && eos <: Correlation

# The model of a plan from the constructor of a correlation, or from `CompositeModel` and the constructors of
# its parts; `nothing` when it has no correlation.
function plan_correlation(eos, components, submodels, source)
    names = collect(String, components)
    locations(key) = something(get(submodels, key, nothing), String[])
    if is_correlation_type(eos)
        one_substance(names)
        model, open = build_part(eos, only(names), locations(:userlocations))
        starts = open ? [Symbol[]] : Vector{Symbol}[]
    elseif eos === Clapeyron.CompositeModel
        one_substance(names)
        starts = Vector{Symbol}[]
        parts = Dict{Symbol,Any}()
        for (key, path) in (
            (:saturation, [:fluid, :saturation]),
            (:liquid, [:fluid, :liquid]),
            (:solid, [:solid]),
        )
            given = get(submodels, key, nothing)
            given === nothing && continue
            parts[key], open =
                build_part(given, only(names), locations(Symbol(key, :_userlocations)))
            open && push!(starts, path)
        end
        gas = something(get(submodels, :gas, nothing), Clapeyron.BasicIdeal)
        model = Clapeyron.CompositeModel(names; gas, parts...)
        is_correlation(model) || throw(
            ArgumentError(
                "a fit of a `CompositeModel` takes `saturation` and `liquid` correlations and a `solid` (`CompositeModel, saturation = DIPPR101Sat, liquid = RackettLiquid`)",
            ),
        )
    else
        return nothing
    end
    from_clapeyron =
        !any(
            v -> v isa Clapeyron.EoSModel || (v !== nothing && !isempty(v)),
            (
                v for (k, v) in pairs(submodels) if
                endswith(String(k), "userlocations") || v isa Clapeyron.EoSModel
            ),
        )
    compounds = ThermophysicalDB.source_compounds(source)
    mass =
        compounds === nothing ? NaN :
        ThermophysicalDB.exact_molar_mass(
            compounds,
            ThermophysicalDB.source_key(source, only(names)),
        )
    m = wrap_correlation(
        model,
        eos,
        names,
        isfinite(mass) ? mass / 1000 : :clapeyron,
        nothing,
        (; open_parts = starts, from_clapeyron),
    )
    return m
end

one_substance(names) =
    length(names) == 1 || throw(
        ArgumentError(
            "a correlation is fitted for one substance at a time, got $(join(names, " + "))",
        ),
    )

# The start of the coefficients that Clapeyron does not have, by a linear regression of the data.
function correlation_start(m::ClapeyronModel, data)
    open = get(m.options, :open_parts, Vector{Symbol}[])
    isempty(open) && return m
    model = deepcopy(m.model)
    started = Symbol[]
    for (prefix, path) in correlation_parts(model)
        path in open || continue
        part = getpath(model, path)
        for (name, x) in pairs(regression(part, m, data))
            isfinite(x) || throw(
                ArgumentError(
                    "Clapeyron has no $(nameof(typeof(part))) of $(only(m.components)) and the data are too few to start its parameters; give them (`userlocations`, or `solid_userlocations` and the like for a part) or leave it out",
                ),
            )
            getproperty(part.params, name).values[1] = x
            push!(started, part_name(prefix, name))
        end
    end
    options = (; m.options..., open_parts = Vector{Symbol}[], data_starts = Tuple(started))
    return with_data_range(
        ClapeyronModel(model, m.constructor, m.components, options),
        data,
    )
end

# The least squares of `y` in the columns, scaled to the same size; `NaN` without enough different points.
function linear_regression(y, columns...)
    n = length(columns)
    length(y) >= n || return fill(NaN, n)
    scale = [maximum(abs, c) for c in columns]
    M = reduce(hcat, (c ./ s for (c, s) in zip(columns, scale)))
    F = qr(M, ColumnNorm())
    r = [abs(F.R[k, k]) for k = 1:n]
    last(r) > 1.0e-10 * first(r) || return fill(NaN, n)
    return (F \ y) ./ scale
end

# log10(p) = A - B/(θ + C), with θ in degrees Celsius, is linear in A and B for a given C, which is between 150 and 300
# for most substances. The C is the one with the smallest sum of absolute residuals, which one bad point does not decide.
const ANTOINE_C = 150.0:10.0:300.0

function regression(::Clapeyron.AntoineEqSatModel, m, data)
    T, p = correlation_points(m, data, SaturationCorrelation)
    y = log10.(p)
    best, least = (; A = NaN, B = NaN, C = NaN), Inf
    length(unique(T)) >= 3 || return best
    for C in ANTOINE_C
        x = 1 ./ (T .- 273.15 .+ C)
        all(>(0), x) || continue
        A, minus_B = linear_regression(y, ones(length(x)), x)
        residual = sum(abs, A .+ minus_B .* x .- y; init = 0.0)
        residual < least || continue
        best, least = (; A, B = -minus_B, C), residual
    end
    return best
end

# ln p = A + B/T + C ln T + D T^E is linear for a given exponent. The tables of DIPPR have 1, 2 and 6; this is 2.
function regression(::Clapeyron.DIPPR101SatModel, m, data)
    T, p = correlation_points(m, data, SaturationCorrelation)
    A, B, C, D = linear_regression(log.(p), ones(length(T)), 1 ./ T, log.(T), T .^ 2)
    return (; A, B, C, D, E = 2.0)
end

# ρ = A / B^(1 + (1 - T/C)^D) in mol/m3, with the exponent 2/7 of Rackett: linear in the logarithms of A and B.
function regression(part::Clapeyron.DIPPR105LiquidModel, m, data)
    T, v = correlation_points(m, data, LiquidCorrelation)
    Tc = part.params.C.values[1]
    below = findall(<(Tc), T)
    x = 1 .+ (1 .- T[below] ./ Tc) .^ (2 / 7)
    a, b = linear_regression(-log.(v[below]), ones(length(x)), -x)
    return (; A = exp(a), B = exp(b), D = 2 / 7)
end

function regression(::Clapeyron.SolidHfusModel, m, data)
    middle(name) = begin
        y = reduce(vcat, (g.y for g in data.groups if g.property == name); init = Float64[])
        isempty(y) ? NaN : sort(y)[(length(y)+1)÷2]
    end
    return (; Tm = middle(first(FUSION_PROPERTIES)), Hfus = middle(last(FUSION_PROPERTIES)))
end
