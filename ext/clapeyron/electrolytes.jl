# Electrolyte solutions: an `ElectrolyteModel` has the solvents and the salts of the data as its
# components, and the equation of Clapeyron the solvents and the ions.

const ElectrolyteModel = ThermophysicalDB.ElectrolyteModel
const ElectrolyteRecipe = ThermophysicalDB.ElectrolyteRecipe
const ElectrolyteSystem = ThermophysicalDB.ElectrolyteSystem
const IonParameter = ThermophysicalDB.IonParameter

# The names of the ions in the parameter files of Clapeyron 0.6.32, with their charges.
const CLAPEYRON_IONS = (
    "hydronium" => 1,
    "lithium" => 1,
    "sodium" => 1,
    "potassium" => 1,
    "rubidium" => 1,
    "cesium" => 1,
    "ammonium" => 1,
    "magnesium" => 2,
    "calcium" => 2,
    "strontium" => 2,
    "barium" => 2,
    "copper" => 2,
    "zinc" => 2,
    "fluoride" => -1,
    "chloride" => -1,
    "bromide" => -1,
    "iodide" => -1,
    "hydroxide" => -1,
    "nitrate" => -1,
    "perchlorate" => -1,
    "bicarbonate" => -1,
    "carbonate" => -2,
    "sulfate" => -2,
    "bisulfate" => -1,
    "thiosulfate" => -2,
    "dihydrogen phosphate" => -1,
    "biphosphate" => -2,
    "phosphate" => -3,
    "formate" => -1,
    "acetate" => -1,
    "1-ethyl-3-methylimidazolium" => 1,
    "1-butyl-3-methylimidazolium" => 1,
    "hexafluorophosphate" => -1,
    "tetrafluoroborate" => -1,
)

# Constructors that take the solvents and the ions apart: the electrolyte equations of Clapeyron.
is_electrolyte(eos) =
    (eos isa Type && eos <: Clapeyron.ElectrolyteModel) ||
    eos in (Clapeyron.eSAFTVRMie, Clapeyron.SAFTVREMie, Clapeyron.SAFTgammaEMie)

# ---- the construction ----------------------------------------------------------------------------

# Clapeyron 0.6.32 reads its own files after those of the user in `ePCSAFT`, so the values of the user
# do nothing. Here the neutral model reads them last.
function user_files_last(eos, kwargs)
    eos === Clapeyron.ePCSAFT && haskey(kwargs, :neutralmodel_userlocations) ||
        return kwargs
    files = kwargs[:neutralmodel_userlocations]
    files isa AbstractString && (files = [files])
    files isa AbstractVector{<:AbstractString} || throw(
        ArgumentError(
            "`neutralmodel_userlocations` of ePCSAFT must be files (a vector of paths), got $(typeof(files))",
        ),
    )
    base = get(kwargs, :neutralmodel, Clapeyron.pharmaPCSAFT)
    neutralmodel(components; userlocations = String[], options...) =
        base(components; userlocations = [userlocations; files], options...)
    rest = (; (k => v for (k, v) in pairs(kwargs) if k !== :neutralmodel_userlocations)...)
    return merge(rest, (; neutralmodel))
end

function ElectrolyteModel(eos, system::ElectrolyteSystem, compounds, molar_mass, kwargs)
    charge = [zeros(Int, length(system.solvents)); system.charges]
    model = eos(
        copy(system.solvents),
        copy(system.ions);
        charge,
        user_files_last(eos, kwargs)...,
    )
    hasproperty(model, :neutralmodel) &&
    params_at(model, [:neutralmodel]) !== nothing &&
    hasproperty(model.neutralmodel.params, :sigma) || throw(
        ArgumentError(
            "the fits of electrolytes are for equations with a neutral model of components with a diameter (PC-SAFT, SAFT-VR Mie), not for $(nameof(typeof(model)))",
        ),
    )
    molar_mass in (:pubchem, :clapeyron) || throw(
        ArgumentError(
            "molar_mass of an electrolyte is :pubchem (the compound database) or :clapeyron, got $(repr(molar_mass))",
        ),
    )
    molar_mass === :pubchem && set_ion_masses!(model, system, compounds)
    return ElectrolyteModel(model, eos, system, NamedTuple(kwargs))
end

# The molar masses of the solvents and of the ions from the compound database. The files of Clapeyron
# have wrong ones: that of bromide in ePC-SAFT is the one of potassium bromide.
function set_ion_masses!(model, system::ElectrolyteSystem, compounds)
    Mw = model.neutralmodel.params.Mw
    origin_of(Mw) === :given && return model
    solvents = length(system.solvents)
    for i in eachindex(system.solvents)
        mass = ThermophysicalDB.exact_molar_mass(compounds, system.keys[i])
        isfinite(mass) && (Mw.values[i] = mass)
    end
    for (i, inchi) in enumerate(system.inchis)
        rows = ThermophysicalDB.rows_of_inchi(compounds, inchi)
        k = findfirst(r -> isfinite(compounds.molar_mass[r]), rows)
        k === nothing || (Mw.values[solvents+i] = compounds.molar_mass[rows[k]])
    end
    return model
end

library(database) =
    database === nothing ? ThermophysicalDB.compound_database() :
    database isa ThermophysicalDB.CompoundDB ? database :
    something(
        ThermophysicalDB.source_compounds(database),
        Some(ThermophysicalDB.compound_database()),
    )

function ThermophysicalDB.ElectrolyteModel(
    eos,
    components::AbstractVector{<:AbstractString},
    ions::Union{Nothing,AbstractVector{<:AbstractString}} = nothing;
    database = nothing,
    molar_mass = :pubchem,
    kwargs...,
)
    compounds = library(database)
    system =
        ions === nothing ?
        ThermophysicalDB.electrolyte_system(compounds, components; known = CLAPEYRON_IONS) :
        ThermophysicalDB.electrolyte_system(
            compounds,
            components,
            ions;
            known = CLAPEYRON_IONS,
        )
    return ElectrolyteModel(eos, system, compounds, molar_mass, NamedTuple(kwargs))
end

# ---- the properties ------------------------------------------------------------------------------

# The amounts of the solvents and the ions for the mole fractions `z` of the solvents and the salts.
function ion_amounts(s::ElectrolyteSystem, z)
    solvents, ions = length(s.solvents), length(s.ions)
    n = zeros(Float64, solvents + ions)
    @inbounds for i = 1:solvents
        n[i] = z[i]
    end
    @inbounds for j in eachindex(s.salts), i = 1:ions
        n[solvents+i] += s.stoichiometry[i, j] * z[solvents+j]
    end
    return n
end

liquid_volume(model, p, T, n) = Clapeyron.volume(model, p, T, n; phase = :liquid)

# The residual chemical potentials over RT and the logarithm of the molar volume, of the liquid.
function liquid_state(model, p, T, n)
    V = liquid_volume(model, p, T, n)
    mu = Clapeyron.VT_chemical_potential_res(model, V, T, n) ./ (Clapeyron.Rgas(model) * T)
    return mu, log(V / sum(n))
end

# The solvents with a trace of every salt, the reference of the activity coefficients of the ions (the
# trace of `mean_ionic_activity_coefficient` of Clapeyron). It depends on the solvents and the state only,
# so the points of an isotherm share it.
const ION_TRACE = 1.0e-20
function dilute_state!(states, m::ElectrolyteModel, p, T, z)
    s = m.system
    solvents = length(s.solvents)
    x = z[1:solvents] ./ sum(@view z[1:solvents])
    return get!(states, [p; T; x]) do
        liquid_state(m.model, p, T, ion_amounts(s, [x; fill(ION_TRACE, length(s.salts))]))
    end
end

# The logarithm of the activity coefficients of the solvents (mole fraction, 1 in the pure solvent) and
# of the ions (mole fraction, 1 at infinite dilution).
function log_activity_coefficients(states, m, p, T, z, n)
    mu, v = liquid_state(m.model, p, T, n)
    mu0, v0 = dilute_state!(states, m, p, T, z)
    return mu .- mu0 .+ (v0 - v)
end

# Mean ionic activity coefficient of the salt at the position `component`, on the scale of molality:
# the sum of the ν ln γ of its ions over ν, times the mole fraction of the solvents.
# Robinson and Stokes, Electrolyte Solutions, 2nd ed., 1959.
function mean_activity_coefficient(states, m, p, T, z, component)
    s = m.system
    solvents = length(s.solvents)
    salt = Int(component) - solvents
    n = ion_amounts(s, z)
    lng = log_activity_coefficients(states, m, p, T, z, n)
    nu = @view s.stoichiometry[:, salt]
    mean = sum(nu[i] * lng[solvents+i] for i in eachindex(nu)) / sum(nu)
    return exp(mean) * sum(@view n[1:solvents]) / sum(n)
end

function log_solvent_activity(states, m, p, T, z)
    n = ion_amounts(m.system, z)
    return first(log_activity_coefficients(states, m, p, T, z, n)) + log(n[1] / sum(n)), n
end

solvent_activity(states, m, p, T, z, component) =
    exp(first(log_solvent_activity(states, m, p, T, z)))

# φ = -ln(a) n_solvent / Σ n_ions, the definition with molalities without the molar mass
function osmotic(states, m, p, T, z)
    lna, n = log_solvent_activity(states, m, p, T, z)
    return -lna * n[1] / (sum(n) - n[1])
end

function solution_density(states, m, p, T, z)
    n = ion_amounts(m.system, z)
    return Clapeyron.molecular_weight(m.model.neutralmodel, n) /
           liquid_volume(m.model, p, T, n)
end
solution_volume(states, m, p, T, z) = inv(solution_density(states, m, p, T, z))

# The vapour pressure of a solution whose only volatile component is the solvent: the pressure at which
# its chemical potential is the same in the solution and in its pure vapour, by Newton in ln p (the
# derivative is RT but for the volume of the liquid). `guess` is where it starts.
const PRESSURE_STEPS = 50
function solution_pressure(states, m, T, z; guess = NaN)
    n = ion_amounts(m.system, z)
    # the pure solvent has no fitted parameter
    pure = get!(states, Float64[]) do
        only(Clapeyron.split_model(m.model.neutralmodel, [[1]]))
    end
    p = if isfinite(guess) && guess > 0
        guess * one(eltype(m.model))
    else
        first(Clapeyron.saturation_pressure(pure, T)) * n[1] / sum(n)
    end
    RT = Clapeyron.Rgas(m.model) * T
    converged = false
    for _ = 1:PRESSURE_STEPS
        VL = liquid_volume(m.model, p, T, n)
        VV = Clapeyron.volume(pure, p, T; phase = :vapour)
        muL = first(Clapeyron.VT_chemical_potential_res(m.model, VL, T, n)) / RT
        muV = first(Clapeyron.VT_chemical_potential_res(pure, VV, T, [1.0])) / RT
        step = muL - muV + log(n[1] * VV / VL)
        isfinite(step) || return oftype(p, NaN)
        # far from the root the vapour of a large step may not exist
        p *= exp(clamp(step, -1.0, 1.0))
        # one step more after the value converged: the dual part follows it by one step
        converged && return p
        converged = abs(Clapeyron.primalval(step)) < 1.0e-8
    end
    return oftype(p, NaN)
end

# What each property takes: the function, its conditions before the composition, whether it is of one
# component, whether it needs a single solvent, and its unit.
const SOLUTION_REGISTRY = Dict(
    "Mass density" => (solution_density, (:pressure, :temperature), false, false),
    "Specific volume" => (solution_volume, (:pressure, :temperature), false, false),
    "Mean ionic activity coefficient" =>
        (mean_activity_coefficient, (:pressure, :temperature), true, false),
    "Osmotic coefficient" => (osmotic, (:pressure, :temperature), false, true),
    "(Relative) activity" => (solvent_activity, (:pressure, :temperature), true, true),
    "Bubble pressure" => (solution_pressure, (:temperature,), false, true),
)
const SOLUTION_VAPOUR = "Vapor or sublimation pressure"

function solution_spec(m::ElectrolyteModel, property::AbstractString)
    spec = get(SOLUTION_REGISTRY, property, nothing)
    spec === nothing && throw(
        ArgumentError(
            "a model of an electrolyte solution gives $(join(sort!(collect(keys(SOLUTION_REGISTRY))), ", ")), not $(repr(property))",
        ),
    )
    spec[4] &&
        length(m.system.solvents) > 1 &&
        throw(ArgumentError("$(repr(property)) of a solution is for one solvent"))
    return spec
end

function ThermophysicalDB.supports_property(m::ElectrolyteModel, property::AbstractString)
    property == SOLUTION_VAPOUR && (property = "Bubble pressure")
    spec = get(SOLUTION_REGISTRY, property, nothing)
    return spec !== nothing && !(spec[4] && length(m.system.solvents) > 1)
end

function ThermophysicalDB.model_args(m::ElectrolyteModel, property::AbstractString)
    _, conditions, of_component, _ = solution_spec(m, property)
    n = length(m.system.keys)
    z = ntuple(ThermophysicalDB.composition_arg, n)
    return of_component ? (conditions..., z..., :component) : (conditions..., z...)
end

function ThermophysicalDB.mixture_property(
    m::ElectrolyteModel,
    property::AbstractString,
    composition_phase::AbstractString,
)
    ThermophysicalDB.supports_property(m, property) || return nothing
    clapeyron_phase(composition_phase) in (:liquid, :stable) || return nothing
    return property == SOLUTION_VAPOUR ? "Bubble pressure" : String(property)
end

function ThermophysicalDB.mixture_property(
    m::ElectrolyteModel,
    property::AbstractString,
    composition_phase::AbstractString,
    phase::AbstractString,
    ::Bool,
    ::Bool,
)
    # a density of the vapour or of the crystal is not one of the solution
    property == SOLUTION_VAPOUR ||
        clapeyron_phase(phase) in (:liquid, :stable) ||
        return nothing
    return ThermophysicalDB.mixture_property(m, property, composition_phase)
end

# The activities are measured at the vapour pressure or at that of the air, often without saying it, and
# hardly depend on it: such a point takes the atmospheric pressure, or the vapour pressure of the solvent
# above its boiling point. A mean coefficient is of a salt and an activity of the solvent.
const ACTIVITY_PROPERTIES =
    ("Mean ionic activity coefficient", "Osmotic coefficient", "(Relative) activity")
const ATMOSPHERE = 101325.0
function ThermophysicalDB.adapt_condition(
    m::ElectrolyteModel,
    property::AbstractString,
    name::Symbol,
    column,
    temperature,
)
    property in ACTIVITY_PROPERTIES || return column
    solvents = length(m.system.solvents)
    if name === :component
        wanted =
            property == "(Relative) activity" ? (1:solvents) :
            (solvents+1):length(m.system.keys)
        return [c in wanted ? c : NaN for c in column]
    end
    name === :pressure && !all(isfinite, column) || return column
    pures = Clapeyron.split_model(m.model.neutralmodel, [[i] for i = 1:solvents])
    known = Dict{Float64,Float64}()
    return map(column, temperature()) do p, T
        (isfinite(p) || !isfinite(T)) && return p
        return get!(known, T) do
            saturation = maximum(pures) do pure
                Float64(first(Clapeyron.saturation_pressure(pure, T)))
            end
            isfinite(saturation) ? max(ATMOSPHERE, saturation) : ATMOSPHERE
        end
    end
end

function ThermophysicalDB.evaluate_near!(
    out::AbstractVector,
    m::ElectrolyteModel,
    property::AbstractString,
    args::Tuple,
    guess::AbstractVector;
    phase::AbstractString = "",
    estimated::Union{Nothing,AbstractVector{Bool}} = nothing,
)
    estimated === nothing || fill!(estimated, false)
    return solution_values!(out, m, property, args, guess, phase)
end

function solution_values!(out, m::ElectrolyteModel, property, args, guess, phase)
    f, conditions, of_component, _ = solution_spec(m, property)
    expected = length(ThermophysicalDB.model_args(m, property))
    length(args) == expected && all(c -> length(c) == length(out), args) || throw(
        DimensionMismatch(
            "$(repr(property)) takes $expected conditions of $(length(out)) values, got $(map(length, args))",
        ),
    )
    clapeyron_phase(phase) in (:liquid, :stable) || return fill!(out, NaN)
    k = length(conditions)
    z = args[(k+1):(k+length(m.system.keys))]
    component = of_component ? last(args) : nothing
    guess = f === solution_pressure ? guess : nothing
    return solution_loop!(out, f, m, args[1:k], z, component, guess)
end

# A function of its own, compiled for the function of the property.
function solution_loop!(
    out,
    f::F,
    m,
    conditions::Tuple,
    z::Tuple,
    component,
    guess,
) where {F}
    states = Dict{Vector{Float64},Any}()
    nan = convert(eltype(out), NaN)
    for i in eachindex(out)
        at = map(c -> c[i], conditions)
        x = Float64[c[i] for c in z]
        out[i] = try
            if component !== nothing
                f(states, m, at..., x, component[i])
            elseif guess !== nothing
                f(states, m, at..., x; guess = guess[i])
            else
                f(states, m, at..., x)
            end
        catch err
            numerical_failure(err) ? nan : rethrow()
        end
    end
    return out
end

ThermophysicalDB.evaluate!(
    out::AbstractVector,
    m::ElectrolyteModel,
    property::AbstractString,
    args::Tuple;
    phase::AbstractString = "",
) = solution_values!(out, m, property, args, nothing, phase)

function ThermophysicalDB.evaluate(
    m::ElectrolyteModel,
    property::AbstractString,
    args...;
    phase::AbstractString = "",
)
    out = Vector{Float64}(undef, 1)
    return only(ThermophysicalDB.evaluate!(out, m, property, map(a -> [a], args); phase))
end

ThermophysicalDB.model_label(m::ElectrolyteModel) =
    m.constructor isa Type || m.constructor isa Function ? string(nameof(m.constructor)) :
    string(nameof(typeof(m.model)))

# ---- the parameters ------------------------------------------------------------------------------

neutral_params(m::ElectrolyteModel) = m.model.neutralmodel.params

# The parameter of the energy of a pair: the `k` that the equation mixes with (ePC-SAFT), or the energy.
pair_kind(m::ElectrolyteModel) =
    hasproperty(neutral_params(m), :k) && neutral_params(m).k isa Clapeyron.PairParam ? :k :
    :epsilon

name_text(name) = replace(name, r"[^\p{L}\p{N}]+" => "_")
pair_symbol(kind, a, b) = Symbol(kind, '_', name_text(a), '_', name_text(b))

species(s::ElectrolyteSystem) = [s.solvents; s.ions]

# The pairs of each solvent and each of `ions` (positions among the ions).
function solvent_ion_parameters(m::ElectrolyteModel, ions = eachindex(m.system.ions))
    names, kind, n = species(m.system), pair_kind(m), length(m.system.solvents)
    return [
        IonParameter(pair_symbol(kind, names[i], names[n+j]), kind, i, n + j) for i = 1:n
        for j in ions
    ]
end

# The pairs of the cation and the anion of each of `salts` (positions among the salts).
function salt_parameters(m::ElectrolyteModel, salts = eachindex(m.system.salts))
    s = m.system
    names, kind, n = species(s), pair_kind(m), length(s.solvents)
    found = IonParameter[]
    for k in salts
        ions = findall(!iszero, s.stoichiometry[:, k])
        for c in ions, a in ions
            s.charges[c] > 0 > s.charges[a] || continue
            p = IonParameter(pair_symbol(kind, names[n+c], names[n+a]), kind, n + c, n + a)
            any(q -> q.name === p.name, found) || push!(found, p)
        end
    end
    return found
end

function diameter_parameters(m::ElectrolyteModel)
    n = length(m.system.solvents)
    return [
        IonParameter(Symbol(:sigma_, name_text(name)), :sigma, n + i, n + i) for
        (i, name) in enumerate(m.system.ions)
    ]
end

all_ion_parameters(m::ElectrolyteModel) =
    [salt_parameters(m); solvent_ion_parameters(m); diameter_parameters(m)]

function ion_value(m::ElectrolyteModel, p::IonParameter)
    x = Float64(getproperty(neutral_params(m), p.kind).values[p.i, p.j])
    return p.kind === :sigma ? x / DEFAULT_FACTORS.sigma : x
end

# (initial, lower, upper). An energy is free from zero, which is no dispersion between the two.
const ENERGY_SCALE = 500.0        # K, the least upper bound of an energy
function ion_spec(m::ElectrolyteModel, p::IonParameter)
    x = ion_value(m, p)
    p.kind === :k && return (x, x - 1, x + 1)
    p.kind === :sigma && return around(x, 0.25)
    return (x, 0.0, max(4x, ENERGY_SCALE))
end

# The value set in the parameters of the neutral model. The diameters of the pairs are the mean of those
# of the two (Lorentz) but for a value of the files, so they move by half of the change.
function set_ion!(params, p::IonParameter, x)
    values = getproperty(params, p.kind).values
    if p.kind === :sigma
        change = x * DEFAULT_FACTORS.sigma - values[p.i, p.i]
        for j in axes(values, 2)
            j == p.i && continue
            values[p.i, j] += change / 2
            values[j, p.i] = values[p.i, j]
        end
        values[p.i, p.i] += change
    else
        values[p.i, p.j] = x
        values[p.j, p.i] = x
    end
    return params
end

# A copy of the model with the parameters `θ`, of their element type. Only the neutral model has
# parameters of the fit.
function with_ions(m::ElectrolyteModel, parameters, θ::AbstractVector)
    T = eltype(θ)
    neutral = m.model.neutralmodel
    neutral = T === Float64 ? deepcopy(neutral) : Clapeyron.promote_model(T, neutral)
    foreach((p, x) -> set_ion!(neutral.params, p, x), parameters, θ)
    model = m.model
    W = wrapper_of(typeof(model))
    fields = map(fieldnames(typeof(model))) do f
        f === :neutralmodel ? neutral : getfield(model, f)
    end
    return ElectrolyteModel(W(fields...), m.constructor, m.system, m.options)
end

(r::ElectrolyteRecipe)(p::NamedTuple) =
    with_ions(r.template, r.parameters, collect(promote(values(p)...)))

ThermophysicalDB.differentiation_hint(r::ElectrolyteRecipe) =
    carries_duals(r.template.model.neutralmodel) ? :forward : :finite

function ThermophysicalDB.FitProblem(
    data::FitData,
    m::ElectrolyteModel,
    parameters::NamedTuple;
    fixed = (),
    kwargs...,
)
    known = all_ion_parameters(m)
    chosen = map(collect(keys(parameters))) do name
        k = findfirst(p -> p.name === name, known)
        k === nothing && throw(
            ArgumentError(
                "$(repr(name)) is not a parameter of the ions; the model has $(join((p.name for p in known), ", "))",
            ),
        )
        known[k]
    end
    space = ParameterSpace(; fixed, parameters...)
    return FitProblem(data, ElectrolyteRecipe(m, chosen), space; kwargs...)
end

ThermophysicalDB.plan_problem(
    data::FitData,
    m::ElectrolyteModel,
    specs::NamedTuple;
    kwargs...,
) = FitProblem(data, m, specs; kwargs...)

ThermophysicalDB.default_parameters(m::ElectrolyteModel; kwargs...) = (;
    parameters = (; (p.name => ion_spec(m, p) for p in salt_parameters(m))...),
    fixed = (),
)

function ThermophysicalDB.parameter_catalogue(m::ElectrolyteModel)
    defaults = Set(p.name for p in salt_parameters(m))
    fitted = get(m.options, :fitted_ions, ())
    entries = map(all_ion_parameters(m)) do p
        origin =
            p.name in fitted ? :ions : origin_of(getproperty(neutral_params(m), p.kind))
        catalogue_entry(p.name, :residual, ion_spec(m, p), p.name in defaults, origin)
    end
    return ThermophysicalDB.ParameterCatalogue(
        string(
            ThermophysicalDB.model_label(m),
            " of ",
            join(ThermophysicalDB.model_components(m), " + "),
        ),
        entries,
    )
end

ThermophysicalDB.plan_catalogue(m::ElectrolyteModel) =
    ThermophysicalDB.parameter_catalogue(m).entries

function ThermophysicalDB.plan_submodels(m::ElectrolyteModel)
    ion = m.model.ionmodel
    found = [
        :neutralmodel => string(nameof(typeof(m.model.neutralmodel))),
        :ionmodel => string(nameof(typeof(ion))),
    ]
    hasproperty(ion, :RSPmodel) &&
        push!(found, :RSPmodel => string(nameof(typeof(ion.RSPmodel))))
    return found
end

# ---- the plan and the fit in stages --------------------------------------------------------------

const ELECTROLYTE_KEYWORDS = (
    :idealmodel,
    :neutralmodel,
    :ionmodel,
    :RSPmodel,
    :ideal_userlocations,
    :neutralmodel_userlocations,
    :ionmodel_userlocations,
    :RSPmodel_userlocations,
    :assoc_options,
    :reference_state,
    :verbose,
)

# The model of the salts that have data in `source`, its points and the positions of those salts. With the
# names of the ions the model has only those salts; a salt that the user names stays, with its values.
function electrolyte_start(source, eos, components, ions, submodels)
    compounds = library(source isa ThermophysicalDB.Database ? source : nothing)
    system =
        ions === nothing ?
        ThermophysicalDB.electrolyte_system(compounds, components; known = CLAPEYRON_IONS) :
        ThermophysicalDB.electrolyte_system(
            compounds,
            components,
            ions;
            known = CLAPEYRON_IONS,
            measured = archive_keys(source),
        )
    n = length(system.solvents)
    measured = collect(eachindex(system.salts))
    if source isa ThermophysicalDB.Database
        source = ThermophysicalDB.solution_points(source, system)
        found = ThermophysicalDB.measured_salts(source, system)
        isempty(found) && throw(
            ArgumentError(
                "the source has no points of $(join(system.salts, ", ")) in $(join(system.solvents, " + "))",
            ),
        )
        ions === nothing || (system = ThermophysicalDB.with_salts(system, found))
        measured = findall(in(found), system.keys[(n+1):end])
    end
    return ElectrolyteModel(eos, system, compounds, :pubchem, submodels), source, measured
end

# The InChIKeys of the compounds of a database, `nothing` for another source.
archive_keys(source) = nothing
function archive_keys(db::ThermophysicalDB.Database)
    found = Set{String}()
    for member in db.members
        union!(found, ThermophysicalDB.member_dataset(member).compounds.key)
    end
    return found
end

# The parameters of a stage: the ions that the salts tell apart, or the pairs of the salts.
function stage_parameters(m::ElectrolyteModel, stage::Symbol, measured)
    s = m.system
    stage === :salts && return salt_parameters(m, measured)
    stage === :ions || throw(
        ArgumentError(
            "`stage` is :ions (the pairs of the solvent and an ion) or :salts (the pairs of a cation and an anion), got $(repr(stage))",
        ),
    )
    ions = ThermophysicalDB.separable_ions(s.stoichiometry[:, measured], s.charges)
    return solvent_ion_parameters(m, ions)
end

function split_electrolyte(kwargs)
    submodels = (; (k => v for (k, v) in pairs(kwargs) if k in ELECTROLYTE_KEYWORDS)...)
    rest = (; (k => v for (k, v) in pairs(kwargs) if !(k in ELECTROLYTE_KEYWORDS))...)
    return submodels, rest
end

function electrolyte_plan(source, eos, components, ions; stage::Symbol = :salts, kwargs...)
    submodels, rest = split_electrolyte(kwargs)
    model, points, measured = electrolyte_start(source, eos, components, ions, submodels)
    if !haskey(rest, :free) && !haskey(rest, :parameters)
        free = Tuple(p.name for p in stage_parameters(model, stage, measured))
        isempty(free) && throw(
            ArgumentError(
                "the data have no salts that share ions, so the ions cannot be told apart: use `stage = :salts`, or `free`",
            ),
        )
        rest = merge(rest, (; free))
    end
    return ThermophysicalDB.fit_plan(points, model; rest...)
end

function electrolyte_fit(
    source,
    eos,
    components,
    ions;
    stages::Symbol = :auto,
    joint::Bool = false,
    kwargs...,
)
    stages in (:auto, :ions_then_salts, :together) || throw(
        ArgumentError(
            "`stages` of an electrolyte is :auto, :ions_then_salts or :together, got $(repr(stages))",
        ),
    )
    chosen = haskey(kwargs, :free) || haskey(kwargs, :parameters)
    solver = (; (k => v for (k, v) in pairs(kwargs) if k in STAGE_KEYWORDS)...)
    options = (; (k => v for (k, v) in pairs(kwargs) if !(k in STAGE_KEYWORDS))...)
    if stages === :together || chosen
        joint && throw(ArgumentError("`joint` goes with the fit in stages"))
        plan = electrolyte_plan(source, eos, components, ions; options...)
        return ThermophysicalDB.fit_model(plan; solver...)
    end
    submodels, rest = split_electrolyte(options)
    model, points, measured = electrolyte_start(source, eos, components, ions, submodels)
    run(m, parameters) = ThermophysicalDB.fit_model(
        ThermophysicalDB.fit_plan(
            points,
            m;
            rest...,
            free = Tuple(p.name for p in parameters),
        );
        solver...,
    )
    first_stage = stage_parameters(model, :ions, measured)
    isempty(first_stage) &&
        stages === :ions_then_salts &&
        throw(ArgumentError("the data have no salts that share ions: use `stages = :auto`"))
    of_ions = nothing
    if !isempty(first_stage)
        of_ions = run(model, first_stage)
        model = with_fitted(of_ions.model, first_stage)
    end
    second = stage_parameters(model, :salts, measured)
    of_salts = run(model, second)
    together = nothing
    if joint && of_ions !== nothing
        together = run(of_salts.model, [first_stage; second])
    end
    return (; ions = of_ions, salts = of_salts, joint = together)
end

# The model with the mark of the parameters that a stage fitted, for the plan of the next one.
with_fitted(m::ElectrolyteModel, parameters) = ElectrolyteModel(
    m.model,
    m.constructor,
    m.system,
    merge(m.options, (; fitted_ions = Tuple(p.name for p in parameters))),
)

ThermophysicalDB.fit_plan(
    source,
    eos::Union{Type{<:Clapeyron.EoSModel},Function},
    solvents::AbstractVector{<:AbstractString},
    ions::AbstractVector{<:AbstractString};
    kwargs...,
) = electrolyte_plan(source, eos, solvents, ions; kwargs...)

ThermophysicalDB.fit_model(
    source,
    eos::Union{Type{<:Clapeyron.EoSModel},Function},
    solvents::AbstractVector{<:AbstractString},
    ions::AbstractVector{<:AbstractString};
    kwargs...,
) = electrolyte_fit(source, eos, solvents, ions; kwargs...)
