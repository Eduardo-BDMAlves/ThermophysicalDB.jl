# Electrolyte solutions: an `ElectrolyteModel` has the solvents and the salts of the data as its
# components, and the equation of Clapeyron the solvents and the ions.

const ElectrolyteModel = ThermophysicalDB.ElectrolyteModel
const ElectrolyteRecipe = ThermophysicalDB.ElectrolyteRecipe
const ElectrolyteSystem = ThermophysicalDB.ElectrolyteSystem
const IonParameter = ThermophysicalDB.IonParameter
const SaltCrystals = ThermophysicalDB.SaltCrystals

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

const CRYSTAL_KEYWORDS = (:solid, :solid_userlocations, :hydrates)

function ElectrolyteModel(eos, system::ElectrolyteSystem, compounds, molar_mass, options)
    eos === Clapeyron.MeanIonicApproach && throw(
        ArgumentError(
            "MeanIonicApproach is another way to write the composition of an electrolyte model and has no parameters: fit its equation, such as ePCSAFT, and wrap the result",
        ),
    )
    crystals = salt_crystals(
        system;
        (k => v for (k, v) in pairs(options) if k in CRYSTAL_KEYWORDS)...,
    )
    kwargs = (; (k => v for (k, v) in pairs(options) if !(k in CRYSTAL_KEYWORDS))...)
    haskey(kwargs, :idealmodel) ||
        haskey(kwargs, :ideal_userlocations) ||
        (kwargs = merge(kwargs, (; idealmodel = solution_ideal(system))))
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
    return ElectrolyteModel(model, eos, system, NamedTuple(options), crystals)
end

# The heat capacity of an ideal gas of the ion: 5R/2 of an atom and 4R of a rigid molecule.
function ion_heat_capacity(inchi)
    formula = first(eachsplit(inchi, '/'))
    atom =
        match(r"^[A-Z][a-z]?$", formula) !== nothing ||
        (formula in ("ClH", "BrH", "HI", "FH") && occursin("/p-1", inchi))
    return (atom ? 5 / 2 : 4) * Clapeyron.R̄
end

# `ReidIdeal` with the coefficients of Clapeyron for the solvents, which has none of the ions; `BasicIdeal` when it does
# not have those of a solvent.
function solution_ideal(s::ElectrolyteSystem)
    solvents = try
        Clapeyron.ReidIdeal(s.solvents).params
    catch err
        err isa InterruptException && rethrow()
        return Clapeyron.BasicIdeal
    end
    ions = ion_heat_capacity.(s.inchis)
    of(name) = [getproperty(solvents, name).values; zeros(length(ions))]
    a = [solvents.a.values; ions]
    table = (; a, b = of(:b), c = of(:c), d = of(:d), e = of(:e))
    return Clapeyron.ReidIdeal([s.solvents; s.ions]; userlocations = table)
end

# The position of water among the solvents, `nothing` without it.
const WATER_KEY = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
water_position(s::ElectrolyteSystem) =
    findfirst(==(WATER_KEY), @view s.keys[1:length(s.solvents)])

function salt_crystals(
    s::ElectrolyteSystem;
    solid = nothing,
    solid_userlocations = nothing,
    hydrates = (),
)
    if solid === nothing
        solid_userlocations === nothing && isempty(hydrates) || throw(
            ArgumentError("`solid_userlocations` and `hydrates` go with `solid = SolidKs`"),
        )
        return nothing
    end
    solid === Clapeyron.SolidKs || throw(
        ArgumentError(
            "the crystals of salts are `solid = SolidKs`, got $(repr(solid)); `solid_userlocations` gives their values",
        ),
    )
    water_position(s) === nothing && throw(
        ArgumentError(
            "the reference of the crystals of salts is water, which is not among the solvents $(join(s.solvents, ", "))",
        ),
    )
    n = length(s.salts)
    water = zeros(Int, n)
    for (name, molecules) in hydrates
        k = findfirst(==(name), s.salts)
        k === nothing && throw(
            ArgumentError("$(repr(name)) is not one of the salts: $(join(s.salts, ", "))"),
        )
        water[k] = molecules
    end
    any(>(0), water) &&
        length(s.solvents) > 1 &&
        throw(ArgumentError("`hydrates` is for solutions in water alone"))
    if solid_userlocations !== nothing
        given = solid_userlocations
        given isa NamedTuple && all(k -> haskey(given, k), (:Gform, :Hform)) || throw(
            ArgumentError(
                "`solid_userlocations` is a table `(; Gform, Hform, Tref)` with a value for each salt",
            ),
        )
        Tref = get(given, :Tref, fill(CRYSTAL_TEMPERATURE, n))
        length(given.Gform) == length(given.Hform) == length(Tref) == n || throw(
            DimensionMismatch("`solid_userlocations` needs $n values of each parameter"),
        )
        return SaltCrystals(
            Vector{Float64}(given.Gform),
            Vector{Float64}(given.Hform),
            Vector{Float64}(Tref),
            water,
        )
    end
    known = [w == 0 ? file_crystal(name) : nothing for (name, w) in zip(s.salts, water)]
    of(k, default) = [c === nothing ? default : c[k] for c in known]
    return SaltCrystals(of(1, NaN), of(2, NaN), of(3, CRYSTAL_TEMPERATURE), water)
end

const CRYSTAL_TEMPERATURE = 298.15

# The values of Clapeyron for the crystal of a salt, which its file calls `sodium.chloride`; `nothing` without them.
function file_crystal(name)
    names = ["Gform", "Hform", "Tref"]
    params = Clapeyron.getparams(
        [replace(name, ' ' => '.')],
        ["solids/formation.csv"];
        ignore_missing_singleparams = ["Mw"; names],
    )
    all(k -> haskey(params, k) && !params[k].ismissingvalues[1], names) || return nothing
    return map(k -> Float64(params[k].values[1]), Tuple(names))
end

# `SolidKs` with a reference that Clapeyron can calculate: with its trace of 1e-30 of a second solvent that associates,
# the equation has no volume (Clapeyron 0.6.32).
struct SolutionCrystals <: Clapeyron.SolidKsModel
    components::Vector{String}
    params::Clapeyron.SolidKsParam
    references::Vector{String}
end
SolutionCrystals(solid::Clapeyron.SolidKs) =
    SolutionCrystals(solid.components, solid.params, solid.references)

const SOLVENT_TRACE = 1.0e-12

# Water with a trace of the other solvents and of the ions.
function dilute_water(water::Int, solvents::Int, ions::Int)
    x = [fill(SOLVENT_TRACE, solvents); fill(ION_TRACE, ions)]
    x[water] = 1.0
    return x
end

function Clapeyron.sle_μ_ref(::SolutionCrystals, fluid::Clapeyron.ESElectrolyteModel, p, T)
    solvents = count(iszero, fluid.charge)
    x = dilute_water(Clapeyron.find_water_indx(fluid), solvents, length(fluid) - solvents)
    x ./= sum(x)
    return Clapeyron.chemical_potential(fluid, p, T, x; phase = :liquid) .-
           Clapeyron.Rgas(fluid) * T .* log.(x)
end

"""
    CompositeModel(m::ElectrolyteModel)

The equation of a solution with the crystals of its salts (those with values), for `sle_solubility` and the other
functions of Clapeyron.
"""
function Clapeyron.CompositeModel(m::ElectrolyteModel)
    crystals = m.crystals
    crystals === nothing &&
        throw(ArgumentError("the model has no crystals: give `solid = SolidKs`"))
    s = m.system
    fluid = primal_solution(m)
    known = findall(k -> ThermophysicalDB.has_crystal(crystals, k), eachindex(s.salts))
    primal(values) = Float64[Clapeyron.primalval(values[k]) for k in known]
    solid = Clapeyron.SolidKs(
        s.salts[known];
        userlocations = (;
            Gform = primal(crystals.Gform),
            Hform = primal(crystals.Hform),
            Tref = crystals.Tref[known],
        ),
    )
    names = Clapeyron.component_list(fluid)
    n = length(s.solvents)
    mapping = map(known) do k
        parts = [
            (names[n+i], s.stoichiometry[i, k]) for
            i in eachindex(s.ions) if s.stoichiometry[i, k] > 0
        ]
        crystals.water[k] > 0 &&
            pushfirst!(parts, (names[water_position(s)::Int], crystals.water[k]))
        Tuple(parts) => (s.salts[k], 1)
    end
    return Clapeyron.CompositeModel(names; mapping, fluid, solid = SolutionCrystals(solid))
end

# The equation in plain numbers.
primal_solution(m::ElectrolyteModel) =
    eltype(m.model) === Float64 ? m.model : Clapeyron.Solvers.primalval(m.model)

# The molar mass of a salt is that of its ions.
function ThermophysicalDB.component_masses(m::ElectrolyteModel)
    Mw = Float64.(m.model.neutralmodel.params.Mw.values)
    n = length(ThermophysicalDB.model_components(m))
    masses =
        [sum(ion_amounts(m.system, [i == k ? 1.0 : 0.0 for i = 1:n]) .* Mw) for k = 1:n]
    return all(M -> isfinite(M) && M > 0, masses) ? masses : nothing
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

const ATMOSPHERE = 101325.0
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
# per mole of the solvents and the formulas of the salts, as the data
solution_molar_volume(states, m, p, T, z) =
    liquid_volume(m.model, p, T, ion_amounts(m.system, z)) / sum(z)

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

# With several solvents Clapeyron solves the bubble point, with the ions only in the liquid. The derivatives in the
# parameters come from one step of Newton in ln p on the equality of the chemical potentials weighted by the vapour: by
# Gibbs and Duhem, the change of the composition of the vapour does not count.
function solution_bubble(states, m, T, z; guess = NaN)
    length(m.system.solvents) == 1 && return solution_pressure(states, m, T, z; guess)
    n = ion_amounts(m.system, z)
    x = n ./ sum(n)
    solvents = length(m.system.solvents)
    primal = get!(() -> primal_solution(m), states, [1.0])
    ions = primal.components[(solvents+1):end]
    nan = convert(eltype(m.model), NaN)
    p, _, _, y = solved_bubble(primal, T, x, ions, guess)
    isfinite(p) && p > 0 || return nan
    vapour = get!(states, [2.0]) do
        only(Clapeyron.split_model(m.model.neutralmodel, [collect(1:solvents)]))
    end
    w = y[1:solvents]
    RT = Clapeyron.Rgas(m.model) * T
    VL = liquid_volume(m.model, p, T, x)
    VV = Clapeyron.volume(vapour, p, T, w; phase = :vapour)
    muL = Clapeyron.VT_chemical_potential_res(m.model, VL, T, x)
    muV = Clapeyron.VT_chemical_potential_res(vapour, VV, T, w)
    F = sum(eachindex(w)) do i
        iszero(w[i]) && return zero(VL)
        w[i] * ((muL[i] - muV[i]) / RT + log(x[i] * VV / (w[i] * VL)))
    end
    # the vapour of a wrong solution is the liquid again
    abs(Clapeyron.primalval(F)) < BUBBLE_TOLERANCE && VV > 2VL || return nan
    return p * exp(F * RT / (p * (VV - VL)))
end

const BUBBLE_TOLERANCE = 1.0e-4

# The bubble point from the start of Clapeyron, from the measured value, and from an ideal vapour when that fails.
function solved_bubble(model, T, x, ions, guess)
    fail = (NaN, NaN, NaN, x)
    starts = isfinite(guess) && guess > 0 ? (nothing, guess, NaN) : (nothing, NaN)
    for start in starts
        found = try
            options = if start === nothing
                (;)
            else
                p0, y0 = ideal_vapour(model, T, x, length(ions))
                (; p0 = isnan(start) ? p0 : start, y0)
            end
            method = Clapeyron.FugBubblePressure(; nonvolatiles = ions, options...)
            Clapeyron.bubble_pressure(model, T, x, method)
        catch err
            numerical_failure(err) || rethrow()
            fail
        end
        isfinite(first(found)) && return found
    end
    return fail
end

# The pressure and the composition of an ideal vapour over the solution: the fugacities of the solvents in the liquid,
# `x RT / V exp(μ_res / RT)`, which hardly depend on the pressure. The salt can move them far from the law of Raoult.
function ideal_vapour(model, T, x, ions)
    solvents = length(x) - ions
    RT = Clapeyron.Rgas(model) * T
    V = liquid_volume(model, ATMOSPHERE, T, x)
    mu = Clapeyron.VT_chemical_potential_res(model, V, T, x)
    fugacity = [x[i] * RT / V * exp(mu[i] / RT) for i = 1:solvents]
    return sum(fugacity), [fugacity ./ sum(fugacity); zeros(ions)]
end

# The boiling temperature of a solution at the pressure `p`: the temperature of that vapour pressure, by the secant
# in ln p and 1/T, which are almost linear. The derivatives in the parameters come from one step of Newton with
# the slope of the last two temperatures.
const TEMPERATURE_STEPS = 20
function solution_boiling(states, m, p, z; guess = NaN)
    nan = convert(eltype(m.model), NaN)
    isfinite(p) && p > 0 || return nan
    primal = get!(() -> primal_electrolyte(m), states, [3.0])
    plain = get!(() -> Dict{Vector{Float64},Any}(), states, [4.0])
    excess(T) =
        log(Clapeyron.primalval(solution_bubble(plain, primal, T, z; guess = p)) / p)
    T0 = isfinite(guess) && guess > 0 ? Float64(guess) : solvent_boiling(primal, p, z)
    f0 = excess(T0)
    T1 = 1.001 * T0
    f1 = excess(T1)
    for _ = 1:TEMPERATURE_STEPS
        slope = (f1 - f0) / (1 / T1 - 1 / T0)
        isfinite(slope) && slope < 0 || return nan
        if abs(f1) < 1.0e-9
            f = log(solution_bubble(states, m, T1, z; guess = p) / p)
            return inv(1 / T1 - f / slope)
        end
        step = clamp(-f1 / slope, -0.1 / T1, 0.1 / T1)
        T0, f0 = T1, f1
        T1 = inv(1 / T1 + step)
        f1 = excess(T1)
    end
    return nan
end

# The mean of the boiling temperatures of the solvents, the start of a point without a measured one.
function solvent_boiling(m, p, z)
    n = length(m.system.solvents)
    pures = Clapeyron.split_model(m.model.neutralmodel, [[i] for i = 1:n])
    T = [Float64(first(Clapeyron.saturation_temperature(pure, p))) for pure in pures]
    x = @view z[1:n]
    return sum(x .* T) / sum(x)
end

# The mole fractions of the solvents in the vapour of a solution at its bubble point `(T, p)`. Clapeyron gives them;
# with the parameters of a fit, the equality of the chemical potentials is repeated from them until the derivatives stay
# too (the vapour hardly changes its own coefficients, so a few times are enough).
const VAPOUR_STEPS = 30
function solution_vapour(states, m, T, p, z)
    solvents = length(m.system.solvents)
    n = ion_amounts(m.system, z)
    x = n ./ sum(n)
    isfinite(T) && isfinite(p) || return fill(T * p, solvents)
    # (these two are in `states` after the bubble point)
    primal, vapour = states[[1.0]], states[[2.0]]
    ions = primal.components[(solvents+1):end]
    y = last(solved_bubble(primal, Clapeyron.primalval(T), x, ions, Clapeyron.primalval(p)))
    RT = Clapeyron.Rgas(m.model) * T
    VL = liquid_volume(m.model, p, T, x)
    muL = Clapeyron.VT_chemical_potential_res(m.model, VL, T, x)
    w = y[1:solvents] .* one(muL[1])
    for _ = 1:VAPOUR_STEPS
        VV = Clapeyron.volume(vapour, p, T, w; phase = :vapour)
        muV = Clapeyron.VT_chemical_potential_res(vapour, VV, T, w)
        next = [x[i] * VV / VL * exp((muL[i] - muV[i]) / RT) for i in eachindex(w)]
        next ./= sum(next)
        change = maximum(i -> largest_part(next[i] - w[i]), eachindex(w))
        w = next
        change < 1.0e-9 && break
    end
    return w
end

largest_part(x::Real) = abs(x)
largest_part(x::ForwardDiff.Dual) =
    max(largest_part(ForwardDiff.value(x)), maximum(largest_part, ForwardDiff.partials(x)))

# The mole fraction of one solvent in the vapour, at a temperature or at a pressure. The points of one state
# (a mole fraction for each solvent) share it.
function vapour_fraction(states, m, T, z, component)
    k = Int(component)
    k <= length(m.system.solvents) || return convert(eltype(m.model), NaN)
    return get!(states, [5.0; T; z]) do
        solution_vapour(states, m, T, solution_bubble(states, m, T, z), z)
    end[k]
end
function boiling_vapour_fraction(states, m, p, z, component)
    k = Int(component)
    k <= length(m.system.solvents) || return convert(eltype(m.model), NaN)
    return get!(states, [6.0; p; z]) do
        solution_vapour(states, m, solution_boiling(states, m, p, z), p, z)
    end[k]
end

# ---- heat capacities and speed of sound ----------------------------------------------------------

solution_sound(states, m, p, T, z) =
    Clapeyron.speed_of_sound(m.model, p, T, ion_amounts(m.system, z); phase = :liquid)

total_heat_capacity(m, p, T, n) =
    Clapeyron.isobaric_heat_capacity(m.model, p, T, n; phase = :liquid)

# per mole of the solvents and the formulas of the salts, as the data
solution_heat_capacity(states, m, p, T, z) =
    total_heat_capacity(m, p, T, ion_amounts(m.system, z)) / sum(z)

function solution_specific_heat(states, m, p, T, z)
    n = ion_amounts(m.system, z)
    return total_heat_capacity(m, p, T, n) /
           Clapeyron.molecular_weight(m.model.neutralmodel, n)
end

const CALORIC_PROPERTIES = (
    "Speed of sound",
    "Molar heat capacity at constant pressure",
    "Specific heat capacity at constant pressure",
)
has_caloric(m::ElectrolyteModel) = !(m.model.idealmodel isa Clapeyron.BasicIdealModel)

# ---- the solubility of the salts -----------------------------------------------------------------

# The composition of the solution with the mole fraction `x` of the salt `k`, whose other components are `solvent`.
function saturated_solution(solvent, position::Int, x)
    z = similar(solvent, promote_type(eltype(solvent), typeof(x)))
    z .= (1 - x) .* solvent
    z[position] = x
    return z
end

# The product of the activities of the ions, and of the water of a hydrate, of a solution, against the reference of
# `SolidKs`: the ions at infinite dilution in water. In logarithm.
function log_ion_product(states, m, p, T, z, k::Int)
    s = m.system
    solvents = length(s.solvents)
    water = water_position(s)::Int
    n = ion_amounts(s, z)
    mu, v = liquid_state(m.model, p, T, n)
    mu0, v0 = get!(states, [p, T]) do
        liquid_state(m.model, p, T, dilute_water(water, solvents, length(s.ions)))
    end
    total = sum(n)
    activity(i) = log(n[i] / total) + mu[i] - mu0[i] + v0 - v
    product = sum(eachindex(s.ions)) do i
        nu = s.stoichiometry[i, k]
        nu == 0 ? zero(v) : nu * activity(solvents + i)
    end
    hydration = m.crystals.water[k]
    return hydration == 0 ? product : product + hydration * activity(water)
end

function log_solubility_product(m, T, k::Int)
    c = m.crystals
    return -(c.Gform[k] / c.Tref[k] + c.Hform[k] * (1 / T - 1 / c.Tref[k])) /
           Clapeyron.Rgas(m.model)
end

# The mole fraction of a salt (its formula) in the solution saturated with its crystal. Clapeyron solves it, and the
# derivatives in the parameters come from one step of Newton on the condition of equilibrium.
function salt_solubility(states, m, p, T, z, component)
    s = m.system
    position = Int(component)
    k = position - length(s.solvents)
    nan = convert(solution_eltype(m), NaN)
    k in eachindex(s.salts) && ThermophysicalDB.has_crystal(m.crystals, k) || return nan
    solvent = [q == position ? 0.0 : Float64(x) for (q, x) in enumerate(z)]
    # another salt in the solvent is not known to Clapeyron's function, which moves the ions of the solute
    all(iszero, @view solvent[(length(s.solvents)+1):end]) && sum(solvent) > 0 || return nan
    solvent ./= sum(solvent)
    # Clapeyron finds no solution with a component of zero amount
    for q in eachindex(solvent)
        (q == position || !iszero(solvent[q])) && continue
        solvent[q] = q <= length(s.solvents) ? SOLVENT_TRACE : ION_TRACE
    end
    composite = get!(() -> Clapeyron.CompositeModel(m), states, [3.0])
    plain, plain_states = get!(states, [4.0]) do
        (primal_electrolyte(m), Dict{Vector{Float64},Any}())
    end
    lnK = log_solubility_product(plain, T, k)
    distance(x) =
        log_ion_product(
            plain_states,
            plain,
            p,
            T,
            saturated_solution(solvent, position, x),
            k,
        ) - lnK
    start = solubility_start(distance)
    isfinite(start) || return nan
    x = try
        solution = Clapeyron.sle_solubility(
            composite,
            p,
            T,
            ion_amounts(s, solvent);
            solute = [s.salts[k]],
            x0 = [log10(start / (1 - start))],
        )
        formula_fraction(s, solution, k)
    catch err
        numerical_failure(err) || rethrow()
        NaN
    end
    0 < x < 1 && abs(distance(x)) < SOLID_TOLERANCE || return nan
    F =
        log_ion_product(states, m, p, T, saturated_solution(solvent, position, x), k) -
        log_solubility_product(m, T, k)
    h = SOLUBILITY_STEP * x
    slope = (distance(x + h) - distance(x - h)) / 2h
    # a product that decreases is on the wrong side of the limit of stability of the solution
    isfinite(slope) && slope > 0 || return nan
    return x - F / slope
end
const SOLUBILITY_STEP = 1.0e-4

# The mean saturation ratio of a solution with the crystal of the salt `component`: the root of order ν (its ions) of
# the product of their activities over the solubility product. It is 1 at equilibrium, whatever the other salts.
function saturation_ratio(states, m, p, T, z, component)
    s = m.system
    k = Int(component) - length(s.solvents)
    k in eachindex(s.salts) && ThermophysicalDB.has_crystal(m.crystals, k) ||
        return convert(solution_eltype(m), NaN)
    distance = log_ion_product(states, m, p, T, z, k) - log_solubility_product(m, T, k)
    return exp(distance / sum(@view s.stoichiometry[:, k]))
end

# Where the solver of Clapeyron starts: between the last unsaturated solution of a grid and the first saturated one, by
# interpolation in ln x. `NaN` when the grid has no such pair: the solver of Clapeyron may then never return.
const SOLUBILITY_GRID = exp10.(range(-7, log10(0.5); length = 16))
function solubility_start(distance::F) where {F}
    low, below = NaN, NaN
    for x in SOLUBILITY_GRID
        value = distance(x)
        isfinite(value) || return NaN
        value < 0 || return low * (x / low)^(below / (below - value))
        low, below = x, value
    end
    return NaN
end

# The mole fraction of the formula of the salt `k` in a solution of solvents and ions.
function formula_fraction(s::ElectrolyteSystem, x, k::Int)
    i = findfirst(>(0), @view s.stoichiometry[:, k])::Int
    salt = x[length(s.solvents)+i] / s.stoichiometry[i, k]
    return salt / (salt + sum(@view x[1:length(s.solvents)]))
end

solution_eltype(m::ElectrolyteModel) =
    m.crystals === nothing ? eltype(m.model) :
    promote_type(eltype(m.model), eltype(m.crystals.Gform))

function primal_electrolyte(m::ElectrolyteModel)
    c = m.crystals
    plain =
        c === nothing ? nothing :
        SaltCrystals(
            Float64.(Clapeyron.primalval.(c.Gform)),
            Float64.(Clapeyron.primalval.(c.Hform)),
            c.Tref,
            c.water,
        )
    return ElectrolyteModel(primal_solution(m), m.constructor, m.system, m.options, plain)
end

# The starts of the crystals without values, from the measured solubilities: the logarithm of the product of the
# activities is linear in 1/T.
const CRYSTAL_RANGE = 5.0        # K, the least range of temperature that gives an enthalpy
function with_measured_crystals(m::ElectrolyteModel, source)
    c = m.crystals
    c === nothing && return m
    unknown = findall(k -> !ThermophysicalDB.has_crystal(c, k), eachindex(m.system.salts))
    isempty(unknown) && return m
    view = ThermophysicalDB.solution_points(
        source,
        m.system,
        collect(String, ThermophysicalDB.SOLUBILITY_SCALES),
    )
    isempty(view) && return m
    data = try
        ThermophysicalDB.fit_data(view, m; split = nothing)
    catch err
        err isa ArgumentError || rethrow()
        return m
    end
    solvents = length(m.system.solvents)
    states = Dict{Vector{Float64},Any}()
    Gform, Hform = copy(c.Gform), copy(c.Hform)
    for k in unknown
        inverse, product = Float64[], Float64[]
        for g in data.groups
            g.property in CRYSTAL_PROPERTIES || continue
            p, T = g.conditions[1], g.conditions[2]
            component = last(g.conditions)
            z = g.conditions[3:(2+length(m.system.keys))]
            for i in eachindex(g.y)
                component[i] == solvents + k || continue
                solution = Float64[column[i] for column in z]
                g.property == SOLUBILITY &&
                    (solution = saturated_solution(solution, solvents + k, g.y[i]))
                value = log_ion_product(states, m, p[i], T[i], solution, k)
                isfinite(value) || continue
                push!(inverse, 1 / T[i])
                push!(product, value)
            end
        end
        isempty(product) && continue
        R, T0 = Clapeyron.Rgas(m.model), c.Tref[k]
        T_low, T_high = 1 / maximum(inverse), 1 / minimum(inverse)
        if T_high - T_low >= CRYSTAL_RANGE
            A, B = linear_regression(product, ones(length(inverse)), inverse .- 1 / T0)
            Gform[k], Hform[k] = -A * R * T0, -B * R
        else
            Gform[k], Hform[k] = -sum(product) / length(product) * R * T0, 0.0
        end
    end
    crystals = SaltCrystals(Gform, Hform, c.Tref, c.water)
    started = Tuple(k for k in unknown if ThermophysicalDB.has_crystal(crystals, k))
    options = merge(m.options, (; started_crystals = started))
    return ElectrolyteModel(m.model, m.constructor, m.system, options, crystals)
end

const VAPOUR_AT_TEMPERATURE = COMPOSITION_PROPERTIES[1][1]
const VAPOUR_AT_PRESSURE = COMPOSITION_PROPERTIES[2][1]
const VAPOUR_FRACTIONS = (VAPOUR_AT_TEMPERATURE, VAPOUR_AT_PRESSURE)

# What each property takes: the function, its conditions before the composition, whether it is of one
# component, whether it needs a single solvent, and its unit.
const SOLUTION_REGISTRY = Dict(
    "Mass density" => (solution_density, (:pressure, :temperature), false, false),
    "Specific volume" => (solution_volume, (:pressure, :temperature), false, false),
    "Molar volume" => (solution_molar_volume, (:pressure, :temperature), false, false),
    "Mean ionic activity coefficient" =>
        (mean_activity_coefficient, (:pressure, :temperature), true, false),
    "Osmotic coefficient" => (osmotic, (:pressure, :temperature), false, true),
    "(Relative) activity" => (solvent_activity, (:pressure, :temperature), true, true),
    "Bubble pressure" => (solution_bubble, (:temperature,), false, false),
    "Bubble temperature" => (solution_boiling, (:pressure,), false, false),
    VAPOUR_AT_TEMPERATURE => (vapour_fraction, (:temperature,), true, false),
    VAPOUR_AT_PRESSURE => (boiling_vapour_fraction, (:pressure,), true, false),
    "Speed of sound" => (solution_sound, (:pressure, :temperature), false, false),
    "Molar heat capacity at constant pressure" =>
        (solution_heat_capacity, (:pressure, :temperature), false, false),
    "Specific heat capacity at constant pressure" =>
        (solution_specific_heat, (:pressure, :temperature), false, false),
    SOLUBILITY => (salt_solubility, (:pressure, :temperature), true, false),
    SATURATION => (saturation_ratio, (:pressure, :temperature), true, false),
)
const SOLUTION_VAPOUR = "Vapor or sublimation pressure"
const SOLUTION_BOILING = "Boiling temperature at pressure P"
# the names of the archive for the bubble points
const SOLUTION_BUBBLE =
    Dict(SOLUTION_VAPOUR => "Bubble pressure", SOLUTION_BOILING => "Bubble temperature")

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
    property in CRYSTAL_PROPERTIES &&
        m.crystals === nothing &&
        throw(
            ArgumentError("the solubility of a salt needs its crystal: `solid = SolidKs`"),
        )
    property in CALORIC_PROPERTIES &&
        !has_caloric(m) &&
        throw(
            ArgumentError(
                "$(repr(property)) needs the ideal gas term of the solvents: give `idealmodel`",
            ),
        )
    return spec
end

function ThermophysicalDB.supports_property(m::ElectrolyteModel, property::AbstractString)
    property = get(SOLUTION_BUBBLE, property, property)
    # (the vapour of a single solvent has nothing to compare)
    several = length(m.system.solvents) > 1
    property in VAPOUR_FRACTIONS && return several
    property == ThermophysicalDB.MOLE_FRACTION && several && return true
    property in CRYSTAL_PROPERTIES && return m.crystals !== nothing
    property in ThermophysicalDB.SOLUBILITY_SCALES && return m.crystals !== nothing
    property in CALORIC_PROPERTIES && !has_caloric(m) && return false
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
    property in ThermophysicalDB.SOLUBILITY_SCALES && return nothing
    ThermophysicalDB.supports_property(m, property) || return nothing
    clapeyron_phase(composition_phase) in (:liquid, :stable) || return nothing
    return get(SOLUTION_BUBBLE, property, String(property))
end

function ThermophysicalDB.mixture_property(
    m::ElectrolyteModel,
    property::AbstractString,
    composition_phase::AbstractString,
    phase::AbstractString,
    has_temperature::Bool,
    has_pressure::Bool,
)
    if property == ThermophysicalDB.MOLE_FRACTION && clapeyron_phase(phase) === :vapour
        length(m.system.solvents) > 1 && clapeyron_phase(composition_phase) === :liquid ||
            return nothing
        return has_temperature ? VAPOUR_AT_TEMPERATURE :
               has_pressure ? VAPOUR_AT_PRESSURE : nothing
    end
    # a density of the vapour or of the crystal is not one of the solution
    haskey(SOLUTION_BUBBLE, property) ||
        clapeyron_phase(phase) in (:liquid, :stable) ||
        return nothing
    return ThermophysicalDB.mixture_property(m, property, composition_phase)
end

# The activities are measured at the vapour pressure or at that of the air, often without saying it, and
# hardly depend on it: such a point takes the atmospheric pressure, or the vapour pressure of the solvent
# above its boiling point. A mean coefficient is of a salt and an activity of the solvent.
const ACTIVITY_PROPERTIES =
    ("Mean ionic activity coefficient", "Osmotic coefficient", "(Relative) activity")
function ThermophysicalDB.adapt_condition(
    m::ElectrolyteModel,
    property::AbstractString,
    name::Symbol,
    column,
    temperature,
)
    if property in VAPOUR_FRACTIONS && name === :component
        return [c <= length(m.system.solvents) ? c : NaN for c in column]
    end
    property in ACTIVITY_PROPERTIES || property in CRYSTAL_PROPERTIES || return column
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
    clapeyron_phase(phase) in (:liquid, :stable) ||
        property in VAPOUR_FRACTIONS ||
        return fill!(out, NaN)
    k = length(conditions)
    z = args[(k+1):(k+length(m.system.keys))]
    component = of_component ? last(args) : nothing
    guess = f in (solution_bubble, solution_boiling) ? guess : nothing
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

# The pairs of the solvents, for the vapor pressures of a mixture of them.
function solvent_parameters(m::ElectrolyteModel)
    names, kind = m.system.solvents, pair_kind(m)
    n = length(names)
    return [
        IonParameter(pair_symbol(kind, names[i], names[j]), kind, i, j) for i = 1:n for
        j = (i+1):n
    ]
end

# The values of the crystals of `salts` (positions among the salts), of those that have them.
function crystal_parameters(m::ElectrolyteModel, salts = eachindex(m.system.salts))
    m.crystals === nothing && return IonParameter[]
    return [
        IonParameter(Symbol(kind, '_', name_text(m.system.salts[k])), kind, k, k) for
        k in salts if ThermophysicalDB.has_crystal(m.crystals, k) for
        kind in (:Gform, :Hform)
    ]
end

all_ion_parameters(m::ElectrolyteModel) = [
    salt_parameters(m)
    solvent_ion_parameters(m)
    solvent_parameters(m)
    diameter_parameters(m)
    crystal_parameters(m)
]
default_ion_parameters(m::ElectrolyteModel) = [salt_parameters(m); crystal_parameters(m)]

is_crystal(p::IonParameter) = p.kind in (:Gform, :Hform)

function ion_value(m::ElectrolyteModel, p::IonParameter)
    is_crystal(p) && return Float64(getproperty(m.crystals, p.kind)[p.i])
    x = Float64(getproperty(neutral_params(m), p.kind).values[p.i, p.j])
    return p.kind === :sigma ? x / DEFAULT_FACTORS.sigma : x
end

# (initial, lower, upper). An energy is free from zero, which is no dispersion between the two.
# J/mol, on each side of the start of a crystal: a factor of about 1.8e5 in the solubility product at 298 K, and the
# enthalpy, which moves more, since it follows the other parameters.
const GIBBS_SPAN = 3.0e4
const ENTHALPY_SPAN = 1.0e5
const ENERGY_SCALE = 1000.0       # K, the least upper bound of an energy
function ion_spec(m::ElectrolyteModel, p::IonParameter)
    x = ion_value(m, p)
    p.kind === :Gform && return (x, x - GIBBS_SPAN, x + GIBBS_SPAN)
    p.kind === :Hform && return (x, x - ENTHALPY_SPAN, x + ENTHALPY_SPAN)
    p.kind === :k && return (x, x - 2, x + 2)
    p.kind === :sigma && return around(x, diameter_spread(SPREAD))
    return (x, 0.0, max(8x, ENERGY_SCALE))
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
    crystals = m.crystals
    if any(is_crystal, parameters)
        crystals = SaltCrystals(
            T.(crystals.Gform),
            T.(crystals.Hform),
            crystals.Tref,
            crystals.water,
        )
    end
    for (p, x) in zip(parameters, θ)
        is_crystal(p) ? (getproperty(crystals, p.kind)[p.i] = x) :
        set_ion!(neutral.params, p, x)
    end
    model = m.model
    W = wrapper_of(typeof(model))
    fields = map(fieldnames(typeof(model))) do f
        f === :neutralmodel ? neutral : getfield(model, f)
    end
    return ElectrolyteModel(W(fields...), m.constructor, m.system, m.options, crystals)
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
    parameters = (; (p.name => ion_spec(m, p) for p in default_ion_parameters(m))...),
    fixed = (),
)

function ThermophysicalDB.parameter_catalogue(m::ElectrolyteModel)
    defaults = Set(p.name for p in default_ion_parameters(m))
    fitted = get(m.options, :fitted_ions, ())
    started = get(m.options, :started_crystals, ())
    entries = map(all_ion_parameters(m)) do p
        origin =
            p.name in fitted ? :ions :
            !is_crystal(p) ? origin_of(getproperty(neutral_params(m), p.kind)) :
            p.i in started ? :regression :
            haskey(m.options, :solid_userlocations) ? :given : :clapeyron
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
    m.crystals === nothing || push!(found, :solid => "SolidKs")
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
    CRYSTAL_KEYWORDS...,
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
        properties = collect(String, ThermophysicalDB.SOLUTION_PROPERTIES)
        # (the model leaves out those that it does not give)
        append!(properties, keys(ThermophysicalDB.RELATIVE_PROPERTIES))
        haskey(submodels, :solid) && append!(properties, ThermophysicalDB.SOLUBILITY_SCALES)
        n > 1 && push!(properties, ThermophysicalDB.MOLE_FRACTION)
        unique!(properties)
        source = ThermophysicalDB.solution_points(source, system, properties)
        found = ThermophysicalDB.measured_salts(source, system)
        isempty(found) && throw(
            ArgumentError(
                "the source has no points of $(join(system.salts, ", ")) in $(join(system.solvents, " + "))",
            ),
        )
        ions === nothing || (system = ThermophysicalDB.with_salts(system, found))
        measured = findall(in(found), system.keys[(n+1):end])
    end
    model = ElectrolyteModel(eos, system, compounds, :pubchem, submodels)
    return with_measured_crystals(model, source), source, measured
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
    crystals = crystal_parameters(m, measured)
    stage === :salts && return [salt_parameters(m, measured); crystals]
    stage === :ions || throw(
        ArgumentError(
            "`stage` is :ions (the pairs of the solvent and an ion) or :salts (the pairs of a cation and an anion), got $(repr(stage))",
        ),
    )
    ions = ThermophysicalDB.separable_ions(s.stoichiometry[:, measured], s.charges)
    pairs_ = solvent_ion_parameters(m, ions)
    # the crystals follow the activities of either stage
    return isempty(pairs_) ? pairs_ : [pairs_; crystals]
end

function split_electrolyte(kwargs)
    submodels = (; (k => v for (k, v) in pairs(kwargs) if k in ELECTROLYTE_KEYWORDS)...)
    rest = (; (k => v for (k, v) in pairs(kwargs) if !(k in ELECTROLYTE_KEYWORDS))...)
    return submodels, rest
end

function electrolyte_plan(source, eos, components, ions; stage::Symbol = :salts, kwargs...)
    submodels, rest = split_electrolyte(kwargs)
    ThermophysicalDB.log_step("building the model")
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
    ThermophysicalDB.log_step("building the model")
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
    parts = isempty(first_stage) ? 1 : 2 + joint
    isempty(first_stage) &&
        stages === :ions_then_salts &&
        throw(ArgumentError("the data have no salts that share ions: use `stages = :auto`"))
    of_ions = nothing
    if !isempty(first_stage)
        ThermophysicalDB.log_part(1, parts, "the ions with the solvent and each other")
        of_ions = run(model, first_stage)
        model = with_fitted(of_ions.model, first_stage)
    end
    second = stage_parameters(model, :salts, measured)
    parts > 1 && ThermophysicalDB.log_part(2, parts, "the pair of ions of each salt")
    of_salts = run(model, second)
    together = nothing
    if joint && of_ions !== nothing
        ThermophysicalDB.log_part(3, parts, "the parameters of both together")
        together = run(of_salts.model, unique(p -> p.name, [first_stage; second]))
    end
    return (; ions = of_ions, salts = of_salts, joint = together)
end

# The model with the mark of the parameters that a stage fitted, for the plan of the next one.
with_fitted(m::ElectrolyteModel, parameters) = ElectrolyteModel(
    m.model,
    m.constructor,
    m.system,
    merge(m.options, (; fitted_ions = Tuple(p.name for p in parameters))),
    m.crystals,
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
    log = :normal,
    kwargs...,
) = ThermophysicalDB.with_fit_log(log) do l
    electrolyte_fit(source, eos, solvents, ions; log = l, kwargs...)
end
