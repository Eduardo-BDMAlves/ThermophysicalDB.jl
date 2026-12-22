# A fluid without an equation of state in Clapeyron, as the start of `fit_helmholtz`, and the
# ancillary equations of a fitted equation.
#
# The ancillary equations (saturation pressure and densities against the temperature) only start the
# solvers of Clapeyron, but those of a new fluid have to come from somewhere: before the fit, from the
# corresponding states of the critical point and the acentric factor; after it, from the saturation
# line of the fitted equation.

# The exponents of `1 - T / Tc`: the vapor pressure in the form of Wagner, `ln(p/pc) = Tc/T sum(...)`,
# and `ln(rho/rhoc) = sum(...)` for the two densities.
const ANCILLARY_P = [1.0, 1.5, 2.5, 5.0]
const ANCILLARY_RHOL = [1 / 3, 2 / 3, 1.0, 5 / 3, 3.0]
const ANCILLARY_RHOV = [1 / 3, 2 / 3, 1.0, 2.0, 4.0, 7.0]

# The ancillary equation through `value` (relative to `reducing`) at the temperatures `T`.
function fitted_ancillary(type, T, value, Tc, reducing, exponents, using_tau_r)
    A = [(1 - Ti / Tc)^e for Ti in T, e in exponents]
    y = log.(value ./ reducing)
    using_tau_r && (y .*= T ./ Tc)
    return JSONDict(
        "type" => type,
        "n" => qr(A, ColumnNorm()) \ y,
        "t" => exponents,
        "T_r" => Tc,
        "reducing_value" => reducing,
        "using_tau_r" => using_tau_r,
    )
end

fitted_ancillaries(T, p, rhol, rhov, Tc, pc, rhoc) = JSONDict(
    "pS" => fitted_ancillary("pL", T, p, Tc, pc, ANCILLARY_P, true),
    "rhoL" => fitted_ancillary("rhoL", T, rhol, Tc, rhoc, ANCILLARY_RHOL, false),
    "rhoV" => fitted_ancillary("rhoV", T, rhov, Tc, rhoc, ANCILLARY_RHOV, false),
)

# The saturation line of the corresponding states at the temperatures `T`: the vapor pressure of Lee
# and Kesler (AIChE J. 21, 510, 1975), the liquid density of the critical point and the acentric
# factor (Reid, Prausnitz and Sherwood, The Properties of Gases and Liquids, 1977), and the vapor
# density at that pressure from the compressibility factor of Peng and Robinson, corrected to the
# critical one of the fluid as the temperature approaches the critical temperature.
function corresponding_states_line(name, T, Tc, pc, rhoc, w, Mw, R)
    f0(x) = 5.92714 - 6.09648 / x - 1.28862 * log(x) + 0.169347 * x^6
    f1(x) = 15.2518 - 15.6875 / x - 13.4721 * log(x) + 0.43577 * x^6
    p = [pc * exp(f0(t / Tc) + w * f1(t / Tc)) for t in T]
    rhol = map(T) do t
        θ = 1 - t / Tc
        rhoc * (1 + 0.85θ + (1.6916 + 0.984w) * cbrt(θ))
    end
    cubic = Clapeyron.PR(
        [name];
        userlocations = (Tc = [Tc], Pc = [pc], Mw = [Mw], acentricfactor = [w]),
        idealmodel = Clapeyron.BasicIdeal,
    )
    Zc = pc / (rhoc * R * Tc)
    rhov = map(T, p) do t, ps
        ps_pr, _, vv = Clapeyron.saturation_pressure(cubic, t)
        ps / (ps_pr * vv) * (1 + (0.3074 / Zc - 1) * (t / Tc)^8)
    end
    return p, rhol, rhov
end

function template_ideal(ideal, Tc, rhoc)
    if ideal === nothing
        # c_p0 = 4 R
        return [
            JSONDict("type" => "IdealGasHelmholtzLead", "a1" => 0.0, "a2" => 0.0),
            JSONDict("type" => "IdealGasHelmholtzLogTau", "a" => 3.0),
        ]
    end
    ideal isa Clapeyron.IdealModel || throw(
        ArgumentError(
            "`ideal` is an ideal-gas model of Clapeyron, such as `ReidIdeal([name])`, got $(typeof(ideal))",
        ),
    )
    length(ideal) == 1 || throw(ArgumentError("`ideal` is the model of one fluid"))
    return Clapeyron.idealmodel_to_json_data(ideal; Tr = Tc, Vr = 1 / rhoc)
end

function ThermophysicalDB.helmholtz_template(
    name::AbstractString;
    critical,
    molar_mass::Real,
    acentric::Real,
    ideal = nothing,
    structure::Union{Symbol,ThermophysicalDB.HelmholtzTerms} = :propane_lemmon2009,
    triple_temperature::Union{Nothing,Real} = nothing,
    gas_constant::Real = 8.31446261815324,
)
    c = critical_values(critical, molar_mass)
    any(isnothing, values(c)) && throw(
        ArgumentError(
            "a new fluid needs the three critical constants, `critical = (T = K, p = Pa, rho = mol/m3)`",
        ),
    )
    all(x -> isfinite(x) && x > 0, (c.T, c.p, c.rho, molar_mass, gas_constant)) || throw(
        ArgumentError(
            "the critical constants, the molar mass and the gas constant are positive",
        ),
    )
    Tc, pc, rhoc = Float64(c.T), Float64(c.p), Float64(c.rho)
    terms = structure isa Symbol ? ThermophysicalDB.HelmholtzTerms(structure) : structure
    T = collect(range(0.45Tc, 0.995Tc; length = 60))
    line =
        corresponding_states_line(name, T, Tc, pc, rhoc, acentric, molar_mass, gas_constant)
    eos = JSONDict(
        "alpha0" => template_ideal(ideal, Tc, rhoc),
        "alphar" => JSONDict[],
        "STATES" => JSONDict("reducing" => state_json(; T = Tc, rhomolar = rhoc)),
        "molar_mass" => molar_mass / 1000,
        "gas_constant" => gas_constant,
        "acentric" => acentric,
        "BibTeX_EOS" => "",
    )
    triple_temperature === nothing || (eos["Ttriple"] = triple_temperature)
    document = JSONDict(
        "INFO" => JSONDict("NAME" => String(name)),
        "EOS" => [eos],
        "STATES" =>
            JSONDict("critical" => state_json(; T = Tc, p = pc, rhomolar = rhoc)),
        "ANCILLARIES" => fitted_ancillaries(T, line..., Tc, pc, rhoc),
    )
    return ThermophysicalDB.helmholtz_fluid(
        terms,
        Clapeyron.SingleFluid(JSON.json(document)),
    )
end

# The fluid with the ancillary equations of its own saturation line, from the triple point (or 0.4 Tc)
# to the critical point; the same fluid when the equation has no saturation line on most of it.
const ANCILLARY_POINTS = 60

function with_own_ancillaries(fluid::Clapeyron.SingleFluid)
    pr = fluid.properties
    Tc, pc, rhoc = pr.Tc, pr.Pc, pr.rhoc
    all(x -> isfinite(x) && x > 0, (Tc, pc, rhoc)) || return fluid
    lowest = 0 < pr.Ttp < 0.9Tc ? pr.Ttp : 0.4Tc
    states = [
        (T, eos_saturation(fluid, T)) for
        T in range(lowest, 0.998Tc; length = ANCILLARY_POINTS)
    ]
    filter!(s -> s[2] !== nothing && s[2][3] < rhoc < s[2][2] && s[2][1] < pc, states)
    2 * length(states) >= ANCILLARY_POINTS || return fluid
    column(k) = [s[2][k] for s in states]
    data = fitted_ancillaries(first.(states), column(1), column(2), column(3), Tc, pc, rhoc)
    # Clapeyron reads the ancillary equations with the names of the fields as symbols
    parsed = JSON.parse(JSON.json(data); dicttype = Dict{Symbol,Any})
    ancillaries = Clapeyron._parse_ancillaries(copy(fluid.components), parsed)
    return Clapeyron.SingleFluid(
        copy(fluid.components),
        deepcopy(fluid.properties),
        ancillaries,
        deepcopy(fluid.ideal),
        deepcopy(fluid.residual),
        copy(fluid.references),
    )
end
