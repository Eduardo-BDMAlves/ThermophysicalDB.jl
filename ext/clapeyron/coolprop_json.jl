# ---- a pure fluid of Clapeyron as the JSON of CoolProp ---------------------------------------------
#
# The inverse of the reader of Clapeyron (`SingleFluid` from a JSON file): every coefficient of the
# ideal and residual parts, the properties and the ancillary equations are written so that Clapeyron
# reads back the same equation. A fitted equation (`fit_helmholtz`) becomes a `MultifluidPure` of a
# multifluid model this way, without depending on how Clapeyron keeps it in memory.

using ThermophysicalDB: JSON

const JSONDict = Dict{String,Any}

# The ideal part. Clapeyron folds several term types into one set of coefficients
# (`SingleFluidIdealParam`); each set is written as the type that it is read from.
function ideal_terms(id::Clapeyron.SingleFluidIdealParam, Tc::Float64)
    terms = JSONDict[]
    a1, a2 = id.a1, id.a2
    if !iszero(id.c1)
        # c1 * tau * log(tau) is read only from a c_p0 term in T^(-1): c_p0 / R = c T^-1 at T0 = Tc
        # gives a1 += -c/Tc, a2 += c/Tc and c1 = -c/Tc, so the lead term takes the difference.
        ctc = -id.c1
        a1 += ctc
        a2 -= ctc
        push!(
            terms,
            JSONDict(
                "type" => "IdealGasHelmholtzCP0PolyT",
                "c" => [ctc * Tc],
                "t" => [-1.0],
                "Tc" => Tc,
                "T0" => Tc,
            ),
        )
    end
    pushfirst!(terms, JSONDict("type" => "IdealGasHelmholtzLead", "a1" => a1, "a2" => a2))
    iszero(id.c0) ||
        push!(terms, JSONDict("type" => "IdealGasHelmholtzLogTau", "a" => id.c0))
    isempty(id.n_gpe) || push!(
        terms,
        JSONDict(
            "type" => "IdealGasHelmholtzPlanckEinsteinGeneralized",
            "n" => copy(id.n_gpe),
            "t" => copy(id.t_gpe),
            "c" => copy(id.c_gpe),
            "d" => copy(id.d_gpe),
        ),
    )
    isempty(id.n_p) || push!(
        terms,
        JSONDict(
            "type" => "IdealGasHelmholtzPower",
            "n" => copy(id.n_p),
            "t" => copy(id.t_p),
        ),
    )
    isempty(id.n_gerg) || push!(
        terms,
        JSONDict(
            "type" => "IdealGasClapeyronJLGerg2008",
            "n" => copy(id.n_gerg),
            "v" => copy(id.v_gerg),
        ),
    )
    iszero(id.R0) ||
        push!(terms, JSONDict("type" => "IdealGasClapeyronJLR0", "R0" => id.R0))
    return terms
end

# The polynomial, exponential and Gaussian terms, kept together by Clapeyron in that order.
function polexpgauss_terms(term)
    terms = JSONDict[]
    k_pol, k_exp, k_gauss = term.iterators
    if !isempty(k_pol)
        push!(
            terms,
            JSONDict(
                "type" => "ResidualHelmholtzPower",
                "n" => term.n[k_pol],
                "t" => term.t[k_pol],
                "d" => term.d[k_pol],
                "l" => zeros(length(k_pol)),
            ),
        )
    end
    if !isempty(k_exp)
        e = (1:length(k_exp))
        push!(
            terms,
            JSONDict(
                "type" => "ResidualHelmholtzExponential",
                "n" => term.n[k_exp],
                "t" => term.t[k_exp],
                "d" => term.d[k_exp],
                "l" => term.l[e],
                "g" => term.g[e],
            ),
        )
    end
    if !isempty(k_gauss)
        push!(
            terms,
            JSONDict(
                "type" => "ResidualHelmholtzGaussian",
                "n" => term.n[k_gauss],
                "t" => term.t[k_gauss],
                "d" => term.d[k_gauss],
                "eta" => copy(term.eta),
                "beta" => copy(term.beta),
                "gamma" => copy(term.gamma),
                "epsilon" => copy(term.epsilon),
            ),
        )
    end
    return terms
end

function residual_terms(res::Clapeyron.SingleFluidResidualParam, name::AbstractString)
    terms = polexpgauss_terms(res.polexpgauss)
    e2 = res.exp2
    isempty(e2.n) || push!(
        terms,
        JSONDict(
            "type" => "ResidualHelmholtzDoubleExponential",
            "n" => copy(e2.n),
            "t" => copy(e2.t),
            "d" => copy(e2.d),
            "gt" => copy(e2.gt),
            "lt" => copy(e2.lt),
            "gd" => copy(e2.gd),
            "ld" => copy(e2.ld),
        ),
    )
    gb = res.gao_b
    isempty(gb.n) || push!(
        terms,
        JSONDict(
            "type" => "ResidualHelmholtzGaoB",
            "n" => copy(gb.n),
            "t" => copy(gb.t),
            "d" => copy(gb.d),
            "eta" => copy(gb.eta),
            "beta" => copy(gb.beta),
            "gamma" => copy(gb.gamma),
            "epsilon" => copy(gb.epsilon),
            "b" => copy(gb.b),
        ),
    )
    na = res.na
    isempty(na.n) || push!(
        terms,
        JSONDict(
            "type" => "ResidualHelmholtzNonAnalytic",
            "A" => copy(na.A),
            "B" => copy(na.B),
            "C" => copy(na.C),
            "D" => copy(na.D),
            "a" => copy(na.a),
            "b" => copy(na.b),
            "beta" => copy(na.beta),
            "n" => copy(na.n),
        ),
    )
    Clapeyron.active_term(res.assoc) && throw(
        ArgumentError(
            "the equation of $(repr(name)) has an associating term, which is not written to the JSON of CoolProp yet",
        ),
    )
    return terms
end

# One ancillary equation: a Chebyshev expansion (a superancillary) or a correlation in the reduced
# temperature.
function ancillary_json(a, kind::Symbol)
    if a.type === :superanc
        cheb = a.superanc
        return [
            JSONDict(
                "xmin" => cheb.range[i],
                "xmax" => cheb.range[i+1],
                "coef" => copy(cheb.coeffs[i]),
            ) for i in eachindex(cheb.coeffs)
        ]
    end
    type = if a.type === :exp
        kind === :p ? "pL" : "rhoL"
    elseif a.type === :noexp
        "rhoLnoexp"
    elseif a.type === :rational
        "rational"
    else
        throw(ArgumentError("an ancillary equation of type $(repr(a.type)) is not written yet"))
    end
    return JSONDict(
        "type" => type,
        "n" => copy(a.n),
        "t" => copy(a.t),
        "T_r" => a.input_r,
        "reducing_value" => a.output_r,
        "using_tau_r" => a.using_input_r,
    )
end

function ancillaries_json(anc)
    f = anc.fluid
    p, pv = f.saturation.data, f.saturation.data2
    rl, rv = f.liquid.data, f.gas.data
    if p.type === :superanc
        (rl.type === :superanc && rv.type === :superanc) || throw(
            ArgumentError(
                "ancillary equations that mix Chebyshev expansions and correlations are not written yet",
            ),
        )
        return JSONDict(
            "jexpansions_p" => ancillary_json(p, :p),
            "jexpansions_rhoL" => ancillary_json(rl, :rho),
            "jexpansions_rhoV" => ancillary_json(rv, :rho),
        )
    end
    out = JSONDict("rhoL" => ancillary_json(rl, :rho), "rhoV" => ancillary_json(rv, :rho))
    if pv === p
        out["pS"] = ancillary_json(p, :p)
    else
        out["pL"] = ancillary_json(p, :p)
        out["pV"] = ancillary_json(pv, :p)
    end
    return out
end

finite_or_nothing(x::Real) = isfinite(x) ? Float64(x) : nothing

function state_json(; T = NaN, p = NaN, rhomolar = NaN)
    out = JSONDict()
    for (k, v) in (("T", T), ("p", p), ("rhomolar", rhomolar))
        x = finite_or_nothing(v)
        x === nothing || (out[k] = x)
    end
    return out
end

"""
    coolprop_json(fluid::Clapeyron.SingleFluid; name = first(fluid.components), source = "") -> String

The equation of state of a pure fluid of Clapeyron in the JSON format of CoolProp (one fluid, with
its `EOS`, `INFO`, `STATES` and `ANCILLARIES`), which Clapeyron reads back as the same equation.
"""
function coolprop_json(
    fluid::Clapeyron.SingleFluid;
    name::AbstractString = first(fluid.components),
    source::AbstractString = "",
)
    pr = fluid.properties
    pr.pseudo_pure && throw(
        ArgumentError(
            "$(repr(name)) is a pseudo-pure fluid, which a multifluid model does not take",
        ),
    )
    critical = state_json(; T = pr.Tc, p = pr.Pc, rhomolar = pr.rhoc)
    isfinite(pr.lb_volume) &&
        pr.lb_volume > 0 &&
        (critical["rhomolar_max"] = 1 / pr.lb_volume)
    states = JSONDict("critical" => critical)
    isfinite(pr.ptp) &&
        (states["triple_vapor"] = state_json(; p = pr.ptp, rhomolar = pr.rhov_tp))
    isfinite(pr.rhol_tp) &&
        (states["triple_liquid"] = state_json(; p = pr.ptp, rhomolar = pr.rhol_tp))
    eos = JSONDict(
        "alpha0" => ideal_terms(fluid.ideal, pr.Tr),
        "alphar" => residual_terms(fluid.residual, name),
        "STATES" => JSONDict("reducing" => state_json(; T = pr.Tr, rhomolar = pr.rhor)),
        "molar_mass" => pr.Mw / 1000,
        "molar_mass_units" => "kg/mol",
        "gas_constant" => pr.Rgas,
        "gas_constant_units" => "J/mol/K",
        "BibTeX_EOS" => isempty(source) ? join(fluid.references, "; ") : String(source),
    )
    isfinite(pr.Ttp) && (eos["Ttriple"] = pr.Ttp)
    isfinite(pr.acentricfactor) && (eos["acentric"] = pr.acentricfactor)
    document = JSONDict(
        "INFO" => JSONDict("NAME" => String(name)),
        "EOS" => [eos],
        "STATES" => states,
        "ANCILLARIES" => ancillaries_json(fluid.ancillaries),
    )
    return JSON.json(document)
end

ThermophysicalDB.MultifluidPure(
    name::AbstractString,
    fluid::Clapeyron.SingleFluid;
    source::AbstractString = "",
) = ThermophysicalDB.MultifluidPure(name, coolprop_json(fluid; name, source); source)

ThermophysicalDB.MultifluidPure(
    name::AbstractString,
    fit::ThermophysicalDB.HelmholtzFit;
    source::AbstractString = "this package, fit_helmholtz",
) = ThermophysicalDB.MultifluidPure(name, fit.fluid; source)
