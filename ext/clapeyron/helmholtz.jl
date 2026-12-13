# Conversion between the terms of a residual Helmholtz energy (`HelmholtzTerms`, the object that the
# fits estimate) and the equations of state of Clapeyron.jl (`SingleFluid`, the object that the user
# gets). The fits work on `HelmholtzTerms`; the result is a `SingleFluid`, so every property function of
# Clapeyron (volume, saturation, speed of sound, derivatives, critical point, phase envelopes,
# mixtures with `MultiFluid`) works on it with no extra code.

const EMPIRIC_OTHER_TERMS = (:exp2, :gao_b, :assoc)

# The three families that a fit estimates are covered; the other terms of Clapeyron (double exponential,
# Gao, associating) are kept as they are in a template and are not read into `HelmholtzTerms`.
function unsupported_terms(residual)
    return [
        name for
        name in EMPIRIC_OTHER_TERMS if Clapeyron.active_term(getfield(residual, name))
    ]
end

"""
    HelmholtzTerms(fluid::Clapeyron.SingleFluid)

The polynomial, exponential, Gaussian and non-analytic terms of the residual part of `fluid`. Fluids
with double exponential, Gao or associating terms raise an `ArgumentError` (they are not part of the
terms that a fit estimates).
"""
function ThermophysicalDB.HelmholtzTerms(fluid::Clapeyron.SingleFluid)
    residual = fluid.residual
    extra = unsupported_terms(residual)
    isempty(extra) || throw(
        ArgumentError(
            "the residual part of this fluid has terms that `HelmholtzTerms` does not cover: $(join(extra, ", "))",
        ),
    )
    pe = residual.polexpgauss
    na = residual.na
    return ThermophysicalDB.HelmholtzTerms(;
        n = vcat(pe.n, na.n),
        t = pe.t,
        d = pe.d,
        l = pe.l,
        g = pe.g,
        eta = pe.eta,
        beta = pe.beta,
        gamma = pe.gamma,
        epsilon = pe.epsilon,
        A = na.A,
        B = na.B,
        C = na.C,
        D = na.D,
        a = na.a,
        b = na.b,
        betana = na.beta,
    )
end

"""
    helmholtz_fluid(terms::HelmholtzTerms, template::Clapeyron.SingleFluid) -> SingleFluid

A new `SingleFluid` with the residual terms `terms` and everything else (reducing parameters, ideal
part, ancillary equations, reference state, other residual terms) copied from `template`. The template
is not modified. The coefficients and exponents are stored as `Float64` (the equations of Clapeyron
do not carry other number types).
"""
function ThermophysicalDB.helmholtz_fluid(
    terms::ThermophysicalDB.HelmholtzTerms,
    template::Clapeyron.SingleFluid,
)
    npoly, nexp, ngauss, nna = terms.counts
    nlead = npoly + nexp + ngauss
    f64(x) = convert(Vector{Float64}, x)
    polexpgauss = Clapeyron.PolExpGaussTerm(
        f64(terms.n[1:nlead]),
        f64(terms.t),
        f64(terms.d),
        f64(terms.l),
        f64(terms.g),
        f64(terms.eta),
        f64(terms.beta),
        f64(terms.gamma),
        f64(terms.epsilon),
    )
    nonanalytic = Clapeyron.NonAnalyticTerm(
        f64(terms.A),
        f64(terms.B),
        f64(terms.C),
        f64(terms.D),
        f64(terms.a),
        f64(terms.b),
        f64(terms.betana),
        f64(terms.n[(nlead+1):end]),
    )
    old = template.residual
    residual = Clapeyron.SingleFluidResidualParam(
        polexpgauss,
        deepcopy(old.exp2),
        deepcopy(old.gao_b),
        nonanalytic,
        deepcopy(old.assoc),
    )
    return Clapeyron.SingleFluid(
        copy(template.components),
        deepcopy(template.properties),
        deepcopy(template.ancillaries),
        deepcopy(template.ideal),
        residual,
        copy(template.references),
    )
end
