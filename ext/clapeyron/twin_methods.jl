# The methods that Clapeyron 0.6.31 defines on the concrete types of the models that have twins
# (`twins.jl`), for the twins: a twin is a subtype of the abstract type, so these do not match it.
# Each one is the body of Clapeyron (file and line in the comment), unchanged. The list comes from
# a scan of the methods of Clapeyron whose signature names one of those concrete types; the
# methods of the construction of a model (`default_locations`, `transform_params`, ...) are not
# here, since a twin is always made from a model that Clapeyron built.

const C = Clapeyron
twin(name::Symbol) = TWIN_OF[wrapper_of(getfield(Clapeyron, name))]

# the superancillary equations of the saturation of a pure cubic (cubic/PR/PR.jl:200, RK/RK.jl:202,
# vdW/vdW.jl:214)
for (name, prefix) in ((:PR, :PR), (:RK, :RK), (:vdW, :vdW))
    T = twin(name)
    p, vl, vv = Symbol(prefix, :_p), Symbol(prefix, :_vl), Symbol(prefix, :_vv)
    @eval C.SuperAncillaries.data(::$T, ::typeof(C.saturation_pressure)) =
        (C.$p, C.$vl, C.$vv), true
    @eval C.SuperAncillaries.saturation_pressure(
        model::$T,
        T,
        method::C.SuperAncSaturation,
    ) = C.cubic_superanc_saturation_pressure(model, T, method.data)
    @eval C.SuperAncillaries.saturation_temperature(
        model::$T,
        p,
        method::C.SuperAncSaturation,
    ) = C.cubic_superanc_saturation_temperature(model, p, method.data)
end

# The start of the critical point of the CPA and of KU (SAFT/CPA/CPA.jl:265, cubic/KU/KU.jl:337) from
# the model of the values: `crit_pure` of these two passes it to the solver, which wants numbers and
# then takes the derivatives by the implicit function theorem.
for name in (:CPA, :KU)
    @eval C.x0_crit_pure(model::$(twin(name)){<:ForwardDiff.Dual}, z) =
        C.x0_crit_pure(C.primalval(model), C.primalval(z))
end

# the coefficients of the alpha functions of Soave type (alphas/PRAlpha.jl:46, soave.jl:61,
# soave2019.jl:53, MT.jl:50, PatelTeja.jl:45)
C.α_m(model, ::twin(:PRAlpha)) = (0.37464, 1.54226, -0.26992)
C.α_m(model::C.RKModel, ::twin(:SoaveAlpha)) = (0.480, 1.574, -0.176)
C.α_m(model::C.PRModel, ::twin(:SoaveAlpha)) = (0.37464, 1.54226, -0.26992)
C.α_m(model::C.vdWModel, ::twin(:SoaveAlpha)) = (0.4998, 1.5928, 0.19563, 0.025)
C.α_m(model::C.PRModel, ::twin(:Soave2019Alpha)) = (0.3919, 1.4996, -0.2721, 0.1063)
C.α_m(model::C.RKModel, ::twin(:Soave2019Alpha)) = (0.4810, 1.5963, -0.2963, 0.1223)
C.α_m(model::C.PRModel, ::twin(:MTAlpha)) =
    (0.384401, 1.52276, -0.213808, 0.034616, -0.001976)
C.α_m(model::C.vdWModel, ::twin(:MTAlpha)) = (0.483798, 1.643232, -0.288718, 0.066013)
C.α_m(model, ::twin(:PatelTejaAlpha)) = (0.452413, 1.30982, -0.295937)

# the alpha function of Yang, Frotscher and Richter (cubic/YFR.jl:90)
@inline function C.α_m(model::C.YFRModel, alpha_model::twin(:YFRAlpha), i)
    Tc = model.params.Tc.values[i]
    Pc = model.params.Pc.values[i]
    Vc = model.params.Vc.values[i]
    Zc = Vc * Pc / (C.Rgas(model) * Tc)
    ω = alpha_model.params.acentricfactor.values[i]
    return 2.779200 * Zc + 5.208803 * Zc * ω−0.314477
end

# the translation of Péneloux (translation/Peneloux.jl:76)
function C.recombine_translation!(
    model::C.CubicModel,
    translation_model::twin(:PenelouxTranslation),
)
    c = translation_model.params.v_shift
    C.translation!(c, model, translation_model)
    return translation_model
end

function C.translation!(c, model::C.PRModel, translation_model::twin(:PenelouxTranslation))
    Tc = model.params.Tc.values
    Pc = model.params.Pc.values
    Vc = translation_model.params.Vc.values
    for i in C.@comps
        Tci = Tc[i]
        Pci = Pc[i]
        RT = Tci * C.R̄
        Zc = Pci * Vc[i] / RT
        c[i] = -0.252 * RT / Pci * (1.5448 * Zc - 0.4024)
    end
    return c
end

function C.translation!(c, model::C.RKModel, translation_model::twin(:PenelouxTranslation))
    Tc = model.params.Tc.values
    Pc = model.params.Pc.values
    Vc = translation_model.params.Vc.values
    for i in C.@comps
        Tci = Tc[i]
        Pci = Pc[i]
        RT = Tci * C.R̄
        Zc = Pci * Vc[i] / RT
        c[i] = 0.40768 * RT / Pci * (0.29441 - Zc)
    end
    return c
end

# the k and l of the combining rules of three SAFT variants (SAFT/CKSAFT/CKSAFT.jl:27,
# BACKSAFT/BACKSAFT.jl:27, ogSAFT/ogSAFT.jl:20)
for name in (:CKSAFT, :BACKSAFT, :ogSAFT)
    T = twin(name)
    @eval C.get_k(model::$T) = C.get_k_geomean(model.params.epsilon)
    @eval C.get_l(model::$T) = C.get_k_mean(model.params.sigma)
end

# the hard-sphere diameter of one component in ogSAFT (SAFT/ogSAFT/ogSAFT.jl:105)
function C.d(model::twin(:ogSAFT), V, T, z::C.SingleComp)
    ϵ = only(model.params.epsilon.values)
    σ = only(model.params.sigma.values)
    return C.SA[σ*C.@f(C.f_d, ϵ)]
end

# the volumes of the pure liquids of Wilson (Activity/Wilson/Wilson.jl:157); the element type of
# the result also follows the parameters, which hold dual numbers in a twin
function C.wilson_volume(model::twin(:Wilson), T)
    ZRA = model.params.ZRA.values
    Tc = model.params.Tc.values
    Pc = model.params.Pc.values
    V = zeros(typeof(1.0 * T * oneunit(eltype(Tc)) * oneunit(eltype(ZRA))), length(model))
    for i in C.@comps
        Tci = Tc[i]
        Tri = T / Tci
        V[i] = (C.R̄ * Tci / Pc[i]) * ZRA[i]^(1 + (1 - Tri)^2 / 7)
    end
    return V
end

# The two virial equations of corresponding states (Virial/AbbottVirial/AbbottVirial.jl:72,
# TsonopoulosVirial/TsonopoulosVirial.jl:74): `B Pc / (R Tc) = B0(τ) + ω B1(τ)` with `τ = Tc / T`, and the means
# of the critical constants for the cross terms.
virial_terms(::twin(:AbbottVirial), τ) = (0.083 - 0.422 * τ^1.6, 0.139 - 0.172 * τ^4.2)
virial_terms(::twin(:TsonopoulosVirial), τ) = (
    evalpoly(τ, (0.1445, -0.330, -0.1385, -0.0121)) - 0.000607 * τ^8,
    evalpoly(τ, (0.0637, 0.0, 0.331, -0.423)) - 0.008 * τ^8,
)

function C.second_virial_coefficient_impl(
    model::Union{twin(:AbbottVirial),twin(:TsonopoulosVirial)},
    T,
    z = C.SA[1.0],
)
    Tc, Pc, ω =
        model.params.Tc.values, model.params.Pc.values, model.params.acentricfactor.values
    B = zero(first(Tc) * first(Pc) * first(ω) * T * first(z))
    for i in C.@comps, j = 1:i
        T_ij = i == j ? Tc[i] : sqrt(Tc[i] * Tc[j])
        B0, B1 = virial_terms(model, T_ij / T)
        B_ij = (B0 + (ω[i] + ω[j]) / 2 * B1) * C.R̄ * T_ij / ((Pc[i] + Pc[j]) / 2)
        B += (i == j ? 1 : 2) * z[i] * z[j] * B_ij
    end
    return B / sum(z)
end
