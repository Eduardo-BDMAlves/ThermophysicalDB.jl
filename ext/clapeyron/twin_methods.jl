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

# The root `x` of `f(x, p) = 0` near `x0`, with the derivatives in `p`. The equation is solved with the values, and two
# steps of Newton with the dual numbers give the derivatives: each step doubles the order that is exact, so two are
# enough for the third. (Clapeyron 0.6.32 gives dual numbers to the solver itself, which stops with an error or
# returns dual numbers inside others.)
function root_with_derivatives(f::F, x0, p) where {F}
    values = C.Solvers.primalval(p)
    root = C.Roots.find_zero(x -> f(x, values), Float64(C.Solvers.primalval(x0)))
    x = root - f(root, p) / ForwardDiff.derivative(y -> f(y, p), root)
    return x - f(x, p) / ForwardDiff.derivative(y -> f(y, p), x)
end

# The third parameter of RKPR from the critical compressibility of each component (cubic/RKPR/RKPR.jl:212)
function C.c_premixing(model::twin(:RKPR))
    Tc, Pc, Vc = model.params.Tc, model.params.Pc, model.params.Vc
    delta = model.params.delta
    for i in C.@comps
        delta.ismissingvalues[i] || continue
        Vc.ismissingvalues[i] &&
            throw(C.MissingException("RKPR: Vc or delta needs to be specified."))
        delta.values[i] = rkpr_delta(Pc.values[i] * Vc.values[i] / (C.R̄ * Tc.values[i]))
    end
    return delta
end

# above the limit the equation has no root, and RKPR is Peng-Robinson
rkpr_delta(Zc) =
    Zc > 0.2897160510687658 ? oftype(Zc, 1 - sqrt(2)) :
    root_with_derivatives(C.__rkpr_f0_δ, 0.41, 1.168 * Zc)

# The effective diameter and energy of SAFT-VRQ Mie, with the Feynman-Hibbs corrections
# (SAFTVRMie/variants/SAFTVRQMie.jl:274-399)
function quantum_pair(model, T, i, j)
    params = model.params
    λa, λr = params.lambda_a.values[i, j], params.lambda_r.values[i, j]
    σ, Mw = params.sigma.values[i, j], params.Mw.values[i, j]
    second = model.fh_order == :fh2
    D = C.ħ^2 / (12 * C.k_B * T * Mw / C.N_A * σ^2)
    return (;
        σ,
        λa,
        λr,
        D,
        second,
        Q = (C.vrq_Q1(λr), C.vrq_Q1(λa), C.vrq_Q2(λr, second), C.vrq_Q2(λa, second)),
    )
end

function quantum_diameter(model, T, i, j)
    (; σ, λa, λr, D, second, Q) = quantum_pair(model, T, i, j)
    return σ * root_with_derivatives(C.vrq_σeff_obj, 1.0, (Q..., D, λr, λa, second))
end

function quantum_energy(model, V, T, z, i, j)
    (; λa, λr, D, second, Q) = quantum_pair(model, T, i, j)
    prefactor = C.Cλ(model, V, T, z, λa, λr)
    p = (Q..., D, λr, λa, prefactor, prefactor, second)
    x = root_with_derivatives(C.vrq_ϵeff_obj, (λr / λa)^(1 / (λr - λa)), p)
    return -model.params.epsilon.values[i, j] * C.vrq_u(x, p)
end

function C.σeff(model::twin(:SAFTVRQMie), V, T, z)
    n = length(model)
    return [quantum_diameter(model, T, max(i, j), min(i, j)) for i = 1:n, j = 1:n]
end
C.σeff(model::twin(:SAFTVRQMie), V, T, z::C.SingleComp) =
    C.SA[quantum_diameter(model, T, 1, 1);;]

function C.ϵeff(model::twin(:SAFTVRQMie), V, T, z)
    n = length(model)
    return [quantum_energy(model, V, T, z, max(i, j), min(i, j)) for i = 1:n, j = 1:n]
end
C.ϵeff(model::twin(:SAFTVRQMie), V, T, z::C.SingleComp) =
    C.SA[quantum_energy(model, V, T, z, 1, 1);;]

# The diameter of the hard sphere is an integral from where its integrand, `exp(-u / T)`, vanishes: the limit needs no
# derivative.
function quantum_hard_sphere(model, V, T, z, i, j, σeff)
    (; σ, λa, λr, D, second, Q) = quantum_pair(model, T, i, j)
    β = model.params.epsilon.values[i, j] / T
    p = (Q..., D, λr, λa, C.Cλ(model, V, T, z, λa, λr), β, second)
    integrand(x, p) = exp(-p[end-1] * C.vrq_u(x, p))
    halley(x, p) = C.Solvers.to_halley(y -> integrand(y, p), x)
    x = σeff / σ
    problem = C.Roots.ZeroProblem(halley, 1.0)
    limit = C.Roots.solve(problem, C.Roots.Halley(), C.Solvers.primalval(p))
    return σ * (x - C.Solvers.integral21(y -> integrand(y, p), limit, x))
end

function C.d(model::twin(:SAFTVRQMie), V, T, z, σeff = C.σeff(model, V, T, z))
    n = length(model)
    pair(i, j) = quantum_hard_sphere(model, V, T, z, i, j, σeff[i, j])
    return [pair(max(i, j), min(i, j)) for i = 1:n, j = 1:n]
end
C.d(model::twin(:SAFTVRQMie), V, T, z::C.SingleComp, σeff = C.σeff(model, V, T, z)) =
    C.SA[quantum_hard_sphere(model, V, T, z, 1, 1, σeff[1, 1]);;]

# The association of the soft-SAFT is called without its data (softSAFT/softSAFT.jl:122), and the matrix that Clapeyron
# then makes (SAFT/association.jl:147) has no place for the derivatives in the parameters; with the data it has.
C.Δ(model::twin(:softSAFT), V, T, z) = C.Δ(model, V, T, z, C.data(model, V, T, z))
