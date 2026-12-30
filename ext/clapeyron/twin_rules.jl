# Derivatives written by hand for the closed forms of the twins (`twins.jl`) whose parameters carry
# the dual numbers of a fit.
#
# A function of the parameters `p` is evaluated at their values `p₀` (without the outer dual part,
# so its transcendental functions run on numbers, or on the dual numbers of a lower order), and
# the derivative written by hand, also at `p₀`, multiplies the dual part `p - p₀` of each one:
#
#     f(p) = f(p₀) + Σₖ ∂f/∂pₖ(p₀) (pₖ - p₀ₖ)
#
# which is exact in the outer dual part, since that part is of first order. The arithmetic of
# ForwardDiff combines the dual numbers of the fit with those that Clapeyron puts in the volume,
# the temperature and the composition (its own derivatives and the implicit function theorem), and
# a nested dual number of the fit (the Hessian of `NewtonStage`, the third derivative of
# `ChebyshevStage`) has its lower orders in `p₀`, through the same formulas. A parameter that a
# rule does not cover keeps its dual numbers in the formula of Clapeyron. Every rule is tested
# against the derivatives of the same formula through the twin.
#
# The mixing rules MHV1 and HV and the translation of Péneloux are not here: they are algebraic in
# their inputs (the excess Gibbs energy, `a`, `b`, `α`, a logarithm of the covolumes), so a rule
# would do the same arithmetic as the dual numbers; the translation is computed once for each
# model, in `recombine!`.

# `x` without the dual part of tag `F` (the tag of the parameters), wherever that part is: the
# volume or the temperature of Clapeyron may carry a dual number of an outer tag, and the rule is
# written for the parameters alone, so the part of every other tag stays.
dual_value(::Type{F}, x::ForwardDiff.Dual{F}) where {F} = ForwardDiff.value(x)
dual_value(::Type{F}, x::ForwardDiff.Dual{G}) where {F,G} = ForwardDiff.Dual{G}(
    dual_value(F, ForwardDiff.value(x)),
    ForwardDiff.Partials(map(q -> dual_value(F, q), ForwardDiff.partials(x).values)),
)
dual_value(::Type{F}, x) where {F} = x
# the dual part of tag `F` of `x`: a dual number with no value in that tag
dual_part(::Type{F}, x) where {F} = x - dual_value(F, x)

# The rules are on; the tests turn them off to compare them with the dual numbers through the
# formulas of Clapeyron.
const HAND_RULES = Ref(true)

# the tag of the dual numbers of the parameters of a twin
parameter_tag(model) = ForwardDiff.tagtype(eltype(model))

# the cubics with dual numbers in their parameters
const DualCubicTwin =
    Union{(T{<:ForwardDiff.Dual} for T in values(TWIN_OF) if T<:Clapeyron.CubicModel)...}

# ---- the alpha functions ----------------------------------------------------------------------

# α = (1 + m(ω) s)², s = 1 - √(T/Tc), with m a polynomial in ω (alphas/soave.jl:65)
@inline function soave_alpha(F, T, Tci, ωi, coeff)
    Tc₀, ω₀ = dual_value(F, Tci), dual_value(F, ωi)
    r = sqrt(T / Tc₀)
    s = 1 - r
    m = evalpoly(ω₀, coeff)
    dm = evalpoly(ω₀, ntuple(k -> k * coeff[k+1], length(coeff) - 1))
    f = 1 + m * s
    # ∂α/∂ω = 2 f s m'(ω), ∂α/∂Tc = 2 f m ∂s/∂Tc = f m r / Tc
    return f^2 + 2f * s * dm * dual_part(F, ωi) + f * m * r / Tc₀ * dual_part(F, Tci)
end

# m of PR78 (alphas/PR78Alpha.jl:48), and its derivative in ω
@inline pr78_coefficients(ω) =
    ω <= 0.491 ? (0.37464, 1.54226, -0.26992) : (0.379642, 1.487503, -0.164423, -0.016666)

# α = Tr^(N(M - 1)) exp(L (1 - Tr^(N M))) (alphas/Twu.jl:13)
@inline function twu_alpha(F, T, Tci, Mi, Ni, Li)
    Tc₀, M, N, L =
        dual_value(F, Tci), dual_value(F, Mi), dual_value(F, Ni), dual_value(F, Li)
    Tr = T / Tc₀
    lnTr = log(Tr)
    TrNM = Tr^(N * M)
    α = Tr^(N * (M - 1)) * exp(L * (1 - TrNM))
    # the derivatives of ln α
    dL = 1 - TrNM
    dM = N * lnTr * (1 - L * TrNM)
    dN = lnTr * ((M - 1) - L * M * TrNM)
    dTc = -(N * (M - 1) - L * N * M * TrNM) / Tc₀
    return α * (
        1 +
        dL * dual_part(F, Li) +
        dM * dual_part(F, Mi) +
        dN * dual_part(F, Ni) +
        dTc * dual_part(F, Tci)
    )
end

# Clapeyron asks for the alpha of one component at a time (`alpha_function_i`), for a pure
# substance and for a mixture of any size.
for name in (:PRAlpha, :SoaveAlpha, :Soave2019Alpha, :MTAlpha)
    A = twin(name)
    @eval @inline function C.alpha_function_i(
        model::C.CubicModel,
        V,
        T,
        z,
        alpha_model::$A{<:ForwardDiff.Dual},
        i,
    )
        HAND_RULES[] || return invoke(
            C.alpha_function_i,
            Tuple{C.CubicModel,Any,Any,Any,$(supertype(A)),Any},
            model,
            V,
            T,
            z,
            alpha_model,
            i,
        )
        ω = alpha_model.params.acentricfactor.values[i]
        coeff = C.α_m(model, alpha_model)
        return soave_alpha(
            parameter_tag(alpha_model),
            T,
            model.params.Tc.values[i],
            ω,
            coeff,
        )
    end
end

@inline function C.alpha_function_i(
    model::C.PRModel,
    V,
    T,
    z,
    alpha_model::twin(:PR78Alpha){<:ForwardDiff.Dual},
    i,
)
    HAND_RULES[] || return invoke(
        C.alpha_function_i,
        Tuple{C.CubicModel,Any,Any,Any,supertype(twin(:PR78Alpha)),Any},
        model,
        V,
        T,
        z,
        alpha_model,
        i,
    )
    F = parameter_tag(alpha_model)
    ω = alpha_model.params.acentricfactor.values[i]
    coeff = pr78_coefficients(dual_value(F, ω))
    return soave_alpha(F, T, model.params.Tc.values[i], ω, coeff)
end

for name in (:TwuAlpha, :Twu88Alpha)
    A = twin(name)
    @eval @inline function C.alpha_function_i(
        model::C.CubicModel,
        V,
        T,
        z,
        alpha_model::$A{<:ForwardDiff.Dual},
        i,
    )
        HAND_RULES[] || return invoke(
            C.alpha_function_i,
            Tuple{C.CubicModel,Any,Any,Any,$(supertype(A)),Any},
            model,
            V,
            T,
            z,
            alpha_model,
            i,
        )
        p = alpha_model.params
        return twu_alpha(
            parameter_tag(alpha_model),
            T,
            model.params.Tc.values[i],
            p.M.values[i],
            p.N.values[i],
            p.L.values[i],
        )
    end
end

# ---- the mixing rule of van der Waals (mixing/vdW1f.jl) ---------------------------------------
# ā = Σᵢⱼ aᵢⱼ √(αᵢ αⱼ) zᵢ zⱼ / n², with the entries below the diagonal of `a` (those that
# Clapeyron reads): ∂ā/∂aᵢⱼ = 2 √(αᵢ αⱼ) zᵢ zⱼ / n² (i > j), αᵢ zᵢ² / n² on the diagonal, and
# ∂ā/∂αᵢ = Σⱼ aᵢⱼ √(αⱼ/αᵢ) zᵢ zⱼ / n². The covolume `b̄` is linear in `b`: the formula of Clapeyron.
function C.mixing_rule(
    model::DualCubicTwin,
    V,
    T,
    z,
    mixing_model::C.vdW1fRuleModel,
    α,
    a,
    b,
)
    HAND_RULES[] || return invoke(
        C.mixing_rule,
        Tuple{C.CubicModel,Any,Any,Any,C.vdW1fRuleModel,Any,Any,Any},
        model,
        V,
        T,
        z,
        mixing_model,
        α,
        a,
        b,
    )
    F = parameter_tag(model)
    n = sum(z)
    invn2 = (one(n) / n)^2
    k = length(z)
    ā₀ = zero(Base.promote_eltype(z, α, dual_value(F, first(a))))
    ā = zero(Base.promote_eltype(a, z, α))
    b̄ = zero(Base.promote_eltype(b, z))
    for i = 1:k
        zi = z[i]
        αi₀ = dual_value(F, α[i])
        aii₀ = dual_value(F, a[i, i])
        b̄ += b[i, i] * zi^2
        w = αi₀ * zi^2
        ā₀ += aii₀ * w
        # the part of αᵢ: Σⱼ aᵢⱼ √(αⱼ/αᵢ) zᵢ zⱼ
        dαi = aii₀ * zi^2
        ā += w * dual_part(F, a[i, i])
        for j = 1:k
            j == i && continue
            aij₀ = dual_value(F, i > j ? a[i, j] : a[j, i])
            αj₀ = dual_value(F, α[j])
            dαi += aij₀ * sqrt(αj₀ / αi₀) * zi * z[j]
            if j < i
                zij = zi * z[j]
                wij = 2 * sqrt(αi₀ * αj₀) * zij
                ā₀ += aij₀ * wij
                ā += wij * dual_part(F, a[i, j])
                b̄ += 2 * b[i, j] * zij
            end
        end
        ā += dαi * dual_part(F, α[i])
    end
    ā = (ā₀ + ā) * invn2
    b̄ *= invn2
    c̄ = C.translation2(model, V, T, z, model.translation, a, b, α) / n
    return ā, b̄, c̄
end

# ---- the excess Gibbs energies of the activity models -----------------------------------------

# NRTL (Activity/NRTL/NRTL.jl:137): gᴱ/(nRT) = Σᵢ xᵢ Sᵢ/Dᵢ, Sᵢ = Σⱼ xⱼ Gⱼᵢ τⱼᵢ, Dᵢ = Σⱼ xⱼ Gⱼᵢ,
# τⱼᵢ = aⱼᵢ + bⱼᵢ/T, Gⱼᵢ = exp(-cⱼᵢ τⱼᵢ). With Kᵢ = 1/Dᵢ²:
# ∂(Sᵢ/Dᵢ)/∂τⱼᵢ = xⱼ Gⱼᵢ ((1 - cⱼᵢ τⱼᵢ) Dᵢ + cⱼᵢ Sᵢ) Kᵢ, ∂(Sᵢ/Dᵢ)/∂cⱼᵢ = xⱼ Gⱼᵢ τⱼᵢ (Sᵢ - τⱼᵢ Dᵢ) Kᵢ.
function C.excess_g_res(model::twin(:NRTL){<:ForwardDiff.Dual}, p, T, z)
    HAND_RULES[] ||
        return invoke(C.excess_g_res, Tuple{C.NRTLModel,Any,Any,Any}, model, p, T, z)
    F = parameter_tag(model)
    a = model.params.a.values
    b = model.params.b.values
    c = model.params.c.values
    k = length(z)
    n = sum(z)
    invn = 1 / n
    invT = 1 / T
    res₀ = zero(Base.promote_eltype(p, T, z, dual_value(F, first(a))))
    res = zero(Base.promote_eltype(model, p, T, z))
    for i = 1:k
        xi = z[i] * invn
        S = zero(res₀)
        D = zero(res₀)
        for j = 1:k
            τ = dual_value(F, a[j, i]) + dual_value(F, b[j, i]) * invT
            G = exp(-dual_value(F, c[j, i]) * τ)
            S += z[j] * invn * G * τ
            D += z[j] * invn * G
        end
        res₀ += xi * S / D
        K = 1 / D^2
        for j = 1:k
            xj = z[j] * invn
            cji = dual_value(F, c[j, i])
            τ = dual_value(F, a[j, i]) + dual_value(F, b[j, i]) * invT
            G = exp(-cji * τ)
            dτ = xj * G * ((1 - cji * τ) * D + cji * S) * K
            dc = xj * G * τ * (S - τ * D) * K
            res +=
                xi * (
                    dτ * (dual_part(F, a[j, i]) + dual_part(F, b[j, i]) * invT) +
                    dc * dual_part(F, c[j, i])
                )
        end
    end
    return n * (res₀ + res) * C.R̄ * T
end

# UNIQUAC, the residual part (Activity/UNIQUAC/UNIQUAC.jl:135): gᴱ = -nRT Σᵢ qᵢ xᵢ ln(Σⱼ θⱼ τⱼᵢ),
# τⱼᵢ = exp(-aⱼᵢ/T): ∂gᴱ/∂aⱼᵢ = nR qᵢ xᵢ θⱼ τⱼᵢ / Σⱼ θⱼ τⱼᵢ. `q_p` (in θ) keeps its dual numbers.
function C.excess_g_res(model::twin(:UNIQUAC){<:ForwardDiff.Dual}, p, T, z = C.SA[1.0])
    HAND_RULES[] ||
        return invoke(C.excess_g_res, Tuple{C.UNIQUACModel,Any,Any,Any}, model, p, T, z)
    F = parameter_tag(model)
    q_p = model.params.q_p.values
    a = model.params.a.values
    k = length(z)
    n = sum(z)
    invn = 1 / n
    invT = 1 / T
    θpm = C.dot(q_p, z) * invn
    G = zero(Base.promote_eltype(model, T, z))
    for i = 1:k
        xi = z[i] * invn
        s = zero(G)
        for j = 1:k
            s += q_p[j] * z[j] / θpm * invn * exp(-dual_value(F, a[j, i]) * invT)
        end
        G += q_p[i] * xi * log(s)
        # the dual part of a: Σⱼ θⱼ τⱼᵢ (-∂aⱼᵢ/T) / s
        d = zero(G)
        for j = 1:k
            θj = q_p[j] * z[j] / θpm * invn
            d += θj * exp(-dual_value(F, a[j, i]) * invT) * dual_part(F, a[j, i])
        end
        G -= q_p[i] * xi * d * invT / s
    end
    return -n * G * C.R̄ * T
end

# Wilson (Activity/Wilson/Wilson.jl:138): gᴱ = -nRT Σᵢ xᵢ ln(Σⱼ xⱼ Λᵢⱼ), Λᵢⱼ = exp(-gᵢⱼ/RT) Vⱼ/Vᵢ:
# ∂gᴱ/∂gᵢⱼ = n xᵢ xⱼ Λᵢⱼ / Σⱼ xⱼ Λᵢⱼ. The volumes keep their dual numbers.
function C.excess_g_wilson(
    model::twin(:Wilson){<:ForwardDiff.Dual},
    p,
    T,
    z,
    V = C.wilson_volume(model, T),
)
    HAND_RULES[] || return invoke(
        C.excess_g_wilson,
        Tuple{C.WilsonModel,Any,Any,Any,Any},
        model,
        p,
        T,
        z,
        V,
    )
    F = parameter_tag(model)
    g = model.params.g.values
    k = length(z)
    n = sum(z)
    invn = 1 / n
    invRT = C.wilson_inv_scale(model, T)
    res = zero(Base.promote_eltype(model, T, z, V))
    for i = 1:k
        xi = z[i] * invn
        s = zero(res)
        d = zero(res)
        for j = 1:k
            Λ = exp(-dual_value(F, g[i, j]) * invRT) * V[j] / V[i]
            s += Λ * z[j] * invn
            d += Λ * z[j] * invn * dual_part(F, g[i, j])
        end
        # ln(Σⱼ xⱼ Λᵢⱼ) with the dual part of g: -Σⱼ xⱼ Λᵢⱼ ∂gᵢⱼ / (RT Σⱼ xⱼ Λᵢⱼ)
        res += xi * (log(s) - d * invRT / s)
    end
    return -n * res * C.R̄ * T
end
