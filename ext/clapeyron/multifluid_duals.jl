# Dual numbers in the pair parameters of a multifluid model (GERG-2008, EOS-CG-2021, ...).
#
# Clapeyron 0.6.31 keeps the parameters of the reducing functions of `AsymmetricMixing`
# (`gamma_T`, `gamma_v`, `beta_T`, `beta_v`) and the factor `F` of each departure function in
# `Float64` fields, and cannot promote the ancillaries of the pure fluids. A fit of those pair
# parameters with dual numbers swaps the mixing rule and the departure for the types below, whose
# parameters have the element type of the fit; the pure fluids keep their `Float64` parameters,
# since no pair parameter changes them. The equations are those of Clapeyron (`T_scale`, `v_scale`
# and the sum of the departure functions), so a model of numbers is the same model. A bridge until
# Clapeyron has parametric types for them.

"""
The parameters of `AsymmetricMixing` with any element type.
"""
struct GenericAsymmetricParam{T} <: Clapeyron.EoSParam
    gamma_T::Clapeyron.PairParam{T}
    gamma_v::Clapeyron.PairParam{T}
    beta_T::Clapeyron.PairParam{T}
    beta_v::Clapeyron.PairParam{T}
end

"""
The mixing rule `AsymmetricMixing` of Clapeyron, with parameters of the element type `T`.
"""
struct GenericAsymmetricMixing{T} <: Clapeyron.MixingRule
    components::Vector{String}
    params::GenericAsymmetricParam{T}
    references::Vector{String}
end

"""
The departure `EmpiricDeparture` of Clapeyron, with the factor `F` of each departure function (in
the order of the nonzeros of its sparse matrix) of the element type `T`.
"""
struct GenericEmpiricDeparture{T,D<:Clapeyron.EmpiricDeparture} <:
       Clapeyron.MultiFluidDepartureModel
    departure::D
    F::Vector{T}
end

# the departure functions keep the paths of Clapeyron (`departure_entries`, `pair_value`)
Base.getproperty(d::GenericEmpiricDeparture, name::Symbol) =
    name in (:departure, :F) ? getfield(d, name) :
    getproperty(getfield(d, :departure), name)

with_values(p::Clapeyron.PairParam, values::AbstractMatrix) = Clapeyron.PairParam(
    p.name,
    p.components,
    Matrix(values),
    copy(p.ismissingvalues),
    p.sourcecsvs,
    p.sources,
)

function generic_mixing(::Type{T}, m::Clapeyron.AsymmetricMixing) where {T}
    P = m.params
    convert_(p) = with_values(p, T.(p.values))
    params = GenericAsymmetricParam{T}(
        convert_(P.gamma_T),
        convert_(P.gamma_v),
        convert_(P.beta_T),
        convert_(P.beta_v),
    )
    return GenericAsymmetricMixing{T}(m.components, params, m.references)
end
generic_mixing(::Type, m) = m

function generic_departure(::Type{T}, d::Clapeyron.EmpiricDeparture) where {T}
    values = Clapeyron.SparseArrays.nonzeros(d.params.parameters.values)
    return GenericEmpiricDeparture(d, T[v.F for v in values])
end
generic_departure(::Type, d) = d

"""
    dual_multifluid(T, model::Clapeyron.MultiFluid) -> Clapeyron.MultiFluid

A copy of `model` whose pair parameters (of the mixing rule and of the departure) have the element
type `T`, or `nothing` when no part of the model has such parameters.
"""
function dual_multifluid(::Type{T}, model::Clapeyron.MultiFluid) where {T}
    mixing = generic_mixing(T, deepcopy(model.mixing))
    departure = generic_departure(T, deepcopy(model.departure))
    generic_part(mixing) || generic_part(departure) || return nothing
    return Clapeyron.MultiFluid(
        model.components,
        model.params,
        model.pures,
        mixing,
        departure,
        model.Rgas,
        model.references,
    )
end

# A multifluid model with a generic part can carry dual numbers.
generic_part(::GenericAsymmetricMixing) = true
generic_part(::GenericEmpiricDeparture) = true
generic_part(_) = false
part_eltype(::GenericAsymmetricMixing{T}) where {T} = T
part_eltype(::GenericEmpiricDeparture{T}) where {T} = T
part_eltype(_) = Float64

const GenericMultiFluid = Union{
    Clapeyron.MultiFluid{<:Any,<:GenericAsymmetricMixing},
    Clapeyron.MultiFluid{<:Any,<:Any,<:GenericEmpiricDeparture},
}

# The element type of a model is the one of its pairs, so that Clapeyron takes the values of the
# model (`primalval`) before its inner solvers and gives the derivatives by the implicit function
# theorem.
Clapeyron.__paramtype(m::GenericMultiFluid) =
    promote_type(part_eltype(m.mixing), part_eltype(m.departure))
Clapeyron.__paramtype(m::GenericAsymmetricMixing{T}) where {T} = T
Clapeyron.__paramtype(m::GenericEmpiricDeparture{T}) where {T} = T

primal_pair(p::Clapeyron.PairParam) =
    with_values(p, map(Clapeyron.Solvers.primalval, p.values))

function Clapeyron.Solvers.primalval(m::GenericAsymmetricMixing)
    P = m.params
    params = GenericAsymmetricParam(
        primal_pair(P.gamma_T),
        primal_pair(P.gamma_v),
        primal_pair(P.beta_T),
        primal_pair(P.beta_v),
    )
    return GenericAsymmetricMixing(m.components, params, m.references)
end

Clapeyron.Solvers.primalval(d::GenericEmpiricDeparture) =
    GenericEmpiricDeparture(d.departure, map(Clapeyron.Solvers.primalval, d.F))

function Clapeyron.Solvers.primalval(m::GenericMultiFluid)
    return Clapeyron.MultiFluid(
        m.components,
        m.params,
        m.pures,
        Clapeyron.Solvers.primalval(m.mixing),
        Clapeyron.Solvers.primalval(m.departure),
        m.Rgas,
        m.references,
    )
end

# ---- the equations of Clapeyron, for the generic parts ---------------------------------------

Clapeyron.v_scale(model::Clapeyron.MultiFluid, z, m::GenericAsymmetricMixing, ∑z) =
    Clapeyron.mixing_rule_asymmetric(
        Clapeyron.mix_mean3,
        Clapeyron._gerg_asymmetric_mix_rule,
        z,
        model.params.Vr.values,
        m.params.gamma_v.values,
        m.params.beta_v.values,
    ) / (∑z * ∑z)

Clapeyron.T_scale(model::Clapeyron.MultiFluid, z, m::GenericAsymmetricMixing, ∑z) =
    Clapeyron.mixing_rule_asymmetric(
        Clapeyron.mix_geomean,
        Clapeyron._gerg_asymmetric_mix_rule,
        z,
        model.params.Tr.values,
        m.params.gamma_T.values,
        m.params.beta_T.values,
    ) / (∑z * ∑z)

# the sum of the departure functions of `EmpiricDeparture`, with the factors of `F`
function Clapeyron.multiparameter_a_res(
    model::Clapeyron.MultiFluid,
    V,
    T,
    z,
    departure::GenericEmpiricDeparture,
    δ,
    τ,
    ∑z = sum(z),
)
    lnδ = log(δ)
    lnτ = log(τ)
    aᵣ = Clapeyron.multiparameter_a_res0(model, V, T, z, δ, τ, lnδ, lnτ, ∑z)
    S = departure.departure.params.parameters.values
    functions = Clapeyron.SparseArrays.nonzeros(S)
    rows = Clapeyron.SparseArrays.rowvals(S)
    isone(length(z)) && return aᵣ
    iszero(Clapeyron.SparseArrays.nnz(S)) && return aᵣ
    F = departure.F
    Δa = zero(aᵣ) * zero(eltype(F))
    @inbounds for j in eachindex(z)
        zⱼ = z[j]
        for k in Clapeyron.SparseArrays.nzrange(S, j)
            # a factor of zero is still a parameter of the fit, with its derivative
            Δa +=
                z[rows[k]] *
                zⱼ *
                F[k] *
                Clapeyron.reduced_a_res(functions[k], δ, τ, lnδ, lnτ)
        end
    end
    return aᵣ + Δa / (∑z * ∑z)
end
