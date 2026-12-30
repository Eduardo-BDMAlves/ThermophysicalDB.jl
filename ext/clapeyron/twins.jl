# Twins of the models of Clapeyron whose parameters are fixed to `Float64`.
#
# Clapeyron 0.6.31 declares the parameters of many models (the cubics, their alpha functions and
# translations, the activity models, CPA and several SAFT variants, the ideal gases) as
# `SingleParam{Float64}`, `PairParam{Float64}` or `AssocParam{Float64}`, so the dual numbers of a
# gradient cannot be stored in them. For each such model this file generates, when the extension
# is compiled, a twin: a struct with the same fields, all of parametric types, that is a subtype of
# the same abstract type of Clapeyron, and a twin of its parameter struct with the same fields. The
# equations of Clapeyron dispatch on the abstract types, so they run on a twin unchanged, and
# ForwardDiff carries the dual numbers of the parameters through them (any order: gradient, Hessian
# and the third derivative of the chain). The few methods that Clapeyron defines on the concrete
# types are defined for the twins in `twin_methods.jl`. A bridge until Clapeyron has parametric
# types for these models; then the twins go away.

# The models that get a twin (names in Clapeyron). The multifluid models have their own bridge
# (`multifluid_duals.jl`); the group-contribution and electrolyte models are not here.
const TWIN_NAMES = (
    # cubics and their parts
    :PR,
    :RK,
    :vdW,
    :KU,
    :PatelTeja,
    :PTV,
    :RKPR,
    :YFR,
    :PRAlpha,
    :PR78Alpha,
    :SoaveAlpha,
    :Soave2019Alpha,
    :MTAlpha,
    :TwuAlpha,
    :Twu88Alpha,
    :BMAlpha,
    :KUAlpha,
    :LeiboviciAlpha,
    :PatelTejaAlpha,
    :PTVAlpha,
    :RKPRAlpha,
    :YFRAlpha,
    :CPAAlpha,
    :sCPAAlpha,
    :PenelouxTranslation,
    :ConstantTranslation,
    # activity models
    :NRTL,
    :aspenNRTL,
    :UNIQUAC,
    :Wilson,
    :Margules,
    :VanLaar,
    :FloryHuggins,
    # association
    :CPA,
    # SAFT variants
    :softSAFT,
    :solidsoftSAFT,
    :CKSAFT,
    :sCKSAFT,
    :BACKSAFT,
    :LJSAFT,
    :ogSAFT,
    :SAFTVRSW,
    :SAFTVRSMie,
    :SAFTVRQMie,
    # virials
    :AbbottVirial,
    :TsonopoulosVirial,
    # ideal gases
    :ReidIdeal,
    :AlyLeeIdeal,
    :PPDSIdeal,
    :WalkerIdeal,
    :ShomateIdeal,
    :BurkhardtIdeal,
    :MonomerIdeal,
    # correlations of a pure fluid and of its crystal
    :AntoineEqSat,
    :DIPPR101Sat,
    :LeeKeslerSat,
    :RackettLiquid,
    :YamadaGunnLiquid,
    :COSTALD,
    :DIPPR105Liquid,
    :SolidHfus,
)

const FixedParam = Union{
    Clapeyron.SingleParam{Float64},
    Clapeyron.PairParam{Float64},
    Clapeyron.AssocParam{Float64},
}

# twin and original of each wrapper type, for the models and for their parameter structs
const TWIN_OF = IdDict{Any,Any}()
const ORIGINAL_OF = IdDict{Any,Any}()

wrapper_of(T) = Base.typename(Base.unwrap_unionall(T)).wrapper

fixed_fields(P) = P isa DataType && any(t -> t isa Type && t <: FixedParam, fieldtypes(P))

# the same for the declaration of the type of a parameter struct: `PCSAFTParam{Float64}` has fields
# of `Float64`, but its declaration takes any number
declares_fixed_fields(P) = fixed_fields(Base.unwrap_unionall(wrapper_of(P)))

function twin_param_type!(P::DataType)
    W = wrapper_of(P)
    haskey(TWIN_OF, W) && return TWIN_OF[W]
    name = Symbol(:Twin, nameof(W))
    fields = fieldnames(P)
    letters = [Symbol(:F, k) for k in eachindex(fields)]
    @eval struct $name{$(letters...)} <: Clapeyron.EoSParam
        $([:($(f)::$(l)) for (f, l) in zip(fields, letters)]...)
    end
    @eval Clapeyron.Solvers.primalval(x::$name) =
        $name($([:(primal_part(x.$f)) for f in fields]...))
    twin = @eval $name
    TWIN_OF[W] = twin
    ORIGINAL_OF[twin] = W
    return twin
end

function twin_model_type!(W)
    body = Base.unwrap_unionall(W)
    parent = supertype(body)
    Base.has_free_typevars(parent) && return nothing
    :params in fieldnames(body) || return nothing
    P = fieldtype(body, :params)
    fixed_fields(P) || return nothing
    twin_param_type!(P)
    name = Symbol(:Twin, nameof(W))
    fields = fieldnames(body)
    n = length(fields)
    letters = [Symbol(:F, k) for k = 1:n]
    @eval begin
        struct $name{T,$(letters...)} <: $parent
            $([:($(f)::$(l)) for (f, l) in zip(fields, letters)]...)
        end
        $name{T}(args::Vararg{Any,$n}) where {T} = $name{T,map(typeof, args)...}(args...)
        # the constructor that Clapeyron calls with the fields (`split_model`, ...)
        $name(args::Vararg{Any,$n}) = $name{deep_eltype(args)}(args...)
        Clapeyron.__paramtype(::$name{T}) where {T} = T
        is_twin(::$name) = true
        # The model of the values, for the inner solvers of Clapeyron (which ask for it at every
        # solve): a twin of numbers, field by field, without reflection.
        Clapeyron.Solvers.primalval(m::$name{T}) where {T} =
            T === primal_type(T) ? m :
            $name{primal_type(T)}($([:(primal_part(m.$f)) for f in fields]...))
    end
    twin = @eval $name
    TWIN_OF[W] = twin
    ORIGINAL_OF[twin] = W
    return twin
end

is_twin(_) = false

# the type of the values of a dual number (of every level, as `primalval`), and the part of a model
# of those values
primal_type(::Type{ForwardDiff.Dual{G,V,N}}) where {G,V,N} = primal_type(V)
primal_type(::Type{T}) where {T} = T
primal_part(
    x::Union{
        Clapeyron.SingleParam{Float64},
        Clapeyron.PairParam{Float64},
        Clapeyron.AssocParam{Float64},
    },
) = x
primal_part(x::Clapeyron.SingleParam{<:NTuple{N,Float64}}) where {N} = x
primal_part(x::Union{Clapeyron.SingleParam,Clapeyron.PairParam,Clapeyron.AssocParam}) =
    map_values(Clapeyron.Solvers.primalval, x)
primal_part(x::Union{Clapeyron.EoSModel,Clapeyron.EoSParam}) =
    Clapeyron.Solvers.primalval(x)
primal_part(x::AbstractVector{<:Clapeyron.EoSModel}) = map(Clapeyron.Solvers.primalval, x)
primal_part(x) = x

for name in TWIN_NAMES
    isdefined(Clapeyron, name) || continue
    W = getfield(Clapeyron, name)
    W isa Type || continue
    twin_model_type!(wrapper_of(W))
end

# ---- the element type of a model and of its parts ----------------------------------------------

deep_eltype(::Clapeyron.SingleParam{T}) where {T} = T
deep_eltype(::Clapeyron.SingleParam{T}) where {T<:Tuple} = promote_type(fieldtypes(T)...)
deep_eltype(::Clapeyron.PairParam{T}) where {T} = T
deep_eltype(p::Clapeyron.AssocParam) = eltype(Clapeyron.raw_values(p))
deep_eltype(x::AbstractVector{<:Clapeyron.EoSModel}) =
    isempty(x) ? Float64 : mapreduce(deep_eltype, promote_type, x)
deep_eltype(x::Tuple) = isempty(x) ? Float64 : mapreduce(deep_eltype, promote_type, x)
function deep_eltype(x::Union{Clapeyron.EoSModel,Clapeyron.EoSParam})
    is_twin(x) && return Clapeyron.__paramtype(x)
    T = Float64
    for f in fieldnames(typeof(x))
        T = promote_type(T, deep_eltype(getfield(x, f)))
    end
    return T
end
deep_eltype(_) = Float64

# ---- conversion ----------------------------------------------------------------------------------

# an entry of a parameter: a number, or the tuple of the coefficients of an ideal gas (Reid)
map_entry(f, x) = f(x)
map_entry(f, x::Tuple) = map(f, x)

map_values(f, p::Clapeyron.SingleParam) = Clapeyron.SingleParam(
    p.name,
    p.components,
    map(x -> map_entry(f, x), p.values),
    copy(p.ismissingvalues),
    p.sourcecsvs,
    p.sources,
)
map_values(f, p::Clapeyron.PairParam) = Clapeyron.PairParam(
    p.name,
    p.components,
    map(x -> map_entry(f, x), p.values),
    copy(p.ismissingvalues),
    p.sourcecsvs,
    p.sources,
)
function map_values(f, p::Clapeyron.AssocParam)
    v = p.values
    x = map(y -> map_entry(f, y), v.values)
    values = Clapeyron.Compressed4DMatrix(x, copy(v.indices), copy(v.site_offsets))
    return Clapeyron.AssocParam{eltype(x)}(
        p.name,
        p.components,
        values,
        p.sites,
        p.sourcecsvs,
        p.sources,
    )
end

# A conversion that maps a parameter once: the CPA and its cubic part have the same `Tc`, `a` and `b`,
# and a value set in one must be the value of the other.
struct SharedMap{F}
    f::F
    seen::IdDict{Any,Any}
end
SharedMap(f) = SharedMap(f, IdDict{Any,Any}())
map_shared(f, p) = map_values(f, p)
map_shared(s::SharedMap, p) = get!(() -> map_values(s.f, p), s.seen, p)

# whether a model, or a part of it, needs a twin to hold dual numbers
function needs_twin(m)
    m isa Clapeyron.EoSModel || return false
    is_twin(m) && return true
    haskey(TWIN_OF, wrapper_of(typeof(m))) && return true
    for f in fieldnames(typeof(m))
        x = getfield(m, f)
        x isa Clapeyron.EoSModel && needs_twin(x) && return true
        x isa AbstractVector{<:Clapeyron.EoSModel} && any(needs_twin, x) && return true
    end
    return false
end

# The parts of a model that the twin keeps: parameters with their values mapped by `f`, submodels
# mapped the same way, and a submodel that needs no twin mapped by `g` (`promote_model` to the
# type of the fit, or `primalval`), so that no part is shared with the template.
map_part(f, g, x::Union{Clapeyron.SingleParam,Clapeyron.PairParam,Clapeyron.AssocParam}) =
    map_shared(f, x)
map_part(f, g, x::Clapeyron.EoSModel) = twin_map(f, g, x)
map_part(f, g, x::AbstractVector{<:Clapeyron.EoSModel}) = map(y -> twin_map(f, g, y), x)
function map_part(f, g, x::Clapeyron.EoSParam)
    W = wrapper_of(typeof(x))
    twin = get(TWIN_OF, W, nothing)
    # the parameters of a model that Clapeyron makes parametric (PC-SAFT with an ideal gas that
    # needs a twin) hold the mapped values themselves
    x isa Clapeyron.ParametricEoSParam ||
        twin !== nothing ||
        haskey(ORIGINAL_OF, W) ||
        return x
    values = map(n -> map_part(f, g, getfield(x, n)), fieldnames(typeof(x)))
    return (twin === nothing ? W : twin)(values...)
end
map_part(f, g, x) = x

# The parts of a model that no fit changes, so they stay plain numbers while the rest carries derivatives: the pure
# fluids of an activity model, whose fit is of its pairs alone, and the reference fluid of the soft-SAFT. For the
# first, Clapeyron 0.6.32 takes the derivative of a saturation pressure (`saturation_pressure_ad2`) with a model
# of dual numbers where it needs that of their values, and stops with an error; for the second, it cannot promote
# the equation of Thol et al. (2016).
stays_numeric(m, ::Symbol) = false
stays_numeric(::Clapeyron.ActivityModel, field::Symbol) = field === :puremodel
stays_numeric(::Clapeyron.softSAFTModel, field::Symbol) = field === :ljmodel

"""
    twin_map(f, g, model)

A copy of `model` whose parameters fixed to `Float64` (and those of its submodels) are in twins,
with their values mapped by `f`: a conversion to the element type of a fit, or `primalval`. A part
that needs no twin is mapped by `g`.
"""
function twin_map(f, g, m::Clapeyron.EoSModel)
    needs_twin(m) || return g(m)
    W = wrapper_of(typeof(m))
    values = map(fieldnames(typeof(m))) do n
        part = getfield(m, n)
        stays_numeric(m, n) ? deepcopy(part) : map_part(f, g, part)
    end
    twin = is_twin(m) ? W : get(TWIN_OF, W, nothing)
    # a model without parameters of its own (a mixing rule) is rebuilt with its twin submodels
    return twin === nothing ? W(values...) : twin(values...)
end

"""
    dual_twin(T, model) -> model

A copy of `model` whose parameters have the element type `T`: in twins for the parts whose
parameters Clapeyron fixes to `Float64`, promoted by Clapeyron for the others.
"""
dual_twin(::Type{T}, m) where {T} =
    twin_map(SharedMap(x -> convert(T, x)), x -> Clapeyron.promote_model(T, deepcopy(x)), m)


"""
    has_twin(model) -> Bool

Whether every part of `model` whose parameters are fixed to `Float64` has a twin, so that a model of
dual numbers can be built from it.
"""
function has_twin(m)
    m isa Clapeyron.EoSModel || return true
    if hasproperty(m, :params) && declares_fixed_fields(typeof(getfield(m, :params)))
        haskey(TWIN_OF, wrapper_of(typeof(m))) || return false
    end
    for f in fieldnames(typeof(m))
        x = getfield(m, f)
        x isa Clapeyron.EoSModel && (has_twin(x) || return false)
        x isa AbstractVector{<:Clapeyron.EoSModel} && (all(has_twin, x) || return false)
    end
    return true
end
