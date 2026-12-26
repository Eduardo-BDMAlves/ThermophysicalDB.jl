# The description of a multifluid model of a mixture (GERG-2008, EOS-CG-2021 and the like, with
# fluids and pairs added to them), from which the extension of Clapeyron builds the model. The
# description is the state: the files that Clapeyron reads are written from it when the model is
# built, so a model that is fitted, saved and rebuilt does not depend on the format of those files.

const MULTIFLUID_BASES = (:EOS_CG, :GERG2008, :EOS_LNG, :none)
const PAIR_ORIGINS = (:published, :fitted, :estimated, :default)

"""
    MultifluidPure(name, json; source = "")
    MultifluidPure(name, fit::HelmholtzFit; source = "this package, fit_helmholtz")
    MultifluidPure(name, fluid::Clapeyron.SingleFluid; source = "")

The equation of state of a pure fluid of a [`MultifluidSpec`](@ref): `name` is the name of the
component in the model and `json` the equation in the JSON format of CoolProp (the object of one
fluid, with its `EOS`, `INFO` and `STATES`), as text or as the path of a file. `source` is where the
equation comes from (a reference, or "this package, fit of ...").

An equation fitted with [`fit_helmholtz`](@ref), or any pure fluid of Clapeyron, is written in that
format (with Clapeyron loaded): every coefficient of the ideal and residual parts, the critical,
reducing and triple-point values and the ancillary equations, so that Clapeyron reads back the same
equation. A fitted fluid can then be a component of a multifluid model, with a base model or
without one (`base = :none`).

```julia
propane = MultifluidPure("propane", "propane.json"; source = "Lemmon et al. (2009), from CoolProp")
water = MultifluidPure("water", fit)          # fit = fit_helmholtz(...)
```
"""
struct MultifluidPure
    name::String
    json::String
    source::String
end

function MultifluidPure(
    name::AbstractString,
    json::AbstractString;
    source::AbstractString = "",
)
    # The content says which of the two it is: asking the system for a file whose name is a whole
    # JSON text is an error on Linux and macOS (ENAMETOOLONG), not `false`.
    is_text = startswith(lstrip(json), ('{', '['))
    text = !is_text && isfile(json) ? read(json, String) : String(json)
    stripped = lstrip(text)
    # CoolProp gives a list of fluids; one fluid is the object inside it
    if startswith(stripped, "[")
        inner = strip(stripped)
        endswith(inner, "]") ||
            throw(ArgumentError("the JSON of $(repr(name)) is not a list or an object"))
        stripped = lstrip(inner[2:(end-1)])
        text = String(rstrip(stripped))
    end
    startswith(stripped, "{") || throw(
        ArgumentError(
            "the equation of $(repr(name)) is the JSON of CoolProp (an object, or the path of a file), got text that starts with $(repr(first(stripped, 20)))",
        ),
    )
    return MultifluidPure(String(name), text, String(source))
end

Base.show(io::IO, p::MultifluidPure) = print(
    io,
    "MultifluidPure(",
    repr(p.name),
    isempty(p.source) ? "" : ", " * repr(p.source),
    ")",
)

# The exponents of the generalized departure function of GERG-2008 (Kunz and Wagner 2012, J.
# Chem. Eng. Data 57, 3032, Table B4), which it uses for the pairs of alkanes, and its
# coefficients, which those pairs scale by their factor F.
const GERG2008_GENERALIZED_D = [1.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0]
const GERG2008_GENERALIZED_T = [1.0, 1.55, 1.7, 0.25, 1.35, 0.0, 1.25, 0.0, 0.7, 5.4]
const GERG2008_GENERALIZED_N = [
    2.5574776844118,
    -7.9846357136353,
    4.7859131465806,
    -0.73265392369587,
    1.3805471345312,
    0.28349603476365,
    -0.49087385940425,
    -0.10291888921447,
    0.11836314681968,
    5.5527385721943e-5,
]
const DEPARTURE_STRUCTURES = (:gerg2008_generalized,)

"""
    MultifluidDeparture(n, d, t; F = 1)
    MultifluidDeparture(:gerg2008_generalized; n = automatic, F = 1)

The departure function of a pair of a [`MultifluidPair`](@ref): the part of the residual Helmholtz
energy of the mixture that the reducing functions do not give,
``\\Delta\\alpha = x_a x_b F \\sum_k n_k \\delta^{d_k} \\tau^{t_k}``, a sum of power terms in the
reduced density and the inverse reduced temperature of the mixture. With the name of a structure,
the exponents are those of that structure: `:gerg2008_generalized`, the ten terms of the
generalized departure function of GERG-2008 (Kunz and Wagner, 2012), and `n` its coefficients
unless given. [`fit_departure`](@ref) fits the coefficients `n`, with `F = 1`.
"""
struct MultifluidDeparture
    F::Float64
    n::Vector{Float64}
    d::Vector{Float64}
    t::Vector{Float64}
end

function MultifluidDeparture(
    n::AbstractVector{<:Real},
    d::AbstractVector{<:Real},
    t::AbstractVector{<:Real};
    F::Real = 1.0,
)
    length(n) == length(d) == length(t) || throw(
        DimensionMismatch(
            "a departure function has one n, d and t for each term, got $(length(n)), $(length(d)) and $(length(t))",
        ),
    )
    isempty(n) && throw(ArgumentError("a departure function has at least one term"))
    all(isfinite, n) && all(isfinite, t) && isfinite(F) ||
        throw(ArgumentError("the coefficients, the exponents t and F are finite numbers"))
    all(x -> isfinite(x) && x > 0, d) || throw(
        ArgumentError(
            "the exponents d of the density are positive (the departure vanishes at zero density), got $(d)",
        ),
    )
    return MultifluidDeparture(
        Float64(F),
        Vector{Float64}(n),
        Vector{Float64}(d),
        Vector{Float64}(t),
    )
end

function MultifluidDeparture(
    structure::Symbol;
    n::Union{Nothing,AbstractVector{<:Real}} = nothing,
    F::Real = 1.0,
)
    d, t = departure_exponents(structure)
    return MultifluidDeparture(n === nothing ? GERG2008_GENERALIZED_N : n, d, t; F)
end

function departure_exponents(structure::Symbol)
    structure === :gerg2008_generalized &&
        return (GERG2008_GENERALIZED_D, GERG2008_GENERALIZED_T)
    throw(
        ArgumentError(
            "the structure of a departure function is one of $(DEPARTURE_STRUCTURES), got $(repr(structure))",
        ),
    )
end

Base.:(==)(a::MultifluidDeparture, b::MultifluidDeparture) =
    a.F == b.F && a.n == b.n && a.d == b.d && a.t == b.t

Base.show(io::IO, d::MultifluidDeparture) =
    print(io, "MultifluidDeparture(", length(d.n), " power terms, F = ", d.F, ")")

same_exponents(a::MultifluidDeparture, d::AbstractVector, t::AbstractVector) =
    a.d == d && a.t == t

# The departure function in the format of the files of Clapeyron: a JSON list of terms of CoolProp.
departure_json(d::MultifluidDeparture) = JSON.json([
    Dict(
        "type" => "ResidualHelmholtzPower",
        "n" => d.n,
        "d" => d.d,
        "t" => d.t,
        "l" => zeros(length(d.n)),
    ),
])

"""
    MultifluidPair(a, b; beta_T = 1, gamma_T = 1, beta_v = 1, gamma_v = 1, departure = nothing,
                   origin = :fitted, note = "")

The reducing functions of the pair of components `a` and `b` of a [`MultifluidSpec`](@ref):
``\\beta_{T,ab}``, ``\\gamma_{T,ab}``, ``\\beta_{v,ab}`` and ``\\gamma_{v,ab}`` (the `beta` in the
order `a`, `b`; the other order is its inverse). `origin` says where they come from: `:fitted`
(a fit of this package, described by `note`), `:published` (a published value that replaces the
one of the base model), `:estimated` (no data: an estimate from the pure fluids, see
[`with_estimated_pairs`](@ref)) or `:default` (no data: ``\\beta = \\gamma = 1``, the
Lorentz-Berthelot rule of the reducing functions). `departure` is the departure function of the pair
([`MultifluidDeparture`](@ref)), which replaces the one of the base model; `nothing` keeps the one
of the base, if it has one.
"""
struct MultifluidPair
    a::String
    b::String
    beta_T::Float64
    gamma_T::Float64
    beta_v::Float64
    gamma_v::Float64
    origin::Symbol
    note::String
    departure::Union{Nothing,MultifluidDeparture}
end

function MultifluidPair(
    a::AbstractString,
    b::AbstractString;
    beta_T::Real = 1.0,
    gamma_T::Real = 1.0,
    beta_v::Real = 1.0,
    gamma_v::Real = 1.0,
    departure::Union{Nothing,MultifluidDeparture} = nothing,
    origin::Symbol = :fitted,
    note::AbstractString = "",
)
    a == b &&
        throw(ArgumentError("a pair has two different components, got $(repr(a)) twice"))
    origin in PAIR_ORIGINS || throw(
        ArgumentError(
            "the origin of a pair is one of $(PAIR_ORIGINS), got $(repr(origin))",
        ),
    )
    values = (beta_T, gamma_T, beta_v, gamma_v)
    all(v -> isfinite(v) && v > 0, values) || throw(
        ArgumentError(
            "beta and gamma are positive factors, got $(values) for $(repr(a)) and $(repr(b))",
        ),
    )
    return MultifluidPair(
        String(a),
        String(b),
        map(Float64, values)...,
        origin,
        String(note),
        departure,
    )
end

Base.show(io::IO, p::MultifluidPair) = print(
    io,
    "MultifluidPair(",
    repr(p.a),
    ", ",
    repr(p.b),
    "; beta_T = ",
    p.beta_T,
    ", gamma_T = ",
    p.gamma_T,
    ", beta_v = ",
    p.beta_v,
    ", gamma_v = ",
    p.gamma_v,
    p.departure === nothing ? "" : ", departure = $(p.departure)",
    ", origin = ",
    repr(p.origin),
    ")",
)

"""
    MultifluidSpec(components; base = :EOS_CG, pures = (), pairs = ())

A multifluid model of a mixture as this package keeps it: the pure fluids and the pairs of a
published model (`base`: `:EOS_CG` for EOS-CG-2021, `:GERG2008`, `:EOS_LNG`, or `:none`), and what is
added to it or replaces it: the equations of pure fluids (`pures`, [`MultifluidPure`](@ref)) and
the reducing functions of pairs (`pairs`, [`MultifluidPair`](@ref)). A pair that neither the base
nor `pairs` has gets ``\\beta = \\gamma = 1`` (origin `:default`).

`ClapeyronModel(spec)` builds the model (with Clapeyron loaded), [`multifluid_pairs`](@ref) lists
every pair with its values and origin, and [`with_fitted_pairs`](@ref) records the result of a fit
in a new description. The description is the state of the model: the files that Clapeyron reads
are written from it each time the model is built.

```julia
using Clapeyron
propane = MultifluidPure("propane", "propane.json"; source = "Lemmon et al. (2009)")
spec = MultifluidSpec(["propane", "carbon dioxide", "methane"]; base = :EOS_CG, pures = [propane])
m = ClapeyronModel(spec)
```
"""
struct MultifluidSpec
    base::Symbol
    components::Vector{String}
    pures::Vector{MultifluidPure}
    pairs::Vector{MultifluidPair}
end

function MultifluidSpec(
    components::AbstractVector{<:AbstractString};
    base::Symbol = :EOS_CG,
    pures = (),
    pairs = (),
)
    names = String.(components)
    isempty(names) && throw(ArgumentError("a multifluid model has at least one component"))
    allunique(names) ||
        throw(ArgumentError("the components must be different, got $(names)"))
    base in MULTIFLUID_BASES ||
        throw(ArgumentError("base is one of $(MULTIFLUID_BASES), got $(repr(base))"))
    pure_list = collect(MultifluidPure, pures)
    pair_list = collect(MultifluidPair, pairs)
    for p in pure_list
        p.name in names || throw(
            ArgumentError(
                "the pure fluid $(repr(p.name)) is not a component ($(join(names, ", ")))",
            ),
        )
    end
    allunique(p.name for p in pure_list) ||
        throw(ArgumentError("each pure fluid is given once"))
    if base === :none
        missing_pure = setdiff(names, [p.name for p in pure_list])
        isempty(missing_pure) || throw(
            ArgumentError(
                "without a base model every component needs its equation (`pures`); missing: $(join(missing_pure, ", "))",
            ),
        )
    end
    seen = Set{Tuple{String,String}}()
    for p in pair_list
        (p.a in names && p.b in names) || throw(
            ArgumentError(
                "the pair $(repr(p.a)), $(repr(p.b)) has a component that is not in the model ($(join(names, ", ")))",
            ),
        )
        key = minmax(p.a, p.b)
        key in seen &&
            throw(ArgumentError("the pair $(repr(p.a)), $(repr(p.b)) is given twice"))
        push!(seen, key)
    end
    return MultifluidSpec(base, names, pure_list, pair_list)
end

"""
    MultifluidSpec(spec::MultifluidSpec, components) -> MultifluidSpec

The part of `spec` that has only `components` (some of its components, in the order given): the
same base, the pure fluids and the pairs of those components. A binary of a model of five fluids
is fitted as `MultifluidSpec(spec, ["propane", "methane"])`, and the fit written back into `spec`.
"""
function MultifluidSpec(spec::MultifluidSpec, components::AbstractVector{<:AbstractString})
    names = String.(components)
    missing_names = setdiff(names, spec.components)
    isempty(missing_names) || throw(
        ArgumentError(
            "$(join(missing_names, ", ")) is not a component of the description ($(join(spec.components, ", ")))",
        ),
    )
    return MultifluidSpec(
        names;
        base = spec.base,
        pures = [p for p in spec.pures if p.name in names],
        pairs = [p for p in spec.pairs if p.a in names && p.b in names],
    )
end

function Base.show(io::IO, s::MultifluidSpec)
    print(io, "MultifluidSpec(", s.components, "; base = ", repr(s.base))
    isempty(s.pures) || print(io, ", pures = ", [p.name for p in s.pures])
    isempty(s.pairs) || print(io, ", ", length(s.pairs), " pairs")
    print(io, ")")
end

"""
    multifluid_pairs(spec::MultifluidSpec) -> Vector{NamedTuple}

Every pair of components of the model of `spec`, in the order of the components, with its
reducing functions and where they come from: `(; a, b, beta_T, gamma_T, beta_v, gamma_v,
departure, origin, note)`, `origin` being `:published` (the base model, or a published value given
in `pairs`), `:fitted` or `:default` (``\\beta = \\gamma = 1``, no data), and `departure` whether
the model has a departure function for the pair (one of the base model, or one that `pairs` gives,
see [`MultifluidDeparture`](@ref)). Needs Clapeyron, which reads the base model.
"""
function multifluid_pairs end

"""
    with_estimated_pairs(spec::MultifluidSpec; rule = :linear) -> MultifluidSpec

A new description in which every pair without values (origin `:default`, see
[`multifluid_pairs`](@ref)) gets an estimate from its two pure fluids (origin `:estimated`). With
`rule = :linear`, ``\\beta_T = \\beta_v = 1`` and

```math
\\gamma_{T,ij} = \\frac{T_{c,i} + T_{c,j}}{2\\sqrt{T_{c,i} T_{c,j}}}, \\qquad
\\gamma_{v,ij} = \\frac{4\\,(v_{c,i} + v_{c,j})}{\\left(v_{c,i}^{1/3} + v_{c,j}^{1/3}\\right)^3},
```

so that the reducing temperature and volume of the pair are linear in the composition, the rule
of GERG-2008 and EOS-CG-2021 for the pairs without data (``\\beta = \\gamma = 1`` combines the
critical points by the geometric mean and the cube-root mean, which is the origin `:default`).
``T_c`` and ``v_c`` are the reducing values of the pure fluids of the model. Needs Clapeyron.
"""
function with_estimated_pairs end

"""
    with_fitted_pairs(spec::MultifluidSpec, result::FitResult; note = automatic) -> MultifluidSpec

A new description with the pairs that `result` (a fit of pair parameters of `ClapeyronModel(spec)`,
or of a model of some of its components, such as one binary of a model of five fluids, by
[`fit_pairs`](@ref) or [`fit_parameters`](@ref)) changed, at the values of the fitted model and
with the origin `:fitted`. The parameters of those pairs that were not fitted keep the values that
the model had. `note` describes the fit; by default, the parameters, the number of training points
and the number of references.
"""
function with_fitted_pairs end
