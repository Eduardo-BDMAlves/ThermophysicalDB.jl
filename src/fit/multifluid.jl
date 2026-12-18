# The description of a multifluid model of a mixture (GERG-2008, EOS-CG-2021 and the like, with
# fluids and pairs added to them), from which the extension of Clapeyron builds the model. The
# description is the state: the files that Clapeyron reads are written from it when the model is
# built, so a model that is fitted, saved and rebuilt does not depend on the format of those files.

const MULTIFLUID_BASES = (:EOS_CG, :GERG2008, :EOS_LNG, :none)
const PAIR_ORIGINS = (:published, :fitted, :default)

"""
    MultifluidPure(name, json; source = "")

The equation of state of a pure fluid of a [`MultifluidSpec`](@ref): `name` is the name of the
component in the model and `json` the equation in the JSON format of CoolProp (the object of one
fluid, with its `EOS`, `INFO` and `STATES`), as text or as the path of a file. `source` is where the
equation comes from (a reference, or "this package, fit of ...").

```julia
propane = MultifluidPure("propane", "propane.json"; source = "Lemmon et al. (2009), from CoolProp")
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
    text = isfile(json) ? read(json, String) : String(json)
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

"""
    MultifluidPair(a, b; beta_T = 1, gamma_T = 1, beta_v = 1, gamma_v = 1, origin = :fitted, note = "")

The reducing functions of the pair of components `a` and `b` of a [`MultifluidSpec`](@ref):
``\\beta_{T,ab}``, ``\\gamma_{T,ab}``, ``\\beta_{v,ab}`` and ``\\gamma_{v,ab}`` (the `beta` in the
order `a`, `b`; the other order is its inverse). `origin` says where they come from: `:fitted`
(a fit of this package, described by `note`), `:published` (a published value that replaces the
one of the base model) or `:default` (no data: ``\\beta = \\gamma = 1``, the Lorentz-Berthelot rule
of the reducing functions).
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
end

function MultifluidPair(
    a::AbstractString,
    b::AbstractString;
    beta_T::Real = 1.0,
    gamma_T::Real = 1.0,
    beta_v::Real = 1.0,
    gamma_v::Real = 1.0,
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
in `pairs`), `:fitted` or `:default` (``\\beta = \\gamma = 1``, no data), and `departure` whether the
base model has a departure function for the pair. Needs Clapeyron, which reads the base model.
"""
function multifluid_pairs end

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
