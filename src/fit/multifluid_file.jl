# A multifluid description in a JSON file: everything that `MultifluidSpec` holds, as text that can be
# read, compared and shared. The base model is kept by name.

const MULTIFLUID_FORMAT = "thermophysicaldb-multifluid"
const MULTIFLUID_FORMAT_VERSION = 1

departure_document(::Nothing) = nothing
departure_document(d::MultifluidDeparture) = (; d.F, d.n, d.d, d.t)

pair_document(p::MultifluidPair) = (;
    p.a,
    p.b,
    p.beta_T,
    p.gamma_T,
    p.beta_v,
    p.gamma_v,
    p.origin,
    p.note,
    departure = departure_document(p.departure),
)

"""
    save_multifluid(path, spec::MultifluidSpec) -> String
    save_multifluid(path, fit::MultifluidFit) -> String

Write the description of a multifluid model to the JSON file `path` (replaced if it exists): the
base model by its name, the components, the equations of the pure fluids that it adds and the pairs
with their reducing functions, departure functions, origin and notes. [`load_multifluid`](@ref) reads
it back, and `ClapeyronModel` builds the same model from it. The fluids and pairs of the base are not
copied: they are those of the version of Clapeyron that builds the model.
"""
function save_multifluid(path::AbstractString, spec::MultifluidSpec)
    document = (;
        format = MULTIFLUID_FORMAT,
        version = MULTIFLUID_FORMAT_VERSION,
        spec.base,
        spec.components,
        pures = [(; p.name, p.source, equation = JSON.parse(p.json)) for p in spec.pures],
        pairs = pair_document.(spec.pairs),
    )
    part = path * ".part"
    try
        write(part, JSON.json(document; pretty = 2))
        mv(part, path; force = true)
    finally
        rm(part; force = true)
    end
    return String(path)
end

save_multifluid(path::AbstractString, fit::MultifluidFit) = save_multifluid(path, fit.spec)

numbers(x) = Float64[v for v in x]

"""
    load_multifluid(path) -> MultifluidSpec

The description of a multifluid model written by [`save_multifluid`](@ref).
"""
function load_multifluid(path::AbstractString)
    document = JSON.parse(read(path, String))
    (document isa AbstractDict && get(document, "format", "") == MULTIFLUID_FORMAT) ||
        throw(ArgumentError("$(repr(path)) is not a file of `save_multifluid`"))
    version = document["version"]
    version == MULTIFLUID_FORMAT_VERSION || throw(
        ArgumentError(
            "$(repr(path)) has the version $version of the format, this package reads $(MULTIFLUID_FORMAT_VERSION)",
        ),
    )
    pures = [
        MultifluidPure(p["name"], JSON.json(p["equation"]); source = p["source"]) for
        p in document["pures"]
    ]
    pairs = map(document["pairs"]) do p
        d = p["departure"]
        MultifluidPair(
            p["a"],
            p["b"];
            beta_T = p["beta_T"],
            gamma_T = p["gamma_T"],
            beta_v = p["beta_v"],
            gamma_v = p["gamma_v"],
            departure = d === nothing ? nothing :
                        MultifluidDeparture(
                numbers(d["n"]),
                numbers(d["d"]),
                numbers(d["t"]);
                F = d["F"],
            ),
            origin = Symbol(p["origin"]),
            note = p["note"],
        )
    end
    return MultifluidSpec(
        String[c for c in document["components"]];
        base = Symbol(document["base"]),
        pures,
        pairs,
    )
end
