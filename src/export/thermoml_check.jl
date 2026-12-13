# Checking ThermoML files: what breaks the schema (`ThermoMLIssue`), what the package reads
# but does not keep, and, when the schema and `xmllint` are at hand, the full validation.
#
# "Not kept" is measured, not listed by hand: the article is read into a dataset, written back
# with the ThermoML export, and the elements of both trees are counted by path. A path that has
# fewer elements after the round trip lost them (an element the package does not model, such as
# `ReactionData`, or one it reads but does not write back). The same count is the round-trip
# test of the package (`test/test-thermoml-roundtrip.jl`).

"""
    ThermoMLCheck

The check of one article of a ThermoML file ([`check_thermoml`](@ref)):

- `file`: the file (`file#k` for the k-th article of a `.thermoml.json` collection);
- `doi`: the DOI of the article;
- `points`: how many points were read;
- `issues`: what the file does that the schema does not allow ([`ThermoMLIssue`](@ref));
- `not_kept`: `path => n`, the elements of the file that the package read but does not keep
  (`n` of them at `path`), so a round trip through the package loses them;
- `valid`: the result of `xmllint` against the schema (`nothing` when it was not run) and
  `schema_errors` its messages;
- `error`: why the file could not be read ("" when it was).
"""
struct ThermoMLCheck
    file::String
    doi::String
    points::Int
    issues::Vector{ThermoMLIssue}
    not_kept::Vector{Pair{String,Int}}
    valid::Union{Nothing,Bool}
    schema_errors::String
    error::String
end

function Base.show(io::IO, ::MIME"text/plain", c::ThermoMLCheck)
    println(io, "ThermoMLCheck of ", c.file)
    if !isempty(c.error)
        print(io, "  not read: ", c.error)
        return nothing
    end
    println(io, "  DOI ", isempty(c.doi) ? "(none)" : c.doi, ", ", c.points, " points")
    v = c.valid === nothing ? "not run" : c.valid ? "valid" : "not valid"
    println(io, "  xmllint against the schema: ", v)
    println(io, "  ", length(c.issues), " issues with the schema")
    for i in first(c.issues, 10)
        println(io, "    ", i)
    end
    length(c.issues) > 10 && println(io, "    ...")
    lost = sum(last, c.not_kept; init = 0)
    print(io, "  ", lost, " elements read but not kept")
    for (path, n) in first(c.not_kept, 10)
        print(io, "\n    ", n, " × ", path)
    end
    length(c.not_kept) > 10 && print(io, "\n    ...")
    return nothing
end

# number of elements at each path of a tree (the JSON of the archive, an XML document made into
# that tree, or the tree of the export)
function path_counts!(counts::Dict{String,Int}, obj::AbstractDict, path::String)
    for (name, value) in obj
        name in ARCHIVE_KEYS && continue
        count_value!(counts, value, path * "/" * String(name))
    end
    return counts
end

function path_counts!(counts::Dict{String,Int}, obj::JObject, path::String)
    for (name, value) in obj.pairs
        count_value!(counts, value, path * "/" * name)
    end
    return counts
end

function count_value!(counts::Dict{String,Int}, value, at::String)
    for item in (value isa AbstractVector ? value : (value,))
        counts[at] = get(counts, at, 0) + 1
        (item isa AbstractDict || item isa JObject) && path_counts!(counts, item, at)
    end
    return nothing
end

path_counts(tree) = path_counts!(Dict{String,Int}(), tree, "DataReport")

# Elements that the package reads from a place the schema does not allow and writes where the
# schema puts them: the component of a property inside its `PropertyGroup` (some archive files).
const MOVED_PATHS = ("/PropertyGroup/RegNum" => "/RegNum",)

# Elements that only link a compound to the places that name it; the export links by `RegNum`.
const LINK_PATHS = (
    "DataReport/Compound/nCompIndex",
    "DataReport/Compound/MulticomponentSubstance/Component/nCompIndex",
)

function corrected_path(path::String)
    path in LINK_PATHS && return ""
    # the CAS number of a compound where it is only named (it is kept with the compound)
    (endswith(path, "/RegNum/nCASRNum") && path != "DataReport/Compound/RegNum/nCASRNum") &&
        return ""
    for (from, to) in MOVED_PATHS
        i = findlast(from, path)
        i === nothing && continue
        return path[1:(first(i)-1)] * to * path[(last(i)+1):end]
    end
    return path
end

"""
    roundtrip_losses(tree; source = "thermoml") -> (dataset, not_kept)

Read the article `tree` into a dataset, export it back to a ThermoML tree and return the
dataset and the paths that have fewer elements after the round trip (`path => missing count`,
sorted by path).
"""
function roundtrip_losses(tree::AbstractDict; source::AbstractString = "thermoml")
    link_compound_indices!(tree)   # what the reader does first, so that both sides agree
    s = ThermoMLSource("", "", Dict{String,Any}(tree), ThermoMLIssue[], "")
    ds, _ = ingest_sources([s], source)
    out = Dict{String,Int}()
    if length(ds) > 0
        view = DataView(ds)
        context = ThermomlContext(view)
        for (ref, rows) in articles_of(view)
            path_counts!(out, thermoml_article(context, ref, rows), "DataReport")
        end
    end
    lost = Pair{String,Int}[]
    input = Dict{String,Int}()
    for (path, n) in path_counts(tree)
        p = corrected_path(path)
        isempty(p) && continue
        input[p] = get(input, p, 0) + n
    end
    for (path, n) in input
        m = get(out, path, 0)
        m < n && push!(lost, path => n - m)
    end
    return ds, sort!(lost; by = first)
end

function xmllint_check(file::String, schema::Union{Nothing,AbstractString})
    (schema === nothing || !endswith(lowercase(file), ".xml")) && return nothing, ""
    isfile(schema) || throw(ArgumentError("the schema file does not exist: $schema"))
    xmllint = Sys.which("xmllint")
    xmllint === nothing && return nothing, "xmllint was not found on the PATH"
    err = IOBuffer()
    ok = success(pipeline(`$xmllint --noout --schema $schema $file`; stderr = err))
    return ok, ok ? "" : String(take!(err))
end

"""
    check_thermoml(path; schema = nothing) -> Vector{ThermoMLCheck}

Check the ThermoML files at `path` (a file, or a folder and its subfolders), one
[`ThermoMLCheck`](@ref) per article. Three checks:

- against the structure of the schema, which the package carries (elements, repetition,
  numbers, enumerations, required elements): `issues`;
- what the package reads but does not keep, measured by a round trip through
  [`read_thermoml`](@ref) and the ThermoML export of [`export_points`](@ref): `not_kept`;
- with `schema`, the path of `ThermoML.xsd` (NIST distributes it with the archive; the package
  does not), the validation of the XML files by `xmllint` when it is installed: `valid`.

```julia
checks = check_thermoml("downloads"; schema = "ThermoML.xsd")
filter(c -> !isempty(c.not_kept), checks)
```
"""
function check_thermoml(
    path::AbstractString;
    schema::Union{Nothing,AbstractString} = nothing,
)
    out = ThermoMLCheck[]
    for s in thermoml_sources(path)
        valid, messages = s.label == s.file ? xmllint_check(s.file, schema) : (nothing, "")
        if s.tree === nothing
            push!(
                out,
                ThermoMLCheck(s.label, "", 0, s.issues, [], valid, messages, s.error),
            )
            continue
        end
        ds, lost = roundtrip_losses(s.tree)
        doi = length(ds.references) > 0 ? ds.references.doi[1] : ""
        push!(
            out,
            ThermoMLCheck(s.label, doi, length(ds), s.issues, lost, valid, messages, ""),
        )
    end
    return out
end
