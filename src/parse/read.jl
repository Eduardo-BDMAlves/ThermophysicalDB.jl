# Reading ThermoML files that are not in the archive: an XML document (`DataReport`), the JSON
# of one article as the archive has it, or a `.thermoml.json` written by `export_points` (an
# object whose `articles` are such trees). Every one becomes the tree that `parse_article`
# reads, so the files are read as the archive is.

const THERMOML_SUFFIXES = (".xml", ".json")

is_thermoml_file(path::AbstractString) =
    any(s -> endswith(lowercase(path), s), THERMOML_SUFFIXES)

"""
    thermoml_files(path) -> Vector{String}

The ThermoML files at `path`: the file itself, or the `.xml` and `.json` files of a folder and
of its subfolders, sorted.
"""
function thermoml_files(path::AbstractString)
    isfile(path) && return [String(path)]
    isdir(path) || throw(ArgumentError("no file or folder at $path"))
    out = String[]
    for (root, _, files) in walkdir(path)
        for f in files
            is_thermoml_file(f) && push!(out, joinpath(root, f))
        end
    end
    return sort!(out)
end

"One article read from a file: where it came from, its tree and what its check found."
struct ThermoMLSource
    file::String
    label::String                  # the file, or `file#k` for the k-th article of a collection
    tree::Union{Nothing,Dict{String,Any}}
    issues::Vector{ThermoMLIssue}
    error::String
end

ThermoMLSource(file, label, message::AbstractString) =
    ThermoMLSource(file, label, nothing, ThermoMLIssue[], message)

# A JSON value as a `Dict{String,Any}` tree (`JSON.parse` gives its own object type).
plain_tree(x::AbstractDict) = Dict{String,Any}(String(k) => plain_tree(v) for (k, v) in x)
plain_tree(x::AbstractVector) = Any[plain_tree(v) for v in x]
plain_tree(x) = x

"""
    thermoml_sources(path) -> Vector{ThermoMLSource}

Every article of the ThermoML files at `path` (see [`thermoml_files`](@ref)), as a tree with
the [`ThermoMLIssue`](@ref)s of its check against the schema. A file that cannot be read gives
one source with an `error`; nothing throws.
"""
function thermoml_sources(path::AbstractString)
    out = ThermoMLSource[]
    for file in thermoml_files(path)
        append!(out, read_sources(file))
    end
    return out
end

function read_sources(file::String)
    try
        if endswith(lowercase(file), ".xml")
            tree, issues = thermoml_xml_tree(read(file, String))
            return [ThermoMLSource(file, file, tree, issues, "")]
        end
        root = plain_tree(JSON.parse(read(file, String)))
        root isa Dict{String,Any} || return [
            ThermoMLSource(file, file, "the top level of the file is not an object"),
        ]
        articles = get(root, "articles", nothing)
        if articles isa Vector && !haskey(root, "Citation")
            return [
                json_source(file, string(file, '#', k), a) for (k, a) in enumerate(articles)
            ]
        end
        return [json_source(file, file, root)]
    catch err
        err isa InterruptException && rethrow()
        return [ThermoMLSource(file, file, sprint(showerror, err))]
    end
end

function json_source(file::String, label::String, tree)
    tree isa Dict{String,Any} ||
        return ThermoMLSource(file, label, "an article is not an object")
    issues = ThermoMLIssue[]
    check_tree(tree, XSD_ROOT, "DataReport", issues)
    return ThermoMLSource(file, label, tree, issues, "")
end

# Keys of the JSON archive that are not elements of ThermoML: the order of the elements, the
# checksum of the archive and the `xsi:schemaLocation` of the original document.
const ARCHIVE_KEYS = ("tml_elements", "THERMOML_MD5_CHECKSUM", "@schemaLocation")

# The same check as `element_tree`, for a tree that is already JSON (the archive form).
function check_tree(obj::Dict{String,Any}, id::Int16, path::String, issues)
    for (name, value) in obj
        name in ARCHIVE_KEYS && continue
        edge = xsd_edge(id, name)
        at = path * "/" * name
        if edge == 0
            push!(issues, ThermoMLIssue(at, :unknown_element, name))
            continue
        end
        if value isa Vector && !XSD_EDGE_REPEATED[edge]
            push!(issues, ThermoMLIssue(at, :repeated, name))
        end
        for item in (value isa Vector ? value : (value,))
            if item isa Dict{String,Any}
                check_tree(item, XSD_EDGE_CHILD[edge], at, issues)
            elseif XSD_EDGE_KIND[edge] in (XSD_INTEGER, XSD_FLOAT, XSD_YEAR)
                item isa Real ||
                    tryparse(Float64, string(item)) !== nothing ||
                    push!(issues, ThermoMLIssue(at, :not_a_number, string(item)))
            elseif XSD_EDGE_ENUM[edge] != 0 && item isa AbstractString
                item in XSD_ENUM_SETS[XSD_EDGE_ENUM[edge]] ||
                    push!(issues, ThermoMLIssue(at, :not_in_enumeration, item))
            end
        end
    end
    if id != 0
        for edge in XSD_REQUIRED_CHILDREN[id]
            name = XSD_NAMES[XSD_EDGE_NAME[edge]]
            haskey(obj, name) || push!(issues, ThermoMLIssue(path, :missing, name))
        end
    end
    return nothing
end

"""
    read_thermoml(path; source = "thermoml", warn = true) -> Dataset

Read the ThermoML files at `path` (a file, or a folder and its subfolders) into a new
[`Dataset`](@ref): XML documents (`DataReport`, the form of the standard and of the files that
TRC publishes for each article), the JSON of an article as in the archive, and the
`.thermoml.json` files of [`export_points`](@ref). They are read by the parser of the
archive, so what the archive keeps is kept.

Reading does not stop at a file that breaks the schema: what the schema does not allow is
counted and, with `warn = true`, summarized in a warning; a file that cannot be read is
skipped with a warning. [`check_thermoml`](@ref) lists all of it, and what was read but is not
kept. To add the articles to a database of your own, see [`add_thermoml!`](@ref).

```julia
ds = read_thermoml("downloads/10.1016_j.jct.2024.107321.xml")
points(ds; property = "density")
```
"""
function read_thermoml(
    path::AbstractString;
    source::AbstractString = "thermoml",
    warn::Bool = true,
)
    sources = thermoml_sources(path)
    ds, report = ingest_sources(sources, source)
    warn && warn_sources(sources, report)
    return ds
end

function ingest_sources(sources::Vector{ThermoMLSource}, source::AbstractString)
    ds = Dataset()
    source_id = intern!(ds.sources, source)
    report = BuildReport()
    for s in sources
        if s.tree === nothing
            report.articles += 1
            push!(report.failed, s.label * ": " * s.error)
            continue
        end
        ingest!(ds, parse_article(s.label, s.tree), source_id, report)
    end
    compact!(ds)
    validate(ds)
    return ds, report
end

function warn_sources(sources::Vector{ThermoMLSource}, report::BuildReport)
    isempty(report.failed) ||
        @warn "$(length(report.failed)) of $(length(sources)) articles could not be read" examples =
            first(report.failed, 3)
    isempty(report.skipped) ||
        @warn "$(length(report.skipped)) systems were skipped" examples =
            first(report.skipped, 3)
    report.reaction_blocks > 0 &&
        @warn "ReactionData blocks are not supported and were ignored" blocks =
            report.reaction_blocks
    n = sum(s -> length(s.issues), sources; init = 0)
    if n > 0
        kinds = Dict{Symbol,Int}()
        for s in sources, i in s.issues
            kinds[i.kind] = get(kinds, i.kind, 0) + 1
        end
        @warn "the files break the ThermoML schema in $n places (check_thermoml lists them)" kinds
    end
    return nothing
end
