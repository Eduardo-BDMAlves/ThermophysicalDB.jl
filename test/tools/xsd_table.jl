# The content models of ThermoML.xsd as the columns of `src/parse/xsd_table.jl`.
#
# The schema is not part of the repository (see NOTICE.md); what the package needs from it to
# read XML (which elements repeat, which hold numbers, which enumerations they accept, which are
# required) is written once into `src/parse/xsd_table.jl` by this file. Regenerate after a new
# schema:
#
#     julia --project=test test/tools/xsd_table.jl dev/ThermoML.xsd
#
# The test "the XSD table matches ThermoML.xsd" includes this file and compares the result with
# the committed table when `dev/ThermoML.xsd` is present.
#
# A *content* is one complex type of the schema (named, or declared inside an element): the
# elements and attributes it allows. The same element name can have different contents in
# different places (the `CombinedUncertainty` of a property and of a value, for example), so an
# element is read by the content of its parent and its own name, never by its name alone.

module XSDTable

using XML
using SHA: sha256

const XS = "xsd:"

# kinds of a child, in the order of `XSD_KIND_NAMES` of the package
const KIND_CODES =
    Dict(:complex => 0, :string => 1, :integer => 2, :float => 3, :date => 4, :year => 5)

const BUILTIN = Dict(
    "xsd:string" => :string,
    "xsd:integer" => :integer,
    "xsd:int" => :integer,
    "xsd:float" => :float,
    "xsd:double" => :float,
    "xsd:date" => :date,
    "xsd:gYear" => :year,
)

struct Edge
    content::Int    # the content the child belongs to
    name::String    # "@name" for an attribute
    repeated::Bool
    required::Bool
    kind::Symbol
    enum::Int       # 0 = none
    child::Int      # the content of a complex child (0 for a value)
end

struct Schema
    elements::Dict{String,XML.Node}   # global elements
    complex::Dict{String,XML.Node}    # named complex types
    simple::Dict{String,XML.Node}     # named simple types
end

elements(x) = [c for c in children(x) if nodetype(c) == XML.Element]
localname(s::AbstractString) =
    (i = findlast(':', s); i === nothing ? String(s) : s[(i+1):end])
attr(x, key) = (a = attributes(x); a === nothing ? nothing : get(a, key, nothing))
max_many(x) = (m = attr(x, "maxOccurs"); m !== nothing && m != "1" && m != "0")
min_zero(x) = attr(x, "minOccurs") == "0"

function read_schema(path::AbstractString)
    doc = read(path, XML.Node)
    root = only(e for e in elements(doc) if tag(e) == XS * "schema")
    s = Schema(Dict(), Dict(), Dict())
    for e in elements(root)
        name = attr(e, "name")
        name === nothing && continue
        t = tag(e)
        t == XS * "element" && (s.elements[name] = e)
        t == XS * "complexType" && (s.complex[name] = e)
        t == XS * "simpleType" && (s.simple[name] = e)
    end
    return s, root
end

mutable struct Builder
    schema::Schema
    edges::Vector{Edge}
    contents::IdDict{XML.Node,Int}   # complexType node -> content id
    labels::Vector{String}            # a readable name of each content (for the comments)
    enums::Vector{Vector{String}}
    enum_index::Dict{Vector{String},Int}
end

function enum_id!(b::Builder, values::Vector{String})
    isempty(values) && return 0
    return get!(b.enum_index, values) do
        push!(b.enums, values)
        length(b.enums)
    end
end

# (kind, enumeration values) of a simple type node
function simple_kind(b::Builder, st)
    r = only(e for e in elements(st) if tag(e) == XS * "restriction")
    base = attr(r, "base")
    values = String[attr(e, "value") for e in elements(r) if tag(e) == XS * "enumeration"]
    kind =
        haskey(BUILTIN, base) ? BUILTIN[base] :
        first(simple_kind(b, b.schema.simple[localname(base)]))
    return kind, values
end

function type_kind(b::Builder, type::AbstractString)
    haskey(BUILTIN, type) && return BUILTIN[type], String[]
    name = localname(type)
    haskey(b.schema.simple, name) && return simple_kind(b, b.schema.simple[name])
    haskey(b.schema.complex, name) && return :complex, String[]
    error("unknown type $type")
end

# The content id of a complexType node, numbered the first time it is met (before its children,
# so a recursive type ends on its own id).
function content!(b::Builder, ct, label::String)
    haskey(b.contents, ct) && return b.contents[ct]
    push!(b.labels, label)
    id = length(b.labels)
    b.contents[ct] = id
    for e in elements(ct)
        t = tag(e)
        if t == XS * "sequence" || t == XS * "choice"
            compositor!(b, e, id, false, false)
        elseif t == XS * "attribute"
            kind, values = type_kind(b, attr(e, "type"))
            required = attr(e, "use") == "required"
            name = "@" * attr(e, "name")
            push!(b.edges, Edge(id, name, false, required, kind, enum_id!(b, values), 0))
        end
    end
    return id
end

# The edge of an element declaration (or reference) in the content `id`; `many` and `optional`
# say whether a compositor between the content and the element repeats or may be absent.
function element!(b::Builder, decl, id::Int, many::Bool, optional::Bool)
    ref = attr(decl, "ref")
    target = ref === nothing ? decl : b.schema.elements[localname(ref)]
    name = attr(target, "name")
    repeated = many || max_many(decl)
    required = !(optional || min_zero(decl))
    type = attr(target, "type")
    inline = elements(target)
    complex = [e for e in inline if tag(e) == XS * "complexType"]
    simple = [e for e in inline if tag(e) == XS * "simpleType"]
    # the edge is pushed before the content of the child, so the edges of a content stay in the
    # order of the schema and come before those of its children
    k = length(b.edges) + 1
    push!(b.edges, Edge(id, name, repeated, required, :string, 0, 0))
    edge = if type !== nothing
        kind, values = type_kind(b, type)
        child =
            kind === :complex ?
            content!(b, b.schema.complex[localname(type)], localname(type)) : 0
        Edge(id, name, repeated, required, kind, enum_id!(b, values), child)
    elseif !isempty(simple)
        kind, values = simple_kind(b, only(simple))
        Edge(id, name, repeated, required, kind, enum_id!(b, values), 0)
    elseif !isempty(complex)
        label = b.labels[id] * "/" * name
        Edge(id, name, repeated, required, :complex, 0, content!(b, only(complex), label))
    else   # no type: anything, read as text
        Edge(id, name, repeated, required, :string, 0, 0)
    end
    b.edges[k] = edge
    return nothing
end

function compositor!(b::Builder, c, id::Int, many::Bool, optional::Bool)
    many = many || max_many(c)
    optional = optional || min_zero(c)
    branch = tag(c) == XS * "choice"
    for e in elements(c)
        t = tag(e)
        if t == XS * "element"
            element!(b, e, id, many, optional || branch)
        elseif t == XS * "sequence" || t == XS * "choice"
            compositor!(b, e, id, many, optional || branch)
        end
    end
    return nothing
end

"""
    build(path) -> (edges, labels, enums, sha256, version)

The edges of the contents of the schema at `path`: content 1 is the content of `DataReport`.
An element that occurs twice in one content (in two branches of a choice) has one edge, repeated
if either is, required if both are.
"""
function build(path::AbstractString)
    schema, root = read_schema(path)
    b = Builder(schema, Edge[], IdDict{XML.Node,Int}(), String[], Vector{String}[], Dict())
    top = schema.elements["DataReport"]
    content!(b, schema.complex[localname(attr(top, "type"))], "DataReport")
    # one edge per (content, name)
    merged = Edge[]
    at = Dict{Tuple{Int,String},Int}()
    for e in b.edges
        k = get(at, (e.content, e.name), 0)
        if k == 0
            push!(merged, e)
            at[(e.content, e.name)] = length(merged)
        else
            f = merged[k]
            (f.kind, f.enum, f.child) == (e.kind, e.enum, e.child) || error(
                "$(b.labels[e.content])/$(e.name) has two declarations in one content",
            )
            merged[k] = Edge(
                f.content,
                f.name,
                f.repeated || e.repeated,
                f.required && e.required,
                f.kind,
                f.enum,
                f.child,
            )
        end
    end
    docs = [
        simple_value(d) for a in elements(root) if tag(a) == XS * "annotation" for
        d in elements(a) if tag(d) == XS * "documentation"
    ]
    version = isempty(docs) ? "" : strip(first(docs))
    return merged, b.labels, b.enums, bytes2hex(open(sha256, path)), version
end

quoted(s) = repr(String(s))

"The Julia source of `src/parse/xsd_table.jl`."
function source(path::AbstractString)
    edges, labels, enums, digest, version = build(path)
    names = unique(e.name for e in edges)
    pushfirst!(names, "DataReport")
    unique!(names)
    name_id = Dict(n => i for (i, n) in enumerate(names))
    io = IOBuffer()
    println(
        io,
        "# Generated by test/tools/xsd_table.jl from ThermoML.xsd ($version, SHA-256",
    )
    println(io, "# $digest). Do not edit: regenerate with")
    println(io, "#     julia --project=test test/tools/xsd_table.jl dev/ThermoML.xsd")
    println(io, "#")
    println(
        io,
        "# A content is one complex type of the schema (content 1: `DataReport`). Each edge is",
    )
    println(
        io,
        "# one element or attribute (name starting with '@') that a content allows, in the order",
    )
    println(
        io,
        "# of the schema: its name (`XSD_NAMES`), whether it repeats, whether it is required, its",
    )
    println(
        io,
        "# kind (`XSD_KIND_NAMES`), its enumeration (`XSD_ENUMS`, 0 = none) and, for an element",
    )
    println(io, "# with elements of its own, its content (0 otherwise).")
    println(io)
    println(io, "const XSD_SCHEMA_VERSION = ", quoted(version))
    println(io, "const XSD_SCHEMA_SHA256 = ", quoted(digest))
    println(io)
    print(io, "const XSD_NAMES = String[")
    for (k, name) in enumerate(names)
        k % 4 == 1 && print(io, "\n   ")
        print(io, ' ', quoted(name), ',')
    end
    println(io, "\n]")
    print(io, "const XSD_CONTENT_LABELS = String[")
    for label in labels
        print(io, "\n    ", quoted(label), ',')
    end
    println(io, "\n]")
    column(name, T, f) = begin
        print(io, "const ", name, " = ", T, "[")
        for (k, e) in enumerate(edges)
            k % 12 == 1 && print(io, "\n   ")
            print(io, ' ', f(e), ',')
        end
        println(io, "\n]")
    end
    column("XSD_EDGE_CONTENT", "Int16", e -> e.content)
    column("XSD_EDGE_NAME", "Int16", e -> name_id[e.name])
    column("XSD_EDGE_REPEATED", "Bool", e -> e.repeated ? 1 : 0)
    column("XSD_EDGE_REQUIRED", "Bool", e -> e.required ? 1 : 0)
    column("XSD_EDGE_KIND", "UInt8", e -> KIND_CODES[e.kind])
    column("XSD_EDGE_ENUM", "Int16", e -> e.enum)
    column("XSD_EDGE_CHILD", "Int16", e -> e.child)
    println(io, "const XSD_ENUMS = Vector{String}[")
    for values in enums
        println(io, "    [", join(quoted.(values), ", "), "],")
    end
    println(io, "]")
    return String(take!(io))
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    xsd = isempty(ARGS) ? joinpath(@__DIR__, "..", "..", "dev", "ThermoML.xsd") : ARGS[1]
    out = joinpath(@__DIR__, "..", "..", "src", "parse", "xsd_table.jl")
    write(out, XSDTable.source(xsd))
    println("wrote ", normpath(out))
end
