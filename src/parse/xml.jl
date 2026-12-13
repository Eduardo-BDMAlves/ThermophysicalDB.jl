# ThermoML XML -> the tree of the JSON archive.
#
# The parser of the archive (`parse_article`) reads a tree of `Dict`s in which a repeatable
# element is an array and a number is a number. An XML document has neither: a repeatable
# element that occurs once looks like a single one, and every value is text. The table of the
# schema (`xsd_table.jl`) gives both, by the (parent, child) pair of element names, so the XML
# becomes the same tree as its JSON twin and one parser reads both formats.
#
# The conversion also checks the document against that table, without stopping: an element
# the schema does not have, a value that is not a number where the schema wants one, a value
# outside an enumeration, an element repeated where the schema allows one, and a required
# element that is missing are counted as `ThermoMLIssue`s. The full check of the schema is
# `xmllint` (see `check_thermoml`).

const XSD_KIND_NAMES = (:complex, :string, :integer, :float, :date, :year)
const XSD_COMPLEX = 0x00
const XSD_INTEGER = 0x02
const XSD_FLOAT = 0x03
const XSD_YEAR = 0x05

const XSD_NAME_ID =
    Dict{String,Int16}(name => Int16(i) for (i, name) in enumerate(XSD_NAMES))
# (content, name) -> edge
const XSD_EDGE_INDEX = Dict{Tuple{Int16,Int16},Int16}(
    (XSD_EDGE_CONTENT[k], XSD_EDGE_NAME[k]) => Int16(k) for
    k in eachindex(XSD_EDGE_CONTENT)
)
const XSD_ENUM_SETS = [Set(values) for values in XSD_ENUMS]
# the required children of each content
const XSD_REQUIRED_CHILDREN = let out = [Int16[] for _ in XSD_CONTENT_LABELS]
    for k in eachindex(XSD_EDGE_CONTENT)
        XSD_EDGE_REQUIRED[k] && push!(out[XSD_EDGE_CONTENT[k]], Int16(k))
    end
    out
end
const XSD_ROOT = Int16(1)   # the content of DataReport

"""
    ThermoMLIssue

One thing a ThermoML document does that its schema does not allow, found while reading it:
`path` is where (`DataReport/PureOrMixtureData/Property/...`), `kind` what
(`:unknown_element`, `:not_a_number`, `:not_in_enumeration`, `:repeated`,
`:missing`), and `detail` the value or element concerned.
"""
struct ThermoMLIssue
    path::String
    kind::Symbol
    detail::String
end

Base.show(io::IO, i::ThermoMLIssue) = print(io, i.kind, " at ", i.path, ": ", i.detail)

# The name of an element without its namespace prefix (`tml:Compound` -> `Compound`); an
# element always has a tag (`XML.tag` is `nothing` only for other kinds of node).
local_name(::Nothing) = ""
function local_name(name::AbstractString)
    i = findlast(':', name)
    return i === nothing ? String(name) : String(SubString(name, nextind(name, i)))
end

# The edge of the child `name` of an element whose content is `content` (0: not in the schema).
xsd_edge(content::Int16, name::AbstractString) =
    get(XSD_EDGE_INDEX, (content, get(XSD_NAME_ID, name, Int16(0))), Int16(0))

# The value of a leaf as its JSON twin has it: a number where the schema wants one.
function leaf_value(text::String, edge::Int16, path, issues)
    edge == 0 && return text
    kind = XSD_EDGE_KIND[edge]
    value = strip(text)
    if kind == XSD_INTEGER || kind == XSD_YEAR
        n = tryparse(Int, value)
        n === nothing || return n
        x = tryparse(Float64, value)   # "5.0" for an integer: read, but not valid
        push!(issues, ThermoMLIssue(path(), :not_a_number, text))
        return x === nothing ? text : x
    elseif kind == XSD_FLOAT
        x = tryparse(Float64, value)
        x === nothing || return x
        push!(issues, ThermoMLIssue(path(), :not_a_number, text))
        return text
    end
    e = XSD_EDGE_ENUM[edge]
    e == 0 ||
        value in XSD_ENUM_SETS[e] ||
        push!(issues, ThermoMLIssue(path(), :not_in_enumeration, text))
    return text
end

# Put `value` under `name` in `obj`: in an array when the schema lets the element repeat.
function put_element!(obj::Dict{String,Any}, name::String, value, edge::Int16, path, issues)
    repeated = edge != 0 && XSD_EDGE_REPEATED[edge]
    if repeated
        push!(get!(Vector{Any}, obj, name)::Vector{Any}, value)
    elseif haskey(obj, name)
        # the schema allows one: the first is kept (the parser reads one), the others are counted
        push!(issues, ThermoMLIssue(path(), :repeated, name))
    else
        obj[name] = value
    end
    return nothing
end

function element_tree(node::XML.Node, id::Int16, path::String, issues)
    obj = Dict{String,Any}()
    attrs = XML.attributes(node)
    if attrs !== nothing
        for (key, value) in attrs
            # namespace declarations and the attributes of other namespaces (`xsi:schemaLocation`)
            (key == "xmlns" || occursin(':', key)) && continue
            name = "@" * key
            edge = xsd_edge(id, name)
            at = () -> path * "/" * name
            (edge == 0 && id != 0) &&
                push!(issues, ThermoMLIssue(at(), :unknown_element, name))
            put_element!(
                obj,
                name,
                leaf_value(String(value), edge, at, issues),
                edge,
                at,
                issues,
            )
        end
    end
    for child in XML.children(node)
        XML.nodetype(child) == XML.Element || continue
        name = local_name(XML.tag(child))
        edge = xsd_edge(id, name)
        at = () -> path * "/" * name
        # below an unknown element only that element is counted
        (edge == 0 && id != 0) && push!(issues, ThermoMLIssue(at(), :unknown_element, name))
        # an empty element the schema does not have (`<RegNum></RegNum>` inside a
        # `PropertyGroup` in some archive files) says nothing
        (edge == 0 && isempty(XML.children(child))) && continue
        complex = edge == 0 ? !XML.is_simple(child) : XSD_EDGE_KIND[edge] == XSD_COMPLEX
        value = if complex
            element_tree(child, edge == 0 ? Int16(0) : XSD_EDGE_CHILD[edge], at(), issues)
        else
            leaf_value(element_text(child), edge, at, issues)
        end
        put_element!(obj, name, value, edge, at, issues)
    end
    if id != 0
        for edge in XSD_REQUIRED_CHILDREN[id]
            name = XSD_NAMES[XSD_EDGE_NAME[edge]]
            haskey(obj, name) || push!(issues, ThermoMLIssue(path, :missing, name))
        end
    end
    return obj
end

# The text of a leaf element (empty for `<a/>`), with the character references resolved.
function element_text(node::XML.Node)
    io = IOBuffer()
    for c in XML.children(node)
        t = XML.nodetype(c)
        (t == XML.Text || t == XML.CData) && print(io, XML.value(c))
    end
    return String(take!(io))
end

"""
    thermoml_xml_tree(text) -> (tree, issues)

The `DataReport` of a ThermoML XML document as the tree of its JSON twin (a `Dict` per
element, an array for a repeatable element, a number for a numeric one), and the
[`ThermoMLIssue`](@ref)s found on the way. Throws an `ArgumentError` when the text is not
XML or its root is not a `DataReport`.
"""
function thermoml_xml_tree(text::AbstractString)
    doc = try
        parse(String(text), XML.Node)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("the file is not well-formed XML: " * sprint(showerror, err)))
    end
    roots = [c for c in XML.children(doc) if XML.nodetype(c) == XML.Element]
    (length(roots) == 1 && local_name(XML.tag(only(roots))) == "DataReport") ||
        throw(ArgumentError("the root element of a ThermoML document is DataReport"))
    issues = ThermoMLIssue[]
    tree = element_tree(only(roots), XSD_ROOT, "DataReport", issues)
    return tree, issues
end
