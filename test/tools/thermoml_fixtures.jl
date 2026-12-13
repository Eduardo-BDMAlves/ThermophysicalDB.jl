# Synthetic ThermoML documents that together hold every element and attribute of ThermoML.xsd.
#
#     julia --project=test test/tools/thermoml_fixtures.jl dev/ThermoML.xsd
#
# writes `test/data/thermoml/all-elements-NN.xml` and, when `xmllint` is on the path, validates
# each against the schema. Each time a choice is met it takes its next branch, and document `k`
# takes value `k` of every enumeration; documents are written until every choice met has taken
# every branch (a choice that repeats takes all its branches at once). The one compound is
# water and every reference (`nOrgNum`, `nPropNumber`, ...) is 1; the other numbers are small,
# so the documents are valid but not physically meaningful: they test reading and writing,
# not data.
#
# The test "the synthetic documents hold every element of the schema" checks the coverage with
# the table of `src/parse/xsd_table.jl`, so the documents stay complete without the schema.

module ThermoMLFixtures

include(joinpath(@__DIR__, "xsd_table.jl"))
using .XSDTable: XSDTable, XS, BUILTIN, elements, localname, attr, max_many, min_zero
using XML

const NAMESPACE = "http://www.iupac.org/namespaces/ThermoML"

struct Writer
    schema::XSDTable.Schema
    k::Int                       # the document
    io::IOBuffer
    stack::Vector{XML.Node}      # complex types being written (to stop a recursion)
    taken::IdDict{XML.Node,Int}  # branches taken by each choice, over all the documents
end

# Values that make the documents readable: a compound needs an identity, an article a DOI.
const VALUES = Dict(
    "sStandardInChI" => "InChI=1S/H2O/h1H2",
    "sStandardInChIKey" => "XLYOFNOQVPJJNP-UHFFFAOYSA-N",
    "nCASRNum" => "7732185",
    "nPubChemID" => "962",
    "sCommonName" => "water",
    "sFormulaMolec" => "H2O",
    "sSmiles" => "O",
    "sIUPACName" => "oxidane",
    "sCASName" => "water",
)

pick(values, k) = values[mod1(k, length(values))]

function value_text(w::Writer, name::String, kind::Symbol, values::Vector{String})
    isempty(values) || return pick(values, w.k)
    haskey(VALUES, name) && return VALUES[name]
    name == "sDOI" && return "10.0000/synthetic." * string(w.k)
    kind === :integer && return "1"
    kind === :float && return "1.5"
    kind === :date && return "2001-02-03"
    kind === :year && return "2001"
    return "text " * string(w.k)
end

escape(s) = replace(s, '&' => "&amp;", '<' => "&lt;", '>' => "&gt;", '"' => "&quot;")

function simple_of(w::Writer, type::AbstractString)
    haskey(BUILTIN, type) && return BUILTIN[type], String[]
    return simple_values(w, w.schema.simple[localname(type)])
end

function simple_values(w::Writer, st)
    r = only(e for e in elements(st) if tag(e) == XS * "restriction")
    base = attr(r, "base")
    values = String[attr(e, "value") for e in elements(r) if tag(e) == XS * "enumeration"]
    kind = haskey(BUILTIN, base) ? BUILTIN[base] : first(simple_of(w, base))
    return kind, values
end

indent(w, depth) = print(w.io, "  "^depth)

# Writes the element `decl` (a declaration or a reference) once.
function write_element!(w::Writer, decl, depth::Int)
    ref = attr(decl, "ref")
    target = ref === nothing ? decl : w.schema.elements[localname(ref)]
    name = attr(target, "name")
    type = attr(target, "type")
    inline = elements(target)
    complex = [e for e in inline if tag(e) == XS * "complexType"]
    simple = [e for e in inline if tag(e) == XS * "simpleType"]
    ct =
        type !== nothing && haskey(w.schema.complex, localname(type)) ?
        w.schema.complex[localname(type)] : isempty(complex) ? nothing : only(complex)
    if ct === nothing
        kind, values =
            type !== nothing ? simple_of(w, type) :
            isempty(simple) ? (:string, String[]) : simple_values(w, only(simple))
        indent(w, depth)
        println(
            w.io,
            "<",
            name,
            ">",
            escape(value_text(w, name, kind, values)),
            "</",
            name,
            ">",
        )
        return nothing
    end
    indent(w, depth)
    print(w.io, "<", name)
    depth == 0 && print(w.io, " xmlns=\"", NAMESPACE, "\"")
    for a in elements(ct)
        tag(a) == XS * "attribute" || continue
        kind, values = simple_of(w, attr(a, "type"))
        print(
            w.io,
            " ",
            attr(a, "name"),
            "=\"",
            escape(value_text(w, attr(a, "name"), kind, values)),
            "\"",
        )
    end
    println(w.io, ">")
    push!(w.stack, ct)
    for c in elements(ct)
        t = tag(c)
        (t == XS * "sequence" || t == XS * "choice") && write_compositor!(w, c, depth + 1)
    end
    pop!(w.stack)
    indent(w, depth)
    println(w.io, "</", name, ">")
    return nothing
end

# Whether writing `decl` would enter a complex type already being written.
function recursive(w::Writer, decl)
    ref = attr(decl, "ref")
    target = ref === nothing ? decl : w.schema.elements[localname(ref)]
    type = attr(target, "type")
    (type === nothing || !haskey(w.schema.complex, localname(type))) && return false
    ct = w.schema.complex[localname(type)]
    return any(x -> x === ct, w.stack)
end

function write_particle!(w::Writer, p, depth::Int)
    t = tag(p)
    if t == XS * "element"
        if recursive(w, p)
            min_zero(p) || error("required recursive element $(attr(p, "name"))")
            return nothing
        end
        write_element!(w, p, depth)
    elseif t == XS * "sequence" || t == XS * "choice"
        write_compositor!(w, p, depth)
    end
    return nothing
end

function write_compositor!(w::Writer, c, depth::Int)
    parts = [
        e for e in elements(c) if tag(e) in (XS * "element", XS * "sequence", XS * "choice")
    ]
    if tag(c) == XS * "sequence"
        foreach(p -> write_particle!(w, p, depth), parts)
    elseif max_many(c)      # a repeated choice: every branch
        foreach(p -> write_particle!(w, p, depth), parts)
    else
        # a branch that recurses cannot be taken; the next one is
        ok = [p for p in parts if !(tag(p) == XS * "element" && recursive(w, p))]
        n = get(w.taken, c, 0)
        w.taken[c] = n + 1
        write_particle!(w, pick(ok, n + 1), depth)
    end
    return nothing
end

branches(c) =
    count(e -> tag(e) in (XS * "element", XS * "sequence", XS * "choice"), elements(c))

function document(schema::XSDTable.Schema, k::Int, taken::IdDict{XML.Node,Int})
    w = Writer(schema, k, IOBuffer(), XML.Node[], taken)
    println(w.io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
    println(
        w.io,
        "<!-- Synthetic ThermoML document $k, generated by test/tools/thermoml_fixtures.jl:",
    )
    println(w.io, "     valid against ThermoML.xsd, not physically meaningful. -->")
    write_element!(w, schema.elements["DataReport"], 0)
    return String(take!(w.io))
end

"""
    write_fixtures(xsd, dir) -> Vector{String}

Writes the synthetic documents of the schema `xsd` into `dir` and returns their paths.
"""
function write_fixtures(xsd::AbstractString, dir::AbstractString)
    schema, _ = XSDTable.read_schema(xsd)
    mkpath(dir)
    foreach(f -> endswith(f, ".xml") && rm(joinpath(dir, f)), readdir(dir))
    taken = IdDict{XML.Node,Int}()
    paths = String[]
    k = 0
    while k == 0 || any(((c, n),) -> n < branches(c), taken)
        k += 1
        k > 99 && error("the choices still have branches not taken after 99 documents")
        path = joinpath(dir, "all-elements-" * lpad(k, 2, '0') * ".xml")
        write(path, document(schema, k, taken))
        push!(paths, path)
    end
    return paths
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    xsd = isempty(ARGS) ? joinpath(@__DIR__, "..", "..", "dev", "ThermoML.xsd") : ARGS[1]
    dir = normpath(joinpath(@__DIR__, "..", "data", "thermoml"))
    paths = ThermoMLFixtures.write_fixtures(xsd, dir)
    println("wrote ", length(paths), " documents to ", dir)
    xmllint = Sys.which("xmllint")
    if xmllint === nothing
        println("xmllint is not on the path: the documents were not validated")
    else
        run(`$xmllint --noout --schema $xsd $paths`)
    end
end
