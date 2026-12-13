# What the ThermoML export writes, checked against the table of the schema (`xsd_table.jl`).
#
# The archive holds enumeration values that ThermoML.xsd (version 4.0) does not accept where
# they stand: phases newer than the schema ("Metastable liquid") and methods of one property
# group used in another. The export writes nothing the schema refuses:
#
# - a phase that the schema does not list becomes the phase it is a case of, and the value as
#   read becomes the description of the phase (`sPhaseDescription`);
# - an enumerated value (`eMethodName`, `ePurifMethod`, ...) with a free-text twin (`sMethodName`,
#   `sPurifMethod`, ...) moves to the twin;
# - any other value is left out, and the warning of the export counts it.

# Phases newer than the schema, and the phase of the schema they are a case of.
const PHASE_FALLBACK = Dict("Metastable liquid" => "Liquid")

const PHASE_DESCRIPTION = "sPhaseDescription"

"""
    conform_to_schema!(context, article::JObject) -> JObject

Bring the enumerated values of `article` (a `DataReport`) to those that ThermoML.xsd accepts
where they stand, as the comment of this file says; `context` counts what was changed
(`values_mapped`) and left out (`values_dropped`).
"""
function conform_to_schema!(context, article::JObject)
    conform_object!(context, article, XSD_ROOT)
    return article
end

function conform_object!(context, o::JObject, content::Int16)
    i = 1
    while i <= length(o.pairs)
        name, value = o.pairs[i]
        edge = xsd_edge(content, name)
        if edge == 0
            i += 1
            continue
        end
        child = XSD_EDGE_CHILD[edge]
        if child != 0
            for x in (value isa AbstractVector ? value : (value,))
                x isa JObject && conform_object!(context, x, child)
            end
            i += 1
            continue
        end
        enum = XSD_EDGE_ENUM[edge]
        if enum == 0 ||
           all(v -> !(v isa AbstractString) || v in XSD_ENUM_SETS[enum], items(value))
            i += 1
            continue
        end
        i = conform_value!(context, o, i, content, edge)
    end
    return o
end

items(value) = value isa AbstractVector ? value : (value,)

# Brings the pair `i` of `o` (an enumeration with a value the schema refuses) into line;
# returns the index of the next pair to look at.
function conform_value!(context, o::JObject, i::Int, content::Int16, edge::Int16)
    name, value = o.pairs[i]
    allowed = XSD_ENUM_SETS[XSD_EDGE_ENUM[edge]]
    good = Any[v for v in items(value) if !(v isa AbstractString) || v in allowed]
    bad = String[String(v) for v in items(value) if v isa AbstractString && v ∉ allowed]
    # a phase that is a case of one of the schema, described
    fallback = [get(PHASE_FALLBACK, v, "") for v in bad]
    if xsd_edge(content, PHASE_DESCRIPTION) != 0 && all(f -> f in allowed, fallback)
        o.pairs[i] =
            name => (value isa AbstractVector ? vcat(good, fallback) : only(fallback))
        any(p -> first(p) == PHASE_DESCRIPTION, o.pairs) ||
            insert_ordered!(o, content, PHASE_DESCRIPTION, join(bad, "; "))
        context.values_mapped += length(bad)
        return i + 1
    end
    # the free-text twin of the enumeration
    twin = startswith(name, "e") ? "s" * name[2:end] : ""
    twin_edge = isempty(twin) ? Int16(0) : xsd_edge(content, twin)
    removed = isempty(good)
    if removed
        deleteat!(o.pairs, i)
    else
        o.pairs[i] = name => (value isa AbstractVector ? good : only(good))
    end
    if twin_edge != 0 && XSD_EDGE_ENUM[twin_edge] == 0
        k = findfirst(p -> first(p) == twin, o.pairs)
        if k === nothing
            text = XSD_EDGE_REPEATED[twin_edge] ? Any[b for b in bad] : join(bad, "; ")
            insert_ordered!(o, content, twin, text)
        else
            old = last(o.pairs[k])
            o.pairs[k] =
                twin => (
                    old isa AbstractVector ? vcat(old, bad) :
                    join(vcat(String(old), bad), "; ")
                )
        end
        context.values_mapped += length(bad)
    else
        context.values_dropped += length(bad)
    end
    return removed ? i : i + 1
end

# Puts `name => value` among the pairs of `o` in the order of the schema.
function insert_ordered!(o::JObject, content::Int16, name::String, value)
    edge = xsd_edge(content, name)
    at = findfirst(p -> xsd_edge(content, first(p)) > edge, o.pairs)
    insert!(o.pairs, something(at, length(o.pairs) + 1), name => value)
    return o
end
