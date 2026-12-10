# The details of a citation that have no column of the reference table (ThermoML 4.0
# `CitationType`): kept as reference extras named `citation:<tag>`, and those of the
# document kind (`book`, `journal`, `thesis`, a choice of the schema) as
# `citation:<kind>:<tag>`. A list (`sEditor`) is one text joined by "; ".

# The elements of each kind of document, in the order of the schema.
const CITATION_KINDS = (
    "book" => ("sChapter", "sEdition", "sEditor", "sISBN", "sPublisher"),
    "journal" => ("sISSN", "sIssue", "sCODEN"),
    "thesis" => ("sDeg", "sDegInst", "sUMIPubNum"),
)

# The elements of a kind of document that the schema repeats.
const CITATION_LIST_TAGS = ("sEditor",)

# The enumerations of the schema for the text elements of a citation.
const CITATION_ENUMS = Dict(
    "eType" => (
        "book",
        "journal",
        "report",
        "patent",
        "thesis",
        "conferenceProceedings",
        "archivedDocument",
        "personalCorrespondence",
        "publishedTranslation",
        "unspecified",
    ),
    "eSourceType" => ("Original", "ChemicalAbstracts", "Other"),
    "eLanguage" => (
        "Chinese",
        "English",
        "French",
        "German",
        "Japanese",
        "Polish",
        "Russian",
        "Other language",
    ),
)

# The keywords of `citation = (; ...)` and the extra each one becomes. A keyword of a kind of
# document (`isbn`, `issn`, `degree`...) also says which kind it is.
const CITATION_KEYWORDS = (
    type = "citation:eType",
    source_type = "citation:eSourceType",
    origin = "citation:sDocumentOrigin",
    date = "citation:dateCit",
    language = "citation:eLanguage",
    url = "citation:urlCit",
    cas = "citation:sCASCit",
    id = "citation:sIDNum",
    location = "citation:sLocation",
    keywords = "keywords",
    abstract = "abstract",
    chapter = "citation:book:sChapter",
    edition = "citation:book:sEdition",
    editors = "citation:book:sEditor",
    isbn = "citation:book:sISBN",
    publisher = "citation:book:sPublisher",
    issn = "citation:journal:sISSN",
    issue = "citation:journal:sIssue",
    coden = "citation:journal:sCODEN",
    degree = "citation:thesis:sDeg",
    institution = "citation:thesis:sDegInst",
    umi = "citation:thesis:sUMIPubNum",
)

# The text of a value of `citation`: a list joined by "; " (editors, keywords), a date as
# ISO text.
citation_field_text(v::AbstractString) = String(strip(v))
citation_field_text(v::Symbol) = String(v)
citation_field_text(v::Dates.Date) = Dates.format(v, "yyyy-mm-dd")
citation_field_text(v::Integer) = string(v)
citation_field_text(v::AbstractVector) = join((citation_field_text(x) for x in v), "; ")
citation_field_text(v) = throw(
    ArgumentError(
        "a field of `citation` is text, a symbol, a date or a list of text, got $(typeof(v))",
    ),
)

"""
    citation_extras(citation) -> Vector{Pair{String,String}}

The reference extras of the keywords of `citation` (a `NamedTuple`, see
[`add_reference!`](@ref)), checked against the ThermoML schema: the enumerated fields take
one of its values, the date is `yyyy-mm-dd`, and the fields of only one kind of document
(book, journal or thesis) are given.
"""
function citation_extras(citation::NamedTuple)
    out = Pair{String,String}[]
    kinds = Set{String}()
    for (k, v) in pairs(citation)
        haskey(CITATION_KEYWORDS, k) || throw(
            ArgumentError(
                "unknown field $(repr(k)) of `citation`; the fields are $(join(keys(CITATION_KEYWORDS), ", "))",
            ),
        )
        v === nothing && continue
        key = CITATION_KEYWORDS[k]
        text = citation_field_text(v)
        isempty(text) && continue
        tag = last(split(key, ':'))
        if haskey(CITATION_ENUMS, tag)
            allowed = CITATION_ENUMS[tag]
            match = findfirst(a -> lowercase(a) == lowercase(text), allowed)
            match === nothing && throw(
                ArgumentError(
                    "`citation.$k` must be one of $(join(repr.(allowed), ", ")) (ThermoML $tag), got $(repr(text))",
                ),
            )
            text = allowed[match]
        elseif tag == "dateCit"
            occursin(r"^\d{4}-\d{2}-\d{2}$", text) || throw(
                ArgumentError(
                    "`citation.date` is a date or yyyy-mm-dd text, got $(repr(text))",
                ),
            )
        end
        parts = split(key, ':')
        length(parts) == 3 && push!(kinds, parts[2])
        push!(out, key => text)
    end
    length(kinds) <= 1 || throw(
        ArgumentError(
            "`citation` gives fields of $(join(sort!(collect(kinds)), " and ")); ThermoML takes the details of one kind of document only",
        ),
    )
    return out
end

# The reference extras of the kind of document of a parsed citation (`book`, `journal` or
# `thesis` object of the JSON of the archive).
function push_citation_kinds!(extras, citation)
    for (kind, tags) in CITATION_KINDS
        obj = jfield(citation, kind)
        obj isa AbstractDict || continue
        for tag in tags
            text =
                tag in CITATION_LIST_TAGS ? join(jstrings(jfield(obj, tag)), "; ") :
                jstr(obj, tag)
            isempty(text) || push!(extras, "citation:" * kind * ":" * tag => text)
        end
    end
    return extras
end
