# ThermoML export: the points of a selection as ThermoML documents, in the JSON form of the
# NIST/TRC archive (`name.thermoml.json`) and as the XML the standard defines (one
# `DataReport` per article, in the directory `name.thermoml/`).
#
# Both come from one tree (`JObject`) built in the order of the elements of the schema
# (ThermoML.xsd, version 4.0; the archive uses ThermoML 2.0 documents), so a document is
# valid against the schema when its XML form is. What the package does not keep is absent,
# not invented; the exceptions are said in the docstring of `export_points`:
#
# - a count of significant digits the source did not give is taken from the number as
#   written (the schema requires one);
# - a property without a method gets the free text "method not stated", because the schema
#   requires one;
# - the uncertainty of a point is always written; the evaluation of the property
#   (method, level of confidence, coverage factor) only when the method is known, because the
#   schema makes the method part of it (a warning counts what is left out).

const THERMOML_NAMESPACE = "http://www.iupac.org/namespaces/ThermoML"
const THERMOML_VERSION = (2, 0)

# ----------------------------------------------------------------------------------
# What the export needs besides the columns
# ----------------------------------------------------------------------------------

"""
Per-export state: the extra fields of the rows that are written (one scan of the sparse
table instead of one per article), the steps of the samples that are written, and counters
of what had to be derived or left out.
"""
mutable struct ThermomlContext
    ds::Dataset
    reference_extras::Dict{Int32,ExtraPairs}
    experiment_extras::Dict{Int32,ExtraPairs}
    row_extras::Dict{Int32,ExtraPairs}
    steps::Dict{Int32,Vector{Int32}}
    experiment_conditions::Dict{Int32,Vector{Int32}}   # constraints and phases
    row_conditions::Dict{Int32,Vector{Int32}}          # variables of the selected points
    derived_digits::Int
    levels_without_method::Int
    states_not_exported::Int   # state variables the schema has no element for
    phase_meanings::Dict{Int32,PhaseMeaning}   # what ThermoML calls each phase of the points
    uncertainty_terms::Dict{Tuple{UInt8,Int32},Vector{Int32}}   # by (scope, row)
    shared_terms::Int          # uncertainties of whole experiments, which have no element
    written_terms::Set{Int32}
    # the samples of each reference that is written, and how many experiments it has: an
    # article written whole lists the compounds of its samples that no written block uses
    reference_samples::Dict{Int32,Vector{Int32}}
    reference_experiments::Dict{Int32,Int}
    values_mapped::Int    # enumerated values the schema refuses, written another way
    values_dropped::Int   # and left out (see `conform_to_schema!`)
    # the points given as an upper (1) or a lower (2) limit, `nothing` when there are none
    limits::Union{Nothing,Vector{UInt8}}
end

function ThermomlContext(view::DataView)
    ds = view.dataset
    m, ex = ds.measurements, ds.experiments
    wanted_reference = falses(length(ds.references))
    wanted_experiment = falses(length(ex))
    wanted_row = falses(length(m))
    selected_row = falses(length(m))
    wanted_sample = falses(length(ds.samples))
    seen = Set{NTuple{5,Int32}}()
    for r in view.rows
        selected_row[r] = true
        e = m.experiment[r]
        if !wanted_experiment[e]
            wanted_experiment[e] = true
            wanted_reference[ex.reference[e]] = true
            for i = 1:Int(ex.ncomp[e])
                s = ex.samples[i][e]
                s == NO_ID || (wanted_sample[s] = true)
            end
        end
        # the extras of one point of each block are enough (those of a property are stored
        # once for its block); a point outside any block (data of the user) has its own
        b = m.block[r]
        if b == NO_ID
            wanted_row[r] = true
        else
            key = (e, m.property[r], m.method[r], m.phase[r], b)
            key in seen || (push!(seen, key); wanted_row[r] = true)
        end
    end

    context = ThermomlContext(
        ds,
        Dict{Int32,ExtraPairs}(),
        Dict{Int32,ExtraPairs}(),
        Dict{Int32,ExtraPairs}(),
        Dict{Int32,Vector{Int32}}(),
        Dict{Int32,Vector{Int32}}(),
        Dict{Int32,Vector{Int32}}(),
        0,
        0,
        0,
        phase_meanings(view),
        exported_terms(ds, selected_row, wanted_experiment)...,
        Set{Int32}(),
        Dict{Int32,Vector{Int32}}(),
        Dict{Int32,Int}(),
        0,
        0,
        limit_codes(ds),
    )
    for e in eachindex(ex.reference)
        r = ex.reference[e]
        wanted_reference[r] && (
            context.reference_experiments[r] =
                get(context.reference_experiments, r, 0) + 1
        )
    end
    st = ds.samples
    for s in eachindex(st.reference)
        wanted_reference[st.reference[s]] || continue
        push!(get!(Vector{Int32}, context.reference_samples, st.reference[s]), Int32(s))
        wanted_sample[s] = true
    end
    cd = ds.conditions
    for i in eachindex(cd.row)
        row = cd.row[i]
        if cd.scope[i] == 1
            wanted_experiment[row] &&
                push!(get!(Vector{Int32}, context.experiment_conditions, row), i)
        else
            selected_row[row] && push!(get!(Vector{Int32}, context.row_conditions, row), i)
        end
    end
    t = ds.extras
    # the extras shared by the points of a block are stored once, on its first point
    wanted_block = Set{Int32}(m.block[r] for r in eachindex(wanted_row) if wanted_row[r])
    block_extras = Dict{Int32,ExtraPairs}()
    for i in eachindex(t.row)
        code, row = t.scope[i], t.row[i]
        target =
            code == 1 ? (wanted_reference[row] ? context.reference_extras : nothing) :
            code == 3 ? (wanted_experiment[row] ? context.experiment_extras : nothing) :
            code == 4 ? (wanted_row[row] ? context.row_extras : nothing) :
            code == 5 ? (row in wanted_block ? block_extras : nothing) : nothing
        target === nothing && continue
        value = t.text[i] == NO_ID ? t.number[i] : pool_string(ds.extra_texts, t.text[i])
        push!(get!(ExtraPairs, target, row), pool_string(ds.extra_keys, t.key[i]) => value)
    end
    # a point's own extras come after those of its block, so they win
    for r in eachindex(wanted_row)
        wanted_row[r] || continue
        pairs = get(block_extras, m.block[r], nothing)
        pairs === nothing && continue
        context.row_extras[Int32(r)] =
            vcat(pairs, get(context.row_extras, Int32(r), ExtraPairs()))
    end
    ps = ds.purity_steps
    for i in eachindex(ps.sample)
        wanted_sample[ps.sample[i]] &&
            push!(get!(Vector{Int32}, context.steps, ps.sample[i]), i)
    end
    return context
end

function extra_value(pairs::Union{Nothing,ExtraPairs}, key::AbstractString)
    pairs === nothing && return nothing
    for k = length(pairs):-1:1
        pairs[k].first == key && return pairs[k].second
    end
    return nothing
end

function extra_string(pairs, key)
    value = extra_value(pairs, key)
    return value isa String ? value : ""
end

# Every text of `key`, in order (a key that repeats, such as the citations of a method).
function extra_strings(pairs::Union{Nothing,ExtraPairs}, key::AbstractString)
    pairs === nothing && return String[]
    return String[p.second for p in pairs if p.first == key && p.second isa String]
end

# ----------------------------------------------------------------------------------
# Evaluated and predicted properties
# ----------------------------------------------------------------------------------

# The `CriticalEvaluation` or the `Prediction` that takes the place of the method of a property
# (as a pair of its tag and its object), from the extras of its block; `nothing` for an
# experiment, or for a prediction without its type, which the schema requires.
function provenance_object(extras)
    kind = extra_string(extras, METHOD_KIND_KEY)
    texts(pairs...) = JObject(
        Pair{String,Any}[
            tag => extra_string(extras, key) for
            (tag, key) in pairs if !isempty(extra_string(extras, key))
        ],
    )
    citations =
        Any[citation_object(text) for text in extra_strings(extras, METHOD_REFERENCE_KEY)]
    if kind == "evaluated"
        label = extra_string(extras, "evaluation")
        k = findfirst(p -> p.second == label, EVALUATION_KINDS)
        tag = k === nothing ? "SingleProp" : EVALUATION_KINDS[k].first
        o = if tag == "SingleProp"
            texts("sEvalSinglePropDescription" => "method_description")
        elseif tag == "MultiProp"
            texts(
                "sEvalMultiPropList" => "evaluation_properties",
                "sEvalMultiPropDescription" => "method_description",
            )
        else
            texts(
                "sEvalEOSName" => "method_name",
                "sEvalEOSDescription" => "method_description",
            )
        end
        isempty(citations) || add!(o, EVALUATION_REFERENCES[tag], citations)
        return "CriticalEvaluation" => JObject(tag => o)
    elseif kind == "predicted"
        type = extra_string(extras, "prediction_type")
        isempty(type) && return nothing
        o = JObject("ePredictionType" => type)
        foreach(
            p -> add!(o, p.first, p.second),
            texts(
                "sPredictionMethodName" => "method_name",
                "sPredictionMethodDescription" => "method_description",
            ).pairs,
        )
        isempty(citations) || add!(o, "PredictionMethodRef", citations)
        return "Prediction" => o
    end
    return nothing
end

# The element of the citations of each kind of evaluation.
const EVALUATION_REFERENCES = Dict(
    "SingleProp" => "EvalSinglePropRef",
    "MultiProp" => "EvalMultiPropRef",
    "EquationOfState" => "EvalEOSRef",
)

# A citation kept as JSON text, written back in the order of the schema (`CitationType`).
citation_object(text::AbstractString) = schema_object(JSON.parse(text), CITATION_CONTENT)

const CITATION_CONTENT = XSD_EDGE_CHILD[xsd_edge(XSD_ROOT, "Citation")]

function schema_object(tree::AbstractDict, content::Int16)
    order(name) = (e = xsd_edge(content, name); e == 0 ? typemax(Int) : Int(e))
    o = JObject()
    for name in sort!(collect(String.(keys(tree))); by = order)
        edge = xsd_edge(content, name)
        child = edge == 0 ? Int16(0) : XSD_EDGE_CHILD[edge]
        add!(o, name, schema_value(tree[name], child))
    end
    return o
end

schema_value(x::AbstractVector, child::Int16) = Any[schema_value(v, child) for v in x]
schema_value(x::AbstractDict, child::Int16) = schema_object(x, child)
schema_value(x, ::Int16) = x

# ----------------------------------------------------------------------------------
# Numbers
# ----------------------------------------------------------------------------------

"""
    significant_digits(x) -> Int

Significant digits of `x` as it is written (shortest round-trip form, trailing zeros of a
whole number not counted). The schema requires a count next to every value; this is the
count used when the source did not give one.
"""
function significant_digits(x::Real)
    (isfinite(x) && x != 0) || return 1
    text = lowercase(string(Float64(abs(x))))::String
    mantissa = String(first(split(text, 'e')))
    if occursin('.', mantissa)
        parts = split(mantissa, '.')
        whole = String(parts[1])
        fraction = String(parts[2])
        fraction == "0" && (fraction = "")
        digits::String = lstrip(whole * fraction, '0')
        isempty(whole) || whole == "0" || (digits = whole * fraction)
        whole == "0" && (digits = lstrip(fraction, '0'))
        isempty(fraction) && (digits = rstrip(digits, '0'))
        return max(length(digits), 1)
    end
    return max(length(rstrip(lstrip(mantissa, '0'), '0')), 1)
end

function digits_or_derived!(context::ThermomlContext, stored::Integer, x::Real)
    stored != NO_DIGITS && return Int(stored)
    context.derived_digits += 1
    return significant_digits(x)
end

# A percentage stored as a fraction, written back without the noise of the division.
percent_value(x::Real) = round(100 * Float64(x); sigdigits = 12)

# ----------------------------------------------------------------------------------
# Citation and compounds
# ----------------------------------------------------------------------------------

function thermoml_citation(context::ThermomlContext, ref::Int32)
    citation = JObject()
    ref == NO_ID && return citation
    rf = context.ds.references
    extras = get(context.reference_extras, ref, nothing)
    text(tag) = extra_string(extras, "citation:" * tag)
    put!(name, value) = isempty(value) || add!(citation, name, value)
    # the TRC reference id needs all four parts in the schema; an incomplete one is left out
    # (a paper of one author has an empty `sAuthor2`, which the schema accepts)
    trc_parts =
        [text("TRCRefID:" * tag) for tag in ("yrYrPub", "sAuthor1", "sAuthor2", "nAuthorn")]
    if !isempty(trc_parts[1]) && !isempty(trc_parts[2]) && !isempty(trc_parts[4])
        year, author1, author2, count = trc_parts
        add!(
            citation,
            "TRCRefID",
            JObject(
                "yrYrPub" => something(tryparse(Int, year), 0),
                "sAuthor1" => author1,
                "sAuthor2" => author2,
                "nAuthorn" => something(tryparse(Int, count), 0),
            ),
        )
    end
    put!("eType", text("eType"))
    put!("eSourceType", text("eSourceType"))
    put!("sDocumentOrigin", text("sDocumentOrigin"))
    isempty(rf.authors[ref]) || add!(citation, "sAuthor", Any[a for a in rf.authors[ref]])
    put!("sPubName", rf.journal[ref])
    rf.year[ref] > 0 && add!(citation, "yrPubYr", Int(rf.year[ref]))
    put!("dateCit", text("dateCit"))
    put!("sTitle", rf.title[ref])
    put!("sAbstract", extra_string(extras, "abstract"))
    keywords = extra_string(extras, "keywords")
    isempty(keywords) ||
        add!(citation, "sKeyword", Any[String(k) for k in split(keywords, "; ")])
    put!("eLanguage", text("eLanguage"))
    put!("sDOI", rf.doi[ref])
    put!("urlCit", text("urlCit"))
    put!("sCASCit", text("sCASCit"))
    put!("sIDNum", text("sIDNum"))
    put!("sLocation", text("sLocation"))
    put!("sVol", rf.volume[ref])
    put!("sPage", rf.pages[ref])
    # the kind of document is a choice of the schema: the first one with details
    for (kind, tags) in CITATION_KINDS
        details = JObject()
        for tag in tags
            value = text(kind * ":" * tag)
            isempty(value) && continue
            add!(
                details,
                tag,
                tag in CITATION_LIST_TAGS ? Any[String(v) for v in split(value, "; ")] :
                value,
            )
        end
        if !isempty(details.pairs)
            add!(citation, kind, details)
            break
        end
    end
    return citation
end

# `analysis` and `purification` of a step: the enumerated methods, then the free text.
function method_lists!(
    o::JObject,
    enum_name,
    text_name,
    names::Vector{String},
    text::String,
)
    isempty(names) || add!(o, enum_name, Any[n for n in names])
    # several texts are kept joined by "; " (see the parser)
    isempty(text) || add!(o, text_name, Any[String(t) for t in split(text, "; ")])
    return o
end

# The rows of the kinds of each compound (see `CompoundKindTable`).
function compound_kind_rows(ds::Dataset)
    t = ds.compound_kinds
    out = Dict{Int32,Vector{Int32}}()
    for i in eachindex(t.compound)
        push!(get!(Vector{Int32}, out, t.compound[i]), Int32(i))
    end
    return out
end

# An identifier of an organization, stored as "organization: identifier".
function split_org_id(text::AbstractString)
    k = findfirst(": ", text)
    k === nothing && return ("", String(text))
    return (String(text[1:(first(k)-1)]), String(text[(last(k)+1):end]))
end

# The kind of a compound (the choice of the schema: polymer, ion, biomaterial or a mixture of
# fixed composition) and its speciation state, in the order of the schema.
function compound_kind_objects!(o::JObject, ds::Dataset, rows, local_number)
    t = ds.compound_kinds
    kind_object = JObject()
    kind = :none
    parts = Any[]
    speciation = ""
    for i in rows
        f = COMPOUND_KIND_FIELDS[t.field[i]]
        text = f.text ? pool_string(ds.extra_texts, t.text[i]) : ""
        if f.name === :speciation_state
            speciation = text
        elseif f.name === :amount
            kind = :multicomponent
            number = get(local_number, t.component[i], 0)
            number == 0 || push!(
                parts,
                JObject("RegNum" => JObject("nOrgNum" => number), "nAmount" => t.value[i]),
            )
        elseif f.kind in COMPOUND_KINDS
            kind = f.kind
            add!(
                kind_object,
                f.tag,
                f.text ? text : f.name === :charge ? round(Int, t.value[i]) : t.value[i],
            )
        end
    end
    if kind === :multicomponent
        isempty(parts) || add!(o, "MulticomponentSubstance", JObject("Component" => parts))
    elseif kind !== :none
        # the elements of a kind in the order of the schema
        ordered = JObject()
        for f in COMPOUND_KIND_FIELDS
            f.kind === kind || continue
            for (name, value) in kind_object.pairs
                name == f.tag && add!(ordered, name, value)
            end
        end
        add!(o, String(kind), ordered)
    end
    isempty(speciation) || add!(o, "eSpeciationState", speciation)
    return o
end

function thermoml_purity_step(context::ThermomlContext, i::Integer)
    ds = context.ds
    ps = ds.purity_steps
    step = JObject("nStep" => Int(ps.step[i]))
    purification = pool_strings(ds.purifications, ps.purification[i])
    purification_text = pool_string(ds.extra_texts, ps.purification_text[i])
    method_lists!(step, "ePurifMethod", "sPurifMethod", purification, purification_text)
    function put!(name, x, stored)
        isnan(x) && return nothing
        percent = percent_value(x)
        add!(step, name, percent)
        add!(step, name * "Digits", digits_or_derived!(context, stored, percent))
        return nothing
    end
    # the digits are in the order of `PURITY_DIGIT_FIELDS`; the schema lists mole before mass
    d = ps.digits
    put!("nPurityMol", ps.mole[i], d[2][i])
    put!("nPurityMass", ps.mass[i], d[1][i])
    put!("nPurityVol", ps.volume[i], d[3][i])
    put!("nUnknownPerCent", ps.unknown[i], d[4][i])
    put!("nWaterMassPerCent", ps.water_mass[i], d[5][i])
    put!("nWaterMolPerCent", ps.water_mole[i], d[6][i])
    put!("nHalideMolPerCent", ps.halide_mole[i], d[8][i])
    put!("nHalideMassPerCent", ps.halide_mass[i], d[7][i])
    analysis = pool_strings(ds.analyses, ps.analysis[i])
    analysis_text = pool_string(ds.extra_texts, ps.analysis_text[i])
    method_lists!(step, "eAnalMeth", "sAnalMeth", analysis, analysis_text)
    return step
end

function thermoml_sample(context::ThermomlContext, s::Integer)
    ds = context.ds
    st = ds.samples
    sample = JObject("nSampleNm" => Int(st.number[s]))
    origin = pool_string(ds.origins, st.origin[s])
    isempty(origin) || add!(sample, "eSource", origin)
    status = pool_string(ds.statuses, st.status[s])
    isempty(status) || add!(sample, "eStatus", status)
    steps = get(context.steps, Int32(s), Int32[])
    isempty(steps) || add!(
        sample,
        "purity",
        Any[
            thermoml_purity_step(context, i) for
            i in sort(steps; by = i -> ds.purity_steps.step[i])
        ],
    )
    return sample
end

# ----------------------------------------------------------------------------------
# Properties
# ----------------------------------------------------------------------------------

"One ThermoML `Property` of an experiment: the identifying key and what the block needs."
# The extras of a point that describe its property rather than the point (`property_extras`
# and `property_extras_with_ids` of the parser): two points that differ in one of them belong
# to two properties of the block (the mole fraction of component 1 and of component 2 in one
# phase, for example).
const PROPERTY_EXTRA_KEYS = (
    "property_component",
    "property_name",
    "presentation",
    "solvent",
    "solvent_ids",
    "standard_state",
    "reference_state",
    "reference_phase",
    "reference_phase_ids",
    "reference_phase_detail",
    "reference_phase_bio",
    "reference_temperature_K",
    "reference_temperature_digits",
    "reference_pressure_kPa",
    "reference_pressure_digits",
    "phase_ids",
    "phase_detail",
    "phase_bio",
    "uncertainty_evaluation_text",
    "uncertainty_method",
    "uncertainty_evaluator",
    "uncertainty_level",
    "uncertainty_coverage",
    "uncertainty_assessment",
    METHOD_KIND_KEY,
    "evaluation",
    "prediction_type",
    "method_name",
    "method_description",
    "evaluation_properties",
    METHOD_REFERENCE_KEY,
)

function property_signature(extras::Union{Nothing,ExtraPairs})
    extras === nothing && return ""
    io = IOBuffer()
    for key in PROPERTY_EXTRA_KEYS
        value = extra_value(extras, key)
        value === nothing || print(io, key, '=', value, '\x1f')
    end
    return String(take!(io))
end

struct PropertyVariant
    property::Int32
    method::Int32
    phase::Int32
    level::Float64
    coverage::Float64
    unc_method::Int32
    number::Int
    row::Int32          # a row that shows the property-level extras
end

function strip_qualifier(label::AbstractString)
    endswith(label, ']') || return String(label)
    i = findlast(" [", label)
    return i === nothing ? String(label) : String(SubString(label, 1, first(i) - 1))
end

function property_name(pr::PropertyTable, property::Integer, extras)
    raw = extra_string(extras, "property_name")
    isempty(raw) || return raw
    label, unit = pr.label[property], pr.unit[property]
    return isempty(unit) ? label : string(label, ", ", unit)
end

# The component a property is about, as a local compound number, or 0.
function property_component(ctx::ThermomlContext, e::Integer, local_number, extras)
    name = extra_string(extras, "property_component")
    isempty(name) && return 0
    ds, ex = ctx.ds, ctx.ds.experiments
    for i = 1:Int(ex.ncomp[e])
        c = ex.components[i][e]
        ct = ds.compounds
        (name in ct.names[c] || name == ct.formula[c] || name == ct.inchikey[c]) &&
            return local_number[c]
    end
    return 0
end

# `RegNum` elements for compounds stored as the text "id,id" (positions in the compound table).
function reg_nums(text::AbstractString, local_number)
    list = Any[]
    isempty(text) && return list
    for part in split(text, ',')
        n = get(local_number, parse(Int32, part), 0)
        n == 0 || push!(list, JObject("nOrgNum" => n))
    end
    return list
end

# What the source said of a phase besides its name: a crystal lattice of the schema, or a
# description.
function phase_detail!(o::JObject, detail::AbstractString)
    isempty(detail) && return o
    return add!(
        o,
        detail in CRYSTAL_LATTICES ? "eCrystalLatticeType" : "sPhaseDescription",
        detail,
    )
end

# The state of a biomaterial: one of the schema, or a text.
bio_state!(o::JObject, bio::AbstractString) =
    isempty(bio) ? o : add!(o, bio in BIO_STATES ? "eBioState" : "sBioState", bio)

# The schema allows one `RegNum` in a phase of a property: the first compound is kept. A
# detail stated by the source takes the place of the description of the phase.
function phase_object(
    name,
    phase,
    text,
    local_number;
    description = "",
    detail = "",
    bio = "",
)
    o = JObject(name => phase)
    phase_detail!(o, isempty(detail) ? description : detail)
    regnum = reg_nums(text, local_number)
    isempty(regnum) || add!(o, "RegNum", first(regnum))
    bio_state!(o, bio)
    return o
end

# The assessment number of the source; 1 when it gave none.
assessment_number(x::Real) = isnan(x) ? 1 : round(Int, x)

function thermoml_property(
    context::ThermomlContext,
    e::Integer,
    variant::PropertyVariant,
    local_number,
    ids::AbstractVector{Int32} = NO_TERMS,
)
    ds = context.ds
    pr = ds.properties
    extras = get(context.row_extras, variant.row, nothing)
    group = pool_string(ds.groups, pr.group[variant.property])
    isempty(group) && (group = "Property")
    named = JObject("ePropName" => property_name(pr, variant.property, extras))
    method = pool_string(ds.methods, variant.method)
    provenance = provenance_object(extras)
    if provenance !== nothing
        add!(named, provenance.first, provenance.second)
    elseif isempty(method)
        # the schema wants a method for every property; say that none was given
        add!(named, "sMethodName", "method not stated")
    else
        free = haskey(ds.method_texts.index, method)
        add!(named, free ? "sMethodName" : "eMethodName", method)
    end
    method_id = JObject("PropertyGroup" => JObject(group => named))
    component = property_component(context, e, local_number, extras)
    component == 0 || add!(method_id, "RegNum", JObject("nOrgNum" => component))
    p = JObject("nPropNumber" => variant.number, "Property-MethodID" => method_id)
    meaning = get(context.phase_meanings, variant.phase, nothing)
    meaning === nothing || add!(
        p,
        "PropPhaseID",
        phase_object(
            "ePropPhase",
            meaning.name,
            extra_string(extras, "phase_ids"),
            local_number;
            description = meaning.description,
            detail = extra_string(extras, "phase_detail"),
            bio = extra_string(extras, "phase_bio"),
        ),
    )
    presentation = extra_string(extras, "presentation")
    add!(p, "ePresentation", isempty(presentation) ? "Direct value, X" : presentation)
    reference_state = extra_string(extras, "reference_state")
    isempty(reference_state) || add!(p, "eRefStateType", reference_state)
    for (key, name) in
        (("reference_temperature", "nRefTemp"), ("reference_pressure", "nRefPressure"))
        x = extra_value(extras, key * (name == "nRefTemp" ? "_K" : "_kPa"))
        if x isa Float64
            add!(p, name, x)
            d = extra_value(extras, key * "_digits")
            stored = d isa Float64 ? UInt8(d) : NO_DIGITS
            add!(p, name * "Digits", digits_or_derived!(context, stored, x))
        end
    end
    reference_phase = extra_string(extras, "reference_phase")
    isempty(reference_phase) || add!(
        p,
        "RefPhaseID",
        phase_object(
            "eRefPhase",
            reference_phase,
            extra_string(extras, "reference_phase_ids"),
            local_number;
            detail = extra_string(extras, "reference_phase_detail"),
        ),
    )
    solvent = reg_nums(extra_string(extras, "solvent_ids"), local_number)
    isempty(solvent) || add!(p, "Solvent", JObject("RegNum" => solvent))
    standard_state = extra_string(extras, "standard_state")
    isempty(standard_state) || add!(p, "eStandardState", standard_state)
    unc_method = pool_string(ds.unc_methods, variant.unc_method)
    column = assessment_number(ds.measurements.assessment[variant.row])
    u = nothing
    defined = extra_string(extras, "uncertainty_method")
    if isempty(unc_method) && !isempty(defined)
        # a combined uncertainty that none of the points has (see the parser)
        number = extra_value(extras, "uncertainty_assessment")
        u = JObject("nCombUncertAssessNum" => number isa Float64 ? round(Int, number) : 1)
        evaluator = extra_string(extras, "uncertainty_evaluator")
        isempty(evaluator) || add!(u, "sCombUncertEvaluator", evaluator)
        add!(u, "eCombUncertEvalMethod", defined)
        text = extra_string(extras, "uncertainty_evaluation_text")
        isempty(text) || add!(u, "sCombUncertEvalMethod", text)
        k = extra_value(extras, "uncertainty_coverage")
        k isa Float64 && add!(u, "nCombCoverageFactor", k)
        level = extra_value(extras, "uncertainty_level")
        level isa Float64 &&
            add!(u, "nCombUncertLevOfConfid", round(100 * level; sigdigits = 12))
    elseif isempty(unc_method)
        # the schema ties the level of confidence and the coverage factor to the method
        isnan(variant.level) && isnan(variant.coverage) ||
            (context.levels_without_method += 1)
    else
        u = JObject("nCombUncertAssessNum" => column)
        evaluator = pool_string(ds.evaluators, ds.measurements.evaluator[variant.row])
        isempty(evaluator) || add!(u, "sCombUncertEvaluator", evaluator)
        add!(u, "eCombUncertEvalMethod", unc_method)
        text = extra_string(extras, "uncertainty_evaluation_text")
        isempty(text) || add!(u, "sCombUncertEvalMethod", text)
        isnan(variant.coverage) || add!(u, "nCombCoverageFactor", variant.coverage)
        isnan(variant.level) ||
            add!(u, "nCombUncertLevOfConfid", round(100 * variant.level; sigdigits = 12))
    end
    block = ds.measurements.block[variant.row]
    plan = uncertainty_definitions!(
        p,
        context,
        "Prop",
        ids;
        column,
        column_object = u,
        block_ids = block == NO_ID ? NO_TERMS : term_ids(context, 0x05, block),
    )
    return p, plan
end

# ----------------------------------------------------------------------------------
# One article
# ----------------------------------------------------------------------------------

function variable_object(
    number,
    type_name,
    type_value,
    component = 0,
    phase = "",
    phase_component = 0,
    detail = "",
)
    id = JObject("VariableType" => JObject(type_name => type_value))
    component == 0 || add!(id, "RegNum", JObject("nOrgNum" => component))
    v = JObject("nVarNumber" => number, "VariableID" => id)
    if !isempty(phase)
        p = JObject("eVarPhase" => phase)
        phase_detail!(p, detail)
        phase_component == 0 || add!(p, "RegNum", JObject("nOrgNum" => phase_component))
        add!(v, "VarPhaseID", p)
    end
    return v
end

# The compound stored as the extra `key` of an experiment, as a local number, or 0.
function extra_compound(extras, key, local_number)
    id = extra_value(extras, key)
    id isa Float64 || return 0
    return get(local_number, Int32(round(id)), 0)
end

# `RegNum` elements for compounds of the dataset, numbered as in the article.
function reg_nums(ids::AbstractVector{Int32}, local_number)
    list = Any[]
    for c in ids
        n = get(local_number, c, 0)
        n == 0 || push!(list, JObject("nOrgNum" => n))
    end
    return list
end

# The state variables of the points `rs` of one experiment, one group per quantity that the
# schema can write: the value of each point in the unit the schema prescribes (`NaN` when the
# point does not state it) and whether it is the same at every point (a constraint).
struct ThermomlStateGroup
    quantity::UInt8
    values::Vector{Float64}
    digits::Vector{UInt8}
    constant::Bool
end

function thermoml_state_groups(context::ThermomlContext, rs::Vector{Int32})
    ds = context.ds
    st = ds.states
    groups = ThermomlStateGroup[]
    isempty(st.row) && return groups
    values = Dict{UInt8,Vector{Float64}}()
    digits = Dict{UInt8,Vector{UInt8}}()
    order = UInt8[]
    for (j, r) in enumerate(rs), i in state_rows(st, r)
        code = st.quantity[i]
        q = STATE_QUANTITIES[code]
        if !q.thermoml
            context.states_not_exported += 1
            continue
        end
        v = get!(values, code) do
            push!(order, code)
            digits[code] = fill(NO_DIGITS, length(rs))
            fill(NaN, length(rs))
        end
        isnan(v[j]) || continue   # a second entry of the same quantity: the first is kept
        unit = pool_string(ds.state_units, st.unit[i])
        f = state_unit_factor(unit, q)
        v[j] = f == 1.0 ? st.value[i] : clean_float(st.value[i] * f)
        # the digits of the source describe the number as it wrote it
        f == 1.0 && (digits[code][j] = st.digits[i])
    end
    for code in order
        v, d = values[code], digits[code]
        constant = length(rs) > 1 && all(!isnan, v) && allequal(v) && allequal(d)
        push!(groups, ThermomlStateGroup(code, v, d, constant))
    end
    return groups
end

# The state variables in place of the pressure (see `StateTable`) that a constraint states, added
# to `constraints`: a quantity with the same value at every point is written as a constraint,
# otherwise as a variable. Returns the groups of the states of the points and the phase of the
# system (`""` when it has several).
function state_constraints!(constraints, context::ThermomlContext, rs, phases)
    ds = context.ds
    state_groups = thermoml_state_groups(context, rs)
    phase_names = unique(first.(phases))
    system_phase = length(phase_names) == 1 ? phase_names[1] : ""
    for g in state_groups
        g.constant || continue
        id = JObject(
            "ConstraintType" => JObject(
                "eMiscellaneous" => thermoml_state_label(STATE_QUANTITIES[g.quantity]),
            ),
        )
        c = JObject("nConstraintNumber" => length(constraints) + 1, "ConstraintID" => id)
        isempty(system_phase) ||
            add!(c, "ConstraintPhaseID", JObject("eConstraintPhase" => system_phase))
        add!(c, "nConstraintValue", g.values[1])
        add!(c, "nConstrDigits", digits_or_derived!(context, g.digits[1], g.values[1]))
        # the uncertainties of the state of the first point, which the others repeat
        first_entry = state_entry(ds.states, rs[1], g.quantity)
        constraint_uncertainties!(
            c,
            context,
            term_ids(context, 0x04, first_entry),
            state_entry_factor(ds, first_entry),
        )
        for r in rs
            foreach(
                i -> written!(context, i),
                term_ids(context, 0x04, state_entry(ds.states, r, g.quantity)),
            )
        end
        push!(constraints, c)
    end
    return state_groups, system_phase
end

# Whether a constraint of the experiment `e` fixes its temperature, its pressure and the
# composition of each component (then they are not variables of its points).
function fixed_by_constraints(ds::Dataset, e, conditions, kinds)
    cd, ex = ds.conditions, ds.experiments
    n = length(kinds)
    fixed_T = fixed_P = false
    fixed_x = falses(n)
    for i in conditions
        (cd.role[i] == 1 && cd.group[i] != NO_ID) || continue
        group = pool_string(ds.condition_groups, cd.group[i])
        label = pool_string(ds.condition_labels, cd.label[i])
        if group == "eTemperature" && label == "Temperature, K"
            fixed_T = true
        elseif group == "ePressure" && label == "Pressure, kPa"
            fixed_P = true
        elseif group == "eComponentComposition"
            for k = 1:n
                if cd.component[i] == ex.components[k][e] && label == kinds[k]
                    fixed_x[k] = true
                end
            end
        end
    end
    return fixed_T, fixed_P, fixed_x
end

# The constraints of an experiment that are conditions (see `ConditionTable`), numbered from 1.
function condition_constraints(context::ThermomlContext, conditions, local_number)
    ds = context.ds
    cd = ds.conditions
    constraints = Any[]
    for i in conditions
        (cd.role[i] == 1 && cd.group[i] != NO_ID) || continue
        id = JObject(
            "ConstraintType" => JObject(
                pool_string(ds.condition_groups, cd.group[i]) =>
                    pool_string(ds.condition_labels, cd.label[i]),
            ),
        )
        component = cd.component[i] == NO_ID ? 0 : get(local_number, cd.component[i], 0)
        component == 0 || add!(id, "RegNum", JObject("nOrgNum" => component))
        c = JObject("nConstraintNumber" => length(constraints) + 1, "ConstraintID" => id)
        phase = pool_string(ds.phases, cd.phase[i])
        if !isempty(phase)
            o = JObject("eConstraintPhase" => phase)
            phase_detail!(o, pool_string(ds.condition_labels, cd.detail[i]))
            pc =
                cd.phase_component[i] == NO_ID ? 0 :
                get(local_number, cd.phase_component[i], 0)
            pc == 0 || add!(o, "RegNum", JObject("nOrgNum" => pc))
            add!(c, "ConstraintPhaseID", o)
        end
        add!(c, "nConstraintValue", cd.value[i])
        add!(c, "nConstrDigits", digits_or_derived!(context, cd.digits[i], cd.value[i]))
        constraint_uncertainties!(c, context, term_ids(context, 0x03, i))
        push!(constraints, c)
    end
    return constraints
end

function thermoml_experiment(
    context::ThermomlContext,
    e::Integer,
    rs::Vector{Int32},
    number::Integer,
    local_number,
)
    ds = context.ds
    m, ex = ds.measurements, ds.experiments
    n = Int(ex.ncomp[e])
    extras = get(context.experiment_extras, Int32(e), nothing)
    block = JObject("nPureOrMixtureDataNumber" => number)
    components = Any[]
    for i = 1:n
        o = JObject("RegNum" => JObject("nOrgNum" => local_number[ex.components[i][e]]))
        s = ex.samples[i][e]
        s == NO_ID || add!(o, "nSampleNm", Int(ds.samples.number[s]))
        push!(components, o)
    end
    add!(block, "Component", components)
    purpose = pool_string(ds.purposes, ex.purpose[e])
    isempty(purpose) || add!(block, "eExpPurpose", purpose)
    for (name, key) in (
        ("sCompiler", "compiler"),
        ("sContributor", "contributor"),
        ("dateDateAdded", "date_added"),
    )
        value = extra_string(extras, key)
        isempty(value) || add!(block, name, value)
    end

    # properties: one per (property, method, phase, what the source said of the property:
    # its component, solvent, presentation, ...), split further when the evaluation of the
    # uncertainty differs between the points
    variants = PropertyVariant[]
    by_key = Dict{NTuple{4,Int32},Vector{Int}}()
    signatures = Dict{String,Int32}()
    signature_id(extras) =
        get!(signatures, property_signature(extras), Int32(length(signatures) + 1))
    block_signature = Dict{Int32,Int32}()   # the extras of a block are on one of its points
    for r in rs
        b = m.block[r]
        (b == NO_ID || haskey(block_signature, b)) && continue
        own = get(context.row_extras, r, nothing)
        own === nothing || (block_signature[b] = signature_id(own))
    end
    variant_of_row = Vector{Int}(undef, length(rs))
    for (j, r) in enumerate(rs)
        b = m.block[r]
        sig =
            b == NO_ID ? signature_id(get(context.row_extras, r, nothing)) :
            get(() -> signature_id(nothing), block_signature, b)
        key = (m.property[r], m.method[r], m.phase[r], sig)
        list = get!(Vector{Int}, by_key, key)
        has_unc = !isnan(m.unc[r])
        found = 0
        for v in list
            variant = variants[v]
            if !has_unc
                found = v
                break
            elseif variant.unc_method == NO_ID
                variants[v] = PropertyVariant(
                    variant.property,
                    variant.method,
                    variant.phase,
                    m.unc_level[r],
                    m.unc_k[r],
                    m.unc_method[r],
                    variant.number,
                    variant.row,
                )
                found = v
                break
            elseif variant.unc_method == m.unc_method[r] &&
                   isequal(variant.level, m.unc_level[r]) &&
                   isequal(variant.coverage, m.unc_k[r])
                found = v
                break
            end
        end
        if found == 0
            push!(
                variants,
                PropertyVariant(
                    key[1],
                    key[2],
                    key[3],
                    has_unc ? m.unc_level[r] : NaN,
                    has_unc ? m.unc_k[r] : NaN,
                    has_unc ? m.unc_method[r] : NO_ID,
                    length(variants) + 1,
                    r,
                ),
            )
            found = length(variants)
            push!(list, found)
        end
        variant_of_row[j] = found
    end
    # the uncertainty terms of each point, and those of the property of each variant
    u = ds.uncertainties
    point_terms = [term_ids(context, 0x02, r) for r in rs]
    variant_terms = [Int32[] for _ in variants]
    for (j, ids) in enumerate(point_terms), i in ids
        u.quantity[i] == 0x01 && push!(variant_terms[variant_of_row[j]], i)
    end
    written = [
        thermoml_property(context, e, variant, local_number, variant_terms[v]) for
        (v, variant) in enumerate(variants)
    ]
    property_plans = last.(written)
    add!(block, "Property", Any[first(w) for w in written])

    # phases of the system (with the components they are stated for), from the conditions
    cd = ds.conditions
    conditions = get(context.experiment_conditions, Int32(e), Int32[])
    phases = Tuple{String,Int32}[]
    phase_row = Dict{Tuple{String,Int32},Int32}()   # the condition that states each phase
    for i in conditions
        cd.role[i] == 3 || continue
        name = pool_string(ds.condition_labels, cd.label[i])
        isempty(name) && continue
        entry = (name, cd.component[i])
        get!(phase_row, entry, i)
        entry in phases || push!(phases, entry)
    end
    if isempty(phases)
        names = String[]
        phase_text = extra_string(extras, "phases")
        isempty(phase_text) || append!(names, split(phase_text, "; "))
        if isempty(names)
            for variant in variants
                meaning = get(context.phase_meanings, variant.phase, nothing)
                meaning === nothing && continue
                for p in meaning.system
                    p in names || push!(names, p)
                end
            end
        end
        append!(phases, (name, NO_ID) for name in names)
    end
    # a state on the saturation curve has the phases in equilibrium in the block of data, which
    # is how the archive says that a point has no pressure because it is saturated
    for variant in variants
        meaning = get(context.phase_meanings, variant.phase, nothing)
        (meaning !== nothing && meaning.saturated) || continue
        for p in meaning.system
            any(entry -> first(entry) == p, phases) || push!(phases, (p, NO_ID))
        end
    end
    if !isempty(phases)
        # one `PhaseID` per phase and component: the schema allows a single `RegNum` in each
        objects = Any[]
        for (name, component) in phases
            o = JObject("ePhase" => name)
            i = get(phase_row, (name, component), Int32(0))
            i == 0 || phase_detail!(o, pool_string(ds.condition_labels, cd.detail[i]))
            number = component == NO_ID ? 0 : get(local_number, component, 0)
            number == 0 || add!(o, "RegNum", JObject("nOrgNum" => number))
            push!(objects, o)
        end
        add!(block, "PhaseID", objects)
    end

    # constraints: held fixed for the whole experiment
    constraints = condition_constraints(context, conditions, local_number)
    state_groups, system_phase = state_constraints!(constraints, context, rs, phases)
    isempty(constraints) || add!(block, "Constraint", constraints)

    # variables: only the conditions the points have
    # (what a constraint states is not repeated as a variable of every point)
    kinds = String[pool_string(ds.kinds, ex.kinds[i][e]) for i = 1:n]
    fixed_T, fixed_P, fixed_x = fixed_by_constraints(ds, e, conditions, kinds)
    has_T = !fixed_T && any(r -> !isnan(m.temperature[r]), rs)
    has_P = !fixed_P && any(r -> !isnan(m.pressure[r]), rs)
    has_x = Bool[
        !fixed_x[i] && !isempty(kinds[i]) && any(r -> !isnan(m.composition[i][r]), rs)
        for i = 1:n
    ]
    variables = Any[]
    var_T = var_P = 0
    var_x = zeros(Int, n)
    # the terms of a quantity of the points, and the definitions of its variable
    quantity_terms(q) = Int32[i for ids in point_terms for i in ids if u.quantity[i] == q]
    define!(v, ids) = uncertainty_definitions!(v, context, "Var", ids)
    plan_T = plan_P = NO_UNCERTAINTY_PLAN
    plan_x = fill(NO_UNCERTAINTY_PLAN, n)
    if has_T
        var_T = length(variables) + 1
        push!(
            variables,
            variable_object(
                var_T,
                "eTemperature",
                "Temperature, K",
                0,
                extra_string(extras, "variable_phase:temperature"),
                extra_compound(
                    extras,
                    "variable_phase_component:temperature",
                    local_number,
                ),
                extra_string(extras, "variable_phase_detail:temperature"),
            ),
        )
        plan_T = define!(variables[end], quantity_terms(0x02))
    end
    if has_P
        var_P = length(variables) + 1
        push!(
            variables,
            variable_object(
                var_P,
                "ePressure",
                "Pressure, kPa",
                0,
                extra_string(extras, "variable_phase:pressure"),
                extra_compound(extras, "variable_phase_component:pressure", local_number),
                extra_string(extras, "variable_phase_detail:pressure"),
            ),
        )
        plan_P = define!(variables[end], quantity_terms(0x03))
    end
    for i = 1:n
        has_x[i] || continue
        var_x[i] = length(variables) + 1
        push!(
            variables,
            variable_object(
                var_x[i],
                "eComponentComposition",
                kinds[i],
                local_number[ex.components[i][e]],
                extra_string(extras, "variable_phase:composition:" * string(i)),
                extra_compound(
                    extras,
                    "variable_phase_component:composition:" * string(i),
                    local_number,
                ),
                extra_string(extras, "variable_phase_detail:composition:" * string(i)),
            ),
        )
        plan_x[i] = define!(variables[end], quantity_terms(UInt8(3 + i)))
    end
    # the other variables, numbered after those, in the order they first appear
    other_number = Dict{NTuple{5,Int32},Int}()
    other_terms = Dict{Int,Vector{Int32}}()   # by the number of the variable
    for r in rs, i in get(context.row_conditions, r, Int32[])
        cd.group[i] == NO_ID && continue
        key =
            (cd.group[i], cd.label[i], cd.component[i], cd.phase[i], cd.phase_component[i])
        if haskey(other_number, key)
            append!(other_terms[other_number[key]], term_ids(context, 0x03, i))
            continue
        end
        number = length(variables) + 1
        other_number[key] = number
        other_terms[number] = copy(term_ids(context, 0x03, i))
        component = key[3] == NO_ID ? 0 : get(local_number, key[3], 0)
        push!(
            variables,
            variable_object(
                number,
                pool_string(ds.condition_groups, key[1]),
                pool_string(ds.condition_labels, key[2]),
                component,
                pool_string(ds.phases, key[4]),
                key[5] == NO_ID ? 0 : get(local_number, key[5], 0),
                pool_string(ds.condition_labels, cd.detail[i]),
            ),
        )
    end
    # the definitions of the other variables, once all their points are known
    other_plan = Dict{Int,UncertaintyPlan}()
    for (number, ids) in other_terms
        other_plan[number] = define!(variables[number], ids)
    end
    state_number = zeros(Int, length(state_groups))
    state_plan = fill(NO_UNCERTAINTY_PLAN, length(state_groups))
    for (k, g) in enumerate(state_groups)
        g.constant && continue
        state_number[k] = length(variables) + 1
        push!(
            variables,
            variable_object(
                state_number[k],
                "eMiscellaneous",
                thermoml_state_label(STATE_QUANTITIES[g.quantity]),
                0,
                system_phase,
            ),
        )
        ids = Int32[]
        for r in rs
            append!(ids, term_ids(context, 0x04, state_entry(ds.states, r, g.quantity)))
        end
        state_plan[k] = define!(variables[end], ids)
    end
    isempty(variables) || add!(block, "Variable", variables)

    numvalues = Any[]
    for (j, r) in enumerate(rs)
        values = Any[]
        function put_variable!(
            number,
            x,
            digits,
            plan = NO_UNCERTAINTY_PLAN,
            ids = NO_TERMS,
            factor = 1.0,
        )
            vv = JObject(
                "nVarNumber" => number,
                "nVarValue" => x,
                "nVarDigits" => digits_or_derived!(context, digits, x),
            )
            has_plan(plan) && variable_value_uncertainties!(vv, context, ids, plan, factor)
            return push!(values, vv)
        end
        quantity_ids(q) = Int32[i for i in point_terms[j] if u.quantity[i] == q]
        has_T &&
            !isnan(m.temperature[r]) &&
            put_variable!(
                var_T,
                m.temperature[r],
                m.temperature_digits[r],
                plan_T,
                quantity_ids(0x02),
            )
        has_P &&
            !isnan(m.pressure[r]) &&
            put_variable!(
                var_P,
                m.pressure[r],
                m.pressure_digits[r],
                plan_P,
                quantity_ids(0x03),
            )
        for i = 1:n
            (has_x[i] && !isnan(m.composition[i][r])) || continue
            put_variable!(
                var_x[i],
                m.composition[i][r],
                m.composition_digits[i][r],
                plan_x[i],
                quantity_ids(UInt8(3 + i)),
            )
        end
        for i in get(context.row_conditions, r, Int32[])
            cd.group[i] == NO_ID && continue
            key = (
                cd.group[i],
                cd.label[i],
                cd.component[i],
                cd.phase[i],
                cd.phase_component[i],
            )
            number = other_number[key]
            put_variable!(
                number,
                cd.value[i],
                cd.digits[i],
                other_plan[number],
                term_ids(context, 0x03, i),
            )
        end
        for (k, g) in enumerate(state_groups)
            g.constant && continue
            x = g.values[j]
            isnan(x) && continue
            entry = state_entry(ds.states, r, g.quantity)
            put_variable!(
                state_number[k],
                x,
                g.digits[j],
                state_plan[k],
                term_ids(context, 0x04, entry),
                state_entry_factor(ds, entry),
            )
        end
        variant = variants[variant_of_row[j]]
        digits = digits_or_derived!(context, m.digits[r], m.value[r])
        limits = context.limits
        limit = limits === nothing ? 0x00 : limits[r]
        pv = if limit == 0x00
            JObject(
                "nPropNumber" => variant.number,
                "nPropValue" => m.value[r],
                "nPropDigits" => digits,
            )
        else
            bound = limit == 0x02 ? "nPropLowerLimitValue" : "nPropUpperLimitValue"
            JObject(
                "nPropNumber" => variant.number,
                "PropLimit" =>
                    JObject(bound => m.value[r], "nPropLimitDigits" => digits),
            )
        end
        property_value_uncertainties!(
            pv,
            context,
            Int32[i for i in point_terms[j] if u.quantity[i] == 0x01],
            property_plans[variant_of_row[j]],
            assessment_number(m.assessment[variant.row]),
            m.unc[r],
        )
        row = JObject()
        isempty(values) || add!(row, "VariableValue", values)
        add!(row, "PropertyValue", Any[pv])
        push!(numvalues, row)
    end
    add!(block, "NumValues", numvalues)
    equation_objects!(block, ds, e, local_number)
    return block
end

# The value of `key` in a `JObject`, `nothing` when it has none.
function jvalue(o, key)
    o isa JObject || return nothing
    for (k, v) in o.pairs
        k == key && return v
    end
    return nothing
end

# The one entry of an object such as `{"eTemperature": "Temperature, K"}`.
only_value(o) = o isa JObject && length(o.pairs) == 1 ? o.pairs[1].second : nothing

local_org(o) = (n = jvalue(jvalue(o, "RegNum"), "nOrgNum"); n isa Integer ? Int(n) : 0)

# The numbers that a block gives its properties, constraints and variables, by what they are:
# `(role, name with its unit, local number of the compound) => number`.
function block_numbers(block::JObject)
    out = Dict{Tuple{Symbol,String,Int},Int}()
    for p in something(jvalue(block, "Property"), Any[])
        id = jvalue(p, "Property-MethodID")
        name = jvalue(only_value(jvalue(id, "PropertyGroup")), "ePropName")
        name isa AbstractString &&
            get!(out, (:property, String(name), local_org(id)), jvalue(p, "nPropNumber"))
    end
    for (role, element, id_key, type_key, number_key) in (
        (:constraint, "Constraint", "ConstraintID", "ConstraintType", "nConstraintNumber"),
        (:variable, "Variable", "VariableID", "VariableType", "nVarNumber"),
    )
        for c in something(jvalue(block, element), Any[])
            id = jvalue(c, id_key)
            text = only_value(jvalue(id, type_key))
            text isa AbstractString &&
                get!(out, (role, String(text), local_org(id)), jvalue(c, number_key))
        end
    end
    return out
end

# The indices of a symbol, stored as `"2,1"`, as numbers.
index_numbers(text::AbstractString) =
    isempty(text) ? Any[] : Any[parse(Int, x) for x in split(text, ',')]

# The equations of the experiment `e` (ThermoML `Equation`), after the points of its block. A
# property, constraint or variable of an equation that the block does not have (its points are
# not in the selection) is left out of the equation.
function equation_objects!(block::JObject, ds::Dataset, e::Integer, local_number)
    q = ds.equations
    rows = findall(==(Int32(e)), q.experiment)
    isempty(rows) && return block
    t, c = ds.equation_terms, ds.equation_covariances
    numbers = block_numbers(block)
    label(id) = pool_string(ds.condition_labels, id)
    list = Any[]
    for row in rows
        o = JObject()
        add!(
            o,
            q.standard[row] ? "eEqName" : "sEqName",
            pool_string(ds.method_texts, q.name[row]),
        )
        url = pool_string(ds.method_texts, q.url[row])
        # the schema wants the source of the mathematics after the name
        add!(o, "urlMathSource", isempty(url) ? "not stated" : url)
        terms = findall(==(Int32(row)), t.equation)
        for (role, element, number_key, infix) in EQUATION_ELEMENTS
            items = Any[]
            for i in terms
                stored = EQUATION_ROLES[t.role[i]]
                stored in (:property, :constraint, :variable) || continue
                org = t.component[i] == NO_ID ? 0 : get(local_number, t.component[i], -1)
                key = (label(t.target[i]), org)
                # a temperature that a constraint fixed may be written as a variable, and the
                # other way round: the symbol follows what the block calls it
                other =
                    stored === :constraint ? :variable :
                    stored === :variable ? :constraint : stored
                written = haskey(numbers, (stored, key...)) ? stored : other
                written === role || continue
                number = get(numbers, (role, key...), 0)
                number == 0 && continue
                x = JObject(number_key => number, "sEqSymbol" => label(t.symbol[i]))
                index = index_numbers(label(t.indices[i]))
                isempty(index) || add!(x, "nEq$(infix)Index", index)
                unit = label(t.unit[i])
                isempty(unit) || add!(x, "sOther$(infix)Unit", unit)
                isnan(t.low[i]) || add!(x, "nEq$(infix)RangeMin", t.low[i])
                isnan(t.high[i]) || add!(x, "nEq$(infix)RangeMax", t.high[i])
                push!(items, x)
            end
            isempty(items) || add!(o, element, items)
        end
        for (role, element, prefix) in (
            (:parameter, "EqParameter", "nEqPar"),
            (:constant, "EqConstant", "nEqConstant"),
        )
            items = Any[]
            for i in terms
                EQUATION_ROLES[t.role[i]] === role || continue
                x = JObject()
                role === :parameter &&
                    t.number[i] != 0 &&
                    add!(x, "nEqParNumber", Int(t.number[i]))
                add!(
                    x,
                    role === :parameter ? "sEqParSymbol" : "sEqConstantSymbol",
                    label(t.symbol[i]),
                )
                index = index_numbers(label(t.indices[i]))
                isempty(index) || add!(x, prefix * "Index", index)
                add!(x, prefix * "Value", t.value[i])
                add!(x, prefix * "Digits", t.digits[i] == NO_DIGITS ? 15 : Int(t.digits[i]))
                push!(items, x)
            end
            isempty(items) || add!(o, element, items)
        end
        covariances = Any[]
        level = NaN
        for i in eachindex(c.equation)
            c.equation[i] == row || continue
            push!(
                covariances,
                JObject(
                    "nEqParNumber1" => Int(c.first[i]),
                    "nEqParNumber2" => Int(c.second[i]),
                    "nCovarianceValue" => c.value[i],
                ),
            )
            isnan(level) && (level = c.level[i])
        end
        isempty(covariances) || add!(o, "Covariance", covariances)
        # one level of confidence for every covariance of the equation
        isnan(level) || add!(o, "nCovarianceLevOfConfid", 100 * level)
        push!(list, o)
    end
    add!(block, "Equation", list)
    return block
end

"""
    thermoml_article(context, ref, rows) -> JObject

One ThermoML document (`DataReport`) with the points `rows` of the reference `ref`.
Compounds are numbered per article, as in the archive; a point is a row of `NumValues`.
"""
function thermoml_article(context::ThermomlContext, ref::Int32, rows::AbstractVector{Int32})
    ds = context.ds
    m, ex, ct = ds.measurements, ds.experiments, ds.compounds

    by_experiment = Dict{Int32,Vector{Int32}}()
    order = Int32[]
    for r in rows
        e = m.experiment[r]
        bucket = get!(by_experiment, e) do
            push!(order, e)
            Int32[]
        end
        push!(bucket, r)
    end

    local_number = Dict{Int32,Int}()
    compound_order = Int32[]
    samples_of = Dict{Int32,Vector{Int32}}()
    for e in order, i = 1:Int(ex.ncomp[e])
        c = ex.components[i][e]
        if !haskey(local_number, c)
            push!(compound_order, c)
            local_number[c] = length(compound_order)
        end
        s = ex.samples[i][e]
        if s != NO_ID
            list = get!(Vector{Int32}, samples_of, c)
            s in list || push!(list, s)
        end
    end
    # the whole article: also the compounds of its samples that no block uses (a compound
    # of a reaction, or one the source listed and did not measure)
    if length(order) == get(context.reference_experiments, ref, -1)
        for s in get(context.reference_samples, ref, Int32[])
            c = ds.samples.compound[s]
            if !haskey(local_number, c)
                push!(compound_order, c)
                local_number[c] = length(compound_order)
            end
            list = get!(Vector{Int32}, samples_of, c)
            s in list || push!(list, s)
        end
    end
    kinds = compound_kind_rows(ds)
    # the parts of a mixture of fixed composition are compounds of the article too
    k = 1
    while k <= length(compound_order)
        for i in get(kinds, compound_order[k], Int32[])
            part = ds.compound_kinds.component[i]
            (part == NO_ID || haskey(local_number, part)) && continue
            push!(compound_order, part)
            local_number[part] = length(compound_order)
        end
        k += 1
    end
    compounds = Any[]
    for c in compound_order
        regnum = JObject()
        ct.cas[c] == 0 || add!(regnum, "nCASRNum", Int(ct.cas[c]))
        add!(regnum, "nOrgNum", local_number[c])
        o = JObject("RegNum" => regnum)
        ct.pubchem[c] == 0 || add!(o, "nPubChemID", Int(ct.pubchem[c]))
        isempty(ct.inchi[c]) || add!(o, "sStandardInChI", ct.inchi[c])
        isempty(ct.inchikey[c]) || add!(o, "sStandardInChIKey", ct.inchikey[c])
        rows = get(kinds, c, Int32[])
        org_ids = Any[]
        for i in rows
            COMPOUND_KIND_FIELDS[ds.compound_kinds.field[i]].name === :org_id || continue
            text = pool_string(ds.extra_texts, ds.compound_kinds.text[i])
            organization, id = split_org_id(text)
            push!(org_ids, JObject("sOrgIdentifier" => id, "sOrganization" => organization))
        end
        isempty(org_ids) || add!(o, "sOrgID", org_ids)
        isempty(ct.cas_name[c]) || add!(o, "sCASName", ct.cas_name[c])
        isempty(ct.iupac[c]) || add!(o, "sIUPACName", ct.iupac[c])
        isempty(ct.names[c]) || add!(o, "sCommonName", Any[s for s in ct.names[c]])
        isempty(ct.formula[c]) || add!(o, "sFormulaMolec", ct.formula[c])
        isempty(ct.smiles[c]) ||
            add!(o, "sSmiles", Any[String(x) for x in split(ct.smiles[c], "; ")])
        compound_kind_objects!(o, ds, rows, local_number)
        list = get(samples_of, c, Int32[])
        isempty(list) || add!(
            o,
            "Sample",
            Any[
                thermoml_sample(context, s) for
                s in sort(list; by = s -> ds.samples.number[s])
            ],
        )
        push!(compounds, o)
    end

    blocks = Any[
        thermoml_experiment(context, e, by_experiment[e], k, local_number) for
        (k, e) in enumerate(order)
    ]
    # the version of the file the reference was read from, else the one the export follows
    rf = ds.references
    version =
        (ref != NO_ID && rf.version_major[ref] > 0) ?
        (rf.version_major[ref], rf.version_minor[ref]) : THERMOML_VERSION
    article = JObject(
        "Version" => JObject(
            "nVersionMajor" => THERMOML_VERSION[1],
            "nVersionMinor" => THERMOML_VERSION[2],
        ),
        "Citation" => thermoml_citation(context, ref),
    )
    add!(article, "Compound", compounds)
    add!(article, "PureOrMixtureData", blocks)
    return conform_to_schema!(context, article)
end

function articles_of(view::DataView)
    ds = view.dataset
    groups = Dict{Int32,Vector{Int32}}()
    for r in view.rows
        ref = ds.experiments.reference[ds.measurements.experiment[r]]
        push!(get!(Vector{Int32}, groups, ref), r)
    end
    return groups
end

# The position of the state `code` of the point `r` in the table of states, 0 when it has none.
function state_entry(st::StateTable, r::Integer, code::UInt8)
    for i in state_rows(st, r)
        st.quantity[i] == code && return i
    end
    return 0
end

# The factor that takes the state `i` to the unit the schema prescribes for its quantity.
function state_entry_factor(ds::Dataset, i::Integer)
    i == 0 && return 1.0
    st = ds.states
    return state_unit_factor(
        pool_string(ds.state_units, st.unit[i]),
        STATE_QUANTITIES[st.quantity[i]],
    )
end

function uncertainties_not_exported(context::ThermomlContext)
    total = context.shared_terms
    for ids in values(context.uncertainty_terms)
        total += length(ids)
    end
    return total - length(context.written_terms)
end

function warn_thermoml(context::ThermomlContext)
    left = uncertainties_not_exported(context)
    left > 0 && @warn(
        "ThermoML export: some uncertainty terms were left out, because the schema has no " *
        "element for them: a term of a whole experiment, a repeatability without its " *
        "number of repetitions, a device specification without its method, an asymmetric " *
        "uncertainty of a variable, or a term of a quantity that is not written",
        terms = left,
    )
    context.states_not_exported > 0 && @warn(
        "ThermoML export: some state variables were left out, because the schema has no " *
        "element for them (only densities, volumes and the molar entropy)",
        states = context.states_not_exported,
    )
    context.values_mapped > 0 && @warn(
        "ThermoML export: some values that ThermoML.xsd does not accept where they stand " *
        "(phases newer than the schema, a method of another property group) were written " *
        "as the description of the phase or as free text",
        values = context.values_mapped,
    )
    context.values_dropped > 0 && @warn(
        "ThermoML export: some values that ThermoML.xsd does not accept were left out",
        values = context.values_dropped,
    )
    context.levels_without_method > 0 && @warn(
        "ThermoML export: the level of confidence or the coverage factor of some " *
        "properties was left out, because the schema requires the method that evaluated " *
        "the uncertainty and the dataset does not have it",
        properties = context.levels_without_method,
    )
    return nothing
end

# ----------------------------------------------------------------------------------
# JSON
# ----------------------------------------------------------------------------------

function write_points_thermoml(
    path::AbstractString,
    view::DataView;
    origin::Union{Nothing,DataOrigin} = origin_note(view),
)
    context = ThermomlContext(view)
    groups = articles_of(view)
    open(path, "w") do io
        write(io, "{\n")
        if origin !== nothing
            write(io, "  \"origin\": ")
            write_json(io, origin_object(origin), 1, 2)
            write(io, ",\n")
        end
        write(
            io,
            "  \"format\": \"ThermoML in the JSON form of the NIST/TRC archive: every entry of `articles` is a DataReport; the XML form is the same tree\",\n",
        )
        write(io, "  \"articles\": [")
        for (k, ref) in enumerate(sort!(collect(keys(groups))))
            write(io, k == 1 ? "\n    " : ",\n    ")
            write_json(io, thermoml_article(context, ref, groups[ref]), 2, 8)
        end
        write(io, "\n  ]\n}\n")
    end
    warn_thermoml(context)
    return nothing
end

# ----------------------------------------------------------------------------------
# XML
# ----------------------------------------------------------------------------------

function xml_escape(io::IO, s::AbstractString)
    for c in String(s)
        if c == '&'
            write(io, "&amp;")
        elseif c == '<'
            write(io, "&lt;")
        elseif c == '>'
            write(io, "&gt;")
        elseif c == '"'
            write(io, "&quot;")
        elseif UInt32(c) < 0x20 && c != '\n' && c != '\t' && c != '\r'
            write(io, ' ')
        else
            write(io, c)
        end
    end
    return nothing
end

function write_xml(io::IO, name::AbstractString, value::AbstractVector, depth::Int)
    for item in value
        write_xml(io, name, item, depth)
    end
    return nothing
end

function write_xml(io::IO, name::AbstractString, value::JObject, depth::Int)
    pad = "  "^depth
    if isempty(value.pairs)
        write(io, pad, '<', name, "/>\n")
        return nothing
    end
    write(io, pad, '<', name, ">\n")
    for (child, item) in value.pairs
        write_xml(io, child, item, depth + 1)
    end
    write(io, pad, "</", name, ">\n")
    return nothing
end

function write_xml(io::IO, name::AbstractString, value, depth::Int)
    write(io, "  "^depth, '<', name, '>')
    value isa AbstractString ? xml_escape(io, value) : print(io, value)
    write(io, "</", name, ">\n")
    return nothing
end

"The XML text of one article (`DataReport`), with `comment` as a comment at the top."
function thermoml_xml(article::JObject; comment::AbstractString = "")
    io = IOBuffer()
    write(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n")
    if !isempty(comment)
        write(io, "<!--\n")
        for line in split(comment, '\n')
            write(io, replace(line, "--" => "- -"), '\n')
        end
        write(io, "-->\n")
    end
    write(io, "<DataReport xmlns=\"", THERMOML_NAMESPACE, "\">\n")
    for (child, item) in article.pairs
        write_xml(io, child, item, 1)
    end
    write(io, "</DataReport>\n")
    return String(take!(io))
end

# A file name made from a DOI.
xml_file_name(doi::AbstractString, k::Integer) =
    isempty(doi) ? string("article-", k) : replace(doi, r"[^A-Za-z0-9._()-]" => "_")

"""
    write_points_thermoml_xml(directory, view; origin)

Write one ThermoML XML document per article of `view` into `directory`, named after the
DOI of the article (`10.1016_j.fluid.2013.07.008.xml`).
"""
function write_points_thermoml_xml(
    directory::AbstractString,
    view::DataView;
    origin::Union{Nothing,DataOrigin} = origin_note(view),
)
    context = ThermomlContext(view)
    groups = articles_of(view)
    mkpath(directory)
    comment = origin === nothing ? "" : join(notice_lines(), '\n')
    used = Set{String}()
    for (k, ref) in enumerate(sort!(collect(keys(groups))))
        article = thermoml_article(context, ref, groups[ref])
        name = xml_file_name(view.dataset.references.doi[ref], k)
        while name in used
            name *= "_"
        end
        push!(used, name)
        write(joinpath(directory, name * ".xml"), thermoml_xml(article; comment))
    end
    warn_thermoml(context)
    return nothing
end
