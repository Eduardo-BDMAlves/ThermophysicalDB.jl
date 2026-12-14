# ThermoML JSON -> ParsedArticle.
#
# The JSON files mirror ThermoML.xsd: repeatable elements are arrays, single elements are
# objects, and every object carries a `tml_elements` list that we ignore. Access goes
# through small defensive helpers (`jfield`, `jstr`, ...) because the archive is
# human-curated: a missing or oddly typed field must never abort the whole article.

# ----------------------------------------------------------------------------------
# JSON access helpers
# ----------------------------------------------------------------------------------

jfield(obj, key::AbstractString) = obj isa AbstractDict ? get(obj, key, nothing) : nothing

function jat(obj, keys::AbstractString...)
    for key in keys
        obj = jfield(obj, key)
        obj === nothing && return nothing
    end
    return obj
end

# Iterate something that may be an array, a lone object, or absent.
jitems(::Nothing) = ()
jitems(x::AbstractVector) = x
jitems(x::AbstractDict) = (x,)
jitems(x::Union{AbstractString,Real}) = (x,)   # a repeatable value that occurs once
jitems(x) = ()

# A text, or the first of a list: the schema lets some texts repeat (`urlMathSource` and the
# method of a property, for example) where the archive writes one.
function jstr(obj, key::AbstractString)::String
    v = jfield(obj, key)
    v isa AbstractVector && (v = isempty(v) ? nothing : first(v))
    return v isa AbstractString ? String(v) : ""
end

function jnum(obj, key::AbstractString)::Float64
    v = jfield(obj, key)
    v isa Bool && return NaN
    v isa Real && return Float64(v)
    v isa AbstractString && return something(tryparse(Float64, v), NaN)
    return NaN
end

jint(obj, key::AbstractString) = jint_value(jfield(obj, key))

function jint_value(v)::Int
    v isa Bool && return 0
    v isa Integer && return Int(v)
    v isa Real && return isfinite(v) ? round(Int, v) : 0
    v isa AbstractString && return something(tryparse(Int, v), 0)
    return 0
end

function jstrings(x)::Vector{String}
    return String[String(s) for s in jitems(x) if s isa AbstractString]
end

first_string(x) = (s = jstrings(x); isempty(s) ? "" : s[1])

# `{"RegNum": {"nOrgNum": 3}}` -> 3 (0 when absent)
jorgnum(obj) = jint(jfield(obj, "RegNum"), "nOrgNum")

# The one non-metadata entry of an object such as {"eTemperature": "...", "tml_elements": [...]}.
# A `RegNum` is never that entry: some archive files put the component of a property inside its
# `PropertyGroup`, next to the group (a position the schema does not allow).
function only_entry(obj)
    obj isa AbstractDict || return (nothing, nothing)
    for (key, value) in pairs(obj)
        (key == "tml_elements" || key == "RegNum") || return (key, value)
    end
    return (nothing, nothing)
end

# ----------------------------------------------------------------------------------
# Conditions (variables and constraints)
# ----------------------------------------------------------------------------------

"How one variable or constraint of an experiment is stored."
struct ConditionSpec
    role::Symbol    # :temperature, :pressure, :composition or :other (goes to the conditions)
    slot::Int       # component slot for :composition
    group::String   # element of the schema that names the kind of condition
    label::String   # the name the source wrote, with its unit
    phase::String
    org::Int        # component the condition refers to, 0 for the whole system
    phase_org::Int  # component the phase is stated for, 0 for none
    detail::String  # crystal lattice or description of the phase
    bio::String     # state of a biomaterial
end

ConditionSpec(role, slot, group, label, phase, org, phase_org) =
    ConditionSpec(role, slot, group, label, phase, org, phase_org, "", "")

"""
    phase_details(obj) -> (detail, bio)

What a phase element of ThermoML says besides the name of the phase: the crystal lattice
(`eCrystalLatticeType`) or the description (`sPhaseDescription`), and the state of a
biomaterial (`eBioState` or `sBioState`); "" for what it does not say.
"""
function phase_details(obj)
    detail = jstr(obj, "eCrystalLatticeType")
    isempty(detail) && (detail = jstr(obj, "sPhaseDescription"))
    bio = jstr(obj, "eBioState")
    isempty(bio) && (bio = jstr(obj, "sBioState"))
    return detail, bio
end

with_details(s::ConditionSpec, obj) = ConditionSpec(
    s.role,
    s.slot,
    s.group,
    s.label,
    s.phase,
    s.org,
    s.phase_org,
    phase_details(obj)...,
)

mutable struct Conditions
    temperature::Float64
    pressure::Float64
    x::NTuple{MAX_COMPONENTS,Float64}
    x_digits::NTuple{MAX_COMPONENTS,UInt8}
    temperature_digits::UInt8
    pressure_digits::UInt8
    others::Union{Nothing,Vector{ParsedCondition}}
end

Conditions() = Conditions(
    NaN,
    NaN,
    ntuple(_ -> NaN, MAX_COMPONENTS),
    ntuple(_ -> NO_DIGITS, MAX_COMPONENTS),
    NO_DIGITS,
    NO_DIGITS,
    nothing,
)

function copy_conditions(c::Conditions)
    return Conditions(
        c.temperature,
        c.pressure,
        c.x,
        c.x_digits,
        c.temperature_digits,
        c.pressure_digits,
        let o = c.others
            o === nothing ? nothing : copy(o)
        end,
    )
end

function condition_spec(type_obj, id_obj, phase::String, phase_org, orgnums, kinds, names)
    key, value = only_entry(type_obj)
    text = value isa AbstractString ? String(value) : ""
    label = isempty(text) ? "unrecognised condition" : text
    group = key === nothing ? "" : String(key)
    org = jorgnum(id_obj)
    # a pressure or temperature of one component (a partial pressure) is not the state of
    # the system: it stays a condition, with its component
    if key == "eTemperature" && text == "Temperature, K" && org == 0
        return ConditionSpec(:temperature, 0, group, label, phase, 0, phase_org)
    elseif key == "ePressure" && text == "Pressure, kPa" && org == 0
        return ConditionSpec(:pressure, 0, group, label, phase, 0, phase_org)
    elseif key == "eComponentComposition"
        slot = something(findfirst(==(org), orgnums), 0)
        if slot != 0
            isempty(kinds[slot]) && (kinds[slot] = text)
            kinds[slot] == text && return ConditionSpec(
                :composition,
                slot,
                group,
                label,
                phase,
                org,
                phase_org,
            )
        end
    end
    return ConditionSpec(:other, 0, group, label, phase, org, phase_org)
end

function apply_condition!(
    c::Conditions,
    spec::ConditionSpec,
    value::Float64,
    digits::UInt8 = NO_DIGITS,
)
    if spec.role === :temperature && isnan(c.temperature)
        c.temperature = value
        c.temperature_digits = digits
    elseif spec.role === :pressure && isnan(c.pressure)
        c.pressure = value
        c.pressure_digits = digits
    elseif spec.role === :composition && isnan(c.x[spec.slot])
        c.x = Base.setindex(c.x, value, spec.slot)
        c.x_digits = Base.setindex(c.x_digits, digits, spec.slot)
    else
        others = c.others
        if others === nothing
            others = ParsedCondition[]
            c.others = others
        end
        push!(others, parsed_condition(spec, value, digits))
    end
    return nothing
end

# Whether the column that `spec` fills is still empty (a second value goes to the others).
function is_free(c::Conditions, spec::ConditionSpec)
    spec.role === :temperature && return isnan(c.temperature)
    spec.role === :pressure && return isnan(c.pressure)
    spec.role === :composition && return isnan(c.x[spec.slot])
    return false
end

parsed_condition(spec::ConditionSpec, value::Float64, digits::UInt8) = ParsedCondition(
    spec.group,
    spec.label,
    value,
    digits,
    spec.phase,
    spec.org,
    spec.phase_org,
    spec.detail,
    spec.bio,
)

# Components named by a `RegNum` that may be a list, a lone object or absent.
orgs_of(x) = Int[jint(r, "nOrgNum") for r in jitems(jfield(x, "RegNum"))]

# ----------------------------------------------------------------------------------
# Properties
# ----------------------------------------------------------------------------------

# Properties that are not a direct value cannot share a label with the direct ones, or a
# filter on "Activity coefficient" would silently mix ratios with values.
function presentation_qualifier(presentation::String)
    presentation == "Direct value, X" && return ("", true)
    startswith(presentation, "Ratio of difference") &&
        return (" [relative difference from reference state]", false)
    startswith(presentation, "Ratio with") && return (" [ratio to reference state]", false)
    startswith(presentation, "Difference with") &&
        return (" [difference from reference state]", true)
    startswith(presentation, "Difference between upper and lower") &&
        return (" [difference between upper and lower temperature]", true)
    isempty(presentation) && return ("", true)
    return (" [" * presentation * "]", true)
end

function property_extras(p, names)
    extras = ExtraPairs()
    method_id = jfield(p, "Property-MethodID")
    component = jorgnum(method_id)
    # the misplaced `PropertyGroup/RegNum` of some archive files says the same
    component == 0 && (component = jorgnum(jfield(method_id, "PropertyGroup")))
    component > 0 &&
        push!(extras, "property_component" => get(names, component, "component $component"))
    solvent = String[
        get(names, jint(r, "nOrgNum"), "") for r in jitems(jat(p, "Solvent", "RegNum"))
    ]
    filter!(!isempty, solvent)
    isempty(solvent) || push!(extras, "solvent" => join(solvent, " + "))
    for (key, source) in (
        "standard_state" => jstr(p, "eStandardState"),
        "reference_state" => jstr(p, "eRefStateType"),
        "reference_phase" => jstr(jfield(p, "RefPhaseID"), "eRefPhase"),
    )
        isempty(source) || push!(extras, key => source)
    end
    # the details of the phases of the property (the schema repeats PropPhaseID: the first)
    for (key, obj) in (
        "phase" => first_item(jfield(p, "PropPhaseID")),
        "reference_phase" => jfield(p, "RefPhaseID"),
    )
        detail, bio = phase_details(obj)
        isempty(detail) || push!(extras, key * "_detail" => detail)
        isempty(bio) || push!(extras, key * "_bio" => bio)
    end
    for (key, tag) in
        ("reference_temperature" => "nRefTemp", "reference_pressure" => "nRefPressure")
        x = jnum(p, tag)
        isnan(x) && continue
        push!(extras, key * (tag == "nRefTemp" ? "_K" : "_kPa") => x)
        digits = digits_code(p, tag * "Digits")
        digits == NO_DIGITS || push!(extras, key * "_digits" => Float64(digits))
    end
    return extras
end

# ----------------------------------------------------------------------------------
# Evaluated and predicted properties (G13), values given as limits (G3)
# ----------------------------------------------------------------------------------

# Where the values of a property come from (`CriticalEvaluation` and `Prediction` take the place
# of the method of an experiment), kept as extras of its block under `METHOD_KIND_KEY`; a
# property without the key is experimental.
const METHOD_KIND_KEY = "method_kind"
const METHOD_KINDS = (:experimental, :evaluated, :predicted)

# The three kinds of a critical evaluation, as the schema names them and as the extra says them.
const EVALUATION_KINDS = (
    "SingleProp" => "single property",
    "MultiProp" => "several properties",
    "EquationOfState" => "equation of state",
)

# The texts of an evaluation or a prediction: the tag of the schema and the extra it is kept as.
const PROVENANCE_TEXTS = (
    "sEvalSinglePropDescription" => "method_description",
    "sEvalMultiPropList" => "evaluation_properties",
    "sEvalMultiPropDescription" => "method_description",
    "sEvalEOSName" => "method_name",
    "sEvalEOSDescription" => "method_description",
    "sPredictionMethodName" => "method_name",
    "sPredictionMethodDescription" => "method_description",
)

# The citations of the method (`CitationType`), each one kept whole as JSON text.
const METHOD_REFERENCE_KEY = "method_reference"

"""
    method_provenance(group) -> (; method, extras)

The evaluation or the prediction of a `PropertyGroup` (`nothing` for an experiment): the name
that takes the place of the method of an experiment (the name of the equation of state or of
the prediction, else what was done), and the extras that keep the rest.
"""
function method_provenance(group)
    extras = ExtraPairs()
    evaluation = jfield(group, "CriticalEvaluation")
    prediction = jfield(group, "Prediction")
    details = nothing
    if evaluation isa AbstractDict
        push!(extras, METHOD_KIND_KEY => "evaluated")
        for (tag, label) in EVALUATION_KINDS
            details = jfield(evaluation, tag)
            details === nothing && continue
            push!(extras, "evaluation" => label)
            break
        end
    elseif prediction isa AbstractDict
        push!(extras, METHOD_KIND_KEY => "predicted")
        type = jstr(prediction, "ePredictionType")
        isempty(type) || push!(extras, "prediction_type" => type)
        details = prediction
    end
    details isa AbstractDict || return (; method = "", extras)
    for (tag, key) in PROVENANCE_TEXTS
        text = jstr(details, tag)
        isempty(text) || push!(extras, key => text)
    end
    for (tag, value) in details
        (tag isa AbstractString && endswith(tag, "Ref")) || continue
        for citation in jitems(value)
            citation isa AbstractDict &&
                push!(extras, METHOD_REFERENCE_KEY => JSON.json(citation))
        end
    end
    name = extra_text(extras, "method_name")
    method =
        !isempty(name) ? name :
        prediction isa AbstractDict ? extra_text(extras, "prediction_type") :
        "Critical evaluation"
    return (; method, extras)
end

function extra_text(pairs::ExtraPairs, key::AbstractString)
    for p in pairs
        (p.first == key && p.second isa String) && return p.second
    end
    return ""
end

# The value of a `PropertyValue`, its digits and whether it is a limit (`PropLimit`: 1 for an
# upper limit, 2 for a lower one).
function property_value(pv)
    value = jnum(pv, "nPropValue")
    isnan(value) || return value, digits_code(pv, "nPropDigits"), 0x00
    limit = jfield(pv, "PropLimit")
    upper = jnum(limit, "nPropUpperLimitValue")
    isnan(upper) || return upper, digits_code(limit, "nPropLimitDigits"), 0x01
    return jnum(limit, "nPropLowerLimitValue"), digits_code(limit, "nPropLimitDigits"), 0x02
end

# First element of something that may be a list, a lone object or absent.
function first_item(x)
    for item in jitems(x)
        return item
    end
    return nothing
end

function parse_property(p, names)::Union{Nothing,ParsedProperty}
    group_key, group_obj = only_entry(jat(p, "Property-MethodID", "PropertyGroup"))
    group_key === nothing && return nothing
    raw = jstr(group_obj, "ePropName")
    isempty(raw) && return nothing
    method = jstr(group_obj, "eMethodName")
    method_text = isempty(method)
    method_text && (method = jstr(group_obj, "sMethodName"))
    provenance = method_provenance(group_obj)
    isempty(provenance.method) || (method = provenance.method)
    label, spec = split_property_name(raw)
    unit = spec === nothing ? "" : spec.native
    qualifier, keeps_unit = presentation_qualifier(jstr(p, "ePresentation"))
    keeps_unit || (unit = "")
    uncertainty = first_item(jfield(p, "CombinedUncertainty"))
    extras = property_extras(p, names)
    presentation = jstr(p, "ePresentation")
    if !isempty(qualifier) || !keeps_unit
        # the label and the unit no longer say what was written: keep the original words
        push!(extras, "presentation" => presentation)
        push!(extras, "property_name" => String(raw))
    end
    append!(extras, provenance.extras)
    evaluator = jstr(uncertainty, "sCombUncertEvaluator")
    evaluation = jstr(uncertainty, "sCombUncertEvalMethod")
    isempty(evaluation) || push!(extras, "uncertainty_evaluation_text" => evaluation)
    return ParsedProperty(
        jint(p, "nPropNumber"),
        String(label) * qualifier,
        unit,
        String(group_key),
        method,
        method_text && !isempty(method),
        jstr(first_item(jfield(p, "PropPhaseID")), "ePropPhase"),
        jnum(uncertainty, "nCombUncertLevOfConfid") / 100,
        jnum(uncertainty, "nCombCoverageFactor"),
        jstr(uncertainty, "eCombUncertEvalMethod"),
        String(evaluator),
        jnum(uncertainty, "nCombUncertAssessNum"),
        extras,
        orgs_of(jfield(p, "Solvent")),
        orgs_of(first_item(jfield(p, "PropPhaseID"))),
        orgs_of(jfield(p, "RefPhaseID")),
        uncertainty_definitions(p, "Prop"),
    )
end

# ----------------------------------------------------------------------------------
# Experiments
# ----------------------------------------------------------------------------------

# The phase of a temperature, a pressure or a composition has no column: it is kept as an
# extra of the experiment named `variable_phase:<what>`.
function note_phase!(extras::ExtraPairs, spec::ConditionSpec)
    isempty(spec.phase) && return nothing
    what =
        spec.role === :temperature ? "temperature" :
        spec.role === :pressure ? "pressure" :
        spec.role === :composition ? "composition:" * string(spec.slot) : ""
    isempty(what) && return nothing
    push!(extras, "variable_phase:" * what => spec.phase)
    isempty(spec.detail) || push!(extras, "variable_phase_detail:" * what => spec.detail)
    spec.phase_org == 0 ||
        push!(extras, "variable_phase_org:" * what => Float64(spec.phase_org))
    return nothing
end

function parse_experiment(pm, names, path, skipped)::Union{Nothing,ParsedExperiment}
    number = jint(pm, "nPureOrMixtureDataNumber")
    components = collect(jitems(jfield(pm, "Component")))
    orgnums = Int[jorgnum(c) for c in components]
    samples = Int[jint(c, "nSampleNm") for c in components]
    if isempty(orgnums) || length(orgnums) > MAX_COMPONENTS
        push!(
            skipped,
            "$path, system $number: $(length(orgnums)) components " *
            "(supported: 1 to $MAX_COMPONENTS)",
        )
        return nothing
    end
    kinds = fill("", length(orgnums))

    extras = ExtraPairs()
    phases =
        filter!(!isempty, String[jstr(p, "ePhase") for p in jitems(jfield(pm, "PhaseID"))])
    isempty(phases) || push!(extras, "phases" => join(phases, "; "))
    for (key, field) in (
        "compiler" => "sCompiler",
        "contributor" => "sContributor",
        "date_added" => "dateDateAdded",
    )
        value = jstr(pm, field)
        isempty(value) || push!(extras, key => value)
    end

    properties = ParsedProperty[]
    property_index = Dict{Int,Int}()
    uncertainties = ParsedUncertainty[]   # of the constraints and of the blocks
    for p in jitems(jfield(pm, "Property"))
        parsed = parse_property(p, names)
        parsed === nothing && continue
        push!(properties, parsed)
        property_index[parsed.number] = length(properties)
        curve_rms_uncertainties!(uncertainties, length(properties), p)
    end

    base = Conditions()
    constraints = ParsedCondition[]
    for c in jitems(jfield(pm, "Constraint"))
        id = jfield(c, "ConstraintID")
        phase_obj = jfield(c, "ConstraintPhaseID")
        phase = jstr(phase_obj, "eConstraintPhase")
        spec = with_details(
            condition_spec(
                jfield(id, "ConstraintType"),
                id,
                phase,
                jorgnum(phase_obj),
                orgnums,
                kinds,
                names,
            ),
            phase_obj,
        )
        value = jnum(c, "nConstraintValue")
        digits = digits_code(c, "nConstrDigits")
        note_phase!(extras, spec)
        if spec.role === :other
            push!(constraints, parsed_condition(spec, value, digits))
            constraint_uncertainties!(uncertainties, length(constraints), c)
        else
            # temperature, pressure and compositions also fill the columns of every point;
            # the constraint itself is kept so that the export can write it back as one
            if !isnan(value) && is_free(base, spec)
                push!(constraints, parsed_condition(spec, value, digits))
                constraint_uncertainties!(uncertainties, length(constraints), c)
            end
            apply_condition!(base, spec, value, digits)
        end
    end

    specs = Dict{Int,ConditionSpec}()
    variable_definitions = Dict{Int,Vector{UncertaintyDefinition}}()
    for v in jitems(jfield(pm, "Variable"))
        id = jfield(v, "VariableID")
        phase_obj = jfield(v, "VarPhaseID")
        phase = jstr(phase_obj, "eVarPhase")
        spec = with_details(
            condition_spec(
                jfield(id, "VariableType"),
                id,
                phase,
                jorgnum(phase_obj),
                orgnums,
                kinds,
                names,
            ),
            phase_obj,
        )
        specs[jint(v, "nVarNumber")] = spec
        variable_definitions[jint(v, "nVarNumber")] = uncertainty_definitions(v, "Var")
        note_phase!(extras, spec)
    end

    phase_list = ParsedPhase[
        ParsedPhase(jstr(ph, "ePhase"), orgs_of(ph), phase_details(ph)...) for
        ph in jitems(jfield(pm, "PhaseID")) if !isempty(jstr(ph, "ePhase"))
    ]

    measurements = ParsedMeasurement[]
    for row in jitems(jfield(pm, "NumValues"))
        conditions = copy_conditions(base)
        row_uncertainties = ParsedUncertainty[]   # of the variables, shared by the row
        for vv in jitems(jfield(row, "VariableValue"))
            number = jint(vv, "nVarNumber")
            spec = get(specs, number, nothing)
            spec === nothing && continue
            # where the value goes: its column, or the next of the conditions of the point
            target, index =
                is_free(conditions, spec) ?
                (spec.role, spec.role === :composition ? spec.slot : 0) :
                (:condition, count_others(conditions) + 1)
            apply_condition!(
                conditions,
                spec,
                jnum(vv, "nVarValue"),
                digits_code(vv, "nVarDigits"),
            )
            variable_value_uncertainties!(
                row_uncertainties,
                target,
                index,
                variable_definitions[number],
                vv,
            )
        end
        for pv in jitems(jfield(row, "PropertyValue"))
            index = get(property_index, jint(pv, "nPropNumber"), 0)
            index == 0 && continue
            value, digits, limit = property_value(pv)
            isnan(value) && continue
            point_uncertainties =
                property_value_uncertainties(properties[index].uncertainty_definitions, pv)
            if !isempty(row_uncertainties)
                point_uncertainties =
                    point_uncertainties === nothing ? row_uncertainties :
                    vcat(row_uncertainties, point_uncertainties)
            end
            push!(
                measurements,
                ParsedMeasurement(
                    Int32(index),
                    value,
                    jnum(
                        first_item(jfield(pv, "CombinedUncertainty")),
                        "nCombExpandUncertValue",
                    ),
                    conditions.temperature,
                    conditions.pressure,
                    conditions.x,
                    digits,
                    conditions.temperature_digits,
                    conditions.pressure_digits,
                    conditions.x_digits,
                    conditions.others,
                    point_uncertainties,
                    limit,
                ),
            )
        end
    end
    return ParsedExperiment(
        number,
        orgnums,
        kinds,
        samples,
        jstr(pm, "eExpPurpose"),
        properties,
        measurements,
        extras,
        constraints,
        phase_list,
        uncertainties,
        parse_equations(pm),
    )
end

# The number of the conditions of a point without a column.
count_others(c::Conditions) = (others = c.others; others === nothing ? 0 : length(others))

# The indices of a symbol of an equation (`nEqParIndex`, ...), as `"2,1"`.
function index_text(obj, key)
    v = jfield(obj, key)
    v === nothing && return ""
    items = v isa AbstractVector ? v : (v,)
    parts = String[]
    for x in items
        n = x isa Real ? x : x isa AbstractString ? tryparse(Float64, x) : nothing
        n === nothing || push!(parts, string(round(Int, n)))
    end
    return join(parts, ",")
end

# What the properties, constraints and variables of an experiment are, by their number:
# the name with the unit as the source writes it and the local number of their compound.
function equation_targets(pm)
    out = Dict{Tuple{Symbol,Int},Tuple{String,Int}}()
    for p in jitems(jfield(pm, "Property"))
        _, group = only_entry(jat(p, "Property-MethodID", "PropertyGroup"))
        out[(:property, jint(p, "nPropNumber"))] =
            (jstr(group, "ePropName"), jorgnum(jfield(p, "Property-MethodID")))
    end
    for (role, element, id, type, number) in (
        (:constraint, "Constraint", "ConstraintID", "ConstraintType", "nConstraintNumber"),
        (:variable, "Variable", "VariableID", "VariableType", "nVarNumber"),
    )
        for c in jitems(jfield(pm, element))
            _, text = only_entry(jat(c, id, type))
            out[(role, jint(c, number))] =
                (text isa AbstractString ? String(text) : "", jorgnum(jfield(c, id)))
        end
    end
    return out
end

const EQUATION_ELEMENTS = (
    (:property, "EqProperty", "nPropNumber", "Prop"),
    (:constraint, "EqConstraint", "nConstraintNumber", "Constraint"),
    (:variable, "EqVariable", "nVarNumber", "Var"),
)

# The equations of an experiment (ThermoML `Equation`).
function parse_equations(pm)::Vector{ParsedEquation}
    list = jitems(jfield(pm, "Equation"))
    isempty(list) && return ParsedEquation[]
    targets = equation_targets(pm)
    out = ParsedEquation[]
    for q in list
        # the schema repeats both names; the first is the name of the equation
        standard_name = first_string(jfield(q, "eEqName"))
        name = isempty(standard_name) ? first_string(jfield(q, "sEqName")) : standard_name
        isempty(name) && continue
        terms = ParsedEquationTerm[]
        for (role, element, number_key, infix) in EQUATION_ELEMENTS
            for o in jitems(jfield(q, element))
                number = jint(o, number_key)
                target, org = get(targets, (role, number), ("", 0))
                push!(
                    terms,
                    ParsedEquationTerm(
                        role,
                        number,
                        jstr(o, "sEqSymbol"),
                        target,
                        org,
                        index_text(o, "nEq$(infix)Index"),
                        jstr(o, "sOther$(infix)Unit"),
                        NaN,
                        NO_DIGITS,
                        jnum(o, "nEq$(infix)RangeMin"),
                        jnum(o, "nEq$(infix)RangeMax"),
                    ),
                )
            end
        end
        for o in jitems(jfield(q, "EqParameter"))
            push!(
                terms,
                ParsedEquationTerm(
                    :parameter,
                    jint(o, "nEqParNumber"),
                    jstr(o, "sEqParSymbol"),
                    "",
                    0,
                    index_text(o, "nEqParIndex"),
                    "",
                    jnum(o, "nEqParValue"),
                    digits_code(o, "nEqParDigits"),
                    NaN,
                    NaN,
                ),
            )
        end
        for o in jitems(jfield(q, "EqConstant"))
            push!(
                terms,
                ParsedEquationTerm(
                    :constant,
                    0,
                    jstr(o, "sEqConstantSymbol"),
                    "",
                    0,
                    index_text(o, "nEqConstantIndex"),
                    "",
                    jnum(o, "nEqConstantValue"),
                    digits_code(o, "nEqConstantDigits"),
                    NaN,
                    NaN,
                ),
            )
        end
        # the level of confidence of the covariances is one for the equation
        level = jnum(q, "nCovarianceLevOfConfid") / 100
        covariances = NTuple{4,Float64}[
            (
                jnum(o, "nEqParNumber1"),
                jnum(o, "nEqParNumber2"),
                jnum(o, "nCovarianceValue"),
                level,
            ) for o in jitems(jfield(q, "Covariance"))
        ]
        filter!(c -> all(isfinite, c[1:3]), covariances)
        push!(
            out,
            ParsedEquation(
                name,
                !isempty(standard_name),
                jstr(q, "urlMathSource"),
                terms,
                covariances,
            ),
        )
    end
    return out
end

# ----------------------------------------------------------------------------------
# Article
# ----------------------------------------------------------------------------------

function compound_display_name(c::ParsedCompound)
    isempty(c.names) || return c.names[1]
    return isempty(c.formula) ? c.inchikey : c.formula
end

# The fields of the kind of a compound (polymer, ion, biomaterial or mixture of fixed
# composition), its speciation state and the identifiers of organizations.
function parse_compound_kinds(c, by_index)::Vector{ParsedKindField}
    out = ParsedKindField[]
    for (code, f) in enumerate(COMPOUND_KIND_FIELDS)
        f.kind in COMPOUND_KINDS || continue
        f.name === :amount && continue
        obj = jfield(c, String(f.kind))
        obj isa AbstractDict || continue
        if f.text
            t = jstr(obj, f.tag)
            isempty(t) || push!(out, ParsedKindField(UInt8(code), NaN, t, 0))
        else
            x = jnum(obj, f.tag)
            isnan(x) || push!(out, ParsedKindField(UInt8(code), x, "", 0))
        end
    end
    amount = compound_kind_field_code(:amount)
    for part in jitems(jat(c, "MulticomponentSubstance", "Component"))
        index = jint(part, "nCompIndex")
        org = index == 0 ? jorgnum(part) : get(by_index, index, 0)
        x = jnum(part, "nAmount")
        (org == 0 || isnan(x)) || push!(out, ParsedKindField(amount, x, "", org))
    end
    speciation = jstr(c, "eSpeciationState")
    isempty(speciation) || push!(
        out,
        ParsedKindField(compound_kind_field_code(:speciation_state), NaN, speciation, 0),
    )
    org_id = compound_kind_field_code(:org_id)
    for o in jitems(jfield(c, "sOrgID"))
        id, organization = jstr(o, "sOrgIdentifier"), jstr(o, "sOrganization")
        isempty(id) || push!(out, ParsedKindField(org_id, NaN, organization * ": " * id, 0))
    end
    return out
end

# Citation fields that have no column: kept as reference extras named `citation:<tag>`.
const CITATION_TEXT_TAGS = (
    "eType",
    "eSourceType",
    "sDocumentOrigin",
    "dateCit",
    "eLanguage",
    "urlCit",
    "sCASCit",
    "sIDNum",
    "sLocation",
)

function parse_article_unchecked(path::String, bytes)::ParsedArticle
    root = JSON.parse(bytes)
    root isa AbstractDict ||
        throw(ArgumentError("the top level of the file is not an object"))
    return parse_article_tree(path, root)
end

# The name of a file without its folder and its extension: the archive names its files by DOI.
function doi_of_path(path::AbstractString)
    name = String(path)::String
    for suffix in (".json", ".xml")
        endswith(lowercase(name), suffix) && return name[1:(end-length(suffix))]
    end
    return name
end

# One article from its tree (the JSON of the archive, or an XML document made into the same
# tree by `thermoml_xml_tree`).
# ThermoML 4 lets a document name a compound by `nCompIndex` wherever it can name it by
# `RegNum`; the reader knows `RegNum` only, so every `nCompIndex` that stands for a compound is
# turned into the `RegNum` of that compound (a compound with no `nOrgNum` gets one). The tree
# is changed in place; `ComponentSample` and the parts of a `MulticomponentSubstance` keep
# their indices, which are read where they are.
function link_compound_indices!(root::AbstractDict)
    compounds = collect(jitems(jfield(root, "Compound")))
    any(c -> c isa AbstractDict && haskey(c, "nCompIndex"), compounds) || return root
    next = maximum((jorgnum(c) for c in compounds); init = 0)
    by_index = Dict{Int,Int}()
    for c in compounds
        c isa AbstractDict || continue
        index = jint(c, "nCompIndex")
        index == 0 && continue
        org = jorgnum(c)
        if org == 0
            org = (next += 1)
            regnum = jfield(c, "RegNum")
            if regnum isa AbstractDict
                regnum["nOrgNum"] = org
            else
                c["RegNum"] = Dict{String,Any}("nOrgNum" => org)
            end
        end
        by_index[index] = org
    end
    for (key, value) in root
        key == "Compound" && continue
        link_indices!(value, by_index)
    end
    return root
end

function link_indices!(x, by_index::Dict{Int,Int})
    if x isa AbstractVector
        foreach(v -> link_indices!(v, by_index), x)
    elseif x isa AbstractDict
        if haskey(x, "nCompIndex")
            # a list of solvents can mix both ways of naming a compound
            linked = Any[
                Dict{String,Any}("nOrgNum" => get(by_index, jint_value(i), 0)) for
                i in jitems(x["nCompIndex"])
            ]
            if all(r -> r["nOrgNum"] != 0, linked)
                delete!(x, "nCompIndex")
                old = collect(Any, jitems(get(x, "RegNum", nothing)))
                regnums = vcat(old, linked)
                x["RegNum"] = length(regnums) == 1 ? only(regnums) : regnums
            end
        end
        for (key, value) in x
            (key == "ComponentSample" || key == "MulticomponentSubstance") && continue
            link_indices!(value, by_index)
        end
    end
    return nothing
end

function parse_article_tree(path::String, root::AbstractDict)::ParsedArticle
    link_compound_indices!(root)
    citation = jfield(root, "Citation")
    doi = jstr(citation, "sDOI")
    isempty(doi) && (doi = doi_of_path(path))   # files are named by DOI
    extras = ExtraPairs()
    keywords = jstrings(jfield(citation, "sKeyword"))
    isempty(keywords) || push!(extras, "keywords" => join(keywords, "; "))
    for tag in CITATION_TEXT_TAGS
        value = jstr(citation, tag)
        isempty(value) || push!(extras, "citation:" * tag => value)
    end
    trc = jfield(citation, "TRCRefID")
    for tag in ("yrYrPub", "sAuthor1", "sAuthor2", "nAuthorn")
        v = jfield(trc, tag)
        text = v isa AbstractString ? String(v) : v isa Real ? string(v) : ""
        isempty(text) || push!(extras, "citation:TRCRefID:" * tag => text)
    end
    push_citation_kinds!(extras, citation)
    abstract_text = jstr(citation, "sAbstract")
    isempty(abstract_text) || push!(extras, "abstract" => abstract_text)

    raw_compounds = collect(jitems(jfield(root, "Compound")))
    # a part of a mixture can name its compound by `nCompIndex` instead of its `RegNum`
    by_index = Dict{Int,Int}(
        jint(c, "nCompIndex") => jorgnum(c) for
        c in raw_compounds if jint(c, "nCompIndex") != 0
    )
    compounds = ParsedCompound[
        ParsedCompound(
            jorgnum(c),
            jstr(c, "sStandardInChIKey"),
            jstr(c, "sStandardInChI"),
            jstr(c, "sFormulaMolec"),
            jstrings(jfield(c, "sCommonName")),
            parse_samples(c),
            cas_number(jint(jfield(c, "RegNum"), "nCASRNum")),
            Int64(max(jint(c, "nPubChemID"), 0)),
            join(jstrings(jfield(c, "sSmiles")), "; "),
            jstr(c, "sIUPACName"),
            jstr(c, "sCASName"),
            parse_compound_kinds(c, by_index),
        ) for c in raw_compounds
    ]
    names = Dict{Int,String}(c.org_num => compound_display_name(c) for c in compounds)

    skipped = String[]
    experiments = ParsedExperiment[]
    for pm in jitems(jfield(root, "PureOrMixtureData"))
        parsed = parse_experiment(pm, names, path, skipped)
        parsed === nothing || push!(experiments, parsed)
    end
    return ParsedArticle(
        path,
        doi,
        jstr(citation, "sTitle"),
        jstr(citation, "sPubName"),
        jint(citation, "yrPubYr"),
        jstr(citation, "sVol"),
        jstr(citation, "sPage"),
        jstrings(jfield(citation, "sAuthor")),
        (
            jint(jfield(root, "Version"), "nVersionMajor"),
            jint(jfield(root, "Version"), "nVersionMinor"),
        ),
        extras,
        compounds,
        experiments,
        length(jitems(jfield(root, "ReactionData"))),
        skipped,
        "",
    )
end

"""
    parse_article(path, bytes) -> ParsedArticle

Parse one ThermoML JSON file. Never throws (except on interruption): an article that
cannot be parsed comes back with a non-empty `error` so a single bad file cannot stop the
processing of the other 11,922. Safe to call from several threads.
"""
function parse_article(path::AbstractString, bytes::AbstractVector{UInt8})::ParsedArticle
    try
        return parse_article_unchecked(String(path), bytes)
    catch err
        err isa InterruptException && rethrow()
        return failed_article(path, sprint(showerror, err))
    end
end

"""
    parse_article(path, tree::AbstractDict) -> ParsedArticle

Parse one article from its tree (see [`thermoml_xml_tree`](@ref)). Never throws, as above.
"""
function parse_article(path::AbstractString, tree::AbstractDict)::ParsedArticle
    try
        return parse_article_tree(String(path), tree)
    catch err
        err isa InterruptException && rethrow()
        return failed_article(path, sprint(showerror, err))
    end
end
