# The uncertainty terms of the `UncertaintyTable` written back as the uncertainty model of
# ThermoML 4.0 (see `src/parse/uncertainty.jl` for the way in).
#
# A property, a variable or a constraint states each kind of uncertainty once (the
# definition) and the points state the values, so the definition is taken from the terms of the
# points it covers. Only what a source stated is written (`origin = :given`); a term the schema
# has no place for (a term of the whole experiment, a repeatability without its number of
# repetitions, a device specification without its method, an asymmetric uncertainty of a
# variable) is counted and reported by `warn_thermoml`.

const THERMOML_COMBINED_METHODS = (
    "Propagation of evaluated standard uncertainties",
    "Comparison with reference property values",
)
const THERMOML_REPEAT_METHODS = (
    "Standard deviation of a single value (biased)",
    "Standard deviation of a single value (unbiased)",
    "Standard deviation of the mean",
    "Other",
)
const THERMOML_DEVICE_METHODS = (
    "Specified by the manufacturer",
    "Certified or calibrated by a third party",
    "Calibrated by the experimentalist",
)

const NO_TERMS = Int32[]

# The terms that the export may write, by what they are attached to.
function exported_terms(ds::Dataset, selected_row, wanted_experiment)
    u, m = ds.uncertainties, ds.measurements
    terms = Dict{Tuple{UInt8,Int32},Vector{Int32}}()
    shared = 0
    isempty(u.row) && return terms, shared
    wanted_block =
        Set{Int32}(m.block[r] for r in eachindex(selected_row) if selected_row[r])
    for i in eachindex(u.row)
        u.origin[i] == 0x01 || continue
        scope, row = u.scope[i], u.row[i]
        wanted = if scope == 0x01
            wanted_experiment[row] && (shared += 1)
            false
        elseif scope == 0x02
            selected_row[row]
        elseif scope == 0x03
            c = ds.conditions
            c.scope[row] == 0x01 ? wanted_experiment[c.row[row]] : selected_row[c.row[row]]
        elseif scope == 0x04
            selected_row[ds.states.row[row]]
        else
            row in wanted_block
        end
        wanted && push!(get!(Vector{Int32}, terms, (scope, row)), Int32(i))
    end
    return terms, shared
end

term_ids(context, scope::UInt8, row::Integer) =
    get(context.uncertainty_terms, (scope, Int32(row)), NO_TERMS)

written!(context, i) = push!(context.written_terms, Int32(i))

thermoml_percent(level::Float64) = round(100 * level; sigdigits = 12)

# A value written in the unit of the export (`factor` converts a state into the unit the
# schema prescribes; a relative term is a fraction and is not converted).
function scaled_term(u::UncertaintyTable, i, factor::Float64, x::Float64 = u.value[i])
    return factor == 1.0 || u.relative[i] || isnan(x) ? x : clean_float(x * factor)
end

is_standard_term(u::UncertaintyTable, i) = u.k[i] == 1.0 && isnan(u.level[i])

# The number of the assessment of a term; `0` (none, a term the user gave) is `column`.
term_assessment(u::UncertaintyTable, i, column::Int) =
    u.assessment[i] == 0 ? column : Int(u.assessment[i])

function first_term(predicate, u::UncertaintyTable, ids)
    for i in ids
        predicate(i) && return i
    end
    return 0
end

text_of(pool::StringPool, id) = pool_string(pool, id)

# What the definitions written allow the values to state.
struct UncertaintyPlan
    combined::Vector{Int}       # assessments of the combined uncertainty
    assessments::Vector{Int}    # assessments of the author
    repeatability::Bool
    device::Bool
    curves::Vector{Int}         # assessments of the deviation from a curve
end

const NO_UNCERTAINTY_PLAN = UncertaintyPlan(Int[], Int[], false, false, Int[])

has_plan(p::UncertaintyPlan) =
    !isempty(p.combined) ||
    !isempty(p.assessments) ||
    p.repeatability ||
    p.device ||
    !isempty(p.curves)

repeat_method(method::AbstractString) = method in THERMOML_REPEAT_METHODS ? method : "Other"

"""
    uncertainty_definitions!(obj, context, prefix, ids; column = 1, column_object = nothing,
                             block_ids = NO_TERMS) -> UncertaintyPlan

Add to the `Property` (`prefix = "Prop"`) or `Variable` (`"Var"`) `obj` the definitions of the
uncertainties `ids` of its points, in the order of the schema. For a property, `column_object`
is the `CombinedUncertainty` of the `unc` column (assessment `column`) and `block_ids` the
terms stated for the whole block (the rms deviations from a curve).
"""
function uncertainty_definitions!(
    obj::JObject,
    context,
    prefix::AbstractString,
    ids::AbstractVector{Int32};
    column::Int = 1,
    column_object = nothing,
    block_ids::AbstractVector{Int32} = NO_TERMS,
)
    ds = context.ds
    u = ds.uncertainties
    property = prefix == "Prop"
    isempty(ids) &&
        isempty(block_ids) &&
        column_object === nothing &&
        return NO_UNCERTAINTY_PLAN

    # the combined uncertainty: the column first, then the assessments of the terms
    combined = Int[]
    combined_objects = Any[]
    if column_object !== nothing
        push!(combined, column)
        push!(combined_objects, column_object)
    end
    if property
        for i in ids
            u.kind[i] in (0x03, 0x04) || continue
            a = term_assessment(u, i, column)
            a in combined && continue
            method = text_of(ds.unc_methods, u.method[i])
            method in THERMOML_COMBINED_METHODS || continue
            o = JObject("nCombUncertAssessNum" => a)
            evaluator = text_of(ds.evaluators, u.evaluator[i])
            isempty(evaluator) || add!(o, "sCombUncertEvaluator", evaluator)
            add!(o, "eCombUncertEvalMethod", method)
            text = text_of(ds.method_texts, u.method_text[i])
            isempty(text) || add!(o, "sCombUncertEvalMethod", text)
            e = first_term(u, ids) do j
                u.kind[j] == 0x04 && term_assessment(u, j, column) == a
            end
            if e != 0
                isnan(u.k[e]) || add!(o, "nCombCoverageFactor", u.k[e])
                isnan(u.level[e]) ||
                    add!(o, "nCombUncertLevOfConfid", thermoml_percent(u.level[e]))
            end
            push!(combined, a)
            push!(combined_objects, o)
        end
        isempty(combined_objects) || add!(
            obj,
            "CombinedUncertainty",
            length(combined_objects) == 1 ? combined_objects[1] : combined_objects,
        )
    end

    # the assessments of the author
    assessments = Int[]
    objects = Any[]
    for i in ids
        u.kind[i] == 0x05 || continue
        a = max(Int(u.assessment[i]), 1)
        a in assessments && continue
        o = JObject("nUncertAssessNum" => a)
        evaluator = text_of(ds.evaluators, u.evaluator[i])
        isempty(evaluator) || add!(o, "sUncertEvaluator", evaluator)
        text = text_of(ds.method_texts, u.method_text[i])
        isempty(text) || add!(o, "sUncertEvalMethod", text)
        e = first_term(u, ids) do j
            u.kind[j] == 0x05 && max(Int(u.assessment[j]), 1) == a && !is_standard_term(u, j)
        end
        if e != 0
            isnan(u.k[e]) || add!(o, "nCoverageFactor", u.k[e])
            isnan(u.level[e]) || add!(o, "nUncertLevOfConfid", thermoml_percent(u.level[e]))
        end
        push!(assessments, a)
        push!(objects, o)
    end
    isempty(objects) ||
        add!(obj, prefix * "Uncertainty", length(objects) == 1 ? objects[1] : objects)

    # the repeatability: its values need the number of repetitions
    r = first_term(i -> u.kind[i] == 0x01 && u.repetitions[i] > 0, u, ids)
    if r != 0
        o = JObject()
        evaluator = text_of(ds.evaluators, u.evaluator[r])
        isempty(evaluator) || add!(o, "sRepeatEvaluator", evaluator)
        method = text_of(ds.unc_methods, u.method[r])
        add!(o, "eRepeatMethod", repeat_method(method))
        text = text_of(ds.method_texts, u.method_text[r])
        isempty(text) && !(method in THERMOML_REPEAT_METHODS) && (text = method)
        isempty(text) || add!(o, "sRepeatMethod", text)
        add!(obj, prefix * "Repeatability", o)
    end

    # the device specification: the schema wants its method
    d = first_term(u, ids) do i
        u.kind[i] == 0x02 && text_of(ds.unc_methods, u.method[i]) in THERMOML_DEVICE_METHODS
    end
    if d != 0
        o = JObject()
        evaluator = text_of(ds.evaluators, u.evaluator[d])
        isempty(evaluator) || add!(o, "sDeviceSpecEvaluator", evaluator)
        add!(o, "eDeviceSpecMethod", text_of(ds.unc_methods, u.method[d]))
        text = text_of(ds.method_texts, u.method_text[d])
        isempty(text) || add!(o, "sDeviceSpecMethod", text)
        isnan(u.level[d]) || add!(o, "nDeviceSpecLevOfConfid", thermoml_percent(u.level[d]))
        add!(obj, prefix * "DeviceSpec", o)
    end

    # the deviations from a curve, with the rms of the block
    curves = Int[]
    if property
        objects = Any[]
        for i in Iterators.flatten((block_ids, ids))
            u.kind[i] == 0x06 || continue
            a = max(Int(u.assessment[i]), 1)
            a in curves && continue
            spec = text_of(ds.method_texts, u.curve[i])
            isempty(spec) && continue
            o = JObject("nCurveDevAssessNum" => a)
            evaluator = text_of(ds.evaluators, u.evaluator[i])
            isempty(evaluator) || add!(o, "sCurveDevEvaluator", evaluator)
            add!(o, "sCurveSpec", spec)
            for (relative, key) in
                ((false, "nCurveRmsDevValue"), (true, "nCurveRmsRelativeDevValue"))
                b = first_term(u, block_ids) do j
                    u.kind[j] == 0x06 &&
                        max(Int(u.assessment[j]), 1) == a &&
                        u.relative[j] == relative
                end
                if b != 0
                    add!(o, key, u.value[b])
                    written!(context, b)
                end
            end
            push!(curves, a)
            push!(objects, o)
        end
        isempty(objects) ||
            add!(obj, "CurveDev", length(objects) == 1 ? objects[1] : objects)
    end
    return UncertaintyPlan(combined, assessments, r != 0, d != 0, curves)
end

# `nPositiveValue`/`nNegativeValue` of an asymmetric term.
function asymmetric_object(u::UncertaintyTable, i, factor)
    o = JObject()
    isnan(u.value[i]) || add!(o, "nPositiveValue", scaled_term(u, i, factor))
    isnan(u.negative[i]) ||
        add!(o, "nNegativeValue", scaled_term(u, i, factor, u.negative[i]))
    return o
end

# Add to `o` the standard, the expanded and the asymmetric values of the terms of `kinds` with
# the assessment `a`, under the names of the schema. Returns whether one was written.
function assessment_values!(
    o::JObject,
    context,
    ids,
    a::Int,
    kinds::Tuple{UInt8,UInt8},   # (standard, expanded)
    names::NTuple{4,String},     # standard, expanded, asymmetric standard, asymmetric expanded
    column::Int,
    factor::Float64;
    expanded_value::Float64 = NaN,
    asymmetric::Bool = true,
)
    u = context.ds.uncertainties
    of(i) = term_assessment(u, i, column) == a
    std_kind, exp_kind = kinds
    found = false
    s = first_term(u, ids) do i
        u.kind[i] == std_kind && u.side[i] == 0x01 && is_standard_term(u, i) && of(i)
    end
    if s != 0
        add!(o, names[1], scaled_term(u, s, factor))
        written!(context, s)
        found = true
    end
    e = first_term(u, ids) do i
        u.kind[i] == exp_kind && u.side[i] == 0x01 && !is_standard_term(u, i) && of(i)
    end
    if !isnan(expanded_value)
        add!(o, names[2], expanded_value)
        e == 0 || written!(context, e)   # the term of the `unc` column
        found = true
    elseif e != 0
        add!(o, names[2], scaled_term(u, e, factor))
        written!(context, e)
        found = true
    end
    asymmetric || return found
    for (standard, name) in ((true, names[3]), (false, names[4]))
        x = first_term(u, ids) do i
            u.kind[i] == (standard ? std_kind : exp_kind) &&
                u.side[i] == 0x02 &&
                (standard == is_standard_term(u, i)) &&
                of(i)
        end
        x == 0 && continue
        add!(o, name, asymmetric_object(u, x, factor))
        written!(context, x)
        found = true
    end
    return found
end

"""
    property_value_uncertainties!(pv, context, ids, plan, column, unc)

Add to the `PropertyValue` `pv` the uncertainties `ids` of its point that `plan` allows, with
the expanded uncertainty `unc` of the column for the assessment `column`.
"""
function property_value_uncertainties!(
    pv::JObject,
    context,
    ids,
    plan::UncertaintyPlan,
    column::Int,
    unc::Float64,
)
    u = context.ds.uncertainties
    objects = Any[]
    if !isnan(unc) && !(column in plan.combined)
        # the expanded uncertainty of the column, without a definition of its evaluation
        push!(
            objects,
            JObject("nCombUncertAssessNum" => column, "nCombExpandUncertValue" => unc),
        )
    end
    for a in plan.combined
        o = JObject("nCombUncertAssessNum" => a)
        assessment_values!(
            o,
            context,
            ids,
            a,
            (0x03, 0x04),
            (
                "nCombStdUncertValue",
                "nCombExpandUncertValue",
                "AsymCombStdUncert",
                "AsymCombExpandUncert",
            ),
            column,
            1.0;
            expanded_value = a == column ? unc : NaN,
        ) && push!(objects, o)
    end
    isempty(objects) ||
        add!(pv, "CombinedUncertainty", length(objects) == 1 ? objects[1] : objects)
    objects = Any[]
    for a in plan.assessments
        o = JObject("nUncertAssessNum" => a)
        assessment_values!(
            o,
            context,
            ids,
            a,
            (0x05, 0x05),
            ("nStdUncertValue", "nExpandUncertValue", "AsymStdUncert", "AsymExpandUncert"),
            1,
            1.0,
        ) && push!(objects, o)
    end
    isempty(objects) ||
        add!(pv, "PropUncertainty", length(objects) == 1 ? objects[1] : objects)
    if plan.repeatability
        r = first_term(i -> u.kind[i] == 0x01 && u.repetitions[i] > 0, u, ids)
        if r != 0
            add!(
                pv,
                "PropRepeatability",
                JObject(
                    "nPropRepeatValue" => standard_of_term(u, r),
                    "nRepetitions" => Int(u.repetitions[r]),
                ),
            )
            written!(context, r)
        end
    end
    if plan.device
        d = first_term(i -> u.kind[i] == 0x02, u, ids)
        if d != 0
            add!(pv, "nPropDeviceSpecValue", u.value[d])
            written!(context, d)
        end
    end
    objects = Any[]
    for a in plan.curves
        c = first_term(u, ids) do i
            u.kind[i] == 0x06 && max(Int(u.assessment[i]), 1) == a
        end
        c == 0 && continue
        push!(objects, JObject("nCurveDevAssessNum" => a, "nCurveDevValue" => u.value[c]))
        written!(context, c)
    end
    isempty(objects) || add!(pv, "CurveDev", length(objects) == 1 ? objects[1] : objects)
    return pv
end

# A repeatability is a standard deviation: a term given with another coverage is divided by it.
standard_of_term(u::UncertaintyTable, i) =
    isfinite(u.k[i]) && u.k[i] != 1.0 ? clean_float(u.value[i] / u.k[i]) : u.value[i]

"""
    variable_value_uncertainties!(vv, context, ids, plan, factor = 1.0)

Add to the `VariableValue` `vv` the uncertainties `ids` of its point that `plan` allows; the
schema has no asymmetric uncertainty of a variable.
"""
function variable_value_uncertainties!(
    vv::JObject,
    context,
    ids,
    plan::UncertaintyPlan,
    factor::Float64 = 1.0,
)
    u = context.ds.uncertainties
    objects = Any[]
    for a in plan.assessments
        o = JObject("nUncertAssessNum" => a)
        assessment_values!(
            o,
            context,
            ids,
            a,
            (0x05, 0x05),
            ("nStdUncertValue", "nExpandUncertValue", "", ""),
            1,
            factor;
            asymmetric = false,
        ) && push!(objects, o)
    end
    isempty(objects) ||
        add!(vv, "VarUncertainty", length(objects) == 1 ? objects[1] : objects)
    if plan.repeatability
        r = first_term(i -> u.kind[i] == 0x01 && u.repetitions[i] > 0, u, ids)
        if r != 0
            add!(
                vv,
                "VarRepeatability",
                JObject(
                    "nVarRepeatValue" => scaled_term(u, r, factor, standard_of_term(u, r)),
                    "nRepetitions" => Int(u.repetitions[r]),
                ),
            )
            written!(context, r)
        end
    end
    if plan.device
        d = first_term(i -> u.kind[i] == 0x02, u, ids)
        if d != 0
            add!(vv, "nVarDeviceSpecValue", scaled_term(u, d, factor))
            written!(context, d)
        end
    end
    return vv
end

"""
    constraint_uncertainties!(c, context, ids, factor = 1.0)

Add to the `Constraint` `c` its uncertainties `ids`: one `ConstrUncertainty` per assessment, the
repeatability and the device specification, each with its definition.
"""
function constraint_uncertainties!(c::JObject, context, ids, factor::Float64 = 1.0)
    isempty(ids) && return c
    ds = context.ds
    u = ds.uncertainties
    objects = Any[]
    done = Int[]
    for i in ids
        u.kind[i] == 0x05 || continue
        a = Int(u.assessment[i])
        a in done && continue
        push!(done, a)
        same(j) = u.kind[j] == 0x05 && Int(u.assessment[j]) == a
        o = JObject()
        evaluator = text_of(ds.evaluators, u.evaluator[i])
        isempty(evaluator) || add!(o, "sUncertEvaluator", evaluator)
        text = text_of(ds.method_texts, u.method_text[i])
        isempty(text) || add!(o, "sUncertEvalMethod", text)
        s = first_term(j -> same(j) && u.side[j] == 0x01 && is_standard_term(u, j), u, ids)
        e = first_term(j -> same(j) && u.side[j] == 0x01 && !is_standard_term(u, j), u, ids)
        s == 0 ||
            (add!(o, "nStdUncertValue", scaled_term(u, s, factor)); written!(context, s))
        if e != 0
            isnan(u.k[e]) || add!(o, "nCoverageFactor", u.k[e])
            add!(o, "nExpandUncertValue", scaled_term(u, e, factor))
            isnan(u.level[e]) || add!(o, "nUncertLevOfConfid", thermoml_percent(u.level[e]))
            written!(context, e)
        end
        (s != 0 || e != 0) && push!(objects, o)
    end
    isempty(objects) ||
        add!(c, "ConstrUncertainty", length(objects) == 1 ? objects[1] : objects)
    r = first_term(i -> u.kind[i] == 0x01, u, ids)
    if r != 0
        o = JObject()
        evaluator = text_of(ds.evaluators, u.evaluator[r])
        isempty(evaluator) || add!(o, "sRepeatEvaluator", evaluator)
        method = text_of(ds.unc_methods, u.method[r])
        add!(o, "eRepeatMethod", repeat_method(method))
        text = text_of(ds.method_texts, u.method_text[r])
        isempty(text) && !(method in THERMOML_REPEAT_METHODS) && (text = method)
        isempty(text) || add!(o, "sRepeatMethod", text)
        add!(o, "nRepeatValue", scaled_term(u, r, factor, standard_of_term(u, r)))
        u.repetitions[r] > 0 && add!(o, "nRepetitions", Int(u.repetitions[r]))
        add!(c, "ConstrRepeatability", o)
        written!(context, r)
    end
    d = first_term(u, ids) do i
        u.kind[i] == 0x02 && text_of(ds.unc_methods, u.method[i]) in THERMOML_DEVICE_METHODS
    end
    if d != 0
        o = JObject()
        evaluator = text_of(ds.evaluators, u.evaluator[d])
        isempty(evaluator) || add!(o, "sDeviceSpecEvaluator", evaluator)
        add!(o, "eDeviceSpecMethod", text_of(ds.unc_methods, u.method[d]))
        text = text_of(ds.method_texts, u.method_text[d])
        isempty(text) || add!(o, "sDeviceSpecMethod", text)
        add!(o, "nDeviceSpecValue", scaled_term(u, d, factor))
        isnan(u.level[d]) || add!(o, "nDeviceSpecLevOfConfid", thermoml_percent(u.level[d]))
        add!(c, "ConstrDeviceSpec", o)
        written!(context, d)
    end
    return c
end
