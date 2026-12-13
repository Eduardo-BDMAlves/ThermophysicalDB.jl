# The uncertainty model of ThermoML 4.0 -> `ParsedUncertainty`.
#
# A property or a variable states once how each kind of uncertainty was evaluated (the
# definitions: who evaluated it, the method, the coverage factor, the level of confidence) and
# each point states the values. Every value becomes one `ParsedUncertainty` that carries the
# fields of its definition, so a row of the `UncertaintyTable` is complete by itself. The
# expanded combined uncertainty of the first assessment of a property is the `unc` column of
# the point and is not repeated here.

percent_fraction(x::Float64) = isnan(x) ? NaN : x / 100

const NO_DEFINITION = UncertaintyDefinition(:none, 0, "", "", "", "", NaN, NaN)

# The definitions of a `Property` (`prefix = "Prop"`) or of a `Variable` (`prefix = "Var"`).
function uncertainty_definitions(obj, prefix::AbstractString)
    defs = UncertaintyDefinition[]
    if prefix == "Prop"
        for c in jitems(jfield(obj, "CombinedUncertainty"))
            push!(
                defs,
                UncertaintyDefinition(
                    :combined,
                    jint(c, "nCombUncertAssessNum"),
                    jstr(c, "sCombUncertEvaluator"),
                    jstr(c, "eCombUncertEvalMethod"),
                    jstr(c, "sCombUncertEvalMethod"),
                    "",
                    jnum(c, "nCombCoverageFactor"),
                    percent_fraction(jnum(c, "nCombUncertLevOfConfid")),
                ),
            )
        end
    end
    for u in jitems(jfield(obj, prefix * "Uncertainty"))
        push!(
            defs,
            UncertaintyDefinition(
                :assessment,
                jint(u, "nUncertAssessNum"),
                jstr(u, "sUncertEvaluator"),
                "",
                jstr(u, "sUncertEvalMethod"),
                "",
                jnum(u, "nCoverageFactor"),
                percent_fraction(jnum(u, "nUncertLevOfConfid")),
            ),
        )
    end
    r = first_item(jfield(obj, prefix * "Repeatability"))
    r === nothing || push!(
        defs,
        UncertaintyDefinition(
            :statistical,
            0,
            jstr(r, "sRepeatEvaluator"),
            jstr(r, "eRepeatMethod"),
            jstr(r, "sRepeatMethod"),
            "",
            1.0,
            NaN,
        ),
    )
    d = first_item(jfield(obj, prefix * "DeviceSpec"))
    d === nothing || push!(
        defs,
        UncertaintyDefinition(
            :device,
            0,
            jstr(d, "sDeviceSpecEvaluator"),
            jstr(d, "eDeviceSpecMethod"),
            jstr(d, "sDeviceSpecMethod"),
            "",
            NaN,
            percent_fraction(jnum(d, "nDeviceSpecLevOfConfid")),
        ),
    )
    if prefix == "Prop"
        for c in jitems(jfield(obj, "CurveDev"))
            push!(
                defs,
                UncertaintyDefinition(
                    :curve_deviation,
                    jint(c, "nCurveDevAssessNum"),
                    jstr(c, "sCurveDevEvaluator"),
                    "",
                    "",
                    jstr(c, "sCurveSpec"),
                    NaN,
                    NaN,
                ),
            )
        end
    end
    return defs
end

function find_definition(defs::Vector{UncertaintyDefinition}, kind::Symbol, assessment::Int)
    for d in defs
        d.kind === kind &&
            (d.assessment == assessment || kind in (:statistical, :device)) &&
            return d
    end
    return NO_DEFINITION
end

function parsed_term(
    target::Symbol,
    index::Int,
    kind::Symbol,
    def::UncertaintyDefinition,
    value::Float64;
    negative::Float64 = NaN,
    asymmetric::Bool = false,
    k::Float64 = def.k,
    level::Float64 = def.level,
    assessment::Int = def.assessment,
    repetitions::Int = 0,
    relative::Bool = false,
)
    return ParsedUncertainty(
        target,
        index,
        kind,
        value,
        negative,
        asymmetric,
        k,
        level,
        def.method,
        def.method_text,
        def.evaluator,
        def.curve,
        assessment,
        repetitions,
        relative,
    )
end

# A standard (`k = 1`) or an expanded value, symmetric or not, of one assessment.
function push_values!(
    out,
    target,
    index,
    kind_standard::Symbol,
    kind_expanded::Symbol,
    def,
    obj,
    standard_key,
    expanded_key,
    asym_standard_key,
    asym_expanded_key;
    skip_expanded::Bool = false,
)
    x = jnum(obj, standard_key)
    isnan(x) ||
        push!(out, parsed_term(target, index, kind_standard, def, x; k = 1.0, level = NaN))
    if !skip_expanded
        x = jnum(obj, expanded_key)
        isnan(x) || push!(out, parsed_term(target, index, kind_expanded, def, x))
    end
    for (key, kind, standard) in (
        (asym_standard_key, kind_standard, true),
        (asym_expanded_key, kind_expanded, false),
    )
        isempty(key) && continue
        a = jfield(obj, key)
        a === nothing && continue
        pos, neg = jnum(a, "nPositiveValue"), jnum(a, "nNegativeValue")
        isnan(pos) && isnan(neg) && continue
        push!(
            out,
            standard ?
            parsed_term(
                target,
                index,
                kind,
                def,
                pos;
                negative = neg,
                asymmetric = true,
                k = 1.0,
                level = NaN,
            ) :
            parsed_term(target, index, kind, def, pos; negative = neg, asymmetric = true),
        )
    end
    return out
end

"""
    property_value_uncertainties(defs, pv) -> Union{Nothing,Vector{ParsedUncertainty}}

The uncertainties of one `PropertyValue` beyond its `unc` column: the combined standard
uncertainty, the asymmetric and the further assessments of the combined uncertainty, the
assessments of the author, the repeatability, the device specification and the deviation from a
curve.
"""
function property_value_uncertainties(defs::Vector{UncertaintyDefinition}, pv)
    out = ParsedUncertainty[]
    for (n, c) in enumerate(jitems(jfield(pv, "CombinedUncertainty")))
        a = jint(c, "nCombUncertAssessNum")
        push_values!(
            out,
            :property,
            0,
            :combined,
            :expanded,
            find_definition(defs, :combined, a),
            c,
            "nCombStdUncertValue",
            "nCombExpandUncertValue",
            "AsymCombStdUncert",
            "AsymCombExpandUncert";
            skip_expanded = n == 1,   # the `unc` column
        )
    end
    for u in jitems(jfield(pv, "PropUncertainty"))
        a = jint(u, "nUncertAssessNum")
        push_values!(
            out,
            :property,
            0,
            :assessment,
            :assessment,
            find_definition(defs, :assessment, a),
            u,
            "nStdUncertValue",
            "nExpandUncertValue",
            "AsymStdUncert",
            "AsymExpandUncert",
        )
    end
    r = first_item(jfield(pv, "PropRepeatability"))
    if r !== nothing
        x = jnum(r, "nPropRepeatValue")
        isnan(x) || push!(
            out,
            parsed_term(
                :property,
                0,
                :statistical,
                find_definition(defs, :statistical, 0),
                x;
                k = 1.0,
                level = NaN,
                repetitions = jint(r, "nRepetitions"),
            ),
        )
    end
    x = jnum(pv, "nPropDeviceSpecValue")
    isnan(x) || push!(
        out,
        parsed_term(:property, 0, :device, find_definition(defs, :device, 0), x; k = NaN),
    )
    for c in jitems(jfield(pv, "CurveDev"))
        a = jint(c, "nCurveDevAssessNum")
        x = jnum(c, "nCurveDevValue")
        isnan(x) || push!(
            out,
            parsed_term(
                :property,
                0,
                :curve_deviation,
                find_definition(defs, :curve_deviation, a),
                x,
            ),
        )
    end
    return isempty(out) ? nothing : out
end

"""
    variable_value_uncertainties!(out, target, index, defs, vv) -> out

Append the uncertainties of one `VariableValue` (assessments, repeatability, device
specification) for the quantity that `target` and `index` name.
"""
function variable_value_uncertainties!(
    out::Vector{ParsedUncertainty},
    target::Symbol,
    index::Int,
    defs::Vector{UncertaintyDefinition},
    vv,
)
    for u in jitems(jfield(vv, "VarUncertainty"))
        a = jint(u, "nUncertAssessNum")
        push_values!(
            out,
            target,
            index,
            :assessment,
            :assessment,
            find_definition(defs, :assessment, a),
            u,
            "nStdUncertValue",
            "nExpandUncertValue",
            "",
            "",
        )
    end
    r = first_item(jfield(vv, "VarRepeatability"))
    if r !== nothing
        x = jnum(r, "nVarRepeatValue")
        isnan(x) || push!(
            out,
            parsed_term(
                target,
                index,
                :statistical,
                find_definition(defs, :statistical, 0),
                x;
                k = 1.0,
                level = NaN,
                repetitions = jint(r, "nRepetitions"),
            ),
        )
    end
    x = jnum(vv, "nVarDeviceSpecValue")
    isnan(x) || push!(
        out,
        parsed_term(target, index, :device, find_definition(defs, :device, 0), x; k = NaN),
    )
    return out
end

"""
    constraint_uncertainties!(out, index, c) -> out

Append the uncertainties of the `index`-th constraint of an experiment: each
`ConstrUncertainty` (numbered by its position, as the schema gives it no number), the
repeatability and the device specification, with their definitions.
"""
function constraint_uncertainties!(out::Vector{ParsedUncertainty}, index::Int, c)
    for (n, u) in enumerate(jitems(jfield(c, "ConstrUncertainty")))
        def = UncertaintyDefinition(
            :assessment,
            n,
            jstr(u, "sUncertEvaluator"),
            "",
            jstr(u, "sUncertEvalMethod"),
            "",
            jnum(u, "nCoverageFactor"),
            percent_fraction(jnum(u, "nUncertLevOfConfid")),
        )
        x = jnum(u, "nStdUncertValue")
        isnan(x) || push!(
            out,
            parsed_term(:constraint, index, :assessment, def, x; k = 1.0, level = NaN),
        )
        x = jnum(u, "nExpandUncertValue")
        isnan(x) || push!(out, parsed_term(:constraint, index, :assessment, def, x))
    end
    r = first_item(jfield(c, "ConstrRepeatability"))
    if r !== nothing
        x = jnum(r, "nRepeatValue")
        def = UncertaintyDefinition(
            :statistical,
            0,
            jstr(r, "sRepeatEvaluator"),
            jstr(r, "eRepeatMethod"),
            jstr(r, "sRepeatMethod"),
            "",
            1.0,
            NaN,
        )
        isnan(x) || push!(
            out,
            parsed_term(
                :constraint,
                index,
                :statistical,
                def,
                x;
                repetitions = jint(r, "nRepetitions"),
            ),
        )
    end
    d = first_item(jfield(c, "ConstrDeviceSpec"))
    if d !== nothing
        x = jnum(d, "nDeviceSpecValue")
        def = UncertaintyDefinition(
            :device,
            0,
            jstr(d, "sDeviceSpecEvaluator"),
            jstr(d, "eDeviceSpecMethod"),
            jstr(d, "sDeviceSpecMethod"),
            "",
            NaN,
            percent_fraction(jnum(d, "nDeviceSpecLevOfConfid")),
        )
        isnan(x) || push!(out, parsed_term(:constraint, index, :device, def, x))
    end
    return out
end

"The rms deviations from a curve that a `Property` states for all its points."
function curve_rms_uncertainties!(out::Vector{ParsedUncertainty}, index::Int, p)
    for c in jitems(jfield(p, "CurveDev"))
        def = UncertaintyDefinition(
            :curve_deviation,
            jint(c, "nCurveDevAssessNum"),
            jstr(c, "sCurveDevEvaluator"),
            "",
            "",
            jstr(c, "sCurveSpec"),
            NaN,
            NaN,
        )
        x = jnum(c, "nCurveRmsDevValue")
        isnan(x) || push!(out, parsed_term(:block, index, :curve_deviation, def, x))
        x = jnum(c, "nCurveRmsRelativeDevValue")
        isnan(x) || push!(
            out,
            parsed_term(:block, index, :curve_deviation, def, x; relative = true),
        )
    end
    return out
end
