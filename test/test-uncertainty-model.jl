@testmodule UncertaintyModelFixture begin
    # A fictitious article with every element of the uncertainty model of ThermoML 4.0: the
    # combined uncertainty in two assessments (one asymmetric), an assessment of the author,
    # the repeatability, the device specification and the deviation from a curve of a property;
    # the same kinds for a temperature variable; the uncertainties of an isochore (a state) and
    # of a temperature constraint; and an assessment of a variable without a column.
    const JSON = """
    {
      "Citation": {
        "sAuthor": ["Doe, J."],
        "sTitle": "A Fictitious Study of Uncertainties",
        "sDOI": "10.5555/tdbfixture-uncertainty",
        "sPubName": "Fictitious Journal of Thermophysics",
        "yrPubYr": "2012"
      },
      "Compound": [
        {"RegNum": {"nOrgNum": 1}, "sCommonName": ["methanol"], "sFormulaMolec": "CH4O",
         "sStandardInChI": "InChI=1S/CH4O/c1-2/h2H,1H3",
         "sStandardInChIKey": "OKKJLVBELUTLKV-UHFFFAOYSA-N"}
      ],
      "PureOrMixtureData": [
        {
          "nPureOrMixtureDataNumber": 1,
          "Component": [{"RegNum": {"nOrgNum": 1}}],
          "PhaseID": [{"ePhase": "Liquid"}],
          "Property": [{
            "nPropNumber": 1,
            "Property-MethodID": {"PropertyGroup": {"HeatCapacityAndDerivedProp": {
              "ePropName": "Molar heat capacity at constant volume, J/K/mol",
              "sMethodName": "adiabatic calorimeter"}}},
            "PropPhaseID": {"ePropPhase": "Liquid"},
            "ePresentation": "Direct value, X",
            "CombinedUncertainty": [
              {"nCombUncertAssessNum": 1, "sCombUncertEvaluator": "Doe, J.",
               "eCombUncertEvalMethod": "Propagation of evaluated standard uncertainties",
               "nCombCoverageFactor": 2, "nCombUncertLevOfConfid": 95},
              {"nCombUncertAssessNum": 2,
               "eCombUncertEvalMethod": "Comparison with reference property values",
               "sCombUncertEvalMethod": "against the reference data of water",
               "nCombCoverageFactor": 2}
            ],
            "PropUncertainty": {"nUncertAssessNum": 3, "sUncertEvaluator": "Roe, R.",
              "sUncertEvalMethod": "from the calibration", "nCoverageFactor": 2,
              "nUncertLevOfConfid": 95},
            "PropRepeatability": {"sRepeatEvaluator": "Doe, J.",
              "eRepeatMethod": "Standard deviation of the mean"},
            "PropDeviceSpec": {"eDeviceSpecMethod": "Specified by the manufacturer",
              "nDeviceSpecLevOfConfid": 95},
            "CurveDev": {"nCurveDevAssessNum": 4, "sCurveSpec": "Eq. 3 of the article",
              "nCurveRmsDevValue": 0.1, "nCurveRmsRelativeDevValue": 0.002}
          }],
          "Constraint": [{
            "nConstraintNumber": 1,
            "ConstraintID": {"ConstraintType": {"eMiscellaneous": "Mass density, kg/m3"}},
            "ConstraintPhaseID": {"eConstraintPhase": "Liquid"},
            "nConstraintValue": 785.3, "nConstrDigits": 4,
            "ConstrUncertainty": {"sUncertEvaluator": "Doe, J.", "nStdUncertValue": 0.5,
              "nCoverageFactor": 2, "nExpandUncertValue": 1.0, "nUncertLevOfConfid": 95},
            "ConstrRepeatability": {"eRepeatMethod": "Other",
              "sRepeatMethod": "spread of three fillings", "nRepeatValue": 0.2,
              "nRepetitions": 3}
          }],
          "Variable": [{
            "nVarNumber": 1,
            "VariableID": {"VariableType": {"eTemperature": "Temperature, K"}},
            "VarUncertainty": {"nUncertAssessNum": 1, "nCoverageFactor": 2,
              "nUncertLevOfConfid": 95},
            "VarRepeatability": {"eRepeatMethod": "Standard deviation of a single value (unbiased)"},
            "VarDeviceSpec": {"eDeviceSpecMethod": "Calibrated by the experimentalist"}
          }],
          "NumValues": [
            {"VariableValue": [{"nVarNumber": 1, "nVarValue": 300.0, "nVarDigits": 4,
               "VarUncertainty": {"nUncertAssessNum": 1, "nExpandUncertValue": 0.02},
               "VarRepeatability": {"nVarRepeatValue": 0.005, "nRepetitions": 5},
               "nVarDeviceSpecValue": 0.01}],
             "PropertyValue": [{"nPropNumber": 1, "nPropValue": 68.1, "nPropDigits": 3,
               "CombinedUncertainty": [
                 {"nCombUncertAssessNum": 1, "nCombStdUncertValue": 0.3,
                  "nCombExpandUncertValue": 0.6},
                 {"nCombUncertAssessNum": 2,
                  "AsymCombExpandUncert": {"nPositiveValue": 0.8, "nNegativeValue": 0.5}}],
               "PropUncertainty": {"nUncertAssessNum": 3, "nStdUncertValue": 0.25,
                 "nExpandUncertValue": 0.5},
               "PropRepeatability": {"nPropRepeatValue": 0.05, "nRepetitions": 10},
               "nPropDeviceSpecValue": 0.4,
               "CurveDev": {"nCurveDevAssessNum": 4, "nCurveDevValue": -0.07}}]},
            {"VariableValue": [{"nVarNumber": 1, "nVarValue": 310.0, "nVarDigits": 4,
               "VarUncertainty": {"nUncertAssessNum": 1, "nExpandUncertValue": 0.02},
               "VarRepeatability": {"nVarRepeatValue": 0.006, "nRepetitions": 5},
               "nVarDeviceSpecValue": 0.01}],
             "PropertyValue": [{"nPropNumber": 1, "nPropValue": 69.0, "nPropDigits": 3,
               "CombinedUncertainty": [
                 {"nCombUncertAssessNum": 1, "nCombStdUncertValue": 0.35,
                  "nCombExpandUncertValue": 0.7},
                 {"nCombUncertAssessNum": 2,
                  "AsymCombExpandUncert": {"nPositiveValue": 0.9}}],
               "PropUncertainty": {"nUncertAssessNum": 3, "nStdUncertValue": 0.25,
                 "nExpandUncertValue": 0.5},
               "PropRepeatability": {"nPropRepeatValue": 0.04, "nRepetitions": 10},
               "nPropDeviceSpecValue": 0.4,
               "CurveDev": {"nCurveDevAssessNum": 4, "nCurveDevValue": 0.05}}]}
          ]
        },
        {
          "nPureOrMixtureDataNumber": 2,
          "Component": [{"RegNum": {"nOrgNum": 1}}],
          "PhaseID": [{"ePhase": "Liquid"}, {"ePhase": "Gas"}],
          "Property": [{
            "nPropNumber": 1,
            "Property-MethodID": {"PropertyGroup": {"VaporPBoilingTAzeotropTandP": {
              "ePropName": "Vapor or sublimation pressure, kPa",
              "sMethodName": "static"}}},
            "PropPhaseID": {"ePropPhase": "Liquid"},
            "ePresentation": "Direct value, X"
          }],
          "Constraint": [{
            "nConstraintNumber": 1,
            "ConstraintID": {"ConstraintType": {"eTemperature": "Temperature, K"}},
            "nConstraintValue": 350.0, "nConstrDigits": 4,
            "ConstrDeviceSpec": {"eDeviceSpecMethod": "Calibrated by the experimentalist",
              "nDeviceSpecValue": 0.05, "nDeviceSpecLevOfConfid": 95}
          }],
          "Variable": [{
            "nVarNumber": 1,
            "VariableID": {"VariableType": {"eMiscellaneous": "Mass density, kg/m3"}},
            "VarPhaseID": {"eVarPhase": "Liquid"},
            "VarUncertainty": {"nUncertAssessNum": 1, "sUncertEvalMethod": "buoyancy"}
          }],
          "NumValues": [
            {"VariableValue": [{"nVarNumber": 1, "nVarValue": 735.0, "nVarDigits": 3,
               "VarUncertainty": {"nUncertAssessNum": 1, "nStdUncertValue": 1.5}}],
             "PropertyValue": [{"nPropNumber": 1, "nPropValue": 161.0, "nPropDigits": 3}]}
          ]
        }
      ]
    }
    """

    import ThermophysicalDB

    function parse_dataset(bytes)
        T = ThermophysicalDB
        ds = T.Dataset()
        source = T.intern!(ds.sources, "thermoml")
        article = T.parse_article("10.5555/tdbfixture-uncertainty.json", bytes)
        isempty(article.error) || error(article.error)
        T.ingest!(ds, article, source, T.BuildReport())
        return ds
    end

    dataset() = parse_dataset(Vector{UInt8}(JSON))

    # The ThermoML JSON of every point of `ds`, and the context of the export.
    function export_json(ds)
        T = ThermophysicalDB
        view = T.DataView(ds)
        context = T.ThermomlContext(view)
        io = IOBuffer()
        T.write_json(
            io,
            T.thermoml_article(context, only(keys(T.articles_of(view))), view.rows),
            0,
            100,
        )
        return take!(io), context
    end

    # The terms as rows that do not depend on the order of the table.
    function term_rows(ds)
        t = ThermophysicalDB.uncertainty_table(ds)
        rows = [
            (
                t.scope[i],
                t.row[i],
                t.quantity[i],
                t.kind[i],
                t.side[i],
                t.value[i],
                isnan(t.negative[i]) ? -1.0 : t.negative[i],
                isnan(t.k[i]) ? -1.0 : t.k[i],
                isnan(t.level[i]) ? -1.0 : t.level[i],
                t.method[i],
                t.method_text[i],
                t.evaluator[i],
                t.curve[i],
                t.assessment[i],
                t.repetitions[i],
                t.relative[i],
            ) for i in eachindex(t.kind)
        ]
        return sort!(rows)
    end
end

@testitem "an UncertaintyRecord is a plain value read from the columns of the table" tags =
    [:unit, :fast] begin
    T = ThermophysicalDB
    @test isbitstype(T.UncertaintyRecord)
    @test sizeof(T.UncertaintyRecord) == 64
    t = T.UncertaintyTable()
    r = T.UncertaintyRecord(;
        scope = :measurement,
        row = 3,
        quantity = :property,
        kind = :expanded,
        value = 0.8,
        negative = 0.5,
        k = 2.0,
        level = 0.95,
        assessment = 2,
    )
    @test r.side == 0x02
    push!(t, r)
    @test length(t) == 1
    @test t[1] === r
    @test collect(t) == [r]
    @test eltype(t) === T.UncertaintyRecord
    first_record(t) = @inbounds t[1]
    first_record(t)
    @test (@allocated first_record(t)) == 0
    @test T.add_uncertainty!(
        t;
        scope = :measurement,
        row = 3,
        quantity = :temperature,
        kind = :curve_deviation,
        value = -0.07,
    ) == 2
    # an asymmetric uncertainty may state one side
    one_side = T.UncertaintyRecord(;
        scope = :measurement,
        row = 1,
        quantity = :property,
        kind = :expanded,
        value = 0.9,
        side = :asymmetric,
    )
    push!(t, one_side)
    @test t.side[3] == 0x02 && isnan(t.negative[3])
    # what a record refuses
    term(; kwargs...) = T.UncertaintyRecord(;
        scope = :measurement,
        row = 1,
        quantity = :property,
        kind = :statistical,
        value = 0.1,
        kwargs...,
    )
    @test_throws ArgumentError push!(t, term(; value = -0.1))
    @test_throws ArgumentError push!(t, term(; k = 0.0))
    @test_throws ArgumentError push!(t, term(; level = 95.0))
    @test_throws ArgumentError push!(t, term(; quantity = :condition))
    @test_throws ArgumentError push!(t, term(; scope = :state))
    @test_throws ArgumentError term(; distribution = :lognormal)
    @test length(t) == 3
end

@testitem "every element of the uncertainty model of ThermoML is read into the table" setup =
    [UncertaintyModelFixture] tags = [:unit, :fast] begin
    T = ThermophysicalDB
    ds = UncertaintyModelFixture.dataset()
    @test T.validate(ds)
    u = ds.uncertainties
    t = T.uncertainty_table(ds)
    @test length(u) == 30
    count_of(scope, quantity) =
        count(i -> t.scope[i] == scope && t.quantity[i] == quantity, eachindex(t.kind))
    @test count_of("state", "state") == 6        # the isochore, at each point
    @test count_of("measurement", "temperature") == 6
    @test count_of("measurement", "property") == 14
    @test count_of("block", "property") == 2
    @test count_of("condition", "condition") == 2
    # the first assessment of the combined uncertainty is the `unc` column
    m = ds.measurements
    @test m.unc[1:2] == [0.6, 0.7]
    @test m.unc_k[1] == 2.0
    # the terms of the first point, with the fields of their definitions
    point(i) =
        t.scope[i] == "measurement" && t.measurement[i] == 1 && t.quantity[i] == "property"
    find(predicate) = only(filter(i -> point(i) && predicate(i), eachindex(t.kind)))
    c = find(i -> t.kind[i] == "combined")
    @test t.value[c] == 0.3 && t.k[c] == 1.0 && t.assessment[c] == 1
    @test t.method[c] == "Propagation of evaluated standard uncertainties"
    @test t.evaluator[c] == "Doe, J."
    a = find(i -> t.kind[i] == "expanded")
    @test t.side[a] == "asymmetric" && t.value[a] == 0.8 && t.negative[a] == 0.5
    @test t.assessment[a] == 2 && t.k[a] == 2.0
    @test t.method_text[a] == "against the reference data of water"
    s = find(i -> t.kind[i] == "assessment" && t.k[i] == 1.0)
    @test t.value[s] == 0.25 && t.evaluator[s] == "Roe, R."
    @test t.method_text[s] == "from the calibration"
    e = find(i -> t.kind[i] == "assessment" && t.k[i] == 2.0)
    @test t.value[e] == 0.5 && t.level[e] == 0.95
    r = find(i -> t.kind[i] == "statistical")
    @test t.value[r] == 0.05 && t.repetitions[r] == 10
    @test t.method[r] == "Standard deviation of the mean"
    d = find(i -> t.kind[i] == "device")
    @test t.value[d] == 0.4 && isnan(t.k[d]) && t.level[d] == 0.95
    @test t.method[d] == "Specified by the manufacturer"
    v = find(i -> t.kind[i] == "curve_deviation")
    @test t.value[v] == -0.07 && t.curve[v] == "Eq. 3 of the article"
    # the second point states only the positive side of its asymmetric uncertainty
    two = only(
        i for i in eachindex(t.kind) if t.measurement[i] == 2 && t.side[i] == "asymmetric"
    )
    @test t.value[two] == 0.9 && isnan(t.negative[two])
    # the rms deviation of the block, absolute and relative
    block = filter(i -> t.scope[i] == "block", eachindex(t.kind))
    @test sort(t.value[block]) == [0.002, 0.1]
    @test sum(t.relative[block]) == 1
    @test all(==(T.NO_ID), t.measurement[block])
    # the isochore: its terms are those of the state of each point
    states = filter(i -> t.scope[i] == "state", eachindex(t.kind))
    @test sort(unique(t.measurement[states])) == Int32[1, 2]
    rep = only(i for i in states if t.kind[i] == "statistical" && t.measurement[i] == 1)
    @test t.value[rep] == 0.2 && t.repetitions[rep] == 3 && t.method[rep] == "Other"
    @test t.method_text[rep] == "spread of three fillings"
    # the temperature constraint and the density of the liquid of the VLE point
    conditions = filter(i -> t.scope[i] == "condition", eachindex(t.kind))
    kinds = Dict(t.kind[i] => i for i in conditions)
    @test t.value[kinds["device"]] == 0.05
    @test t.measurement[kinds["device"]] == T.NO_ID
    @test t.value[kinds["assessment"]] == 1.5 &&
          t.method_text[kinds["assessment"]] == "buoyancy"
    @test t.measurement[kinds["assessment"]] == 3
    # the fits read the column, at k = 2
    @test T.expanded_uncertainty(T.points(ds), :property)[1:2] ≈ [0.6, 0.7]
end

@testitem "the ThermoML export writes every uncertainty back and reads the same terms" setup =
    [UncertaintyModelFixture] tags = [:unit, :fast] begin
    T = ThermophysicalDB
    ds = UncertaintyModelFixture.dataset()
    bytes, context = UncertaintyModelFixture.export_json(ds)
    @test T.uncertainties_not_exported(context) == 0
    doc = T.JSON.parse(String(copy(bytes)))
    block = doc["PureOrMixtureData"][1]
    property = only(block["Property"])
    @test length(property["CombinedUncertainty"]) == 2
    @test property["PropRepeatability"]["eRepeatMethod"] == "Standard deviation of the mean"
    @test property["CurveDev"]["nCurveRmsDevValue"] == 0.1
    # the elements of a property are in the order of the schema
    @test collect(keys(property))[(end-4):end] == [
        "CombinedUncertainty",
        "PropUncertainty",
        "PropRepeatability",
        "PropDeviceSpec",
        "CurveDev",
    ]
    variable = only(block["Variable"])
    @test variable["VarDeviceSpec"]["eDeviceSpecMethod"] ==
          "Calibrated by the experimentalist"
    value = block["NumValues"][1]["PropertyValue"][1]
    @test value["CombinedUncertainty"][1]["nCombExpandUncertValue"] == 0.6
    @test value["CombinedUncertainty"][2]["AsymCombExpandUncert"]["nNegativeValue"] == 0.5
    @test only(block["Constraint"])["ConstrRepeatability"]["nRepetitions"] == 3
    back = UncertaintyModelFixture.parse_dataset(bytes)
    @test T.validate(back)
    @test UncertaintyModelFixture.term_rows(back) == UncertaintyModelFixture.term_rows(ds)
    @test isequal(back.measurements.unc, ds.measurements.unc)
end

@testitem "the uncertainty terms survive the cache, a subset, a copy and an append" setup =
    [UncertaintyModelFixture] tags = [:unit, :fast] begin
    T = ThermophysicalDB
    ds = UncertaintyModelFixture.dataset()
    rows = UncertaintyModelFixture.term_rows
    store = Dict{String,Any}()
    T.write_dataset((key, value) -> (store[key] = value; nothing), ds)
    @test rows(T.restore_dataset(key -> store[key])) == rows(ds)
    @test rows(T.copy_dataset(ds)) == rows(ds)
    # the second point and its state go; the terms that stay follow their rows
    sub = T.subset_dataset(ds, T.keep_points(ds, BitVector([1, 0, 1]), true))
    @test T.validate(sub)
    t = T.uncertainty_table(sub)
    @test length(sub.uncertainties) == 30 - 3 - 3 - 7
    @test all(m -> m in (T.NO_ID, 1, 2), t.measurement)
    @test count(==("block"), t.scope) == 2
    # appended after a dataset, the rows are counted after its own
    both = T.copy_dataset(ds)
    T.append_subset!(both, ds)
    @test T.validate(both)
    @test length(both.uncertainties) == 60
end

@testitem "the uncertainty terms of a database of schema version 8 gain the new columns" setup =
    [UncertaintyModelFixture] tags = [:unit, :fast] begin
    T = ThermophysicalDB
    ds = UncertaintyModelFixture.dataset()
    # version 8 had terms of the points and of the experiments only, and no states
    u = ds.uncertainties
    for name in fieldnames(T.UncertaintyTable)
        empty!(getfield(u, name))
    end
    T.set_uncertainty!(
        ds;
        scope = :measurement,
        row = 1,
        quantity = :temperature,
        statistical = 0.02,
    )
    store = Dict{String,Any}()
    T.write_dataset((key, value) -> (store[key] = value; nothing), ds)
    for key in collect(keys(store))
        name = split(key, '/')
        (
            startswith(key, "states/") ||
            key == "pool/state_units" ||
            (
                name[1] == "uncertainties" && !(
                    name[2] in (
                        "scope",
                        "row",
                        "quantity",
                        "kind",
                        "origin",
                        "value",
                        "k",
                        "level",
                        "method",
                    )
                )
            )
        ) && delete!(store, key)
    end
    store["schema_version"] = 8
    migrated = T.restore_dataset(key -> store[key])
    @test T.validate(migrated)
    @test isequal(T.uncertainty_table(migrated), T.uncertainty_table(ds))
    @test all(==(0x01), migrated.uncertainties.side)
end
