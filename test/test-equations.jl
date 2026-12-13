@testmodule EquationsFixture begin
    import ThermophysicalDB
    # An article with an equation of its data: an Antoine equation of the vapour pressure with
    # its parameters, a constant and the covariances of its parameters.
    const JSON = """
    {
      "Citation": {"sAuthor": ["Doe, J."], "sTitle": "Fictitious equations",
        "sDOI": "10.5555/tdbfixture-equations", "sPubName": "Fictitious Journal",
        "yrPubYr": "2016"},
      "Compound": [
        {"RegNum": {"nOrgNum": 1}, "sStandardInChIKey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
         "sCommonName": ["ethanol"], "sFormulaMolec": "C2H6O"}
      ],
      "PureOrMixtureData": [
        {
          "nPureOrMixtureDataNumber": 1,
          "Component": [{"RegNum": {"nOrgNum": 1}}],
          "PhaseID": [{"ePhase": "Liquid"}, {"ePhase": "Gas"}],
          "Property": [{
            "nPropNumber": 1,
            "Property-MethodID": {"PropertyGroup": {"VaporPBoilingTAzeotropTandP": {
              "ePropName": "Vapor or sublimation pressure, kPa", "sMethodName": "static"}}},
            "PropPhaseID": [{"ePropPhase": "Liquid"}, {"ePropPhase": "Gas"}],
            "ePresentation": "Direct value, X"
          }],
          "Variable": [{
            "nVarNumber": 1,
            "VariableID": {"VariableType": {"eTemperature": "Temperature, K"}},
            "VarPhaseID": {"eVarPhase": "Liquid"}
          }],
          "NumValues": [
            {"VariableValue": [{"nVarNumber": 1, "nVarValue": 300.0, "nVarDigits": 4}],
             "PropertyValue": [{"nPropNumber": 1, "nPropValue": 8.8, "nPropDigits": 2}]},
            {"VariableValue": [{"nVarNumber": 1, "nVarValue": 320.0, "nVarDigits": 4}],
             "PropertyValue": [{"nPropNumber": 1, "nPropValue": 25.3, "nPropDigits": 3}]}
          ],
          "Equation": [{
            "eEqName": "ThermoML.Antoine.VaporPressure",
            "urlMathSource": "http://trc.nist.gov/ThermoML/Antoine.VaporPressure.xml",
            "EqProperty": [{"nPropNumber": 1, "sEqSymbol": "p", "nEqPropRangeMin": 5,
                            "nEqPropRangeMax": 30}],
            "EqVariable": [{"nVarNumber": 1, "sEqSymbol": "T", "nEqVarRangeMin": 300,
                            "nEqVarRangeMax": 320}],
            "EqParameter": [
              {"nEqParNumber": 1, "sEqParSymbol": "A", "nEqParValue": 7.2, "nEqParDigits": 5},
              {"nEqParNumber": 2, "sEqParSymbol": "B", "nEqParValue": 1600.0, "nEqParDigits": 5},
              {"nEqParNumber": 3, "sEqParSymbol": "C", "nEqParValue": -47.0, "nEqParDigits": 4}],
            "EqConstant": [{"sEqConstantSymbol": "n", "nEqConstantIndex": [1, 2],
                            "nEqConstantValue": 1.0, "nEqConstantDigits": 1}],
            "Covariance": [
              {"nEqParNumber1": 1, "nEqParNumber2": 1, "nCovarianceValue": 0.01},
              {"nEqParNumber1": 1, "nEqParNumber2": 2, "nCovarianceValue": 0.5}],
            "nCovarianceLevOfConfid": 95
          }]
        }
      ]
    }
    """

    function parse_dataset(bytes)
        T = ThermophysicalDB
        ds = T.Dataset()
        source = T.intern!(ds.sources, "thermoml")
        article = T.parse_article("10.5555/tdbfixture-equations.json", bytes)
        isempty(article.error) || error(article.error)
        T.ingest!(ds, article, source, T.BuildReport())
        return ds
    end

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
        return take!(io)
    end

    # What an equation says, without the row of its experiment.
    summary(q) = (
        q.name,
        q.standard,
        q.url,
        q.parameters,
        q.constants,
        (q.symbols.role, q.symbols.symbol, q.symbols.target, q.symbols.low, q.symbols.high),
        q.covariance,
    )
end

@testitem "an equation of the data is read, kept and written back" setup =
    [EquationsFixture] tags = [:unit] begin
    T = ThermophysicalDB
    F = EquationsFixture
    ds = F.parse_dataset(Vector{UInt8}(F.JSON))
    T.validate(ds)
    q = only(T.equations(ds))
    @test q.name == "ThermoML.Antoine.VaporPressure" && q.standard
    @test q.parameters.symbol == ["A", "B", "C"] &&
          q.parameters.value == [7.2, 1600.0, -47.0]
    @test q.constants.index == [[1, 2]] && q.constants.digits == [1]
    @test q.symbols.role == [:property, :variable]
    @test q.symbols.target == ["Vapor or sublimation pressure, kPa", "Temperature, K"]
    @test q.covariance[1, 2] == q.covariance[2, 1] == 0.5 && isnan(q.covariance[3, 3])
    @test only(T.equations(T.DataView(ds))).name == q.name
    @test isempty(T.equations(T.DataView(ds, Int32[])))
    # the export writes it back, and it is read the same
    back = F.parse_dataset(F.export_json(ds))
    @test isequal(F.summary(only(T.equations(back))), F.summary(q))
    # a copy, an append and the cache keep it; a subset without its experiment drops it
    @test isequal(F.summary(only(T.equations(T.copy_dataset(ds)))), F.summary(q))
    both = T.copy_dataset(ds)
    T.append_subset!(both, ds)
    T.validate(both)
    @test length(T.equations(both)) == 2 &&
          length(unique(x.experiment for x in T.equations(both))) == 2
    store = Dict{String,Any}()
    T.write_dataset((k, v) -> (store[k] = v), ds)
    @test isequal(
        F.summary(only(T.equations(T.restore_dataset(k -> store[k])))),
        F.summary(q),
    )
    # a file of schema version 9 written before the equations were kept is read without them
    old = Dict{String,Any}(k => v for (k, v) in store if !startswith(k, "equation"))
    old["schema_version"] = 9
    @test isempty(T.equations(T.restore_dataset(k -> old[k])))
    keep = T.keep_all(ds)
    keep.experiments .= false
    keep.measurements .= false
    @test isempty(T.subset_dataset(ds, keep).equations.experiment)
end

@testitem "a fit is added to an experiment as an equation" setup = [EquationsFixture] tags =
    [:unit] begin
    T = ThermophysicalDB
    F = EquationsFixture
    ds = F.parse_dataset(Vector{UInt8}(F.JSON))
    spec = T.EquationSpec(;
        name = "Antoine (own fit)",
        parameters = Any[
            (; number = 1, symbol = "A", value = 7.1),
            (; number = 2, symbol = "B", value = 1590.0),
        ],
        symbols = Any[(; role = :variable, symbol = "T", target = "Temperature, K")],
        covariances = Any[(; first = 1, second = 2, value = 0.2)],
    )
    e = T.add_equation!(ds, 1, spec)
    @test e == 2
    q = T.equations(ds)[2]
    @test !q.standard && q.parameters.digits == [15, 15] && q.covariance[2, 1] == 0.2
    @test_throws ArgumentError T.add_equation!(ds, 5, spec)
    @test_throws ArgumentError T.add_equation!(
        ds,
        1,
        T.EquationSpec(; name = "x", parameters = Any[(; symbol = "A", value = NaN)]),
    )
    # written back with its own name, and the variable it takes
    back = only(T.equations(F.parse_dataset(F.export_json(ds)))[2:2])
    @test back.name == "Antoine (own fit)" && back.symbols.symbol == ["T"]
    # the covariance of the parameters of a fit, as the entries of its upper triangle
    @test T.covariance_entries([1.0 0.1; 0.1 2.0], 2) == Any[
        (; first = 1, second = 1, value = 1.0),
        (; first = 1, second = 2, value = 0.1),
        (; first = 2, second = 2, value = 2.0),
    ]
    @test_throws ArgumentError T.covariance_entries(zeros(3, 3), 2)
end
