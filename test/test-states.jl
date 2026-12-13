@testmodule StatesFixture begin
    # A fictitious article with the three ways a density reaches the parser: an isochore (a
    # constraint) and a density that changes from point to point (a variable), both of a
    # single-phase fluid without pressure, so they define the state; and the density of the
    # liquid of a two-phase experiment, which is a condition, not a state.
    const JSON = """
    {
      "Citation": {
        "sAuthor": ["Doe, J."],
        "sTitle": "A Fictitious Study of Isochoric Heat Capacities",
        "sDOI": "10.5555/tdbfixture-states",
        "sPubName": "Fictitious Journal of Thermophysics",
        "yrPubYr": "2010"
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
            "nPropNumber": 1, "ePresentation": "Direct value, X",
            "PropPhaseID": {"ePropPhase": "Liquid"},
            "Property-MethodID": {"PropertyGroup": {"HeatCapacityAndDerivedProp": {
              "ePropName": "Molar heat capacity at constant volume, J/K/mol",
              "sMethodName": "adiabatic calorimeter"}}}
          }],
          "Constraint": [{
            "nConstraintNumber": 1, "nConstraintValue": 785.3, "nConstrDigits": 4,
            "ConstraintID": {"ConstraintType": {"eMiscellaneous": "Mass density, kg/m3"}},
            "ConstraintPhaseID": {"eConstraintPhase": "Liquid"}
          }],
          "Variable": [
            {"nVarNumber": 1, "VariableID": {"VariableType": {"eTemperature": "Temperature, K"}}}
          ],
          "NumValues": [
            {"VariableValue": [{"nVarNumber": 1, "nVarValue": 300.0, "nVarDigits": 4}],
             "PropertyValue": [{"nPropNumber": 1, "nPropValue": 68.1, "nPropDigits": 3}]},
            {"VariableValue": [{"nVarNumber": 1, "nVarValue": 310.0, "nVarDigits": 4}],
             "PropertyValue": [{"nPropNumber": 1, "nPropValue": 69.0, "nPropDigits": 3}]}
          ]
        },
        {
          "nPureOrMixtureDataNumber": 2,
          "Component": [{"RegNum": {"nOrgNum": 1}}],
          "PhaseID": [{"ePhase": "Fluid (supercritical or subcritical phases)"}],
          "Property": [{
            "nPropNumber": 1, "ePresentation": "Direct value, X",
            "PropPhaseID": {"ePropPhase": "Fluid (supercritical or subcritical phases)"},
            "Property-MethodID": {"PropertyGroup": {"HeatCapacityAndDerivedProp": {
              "ePropName": "Molar heat capacity at constant volume, J/K/mol",
              "sMethodName": "adiabatic calorimeter"}}}
          }],
          "Variable": [
            {"nVarNumber": 1, "VariableID": {"VariableType": {"eTemperature": "Temperature, K"}}},
            {"nVarNumber": 2, "VariableID": {"VariableType": {"eMiscellaneous": "Amount density, mol/m3"}}}
          ],
          "NumValues": [
            {"VariableValue": [{"nVarNumber": 1, "nVarValue": 520.0, "nVarDigits": 4},
                               {"nVarNumber": 2, "nVarValue": 8000.0, "nVarDigits": 4}],
             "PropertyValue": [{"nPropNumber": 1, "nPropValue": 80.5, "nPropDigits": 3}]},
            {"VariableValue": [{"nVarNumber": 1, "nVarValue": 530.0, "nVarDigits": 4},
                               {"nVarNumber": 2, "nVarValue": 9000.0, "nVarDigits": 4}],
             "PropertyValue": [{"nPropNumber": 1, "nPropValue": 79.5, "nPropDigits": 3}]}
          ]
        },
        {
          "nPureOrMixtureDataNumber": 3,
          "Component": [{"RegNum": {"nOrgNum": 1}}],
          "PhaseID": [{"ePhase": "Liquid"}, {"ePhase": "Gas"}],
          "Property": [{
            "nPropNumber": 1, "ePresentation": "Direct value, X",
            "PropPhaseID": {"ePropPhase": "Liquid"},
            "Property-MethodID": {"PropertyGroup": {"VaporPBoilingTAzeotropTandP": {
              "ePropName": "Vapor or sublimation pressure, kPa",
              "sMethodName": "static"}}}
          }],
          "Variable": [
            {"nVarNumber": 1, "VariableID": {"VariableType": {"eTemperature": "Temperature, K"}}},
            {"nVarNumber": 2, "VariableID": {"VariableType": {"eMiscellaneous": "Mass density, kg/m3"}},
             "VarPhaseID": {"eVarPhase": "Liquid"}}
          ],
          "NumValues": [
            {"VariableValue": [{"nVarNumber": 1, "nVarValue": 350.0, "nVarDigits": 4},
                               {"nVarNumber": 2, "nVarValue": 735.0, "nVarDigits": 3}],
             "PropertyValue": [{"nPropNumber": 1, "nPropValue": 161.0, "nPropDigits": 3}]}
          ]
        }
      ]
    }
    """

    import ThermophysicalDB

    function dataset()
        T = ThermophysicalDB
        ds = T.Dataset()
        source = T.intern!(ds.sources, "thermoml")
        article = T.parse_article("10.5555/tdbfixture-states.json", Vector{UInt8}(JSON))
        isempty(article.error) || error(article.error)
        T.ingest!(ds, article, source, T.BuildReport())
        return ds
    end
end

@testitem "a density of a single-phase point without pressure is a state, a VLE density a condition" setup =
    [StatesFixture] tags = [:unit, :fast] begin
    T = ThermophysicalDB
    ds = StatesFixture.dataset()
    @test T.validate(ds)
    st = ds.states
    @test length(st) == 4
    @test st.row == Int32[1, 2, 3, 4]
    @test [T.STATE_QUANTITIES[q].name for q in st.quantity] == [:mass_density, :mass_density, :amount_density, :amount_density]
    @test st.value == [785.3, 785.3, 8000.0, 9000.0]
    @test st.digits == UInt8[4, 4, 4, 4]
    @test T.pool_string(ds.state_units, st.unit[1]) == "kg/m3"
    # the isochore and the varying density left the conditions; the VLE density stayed
    cd = ds.conditions
    others = [i for i in eachindex(cd.row) if cd.role[i] != 0x03]
    @test length(others) == 1
    i = only(others)
    @test T.pool_string(ds.condition_labels, cd.label[i]) == "Mass density, kg/m3"
    @test T.pool_string(ds.phases, cd.phase[i]) == "Liquid"
    @test cd.value[i] == 735.0
    @test T.state_rows(st, 3) == 3:3
    @test isempty(T.state_rows(st, 5))
end

@testitem "points, table and state_table read the states" setup = [StatesFixture] tags =
    [:unit, :fast] begin
    T = ThermophysicalDB
    ds = StatesFixture.dataset()
    @test T.points(ds; state = :mass_density => (780, 790)).rows == Int32[1, 2]
    @test T.points(ds; state = :amount_density => (nothing, 8500)).rows == Int32[3]
    @test isempty(
        T.points(ds; state = [:mass_density => (0, Inf), :amount_density => (0, Inf)]),
    )
    @test_throws ArgumentError T.points(ds; state = :density => (0, 1))
    @test T.has_state(ds).rows == Int32[1, 2, 3, 4]
    @test T.has_state(ds, :amount_density).rows == Int32[3, 4]
    @test isequal(T.state_column(ds, :mass_density), [785.3, 785.3, NaN, NaN, NaN])
    # a selection out of order (sorted for a table) is joined by binary search
    @test isequal(
        T.state_column(T.DataView(ds, Int32[4, 1]), :amount_density),
        [9000.0, NaN],
    )
    t = T.table(T.DataView(ds); states = true)
    @test isequal(t[:mass_density], [785.3, 785.3, NaN, NaN, NaN])
    @test isequal(t[:amount_density], [NaN, NaN, 8000.0, 9000.0, NaN])
    t = T.table(T.DataView(ds); states = :molar_volume)
    @test all(isnan, t[:molar_volume])
    s = T.state_table(T.points(ds; state = :amount_density => (0, Inf)))
    @test s.measurement == Int32[3, 4]
    @test s.unit == ["mol/m3", "mol/m3"]
    @test s.reference_value == [8000.0, 9000.0]
    @test T.state_of(T.DataView(ds)) == [:Tstate, :Tstate, :Tstate, :Tstate, :saturation]
    @test T.state_unit_factor("g/cm3", T.STATE_QUANTITIES[1]) == 1000.0
    @test_throws ArgumentError T.state_unit_factor("kPa", T.STATE_QUANTITIES[1])
end

@testitem "a subset, a copy and an append keep the states sorted with their points" setup =
    [StatesFixture] tags = [:unit, :fast] begin
    T = ThermophysicalDB
    ds = StatesFixture.dataset()
    sub = T.subset_dataset(ds, T.keep_points(ds, BitVector([0, 1, 0, 1, 1]), true))
    @test T.validate(sub)
    # the block of a property is named by its first point that stays, and so are its extras
    @test sub.measurements.block == Int32[1, 2, 3]
    @test sub.states.row == Int32[1, 2]
    @test sub.states.value == [785.3, 9000.0]
    copy = T.copy_dataset(ds)
    @test copy.states.row == ds.states.row && copy.states.value == ds.states.value
    @test_throws ArgumentError T.add_state!(
        ds.states;
        row = 1,
        quantity = 1,
        value = 1.0,
        unit = 1,
    )
end

@testitem "the ThermoML export writes an isochore as a constraint and reads back" setup =
    [StatesFixture] tags = [:unit, :fast] begin
    T = ThermophysicalDB
    ds = StatesFixture.dataset()
    view = T.DataView(ds)
    io = IOBuffer()
    T.write_json(
        io,
        T.thermoml_article(
            T.ThermomlContext(view),
            only(keys(T.articles_of(view))),
            view.rows,
        ),
        0,
        100,
    )
    bytes = take!(io)
    doc = T.JSON.parse(String(copy(bytes)))
    blocks = doc["PureOrMixtureData"]
    constraint = only(blocks[1]["Constraint"])
    @test constraint["ConstraintID"]["ConstraintType"]["eMiscellaneous"] ==
          "Mass density, kg/m3"
    @test constraint["nConstraintValue"] == 785.3
    @test constraint["nConstrDigits"] == 4
    @test any(
        v ->
            get(v["VariableID"]["VariableType"], "eMiscellaneous", "") ==
            "Amount density, mol/m3",
        blocks[2]["Variable"],
    )
    back = T.Dataset()
    source = T.intern!(back.sources, "thermoml")
    article = T.parse_article("10.5555/tdbfixture-states.json", bytes)
    @test article.error == ""
    T.ingest!(back, article, source, T.BuildReport())
    @test back.states.row == ds.states.row
    @test back.states.quantity == ds.states.quantity
    @test back.states.value == ds.states.value
    @test back.states.digits == ds.states.digits
end

@testitem "a database of schema version 8 is read and its states moved out of the conditions" setup =
    [StatesFixture] tags = [:unit, :fast] begin
    T = ThermophysicalDB
    ds = StatesFixture.dataset()
    # the same data as version 8 kept it: the states are conditions of the experiment or the point
    old = T.copy_dataset(ds)
    st = old.states
    mass = T.intern!(old.condition_labels, "Mass density, kg/m3")
    amount = T.intern!(old.condition_labels, "Amount density, mol/m3")
    misc = T.intern!(old.condition_groups, "eMiscellaneous")
    liquid = T.intern!(old.phases, "Liquid")
    T.add_condition!(
        old.conditions;
        scope = :experiment,
        row = 1,
        role = :constraint,
        group = misc,
        label = mass,
        value = 785.3,
        digits = 4,
        phase = liquid,
    )
    for (row, value) in ((3, 8000.0), (4, 9000.0))
        T.add_condition!(
            old.conditions;
            scope = :measurement,
            row,
            role = :variable,
            group = misc,
            label = amount,
            value,
            digits = 4,
        )
    end
    store = Dict{String,Any}()
    T.write_dataset((k, v) -> (store[k] = v), old)
    for key in collect(keys(store))
        (startswith(key, "states/") || key == "pool/state_units") && delete!(store, key)
    end
    store["schema_version"] = 8
    migrated = T.restore_dataset(key -> store[key])
    @test T.validate(migrated)
    @test migrated.states.row == ds.states.row
    @test migrated.states.quantity == ds.states.quantity
    @test migrated.states.value == ds.states.value
    @test length(migrated.conditions) == length(ds.conditions)
    store["schema_version"] = 7
    @test_throws ArgumentError T.restore_dataset(key -> store[key])
end

@testitem "a point of the user can state its density instead of the pressure" setup =
    [Fixtures, ThermoMLFixture, TwoDatabases, OwnData] tags = [:unit] begin
    T = ThermophysicalDB
    mktempdir() do dir
        db = OwnData.archive_only(joinpath(dir, "thermoml"))
        T.add_database!(db, "my_lab"; dir = joinpath(dir, "databases"))
        ref = T.add_reference!(db; doi = "10.5555/Mine-states", year = 2024)
        exp = T.add_experiment!(
            ref;
            components = ["water"],
            compounds = OwnData.compound_db(),
        )
        T.add_measurement!(
            exp;
            property = "Molar heat capacity at constant volume",
            unit = "J/K/mol",
            value = 74.5,
            temperature = 300.0,
            state = :mass_density => "0.9965 g/cm3",
        )
        T.add_measurement!(
            exp;
            property = "Molar heat capacity at constant volume",
            unit = "J/K/mol",
            value = 74.0,
            temperature = 310.0,
            state = [:mass_density => 993.3, :molar_entropy => 70.0],
        )
        @test_throws ArgumentError T.add_measurement!(
            exp;
            property = "Molar heat capacity at constant volume",
            unit = "J/K/mol",
            value = 74.0,
            temperature = 310.0,
            pressure = 101.325,
            state = :mass_density => 993.3,
        )
        @test_throws ArgumentError T.add_measurement!(
            exp;
            property = "Molar heat capacity at constant volume",
            unit = "J/K/mol",
            value = 74.0,
            temperature = 310.0,
            state = :mass_density => "1 kPa",
        )
        v = T.points(db; doi = "10.5555/Mine-states")
        @test length(v) == 2
        @test T.state_column(
            T.points(v; state = :mass_density => (990, 1000)),
            :mass_density,
        ) ≈ [996.5, 993.3]
        @test length(T.has_state(v, :molar_entropy)) == 1
        r = T.add_reference_data!(
            db;
            reference = (doi = "10.5555/Mine-states-2", year = 2024),
            experiments = [(
                components = ["water"],
                compounds = OwnData.compound_db(),
                property = "Molar heat capacity at constant volume",
                unit = "J/K/mol",
                temperature = [300.0, 310.0],
                value = [74.5, 74.0],
                state = [:mass_density => 996.5, :mass_density => 993.3],
            )],
            warn_duplicates = false,
            on_conflict = :keep,
        )
        @test r.points == 2
        w = T.points(db; doi = "10.5555/Mine-states-2")
        @test T.state_column(w, :mass_density) == [996.5, 993.3]
        # the table of a selection of both databases keeps the unit of its state columns
        u = T.points(db; component = "water")
        @test count(!isempty, u.parts) == 2
        t = T.table(u; states = true, state_units = (; mass_density = "g/cm3"))
        @test haskey(t, :database) && T.column_unit(t, :mass_density) == "g/cm3"
        @test sort(filter(!isnan, t.mass_density)) ≈ [0.9933, 0.9933, 0.9965, 0.9965]
    end
end

@testitem "the state columns of a table take the unit asked for, as quantities too" setup =
    [StatesFixture] tags = [:unit, :fast] begin
    using Unitful: Unitful, @u_str, ustrip, unit
    T = ThermophysicalDB
    ds = StatesFixture.dataset()
    v = T.DataView(ds)
    # without a units package: plain numbers, and the unit kept by the table
    t = T.table(v; states = true)
    @test T.column_unit(t, :mass_density) == "kg/m3"
    @test T.column_unit(t, :amount_density) == "mol/m3"
    @test (T.column_unit(t, :temperature), T.column_unit(t, :pressure)) == ("K", "kPa")
    t = T.table(v; states = true, state_units = (; mass_density = "g/cm3"))
    @test isequal(t[:mass_density], [0.7853, 0.7853, NaN, NaN, NaN])
    @test isequal(t[:amount_density], [NaN, NaN, 8000.0, 9000.0, NaN])
    @test T.column_unit(t, :mass_density) == "g/cm3"
    @test T.column_unit(t[[:temperature, :mass_density]], :mass_density) == "g/cm3"
    @test !haskey(getfield(t[[:temperature]], :state_units), :mass_density)
    @test occursin("mass_density [g/cm3]", sprint(show, MIME"text/plain"(), t))
    t = T.table(v; states = [:molar_volume], state_units = [:molar_volume => "cm3/mol"])
    @test T.column_unit(t, :molar_volume) == "cm3/mol"
    t = T.table(v; states = true, units = :si)
    @test T.column_unit(t, :mass_density) == "kg/m^3"
    @test_throws ArgumentError T.column_unit(t, :doi)

    # with quantities, every state column is a column of quantities of one concrete type (the
    # last point is of another property, in another unit)
    v = T.DataView(ds, Int32[1, 2, 3, 4])
    t = T.table(v; states = true, quantities = Unitful)
    @test isconcretetype(eltype(t[:mass_density]))
    @test unit(first(t[:mass_density])) == u"kg/m^3"
    @test unit(t[:amount_density][3]) == u"mol/m^3"
    @test isnan(ustrip(t[:mass_density][3]))
    t = T.table(
        v;
        states = true,
        quantities = Unitful,
        state_units = (; mass_density = "g/cm3"),
    )
    @test unit(first(t[:mass_density])) == u"g/cm^3" &&
          ustrip(first(t[:mass_density])) ≈ 0.7853
    # a unit object chooses the units package by itself
    t = T.table(v; states = true, state_units = (; amount_density = u"mol/L"))
    @test unit(t[:amount_density][3]) == u"mol/L" && ustrip(t[:amount_density][3]) ≈ 8.0
    @test unit(first(t[:mass_density])) == u"kg/m^3"
    t = T.table(v; states = true, units = :si, quantities = Unitful)
    @test unit(first(t[:mass_density])) == u"kg/m^3"

    @test_throws ArgumentError T.table(v; state_units = (; mass_density = "g/cm3"))
    @test_throws ArgumentError T.table(
        v;
        states = true,
        units = :si,
        state_units = (; mass_density = "g/cm3"),
    )
    @test_throws ArgumentError T.table(
        v;
        states = true,
        state_units = (; mass_density = "kPa"),
    )
    @test_throws ArgumentError T.table(
        v;
        states = true,
        state_units = (; density = "g/cm3"),
    )
    @test_throws ArgumentError T.table(v; states = true, state_units = "g/cm3")
end

@testitem "a fit reads the density of a point given at (rho, T)" setup =
    [Fixtures, ThermoMLFixture, TwoDatabases, OwnData] tags = [:unit, :clapeyron] begin
    using Clapeyron
    T = ThermophysicalDB
    ext = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    mktempdir() do dir
        db = OwnData.archive_only(joinpath(dir, "thermoml"))
        T.add_database!(db, "my_lab"; dir = joinpath(dir, "databases"))
        T.add_reference_data!(
            db;
            reference = (doi = "10.5555/Fit-states", year = 2024),
            experiments = [(
                components = ["water"],
                compounds = OwnData.compound_db(),
                property = "Molar heat capacity at constant volume",
                unit = "J/K/mol",
                phase = "Liquid",
                temperature = [300.0, 310.0, 320.0],
                pressure = [NaN, NaN, 101.325],
                value = [74.5, 74.0, 73.5],
                state = [:mass_density => 996.5, :molar_volume => 1.81e-5, nothing],
            )],
            warn_duplicates = false,
        )
        v = T.points(db; doi = "10.5555/Fit-states")
        m = ClapeyronModel(PCSAFT, ["water"]; molar_mass = :clapeyron)
        Mw = T.state_molar_mass(m)
        d = T.fit_data(v, m; split = nothing, shuffle = false)
        g = only(d.groups)
        @test length(g) == 3 && d.skipped == 0
        order = sortperm(g.conditions[2])
        @test g.density[order[1]] ≈ 996.5 / Mw
        @test g.density[order[2]] ≈ 1 / 1.81e-5
        @test isnan(g.density[order[3]]) && g.conditions[1][order[3]] ≈ 101325.0
        # the model is evaluated at its pressure at the stated density: the same state
        raw = m.model
        calc = T.group_calculated(g, m, 1:3, Float64)
        for j = 1:2
            i = order[j]
            V = 1 / g.density[i]
            @test calc[i] ≈ Clapeyron.VT_isochoric_heat_capacity(raw, V, g.conditions[2][i]) rtol =
                1e-6
        end
        @test all(isfinite, T.fit_residuals(d, m)[1])
        stats = T.fit_statistics(d, m)
        @test all(r -> r.missing == 0, stats.rows)
        # the rows of a Helmholtz fit are at the stated density, with no root to find
        rows = ext.helmholtz_rows(d, :all, Mw * 1000, 0.01)
        @test count(isfinite, rows.rho) == 2 && all(==(:cv), rows.kind)
        # a model without `state_pressure` leaves those points out
        f = T.FunctionModel((p, T) -> 75.0)
        d2 = T.fit_data(v, f; split = nothing)
        @test length(only(d2.groups)) == 1 && d2.skipped == 2
    end
end
