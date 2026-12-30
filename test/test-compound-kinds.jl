@testmodule CompoundKindsFixture begin
    import ThermophysicalDB
    # An article with the identifiers of ThermoML and every kind of compound: a polymer, an ion,
    # a biomaterial and a mixture of fixed composition of two of them, with the speciation state
    # and an identifier of an organization.
    const JSON = """
    {
      "Citation": {"sAuthor": ["Doe, J."], "sTitle": "Fictitious compounds",
        "sDOI": "10.5555/tdbfixture-kinds", "sPubName": "Fictitious Journal", "yrPubYr": "2015"},
      "Compound": [
        {"RegNum": {"nCASRNum": 64175, "nOrgNum": 1}, "nPubChemID": 702,
         "sStandardInChI": "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3",
         "sStandardInChIKey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
         "sOrgID": [{"sOrgIdentifier": "C2H6O-1", "sOrganization": "TRC"}],
         "sCASName": "Ethanol", "sIUPACName": "ethanol", "sCommonName": ["ethanol"],
         "sFormulaMolec": "C2H6O", "sSmiles": ["CCO"]},
        {"RegNum": {"nOrgNum": 2}, "sCommonName": ["polystyrene"], "sFormulaMolec": "(C8H8)n",
         "polymer": {"nNumberAvgMolMass": 95000, "nMassAvgMolMass": 100000,
                     "nMolarMassDispersity": 1.05}},
        {"RegNum": {"nOrgNum": 3}, "sCommonName": ["sodium cation"], "sFormulaMolec": "Na+",
         "ion": {"nCharge": 1}, "eSpeciationState": "Fully dissociated"},
        {"RegNum": {"nOrgNum": 4}, "sCommonName": ["lysozyme"],
         "biomaterial": {"sECNumber": "3.2.1.17", "sPDBIdentifier": "1LYZ"}},
        {"RegNum": {"nOrgNum": 5}, "sCommonName": ["ethanol + polystyrene"],
         "MulticomponentSubstance": {"Component": [
           {"RegNum": {"nOrgNum": 1}, "nAmount": 0.9},
           {"RegNum": {"nOrgNum": 2}, "nAmount": 0.1}]}}
      ],
      "PureOrMixtureData": [
        {
          "nPureOrMixtureDataNumber": 1,
          "Component": [{"RegNum": {"nOrgNum": 5}}],
          "PhaseID": [{"ePhase": "Liquid"}],
          "Property": [{
            "nPropNumber": 1,
            "Property-MethodID": {"PropertyGroup": {"VolumetricProp": {
              "ePropName": "Mass density, kg/m3", "sMethodName": "pycnometer"}}},
            "PropPhaseID": {"ePropPhase": "Liquid"},
            "ePresentation": "Direct value, X"
          }],
          "Variable": [{
            "nVarNumber": 1,
            "VariableID": {"VariableType": {"eTemperature": "Temperature, K"}}
          }],
          "NumValues": [
            {"VariableValue": [{"nVarNumber": 1, "nVarValue": 298.15, "nVarDigits": 5}],
             "PropertyValue": [{"nPropNumber": 1, "nPropValue": 800.0, "nPropDigits": 3}]}
          ]
        }
      ]
    }
    """

    function parse_dataset(bytes)
        T = ThermophysicalDB
        ds = T.Dataset()
        source = T.intern!(ds.sources, "thermoml")
        article = T.parse_article("10.5555/tdbfixture-kinds.json", bytes)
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

    # The rows of the kinds, without the order of the table.
    function kind_rows(ds)
        t = ThermophysicalDB.compound_kind_table(ds)
        return sort!(
            [
                (t.compound[i], t.field[i], t.value[i], t.text[i], t.component[i]) for
                i in eachindex(t.compound)
            ];
            by = string,
        )
    end
end

@testitem "the CAS number is read, checked and written" tags = [:unit, :fast] begin
    T = ThermophysicalDB
    @test T.cas_number("64-17-5") == 64175 && T.cas_number("7732185") == 7732185
    @test T.cas_number("64-17-4") == 0 && T.cas_number("ethanol") == 0
    @test T.cas_text(7732185) == "7732-18-5" && T.cas_text(0) == ""
end

@testitem "the identifiers and the kinds of the compounds are read and written back" setup =
    [CompoundKindsFixture] tags = [:unit] begin
    T = ThermophysicalDB
    F = CompoundKindsFixture
    ds = F.parse_dataset(Vector{UInt8}(F.JSON))
    T.validate(ds)
    c = ds.compounds
    e = findfirst(==("LFQSCWFLJHTTHZ-UHFFFAOYSA-N"), c.inchikey)
    @test (c.cas[e], c.pubchem[e], c.smiles[e], c.iupac[e], c.cas_name[e]) ==
          (64175, 702, "CCO", "ethanol", "Ethanol")
    rows = F.kind_rows(ds)
    @test length(rows) == 10
    @test ("sodium cation", "charge", 1.0, "", "") in rows
    @test ("sodium cation", "speciation_state", NaN, "Fully dissociated", "") in rows ||
          any(r -> r[2] == "speciation_state" && r[4] == "Fully dissociated", rows)
    @test count(r -> r[2] == "amount", rows) == 2
    @test any(r -> r[2] == "org_id" && r[4] == "TRC: C2H6O-1", rows)
    # the export writes them in the order of the schema, and they are read the same
    bytes = F.export_json(ds)
    text = String(copy(bytes))
    @test occursin("\"nCASRNum\": 64175", text) && occursin("\"sSmiles\"", text)
    @test occursin("\"MulticomponentSubstance\"", text) && occursin("\"polymer\"", text)
    # the export writes the compounds of the points and the parts of their mixtures
    back = F.parse_dataset(bytes)
    written = ("ethanol", "polystyrene", "ethanol + polystyrene")
    @test isequal(F.kind_rows(back), filter(r -> r[1] in written, rows))
    # a copy, a subset and an append keep them once
    @test isequal(F.kind_rows(T.copy_dataset(ds)), rows)
    both = T.copy_dataset(ds)
    T.append_subset!(both, ds)
    T.validate(both)
    @test isequal(F.kind_rows(both), rows)
    # the cache and a database of schema version 8 read them
    store = Dict{String,Any}()
    T.write_dataset((k, v) -> (store[k] = v), ds)
    @test isequal(F.kind_rows(T.restore_dataset(k -> store[k])), rows)
    old = Dict{String,Any}(k => v for (k, v) in store if !startswith(k, "compound_kinds/"))
    old["schema_version"] = 8
    for k in ("cas", "pubchem", "smiles", "iupac", "cas_name")
        delete!(old, "compounds/$k")
    end
    for k in ("detail", "bio")
        delete!(old, "conditions/$k")
    end
    migrated = T.restore_dataset(k -> old[k])
    @test isempty(migrated.compound_kinds) && all(iszero, migrated.compounds.cas)
end

@testitem "the molar mass of an experiment goes before that of the compound database" setup =
    [CompoundKindsFixture] tags = [:unit, :fast] begin
    T = ThermophysicalDB
    F = CompoundKindsFixture
    ds = F.parse_dataset(Vector{UInt8}(F.JSON))
    ids = Int32[
        findfirst(n -> name in n, ds.compounds.names) for name in ("polystyrene", "ethanol")
    ]
    compounds = T.CompoundDB()
    T.insert_record!(compounds; names = ["polystyrene"], molar_mass = 104.15)
    T.insert_record!(compounds; names = ["ethanol"], molar_mass = 46.069)
    resolve(ds, given = nothing) = T.resolve_molar_masses(ds, ids, given, compounds, false)
    masses, reasons = resolve(ds)
    @test masses[ids[1]] == 95000.0 && masses[ids[2]] == 46.069 && isempty(reasons)
    # what the user gives goes before both
    @test first(resolve(ds, Dict("polystyrene" => 90000.0)))[ids[1]] == 90000.0
    # samples of different molar masses have none in common
    t = ds.compound_kinds
    row = findfirst(==(95000.0), t.value)
    foreach(c -> push!(c, c[row]), (getfield(t, f) for f in fieldnames(typeof(t))))
    t.value[end] = 50000.0
    masses, reasons = resolve(ds)
    @test !haskey(masses, ids[1]) && reasons[ids[1]] === :ambiguous_molar_mass
end
