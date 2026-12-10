@testitem "the details of a citation are checked against the schema" tags = [:unit, :fast] begin
    using Dates
    T = ThermophysicalDB
    e = T.citation_extras((;
        type = :thesis,
        language = "english",
        date = Date(2027, 3, 1),
        keywords = ["density", "isochore"],
        degree = "PhD",
        institution = "Universidade Federal de Santa Catarina",
    ))
    @test e == [
        "citation:eType" => "thesis",
        "citation:eLanguage" => "English",
        "citation:dateCit" => "2027-03-01",
        "keywords" => "density; isochore",
        "citation:thesis:sDeg" => "PhD",
        "citation:thesis:sDegInst" => "Universidade Federal de Santa Catarina",
    ]
    @test isempty(T.citation_extras((;)))
    @test_throws ArgumentError T.citation_extras((; type = :preprint))
    @test_throws ArgumentError T.citation_extras((; date = "1 March 2027"))
    @test_throws ArgumentError T.citation_extras((; isbn = "978-0", issn = "1234-5678"))
    @test_throws ArgumentError T.citation_extras((; volume = "3"))
end

@testitem "a thesis is added, kept and written back as a ThermoML citation" setup =
    [Fixtures, TwoDatabases, OwnData] tags = [:unit] begin
    T = ThermophysicalDB
    mktempdir() do dir
        db = OwnData.archive_only(joinpath(dir, "thermoml"))
        T.add_database!(db, "my_lab"; dir = joinpath(dir, "databases"))
        ref = T.add_reference!(
            db;
            title = "Isochoric heat capacity of water",
            authors = ["Alves, E."],
            year = 2027,
            citation = (;
                type = :thesis,
                degree = "PhD",
                institution = "UFSC",
                language = "English",
            ),
        )
        exp = T.add_experiment!(
            ref;
            components = ["water"],
            compounds = OwnData.compound_db(),
        )
        T.add_measurement!(
            exp;
            property = "Viscosity",
            unit = "Pa s",
            value = 1e-3,
            temperature = 300.0,
        )
        @test_throws ArgumentError T.add_reference!(
            db;
            title = "x",
            citation = (; isbn = 1, umi = "2"),
        )
        ds = T.member_dataset(db, "my_lab")
        context = T.ThermomlContext(T.DataView(ds))
        c = Dict(T.thermoml_citation(context, Int32(1)).pairs)
        @test c["eType"] == "thesis" && c["eLanguage"] == "English"
        @test Dict(c["thesis"].pairs) == Dict("sDeg" => "PhD", "sDegInst" => "UFSC")
        @test !haskey(c, "book") && !haskey(c, "journal")
        # the same details are read back from the JSON of the archive
        parsed = T.JSON.parse("""{"thesis": {"sDeg": "PhD", "sDegInst": "UFSC"},
                                  "book": {"sEditor": ["A", "B"], "sISBN": "978-3"}}""")
        extras = T.push_citation_kinds!(Pair{String,String}[], parsed)
        @test extras == [
            "citation:book:sEditor" => "A; B",
            "citation:book:sISBN" => "978-3",
            "citation:thesis:sDeg" => "PhD",
            "citation:thesis:sDegInst" => "UFSC",
        ]
    end
end
