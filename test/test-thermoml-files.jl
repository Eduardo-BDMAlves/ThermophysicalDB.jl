@testmodule ThermoMLFiles begin
    using ThermophysicalDB: ThermophysicalDB
    const T = ThermophysicalDB

    const ROOT = pkgdir(ThermophysicalDB)
    # synthetic documents that together hold every element of ThermoML.xsd (written by
    # test/tools/thermoml_fixtures.jl)
    const SYNTHETIC = joinpath(ROOT, "test", "data", "thermoml")
    # the schema, when the developer has it (it is not distributed; see NOTICE.md)
    const XSD = joinpath(ROOT, "dev", "ThermoML.xsd")
    # documents written by hand for one case each (valid against the schema)
    const CASES = joinpath(ROOT, "test", "data", "thermoml-cases")

    # What the package reads and does not keep yet, by the gap of the plan that will keep it.
    # A loss outside this list is a regression; a gap that loses nothing any more must leave
    # the list.
    const NOT_KEPT_YET = [
        "G2 reactions (out of scope)" => [r"^DataReport/ReactionData"],
        "G6 auxiliary substances" =>
            [r"^DataReport/PureOrMixtureData/AuxiliarySubstance"],
        "G10 solvents of constraints and variables" =>
            [r"^DataReport/PureOrMixtureData/(Constraint|Variable)/Solvent"],
        "the blocks an equation takes its quantities from" =>
            [r"^DataReport/PureOrMixtureData/Equation/Eq\w+/nPureOrMixtureDataNumber"],
        "the attributes of a multicomponent substance" =>
            [r"^DataReport/Compound/MulticomponentSubstance/@"],
        "the samples of the parts of a substance" =>
            [r"^DataReport/Compound/Sample/ComponentSample"],
        "the organization that numbered the compounds" =>
            [r"^DataReport/Compound/RegNum/sOrganization"],
    ]

    gap_of(path) = findfirst(((_, rs),) -> any(r -> occursin(r, path), rs), NOT_KEPT_YET)

    "The (content, name) edges of the XSD table that occur in `tree`, added to `seen`."
    function edges!(seen::Set{Int}, tree::AbstractDict, content::Integer)
        for (key, value) in tree
            e = T.xsd_edge(content, key)
            e == 0 && continue
            push!(seen, e)
            for x in (value isa AbstractVector ? value : (value,))
                x isa AbstractDict && edges!(seen, x, T.XSD_EDGE_CHILD[e])
            end
        end
        return seen
    end
end

@testitem "the synthetic documents hold every element of the schema" setup = [ThermoMLFiles] tags =
    [:unit] begin
    T = ThermophysicalDB
    files = T.thermoml_files(ThermoMLFiles.SYNTHETIC)
    @test length(files) > 1 && all(endswith(".xml"), files)
    seen = Set{Int}()
    for f in files
        tree, issues = T.thermoml_xml_tree(read(f, String))
        @test isempty(issues)
        ThermoMLFiles.edges!(seen, tree, T.XSD_ROOT)
    end
    missing_edges = [
        T.XSD_CONTENT_LABELS[T.XSD_EDGE_CONTENT[e]] * "/" * T.XSD_NAMES[T.XSD_EDGE_NAME[e]] for e in eachindex(T.XSD_EDGE_NAME) if e ∉ seen
    ]
    @test isempty(missing_edges)
end

@testitem "what the package reads from every element and does not keep is known" setup =
    [ThermoMLFiles] tags = [:unit] begin
    T = ThermophysicalDB
    checks = check_thermoml(ThermoMLFiles.SYNTHETIC)
    @test all(c -> isempty(c.error) && c.points > 0 && isempty(c.issues), checks)
    lost = unique(first(p) for c in checks for p in c.not_kept)
    unexpected = filter(p -> ThermoMLFiles.gap_of(p) === nothing, lost)
    @test isempty(unexpected)
    # each gap of the list still loses something: a gap that is closed leaves the list
    closed = [
        name for (k, (name, _)) in enumerate(ThermoMLFiles.NOT_KEPT_YET) if
        !any(p -> ThermoMLFiles.gap_of(p) == k, lost)
    ]
    @test isempty(closed)
end

@testitem "XML and JSON of one article are read alike, and the XML the package writes is read back" setup =
    [Fixtures, ThermoMLFixture, SampleData] tags = [:unit] begin
    T = ThermophysicalDB
    ds = SampleData.build()
    mktempdir() do dir
        json = joinpath(dir, "10.5555_tdbfixture-001.json")
        write(json, ThermoMLFixture.JSON)
        from_json = read_thermoml(json; warn = false)
        @test length(from_json) == length(ds)
        @test from_json.references.doi == ["10.5555/tdbfixture-001"]

        out = joinpath(dir, "xml")
        T.write_points_thermoml_xml(out, T.DataView(ds); origin = nothing)
        files = T.thermoml_files(out)
        @test length(files) == 1
        from_xml = read_thermoml(out)
        @test length(from_xml) == length(ds)
        @test sort(from_xml.measurements.value) == sort(ds.measurements.value)
        @test sort(filter(!isnan, from_xml.measurements.temperature)) ==
              sort(filter(!isnan, ds.measurements.temperature))
        check = only(check_thermoml(out))
        @test isempty(check.issues) && isempty(check.error)
        @test check.doi == "10.5555/tdbfixture-001"
    end
end

@testitem "read_thermoml reports what breaks the schema and skips what cannot be read" tags =
    [:unit, :fast] begin
    T = ThermophysicalDB
    mktempdir() do dir
        write(
            joinpath(dir, "a.xml"),
            """
            <?xml version="1.0"?>
            <DataReport xmlns="http://www.iupac.org/namespaces/ThermoML">
              <Citation><sDOI>10.5555/x</sDOI><yrPubYr>not a year</yrPubYr>
                <eType>Not a type</eType><sNotAnElement>x</sNotAnElement></Citation>
            </DataReport>
            """,
        )
        write(joinpath(dir, "b.xml"), "<DataReport><unclosed></DataReport>")
        write(joinpath(dir, "c.txt"), "not ThermoML")
        @test T.thermoml_files(dir) == [joinpath(dir, "a.xml"), joinpath(dir, "b.xml")]
        ds =
            @test_logs (:warn, r"could not be read") (:warn, r"break the ThermoML schema") match_mode =
                :any read_thermoml(dir)
        @test length(ds.references) == 1
        checks = check_thermoml(dir)
        a, b = checks
        # a citation needs more than a DOI: the required elements are missing too
        @test sort(unique([i.kind for i in a.issues])) == [:missing, :not_a_number, :not_in_enumeration, :unknown_element]
        @test !isempty(b.error) && b.points == 0
    end
end

@testitem "add_thermoml! adds the articles of files to a database of your own" setup =
    [Fixtures, ThermoMLFixture, TwoDatabases, OwnData] tags = [:unit] begin
    T = ThermophysicalDB
    mktempdir() do dir
        db = OwnData.archive_only(joinpath(dir, "thermoml"))
        T.add_database!(db, "lab"; dir = joinpath(dir, "databases"))
        file = joinpath(dir, "article.json")
        write(file, ThermoMLFixture.JSON)
        plan = add_thermoml!(db, file; database = "lab", confirm = false, warn = false)
        @test !plan.added && plan.to == "lab" && plan.references == 1 && plan.points > 0
        @test length(T.member_dataset(db.members[end]).measurements) == 0
        done = add_thermoml!(db, file; database = "lab", warn = false)
        @test done.added && done.points == plan.points
        lab = T.member_dataset(only(m for m in T.members(db) if m.name == "lab"))
        @test length(lab.measurements) == plan.points
        @test lab.references.doi == ["10.5555/tdbfixture-001"]
        # the same article again: refused, skipped or merged
        @test_throws ArgumentError add_thermoml!(db, file; database = "lab", warn = false)
        skipped =
            add_thermoml!(db, file; database = "lab", on_conflict = :skip, warn = false)
        @test !skipped.added && skipped.conflicts == 1
        @test_throws ArgumentError add_thermoml!(db, file; on_conflict = :replace)
    end
end

@testitem "the XSD table and the synthetic documents match ThermoML.xsd" setup =
    [ThermoMLFiles] tags = [:unit] begin
    # Only where the developer has the schema (dev/ is not in the repository).
    if isfile(ThermoMLFiles.XSD)
        include(joinpath(ThermoMLFiles.ROOT, "test", "tools", "thermoml_fixtures.jl"))
        table = joinpath(ThermoMLFiles.ROOT, "src", "parse", "xsd_table.jl")
        # compared as code: the formatter of the repository lays the committed file out again
        code(text) = strip_lines(Meta.parseall(text))
        strip_lines(e) =
            e isa Expr ?
            Expr(e.head, (strip_lines(a) for a in e.args if !(a isa LineNumberNode))...) : e
        @test code(ThermoMLFixtures.XSDTable.source(ThermoMLFiles.XSD)) ==
              code(read(table, String))
        mktempdir() do dir
            paths = ThermoMLFixtures.write_fixtures(ThermoMLFiles.XSD, dir)
            committed = ThermophysicalDB.thermoml_files(ThermoMLFiles.SYNTHETIC)
            @test basename.(paths) == basename.(committed)
            @test all(
                read(a, String) == read(b, String) for (a, b) in zip(paths, committed)
            )
        end
        xmllint = Sys.which("xmllint")
        if xmllint !== nothing
            checks = check_thermoml(ThermoMLFiles.SYNTHETIC; schema = ThermoMLFiles.XSD)
            @test all(c -> c.valid === true, checks)
        end
    else
        @test_skip isfile(ThermoMLFiles.XSD)
    end
end

@testitem "a database of schema version 10 gains the version of its files and the digits of each purity amount" setup =
    [Fixtures, ThermoMLFixture, SampleData] tags = [:unit, :fast] begin
    T = ThermophysicalDB
    ds = SampleData.build()
    current = Dict{String,Any}()
    T.write_dataset((k, v) -> current[k] = v, ds)
    # the same data as version 10 wrote them
    old = copy(current)
    old["schema_version"] = 10
    delete!(old, "references/version_major")
    delete!(old, "references/version_minor")
    stated = [T.stated_digits(ds.purity_steps, i) for i = 1:length(ds.purity_steps)]
    for k = 1:8
        delete!(old, "purity_steps/digits/$k")
    end
    old["purity_steps/digits"] = stated
    back = T.restore_dataset(k -> old[k])
    @test all(==(0), back.references.version_major)
    @test [T.stated_digits(back.purity_steps, i) for i = 1:length(back.purity_steps)] == stated
    @test length(back) == length(ds)
end

@testitem "evaluated and predicted values and values given as limits are read, selected and written back" setup =
    [ThermoMLFiles, Fixtures, ThermoMLFixture, TwoDatabases, OwnData] tags = [:unit] begin
    T = ThermophysicalDB
    file = joinpath(ThermoMLFiles.CASES, "evaluated-predicted-limits.xml")
    ds = read_thermoml(file; warn = false)
    # an evaluated vapor pressure and a predicted density (one value of each is a limit), and a
    # measured density
    @test length(T.DataView(ds)) == 5
    @test length(points(ds)) == 3                       # the limits are not values
    @test length(points(ds; limits = true)) == 5
    @test length(points(ds; limits = :only)) == 2
    @test length(points(ds; method_kind = :experimental)) == 1
    @test length(points(ds; method_kind = [:evaluated, :predicted], limits = true)) == 4
    @test_throws ArgumentError points(ds; method_kind = :measured)
    @test_throws ArgumentError points(ds; limits = :yes)
    t = table(points(ds; limits = true); sortby = [:method_kind, :temperature])
    @test t.method_kind ==
          ["evaluated", "evaluated", "experimental", "predicted", "predicted"]
    @test t.limit == ["", "lower", "", "upper", ""]
    @test t.method == ["IAPWS-95", "IAPWS-95", "Pycnometric method", "GC-1", "GC-1"]
    @test t.value == [3.5368, 6.2, 996.5, 1000.0, 993.0]
    # a table without such points has neither column
    @test !haskey(table(points(ds; method_kind = :experimental)), :method_kind)
    @test !haskey(table(points(ds)), :limit)
    # what a fit takes: experimental values that are not limits
    @test length(T.experimental_values(T.DataView(ds), :experimental)) == 1
    @test length(T.experimental_values(t, :experimental)) == 1
    @test length(T.experimental_values(t, nothing)) == 3
    # written back whole: nothing of the document is lost
    check = only(check_thermoml(file))
    @test isempty(check.issues) && isempty(check.not_kept)
    xmllint = Sys.which("xmllint")
    if isfile(ThermoMLFiles.XSD) && xmllint !== nothing
        mktempdir() do dir
            export_points(joinpath(dir, "out"), T.DataView(ds); formats = (:thermoml_xml,))
            written = only(filter(isdir, readdir(dir; join = true)))
            @test only(check_thermoml(written; schema = ThermoMLFiles.XSD)).valid === true
        end
    end
    # a selection of two databases, one of which has no such points, has the columns too
    mktempdir() do dir
        db = OwnData.archive_only(joinpath(dir, "thermoml"))
        T.add_database!(db, "lab"; dir = joinpath(dir, "databases"))
        add_thermoml!(db, file; database = "lab", warn = false)
        v = points(db; component = "water", limits = true)
        @test count(!isempty, v.parts) == 2
        t = table(v)
        lab = t.database .== "lab"
        @test sort(t.limit[lab]) == ["", "", "", "lower", "upper"]
        @test all(==("experimental"), t.method_kind[.!lab]) && all(isempty, t.limit[.!lab])
    end
end
