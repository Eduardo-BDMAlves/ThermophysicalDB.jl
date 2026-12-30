@testmodule PhaseDetailsFixture begin
    using ..UncertaintyModelFixture: UncertaintyModelFixture
    import ThermophysicalDB
    const U = UncertaintyModelFixture

    # The article of the uncertainty fixture, with the details that ThermoML gives of a phase:
    # a description and a crystal lattice of the phases of the system, of a constraint and of a
    # variable, and the description and the state of a biomaterial of the phase of a property.
    const JSON = let s = U.JSON
        for (old, new) in (
            """"PhaseID": [{"ePhase": "Liquid"}, {"ePhase": "Gas"}]""" => """"PhaseID": [{"ePhase": "Liquid", "sPhaseDescription": "bulk liquid"}, {"ePhase": "Gas"}]""",
            """"VarPhaseID": {"eVarPhase": "Liquid"}""" => """"VarPhaseID": {"eVarPhase": "Liquid", "sPhaseDescription": "in the cell"}""",
            """"ConstraintPhaseID": {"eConstraintPhase": "Liquid"}""" => """"ConstraintPhaseID": {"eConstraintPhase": "Liquid", "eCrystalLatticeType": "Cubic"}""",
        )
            occursin(old, s) || error("the fixture changed: $(first(old, 40))")
            s = replace(s, old => new)
        end
        # the phase of the vapor pressure, the second property of the article
        k = findlast(""""PropPhaseID": {"ePropPhase": "Liquid"}""", s)
        s = string(
            s[1:(first(k)-1)],
            """"PropPhaseID": {"ePropPhase": "Liquid", "sPhaseDescription": "at the saturation line", "eBioState": "Native"}""",
            s[(last(k)+1):end],
        )
        s
    end

    dataset() = U.parse_dataset(Vector{UInt8}(JSON))

    # The details of the conditions, as (role, label, detail, bio) without the order of the table.
    function details(ds)
        cd = ds.conditions
        text(id) = ThermophysicalDB.pool_string(ds.condition_labels, id)
        return sort!([
            (cd.role[i], text(cd.label[i]), text(cd.detail[i]), text(cd.bio[i])) for
            i in eachindex(cd.row) if cd.detail[i] != ThermophysicalDB.NO_ID
        ])
    end
end

@testitem "the details of a phase are read, kept and written back" setup =
    [UncertaintyModelFixture, PhaseDetailsFixture] tags = [:unit] begin
    T = ThermophysicalDB
    F = PhaseDetailsFixture
    ds = F.dataset()
    T.validate(ds)
    @test F.details(ds) == [
        (0x02, "Mass density, kg/m3", "in the cell", ""),
        (0x03, "Liquid", "bulk liquid", ""),
    ]
    extras(key) = [
        T.pool_string(ds.extra_texts, ds.extras.text[i]) for
        i in eachindex(ds.extras.row) if
        T.pool_string(ds.extra_keys, ds.extras.key[i]) == key
    ]
    @test extras("phase_detail") == ["at the saturation line"]
    @test extras("phase_bio") == ["Native"]
    # the lattice of the isochore of the first experiment: a state now, not a condition
    @test isempty(extras("variable_phase_detail:temperature"))
    bytes, _ = UncertaintyModelFixture.export_json(ds)
    text = String(copy(bytes))
    @test occursin("\"sPhaseDescription\": \"bulk liquid\"", text)
    @test occursin("\"sPhaseDescription\": \"in the cell\"", text)
    @test occursin("\"eBioState\": \"Native\"", text)
    back = UncertaintyModelFixture.parse_dataset(bytes)
    @test F.details(back) == F.details(ds)
    # a copy, a subset and an append keep them
    @test F.details(T.copy_dataset(ds)) == F.details(ds)
    keep = T.keep_points(ds, trues(length(ds.measurements)), true)
    @test F.details(T.subset_dataset(ds, keep)) == F.details(ds)
    both = T.copy_dataset(ds)
    T.append_subset!(both, ds)
    T.validate(both)
    @test F.details(both) == sort!(vcat(F.details(ds), F.details(ds)))
end

@testitem "the components whose crystals are in equilibrium with a solution" setup =
    [UncertaintyModelFixture, PhaseDetailsFixture] tags = [:unit] begin
    T = ThermophysicalDB
    ds = PhaseDetailsFixture.dataset()
    first_, other = extrema(ds.measurements.experiment)
    component = ds.experiments.components[1][first_]
    crystals() = parent(table(points(ds); mixture = true)).crystals
    @test all(isempty, crystals())
    # as the parser keeps the phases of an experiment, with the compound of the crystal
    T.add_phase_condition!(ds, first_, "Crystal of intercomponent compound 1", component)
    T.add_phase_condition!(ds, first_, "Crystal", T.NO_ID)
    @test all(isempty, crystals())
    T.add_phase_condition!(ds, first_, "Crystal 1", component)
    t = parent(table(points(ds); mixture = true))
    key = T.compound_identity(ds.compounds, component)
    @test first_ != other
    @test all(t.crystals[t.experiment .== first_] .== key)
    @test all(isempty, t.crystals[t.experiment .!= first_])
end
