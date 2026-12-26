@testitem "data_corrections: the components of a binary swapped as the article gives them" begin
    TDB = ThermophysicalDB
    ds = TDB.Dataset()
    ch4 = TDB.add_compound!(
        ds.compounds;
        inchikey = TDB.METHANE_INCHIKEY,
        names = ["methane"],
    )
    co2 = TDB.add_compound!(
        ds.compounds;
        inchikey = TDB.CARBON_DIOXIDE_INCHIKEY,
        names = ["carbon dioxide"],
    )
    n2 = TDB.add_compound!(
        ds.compounds;
        inchikey = "IJGRMHOSHXDMSA-UHFFFAOYSA-N",
        names = ["nitrogen"],
    )
    work = TDB.add_reference!(ds.references; doi = "10.1016/j.fluid.2013.11.009")
    other = TDB.add_reference!(ds.references; doi = "10.1000/other")
    # the binary of the correction, as the file gives it; another binary of the same work; the
    # same binary in another work
    e1 = TDB.add_experiment!(ds.experiments; reference = work, components = [ch4, co2])
    e2 = TDB.add_experiment!(ds.experiments; reference = work, components = [co2, n2])
    e3 = TDB.add_experiment!(ds.experiments; reference = other, components = [ch4, co2])
    @test TDB.correction_texts(ds) == ["", "", ""]
    @test TDB.apply_data_corrections!(ds) == 1
    ex = ds.experiments
    @test (ex.components[1][e1], ex.components[2][e1]) == (co2, ch4)
    @test (ex.components[1][e2], ex.components[2][e2]) == (co2, n2)
    @test (ex.components[1][e3], ex.components[2][e3]) == (ch4, co2)
    texts = TDB.correction_texts(ds)
    @test startswith(texts[e1], "Ahmad")
    @test isempty(texts[e2]) && isempty(texts[e3])
    # applied once: a corrected system is left as it is
    @test TDB.apply_data_corrections!(ds) == 0
    @test (ex.components[1][e1], ex.components[2][e1]) == (co2, ch4)
    c = only(data_corrections())
    @test c.doi == "10.1016/j.fluid.2013.11.009" && c.change === :swap_components
end

@testitem "a bubble or a dew point needs a system without a solid phase" begin
    TDB = ThermophysicalDB
    @test TDB.has_solid_phase("Gas; Crystal")
    @test TDB.has_solid_phase("Crystal 1; Liquid")
    @test TDB.has_solid_phase("Glass; Gas")
    @test !TDB.has_solid_phase("Liquid; Gas")
    @test !TDB.has_solid_phase("Nematic liquid crystal; Liquid")
    @test !TDB.has_solid_phase("")
    @test TDB.is_fluid_saturation("Dew pressure")
    @test TDB.is_fluid_saturation("Bubble temperature")
    @test !TDB.is_fluid_saturation("Mass density")
end

@testitem "fit_data leaves the frost points out of the dew points of a mixture" tags =
    [:clapeyron] setup = [MixtureData] begin
    truth = pr(0.1)
    db = mixture_database(truth)
    m = ClapeyronModel(truth; molar_mass = :clapeyron)
    t = table(points(db); mixture = true, composition = :mole_fraction, units = :si)
    options = (; split = nothing, component_keys = [CO2, CH4])
    found(data) = Set(g.property for g in data.groups)
    @test "Dew pressure" in found(fit_data(t, m; options...))
    t.phases .= "Gas; Crystal"
    frost = found(fit_data(t, m; options...))
    @test !("Dew pressure" in frost) && !("Bubble pressure" in frost)
    @test "Mass density" in frost
end
