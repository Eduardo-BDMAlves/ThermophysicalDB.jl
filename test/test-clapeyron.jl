@testitem "ClapeyronModel: phases, primitives and the registry" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    ext = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    # The phase comes from the data; no phase takes the stable root.
    @test ext.clapeyron_phase("Liquid") === :liquid
    @test ext.clapeyron_phase("Liquid (saturated)") === :liquid
    @test ext.clapeyron_phase("Gas") === :vapour
    @test ext.clapeyron_phase("Vapor (saturated)") === :vapour
    @test ext.clapeyron_phase("Fluid (supercritical or subcritical phases)") === :stable
    @test ext.clapeyron_phase("Liquid + Vapor (saturated)") === :stable
    @test ext.clapeyron_phase("") === :stable
    @test ext.clapeyron_phase("Crystal 1") === nothing
    @test ext.clapeyron_phase("Liquid crystal of unknown type") === nothing

    m = ClapeyronModel(PCSAFT, ["ethanol"])
    raw = PCSAFT(["ethanol"])
    p, T = 101325.0, 300.0
    @test sprint(show, m) == "ClapeyronModel(PCSAFT, [\"ethanol\"])"
    @test evaluate(m, "Mass density", p, T; phase = "Liquid") ==
          mass_density(raw, p, T; phase = :liquid)
    @test evaluate(m, "Mass density", p, T; phase = "Gas") ==
          mass_density(raw, p, T; phase = :vapour)
    @test evaluate(m, "Mass density", p, T) == mass_density(raw, p, T; phase = :stable)
    @test evaluate(m, "Mass density", p, T; phase = "Crystal") |> isnan
    @test evaluate(m, "Speed of sound", p, T; phase = "Liquid") ==
          speed_of_sound(raw, p, T; phase = :liquid)
    @test evaluate(m, "Molar heat capacity at constant pressure", p, T; phase = "Liquid") ==
          isobaric_heat_capacity(raw, p, T; phase = :liquid)
    # Saturation line: one argument, no phase.
    @test model_args(m, "Vapor or sublimation pressure") == (:temperature,)
    @test model_args(m, "Boiling temperature at pressure P") == (:pressure,)
    @test model_args(m, "Mass density") == (:pressure, :temperature)
    @test evaluate(m, "Vapor or sublimation pressure", 350.0) ==
          first(saturation_pressure(raw, 350.0))
    @test evaluate(m, "Vapor or sublimation pressure", 700.0) |> isnan    # above the critical point
    @test evaluate(m, "Molar enthalpy of vaporization or sublimation", 350.0) ==
          enthalpy_vap(raw, 350.0)
    # Batch evaluation equals the point by point one.
    Ts = [290.0, 300.0, 310.0, 320.0]
    ps = fill(p, 4)
    out = zeros(4)
    evaluate!(out, m, "Mass density", (ps, Ts); phase = "Liquid")
    @test out == [evaluate(m, "Mass density", p, T; phase = "Liquid") for T in Ts]
    evaluate!(out, m, "Mass density", (ps, Ts); phase = "Crystal")
    @test all(isnan, out)
    @test_throws DimensionMismatch evaluate!(out, m, "Mass density", (ps, Ts[1:2]))
    # A property that the registry does not have, and a registered one.
    @test_throws ArgumentError evaluate(m, "Viscosity", p, T)
    @test "Mass density" in registered_properties(:clapeyron)
    register_property!(
        :clapeyron,
        "Mass density (test)",
        (model, p, T; phase) -> 2 * mass_density(model, p, T; phase),
    )
    @test evaluate(m, "Mass density (test)", p, T; phase = "Liquid") ≈
          2 * mass_density(raw, p, T; phase = :liquid)
    # A built model, and mixtures that are not supported yet.
    @test evaluate(ClapeyronModel(raw), "Mass density", p, T; phase = "Liquid") ==
          evaluate(m, "Mass density", p, T; phase = "Liquid")
    @test_throws ArgumentError ClapeyronModel(PCSAFT, ["ethanol", "water"])
end

@testitem "ClapeyronModel in the data of a fit and in the loss" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    hexane = "VLKZTOKYHMAPTN-UHFFFAOYSA-N"
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    raw = PCSAFT(["hexane"])
    for i = 1:2
        r = add_reference!(
            db;
            database = "lit",
            doi = "10.1/c$i",
            authors = ["A$i, A."],
            year = 2000 + i,
            title = "c$i",
        )
        e = add_experiment!(r; components = [hexane])
        for T = 280.0:10.0:320.0
            add_measurement!(
                e;
                property = "Mass density",
                unit = "kg/m3",
                value = mass_density(raw, 101325.0, T; phase = :liquid) * (1 + 0.001 * i),
                temperature = T,
                pressure = 101.325,
                phase = "Liquid",
            )
            add_measurement!(
                e;
                property = "Vapor or sublimation pressure",
                unit = "kPa",
                value = first(saturation_pressure(raw, T)) / 1000 * (1 - 0.002 * i),
                temperature = T,
                phase = "Liquid (saturated)",
            )
        end
    end
    m = ClapeyronModel(PCSAFT, ["hexane"])
    data = fit_data(points(db), m; split = nothing)
    @test length(data.groups) >= 2
    dens = fit_residuals(data, m)
    # Deviations are the offsets that were put in the points (0.1 % and 0.2 % in density), in percent.
    @test all(isfinite, reduce(vcat, dens))
    @test maximum(abs, reduce(vcat, dens)) < 0.5
    @test isfinite(fit_loss(data, m))
    # The figures and the table take the same model (values come back in the unit of the data).
    d = plotdata(db; component = hexane, property = "Mass density", phase = "Liquid")
    @test all(isfinite, ThermophysicalDB.model_values(d, m))
end

@testitem "ClapeyronModel: derived properties and properties without conditions" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    m = ClapeyronModel(PCSAFT, ["ethanol"])
    raw = PCSAFT(["ethanol"])
    p, T = 101325.0, 300.0
    Mw = Clapeyron.molecular_weight(raw)
    liquid(name) = evaluate(m, name, p, T; phase = "Liquid")
    @test liquid("Specific volume") ≈ 1 / mass_density(raw, p, T; phase = :liquid)
    @test liquid("Specific heat capacity at constant pressure") ≈
          isobaric_heat_capacity(raw, p, T; phase = :liquid) / Mw
    @test liquid("Specific heat capacity at constant volume") ≈
          isochoric_heat_capacity(raw, p, T; phase = :liquid) / Mw
    # The volumetric heat capacity is the density times the specific heat capacity.
    @test liquid("Heat capacity at constant pressure per volume") ≈
          liquid("Mass density") * liquid("Specific heat capacity at constant pressure")
    @test liquid("Heat capacity ratio cp/cv") ≈
          liquid("Molar heat capacity at constant pressure") /
          liquid("Molar heat capacity at constant volume")
    @test liquid("Adiabatic compressibility") ≈
          1 / (liquid("Mass density") * liquid("Speed of sound")^2)
    # Thermodynamics: the adiabatic compressibility is smaller than the isothermal one.
    @test liquid("Adiabatic compressibility") < liquid("Isothermal compressibility")
    @test liquid("Thermal pressure coefficient") ≈
          liquid("Isobaric coefficient of expansion") / liquid("Isothermal compressibility")
    # No conditions: the critical point and the normal boiling temperature.
    Tc, pc, Vc = crit_pure(raw)
    @test evaluate(m, "Critical temperature") == Tc
    @test evaluate(m, "Critical pressure") == pc
    @test evaluate(m, "Critical density") ≈ Mw / Vc
    @test evaluate(m, "Critical specific volume") ≈ Vc / Mw
    @test evaluate(m, "Critical compressibility factor") ≈ pc * Vc / (8.31446261815324 * Tc)
    @test evaluate(m, "Normal boiling temperature") ≈
          first(saturation_temperature(raw, 101325.0))
    @test model_args(m, "Critical temperature") == ()
    out = zeros(3)
    evaluate!(out, m, "Critical temperature", ())
    @test out == fill(Tc, 3)
    # On the saturation line.
    @test evaluate(m, "Molar entropy of vaporization or sublimation", 350.0) ≈
          enthalpy_vap(raw, 350.0) / 350.0
    # A derived property needs conditions that it has, and registered dependencies.
    @test_throws ArgumentError register_derived!(
        :clapeyron,
        "bad",
        ("Vapor or sublimation pressure",),
        identity;
        args = (:pressure,),
    )
    @test_throws ArgumentError register_derived!(:clapeyron, "bad", ("Nothing",), identity)
end

@testitem "ClapeyronModel: a property without conditions in the data of a fit" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    hexane = "VLKZTOKYHMAPTN-UHFFFAOYSA-N"
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/c",
        authors = ["A, A."],
        year = 2001,
        title = "c",
    )
    e = add_experiment!(r; components = [hexane])
    add_measurement!(e; property = "Critical temperature", unit = "K", value = 507.6)
    add_measurement!(e; property = "Critical temperature", unit = "K", value = 507.4)
    m = ClapeyronModel(PCSAFT, ["hexane"])
    data = fit_data(points(db), m; split = nothing)
    @test length(data.groups) == 1 && data.groups[1].conditions == ()
    Tc = first(crit_pure(PCSAFT(["hexane"])))
    @test fit_residuals(data, m)[1] ≈ 100 .* (([507.6, 507.4] .- Tc) ./ [507.6, 507.4]) rtol =
        1e-3
end

@testitem "fit_data keeps the properties that the Clapeyron model gives" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    hexane = "VLKZTOKYHMAPTN-UHFFFAOYSA-N"
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/s",
        authors = ["A, A."],
        year = 2001,
        title = "s",
    )
    e = add_experiment!(r; components = [hexane])
    add_measurement!(
        e;
        property = "Mass density",
        unit = "kg/m3",
        value = 650.0,
        temperature = 300.0,
        pressure = 101.325,
        phase = "Liquid",
    )
    add_measurement!(
        e;
        property = "Viscosity",
        unit = "Pa s",
        value = 3.0e-4,
        temperature = 300.0,
        pressure = 101.325,
        phase = "Liquid",
    )
    m = ClapeyronModel(PCSAFT, ["hexane"])
    @test supports_property(m, "Mass density") && !supports_property(m, "Viscosity")
    @test supports_property(FunctionModel(identity), "anything")
    data = fit_data(points(db), m; split = nothing)
    @test [g.property for g in data.groups] == ["Mass density"]
    @test_throws ArgumentError fit_data(
        points(db),
        m;
        property = "Viscosity",
        split = nothing,
    )
end
