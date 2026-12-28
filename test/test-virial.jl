@testsnippet GasData begin
    using Clapeyron
    const T = ThermophysicalDB
    const B = "2nd virial coefficient"
    # a database with values calculated by `equation` for the gas of one or two components
    function calculated_data(equation, names, keys, properties; temperatures, phase = "Gas")
        m = ClapeyronModel(equation; molar_mass = :clapeyron)
        db = T.Database(T.Member[])
        add_database!(db, "lit"; kind = :literature, dir = mktempdir())
        r = add_reference!(
            db;
            database = "lit",
            doi = "10.1/v",
            authors = ["V, V."],
            year = 2001,
            title = "v",
        )
        # with their names, which a compound list that is not loaded cannot give
        components = [(; inchikey, name) for (inchikey, name) in zip(keys, names)]
        e = add_experiment!(r; components)
        for (property, unit, pressures) in properties, t in temperatures, p in pressures
            x = length(names) == 1 ? () : (0.4, 0.6)
            args = p === nothing ? (t, x...) : (p, t, x...)
            state = p === nothing ? (;) : (; pressure = p / 1000)
            composition = isempty(x) ? (;) : (; composition = (keys[1] => 0.4,))
            add_measurement!(
                e;
                property,
                unit,
                value = evaluate(m, property, args...; phase),
                temperature = t,
                phase,
                state...,
                composition...,
            )
        end
        return db
    end
    const PROPANE = "ATUOYWHBWRKTHZ-UHFFFAOYSA-N"
end

@testitem "The virial equations and that of another equation" tags = [:clapeyron] setup =
    [GasData] begin
    X = Base.get_extension(T, :ThermophysicalDBClapeyronExt)
    model(m) = ClapeyronModel(m; molar_mass = :clapeyron)
    z = [0.3, 0.7]
    for equation in (AbbottVirial, TsonopoulosVirial)
        pure, mixture =
            model(equation(["propane"])), model(equation(["propane", "methane"]))
        @test evaluate(pure, B, 300.0) == second_virial_coefficient(pure.model, 300.0)
        @test evaluate(mixture, B, 300.0, z...) ≈
              second_virial_coefficient(mixture.model, 300.0, z)
        # the copy that carries the derivatives has the same values
        twin = X.twin_map(identity, identity, mixture.model)
        @test X.is_twin(twin)
        @test second_virial_coefficient(twin, 300.0, z) ≈
              second_virial_coefficient(mixture.model, 300.0, z) rtol = 1.0e-12
        @test evaluate(pure, "Mass density", 1.0e5, 300.0; phase = "Gas") ≈
              mass_density(pure.model, 1.0e5, 300.0)
        # there is no liquid, no saturation and no critical point
        @test isnan(evaluate(pure, "Mass density", 1.0e5, 300.0; phase = "Liquid"))
        @test !supports_property(pure, "Vapor or sublimation pressure")
        @test !supports_property(pure, "Critical temperature")
        @test !supports_property(mixture, "Mole fraction")
        @test keys(default_parameters(pure).parameters) == (:Tc, :Pc, :acentricfactor)
        @test length(default_parameters(mixture).parameters) == 6
        @test default_parameters(mixture).fixed == ()
    end
    # the virial of another equation: its parameters are those of the equation
    equation = PCSAFT(["propane"])
    virial = model(EoSVirial2(equation))
    @test virial.model === equation
    @test evaluate(virial, B, 300.0) ≈ second_virial_coefficient(equation, 300.0)
    @test evaluate(virial, "Molar volume", 1.0e5, 300.0; phase = "Gas") ≈
          volume(EoSVirial2(equation), 1.0e5, 300.0)
    @test default_parameters(virial) == default_parameters(model(equation))
    named = ClapeyronModel(EoSVirial2, ["propane"]; model = PCSAFT, molar_mass = :clapeyron)
    @test evaluate(named, B, 300.0) == evaluate(virial, B, 300.0)
    @test_throws "name it in `model`" ClapeyronModel(EoSVirial2, ["propane"])
    @test_throws "not that of its equation" ClapeyronModel(
        EoSVirial2(equation; idealmodel = ReidIdeal(["propane"])),
    )
    # an activity model has no gas
    @test !supports_property(model(NRTL(["ethanol", "water"])), B)
end

@testitem "Fits of a gas alone" tags = [:clapeyron] setup = [GasData] begin
    quiet = (; log = nothing, split = nothing)
    data = ((B, "m3/mol", (nothing,)), ("Mass density", "kg/m3", (5.0e4, 1.0e5, 2.0e5)))
    db = calculated_data(
        TsonopoulosVirial(["propane"]),
        ["propane"],
        [PROPANE],
        data;
        temperatures = 300.0:20.0:400.0,
    )
    start = (; Tc = [380.0], Pc = [4.0e6], acentricfactor = [0.2], Mw = [44.096])
    for equation in (TsonopoulosVirial, AbbottVirial)
        r = fit_model(db, equation, ["propane"]; userlocations = start, quiet...)
        @test keys(r.parameters) == (:Tc, :Pc, :acentricfactor)
        @test first(r.losses) < (equation === TsonopoulosVirial ? 1.0e-3 : 1.0)
    end
    # any equation of state takes the coefficients, and `EoSVirial2` the gas of any
    r = fit_model(db, PCSAFT, ["propane"]; property = B, quiet...)
    @test r.problem.data.groups[1].property == B && first(r.losses) < 0.5
    r = fit_model(db, EoSVirial2, ["propane"]; model = PCSAFT, quiet...)
    @test r.model.model isa PCSAFT && first(r.losses) < 0.5
    # an equation whose only parameters are the critical constants is fitted by them
    plan = fit_plan(db, RK, ["propane"]; split = nothing)
    @test isempty(plan.fixed) && keys(plan.parameters) == (:Tc, :Pc)
end

@testitem "The points of a phase that the equation does not have" tags = [:clapeyron] setup =
    [GasData] begin
    density = (("Mass density", "kg/m3", (3.0e6,)),)
    db = calculated_data(
        PR(["propane"]),
        ["propane"],
        [PROPANE],
        density;
        temperatures = 290.0:5.0:320.0,
        phase = "Liquid",
    )
    # a liquid alone is enough for an equation of both phases, and nothing for a virial
    plan = fit_plan(db, PR, ["propane"]; split = nothing)
    @test length(plan.data) == 7
    @test_logs (:info, r"7 points stay out of the fit.*Liquid") match_mode = :any try
        fit_plan(db, AbbottVirial, ["propane"]; split = nothing)
    catch err
        @test err isa ArgumentError && occursin("no points", err.msg)
    end
    # a gas above half of the critical pressure stays out, unless the user chooses the pressures
    db = calculated_data(
        PR(["propane"]),
        ["propane"],
        [PROPANE],
        (("Mass density", "kg/m3", (1.0e5, 3.0e6)),);
        temperatures = 400.0:5.0:420.0,
    )
    plan = fit_plan(db, AbbottVirial, ["propane"]; split = nothing)
    @test length(plan.data) == 5
    plan = fit_plan(db, AbbottVirial, ["propane"]; split = nothing, pressure = (0, 5000))
    @test length(plan.data) == 10
    # a fluid above its dew pressure is a liquid
    limit =
        T.pressure_limit(ClapeyronModel(AbbottVirial(["propane"]); molar_mass = :clapeyron))
    fluid = "Fluid (supercritical or subcritical phases)"
    @test limit("Gas", 300.0, ()) ≈ 0.5 * 4.21e6 rtol = 1.0e-3
    @test limit(fluid, 300.0, ()) ≈ first(saturation_pressure(PR(["propane"]), 300.0)) rtol =
        0.05
    @test limit(fluid, 400.0, ()) == limit("Gas", 400.0, ())
end
