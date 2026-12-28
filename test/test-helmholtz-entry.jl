@testitem "fit_helmholtz(view, fluid): coupled fit, critical constants and errors" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, Random
    rng = Random.MersenneTwister(11)
    water = SingleFluid("water")
    key = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
    sat(T) = Clapeyron.saturation_pressure(water, T)
    function make_db(; critical = true, extra = false)
        db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
        add_database!(db, "lit"; kind = :literature, dir = mktempdir())
        r = add_reference!(
            db;
            database = "lit",
            doi = "10.1/w",
            authors = ["W, W."],
            year = 2001,
            title = "w",
        )
        e = add_experiment!(r; components = [key])
        for _ = 1:250
            T = 280 + 320 * rand(rng)
            p = max(10^(5 + 3 * rand(rng)), 1.2 * sat(T)[1])
            add_measurement!(
                e;
                property = "Mass density",
                unit = "kg/m3",
                temperature = T,
                pressure = p / 1000,
                phase = "Liquid",
                value = Clapeyron.mass_density(water, p, T; phase = :liquid) *
                        (1 + 1.0e-4 * randn(rng)),
                unc = 0.2,
                unc_k = 2.0,
            )
            add_measurement!(
                e;
                property = "Molar heat capacity at constant volume",
                unit = "J/(mol*K)",
                temperature = T,
                pressure = p / 1000,
                phase = "Liquid",
                value = isochoric_heat_capacity(water, p, T; phase = :liquid) *
                        (1 + 1.0e-3 * randn(rng)),
                unc = 0.05,
                unc_k = 2.0,
            )
            add_measurement!(
                e;
                property = "Isothermal compressibility",
                unit = "1/Pa",
                temperature = T,
                pressure = p / 1000,
                phase = "Liquid",
                value = Clapeyron.isothermal_compressibility(water, p, T; phase = :liquid) *
                        (1 + 5.0e-4 * randn(rng)),
                unc = 1.0e-13,
                unc_k = 2.0,
            )
        end
        if critical
            for i = 1:3
                r2 = add_reference!(
                    db;
                    database = "lit",
                    doi = "10.1/c$i",
                    authors = ["C$i, C."],
                    year = 2010 + i,
                    title = "c$i",
                )
                e2 = add_experiment!(r2; components = [key])
                add_measurement!(
                    e2;
                    property = "Critical temperature",
                    unit = "K",
                    value = 647.096 + 0.01i,
                    unc = 0.05,
                    unc_k = 2.0,
                )
                add_measurement!(
                    e2;
                    property = "Critical pressure",
                    unit = "kPa",
                    value = 22064.0 + 2i,
                    unc = 20.0,
                    unc_k = 2.0,
                )
                add_measurement!(
                    e2;
                    property = "Critical density",
                    unit = "kg/m3",
                    value = 322.0 + 0.1i,
                    unc = 1.0,
                    unc_k = 2.0,
                )
            end
        end
        extra && add_measurement!(
            e;
            property = "Viscosity",
            unit = "Pa*s",
            value = 1.0e-3,
            temperature = 300.0,
            pressure = 100.0,
            phase = "Liquid",
        )
        return db
    end

    # critical points that agree: fixed from the data, the critical point imposed
    out = fit_helmholtz(
        points(make_db()),
        water;
        ridge = 1.0e-8,
        robust = :none,
        report = false,
    )
    @test out.fit isa HelmholtzFit && out.fit.converged
    @test out.fit.critical_origin == (T = :data, p = :data, rho = :data)
    @test out.report === nothing
    @test out.fit.fluid.properties.Tc ≈ 647.1 atol = 0.1

    # given by the user: kept; the report comes with the statistics and the uncertainty
    out = fit_helmholtz(
        points(make_db()),
        water;
        ridge = 1.0e-8,
        robust = :none,
        critical = (T = 647.096,),
        name = "water",
    )
    @test out.fit.critical_origin.T === :given && out.fit.critical_origin.p === :data
    @test out.report isa HelmholtzReport && out.report.uncertainty isa FitUncertainty
    @test out.fit.fluid.properties.Tc == 647.096

    # no critical data in the view: left free
    out = fit_helmholtz(
        points(make_db(critical = false)),
        water;
        ridge = 1.0e-8,
        robust = :none,
        report = false,
    )
    @test out.fit.critical_origin == (T = :fitted, p = :fitted, rho = :fitted)

    # a property that the equation does not give is an error
    @test_throws ArgumentError fit_helmholtz(
        points(make_db(extra = true)),
        water;
        report = false,
    )
    # ... unless the properties are chosen
    out = fit_helmholtz(
        points(make_db(extra = true)),
        water;
        ridge = 1.0e-8,
        robust = :none,
        report = false,
        filters = (;
            property = [
                "Mass density",
                "Molar heat capacity at constant volume",
                "Isothermal compressibility",
            ]
        ),
    )
    @test out.fit.converged
end

@testitem "fit_model of the Helmholtz equation of a pure fluid" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    # vapour pressures and liquid densities of a model
    function liquid_database(key, truth, temperatures; scale = 1.0)
        db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
        add_database!(db, "lit"; kind = :literature, dir = mktempdir())
        r = add_reference!(
            db;
            database = "lit",
            doi = "10.1/liquid",
            authors = ["L, L."],
            year = 2001,
            title = "liquid",
        )
        e = add_experiment!(r; components = [key])
        for T in temperatures
            ps = first(saturation_pressure(truth, T))
            add_measurement!(
                e;
                property = "Vapor or sublimation pressure",
                unit = "kPa",
                temperature = T,
                phase = "Liquid",
                value = ps / 1000,
            )
            for p in (1.2 * ps + 1.0e5, 1.0e7, 3.0e7)
                add_measurement!(
                    e;
                    property = "Mass density",
                    unit = "kg/m3",
                    temperature = T,
                    pressure = p / 1000,
                    phase = "Liquid",
                    value = scale * mass_density(truth, p, T; phase = :liquid),
                )
            end
        end
        return db
    end

    # a fluid with an equation: the fit starts from it
    water = SingleFluid("water")
    key = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
    db = liquid_database(key, water, range(280, 580; length = 20); scale = 1.002)
    plan = fit_plan(db, SingleFluid, ["water"]; component_keys = [key])
    @test plan isa HelmholtzPlan
    @test plan.options.saturation.from_start
    @test plan.critical_origin == (T = :equation, p = :equation, rho = :equation)
    text = sprint(show, MIME("text/plain"), plan)
    @test occursin("the equation of Clapeyron", text) && occursin("Mass density", text)
    @test edit_plan(plan; stability = true).options.constraints.stability
    @test length(edit_plan(plan; drop = "Mass density").data.groups) == 1
    @test_throws "critical" edit_plan(plan; critical = (T = 650.0,))
    @test_throws "no rows" fit_plan(
        db,
        SingleFluid,
        ["water"];
        component_keys = [key],
        property = "Viscosity",
    )
    io = IOBuffer()
    fit = fit_model(plan; log = FitLog(; io))
    text = String(take!(io))
    @test occursin("fit: Helmholtz equation of ", text) && occursin("  equation:", text)
    @test occursin(r"initial model: (its|none)", text)
    @test fit isa FitResult && fit.solution isa HelmholtzFit
    # the density of the data, and the saturation line of the start
    for row in group_report(fit)
        @test row.missing == 0
        @test row.rms < 0.05
    end
    @test equation_spec(fit) isa EquationSpec

    # a fluid that `SingleFluid` does not find by itself, but GERG-2008 has
    gerg = SingleFluid(
        "propane";
        userlocations = ["@REMOVEDEFAULTS", "@DB/Empiric/GERG2008/pures"],
        coolprop_userlocations = false,
    )
    propane_key = "ATUOYWHBWRKTHZ-UHFFFAOYSA-N"
    propane = fit_plan(
        liquid_database(propane_key, gerg, range(200, 340; length = 8)),
        SingleFluid,
        ["propane"];
        component_keys = [propane_key],
    )
    @test propane.options.saturation.from_start
    @test occursin("GERG-2008", sprint(show, MIME("text/plain"), propane))

    # data that the equation describes exactly, and fewer points than coefficients: the result is that
    # of the fit, and the start can be compared with it
    exact = liquid_database(key, water, range(280, 580; length = 10))
    same = fit_model(
        exact,
        SingleFluid,
        ["water"];
        component_keys = [key],
        iterations = 3,
        log = :quiet,
    )
    @test all(row -> row.rms < 0.01, group_report(same))
    @test same.solution.terms.n == collect(same.parameters)
    start = fit_plan(exact, SingleFluid, ["water"]; component_keys = [key]).model
    @test all(row -> row.rms < 0.01, group_report(same.problem, start))
end
