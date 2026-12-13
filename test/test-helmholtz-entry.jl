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
