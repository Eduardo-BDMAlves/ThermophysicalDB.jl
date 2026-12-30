@testsnippet PropaneNearSaturation begin
    using ThermophysicalDB, Clapeyron
    using ThermophysicalDB:
        FitGroup,
        fit_residuals,
        group_calculated,
        evaluate_near!,
        model_critical_temperature

    const FLUID = "Fluid (supercritical or subcritical phases)"

    # A group of densities at the pressures `p` and temperatures `T`, all of the training subset.
    density_group(phase, p, T, rho, Tc) = FitGroup(
        "Mass density",
        phase,
        "kg/m3",
        1.0,
        (:pressure, :temperature),
        (p, T),
        rho,
        ones(Int32, length(p)),
        (1:length(p), 1:0, 1:0),
        1.0,
        Float64[],
        Float64[],
        Float64[],
        :all,
        Tc,
    )
    calculated(model, g) = group_calculated(g, model, 1:length(g), Float64)
end

@testitem "a density of a pure fluid takes the root of the measured phase" setup =
    [PropaneNearSaturation] begin
    for equation in (PCSAFT, PR, CPA)
        model = ClapeyronModel(equation, ["propane"])
        T = 280.0
        psat, vl, vv = saturation_pressure(model.model, T)
        M = Clapeyron.molecular_weight(model.model)
        # the liquid just below the vapor pressure of the model, and the gas just above it
        p, temperature = [0.99psat, 1.01psat], [T, T]
        rho = [M / vl, M / vv]
        with_Tc = density_group(FLUID, p, temperature, rho, 369.9)
        @test calculated(model, with_Tc) ≈ rho rtol = 0.02
        without_Tc = density_group(FLUID, p, temperature, rho, NaN)
        @test calculated(model, without_Tc) ≈ rho rtol = 0.02
        # the value is a root of the model
        for (value, pressure_) in zip(calculated(model, with_Tc), p)
            @test Clapeyron.pressure(model.model, M / value, T) ≈ pressure_ rtol = 1e-6
        end
        # above the critical temperature given, the stable root
        above = density_group(FLUID, p, temperature, rho, 279.0)
        stable = Clapeyron.mass_density.(Ref(model.model), p, temperature)
        @test calculated(model, above) ≈ stable rtol = 1e-8
        @test !isapprox(stable, rho; rtol = 0.5)
        # `evaluate!` has no measured value and gives the stable root
        @test ThermophysicalDB.evaluate!(
            zeros(2),
            model,
            "Mass density",
            (p, temperature);
            phase = FLUID,
        ) ≈ stable rtol = 1e-8
    end
end

@testitem "the critical temperature of a model" setup = [PropaneNearSaturation] begin
    @test model_critical_temperature(ClapeyronModel(PR, ["propane"])) ≈ 369.8 atol = 1
    @test isnan(model_critical_temperature(ClapeyronModel(PCSAFT, ["propane"])))
    @test isnan(model_critical_temperature(ClapeyronModel(PR, ["propane", "ethane"])))
end
