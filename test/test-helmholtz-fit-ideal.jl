@testitem "fit_helmholtz: the ideal part (cp0) fitted together with the residual terms" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, Random
    using ThermophysicalDB: FitGroup, FitData, OutlierResult
    ext = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    rng = Random.MersenneTwister(12)
    water = SingleFluid("water")
    ref = HelmholtzTerms(water)
    function group(name, phase, unit, ps, Ts, f, urel)
        y = [f(p, T) for (p, T) in zip(ps, Ts)]
        y = y .* (1 .+ urel / 2 .* randn(rng, length(y)))
        n = length(y)
        return FitGroup(
            name,
            phase,
            unit,
            1.0,
            (:pressure, :temperature),
            (ps, Ts),
            y,
            fill(Int32(1), n),
            (1:n, (n+1):n, (n+1):n),
            1.0,
            Float64[],
            fill(urel, n),
        )
    end
    nl, nv = 160, 80
    Tl = 280 .+ 320 .* rand(rng, nl)
    pl = max.(
        10 .^ (5 .+ 3 .* rand(rng, nl)),
        [1.2 * saturation_pressure(water, T)[1] for T in Tl],
    )
    Tv = 400 .+ 300 .* rand(rng, nv)
    pv = [0.05 * saturation_pressure(water, T)[1] * (1 + 9 * rand(rng)) for T in Tv]
    Tg = 300.0 .+ 1100.0 .* rand(rng, 60)
    cp0(T) =
        Clapeyron.VT_isochoric_heat_capacity(Clapeyron.idealmodel(water), 1.0, T) +
        water.properties.Rgas
    groups = [
        group(
            "Mass density",
            "Liquid",
            "kg/m3",
            pl,
            Tl,
            (p, T) -> Clapeyron.mass_density(water, p, T; phase = :liquid),
            2.0e-4,
        ),
        group(
            "Mass density",
            "Gas",
            "kg/m3",
            pv,
            Tv,
            (p, T) -> Clapeyron.mass_density(water, p, T; phase = :vapour),
            2.0e-3,
        ),
        group(
            "Molar heat capacity at constant volume",
            "Liquid",
            "J/(mol K)",
            pl,
            Tl,
            (p, T) -> isochoric_heat_capacity(water, p, T; phase = :liquid),
            2.0e-3,
        ),
        group(
            "Molar heat capacity at constant pressure",
            "Liquid",
            "J/(mol K)",
            pl,
            Tl,
            (p, T) -> isobaric_heat_capacity(water, p, T; phase = :liquid),
            2.0e-3,
        ),
        group(
            "Speed of sound",
            "Liquid",
            "m/s",
            pl,
            Tl,
            (p, T) -> speed_of_sound(water, p, T; phase = :liquid),
            5.0e-4,
        ),
        group(
            "Molar heat capacity at constant pressure",
            "Ideal gas",
            "J/(mol K)",
            fill(1.0e5, 60),
            Tg,
            (p, T) -> cp0(T),
            2.0e-3,
        ),
    ]
    data = FitData(groups, ["ref"], UInt8[], :stratified, true, 0, OutlierResult[])
    start = ThermophysicalDB.with_coefficients(ref, zeros(length(ref)))
    # a template whose ideal part is wrong by a few percent
    t, m = ext.ideal_start(water, nothing)
    wrong = ext.with_ideal(water, t, m .* 1.04)
    cp0wrong(T) =
        Clapeyron.VT_isochoric_heat_capacity(Clapeyron.idealmodel(wrong), 1.0, T) +
        water.properties.Rgas
    @test abs(cp0wrong(500.0) / cp0(500.0) - 1) > 0.02

    # fixed ideal part: the ideal-gas rows are left out with a warning and the wrong cp0 stays
    @test_logs (:warn, r"left out properties") fit_helmholtz(
        data,
        start,
        wrong;
        subset = :all,
        ridge = 1.0e-8,
        robust = :none,
    )

    fit = fit_helmholtz(
        data,
        start,
        wrong;
        subset = :all,
        ridge = 1.0e-8,
        robust = :none,
        ideal = :fit,
    )
    @test fit.converged
    cp0fit(T) =
        Clapeyron.VT_isochoric_heat_capacity(Clapeyron.idealmodel(fit.fluid), 1.0, T) +
        water.properties.Rgas
    for T in (300.0, 500.0, 900.0, 1300.0)
        @test cp0fit(T) ≈ cp0(T) rtol = 3.0e-3
    end
    # the group of the ideal-gas data is reproduced within its uncertainty
    gas = only(filter(g -> g.phase == "Ideal gas", fit.groups))
    @test gas.rms < 2
    # the liquid properties are still reproduced
    for g in fit.groups
        @test g.rms < 2.5
    end
    # the heat-capacity inequality with the ideal part in the unknowns
    fitc = fit_helmholtz(
        data,
        start,
        wrong;
        subset = :all,
        ridge = 1.0e-8,
        robust = :none,
        ideal = :fit,
        heat_capacity = true,
        margin = 0.5,
    )
    @test fitc.iterations > 0
    for (T, ρ) in ((700.0, 5000.0), (1000.0, 20000.0), (1500.0, 1000.0))
        @test Clapeyron.VT_isochoric_heat_capacity(fitc.fluid, 1 / ρ, T) /
              water.properties.Rgas >= 0.5 - 1.0e-6
    end
    # exponents of the user and the errors
    fit2 = fit_helmholtz(
        data,
        start,
        wrong;
        subset = :all,
        ridge = 1.0e-8,
        robust = :none,
        ideal = :fit,
        ideal_exponents = t[1:3],
    )
    @test fit2.converged
    @test_throws ArgumentError fit_helmholtz(
        data,
        start,
        water;
        subset = :all,
        ideal = :both,
    )
end
