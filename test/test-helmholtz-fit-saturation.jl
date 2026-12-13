@testitem "fit_helmholtz: vapor pressure, saturated densities and the Maxwell condition" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, Random
    using ThermophysicalDB: FitGroup, FitData, OutlierResult
    rng = Random.MersenneTwister(31)
    water = SingleFluid("water")
    ref = HelmholtzTerms(water)
    function group(name, phase, unit, args, conds, f, urel)
        y = [f(c...) for c in zip(conds...)]
        y = y .* (1 .+ urel / 2 .* randn(rng, length(y)))
        n = length(y)
        return FitGroup(
            name,
            phase,
            unit,
            1.0,
            args,
            conds,
            y,
            fill(Int32(1), n),
            (1:n, (n+1):n, (n+1):n),
            1.0,
            Float64[],
            fill(urel, n),
        )
    end
    pt = (:pressure, :temperature)
    nl, nv = 600, 150
    Tl = 280 .+ 320 .* rand(rng, nl)
    pl = max.(
        10 .^ (5 .+ 3 .* rand(rng, nl)),
        [1.2 * saturation_pressure(water, T)[1] for T in Tl],
    )
    Tv = 400 .+ 300 .* rand(rng, nv)
    pv = [0.05 * saturation_pressure(water, T)[1] * (1 + 9 * rand(rng)) for T in Tv]
    Ts = 290 .+ 340 .* rand(rng, 60)
    sat(T) = Clapeyron.saturation_pressure(water, T)
    MW = water.properties.Mw / 1000
    groups = [
        group(
            "Mass density",
            "Liquid",
            "kg/m3",
            pt,
            (pl, Tl),
            (p, T) -> Clapeyron.mass_density(water, p, T; phase = :liquid),
            2.0e-4,
        ),
        group(
            "Mass density",
            "Gas",
            "kg/m3",
            pt,
            (pv, Tv),
            (p, T) -> Clapeyron.mass_density(water, p, T; phase = :vapour),
            2.0e-3,
        ),
        group(
            "Molar heat capacity at constant volume",
            "Liquid",
            "J/(mol K)",
            pt,
            (pl, Tl),
            (p, T) -> isochoric_heat_capacity(water, p, T; phase = :liquid),
            2.0e-3,
        ),
        group(
            "Isothermal compressibility",
            "Liquid",
            "1/Pa",
            pt,
            (pl, Tl),
            (p, T) ->
                Clapeyron.isothermal_compressibility(water, p, T; phase = :liquid),
            1.0e-3,
        ),
        group(
            "Vapor or sublimation pressure",
            "Liquid + Vapor (saturated)",
            "Pa",
            (:temperature,),
            (Ts,),
            T -> sat(T)[1],
            1.0e-3,
        ),
        # saturated densities: no pressure given
        group(
            "Mass density",
            "Liquid",
            "kg/m3",
            pt,
            (fill(NaN, 60), Ts),
            (p, T) -> MW / sat(T)[2],
            3.0e-4,
        ),
        group(
            "Mass density",
            "Gas",
            "kg/m3",
            pt,
            (fill(NaN, 60), Ts),
            (p, T) -> MW / sat(T)[3],
            3.0e-3,
        ),
    ]
    data = FitData(groups, ["ref"], UInt8[], :stratified, true, 0, OutlierResult[])
    start = ThermophysicalDB.with_coefficients(ref, zeros(length(ref)))
    fit = fit_helmholtz(data, start, water; subset = :all, ridge = 1.0e-8, robust = :none)
    @test fit isa HelmholtzFit
    for T in (300.0, 400.0, 500.0, 600.0)
        pf, vlf, vvf = Clapeyron.saturation_pressure(fit.fluid, T)
        pr, vlr, vvr = sat(T)
        @test pf ≈ pr rtol = 1.0e-2
        @test vlf ≈ vlr rtol = 2.0e-3
        @test vvf ≈ vvr rtol = 2.0e-2
    end
    # the saturation line is the equilibrium of the equation (Maxwell): equal Gibbs energies
    for T in (350.0, 550.0)
        pf, vlf, vvf = Clapeyron.saturation_pressure(fit.fluid, T)
        gl = Clapeyron.gibbs_free_energy(fit.fluid, pf, T; phase = :liquid)
        gv = Clapeyron.gibbs_free_energy(fit.fluid, pf, T; phase = :vapour)
        @test abs(gl - gv) / (water.properties.Rgas * T) < 1.0e-3
    end
    # The safety net of the continuation. A poor solution of the saturation line depends on rounding (it appeared
    # with one BLAS kernel and not with another), so it cannot be produced on purpose here: the decision is
    # checked on the values that were measured, and the refit is forced with a threshold below the growth of a
    # good fit (the other rows go from a reduced chi-square of about 1.01 to 1.14 when the saturation rows enter).
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    @test X.saturation_degraded(1.01, 164.0, 10.0)           # the poor solution that was seen
    @test !X.saturation_degraded(1.01, 1.14, 10.0)           # a good one
    @test !X.saturation_degraded(1.0e-6, 5.0, 10.0)          # exact pseudo-data: measured against 1, not 1e-6
    @test !X.saturation_degraded(NaN, 5.0, 10.0)             # the saturation rows never came in
    @test X.saturation_degraded(1.0, NaN, 10.0)
    forced = @test_logs (:warn, r"gentler continuation") match_mode = :any fit_helmholtz(
        data,
        start,
        water;
        subset = :all,
        ridge = 1.0e-8,
        robust = :none,
        saturation = SaturationOptions(retry_threshold = 1.05),
    )
    @test X.training_chi2(forced) <= X.training_chi2(fit) * 1.01
    pf, vlf, vvf = Clapeyron.saturation_pressure(forced.fluid, 600.0)
    @test vvf ≈ sat(600.0)[3] rtol = 2.0e-2
    # without saturation rows the rows of vapor pressure are left out
    @test_logs (:warn, r"left out") fit_helmholtz(
        data,
        start,
        water;
        subset = :all,
        ridge = 1.0e-8,
        robust = :none,
        saturation = false,
    )
end
