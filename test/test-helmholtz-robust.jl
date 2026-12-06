@testitem "fit_helmholtz: robust weights against gross errors in the data" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, Random
    using ThermophysicalDB: FitGroup, FitData, OutlierResult
    rng = Random.MersenneTwister(21)
    water = SingleFluid("water")
    ref = HelmholtzTerms(water)
    nl = 2000
    Tl = 280 .+ 320 .* rand(rng, nl)
    pl = max.(
        10 .^ (5 .+ 3 .* rand(rng, nl)),
        [1.2 * saturation_pressure(water, T)[1] for T in Tl],
    )
    clean = [Clapeyron.mass_density(water, p, T; phase = :liquid) for (p, T) in zip(pl, Tl)]
    urel = 2.0e-4
    y = clean .* (1 .+ urel / 2 .* randn(rng, nl))
    bad = randperm(rng, nl)[1:100]                           # 5 % gross errors of 3 to 30 %
    for i in bad
        y[i] *= 1 + (rand(rng) < 0.5 ? -1 : 1) * (0.03 + 0.27 * rand(rng))
    end
    group = FitGroup(
        "Mass density",
        "Liquid",
        "kg/m3",
        1.0,
        (:pressure, :temperature),
        (pl, Tl),
        y,
        fill(Int32(1), nl),
        (1:nl, (nl+1):nl, (nl+1):nl),
        1.0,
        Float64[],
        fill(urel, nl),
    )
    data = FitData([group], ["ref"], UInt8[], :stratified, true, 0, OutlierResult[])
    start = ref   # started at the coefficients of IAPWS-95, so the clean rows sit at noise level
    # the unprotected fit stalls on the gross errors, and says so
    plain = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        fit_helmholtz(data, start, water; subset = :all, ridge = 1.0e-8, robust = :none)
    end
    tukey = fit_helmholtz(data, start, water; subset = :all, ridge = 1.0e-8)
    # error of the density at states inside the range of the data, against the equation that made them
    tests = [(p, T) for T in (300.0, 400.0, 500.0, 560.0), p in (3.0e7, 8.0e7)]
    err(f) = maximum(
        abs(
            Clapeyron.mass_density(f.fluid, p, T; phase = :liquid) /
            Clapeyron.mass_density(water, p, T; phase = :liquid) - 1,
        ) for (p, T) in tests
    )
    @test err(tukey) < 1.0e-3
    @test !(err(plain) <= 3 * err(tukey))        # NaN counts too: the unprotected fit left the physical region
    @test tukey.converged
    # the gross errors are the rows that lost weight, and few others
    @test count(<(0.5), tukey.robust_weights[bad]) >= 80
    @test tukey.groups[1].outliers <= 250
    @test all(==(1.0), plain.robust_weights)
    @test plain.groups[1].outliers == 0
    # frozen weights reproduce the fit
    frozen = fit_helmholtz(
        data,
        start,
        water;
        subset = :all,
        ridge = 1.0e-8,
        robust_weights = tukey.robust_weights,
    )
    @test err(frozen) < 1.0e-3
    @test frozen.robust_weights == tukey.robust_weights
    cauchy =
        fit_helmholtz(data, start, water; subset = :all, ridge = 1.0e-8, robust = :cauchy)
    @test err(cauchy) < 2.0e-3
    huber =
        fit_helmholtz(data, start, water; subset = :all, ridge = 1.0e-8, robust = :huber)
    @test all(0 .<= huber.robust_weights .<= 1)
    @test_throws ArgumentError fit_helmholtz(
        data,
        start,
        water;
        subset = :all,
        robust = :median,
    )
    @test_throws DimensionMismatch fit_helmholtz(
        data,
        start,
        water;
        subset = :all,
        robust_weights = ones(3),
    )
    @test occursin("down-weighted", sprint(show, tukey))
end
