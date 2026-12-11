@testitem "fit_helmholtz: user-set critical point, fixed coefficients and stability constraints" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, Random
    using ThermophysicalDB: FitGroup, FitData, OutlierResult
    rng = Random.MersenneTwister(5)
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
    nl = 200
    Tl = 280 .+ 320 .* rand(rng, nl)
    pl = max.(
        10 .^ (5 .+ 3 .* rand(rng, nl)),
        [1.2 * saturation_pressure(water, T)[1] for T in Tl],
    )
    data = FitData(
        [
            group(
                "Mass density",
                "Liquid",
                "kg/m3",
                pl,
                Tl,
                (p, T) -> Clapeyron.mass_density(water, p, T; phase = :liquid),
                2.0e-4,
            ),
        ],
        ["ref"],
        UInt8[],
        :stratified,
        true,
        0,
        OutlierResult[],
    )
    start = ThermophysicalDB.with_coefficients(ref, zeros(length(ref)))

    # the critical point that the user passes is adopted as a value and imposed on the equation
    crit = (T = 647.1, p = 2.2064e7, rho = 17900.0)
    fit = fit_helmholtz(
        data,
        start,
        water;
        subset = :all,
        ridge = 1.0e-8,
        critical = crit,
        fixed = :nonanalytic,
    )
    pr = fit.fluid.properties
    @test pr.Tc == 647.1 && pr.Pc == 2.2064e7 && pr.rhoc == 17900.0
    @test pr.Tr == 647.1 && pr.rhor == 17900.0
    V = 1 / crit.rho
    @test Clapeyron.pressure(fit.fluid, V, crit.T) ≈ crit.p rtol = 1.0e-6
    h = 1.0e-5 * V
    dpdV =
        (
            Clapeyron.pressure(fit.fluid, V + h, crit.T) -
            Clapeyron.pressure(fit.fluid, V - h, crit.T)
        ) / 2h
    @test abs(dpdV) <
          1.0e-3 * abs((Clapeyron.pressure(fit.fluid, 0.7V, crit.T) - crit.p) / (0.3V))

    # a user-set property is adopted; a fixed family keeps its starting values
    fit2 = fit_helmholtz(
        data,
        start,
        water;
        subset = :all,
        ridge = 1.0e-8,
        properties = (Ttp = 273.0,),
        fixed = [:nonanalytic],
    )
    @test fit2.fluid.properties.Ttp == 273.0
    nlead = sum(ref.counts[1:3])
    @test all(iszero, fit2.terms.n[(nlead+1):end])

    # stability grid: the isotherms of the supercritical extrapolation do not turn back
    fit3 = fit_helmholtz(
        data,
        start,
        water;
        subset = :all,
        ridge = 1.0e-8,
        critical = crit,
        stability = true,
        fixed = :nonanalytic,
    )
    for T in (700.0, 900.0, 1200.0), ρ in (2000.0, 10000.0, 17900.0, 30000.0)
        Vm = 1 / ρ
        hh = 1.0e-5 * Vm
        dp =
            (
                Clapeyron.pressure(fit3.fluid, Vm + hh, T) -
                Clapeyron.pressure(fit3.fluid, Vm - hh, T)
            ) / 2hh
        @test dp < 0     # (dp/dV)_T < 0: mechanically stable
    end

    # exact equalities (null space) against the weighted rows: the same constraints, a better optimum, fewer iterations
    kw = (;
        subset = :all,
        ridge = 1.0e-8,
        critical = crit,
        fixed = :nonanalytic,
        robust = :none,
    )
    exact = fit_helmholtz(data, start, water; kw..., equality_method = :nullspace)
    penalty = fit_helmholtz(data, start, water; kw..., equality_method = :penalty)
    sse(f) = sum(g -> g.n * g.rms^2, f.groups)
    @test exact.converged
    @test sse(exact) <= sse(penalty) * (1 + 1.0e-6)
    @test Clapeyron.pressure(exact.fluid, V, crit.T) ≈ crit.p rtol = 1.0e-12
    @test_throws ArgumentError fit_helmholtz(
        data,
        start,
        water;
        kw...,
        equality_method = :lagrange,
    )

    # errors
    @test_throws ArgumentError fit_helmholtz(
        data,
        start,
        water;
        subset = :all,
        critical = (X = 1.0,),
    )
    @test_throws ArgumentError fit_helmholtz(
        data,
        start,
        water;
        subset = :all,
        properties = (foo = 1.0,),
    )
    @test_throws ArgumentError fit_helmholtz(
        data,
        start,
        water;
        subset = :all,
        fixed = [:foo],
    )
end
