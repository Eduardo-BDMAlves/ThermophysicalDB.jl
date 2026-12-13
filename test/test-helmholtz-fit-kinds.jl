@testitem "fit_helmholtz: compressibilities and virial coefficient as data" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, Random
    using ThermophysicalDB: FitGroup, FitData, OutlierResult
    rng = Random.MersenneTwister(8)
    water = SingleFluid("water")
    ref = HelmholtzTerms(water)
    function group(name, phase, ps, Ts, f, urel)
        y = [f(p, T) for (p, T) in zip(ps, Ts)]
        y = y .* (1 .+ urel / 2 .* randn(rng, length(y)))
        n = length(y)
        return FitGroup(
            name,
            phase,
            "SI",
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
    nl = 600
    Tl = 280 .+ 320 .* rand(rng, nl)
    pl = max.(
        10 .^ (5 .+ 3 .* rand(rng, nl)),
        [1.2 * saturation_pressure(water, T)[1] for T in Tl],
    )
    dens = group(
        "Mass density",
        "Liquid",
        pl,
        Tl,
        (p, T) -> Clapeyron.mass_density(water, p, T; phase = :liquid),
        2.0e-4,
    )
    kT = group(
        "Isothermal compressibility",
        "Liquid",
        pl,
        Tl,
        (p, T) -> Clapeyron.isothermal_compressibility(water, p, T; phase = :liquid),
        1.0e-3,
    )
    # adiabatic compressibility from the speed of sound and the density of the reference equation
    kS = group(
        "Adiabatic compressibility",
        "Liquid",
        pl,
        Tl,
        (p, T) ->
            1 / (
                Clapeyron.mass_density(water, p, T; phase = :liquid) *
                Clapeyron.speed_of_sound(water, p, T; phase = :liquid)^2
            ),
        1.0e-3,
    )
    cv = group(
        "Molar heat capacity at constant volume",
        "Liquid",
        pl,
        Tl,
        (p, T) -> Clapeyron.isochoric_heat_capacity(water, p, T; phase = :liquid),
        2.0e-3,
    )
    Tb = 300.0 .+ 400.0 .* rand(rng, 40)
    Bref(T) = Clapeyron.second_virial_coefficient(water, T)
    B = group(
        "Second virial coefficient",
        "Gas",
        fill(1.0e5, 40),
        Tb,
        (p, T) -> Bref(T),
        5.0e-2,
    )
    data = FitData(
        [dens, cv, kT, kS, B],
        ["ref"],
        UInt8[],
        :stratified,
        true,
        0,
        OutlierResult[],
    )
    start = ThermophysicalDB.with_coefficients(ref, zeros(length(ref)))
    fit = fit_helmholtz(data, start, water; subset = :all, ridge = 1.0e-8, robust = :none)
    @test fit.converged
    groups = Dict(g.property => g for g in fit.groups)
    # every group reproduced near its standard uncertainty (rms in units of it)
    for name in (
        "Mass density",
        "Molar heat capacity at constant volume",
        "Isothermal compressibility",
        "Adiabatic compressibility",
        "Second virial coefficient",
    )
        @test groups[name].rms < 3
    end
    # the equation reproduces the compressibility away from the data
    for (p, T) in ((2.0e7, 350.0), (6.0e7, 450.0))
        kf = Clapeyron.isothermal_compressibility(fit.fluid, p, T; phase = :liquid)
        kr = Clapeyron.isothermal_compressibility(water, p, T; phase = :liquid)
        @test kf ≈ kr rtol = 2.0e-2
    end
end
