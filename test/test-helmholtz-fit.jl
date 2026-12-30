@testitem "helmholtz_row! and helmholtz_step: Jacobians, linear recovery and errors" tags =
    [:unit] begin
    using ThermophysicalDB, LinearAlgebra, Random
    terms = HelmholtzTerms(;
        n = [0.8, -1.3, 0.4, -0.7, 0.2, 0.05],
        t = [0.25, 1.5, 3.0, 0.8, 2.0],
        d = [1.0, 2.0, 1.0, 2.0, 1.0],
        l = [1.0],
        g = [1.0],
        eta = [10.0],
        beta = [20.0],
        gamma = [1.1],
        epsilon = [0.9],
        A = [0.32],
        B = [0.2],
        C = [28.0],
        D = [700.0],
        a = [3.5],
        b = [0.85],
        betana = [0.3],
    )
    N = length(terms)
    δ, τ = 0.8, 1.15
    kw = (T = 400.0, rhor = 17000.0, a0tt = -0.4, R = 8.314, molar_mass = 0.018)
    U = unit_matrix!(Matrix{Float64}(undef, 6, N), terms, δ, τ)
    @test_throws DimensionMismatch unit_matrix!(
        Matrix{Float64}(undef, 6, N + 1),
        terms,
        δ,
        τ,
    )
    row = zeros(N)
    for kind in (:pressure, :cv, :cp, :w2, :kappaT, :kappaS, :B)
        f0 = helmholtz_row!(row, U, kind, terms, δ, τ; kw...)
        # the Jacobian row against central differences in each coefficient
        fd = map(1:N) do k
            h = 1.0e-6 * max(abs(terms.n[k]), 1.0)
            up =
                with_coefficients(terms, replace(terms.n, terms.n[k] => terms.n[k] + h))
            lo =
                with_coefficients(terms, replace(terms.n, terms.n[k] => terms.n[k] - h))
            r = zeros(N)
            fp = helmholtz_row!(r, U, kind, up, δ, τ; kw...)
            fm = helmholtz_row!(r, U, kind, lo, δ, τ; kw...)
            (fp - fm) / (2h)
        end
        @test isapprox(row, fd; rtol = 1.0e-5, atol = 1.0e-7 * maximum(abs, row))
        # a value that is linear in n has f(n) = row . n (plus the part independent of n)
        if kind === :cv
            @test f0 ≈ dot(row, terms.n) + (-kw.R * τ^2 * kw.a0tt)
        elseif kind === :pressure
            @test f0 ≈ kw.rhor * δ * kw.R * kw.T + dot(row, terms.n)
        elseif kind === :B
            @test f0 ≈ dot(row, terms.n)
        end
    end
    @test_throws ArgumentError helmholtz_row!(row, U, :enthalpy, terms, δ, τ; kw...)

    # A consistent linear problem is solved exactly, with columns of very different size.
    rng = Random.MersenneTwister(4)
    A = randn(rng, 60, 5) .* [1.0e-6, 1.0, 1.0e4, 1.0e-3, 10.0]'
    ntrue = [3.0, -2.0, 0.5, 7.0, -1.0]
    r = A * ntrue
    w = fill(2.0, 60)
    step = helmholtz_step(A, r, w, zeros(5); ridge = 1.0e-12)
    @test step.delta_n ≈ ntrue rtol = 1.0e-6
    @test step.rank == 5
    @test step.sse_after < 1.0e-12 * step.sse_before
    # a column of zeros is dropped and its coefficient does not change
    A0 = hcat(A, zeros(60))
    s0 = helmholtz_step(A0, r, w, zeros(6); ridge = 1.0e-12)
    @test s0.delta_n[6] == 0
    @test s0.delta_n[1:5] ≈ ntrue rtol = 1.0e-6
    # a strong ridge pulls the coefficients toward zero
    strong = helmholtz_step(A, r, w, zeros(5); ridge = 1.0)
    @test norm(strong.delta_n .* [norm(A[:, j] .* 2) for j = 1:5]) < norm(ntrue .* [norm(A[:, j] .* 2) for j = 1:5])
    @test_throws DimensionMismatch helmholtz_step(A, r[1:10], w, zeros(5))
    # fewer rows than coefficients: the rows are met, and the rest stays at the center
    start = [1.0, -2.0, 0.5, 3.0, -1.0]
    wide = helmholtz_step(A[1:2, :], r[1:2], w[1:2], start; ridge = 1.0e-6, center = start)
    @test A[1:2, :] * wide.delta_n ≈ r[1:2] rtol = 1.0e-4
    unseen = helmholtz_step(A[1:2, :], zeros(2), w[1:2], start; ridge = 1.0, center = start)
    @test norm(unseen.delta_n) < 1.0e-12
    @test_throws DimensionMismatch helmholtz_step(A, r, w, start; center = zeros(3))
    @test_throws ArgumentError fit_helmholtz(1, 2, 3)
end

@testitem "fit_helmholtz: pseudo-data of IAPWS-95, from zero coefficients, returns a SingleFluid" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, Random
    using ThermophysicalDB: FitGroup, FitData, OutlierResult
    rng = Random.MersenneTwister(3)
    water = SingleFluid("water")
    ref = HelmholtzTerms(water)
    # Pseudo-data from the reference equation, only to test the machinery: liquid and vapour states.
    function group(name, phase, unit, ps, Ts, f, urel)
        y = [f(p, T) for (p, T) in zip(ps, Ts)]
        y = y .* (1 .+ urel / 2 .* randn(rng, length(y)))   # standard uncertainty urel / 2 (k = 2)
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
    ρ(p, T, ph) = Clapeyron.mass_density(water, p, T; phase = ph)
    groups = [
        group(
            "Mass density",
            "Liquid",
            "kg/m3",
            pl,
            Tl,
            (p, T) -> ρ(p, T, :liquid),
            2.0e-4,
        ),
        group("Mass density", "Gas", "kg/m3", pv, Tv, (p, T) -> ρ(p, T, :vapour), 2.0e-3),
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
            "Liquid",
            "J/(mol K)",
            pl,
            Tl,
            (p, T) -> isobaric_heat_capacity(water, p, T; phase = :liquid),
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
        # a property without a row is left out with a warning
        group("Viscosity", "Liquid", "Pa s", pl[1:5], Tl[1:5], (p, T) -> 1.0e-3, 1.0e-2),
    ]
    data = FitData(groups, ["ref"], UInt8[], :stratified, true, 0, OutlierResult[])
    start = ThermophysicalDB.with_coefficients(ref, zeros(length(ref)))
    fit = @test_logs (:warn, r"left out properties") fit_helmholtz(
        data,
        start,
        water;
        subset = :all,
        ridge = 1.0e-9,
    )
    @test fit isa HelmholtzFit
    @test fit.fluid isa SingleFluid
    @test fit.converged
    @test fit.rank == length(ref)
    @test 1.0 < conditioning(fit) < 1.0e12
    @test length(fit.groups) == 5
    # within the uncertainty of the data: the rms of the deviation is near 1 and the bias near 0
    for g in fit.groups
        @test 0.6 < g.rms < 1.5
        @test abs(g.bias) < 0.3
    end
    # the equation of Clapeyron answers the liquid states of the data region to the uncertainty
    for (T, p) in ((300.0, 1.0e5), (450.0, 2.0e7), (550.0, 6.0e7))
        for f in (Clapeyron.mass_density, speed_of_sound, isobaric_heat_capacity)
            @test f(fit.fluid, p, T; phase = :liquid) ≈ f(water, p, T; phase = :liquid) rtol =
                2.0e-3
        end
    end
    @test occursin("HelmholtzFit(", sprint(show, fit))
    @test occursin("Speed of sound", sprint(show, fit))
    # errors
    # The fitted equation as a pure fluid of a multifluid model (the JSON of CoolProp).
    pure = MultifluidPure("water", fit)
    @test pure.source == "this package, fit_helmholtz"
    @test Clapeyron.eos(SingleFluid(pure.json), 1.0e-3, 400.0) ==
          Clapeyron.eos(fit.fluid, 1.0e-3, 400.0)
    @test_throws ArgumentError fit_helmholtz(data, start, water; subset = :test)
    bad = FitData(
        [
            FitGroup(
                "Mass density",
                "Liquid",
                "kg/m3",
                1.0,
                (:temperature,),
                ([300.0],),
                [1000.0],
                Int32[1],
                (1:1, 2:1, 2:1),
                1.0,
                Float64[],
                [1.0e-3],
            ),
        ],
        ["ref"],
        UInt8[],
        :stratified,
        true,
        0,
        OutlierResult[],
    )
    @test_throws ArgumentError fit_helmholtz(bad, start, water; subset = :all)
end
