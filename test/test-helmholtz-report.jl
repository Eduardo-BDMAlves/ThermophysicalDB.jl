@testitem "fit_report of a HelmholtzFit: subsets, regions and options" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, Random, Tables
    using ThermophysicalDB: FitGroup, FitData, OutlierResult
    rng = Random.MersenneTwister(31)
    water = SingleFluid("water")
    ref = HelmholtzTerms(water)
    MW = water.properties.Mw / 1000
    sat(T) = Clapeyron.saturation_pressure(water, T)
    # the points of every group in random order, the first 70 % to train, 15 % to validate and 15 % to test
    function group(name, phase, args, conds, f, urel)
        y = [f(c...) for c in zip(conds...)]
        y = y .* (1 .+ urel / 2 .* randn(rng, length(y)))
        n = length(y)
        a, b = round(Int, 0.7n), round(Int, 0.85n)
        return FitGroup(
            name,
            phase,
            "SI",
            1.0,
            args,
            conds,
            y,
            fill(Int32(1), n),
            (1:a, (a+1):b, (b+1):n),
            1.0,
            Float64[],
            fill(urel, n),
        )
    end
    pt = (:pressure, :temperature)
    nl, nv = 600, 150
    Tl = 280 .+ 320 .* rand(rng, nl)
    pl = max.(10 .^ (5 .+ 3 .* rand(rng, nl)), [1.2 * sat(T)[1] for T in Tl])
    Tv = 400 .+ 300 .* rand(rng, nv)
    pv = [0.05 * sat(min(T, 640.0))[1] * (1 + 9 * rand(rng)) for T in Tv]
    Ts = 290 .+ 340 .* rand(rng, 60)
    groups = [
        group(
            "Mass density",
            "Liquid",
            pt,
            (pl, Tl),
            (p, T) -> Clapeyron.mass_density(water, p, T; phase = :liquid),
            2.0e-4,
        ),
        group(
            "Mass density",
            "Gas",
            pt,
            (pv, Tv),
            (p, T) -> Clapeyron.mass_density(water, p, T; phase = :vapour),
            2.0e-3,
        ),
        group(
            "Molar heat capacity at constant volume",
            "Liquid",
            pt,
            (pl, Tl),
            (p, T) -> isochoric_heat_capacity(water, p, T; phase = :liquid),
            2.0e-3,
        ),
        group(
            "Vapor or sublimation pressure",
            "Liquid + Vapor (saturated)",
            (:temperature,),
            (Ts,),
            T -> sat(T)[1],
            1.0e-3,
        ),
        group(
            "Mass density",
            "Liquid",
            pt,
            (fill(NaN, 60), Ts),
            (p, T) -> MW / sat(T)[2],
            3.0e-4,
        ),
        group(
            "Isothermal compressibility",
            "Liquid",
            pt,
            (pl, Tl),
            (p, T) ->
                Clapeyron.isothermal_compressibility(water, p, T; phase = :liquid),
            1.0e-3,
        ),
    ]
    data = FitData(groups, ["ref"], UInt8[], :stratified, true, 0, OutlierResult[])
    @test ThermophysicalDB.npoints(data, :train) >
          ThermophysicalDB.npoints(data, :validation) >
          0 && ThermophysicalDB.npoints(data, :test) > 0
    start = ThermophysicalDB.with_coefficients(ref, zeros(length(ref)))
    fit = fit_helmholtz(data, start, water; ridge = 1.0e-8, robust = :none)
    @test fit isa HelmholtzFit && fit.converged
    @test fit.options.solver.ridge == 1.0e-8 && fit.options.robust.loss === :none      # the options travel with the fit
    # the fit used the training points only
    all_rows =
        fit_helmholtz(data, start, water; subset = :all, ridge = 1.0e-8, robust = :none).rows
    @test fit.rows < all_rows

    rep = fit_report(fit, data)
    @test rep isa HelmholtzReport
    st = rep.statistics
    @test Set(r.subset for r in st) == Set([:train, :validation, :test])
    cells(sub, ig, region = :all) =
        filter(r -> r.subset === sub && r.group == ig && r.region === region, st.rows)
    # density of the liquid: log deviation in percent, small in the three subsets (the model is IAPWS-95 itself)
    for sub in (:train, :validation, :test)
        c = only(cells(sub, 1))
        @test c.deviation === :log && c.unit == "%"
        @test c.n > 0 && c.mean_abs < 0.05
        @test c.mean_abs <= c.rms <= c.max_abs
        @test c.median_abs <= c.tail_abs <= c.max_abs
    end
    # regions: cold, high-pressure liquid is compressed liquid; saturation data have their own region
    regions = Set(r.region for r in st)
    @test :compressed_liquid in regions && :saturation in regions && :all in regions
    @test :vapor in regions || :gas in regions
    liquid = only(cells(:train, 1, :compressed_liquid))
    @test liquid.n > 100 && liquid.mean_abs < 0.05
    @test sum(
        r.n for r in st if r.subset === :train && r.group == 1 && r.region !== :all
    ) == only(cells(:train, 1)).n
    # the saturated densities (no pressure) are evaluated at the saturation pressure of the equation, not lost
    sd = only(cells(:train, 5, :saturation))
    @test sd.missing == 0 && sd.mean_abs < 0.05
    # cells with few points are marked
    @test any(r.few for r in st) ||
          all(r.n >= rep.statistics.options.min_points for r in st)
    # options: one subset, no regions, a forced deviation
    only_test = fit_report(
        fit,
        data;
        options = ReportOptions(
            subsets = [:test],
            by_region = false,
            deviation = :relative,
        ),
    )
    @test Set(r.subset for r in only_test.statistics) == Set([:test]) &&
          all(r.region === :all for r in only_test.statistics)
    @test all(r.deviation === :relative for r in only_test.statistics)
    # the structure and the printed forms
    @test rep.structure.terms == length(fit.terms) && rep.structure.converged
    txt = sprint(show, MIME("text/plain"), rep)
    @test occursin("compressed_liquid", txt) &&
          occursin("subset: test", txt) &&
          occursin("Helmholtz equation", txt)
    @test occursin("tabular", table_string(rep; backend = :latex)) ||
          occursin("\\begin", table_string(rep; backend = :latex))
    @test !isempty(table_string(rep; subset = :validation))
    # Tables.jl
    @test Tables.istable(rep) && length(Tables.rowtable(rep)) == length(st)
end
