@testitem "SelectionOptions: validation, early stopping and structure selection" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, Random, LinearAlgebra
    using ThermophysicalDB: FitGroup, FitData, OutlierResult
    @test SelectionOptions().structure === :none
    @test_throws ArgumentError SelectionOptions(keep_best = :other)
    @test_throws ArgumentError SelectionOptions(monitor = false, patience = 3)
    @test_throws ArgumentError SelectionOptions(drop_fraction = 1.5)
    o = update_options(HelmholtzOptions(); patience = 4, structure = :backward)
    @test o.selection.patience == 4 && o.selection.structure === :backward

    rng = Random.MersenneTwister(5)
    water = SingleFluid("water")
    ref = HelmholtzTerms(water)
    sat(T) = Clapeyron.saturation_pressure(water, T)
    function group(name, phase, conds, f, urel)
        y = [f(c...) for c in zip(conds...)]
        y = y .* (1 .+ urel / 2 .* randn(rng, length(y)))
        n = length(y)
        a, b = round(Int, 0.7n), round(Int, 0.85n)
        return FitGroup(
            name,
            phase,
            "SI",
            1.0,
            (:pressure, :temperature),
            conds,
            y,
            fill(Int32(1), n),
            (1:a, (a+1):b, (b+1):n),
            1.0,
            Float64[],
            fill(urel, n),
        )
    end
    n = 400
    Tl = 280 .+ 320 .* rand(rng, n)
    pl = max.(10 .^ (5 .+ 3 .* rand(rng, n)), [1.2 * sat(T)[1] for T in Tl])
    groups = [
        group(
            "Mass density",
            "Liquid",
            (pl, Tl),
            (p, T) -> Clapeyron.mass_density(water, p, T; phase = :liquid),
            2.0e-4,
        ),
        group(
            "Molar heat capacity at constant volume",
            "Liquid",
            (pl, Tl),
            (p, T) -> isochoric_heat_capacity(water, p, T; phase = :liquid),
            2.0e-3,
        ),
        group(
            "Isothermal compressibility",
            "Liquid",
            (pl, Tl),
            (p, T) ->
                Clapeyron.isothermal_compressibility(water, p, T; phase = :liquid),
            1.0e-3,
        ),
    ]
    data = FitData(groups, ["ref"], UInt8[], :stratified, true, 0, OutlierResult[])
    start = ThermophysicalDB.with_coefficients(ref, zeros(length(ref)))

    fit = fit_helmholtz(
        data,
        start,
        water;
        ridge = 1.0e-8,
        robust = :none,
        keep_best = :validation,
    )
    @test fit.converged && fit.stop === :converged
    @test !isempty(fit.validation) && all(isfinite, fit.validation)
    @test length(fit.importance) == length(ref) && all(>=(0), fit.importance)
    @test isempty(fit.selection)

    # without monitoring there is no validation history
    quiet =
        fit_helmholtz(data, start, water; ridge = 1.0e-8, robust = :none, monitor = false)
    @test isempty(quiet.validation)

    # patience: stops before the iterations end when the validation cost does not improve
    early = fit_helmholtz(data, start, water; ridge = 1.0e-8, robust = :none, patience = 1)
    @test early.iterations <= fit.iterations

    # backward elimination of terms
    sel = fit_helmholtz(
        data,
        start,
        water;
        ridge = 1.0e-8,
        robust = :none,
        structure = :backward,
        min_terms = 30,
        drop_fraction = 0.25,
        structure_tolerance = 0.5,
    )
    @test length(sel.selection) >= 2
    @test count(r -> r.selected, sel.selection) == 1
    chosen = only(filter(r -> r.selected, sel.selection))
    @test chosen.terms == count(!iszero, sel.terms.n)
    @test chosen.terms <= sel.selection[1].terms
    @test issorted([r.terms for r in sel.selection]; rev = true)

    # uncertainty by region from the covariance of the coefficients
    @test size(fit.covariance, 1) == length(ref) && fit.s2 > 0
    @test issymmetric(fit.covariance) ||
          isapprox(fit.covariance, fit.covariance'; rtol = 1.0e-8)
    unc = fit_uncertainty(fit, data)
    @test unc isa FitUncertainty && !isempty(unc.rows)
    dens = only(filter(r -> r.property == "Mass density" && r.region === :all, unc.rows))
    @test dens.unit == "%" && 0 < dens.mean <= dens.max && dens.mean < 5
    @test any(r -> r.region === :compressed_liquid, unc.rows)
    @test occursin("expanded uncertainty", table_string(unc))
    rep = fit_report(fit, data)
    @test rep.uncertainty isa FitUncertainty
    @test fit_report(fit, data; options = ReportOptions(uncertainty = false)).uncertainty ===
          nothing

    # stability: the best step of the line search, perturbed restarts and no adaptive ridge
    best = fit_helmholtz(
        data,
        start,
        water;
        ridge = 1.0e-8,
        robust = :none,
        line_search = :best,
    )
    @test best.converged
    multi = fit_helmholtz(
        data,
        start,
        water;
        ridge = 1.0e-8,
        robust = :none,
        perturbations = 2,
        perturbation_scale = 1.0e-3,
    )
    @test multi.converged && multi.validation[end] <= fit.validation[end] * (1 + 1.0e-6)
    @test fit_helmholtz(
        data,
        start,
        water;
        ridge = 1.0e-8,
        robust = :none,
        line_search = :none,
        adaptive_ridge = false,
        studentize = false,
        freeze_after = 0,
    ).converged

    # the selection needs validation points
    nodata = FitData(
        [
            FitGroup(
                g.property,
                g.phase,
                g.unit,
                g.to_si,
                g.args,
                g.conditions,
                g.y,
                g.reference,
                (1:length(g.y), 1:0, 1:0),
                g.scale,
                g.weights,
                g.uncertainty,
            ) for g in groups
        ],
        ["ref"],
        UInt8[],
        :stratified,
        true,
        0,
        OutlierResult[],
    )
    @test_throws ArgumentError fit_helmholtz(
        nodata,
        start,
        water;
        ridge = 1.0e-8,
        robust = :none,
        structure = :backward,
    )
end

@testitem "helmholtz_covariance: recovery of the covariance of a linear fit and constraints" begin
    using ThermophysicalDB, Random, LinearAlgebra
    rng = Random.MersenneTwister(2)
    m, N = 200, 4
    J = randn(rng, m, N)
    n0 = [1.0, -2.0, 0.5, 3.0]
    w = fill(1 / 0.1, m)
    y = J * n0 .+ 0.1 .* randn(rng, m)
    nhat = J \ y
    r = y .- J * nhat
    c = helmholtz_covariance(J, r, w)
    expected = 0.1^2 .* inv(J' * J)
    @test isapprox(c.covariance, expected; rtol = 0.2)       # s2 ~ 1 (the sample estimate of the noise)
    @test c.rank == N && c.dof == m - N && 0.7 < c.s2 < 1.3
    # an equality constraint (n1 + n2 = const) removes that direction
    cons = ThermophysicalDB.LinearConstraints([1.0 1.0 0.0 0.0], [0.0])
    cc = helmholtz_covariance(J, r, w; equalities = cons)
    @test abs(dot([1.0, 1.0, 0.0, 0.0], cc.covariance * [1.0, 1.0, 0.0, 0.0])) < 1.0e-12
    # a fixed coefficient has no variance
    cf = helmholtz_covariance(J, r, w; free = [true, true, false, true])
    @test all(iszero, cf.covariance[3, :]) && all(iszero, cf.covariance[:, 3])
end

@testitem "GlobalizationOptions: validation, flat keywords and TOML" begin
    using ThermophysicalDB
    g = GlobalizationOptions()
    @test g.line_search === :first &&
          g.adaptive_ridge &&
          g.studentize &&
          g.perturbations == 0
    @test_throws ArgumentError GlobalizationOptions(line_search = :wild)
    @test_throws ArgumentError GlobalizationOptions(ridge_up = 0.5)
    @test_throws ArgumentError GlobalizationOptions(ridge_down = 2.0)
    @test_throws ArgumentError GlobalizationOptions(perturbation_scale = 0.0)
    o = update_options(
        HelmholtzOptions();
        line_search = :best,
        perturbations = 3,
        studentize = false,
    )
    @test o.globalization.line_search === :best &&
          o.globalization.perturbations == 3 &&
          !o.globalization.studentize
    path = tempname() * ".toml"
    write_options(path, o)
    @test read_options(HelmholtzOptions, path) == o
end
