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

    # the stagnation of every fit: a cost that has to fall by 99.99 % in one iteration ends it
    stuck = fit_helmholtz(
        data,
        start,
        water;
        ridge = 1.0e-8,
        robust = :none,
        stagnation = (window = 1, tolerance = 0.9999),
    )
    @test stuck.stop === :stagnation && stuck.iterations < fit.iterations

    # `weights = :uncertainty` is the 1/u² that the rows already have: it is not applied twice
    uneven = copy(groups)
    u = [isodd(i) ? 2.0e-4 : 2.0e-3 for i in eachindex(groups[1].y)]
    remade(g, weights) = FitGroup(
        g.property,
        g.phase,
        g.unit,
        g.to_si,
        g.args,
        g.conditions,
        g.y,
        g.reference,
        g.ranges,
        g.scale,
        weights,
        u,
    )
    pack(gs) = FitData(gs, ["ref"], UInt8[], :stratified, true, 0, OutlierResult[])
    w = (1 ./ u .^ 2) ./ (sum(1 ./ u .^ 2) / length(u))
    uneven[1] = remade(groups[1], Float64[])
    plain = fit_helmholtz(pack(copy(uneven)), start, water; ridge = 1.0e-8, robust = :none)
    uneven[1] = remade(groups[1], w)
    again = fit_helmholtz(pack(uneven), start, water; ridge = 1.0e-8, robust = :none)
    @test again.terms.n == plain.terms.n
    @test isempty(plain.balance)

    # the balance: a property that the equation misses by much more than its uncertainty counts less
    biased = copy(groups)
    g = groups[2]
    biased[2] = FitGroup(
        g.property,
        g.phase,
        g.unit,
        g.to_si,
        g.args,
        g.conditions,
        g.y .* (1 .+ 0.05 .* sin.(1:length(g.y))),
        g.reference,
        g.ranges,
        g.scale,
        Float64[],
        g.uncertainty,
    )
    settings = (; ridge = 1.0e-8, robust = :none)
    alone = fit_helmholtz(pack(biased), start, water; settings...)
    balanced = fit_helmholtz(
        pack(biased),
        start,
        water;
        settings...,
        balance = :auto,
        balance_rounds = 2,
    )
    rows = balance_report(balanced)
    @test length(rows) == 3 * 3 && balanced.options.balance.balance === :auto
    @test all(r -> r.weight == 1 && isnan(r.sigma_model), rows[1:3])
    last_weights = [r.weight for r in rows if r.round == 2]
    @test argmin(last_weights) == 2 && last_weights[2] < 0.05 && last_weights[1] > 0.1
    rms(f, k) = f.groups[k].rms
    @test rms(balanced, 1) < rms(alone, 1)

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
    @test all(r -> r.region === :all, unc.rows)      # no point of the data is marked as near critical
    @test occursin("expanded uncertainty", table_string(unc))
    @test occursin("[%]", table_string(unc))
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

    # optimality of the converged fit: a small normalized gradient
    @test isfinite(fit.optimality.gradient) && fit.optimality.gradient < 0.05

    # refinement of the exponents (bank) and of the continuous parameters (derivative-free polish): never worse. Only
    # one family is free in each case, started from the reference coefficients, to keep the trial fits few and well posed.
    best_validation(f) = minimum(f.validation)
    bank = fit_helmholtz(
        data,
        ref,
        water;
        ridge = 1.0e-8,
        robust = :none,
        keep_best = :validation,
        fixed = [:exponential, :gaussian, :nonanalytic],
    )
    banked = fit_helmholtz(
        data,
        ref,
        water;
        ridge = 1.0e-8,
        robust = :none,
        keep_best = :validation,
        fixed = [:exponential, :gaussian, :nonanalytic],
        bank = true,
        candidates = 2,
        sweeps = 1,
    )
    @test best_validation(banked) <= best_validation(bank) * (1 + 1.0e-9)
    gauss = fit_helmholtz(
        data,
        ref,
        water;
        ridge = 1.0e-8,
        robust = :none,
        keep_best = :validation,
        fixed = [:polynomial, :exponential, :nonanalytic],
    )
    polished = refine_helmholtz(
        gauss,
        data;
        options = update_options(
            gauss.options;
            polish = true,
            polish_parameters = :gaussian,
            polish_iterations = 2,
        ),
    )
    @test best_validation(polished) <= best_validation(gauss) * (1 + 1.0e-9)

    # a start that violates the constraints: the critical point and the stability imposed on a fit made without them. The
    # first step moves the equation to the feasible set, and the line search then compares feasible iterates.
    crit = (T = 647.096, p = 22.064e6, rho_mass = 322.0)
    warm = fit_helmholtz(
        data,
        fit.terms,
        water;
        ridge = 1.0e-8,
        robust = :none,
        critical = crit,
        critical_point = true,
        stability = true,
    )
    @test maximum(abs.(warm.terms.n .- fit.terms.n)) > 0
    Mw = Clapeyron.molecular_weight(warm.fluid)
    pressure_at(rho) = Clapeyron.pressure(warm.fluid, Mw / rho, 647.096)
    h = 1.0e-3
    @test abs(pressure_at(322.0) - 22.064e6) < 1.0e-4 * 22.064e6                       # p(Tc, rhoc) = pc
    @test abs((pressure_at(322.0 * (1 + h)) - pressure_at(322.0 * (1 - h))) / (2h)) <
          1.0e-4 * 22.064e6   # (dp/drho)_T = 0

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
    @test_throws ArgumentError fit_helmholtz(
        nodata,
        start,
        water;
        ridge = 1.0e-8,
        robust = :none,
        bank = true,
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

@testitem "RefinementOptions: validation, flat keywords and TOML" begin
    using ThermophysicalDB
    r = RefinementOptions()
    @test !r.bank && !r.polish && r.polish_parameters === :both
    @test_throws ArgumentError RefinementOptions(candidates = 0)
    @test_throws ArgumentError RefinementOptions(poly_t = Float64[])
    @test_throws ArgumentError RefinementOptions(polish_parameters = :x)
    o = update_options(
        HelmholtzOptions();
        bank = true,
        polish = true,
        exp_l = [2.0, 1.0, 1.0],
    )
    @test o.refinement.bank && o.refinement.polish && o.refinement.exp_l == [1.0, 2.0]
    path = tempname() * ".toml"
    write_options(path, o)
    @test read_options(HelmholtzOptions, path) == o
end

@testitem "helmholtz_optimality: gradient and multipliers of a linear least squares" begin
    using ThermophysicalDB, Random, LinearAlgebra
    rng = Random.MersenneTwister(4)
    m, N = 120, 5
    J = randn(rng, m, N)
    w = fill(10.0, m)
    y = J * [1.0, -1.0, 0.5, 2.0, 0.0] .+ 0.05 .* randn(rng, m)
    n = J \ y
    r = y .- J * n
    o = helmholtz_optimality(J, r, w)
    @test o.gradient < 1.0e-10 && isempty(o.multipliers)          # the least-squares solution: gradient zero
    # one equality that the unconstrained minimum does not satisfy: the projected gradient is zero, the multiplier is not
    cons = ThermophysicalDB.LinearConstraints([1.0 0.0 0.0 0.0 0.0], [0.0])
    nc = copy(n)
    d = Symbol[]
    # the constrained minimum: set n1 = 0 and solve for the rest
    nr = J[:, 2:end] \ y
    nc = [0.0; nr]
    rc = y .- J * nc
    oc = helmholtz_optimality(J, rc, w; equalities = cons)
    @test oc.gradient < 1.0e-10 &&
          length(oc.multipliers) == 1 &&
          abs(oc.multipliers[1]) > 1.0e-6
    # a point that is not a minimum has a gradient
    @test helmholtz_optimality(J, y .- J * (n .+ 0.3), w).gradient > 1.0e-3
end

@testitem "constraint_violation: equalities, inequalities and no constraints" begin
    using ThermophysicalDB
    using ThermophysicalDB: LinearConstraints, constraint_violation
    eq = LinearConstraints([1.0 1.0 0.0], [2.0])
    ineq = LinearConstraints([0.0 1.0 1.0], [1.0])
    @test constraint_violation([1.0, 1.0, 5.0], eq, ineq) == 0                 # both satisfied
    @test constraint_violation([1.0, 1.5, 5.0], eq, ineq) > 0.1                # the equality is violated
    @test constraint_violation([1.0, 1.0, -5.0], eq, ineq) > 0.5               # the inequality is violated
    @test constraint_violation([1.0, 1.0, 0.0], eq, ineq) == 0                 # on the boundary
    @test constraint_violation([1.0, 1.0, 5.0], nothing, nothing) == 0
end
