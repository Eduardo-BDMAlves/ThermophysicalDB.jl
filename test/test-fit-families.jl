@testitem "weighted_mean: the mean of the critical points by their uncertainties" tags =
    [:unit] begin
    using ThermophysicalDB
    # Two points that agree: the mean is the weighted one and the uncertainty the internal one.
    v = weighted_mean([512.6, 512.7], [0.1, 0.1])
    @test v.value ≈ 512.65
    @test v.uncertainty ≈ 0.1 / sqrt(2)
    @test v.n == 2 && v.n_weighted == 2
    # The point with the smaller uncertainty dominates (1/u²).
    w = weighted_mean([512.0, 513.0], [0.01, 1.0])
    @test w.value ≈ 512.0 atol = 1.0e-3
    # Points that disagree by more than they say widen the uncertainty (Birge ratio above 1).
    d = weighted_mean([512.0, 514.0], [0.1, 0.1])
    @test d.birge > 1
    @test d.uncertainty ≈ 0.1 / sqrt(2) * d.birge
    # A point without uncertainty takes the median relative one (default), or is left out.
    m = weighted_mean([512.0, 513.0, 514.0], [0.1, NaN, 0.1])
    @test m.n == 3 && m.n_weighted == 2
    @test weighted_mean(
        [512.0, 513.0, 514.0],
        [0.1, NaN, 0.1];
        missing_uncertainty = :drop,
    ).n == 2
    # Without any uncertainty the mean is the plain one.
    p = weighted_mean([1.0, 2.0], [NaN, NaN])
    @test p.value == 1.5 && p.n_weighted == 0
    @test_throws ArgumentError weighted_mean(
        [1.0, 2.0],
        [0.1, NaN];
        missing_uncertainty = :bad,
    )
    @test_throws DimensionMismatch weighted_mean([1.0, 2.0], [0.1])
end

@testitem "critical_constants: from the points of a database, in SI" tags = [:unit] begin
    using ThermophysicalDB
    meoh = "OKKJLVBELUTLKV-UHFFFAOYSA-N"
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    for i = 1:3
        r = add_reference!(
            db;
            database = "lit",
            doi = "10.1/k$i",
            authors = ["K$i, K."],
            year = 2000 + i,
            title = "k$i",
        )
        e = add_experiment!(r; components = [meoh])
        add_measurement!(
            e;
            property = "Critical temperature",
            unit = "K",
            value = 512.6 + 0.05i,
            unc = 0.1i,
            unc_k = 2.0,
        )
        add_measurement!(
            e;
            property = "Critical pressure",
            unit = "kPa",
            value = 8100.0 + 20i,
            unc = 30.0,
            unc_k = 2.0,
        )
    end
    c = critical_constants(points(db; component = meoh, exact = true))
    @test c.temperature.n == 3
    @test 512.6 < c.temperature.value < 512.8
    # The pressure is in Pa: kPa times 1000.
    @test c.pressure.value ≈ 8.14e6 rtol = 1.0e-3
    @test c.density === nothing
    @test occursin("Tc", sprint(show, MIME"text/plain"(), c))
end

@testitem "default_parameters and the parameters of a submodel in ClapeyronModel" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, ForwardDiff
    critical = ThermophysicalDB.CriticalConstants(
        ThermophysicalDB.CriticalValue(512.7, 0.05, 3, 3, 1.0),
        ThermophysicalDB.CriticalValue(8.1e6, 1.0e4, 3, 3, 1.0),
        nothing,
    )
    saft = ClapeyronModel(PCSAFT, ["methanol"]; molar_mass = :clapeyron)
    dp = default_parameters(saft; critical)
    @test keys(dp.parameters) == (:segment, :sigma, :epsilon, :epsilon_assoc, :bondvol)
    @test dp.parameters.sigma[1] ≈ 3.23 rtol = 0.01          # angstrom
    @test isempty(dp.fixed)
    # A substance that does not associate has no association parameters.
    @test !(
        :epsilon_assoc in keys(
            default_parameters(
                ClapeyronModel(PCSAFT, ["toluene"]; molar_mass = :clapeyron),
            ).parameters,
        )
    )
    cpa = ClapeyronModel(CPA, ["methanol"]; molar_mass = :clapeyron)
    dc = default_parameters(cpa; critical)
    @test dc.parameters.Tc[1] == 512.7 && dc.fixed == (:Tc,)
    cubic = ClapeyronModel(
        PR,
        ["methanol"];
        molar_mass = :clapeyron,
        translation = PenelouxTranslation,
    )
    dq = default_parameters(cubic; critical)
    @test dq.parameters.Tc[1] == 512.7 && dq.parameters.Pc[1] == 8.1e6
    @test dq.fixed == (:Tc, :Pc)
    @test keys(dq.parameters) == (:Tc, :Pc, :acentricfactor, :Vc)
    @test keys(default_parameters(cubic; critical, free_critical = true).parameters) ==
          keys(dq.parameters)
    @test default_parameters(cubic; critical, free_critical = true).fixed == ()
    # The acentric factor and the critical volume of the translation sit in submodels: the
    # recipe sets them itself, and the density follows.
    stub = FunctionModel("Mass density" => ((P, T) -> 0.0))
    data = ThermophysicalDB.FitData(
        ThermophysicalDB.FitGroup[],
        String[],
        UInt8[],
        :point,
        true,
        0,
    )
    problem = FitProblem(data, cubic, dq.parameters; fixed = dq.fixed)
    # the parameters of the cubic and of its submodels carry dual numbers in the twins of the
    # extension, since Clapeyron fixes them to `Float64`
    @test ThermophysicalDB.differentiation_hint(problem.build) === :forward
    θ0 = ThermophysicalDB.free_initial(problem.space)
    ρ(θ) = Clapeyron.mass_density(
        ThermophysicalDB.build_model(problem, θ).model,
        101325.0,
        300.0;
        phase = :liquid,
    )
    changed = ρ([0.3, θ0[2]])
    @test changed != ρ(θ0)
    @test ρ([θ0[1], 1.2θ0[2]]) != ρ(θ0)
    # the derivatives of the density in the acentric factor and the critical volume, by AD
    # through the twins; the value is that of the numbers
    g = ForwardDiff.gradient(ρ, θ0)
    @test all(isfinite, g) && all(!iszero, g)
    value = Ref(0.0)
    ForwardDiff.gradient(θ -> (y = ρ(θ); value[] = ForwardDiff.value(y); y), θ0)
    @test value[] == ρ(θ0)
    # CPA (fixed `Float64` in Clapeyron, so in twins) and PC-SAFT (its own types) carry them.
    @test ThermophysicalDB.differentiation_hint(
        FitProblem(data, cpa, dc.parameters; fixed = dc.fixed).build,
    ) === :forward
    @test ThermophysicalDB.differentiation_hint(
        FitProblem(data, saft, dp.parameters).build,
    ) === :forward
end

@testitem "ClapeyronModel: a solver that fails at some parameters gives NaN, not an error" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    ext = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    model = ClapeyronModel(SAFTVRMie, ["methanol"]; molar_mass = :clapeyron)
    # above the critical temperature there is no saturation: a value or NaN, never an error
    out = zeros(2)
    ThermophysicalDB.evaluate!(
        out,
        model,
        "Vapor or sublimation pressure",
        ([400.0, 900.0],),
    )
    @test isfinite(out[1]) && out[1] > 0
    # what the loop does with the failures of the solver
    failing(m, T) = T > 500 ? error("not converged") : 1.0
    out = zeros(2)
    ext.evaluate_loop!(out, failing, model.model, false, :stable, ([400.0, 600.0],))
    @test out[1] == 1.0 && isnan(out[2])
    # a mistake of the call is not hidden
    wrong(m, T) = sin(m, T)
    @test_throws MethodError ext.evaluate_loop!(
        zeros(1),
        wrong,
        model.model,
        false,
        :stable,
        ([400.0],),
    )
    # the bug of Clapeyron 0.6.29 (`x0_sat_pure_crit(model)` has no method) is a failure of the solver
    err = try
        Clapeyron.x0_sat_pure(model.model, 400.0, Clapeyron.crit_pure(model.model))
        nothing
    catch e
        e
    end
    err === nothing || @test ext.numerical_failure(err)
end

@testitem "compare_fits: the same data, a table by model and by property" setup =
    [HistoryFixture] tags = [:unit] begin
    using ThermophysicalDB, Optimization, OptimizationOptimJL, ForwardDiff
    db = HistoryFixture.history_db()
    stub = HistoryFixture.build((a = 900.0, b = 0.3, c = 1.1))
    data = fit_data(
        points(db; component = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", exact = true),
        stub;
        property = ["Mass density", "Viscosity"],
        split = (0.6, 0.2, 0.2),
    )
    function build_two(p)
        return FunctionModel(
            "Mass density" => ((P, T) -> p.a - p.b * T),
            "Viscosity" => ((P, T) -> 1.0e-3 * (p.a - p.b * T)),
        )
    end
    full = FitProblem(data, HistoryFixture.build, HistoryFixture.space())
    small = FitProblem(
        data,
        build_two,
        ParameterSpace(a = (900.0, 500.0, 1500.0), b = (0.3, 0.0, 2.0)),
    )
    c = compare_fits(
        ["three parameters" => full, "two parameters" => small];
        optimizer = OptimizationOptimJL.LBFGS(),
        history = :none,
    )
    @test c.names == ["three parameters", "two parameters"]
    @test [s.nparams for s in c.summary] == [3, 2]
    @test all(s -> isfinite(s.rms_train) && isfinite(s.aic) && isfinite(s.bic), c.summary)
    # BIC spends more on the extra parameter than AIC does for 84 points or fewer.
    s = c.summary[1]
    @test s.bic - s.aic ≈ s.nparams * (log(ThermophysicalDB.npoints(data, :train)) - 2)
    @test length(c.properties) == 4          # two models, two properties
    @test length(fitted_models(c)) == 2 && fitted_names(c) == c.names
    @test occursin("Comparison of 2 models", sprint(show, MIME"text/plain"(), c))
    # Different data are not a comparison.
    other = fit_data(
        points(db; component = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", exact = true),
        stub;
        property = ["Mass density"],
        split = nothing,
    )
    @test_throws ArgumentError compare_fits([
        "a" => full,
        "b" => FitProblem(other, build_two, ParameterSpace(a = (900.0, 500.0, 1500.0))),
    ])
    # A fit that throws does not stop the others.
    broken = FitProblem(data, p -> error("no model"), HistoryFixture.space())
    f = compare_fits(
        ["good" => full, "broken" => broken];
        optimizer = OptimizationOptimJL.LBFGS(),
        history = :none,
    )
    @test f.summary[2].retcode === :Failed &&
          !isempty(f.errors[2]) &&
          f.results[2] === nothing
    @test length(fitted_models(f)) == 1
end
