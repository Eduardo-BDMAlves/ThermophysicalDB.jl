@testmodule TaitFixture begin
    using ThermophysicalDB

    # An invented liquid. Tammann-Tait: rho(T, p) = rho0(T) / (1 - C ln((B(T) + p) / (B(T) + p0))), with
    # rho0 and B quadratic in T - 300 K, in SI (p in pascal, B in megapascal for the numbers).
    const TRUTH = (
        a0 = 900.0,
        a1 = -0.8,
        a2 = -1.0e-3,
        b0 = 95.0,
        b1 = -0.55,
        b2 = 3.0e-4,
        c = 0.0894,
    )

    function tait(P, T, q)
        t = T - 300.0
        rho0 = q.a0 + q.a1 * t + q.a2 * t^2
        B = q.b0 + q.b1 * t + q.b2 * t^2
        return rho0 / (1 - q.c * log((B + P / 1.0e6) / (B + 0.1)))
    end

    function tait_db()
        db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
        add_database!(db, "lit"; kind = :literature, dir = mktempdir())
        for i = 1:2
            r = add_reference!(
                db;
                database = "lit",
                doi = "10.1/t$i",
                authors = ["A$i, A."],
                year = 2000 + i,
                title = "t$i",
            )
            e = add_experiment!(r; components = ["LFQSCWFLJHTTHZ-UHFFFAOYSA-N"])
            for T = 300.0:20.0:380.0, pMPa in (0.1, 20.0, 60.0)
                add_measurement!(
                    e;
                    property = "Mass density",
                    unit = "kg/m3",
                    value = tait(pMPa * 1.0e6, T, TRUTH),
                    temperature = T,
                    pressure = pMPa * 1000.0,
                    phase = "Liquid",
                )
            end
        end
        return db
    end

    build(p) = FunctionModel("Mass density" => ((P, T) -> tait(P, T, p)))

    space() = ParameterSpace(
        a0 = (850.0, 700.0, 1100.0),
        a1 = (-0.5, -2.0, 0.0),
        a2 = (0.0, -0.01, 0.01),
        b0 = (80.0, 10.0, 300.0),
        b1 = (-0.3, -2.0, 0.0),
        b2 = (0.0, -0.01, 0.01),
        c = (0.1, 0.01, 0.3),
    )
end

@testitem "fit_parameters: a Tammann-Tait fit with LBFGS and automatic differentiation" setup =
    [TaitFixture] tags = [:unit] begin
    using ThermophysicalDB, Optimization, OptimizationOptimJL, ForwardDiff
    db = TaitFixture.tait_db()
    data = fit_data(points(db), TaitFixture.build(TaitFixture.TRUTH); split = nothing)
    prob = FitProblem(data, TaitFixture.build, TaitFixture.space())
    # The gradient through the objective with dual numbers agrees with the exact one at the truth.
    θ_true = collect(values(TaitFixture.TRUTH))
    @test objective(prob, θ_true) < 1.0e-20
    g = ForwardDiff.gradient(θ -> objective(prob, θ), free_initial(prob.space))
    @test length(g) == 7 && all(isfinite, g)
    h = 1.0e-6
    θ0 = free_initial(prob.space)
    for i in (1, 4, 7)
        step = h * abs(θ0[i])
        θp = copy(θ0)
        θp[i] += step
        fd = (objective(prob, θp) - objective(prob, θ0)) / step
        @test g[i] ≈ fd rtol = 1.0e-3
    end
    result = fit_parameters(prob; optimizer = OptimizationOptimJL.LBFGS(), maxiters = 500)
    @test result isa FitResult && result.retcode in (:Success, :MaxIters)
    @test result.losses.train < 1.0e-6 && result.losses.validation === nothing
    @test result.parameters.a0 ≈ 900.0 rtol = 1.0e-3
    @test result.parameters.c ≈ 0.0894 rtol = 5.0e-2
    @test occursin("FitResult", sprint(show, MIME("text/plain"), result))
    # The fitted model.
    model = build_model(result)
    @test model_args(model, "Mass density") == (:pressure, :temperature)
    @test evaluate(model, "Mass density", 1.0e7, 320.0) ≈
          TaitFixture.tait(1.0e7, 320.0, TaitFixture.TRUTH) rtol = 1.0e-4
end

@testitem "fit_parameters: derivative-free solver, fixed parameters, errors" setup =
    [TaitFixture] tags = [:unit] begin
    using ThermophysicalDB, Optimization, OptimizationOptimJL
    db = TaitFixture.tait_db()
    truth = TaitFixture.TRUTH
    data = fit_data(points(db), TaitFixture.build(truth); split = (0.7, 0.15, 0.15))
    # Only c and b0 are fitted, the other parameters stay at the truth (fixed).
    space = ParameterSpace(
        a0 = truth.a0,
        a1 = truth.a1,
        a2 = truth.a2,
        b0 = (80.0, 10.0, 300.0),
        b1 = truth.b1,
        b2 = truth.b2,
        c = (0.1, 0.01, 0.3);
        fixed = (:a0, :a1, :a2, :b1, :b2),
    )
    prob = FitProblem(data, TaitFixture.build, space)
    @test free_names(space) == (:b0, :c)
    # Nelder-Mead takes no bounds and no gradient.
    result = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.NelderMead(),
        ad = nothing,
        bounds = false,
        maxiters = 2000,
    )
    @test result.parameters.b0 ≈ 95.0 rtol = 1.0e-3
    @test result.parameters.c ≈ 0.0894 rtol = 1.0e-3
    @test result.parameters.a0 == 900.0           # fixed parameters are untouched
    @test result.losses.train < 1.0e-8 && result.losses.validation < 1.0e-8
    # A start from the result of another fit.
    again = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.NelderMead(),
        ad = nothing,
        bounds = false,
        initial = result.θ,
        maxiters = 50,
    )
    @test again.losses.train <= result.losses.train + 1.0e-12
    # A solver that needs the Hessian gets a second-order type by itself (no warning of Optimization).
    newton = @test_logs min_level = Base.CoreLogging.Warn fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.Newton(),
        bounds = false,
        maxiters = 200,
    )
    @test newton.losses.train < 1.0e-8
    # Errors.
    @test_throws ArgumentError fit_parameters(prob; optimizer = :none)
    @test_throws DimensionMismatch fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.NelderMead(),
        ad = nothing,
        bounds = false,
        initial = [1.0],
    )
end

@testitem "group_report and bound_report: where the loss is and where the parameters stand" setup =
    [TaitFixture] tags = [:unit] begin
    using ThermophysicalDB, Optimization, OptimizationOptimJL, ForwardDiff
    db = TaitFixture.tait_db()
    truth = TaitFixture.TRUTH
    data = fit_data(points(db), TaitFixture.build(truth); split = (0.7, 0.15, 0.15))
    prob = FitProblem(data, TaitFixture.build, TaitFixture.space())
    # At the truth every group has zero deviation.
    report = group_report(prob, collect(values(truth)))
    @test length(report) == 1
    r = only(report)
    @test r.property == "Mass density" && r.phase == "Liquid"
    @test r.n == length(only(data.groups).ranges[1])
    @test r.loss < 1.0e-20 && r.max_abs < 1.0e-9 && r.missing == 0
    # Away from it the bias is signed and the mean absolute deviation is positive.
    shifted = collect(values(truth))
    shifted[1] *= 1.01                  # 1 % more density at the reference temperature
    s = only(group_report(prob, shifted))
    @test s.bias < 0 && s.mean_abs > 0 && s.max_abs >= s.mean_abs
    @test s.loss > r.loss
    # The validation subset is its own set of points; an empty one gives NaN.
    v = only(group_report(prob, shifted; subset = :validation))
    @test v.n == length(only(data.groups).ranges[2])
    empty_data = fit_data(points(db), TaitFixture.build(truth); split = nothing)
    empty_prob = FitProblem(empty_data, TaitFixture.build, TaitFixture.space())
    @test isnan(only(group_report(empty_prob, shifted; subset = :test)).loss)
    # A fit that ends with a parameter at a bound warns, and the report says which one.
    tight = ParameterSpace(
        a0 = (850.0, 700.0, 890.0),         # the truth, 900, is above the upper bound
        a1 = truth.a1,
        a2 = truth.a2,
        b0 = truth.b0,
        b1 = truth.b1,
        b2 = truth.b2,
        c = truth.c;
        fixed = (:a1, :a2, :b0, :b1, :b2, :c),
    )
    tight_prob = FitProblem(data, TaitFixture.build, tight)
    result = @test_logs (:warn, r"a0 \(upper bound") fit_parameters(
        tight_prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 200,
    )
    status = only(bound_report(result))
    @test status.name == :a0 && status.status === :upper
    @test group_report(result) isa Vector
    # No warning when the parameters are inside, or when the bounds are not used.
    free = fit_parameters(
        FitProblem(data, TaitFixture.build, TaitFixture.space());
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 500,
    )
    @test all(r -> r.status === :inside, bound_report(free))
    @test_logs min_level = Base.CoreLogging.Warn fit_parameters(
        tight_prob;
        optimizer = OptimizationOptimJL.NelderMead(),
        ad = nothing,
        bounds = false,
        maxiters = 300,
    )
end
