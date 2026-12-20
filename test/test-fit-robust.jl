@testmodule RobustFixture begin
    using ThermophysicalDB

    # The Tammann-Tait liquid of the tests of the fit, a model of three of its parameters.
    const TRUTH = (; b0 = 95.0, b1 = -0.55, c = 0.0894)
    tait(P, T, q) =
        (900.0 - 0.8 * (T - 300) - 1.0e-3 * (T - 300)^2) / (
            1 -
            q.c *
            log((q.b0 + q.b1 * (T - 300) + P / 1.0e6) / (q.b0 + q.b1 * (T - 300) + 0.1))
        )

    function db()
        d = ThermophysicalDB.Database(ThermophysicalDB.Member[])
        add_database!(d, "lit"; kind = :literature, dir = mktempdir())
        r = add_reference!(
            d;
            database = "lit",
            doi = "10.1/r",
            authors = ["A, A."],
            year = 2001,
            title = "r",
        )
        e = add_experiment!(r; components = ["LFQSCWFLJHTTHZ-UHFFFAOYSA-N"])
        for T = 300.0:20.0:380.0, p in (0.1, 20.0, 60.0)
            add_measurement!(
                e;
                property = "Mass density",
                unit = "kg/m3",
                value = tait(p * 1.0e6, T, TRUTH),
                temperature = T,
                pressure = p * 1000.0,
                phase = "Liquid",
            )
        end
        return d
    end

    build(q) = FunctionModel("Mass density" => ((P, T) -> tait(P, T, q)))
    space(; b0 = 60.0, c = 0.2) =
        ParameterSpace(b0 = (b0, 10.0, 300.0), b1 = (-0.3, -2.0, 0.0), c = (c, 0.01, 0.3))
    data() = fit_data(points(db()), build(TRUTH); split = nothing)
end

@testitem "The default solver: a fit without a solver, and what it did" setup =
    [RobustFixture] tags = [:unit] begin
    using ThermophysicalDB
    F = RobustFixture
    problem = FitProblem(F.data(), F.build, F.space())
    result = fit_parameters(problem)
    @test result.retcode === :Success
    @test result.parameters.c ≈ F.TRUTH.c rtol = 1.0e-4
    @test result.parameters.b0 ≈ F.TRUTH.b0 rtol = 1.0e-3
    s = result.solution
    @test s isa RobustSolution
    @test first(s.stages).method === :lbfgs
    @test any(r -> r.status === :confirmed, s.stages)
    @test all(r -> r.loss <= r.before, s.stages)
    @test occursin("stages", repr(MIME("text/plain"), s))
    # the stages of the history are marked
    @test any(e -> e.kind === :switch, result.history.events)
    # the options of a given solver are refused with it
    @test_throws ArgumentError fit_parameters(problem; fallback = :x)
    @test_throws ArgumentError fit_parameters(problem; optimizer = :fast)
    @test_throws ArgumentError fit_parameters(problem; global_search = :sometimes)
end

@testitem "The default solver recovers: no dual numbers, no values at the start, many minima" setup =
    [RobustFixture] tags = [:unit] begin
    using ThermophysicalDB
    F = RobustFixture
    data = F.data()
    # a model that cannot carry dual numbers: the solver without derivatives takes over
    struct Plain
        b0::Float64
        b1::Float64
        c::Float64
    end
    plain(q) = (p = Plain(q.b0, q.b1, q.c); F.build((; b0 = p.b0, b1 = p.b1, c = p.c)))
    r = fit_parameters(FitProblem(data, plain, F.space()))
    @test first(r.solution.stages).status === :failed
    @test r.losses.train <
          1.0e-3 * objective(FitProblem(data, plain, F.space()), [60.0, -0.3, 0.2])
    # a model without values where the fit starts (NaN or an error of its equations)
    holes(q) = FunctionModel(
        "Mass density" => ((P, T) -> q.c < 0.06 ? oftype(q.c, NaN) : F.tait(P, T, q)),
    )
    fails(q) = q.c < 0.06 ? throw(DomainError(q.c)) : F.build(q)
    for build in (holes, fails)
        r = fit_parameters(FitProblem(data, build, F.space(; c = 0.02)))
        @test r.solution.unsolved_start == length(data) && r.solution.unsolved == 0
        @test first(r.solution.stages).method === :grid
        @test r.parameters.c ≈ F.TRUTH.c rtol = 1.0e-3
    end
    # a mistake in the model is not a failure of a solver
    wrong(q) = FunctionModel("Mass density" => ((P, T) -> undefined_function(P)))
    @test_throws UndefVarError fit_parameters(FitProblem(data, wrong, F.space()))
    # many local minima: the global search when nothing else moves, or when asked
    waves(q) = FunctionModel(
        "Mass density" => (
            (P, T) ->
                F.tait(P, T, F.TRUTH) * (1 + 0.002 * (1 - cos(150 * (q.c - 0.23))))
        ),
    )
    one = ParameterSpace(c = (0.02, 0.01, 0.3))
    local_only = fit_parameters(FitProblem(data, waves, one); global_search = :never)
    global_too = fit_parameters(FitProblem(data, waves, one); global_search = :always)
    @test global_too.losses.train < local_only.losses.train
    @test any(r -> r.method === :global_direct, global_too.solution.stages)
    # never worse than the start, also with a budget that ends the fit
    start = objective(FitProblem(data, F.build, F.space()), [60.0, -0.3, 0.2])
    capped = fit_parameters(FitProblem(data, F.build, F.space()); maxiters = 3)
    @test capped.losses.train <= start && capped.retcode === :MaxIters
    # a callback stops it
    stopped =
        fit_parameters(FitProblem(data, F.build, F.space()); callback = (state, l) -> true)
    @test stopped.retcode === :Terminated
end
