@testitem "fit_report: the table of a fit, with baselines, as a Tables.jl table and as text" setup =
    [HistoryFixture] tags = [:unit] begin
    using ThermophysicalDB, Optimization, OptimizationOptimJL, ForwardDiff, Tables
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
    problem = FitProblem(
        data,
        build_two,
        ParameterSpace(a = (900.0, 500.0, 1500.0), b = (0.3, 0.0, 2.0)),
    )
    result =
        fit_parameters(problem; optimizer = OptimizationOptimJL.LBFGS(), history = :none)
    reference = FunctionModel(
        "Mass density" => ((P, T) -> 1000.0 - T / 2),
        "Viscosity" => ((P, T) -> 1.0e-3 * (1000.0 - T / 2)),
    )
    report = fit_report(
        result;
        baseline = ["initial" => build_two((a = 900.0, b = 0.3)), "reference" => reference],
    )
    @test report isa FitReport
    @test report.labels == ["fitted", "initial", "reference"]
    # a Tables.jl table: one row for each group, three columns for each model
    @test Tables.istable(report)
    rows = Tables.rowtable(report)
    @test length(rows) == length(data.groups)
    @test all(
        in(keys(first(rows))),
        (:mean_abs_fitted, :bias_initial, :max_abs_reference, :property, :phase, :n),
    )
    # fitting cannot be worse than the start on the training points, and the exact line is the best
    train = fit_report(result; baseline = :initial, subset = :train)
    @test train.labels == ["fitted", "initial"]
    @test sum(r -> r.mean_abs_fitted, train.rows) <=
          sum(r -> r.mean_abs_initial, train.rows)
    @test report.summary[1].nparams == 2 && report.summary[2].nparams == 0
    @test isfinite(report.summary[1].aic) && isnan(report.summary[2].aic)
    # the text has the tables and says what each number is
    text = sprint(show, MIME("text/plain"), report)
    @test occursin("Mass density", text) && occursin("AAD", text) && occursin("AIC", text)
    @test occursin("(exp - calc) / exp", text)
    @test !occursin("⋯", text)
    @test occursin("\\begin{tabular}", table_string(report; backend = :latex))
    @test occursin("|", table_string(report; backend = :markdown))
    # a FitResult shows its parameters and the table
    @test occursin("AAD", sprint(show, MIME("text/plain"), result))
    # a baseline has to be a model
    @test_throws ArgumentError fit_report(result; baseline = 3.0)
    @test_throws ArgumentError fit_report(result; baseline = ["fitted" => reference])
    # the comparison takes the same references, and `:initial` is the start of each fit
    c = compare_fits(
        ["two parameters" => problem];
        optimizer = OptimizationOptimJL.LBFGS(),
        history = :none,
        baseline = :initial,
    )
    @test [s.name for s in c.summary] == ["two parameters", "two parameters (initial)"]
    @test c.summary[2].retcode === :Reference && c.summary[2].nparams == 0
    @test c.summary[1].rms_train <= c.summary[2].rms_train
    @test occursin("Reference", sprint(show, MIME("text/plain"), c))
    @test !isempty(table_string(c; backend = :markdown))
end

@testitem "the names of the report do not replace those of the figures" tags = [:unit] begin
    using ThermophysicalDB
    # the labels of the figures index their table by the kind of the deviation
    @test haskey(ThermophysicalDB.DEVIATION_SYMBOLS, :relative)
    @test ThermophysicalDB.deviation_symbol(DeviationSpec(), "rho") isa String
    @test ThermophysicalDB.deviation_text(DeviationSpec()) == ("(exp - calc) / exp", "%")
end
