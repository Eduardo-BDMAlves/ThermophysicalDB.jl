@testitem "fit_plan: the data, the parameters and the solver, and edit_plan" setup =
    [RobustFixture] tags = [:unit] begin
    using ThermophysicalDB
    F = RobustFixture
    model = F.build
    space = (; b0 = (60.0, 10.0, 300.0), b1 = (-0.3, -2.0, 0.0), c = (0.2, 0.01, 0.3))
    db = F.db()
    plan = fit_plan(db, model; parameters = space, split = nothing)
    @test plan isa FitPlan
    @test ThermophysicalDB.npoints(plan.data, :train) == 15
    @test keys(plan.parameters) == (:b0, :b1, :c) && isempty(plan.fixed)
    text = repr(MIME("text/plain"), plan)
    @test occursin("Mass density", text) && occursin("from 60.0 in [10.0, 300.0]", text)
    @test occursin("3 free parameters", repr(plan))
    # the changes of edit_plan
    edited = edit_plan(plan; fix = :b1 => -0.55, bounds = :c => (0.05, 0.15))
    @test edited.fixed == (:b1,) && edited.parameters.b1[1] == -0.55
    @test edited.parameters.c == (0.15, 0.05, 0.15)
    @test edit_plan(edited; free = :b1).fixed == ()
    @test_throws ArgumentError edit_plan(plan; fix = :nope)
    @test_throws ArgumentError edit_plan(plan; drop = "Mass density")
    @test_throws ArgumentError fit_plan(db, model; parameters = space, fixed = :nope)
    # the problem of the plan is the one that a fit builds by hand
    @test objective(fit_problem(plan), [95.0, -0.55, 0.0894]) < 1e-20
end

@testitem "fit_model: the fit of a plan, with its log" setup = [RobustFixture] tags =
    [:unit] begin
    using ThermophysicalDB
    F = RobustFixture
    space = (; b0 = (60.0, 10.0, 300.0), b1 = (-0.3, -2.0, 0.0), c = (0.2, 0.01, 0.3))
    io = IOBuffer()
    file = joinpath(mktempdir(), "logs", "fit.log")
    log = FitLog(; level = :verbose, io, file, every = 1)
    result = fit_model(F.db(), F.build; parameters = space, split = nothing, log)
    @test result.parameters.c ≈ F.TRUTH.c rtol = 1.0e-4
    text = String(take!(io))
    # each step before the solver says what it does, and each stage says when it starts
    steps = ("selecting the points", "preparing the data", "choosing the parameters")
    @test startswith(text, join("fit: " .* steps .* "\n"))
    @test occursin("fit: preparing the solver", text)
    @test occursin("\nfit: 15 points in 1 groups, free parameters b0, b1, c", text)
    @test occursin(r"levenberg_marquardt +started", text) && occursin("iteration 1:", text)
    @test occursin("fit: Success", text)
    # before the solver: the parameters, the data, the loss and the deviations of the initial model
    summary = first(split(text, "fit: preparing the solver"))
    @test occursin(r"b0 +from 60.0 in \[10.0, 300.0\]", summary)
    @test occursin("data: 15 training, 0 validation and 0 test points of", summary)
    @test occursin(r"Mass density +Liquid +15 +15/0/0", summary)
    # the units in brackets, in the headers and in the rows
    @test occursin(r"T \[K\] +p \[kPa\] +values +unit", summary)
    @test occursin(" [kg/m3]", summary) &&
          occursin(r"max +unit +without a value\n.+ \[%\] +0\n", summary)
    @test occursin("balance of the groups: none, the data have one group", summary)
    @test occursin("loss: HuberLoss(5.0) of ln(exp / calc) in %", summary)
    start = group_report(result.problem, [60.0, -0.3, 0.2])
    @test occursin(
        ThermophysicalDB.brief(only(start).mean_abs),
        last(split(summary, "initial model: ")),
    )
    # after the solver: the parameters and the deviations after a stage, and those of the whole fit
    @test occursin(r"after levenberg_marquardt\n +parameter +value +before", text)
    @test occursin("after levenberg_marquardt: the deviation from the training", text)
    @test occursin(r"parameter +start +final +change \[%\] +lower +upper\n +b0 +60.0", text)
    @test occursin(r"property +phase +points +AAD before +AAD", text)
    @test !occursin("problems of the fit", text)
    # the file has the lines of the screen, with the time, and every iteration of the solvers
    lines = readlines(file)
    @test occursin("iteration          loss            b0", join(lines, "\n"))
    untimed = [chop(l; head = min(21, length(l)), tail = 0) for l in lines]
    on_screen = filter(!contains("iteration "), split(text, '\n'; keepempty = false))
    @test issubset(on_screen, untimed)
    rows = filter(contains(r"^ +\d+ +[\d.e-]+ +[\d.e-]+ "), untimed)
    history = result.history
    @test length(rows) == length(history.iteration)
    last_row = split(last(rows))
    @test last_row[2] == ThermophysicalDB.short(history.loss[end])
    @test last_row[3:5] == ThermophysicalDB.short.(history.parameters[end])
    @test length(last_row) == 5 + length(history.groups)
    @test occursin(r"^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d  fit: selecting", first(lines))
    # an empty line between the sections, never two, and none inside a table
    @test occursin("\n\n  parameters:\n", text) && occursin("\n\n  solver: ", text)
    @test occursin("\n\n  data: 15 training", text) && occursin("\n\n  loss: ", text)
    @test occursin("\n\nfit: preparing the solver", text)
    @test occursin(r"  property .+ weight\n +Mass density", summary)
    @test !occursin("\n\n\n", text) && !startswith(text, "\n") && endswith(text, "\n\n")
    # quiet, and the keywords of fit_parameters
    quiet = IOBuffer()
    r = fit_model(
        F.db(),
        F.build;
        parameters = space,
        split = nothing,
        log = FitLog(; level = :quiet, io = quiet),
        maxiters = 5,
    )
    @test isempty(take!(quiet)) && r.retcode === :MaxIters
    @test_throws ArgumentError FitLog(; level = :loud)
    @test_throws ArgumentError fit_model(F.db(), F.build; parameters = space, log = 1)
end

@testitem "The default weights of the properties in a plan" setup = [HistoryFixture] tags =
    [:unit] begin
    using ThermophysicalDB
    T = ThermophysicalDB
    stub = HistoryFixture.build((a = 900.0, b = 0.3, c = 1.1))
    rows = points(
        HistoryFixture.history_db();
        component = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
        exact = true,
    )
    parameters = (a = (900.0, 500.0, 1500.0), b = (0.3, 0.0, 1.0), c = (1.1, 0.0, 2.0))
    plan(; kwargs...) = fit_plan(
        rows,
        stub;
        parameters,
        property = ["Mass density", "Viscosity"],
        split = nothing,
        kwargs...,
    )
    weights(p) = Dict(r.property => r.weight for r in T.data_summary(p.data))
    default = plan()
    @test weights(default) == Dict("Mass density" => 10.0, "Viscosity" => 1.0)
    # the user changes only what is named
    named = Dict("Viscosity" => 0.5)
    @test weights(plan(; group_weights = named)) ==
          Dict("Mass density" => 10.0, "Viscosity" => 0.5)
    @test weights(edit_plan(default; group_weights = named)) ==
          Dict("Mass density" => 10.0, "Viscosity" => 0.5)
    @test all(==(1.0), values(weights(plan(; group_weights = :mean))))
    @test all(==(1.0), values(weights(edit_plan(default; group_weights = :mean))))
    @test T.PROPERTY_WEIGHTS["Mass density"] == 10.0      # the table of the package stays as it is
    # the data that the user makes have no weights of the package
    data = fit_data(rows, stub; property = "Mass density", split = nothing)
    @test isempty(data.group_weights)
end

@testitem "data_summary: the statistics of the data that a fit uses" setup =
    [HistoryFixture] tags = [:unit] begin
    using ThermophysicalDB
    T = ThermophysicalDB
    db = HistoryFixture.history_db()
    stub = HistoryFixture.build((a = 900.0, b = 0.3, c = 1.1))
    data = fit_data(
        points(db; component = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", exact = true),
        stub;
        property = ["Mass density", "Viscosity"],
        split = (0.6, 0.2, 0.2),
        group_weights = Dict("Viscosity" => 0.5),
    )
    rows = T.data_summary(data)
    @test length(rows) == length(data.groups)
    for (r, g) in zip(rows, data.groups)
        @test r.n == length(g) == r.train + r.validation + r.test
        @test r.articles == length(unique(g.reference))
        @test r.temperature == extrema(g.conditions[findfirst(==(:temperature), g.args)])
        @test all(r.values .≈ extrema(g.y) ./ g.to_si)
        @test r.weight == (g.property == "Viscosity" ? 0.5 : 1.0)
    end
    # a range skips what is missing, and a column without values is left out
    @test T.value_range([NaN, 2.0, 1.0]) == (1.0, 2.0) && T.value_range([NaN]) === nothing
    @test T.interval_text((1.0e5, 2.0e5), 1.0e-3) == "100 to 200" &&
          T.interval_text(nothing) == "-"
    @test T.aligned(["a", "b", "c"], [["x", "-", "10"], ["yy", "-", "5"]], 1) ==
          ["a    c", "x   10", "yy   5"]
    # a model that cannot be calculated does not stop the fit, and `:quiet` calculates nothing
    struct Broken <: AbstractModel end
    T.evaluate(::Broken, ::AbstractString, p, t; phase = "") = throw(DomainError(t))
    problem = T.model_problem(data, stub)
    io = IOBuffer()
    T.log_summary(FitLog(; io, level = :quiet), problem, stub; title = "x")
    @test isempty(take!(io))
    T.log_summary(FitLog(; io, progress = false), problem, Broken(); title = "x")
    @test occursin("initial model: ", String(take!(io)))
end

@testitem "fit_model: the balance says that its loss is another one" setup =
    [HistoryFixture] tags = [:unit] begin
    using ThermophysicalDB
    db = HistoryFixture.history_db()
    build(p) = FunctionModel(
        "Mass density" => ((P, T) -> p.a - p.b * T),
        "Viscosity" => ((P, T) -> 1.0e-3 * (p.a - p.b * T)),
    )
    io = IOBuffer()
    fit_model(
        db,
        build;
        component = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
        exact = true,
        property = ["Mass density", "Viscosity"],
        parameters = (a = (900.0, 500.0, 1500.0), b = (0.3, 0.0, 2.0)),
        balance_rounds = 2,
        log = FitLog(; io, progress = false),
    )
    text = String(take!(io))
    @test occursin("balance of the groups: 2 rounds after the first fit", text)
    @test count("new weights, from the uncertainty", text) == 2
    @test count("do not compare it with the one before", text) == 2
    @test count(r"model deviation \[%\] +weight before +weight", text) == 2
    @test occursin("the parameters after round 2 of the balance", text)
end

@testitem "FitLog: the line at the bottom moves during a long calculation" tags = [:unit] begin
    using ThermophysicalDB
    T = ThermophysicalDB
    @test T.short(1.8618800000000002e-18) == "1.86188e-18" && T.short(95.0) == "95.0"
    @test T.brief(0.0400000001) == "0.04" && T.brief(1984) == "1984" && T.brief(NaN) == "-"
    @test T.clock(5.9) == "0:05" && T.clock(65) == "1:05"
    io = IOBuffer()
    file = joinpath(mktempdir(), "fit.log")
    log = FitLog(; io, progress = true, file)
    # a calculation that never yields
    function work(l, seconds)
        T.log_step("working")
        start, x = time(), 0.0
        while time() - start < seconds
            x += sum(sin, 1:1000)
        end
        @info "a message"
        return l === log && isfinite(x)
    end
    logs, value = Test.collect_test_logs() do
        T.with_fit_log(l -> T.with_fit_log(l -> work(l, 3 * T.CLOCK_INTERVAL), l), log)
    end
    @test value && only(logs).message == "a message"
    text = String(take!(io))
    # the step has a line of its own, above the line at the bottom, which is erased at the end
    @test occursin("fit: working\n", text) && endswith(text, T.ERASE_LINE * "\n")
    # the message goes to the file as well, without the path of the code
    @test contains(readlines(file)[1], "fit: working") && isempty(readlines(file)[2])
    @test endswith(readlines(file)[3], "Info: a message")
    # no carriage return: the terminal of Windows may drop it, and the lines would be mixed
    @test !occursin('\r', text)
    Threads.nthreads(:default) + Threads.nthreads(:interactive) > 1 &&
        @test count("Time: ", text) >= 2
    # nothing is drawn after the end, nor by a log without the bar
    @test log.bar === nothing && T.CURRENT_LOG[] === nothing
    sleep(2 * T.CLOCK_INTERVAL)
    @test isempty(take!(io))
    T.with_fit_log(l -> work(l, 0.0), FitLog(; io, progress = false))
    @test String(take!(io)) == "fit: working\n\n"
    # a step after a fit has no bar of that fit, and its clock goes on
    l = FitLog(; io, progress = true)
    l.bar, l.loss = T.iteration_bar(l, 10), 1.5
    l.began -= 65
    T.with(() -> T.log_step("next"), T.CURRENT_LOG => l)
    @test l.bar isa T.ProgressMeter.ProgressUnknown
    T.draw_bar!(l)
    text = String(take!(io))
    @test occursin("Time: 0:01:0", text) && !occursin("ETA", text)
    # the title of a fit in stages
    T.with_fit_log(l -> T.log_part(2, 3, "water"), FitLog(; io, progress = false))
    @test String(take!(io)) == "=== fit 2 of 3: water ===\n\n"
    # an error ends the line too, and `nothing` is no log
    @test_throws ErrorException T.with_fit_log(l -> error("x"), log)
    @test log.bar === nothing && T.with_fit_log(isnothing, nothing)
end

@testitem "fit_plan: the critical point is not data of a SAFT equation by default" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/c",
        authors = ["C, C."],
        year = 2001,
        title = "c",
    )
    e = add_experiment!(r; components = ["OKKJLVBELUTLKV-UHFFFAOYSA-N"])
    for T in (290.0, 300.0, 310.0)
        add_measurement!(
            e;
            property = "Mass density",
            unit = "kg/m3",
            value = 1060.0 - 0.94T,
            temperature = T,
            pressure = 100.0,
            phase = "Liquid",
        )
    end
    for (property, unit, value) in
        (("Critical temperature", "K", 512.6), ("Critical pressure", "kPa", 8100.0))
        add_measurement!(e; property, unit, value)
    end
    component_keys = ["OKKJLVBELUTLKV-UHFFFAOYSA-N"]
    plan(eos; kwargs...) =
        fit_plan(db, eos, ["methanol"]; split = nothing, component_keys, kwargs...)
    n(p) = length(p.data.groups)
    critical = ["Critical temperature", "Critical pressure"]
    for eos in (PCSAFT, CPA)
        p = plan(eos)
        @test n(p) == 1 && sort(p.left_out) == sort(critical)
        @test occursin("left out: Critical", repr(MIME("text/plain"), p))
        @test edit_plan(p; bounds = first(keys(p.parameters)) => (0.0, 9.0)).left_out ==
              p.left_out
        @test n(plan(eos; critical_point = true)) == 3
    end
    @test n(plan(PCSAFT; property = ["Mass density", "Critical pressure"])) == 2
    # the critical constants of a cubic are parameters, fixed by default
    @test n(plan(PR)) == 3 && isempty(plan(PR).left_out)
    @test n(plan(PR; critical_point = false)) == 1
    @test_throws ArgumentError plan(PCSAFT; critical_point = :never)
    # the parameters of the submodels, chosen by the user
    p = plan(
        CPA;
        translation = ConstantTranslation,
        idealmodel = ReidIdeal,
        free = (:c1, :translation_v_shift, :bondvol => (0.01, 0.001, 0.1)),
        fixed = (a = 0.4, b = 3.1e-5),
    )
    free = [k for k in keys(p.parameters) if !(k in p.fixed)]
    @test Set(free) == Set([:c1, :translation_v_shift, :bondvol])
    @test p.parameters.bondvol == (0.01, 0.001, 0.1) && p.parameters.a[1] == 0.4
    text = repr(MIME("text/plain"), p)
    @test occursin("translation = ConstantTranslation", text)
    @test occursin(r"\n +a +constrained to 0.4  \(given by the user\)", text)
    @test occursin(r"translation_v_shift +from 0.0 in .*\(default of the package\)", text)
    @test occursin(r"epsilon_assoc +fixed at .*\(Clapeyron\)", text)
    @test occursin(r"ideal_b +fixed at .*\(Clapeyron\)", text)
    # the model of the fit has the values of the user
    problem = fit_problem(p)
    fitted = build_model(problem, free_initial(problem.space)).model
    @test fitted.params.a[1] == 0.4 && fitted.params.bondvol.values.values == [0.01]
    # a change of the plan reaches any parameter of the model
    q = edit_plan(p; fix = :ideal_b => 0.1, free = :epsilon_assoc)
    @test q.parameters.ideal_b[1] == 0.1 &&
          !(:epsilon_assoc in q.fixed) &&
          :ideal_b in q.given
    @test_throws ArgumentError plan(CPA; free = :nope)
    @test_throws ArgumentError plan(CPA; free = :c1, fixed = :c1)
    # nothing else to fit
    @test_throws ArgumentError plan(PCSAFT; critical_point = false, property = critical)
end

@testitem "fit_plan: fixed values and conditions as constraints of the fit" setup =
    [RobustFixture] tags = [:unit] begin
    using ThermophysicalDB
    F = RobustFixture
    space = (; b0 = (60.0, 10.0, 300.0), b1 = (-0.3, -2.0, 0.0), c = (0.2, 0.01, 0.3))
    plan = fit_plan(
        F.db(),
        F.build;
        parameters = space,
        split = nothing,
        fixed = (; b1 = -0.5),
    )
    @test plan.held == (:b1,)
    @test occursin("constrained to -0.5", repr(MIME("text/plain"), plan))
    problem = fit_problem(plan)
    # the fixed value is a variable of the search, with a residual of its own
    @test length(free_initial(problem.space)) == 3 &&
          length(problem.lagrangian.constraints) == 1
    r = fit_model(plan; log = :quiet)
    # the same as the fit where the parameter is no variable
    direct = fit_parameters(
        FitProblem(
            plan.data,
            F.build,
            ParameterSpace(; space..., b1 = (-0.5, -2.0, 0.0), fixed = (:b1,)),
        );
        log = :quiet,
    )
    @test r.retcode === :Success && r.parameters.b1 == -0.5
    @test length(r.θ) == 2
    @test r.losses.train ≈ direct.losses.train rtol = 1.0e-6
    @test r.parameters.b0 ≈ direct.parameters.b0 rtol = 1.0e-4
    row = only(constraint_report(r))
    @test row.name == "b1" && row.kind === :parameter && abs(row.violation) <= 1.0e-6
    # the multiplier is the change of the loss with the value (here a rise of the size is a fall of
    # the value)
    loss(b1) = fit_parameters(
        FitProblem(
            plan.data,
            F.build,
            ParameterSpace(; space..., b1 = (b1, -2.0, 0.0), fixed = (:b1,)),
        );
        log = :quiet,
    ).losses.train
    δ = 0.002
    @test loss(-0.5 * (1 + δ)) - loss(-0.5 * (1 - δ)) ≈ 2δ * row.multiplier rtol = 0.02
    # without constraints nothing changes
    free = fit_plan(F.db(), F.build; parameters = space, split = nothing)
    @test isempty(fit_problem(free).lagrangian) && isempty(free.held)
    @test_throws ArgumentError fit_plan(
        F.db(),
        F.build;
        parameters = space,
        conditions = ("Mass density" => "x",),
    )
end

@testitem "fit_plan: the critical point of the whole equation as a condition" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    m = ClapeyronModel(PCSAFT(["methane"]); molar_mass = :clapeyron)
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/m",
        authors = ["M, M."],
        year = 2001,
        title = "m",
    )
    e = add_experiment!(r; components = ["VNWKTOKETHGBQD-UHFFFAOYSA-N"])
    for T in (110.0, 120.0, 130.0, 140.0)
        value = mass_density(m.model, 5.0e6, T)
        add_measurement!(
            e;
            property = "Mass density",
            unit = "kg/m3",
            value,
            temperature = T,
            pressure = 5000.0,
            phase = "Liquid",
        )
    end
    plan = fit_plan(
        db,
        PCSAFT,
        ["methane"];
        split = nothing,
        component_keys = ["VNWKTOKETHGBQD-UHFFFAOYSA-N"],
        conditions = ("Critical temperature" => 190.56, "Critical pressure" => 4.6e6),
    )
    @test occursin("Critical pressure = ", repr(MIME("text/plain"), plan))
    fit = fit_model(plan; log = :quiet)
    Tc, Pc, _ = crit_pure(fit.model.model)
    @test fit.retcode === :Success
    @test Tc ≈ 190.56 rtol = 2.0e-6
    @test Pc ≈ 4.6e6 rtol = 2.0e-6
    @test [c.kind for c in constraint_report(fit)] == [:property, :property]
    @test_throws ArgumentError edit_plan(plan; conditions = "Critical temperature" => NaN)
end

@testitem "fit_plan of a pure substance takes only its points from a selection" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    D = "Mass density"
    propane, butane = "ATUOYWHBWRKTHZ-UHFFFAOYSA-N", "IJDNQMDRQITEOD-UHFFFAOYSA-N"
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/x",
        authors = ["Author, A."],
        year = 2001,
        title = "Title",
    )
    for (key, value, n) in ((propane, 500.0, 6), (butane, 580.0, 4))
        e = add_experiment!(r; components = [key])
        for k = 1:n
            add_measurement!(
                e;
                property = D,
                unit = "kg/m3",
                phase = "Liquid",
                value = value - k,
                temperature = 280.0 + k,
                pressure = 5000.0,
            )
        end
    end
    fluid(source; kwargs...) = fit_plan(source, PR, ["propane"]; split = nothing, kwargs...)
    everything = points(db)
    @test length(everything) == 10
    # by the name, whose key the compound database has, and by the key
    for options in ((;), (; component_keys = [propane]))
        plan =
            @test_logs (:info, r"4 of the 10 points .* not of pure") match_mode = :any fluid(
                everything;
                options...,
            )
        @test length(plan.data) == 6
        @test all(<(500.0), only(plan.data.groups).y)
    end
    # the filters of the selection stay, and nothing is said when no point stays out
    chosen = points(db; component = propane, temperature = (280.0, 283.5))
    @test length((@test_logs fluid(chosen)).data) == 3
    @test length(fluid(everything; temperature = (280.0, 282.5)).data) == 2
    # a name that nobody knows: the points are used, with a warning
    unknown = ThermophysicalDB.selection_points(chosen, [propane])
    @test length(unknown) == 3
    same = @test_logs (:warn, r"component_keys") ThermophysicalDB.selection_points(
        everything,
        ["no such compound"],
    )
    @test same === everything
    # a mixture keeps the points of its pure substances
    @test ThermophysicalDB.selection_points(everything, ["propane", "butane"]) ===
          everything
end

@testitem "fit_plan: the points of a crystal stay out of the fit of a fluid" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    const METHANOL = "OKKJLVBELUTLKV-UHFFFAOYSA-N"
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/x",
        authors = ["C, C."],
        year = 2001,
        title = "x",
    )
    e = add_experiment!(r; components = [METHANOL])
    cp = "Molar heat capacity at constant pressure"
    for (phase, value, temperatures) in
        (("Crystal", 60.0, (120.0, 130.0)), ("Liquid", 80.0, (290.0, 300.0, 310.0)))
        for temperature in temperatures
            add_measurement!(
                e;
                property = cp,
                unit = "J/K/mol",
                value,
                temperature,
                pressure = 100.0,
                phase,
            )
        end
    end
    options = (; split = nothing, component_keys = [METHANOL])
    note = "2 points of $cp, Crystal (the model does not have this phase)"
    p = fit_plan(db, PCSAFT, ["methanol"]; options...)
    @test [g.phase for g in p.data.groups] == ["Liquid"]
    @test p.data.skipped == 2 && note in p.left_out
    @test occursin("left out: $note", repr(MIME("text/plain"), p))
    # a fit of the crystal alone says why it has no points
    @test_throws "left out: 2 points" fit_plan(
        db,
        PCSAFT,
        ["methanol"];
        phase = "Crystal",
        options...,
    )
    # a model made of a function takes the phases that the user gives it
    f = FunctionModel(cp => (T -> 70.0, (:temperature,)))
    @test length(fit_data(db, f; property = cp, split = nothing).groups) == 2
end

@testitem "The parameters that the data determine, from their effects" tags = [:unit, :fast] begin
    using ThermophysicalDB: determined_parameters
    names = [:k12, :l12, :epsilon_assoc12, :bondvol12]
    # three independent effects, and one that is almost that of the first two together
    a, b, c = [10.0, 0, 0, 0], [0, 8.0, 0, 0], [0, 0, 6.0, 0]
    choose(columns, n; first_ones = [:k12]) =
        determined_parameters(names, reduce(hcat, columns), first_ones, n)
    free, reasons = choose((a, b, c, a .+ 0.5 .* b .+ [0, 0, 0, 0.5]), 1000)
    @test free == [:k12, :l12, :epsilon_assoc12]
    @test reasons == Dict(:bondvol12 => "the data do not tell it from k12")
    # an effect below the least one, also for a default parameter
    free, reasons = choose((0.01 .* a, b, c, zeros(4)), 1000)
    @test free == [:l12, :epsilon_assoc12]
    @test reasons[:k12] == reasons[:bondvol12] == "the data hardly depend on it"
    # few points: the default ones, and the others by the size of their own effect
    @test first(choose((a, b, c, [0, 0, 0, 9.0]), 14)) == [:k12, :bondvol12]
    free, reasons = choose((a, b, c, [0, 0, 0, 9.0]), 4)
    @test free == [:k12] && length(reasons) == 3
    # the default ones stay together even with the same effect
    @test first(choose((a, a, c, zeros(4)), 1000; first_ones = [:k12, :l12])) ==
          [:k12, :l12, :epsilon_assoc12]
    # no effect of any of them
    @test isempty(first(choose((zeros(4), zeros(4), zeros(4), zeros(4)), 1000)))
end
