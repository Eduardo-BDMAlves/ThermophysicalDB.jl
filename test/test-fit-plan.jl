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
    @test startswith(text, "fit: 15 points in 1 groups, free parameters b0, b1, c")
    @test occursin("levenberg_marquardt", text) && occursin("iteration 1:", text)
    @test occursin("fit: Success", text)
    # the file has the same lines, with the time
    lines = readlines(file)
    @test length(lines) == count(==('\n'), text)
    @test occursin(r"^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d  fit: 15 points", first(lines))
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
