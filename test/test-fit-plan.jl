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
