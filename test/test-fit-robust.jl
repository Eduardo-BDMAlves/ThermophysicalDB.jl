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
    # Newton and Chebyshev wait for a result that is not confirmed
    @test first(s.stages).method === :levenberg_marquardt
    @test !any(r -> r.method in (:newton, :chebyshev, :tensor_gauss_newton), s.stages)
    names(n) = [
        ThermophysicalDB.stage_name(st) for
        st in ThermophysicalDB.default_stages(:forward, n)
    ]
    @test names(3) == [:levenberg_marquardt, :bobyqa, :tensor_gauss_newton, :nomad, :cmaes]
    @test names(1)[1:2] == [:levenberg_marquardt, :interpolated_gauss_newton]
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
        local r = fit_parameters(FitProblem(data, build, F.space(; c = 0.02)))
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
    # (the steps of Levenberg-Marquardt can already cross the waves to the global minimum)
    @test global_too.losses.train <= local_only.losses.train
    @test global_too.losses.train < 1.0e-12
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

@testitem "SolverChain: stages of growing order, as an algorithm of Optimization.jl" setup =
    [RobustFixture] tags = [:unit] begin
    using ThermophysicalDB, Optimization
    F = RobustFixture
    rosenbrock(u, _) = (1 - u[1])^2 + 100 * (u[2] - u[1]^2)^2
    f = OptimizationFunction(rosenbrock)
    for prob in (
        OptimizationProblem(f, [-1.2, 1.0]),
        OptimizationProblem(f, [-1.2, 1.0]; lb = [-5.0, -5.0], ub = [5.0, 5.0]),
    )
        sol = solve(prob, SolverChain())
        @test sol.retcode == Optimization.SciMLBase.ReturnCode.Success
        @test sol.u ≈ [1.0, 1.0] atol = 1e-6
        # a function has no residuals: the chain starts with Chebyshev
        @test first(sol.original.stages).method === :chebyshev
    end
    # stages given in another order, with a solver of Optimization.jl among them
    chain = SolverChain(ChebyshevStage(), SolverStage(:sbplx); global_search = :never)
    sol = solve(OptimizationProblem(f, [-1.2, 1.0]), chain)
    @test sol.u ≈ [1.0, 1.0] atol = 1e-6
    @test [r.method for r in sol.original.stages[1:2]] == [:chebyshev, :sbplx]
    @test occursin("chebyshev → sbplx", repr(chain))
    # a chain whose stages all have the same type (also what is left when the others failed)
    single = SolverChain(SolverStage(:sbplx); global_search = :never)
    sol = solve(OptimizationProblem(f, [-1.2, 1.0]), single)
    @test first(sol.original.stages).method === :sbplx
    @test sol.objective < rosenbrock([-1.2, 1.0], nothing)
    @test_throws ArgumentError SolverChain(; global_search = :sometimes)
    # the same chain as the optimizer of a fit, and the residuals of its problem
    problem = FitProblem(F.data(), F.build, F.space())
    θ = [70.0, -0.4, 0.1]
    r = fit_residuals(problem, θ)
    @test length(r) == ThermophysicalDB.npoints(problem.data, :train)
    @test sum(abs2, r) / 2 ≈ objective(problem, θ)
    result = fit_parameters(
        problem;
        optimizer = SolverChain(LevenbergMarquardtStage(), NewtonStage()),
    )
    @test result.parameters.c ≈ F.TRUTH.c rtol = 1.0e-4
    @test Set(r.method for r in result.solution.stages) ⊆
          Set([:levenberg_marquardt, :newton, :probes])
end

@testitem "The default solver: parameters without effect and a global search that takes too long" setup =
    [RobustFixture] tags = [:unit] begin
    using ThermophysicalDB
    F = RobustFixture
    data = F.data()
    # a parameter that the model does not use: the fit ends at once, also with the balance
    calls = Ref(0)
    idle(q) = (calls[] += 1; FunctionModel("Mass density" => ((P, T) -> 1000.0 + 0 * q.c)))
    one = ParameterSpace(c = (0.02, 0.01, 0.3))
    r =
        @test_logs (:warn, r"no free parameter changes the loss \(c\)") match_mode = :any fit_parameters(
            FitProblem(data, idle, one),
        )
    @test r.retcode === :NoEffect && r.parameters.c == 0.02
    @test isempty(r.solution.stages) && calls[] < 15
    # a global search over the limit is skipped with a warning, unless the user asks for it
    waves(q) = FunctionModel(
        "Mass density" => (
            (P, T) ->
                F.tait(P, T, F.TRUTH) * (1 + 0.002 * (1 - cos(150 * (q.c - 0.23))))
        ),
    )
    # (the start is a local minimum, so that nothing moves from it)
    period = 2π / 150
    still =
        FitProblem(data, waves, ParameterSpace(c = (0.23, 0.23 - period, 0.23 + period)))
    ran(r) = any(s -> s.method === :global_direct, r.solution.stages)
    skipped =
        @test_logs (:warn, r"global search was skipped") match_mode = :any fit_parameters(
            still;
            global_time = 0,
        )
    @test !ran(skipped) && ran(fit_parameters(still))
    @test ran(fit_parameters(still; global_search = :always, global_time = 0))
    @test_throws ArgumentError fit_parameters(still; global_time = -1)
end

@testitem "The stages with derivatives: one evaluation for everything, Huber weights and past Hessians" setup =
    [RobustFixture] tags = [:unit] begin
    using ThermophysicalDB, ForwardDiff, LinearAlgebra
    F = RobustFixture
    T = ThermophysicalDB
    data = F.data()
    θ = [70.0, -0.4, 0.1]
    for loss in (SquaredLoss(), HuberLoss(0.01))
        problem = FitProblem(data, F.build, F.space(); loss)
        e = T.FitEvaluation(problem, θ, :train)
        # what the solvers asked for one by one
        @test e.loss ≈ objective(problem, θ) rtol = 1.0e-14
        @test e.residuals ≈ fit_residuals(problem, θ) rtol = 1.0e-14
        @test e.group_losses ≈ T.group_loss_vector(problem, θ, :train) rtol = 1.0e-14
        @test e.missing == 0
        # the reweighted deviations have the gradient of the loss
        J = ForwardDiff.jacobian(x -> fit_residuals(problem, x), θ)
        r = T.reweight!(J, e, sqrt.(e.weights))
        @test J' * r ≈ ForwardDiff.gradient(x -> objective(problem, x), θ) rtol = 1.0e-10
        # a Huber loss takes no more iterations than the squares, with and without the acceleration
        for acceleration in (true, false)
            stage = LevenbergMarquardtStage(; acceleration)
            fit = fit_parameters(
                problem;
                optimizer = SolverChain(stage; global_search = :never),
                balance = :none,
            )
            @test fit.parameters.c ≈ F.TRUTH.c rtol = 1.0e-6
            @test first(fit.solution.stages).evaluations <= 10
        end
    end
    # the same parameters are not evaluated twice, and others are
    calls = Ref(0)
    counted(q) = (calls[] += 1; F.build(q))
    problem = FitProblem(data, counted, F.space())
    memo = T.FitMemo()
    @test T.evaluation!(memo, problem, θ) === T.evaluation!(memo, problem, copy(θ))
    @test calls[] == 1
    T.evaluation!(memo, problem, θ .* 1.01)
    @test calls[] == 2
    # the third derivative from two past Hessians is exact for a cubic, in the space of the past steps
    cubic(x) = x[1]^3 + 2 * x[1]^2 * x[2] - x[2]^3 + x[1] * x[2] + x[3]^2
    H(x) = ForwardDiff.hessian(cubic, x)
    z, s = [0.3, -0.2, 0.5], [0.1, 0.2, 0.0]
    G(x) = ForwardDiff.gradient(cubic, x)
    memory = T.HessianMemory(2)
    @test T.remembered_third(memory, z, G(z), H(z), s) === nothing
    for p in ([0.2, 0.1, 0.0], [-0.1, 0.3, 0.0])
        T.remember!(memory, z .- p, G(z .- p), H(z .- p))
    end
    @test T.remembered_third(memory, z, G(z), H(z), s) ≈ T.loss_third(cubic, z, s) rtol =
        1.0e-10
    # an iteration that its gradient does not confirm (a kink between the two) is not used
    p = [0.2, 0.1, 0.0]
    @test T.memory_agrees(p, G(z), H(z), G(z .- p), H(z .- p))
    @test !T.memory_agrees(p, G(z), H(z), G(z .- p) .+ 5.0, H(z .- p))
    @test_throws ArgumentError ChebyshevStage(; memory = 0)
end

@testitem "The steps inside the bounds and the curvature of the residuals" setup =
    [RobustFixture] tags = [:unit] begin
    using ThermophysicalDB, ForwardDiff, LinearAlgebra
    T = ThermophysicalDB
    # a quadratic loss with its minimum outside the bounds: one step ends where nothing else can gain
    H = [2.0 1.5 0.0; 1.5 2.0 0.3; 0.0 0.3 1.0]
    centre = [2.0, -1.0, 0.5]
    lower, upper, z = [-1.0, -0.5, -1.0], [1.0, 1.0, 1.0], [0.0, 0.0, 0.0]
    gradient(x) = H * (x .- centre)
    d = T.bounded_step(gradient(z), z, lower, upper) do d, i, fixed
        T.newton_step(H, gradient(z), d, i, fixed)
    end
    x = z .+ d
    @test all(lower .<= x .<= upper)
    for k in eachindex(x)
        if lower[k] < x[k] < upper[k]
            @test gradient(x)[k] ≈ 0 atol = 1.0e-12
        end
    end
    @test any(k -> x[k] == lower[k] || x[k] == upper[k], eachindex(x))
    # a direction of negative curvature has no Newton step
    @test T.newton_step(-H, gradient(z), zeros(3), [1, 2, 3], Int[]) === nothing
    # a fit whose best value of a parameter is outside its bounds does not crawl along the bound
    F = RobustFixture
    problem = FitProblem(
        F.data(),
        F.build,
        ParameterSpace(;
            b0 = (60.0, 1.0, 300.0),
            b1 = (-0.3, -1.0, 0.0),
            c = (0.05, 0.0, 0.08),
        ),
    )
    for stage in (
        LevenbergMarquardtStage(),
        TensorGaussNewtonStage(),
        NewtonStage(),
        ChebyshevStage(),
    )
        fit = fit_parameters(
            problem;
            optimizer = SolverChain(stage; global_search = :never),
            balance = :none,
            warn_bounds = false,
        )
        @test fit.parameters.c ≈ 0.08 rtol = 1.0e-10
        @test first(fit.solution.stages).evaluations < 30
    end
    # the update of the curvature gives the change of the Jacobian times the residuals along the step
    r(x) = [x[1]^2 + x[2], x[1] * x[2] - 3.0, exp(x[1]) - 4.0, x[2]^2 + 2.0]
    J(x) = ForwardDiff.jacobian(r, x)
    a, b, one4 = [0.5, 0.4], [0.6, 0.55], ones(4)
    at(z) = (; z, J = J(z), roots = one4, gradient = J(z)' * r(z), deviations = r(z))
    learn!(c, z, old) =
        T.remember!(c, z, J(z), one4, (; deviations = r(z)), r(z), J(z)' * r(z), at(old))
    c = learn!(T.ResidualCurvature(2), b, a)
    @test c.S ≈ c.S'
    @test c.S * (b .- a) ≈ (J(b) .- J(a))' * r(b) rtol = 1.0e-10
    # residuals of second order: two past steps give the model of the residuals exactly
    q(x) = [x[1]^2 + x[2], x[1] * x[2] - 3.0, 2 * x[2]^2 - x[1], x[1]^2 - x[2]^2 + 1.0]
    Jq(x) = ForwardDiff.jacobian(q, x)
    c = T.ResidualHistory(2)
    for old in ([0.5, 0.4], [0.7, 0.3])
        T.remember!(
            c,
            b,
            Jq(b),
            one4,
            (; deviations = q(b)),
            q(b),
            Jq(b)' * q(b),
            (; z = old, J = Jq(old), roots = one4, gradient = b, deviations = q(old)),
        )
    end
    d = [0.4, -0.9]
    m, Jm = T.quadratic_model(c, q(b), Jq(b), d)
    @test m ≈ q(b .+ d) rtol = 1.0e-10
    @test Jm ≈ Jq(b .+ d) rtol = 1.0e-10
    # and one step ends at the minimum of the loss, inside the bounds
    lo, hi = fill(-5.0, 2), fill(5.0, 2)
    system = T.GaussNewton(Jq(b))
    step = T.curved_step(c, system, Jq(b)' * q(b), q(b), 1.0e-12, b, lo, hi)
    @test norm(Jq(b .+ step)' * q(b .+ step)) < 1.0e-2 * norm(Jq(b)' * q(b))
    # with and without each part, the same minimum
    problem = FitProblem(F.data(), F.build, F.space())
    for acceleration in (true, false), curvature in (true, false)
        stage = LevenbergMarquardtStage(; acceleration, curvature)
        fit = fit_parameters(
            problem;
            optimizer = SolverChain(stage; global_search = :never),
            balance = :none,
        )
        @test fit.parameters.c ≈ F.TRUTH.c rtol = 1.0e-6
    end
    @test_throws ArgumentError TensorGaussNewtonStage(; memory = 0)
end

@testitem "The start of a fit from small parcels of the data" setup = [RobustFixture] tags =
    [:unit] begin
    using ThermophysicalDB
    T = ThermophysicalDB
    F = RobustFixture
    # the groups take turns, each gives one point at least and none more than it has
    @test T.parcel_quotas([100, 3, 0, 50], 20) == [9, 3, 0, 8]
    @test T.parcel_quotas([10, 10, 10], 2) == [1, 1, 1]
    @test T.parcel_quotas([2, 3], 20) == [2, 3]
    @test T.parcel_size(2) == 20 && T.parcel_size(9) == 45
    # one point of each stretch of the temperature, not the same ones in every parcel
    problem = FitProblem(F.data(), F.build, F.space())
    g = only(problem.data.groups)
    parcels = [T.parcel_problem(problem, :train, 5, k) for k = 1:4]
    for p in parcels
        small = only(p.data.groups)
        @test length(small) == 5 && allunique(zip(small.conditions..., small.y))
        @test issubset(zip(small.conditions..., small.y), zip(g.conditions..., g.y))
        it = findfirst(==(:temperature), small.args)
        @test maximum(small.conditions[it]) - minimum(small.conditions[it]) >= 40
    end
    @test !allequal([only(p.data.groups).y for p in parcels])
    # the first start is that of the problem, the others are inside the bounds
    θ0, lo, hi = [60.0, -0.3, 0.2], [10.0, -2.0, 0.01], [300.0, 0.0, 0.3]
    starts = [T.parcel_start(θ0, lo, hi, k) for k = 1:8]
    @test first(starts) == θ0 && allunique(starts)
    @test all(x -> all(lo .<= x .<= hi), starts)
    # many local minima, where the start of the problem leads to a poor one
    waves(q) = FunctionModel(
        "Mass density" => (
            (P, T) ->
                F.tait(P, T, F.TRUTH) * (
                    1 +
                    0.002 * (1 - cos(150 * (q.c - 0.15))) +
                    0.05 * (q.c - 0.15)^2 +
                    1.0e-6 * (q.b0 - 95)^2
                )
        ),
    )
    space = ParameterSpace(b0 = (60.0, 10.0, 300.0), c = (0.27, 0.01, 0.3))
    many = FitProblem(F.data(), waves, space)
    fit(n) = fit_parameters(
        many;
        optimizer = SolverChain(; parcels = n, global_search = :never),
        balance = :none,
    )
    without, with = fit(0), fit(8)
    @test first(with.solution.stages).method === :parcels
    @test !any(r -> r.method === :parcels, without.solution.stages)
    @test with.losses.train <= without.losses.train * (1 + 1.0e-6)
    # few points, or a chain with stages of the user: no parcels by themselves
    @test !any(r -> r.method === :parcels, fit(:auto).solution.stages)
    @test_throws ArgumentError SolverChain(; parcels = -1)
    @test_throws ArgumentError SolverChain(; parcels = :many)
end

@testitem "The Jacobian in blocks of a fixed number of parameters" tags = [:unit] begin
    using ForwardDiff
    const T = ThermophysicalDB
    # one component has a derivative inside, which must stay apart from that of the parameters
    inner(a) = ForwardDiff.derivative(t -> t^2 * a, 2.0)
    f(x) = [prod(x), sin(x[1]) + x[end], inner(x[1] * x[end]), sum(abs2, x)]
    # fewer than a block, a whole block, and blocks with places left
    for n in (1, 2, T.JACOBIAN_BLOCK, T.JACOBIAN_BLOCK + 2, 2 * T.JACOBIAN_BLOCK + 1)
        z = collect(0.4 .+ 0.1 .* (1:n))
        @test T.block_jacobian(f, z) ≈ ForwardDiff.jacobian(f, z) rtol = 1.0e-14
    end
    # the model gets one type of numbers for any number of parameters and any function
    types = Set{DataType}()
    for n in (2, 7), scale in (1.0, 2.0)
        T.block_jacobian(x -> (push!(types, eltype(x)); scale .* x), ones(n))
    end
    @test only(types) === T.JacobianDual
    # residuals that do not depend on the parameters
    @test T.block_jacobian(x -> [1.0, 2.0], ones(3)) == zeros(2, 3)
end

@testitem "A fit may lose points, and says which with the other problems" setup =
    [RobustFixture] tags = [:unit] begin
    using ThermophysicalDB
    F = RobustFixture
    data = F.data()
    # the model loses the point at 380 K and 60 MPa on the way from the start to the true parameters
    build(q) = FunctionModel(
        "Mass density" => (
            (P, T) ->
                q.c < 0.12 && T > 370 && P > 50.0e6 ? oftype(q.c, NaN) : F.tait(P, T, q)
        ),
    )
    problem = FitProblem(data, build, F.space(); penalty = 1.0e-4)
    r = fit_parameters(problem)
    @test r.parameters.c ≈ F.TRUTH.c rtol = 1.0e-3
    @test r.solution.unsolved_start == 0 && r.solution.unsolved == 1
    @test any(x -> occursin("1 more points without a value", x.message), r.solution.stages)
    lines = ThermophysicalDB.problem_lines(r.problem, r.θ; r.solution, r.retcode)
    @test occursin(r"problem +where +details +points", lines[2])
    @test occursin(
        r"without a value +Mass density, Liquid +p 60000 kPa, T 380 K +1 of 15",
        lines[3],
    )
    @test occursin(join(lines, "\n"), repr(MIME("text/plain"), r))
    # no table for a fit without problems; the other problems, each in its line
    clean = fit_parameters(FitProblem(data, F.build, F.space()))
    @test !occursin("problems of the fit", repr(MIME("text/plain"), clean))
    failed = (;
        method = :nomad,
        before = 1.0,
        loss = 1.0,
        evaluations = 0,
        status = :failed,
        message = "no licence",
    )
    text = join(
        ThermophysicalDB.problem_lines(
            clean.problem,
            [clean.θ[1], 0.0, clean.θ[3]];
            solution = ThermophysicalDB.RobustSolution([failed], 0, 0),
            retcode = :MaxIters,
        ),
        "\n",
    )
    @test occursin(r"at a bound +b1 +upper bound, 0", text)
    @test occursin(r"solver failed +nomad +no licence", text)
    @test occursin(r"search not confirmed +whole fit +it ended as :MaxIters", text)
end
