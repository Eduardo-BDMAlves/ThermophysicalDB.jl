@testitem "the stopping rules that every fit shares" tags = [:unit] begin
    using ThermophysicalDB
    using ThermophysicalDB:
        FitMonitor,
        StopRules,
        forget!,
        should_stop!,
        stagnated,
        stop_retcode,
        use_restart!,
        watch_loss!,
        watch_validation!
    @test_throws "keep_best" StopRules(keep_best = :other)
    @test_throws "validation points" StopRules(patience = 3, validated = false)
    @test_throws "patience" StopRules(patience = 0)
    @test_throws "stagnation" StopRules(restarts = 1)
    @test StopRules(restarts = 1, stalls = true).restarts == 1
    @test_throws "window" StopRules(stagnation = (window = 0,))
    @test_throws "fields" StopRules(stagnation = (windows = 3,))
    @test StopRules(stagnation = (;)).window == 25
    @test StopRules(default = (5, 1.0e-8)).window == 5

    # the stagnation compares the lowest loss: a worse trial does not count as progress nor as none
    m = FitMonitor(StopRules(stagnation = (window = 2, tolerance = 1.0e-3), restarts = 1))
    for loss in (10.0, 5.0, 50.0, 4.0)
        watch_loss!(m, loss)
        @test !should_stop!(m)
    end
    foreach(loss -> watch_loss!(m, loss), (9.0, NaN))
    @test stagnated(m) && should_stop!(m) && m.stop === :stagnation
    @test stop_retcode(m.stop) === :Stagnated
    @test use_restart!(m) && m.stop === :none && !stagnated(m)
    @test !use_restart!(m)

    # the patience, and the best iterate, which a restart does not forget
    m = FitMonitor(StopRules(keep_best = :validation, patience = 2))
    for (k, v) in enumerate((3.0, 1.0, 2.0, NaN))
        watch_validation!(() -> k, m, v)
    end
    @test m.best == 2 && m.best_validation == 1.0
    @test should_stop!(m) && stop_retcode(m.stop) === :EarlyStopped
    forget!(m)
    @test m.best == 2
    m = FitMonitor(StopRules(maxiters = 1))
    watch_loss!(m, 2.0)
    @test !should_stop!(m)
    watch_loss!(m, 1.0)
    @test should_stop!(m) && stop_retcode(m.stop) === :MaxIters
end

@testitem "fit_parameters with the backend :least_squares" setup = [HistoryFixture] tags =
    [:unit] begin
    using ThermophysicalDB, ForwardDiff
    using ThermophysicalDB: FitProblem, LeastSquaresSystem, deviation_value, subset_range
    # the model of the fixture with the Jacobian of its residuals by dual numbers
    struct ExactBuild end
    (::ExactBuild)(p) = HistoryFixture.build(p)
    function residual_vector(p, subset, θ)
        model = build_model(p, θ)
        parts = map(enumerate(p.data.groups)) do (i, g)
            range = subset_range(g, subset)
            isempty(range) && return similar(θ, 0)
            calc = ThermophysicalDB.group_calculated(g, model, range, eltype(θ))
            b = isempty(p.balance) ? 1.0 : p.balance[i]
            d = ThermophysicalDB.deviation_of(p.deviation, g.property)
            factor = ThermophysicalDB.unit_factor(d)
            return sqrt(b * g.scale / length(range)) .* factor .*
                   deviation_value.(d.kind, g.y[range], calc, d.alpha, d.epsilon)
        end
        return reduce(vcat, parts)
    end
    function ThermophysicalDB.least_squares_system(
        p::FitProblem{ExactBuild},
        subset::Symbol,
    )
        group = reduce(
            vcat,
            [
                fill(i, length(subset_range(g, subset))) for
                (i, g) in enumerate(p.data.groups)
            ],
        )
        function residuals!(r, J, θ)
            r .= residual_vector(p, subset, θ)
            J === nothing ||
                (J .= ForwardDiff.jacobian(x -> residual_vector(p, subset, x), θ))
            return 0
        end
        return LeastSquaresSystem(residuals!, group)
    end

    db = HistoryFixture.history_db()
    model = HistoryFixture.build((a = 1000.0, b = 0.5, c = 1.0))
    data = fit_data(points(db), model; split = (0.7, 0.3, 0.0))
    space = ParameterSpace(a = 900.0, b = 0.3, c = 1.1)
    # the residuals of the system above are those of a sum of squares
    prob = FitProblem(data, ExactBuild(), space; loss = SquaredLoss())
    fit = fit_parameters(prob; backend = :least_squares, balance = :none)
    h = fit.history
    @test fit.retcode === :Success
    @test fit.parameters.a ≈ 1000.0 rtol = 0.05
    # the loss of the search is the objective of the problem, and it only goes down
    @test h.loss[1] ≈ objective(prob, free_initial(space)) rtol = 1.0e-10
    @test h.loss[end] ≈ fit.losses.train rtol = 1.0e-10
    @test issorted(h.loss; rev = true) && h.iteration == 0:(length(h)-1)
    @test h.validation[end] ≈ fit.losses.validation rtol = 1.0e-10
    @test sum(h.group_losses[end]) ≈ h.loss[end] rtol = 1.0e-10
    @test h.gradient_norm[end] < 1.0e-4 * h.gradient_norm[1]
    @test fit.solution.points == ThermophysicalDB.npoints(data, :train)
    @test all(isfinite, fit.solution.stderror)

    # the same options as the other backend
    best = fit_parameters(prob; backend = :least_squares, keep_best = :validation)
    @test best.θ ≈ best.history.parameters[argmin(best.history.validation)]
    one = fit_parameters(prob; backend = :least_squares, maxiters = 1, balance = :none)
    @test one.retcode === :MaxIters && length(one.history) == 2
    ended = fit_parameters(
        prob;
        backend = :least_squares,
        stagnation = (window = 1, tolerance = 0.9999999),
        restarts = 1,
    )
    @test ended.retcode in (:Stagnated, :Success)
    @test :restart in [e.kind for e in ended.history.events] || ended.retcode === :Success
    user = fit_parameters(
        prob;
        backend = :least_squares,
        callback = (state, l) -> state.iter == 1,
    )
    @test user.retcode === :Stopped && length(user.history) == 2
    @test fit_parameters(prob; backend = :least_squares, history = :none).history ===
          nothing
    ridged = fit_parameters(prob; backend = :least_squares, ridge = 1.0e8)
    @test sum(abs2, ridged.θ .- free_initial(space)) <
          sum(abs2, fit.θ .- free_initial(space))

    # the balance of the groups is the one of every fit
    balanced = fit_parameters(prob; backend = :least_squares, balance = :auto)
    @test length(balanced.history.weights) == 4
    @test balanced.problem.balance == balanced.history.weights[end]
    @test [r.weight for r in group_report(balanced)] ≈ balanced.history.weights[end]
    @test length(balance_report(balanced)) == 4 * 3
    @test sum(balanced.problem.balance .* balanced.history.group_losses[end]) ≈
          balanced.history.loss[end] rtol = 1.0e-10
    options = ParametersOptions(backend = :least_squares, balance = :auto, maxiters = 30)
    @test fit_parameters(prob, options).θ ≈ balanced.θ

    # what it cannot do is an error
    bounded = FitProblem(data, ExactBuild(), HistoryFixture.space())
    @test_throws "no bounds" fit_parameters(bounded; backend = :least_squares)
    other = FitProblem(data, HistoryFixture.build, space)
    @test_throws "exact derivatives" fit_parameters(other; backend = :least_squares)
    @test_throws "ridge" fit_parameters(prob; backend = :least_squares, ridge = -1)
    none = FitProblem(fit_data(points(db), model; split = nothing), ExactBuild(), space)
    @test_throws "validation points" fit_parameters(
        none;
        backend = :least_squares,
        patience = 2,
    )
end
