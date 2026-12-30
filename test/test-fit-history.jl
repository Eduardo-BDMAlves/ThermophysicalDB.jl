@testmodule HistoryFixture begin
    using ThermophysicalDB

    # Densities that follow 1000 - T/2 almost exactly (0.05 % of noise and uncertainty), viscosities
    # that are 0.001 times the density with 8 % of noise (and an uncertainty of 8 %), and five
    # speeds of sound, 1500 - 4 b (T - 300), with an uncertainty of 1 %: a model of three parameters
    # that can describe the first group exactly, and the second one only on average.
    function history_db()
        db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
        add_database!(db, "lit"; kind = :literature, dir = mktempdir())
        for i = 1:2
            r = add_reference!(
                db;
                database = "lit",
                doi = "10.1/h$i",
                authors = ["H$i, H."],
                year = 2010 + i,
                title = "h$i",
            )
            e = add_experiment!(r; components = ["LFQSCWFLJHTTHZ-UHFFFAOYSA-N"])
            for k = 1:20
                T = 270.0 + 3k + i
                density = (1000.0 - T / 2) * (1 + 0.0005 * sin(5k + i))
                add_measurement!(
                    e;
                    property = "Mass density",
                    unit = "kg/m3",
                    value = density,
                    temperature = T,
                    pressure = 100.0,
                    phase = "Liquid",
                    unc = 0.0005 * density,
                    unc_k = 2.0,
                )
                viscosity = 1.0e-3 * (1000.0 - T / 2) * (1 + 0.08 * sin(3k + 2i))
                add_measurement!(
                    e;
                    property = "Viscosity",
                    unit = "Pa*s",
                    value = viscosity,
                    temperature = T,
                    pressure = 100.0,
                    phase = "Liquid",
                    unc = 0.08 * viscosity,
                    unc_k = 2.0,
                )
            end
            i == 1 && for k = 1:5
                T = 300.0 + 4k
                sound = (1500.0 - 2.0 * (T - 300.0)) * (1 + 0.003 * sin(k))
                add_measurement!(
                    e;
                    property = "Speed of sound",
                    unit = "m/s",
                    value = sound,
                    temperature = T,
                    pressure = 100.0,
                    phase = "Liquid",
                    unc = 0.01 * sound,
                    unc_k = 2.0,
                )
            end
        end
        return db
    end

    function build(p)
        return FunctionModel(
            "Mass density" => ((P, T) -> p.a - p.b * T),
            "Viscosity" => ((P, T) -> p.c * (p.a - p.b * T) / 1000.0),
            "Speed of sound" => ((P, T) -> 1500.0 - 4.0 * p.b * (T - 300.0)),
        )
    end
    space() =
        ParameterSpace(a = (900.0, 500.0, 1500.0), b = (0.3, 0.0, 2.0), c = (1.1, 0.5, 2.0))
end

@testitem "fit_parameters: the history of the fit, the scale of the parameters" setup =
    [HistoryFixture] tags = [:unit] begin
    using ThermophysicalDB, Optimization, OptimizationOptimJL, ForwardDiff
    db = HistoryFixture.history_db()
    model = HistoryFixture.build((a = 1000.0, b = 0.5, c = 1.0))
    data = fit_data(points(db), model; split = (0.7, 0.3, 0.0))
    prob = FitProblem(data, HistoryFixture.build, HistoryFixture.space())
    result = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 300,
        balance = :none,
    )
    h = result.history
    @test h isa FitHistory && length(h) > 5
    @test h.names == (:a, :b, :c) && length(h.groups) == 3
    @test length(h.loss) == length(h.parameters) == length(h.group_losses) == length(h)
    @test h.iteration == 0:(length(h)-1)
    # The loss that was recorded ends where the fit ends, and the parameters too.
    @test h.loss[end] ≈ result.losses.train rtol = 1.0e-6
    @test h.parameters[end] ≈ result.θ rtol = 1.0e-6
    @test h.loss[end] < h.loss[1]
    @test all(isfinite, h.gradient_norm) && h.gradient_norm[end] < h.gradient_norm[1]
    @test any(isfinite, h.step)                      # the step of the line search of LBFGS
    @test all(isfinite, h.validation)                # there are validation points
    @test sum(h.group_losses[end]) ≈ h.loss[end] rtol = 1.0e-6
    @test occursin("FitHistory", sprint(show, h))
    # Searching in the parameters themselves reaches the same minimum.
    plain = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 300,
        scale = :none,
        balance = :none,
    )
    @test plain.losses.train ≈ result.losses.train rtol = 1.0e-3
    @test plain.history.parameters[1] == free_initial(prob.space)
    @test_throws ArgumentError fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        scale = [1.0, 2.0],
    )
    # Without a history, and a history without validation or groups.
    none = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 50,
        history = :none,
    )
    @test none.history === nothing
    basic = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 50,
        history = :basic,
    )
    @test all(isnan, basic.history.validation)
    @test_throws ArgumentError fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        history = :basic,
        keep_best = :validation,
    )
    # A callback of the user still runs, and can stop the fit.
    calls = Ref(0)
    stopped = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 300,
        callback = (state, l) -> (calls[] += 1; calls[] >= 4),
    )
    @test length(stopped.history) == 4
end

@testitem "fit_parameters: the best validation, the early stop, the stagnation" setup =
    [HistoryFixture] tags = [:unit] begin
    using ThermophysicalDB, Optimization, OptimizationOptimJL, ForwardDiff
    db = HistoryFixture.history_db()
    model = HistoryFixture.build((a = 1000.0, b = 0.5, c = 1.0))
    data = fit_data(points(db), model; split = (0.7, 0.3, 0.0))
    prob = FitProblem(data, HistoryFixture.build, HistoryFixture.space())
    best = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 300,
        keep_best = :validation,
    )
    h = best.history
    k = argmin(h.validation)
    @test best.θ ≈ h.parameters[k]
    @test best.losses.validation ≈ minimum(h.validation) rtol = 1.0e-9
    # Early stopping: the fit stops after `patience` iterations without a new best validation loss.
    early = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 300,
        patience = 1,
        keep_best = :validation,
    )
    @test early.retcode in (:EarlyStopped, :Success, :Failure, :Terminated, :MaxIters)
    @test length(early.history) <= length(h)
    # The two options need validation points.
    train_only = fit_data(points(db), model; split = nothing)
    p2 = FitProblem(train_only, HistoryFixture.build, HistoryFixture.space())
    @test_throws ArgumentError fit_parameters(
        p2;
        optimizer = OptimizationOptimJL.LBFGS(),
        patience = 5,
    )
    # A stagnation that is declared at once (the loss never falls by 99.99 % in two iterations):
    # the search restarts from where it is, then goes on with the other solver.
    stuck = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 60,
        bounds = false,
        stagnation = (window = 2, tolerance = 0.9999),
        restarts = 1,
        fallback = OptimizationOptimJL.NelderMead(),
    )
    kinds = [e.kind for e in stuck.history.events]
    @test :restart in kinds && :switch in kinds
    @test issorted([e.iteration for e in stuck.history.events])
    @test stuck.history.iteration == 0:(length(stuck.history)-1)
    # A stagnation without anything to do about it only ends the search.
    ended = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 60,
        stagnation = (window = 2, tolerance = 0.9999),
    )
    @test ended.retcode === :Stagnated
    # `maxiters` bounds the whole fit, also inside the box of `Fminbox`, which would otherwise
    # run that many iterations in each of its outer rounds.
    capped = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 3,
        balance = :none,
    )
    @test length(capped.history) <= 4
    @test_throws ArgumentError fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        restarts = 1,
    )
end

@testitem "balance of the groups: scales, weights, rounds" setup = [HistoryFixture] tags =
    [:unit] begin
    using ThermophysicalDB, Optimization, OptimizationOptimJL, ForwardDiff
    db = HistoryFixture.history_db()
    model = HistoryFixture.build((a = 1000.0, b = 0.5, c = 1.0))
    data = fit_data(points(db), model; split = nothing)
    prob = FitProblem(data, HistoryFixture.build, HistoryFixture.space())
    names = [(g.property, g.phase) for g in data.groups]
    density, viscosity, sound = findfirst(==(("Mass density", "Liquid")), names),
    findfirst(==(("Viscosity", "Liquid")), names),
    findfirst(==(("Speed of sound", "Liquid")), names)
    # The scales at the parameters of the data: the uncertainty of the measurements is the
    # relative uncertainty over k = 2 (the group of five points has no model part).
    scales = group_scales(prob, [1000.0, 0.5, 1.0])
    @test scales.measurement[density] ≈ 0.0005 / 2 rtol = 1.0e-3
    @test scales.measurement[viscosity] ≈ 0.08 / 2 rtol = 1.0e-3
    @test scales.measurement[sound] ≈ 0.01 / 2 rtol = 1.0e-3
    @test isnan(scales.model[sound])
    @test scales.model[density] < 0.002 && 0.02 < scales.model[viscosity] < 0.2
    # The target: the weights are 1/σ², geometric mean 1, and at most `ratio` apart.
    target = ThermophysicalDB.balance_target(scales, 1.0e4)
    @test prod(target)^(1 / 3) ≈ 1.0 rtol = 1.0e-9
    @test maximum(target) / minimum(target) <= 1.0e4 * (1 + 1.0e-9)
    @test target[density] > target[sound] > target[viscosity]
    free = ThermophysicalDB.balance_target(scales, 1.0e12)
    @test free[density] / free[viscosity] ≈
          (scales.measurement[viscosity]^2 + scales.model[viscosity]^2) /
          (scales.measurement[density]^2 + scales.model[density]^2) rtol = 1.0e-9
    capped = ThermophysicalDB.balance_target(scales, 10.0)
    @test maximum(capped) / minimum(capped) ≈ 10.0 rtol = 1.0e-9
    # A group with few points counts at most as the mean group, times its share of 10 points.
    few = (; measurement = [0.01, 0.001, 0.05, 0.05], model = [0.02, NaN, 0.03, NaN])
    plain = ThermophysicalDB.balance_target(few, 1.0e4)
    limited = ThermophysicalDB.balance_target(few, 1.0e4, [100, 4, 50, 5])
    @test argmax(plain) == 2 && plain[4] < 1
    @test limited[2] ≈ 0.4 && limited[4] ≈ plain[4] / 2
    @test limited[[1, 3]] == plain[[1, 3]]
    # and nothing changes when every group has few points
    @test ThermophysicalDB.balance_target(few, 1.0e4, [3, 4, 5, 6]) == plain
    @test_throws ArgumentError fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        balance = :auto,
        balance_ratio = 0.5,
    )
    @test_throws ArgumentError fit_parameters(prob; balance = :other)
    # A fit with the balance: the rounds, the weights and the report.
    plain = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 300,
        balance = :none,
    )
    balanced = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 300,
        balance = :auto,
    )
    h = balanced.history
    @test length(h.weights) == 4 && all(==(1.0), h.weights[1])
    @test extrema(h.round) == (0, 3) && issorted(h.round)
    @test h.iteration == 0:(length(h)-1)
    rows = balance_report(balanced)
    @test length(rows) == 4 * 3
    last_round = filter(r -> r.round == 3, rows)
    weight(property, phase) =
        only(filter(r -> (r.property, r.phase) == (property, phase), last_round)).weight
    @test weight("Mass density", "Liquid") > weight("Viscosity", "Liquid")
    # The speed of sound has 5 points: it goes to at most 0.5, by half of the way (in the logarithm) in each round.
    @test only(r.n for r in last_round if r.property == "Speed of sound") == 5
    @test weight("Speed of sound", "Liquid") <= 0.5^(1 - 0.5^3) * (1 + 1.0e-9)
    @test balanced.problem.balance == h.weights[end]
    @test [r.weight for r in group_report(balanced)] ≈ h.weights[end]
    # The density, which is exact and well measured, ends closer to the truth than without the balance.
    @test abs(balanced.parameters.a - 1000.0) <= abs(plain.parameters.a - 1000.0) + 1.0e-9
    # it is the default, except for a problem that already has its weights
    usual = fit_parameters(prob; optimizer = OptimizationOptimJL.LBFGS(), maxiters = 300)
    @test usual.θ == balanced.θ
    weighted = with_balance(prob, [1.0, 2.0, 1.0])
    kept = fit_parameters(weighted; optimizer = OptimizationOptimJL.LBFGS(), maxiters = 5)
    @test kept.problem.balance == [1.0, 2.0, 1.0]
    # a property that is negative has a scale too, that of its `:asinh` deviation (of 10 % of the median, 1.25e-7)
    negative = FunctionModel("Excess molar volume" => ((p, T) -> -1.0e-6))
    group = deepcopy(data.groups[1])
    signed = FitGroup(
        (
            name === :property ? "Excess molar volume" :
            name === :y ? fill(-1.25e-6, length(group)) : getfield(group, name) for
            name in fieldnames(FitGroup)
        )...,
    )
    alone = FitProblem(
        FitData([signed], (getfield(data, i) for i = 2:fieldcount(FitData))...),
        _ -> negative,
        ParameterSpace(a = 1.0),
    )
    @test ThermophysicalDB.group_scales(alone, [1.0]).model[1] ≈
          1.4826 * (asinh(5) - asinh(4))
    # A slower balance (damping) moves the weights less in the first round.
    slow = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 300,
        balance = :auto,
        balance_rounds = 1,
        balance_damping = 0.25,
    )
    @test length(slow.history.weights) == 2
    @test maximum(abs, log.(slow.history.weights[2])) <
          maximum(abs, log.(balanced.history.weights[2]))
    @test_throws ArgumentError balance_report(
        fit_parameters(
            prob;
            optimizer = OptimizationOptimJL.LBFGS(),
            maxiters = 5,
            history = :none,
        ),
    )
    # The multipliers of the properties stay on top of the balance.
    heavy = fit_data(
        points(db),
        model;
        split = nothing,
        group_weights = Dict("Viscosity" => 5.0),
    )
    p3 = FitProblem(heavy, HistoryFixture.build, HistoryFixture.space())
    withp = with_balance(p3, [1.0, 2.0, 1.0])
    θ = [1000.0, 0.5, 1.0]
    r = group_report(withp, θ)
    @test [x.weight for x in r] == [1.0, 2.0, 1.0]
    @test objective(withp, θ) >= objective(p3, θ)
    @test_throws DimensionMismatch with_balance(p3, [1.0])
end

@testitem "balance: each round searches the box of the good points of the last two" setup =
    [HistoryFixture] tags = [:unit] begin
    using ThermophysicalDB, Optimization, OptimizationOptimJL, ForwardDiff
    db = HistoryFixture.history_db()
    model = HistoryFixture.build((a = 1000.0, b = 0.5, c = 1.0))
    data = fit_data(points(db), model; split = nothing)
    prob = FitProblem(data, HistoryFixture.build, HistoryFixture.space())
    lower, upper = free_lower(prob.space), free_upper(prob.space)
    first_fit =
        fit_parameters(prob; optimizer = OptimizationOptimJL.LBFGS(), maxiters = 300)
    h = first_fit.history
    lo, hi = ThermophysicalDB.history_box(h, first_fit.θ, lower, upper)
    # inside the bounds, around the result, at least 5 % of the bounds wide and narrower than them
    @test all(lower .<= lo .<= first_fit.θ .<= hi .<= upper)
    @test all(hi .- lo .>= 0.05 .* (upper .- lower) .- 1e-12)
    @test sum(hi .- lo) < sum(upper .- lower)
    # it holds every evaluation within 5 % of the best loss
    best = minimum(h.loss)
    good = [x for (x, l) in zip(h.parameters, h.loss) if l <= 1.05best]
    @test all(x -> all(lo .<= x .<= hi), good)
    # the problem with those bounds, and the side of the box inside the bounds
    narrowed = ThermophysicalDB.with_bounds(prob, lo, hi)
    @test free_lower(narrowed.space) == lo && free_upper(narrowed.space) == hi
    @test ThermophysicalDB.at_inner_side(copy(lo), lo, hi, lower, upper) == any(lo .> lower)
    @test !ThermophysicalDB.at_inner_side((lo .+ hi) ./ 2, lo, hi, lower, upper)
    # the balanced fit keeps the bounds of the problem in its result, and reaches the truth
    balanced = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 300,
        balance = :auto,
    )
    @test free_lower(balanced.problem.space) == lower
    @test free_upper(balanced.problem.space) == upper
    @test balanced.parameters.a ≈ 1000.0 rtol = 1e-3
end

@testitem "plot_history: the panels of the history of a fit" setup = [HistoryFixture] tags =
    [:unit] begin
    using ThermophysicalDB, Optimization, OptimizationOptimJL, ForwardDiff
    db = HistoryFixture.history_db()
    model = HistoryFixture.build((a = 1000.0, b = 0.5, c = 1.0))
    data = fit_data(points(db), model; split = (0.7, 0.3, 0.0))
    prob = FitProblem(data, HistoryFixture.build, HistoryFixture.space())
    result = fit_parameters(
        prob;
        optimizer = OptimizationOptimJL.LBFGS(),
        maxiters = 200,
        balance = :auto,
    )
    figure = plot_history(result; spec = true)
    titles = [p.title for p in figure.panels]
    @test "loss" in titles && "gradient" in titles && "parameters" in titles
    @test "loss of each group" in titles && "balance of the groups" in titles
    loss_panel = figure.panels[1]
    @test loss_panel.yscale === :log10
    @test [l.label for l in loss_panel.layers if l.kind === :lines] == ["training", "validation"]
    @test any(l -> l.kind === :vline, loss_panel.layers)       # the rounds of the balance
    @test figure.nrows * figure.ncols >= length(figure.panels)
    @test_throws ArgumentError plot_history(
        fit_parameters(
            prob;
            optimizer = OptimizationOptimJL.LBFGS(),
            maxiters = 5,
            history = :none,
        );
        spec = true,
    )
end
