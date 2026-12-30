@testitem "fit options: structs, update, flat keywords and TOML" begin
    using ThermophysicalDB
    using ThermophysicalDB: robust_threshold
    o = HelmholtzOptions()
    @test o.solver.ridge == 1.0e-10 && o.robust.loss === :tukey && o.saturation.enabled
    @test robust_threshold(o.robust) == 4.685
    @test robust_threshold(RobustOptions(loss = :cauchy)) == 2.385
    @test robust_threshold(RobustOptions(loss = :huber, threshold = 2.0)) == 2.0
    # update: groups, flat names, and shortcuts
    p = update_options(
        o;
        ridge = 1.0e-8,
        robust = :cauchy,
        saturation = false,
        ideal = :fit,
        stability = true,
    )
    @test p.solver.ridge == 1.0e-8 && p.robust.loss === :cauchy && !p.saturation.enabled
    @test p.ideal.mode === :fit && p.constraints.stability
    @test o.solver.ridge == 1.0e-10            # immutable: the original is unchanged
    q = update_options(
        o;
        robust_threshold = 3.0,
        robust_warmup = 2,
        ideal_exponents = [1.0, 2.0],
        fixed = :nonanalytic,
    )
    @test q.robust.threshold == 3.0 &&
          q.robust.warmup == 2 &&
          q.ideal.exponents == [1.0, 2.0]
    @test q.constraints.fixed == [:nonanalytic]
    r = update_options(o; solver = SolverOptions(iterations = 50))
    @test r.solver.iterations == 50
    @test update_options(o.solver; ridge = 0.5).ridge == 0.5
    b = update_options(o; balance = :auto, balance_ratio = 50.0, stagnation = (window = 8,))
    @test b.balance.balance === :auto && b.balance.balance_ratio == 50.0
    @test b.selection.stagnation.window == 8 && o.balance.balance === :none
    @test to_dict(from_dict(HelmholtzOptions, to_dict(b))) == to_dict(b)
    @test_throws ArgumentError BalanceOptions(balance = :other)
    @test_throws ArgumentError BalanceOptions(balance_ratio = 0.5)
    @test_throws ArgumentError SelectionOptions(stagnation = (windows = 3,))
    # errors name what is wrong
    @test_throws ArgumentError RobustOptions(loss = :foo)
    @test_throws ArgumentError SolverOptions(iterations = 0)
    @test_throws ArgumentError SaturationOptions(weight_ratio = 1.0)
    @test_throws ArgumentError SaturationOptions(retry_threshold = 1.0)
    # the continuation of the saturation rows: gentle by default, with the safety net on
    @test SaturationOptions().weight_ratio == 3.0
    @test SaturationOptions().retry && SaturationOptions().retry_threshold == 10.0
    @test !update_options(o; saturation = SaturationOptions(retry = false)).saturation.retry
    @test_throws ArgumentError ConstraintOptions(equality_method = :x)
    @test_throws ArgumentError DataOptions(split = (0.0, 0.0, 0.0))
    @test_throws ArgumentError update_options(o; nonsense = 1)
    @test_throws ArgumentError update_options(o.solver; nonsense = 1)
    err = try
        update_options(o; nonsense = 1)
    catch e
        sprint(showerror, e)
    end
    @test occursin("ridge", err)
    # TOML round trip
    full = update_options(
        o;
        robust = RobustOptions(loss = :cauchy, threshold = 3.0),
        ideal = :fit,
        ideal_exponents = [1.0, 2.5],
        critical = (T = 647.0, p = 2.2e7, rho = 322.0),
        fixed = [:nonanalytic, 3],
        stability = true,
        properties = (Mw = 18.0, Rgas = 8.31),
    )
    d = to_dict(full)
    @test d["robust"]["loss"] == "cauchy" && d["ideal"]["mode"] == "fit"
    @test !haskey(d["robust"], "nothing")
    path = tempname() * ".toml"
    write_options(path, full)
    back = read_options(HelmholtzOptions, path)
    @test back == full
    @test hash(back) == hash(full)
    @test read_options(
        DataOptions,
        (write_options(path, DataOptions(seed = 5, missing_uncertainty = 0.02)); path),
    ).missing_uncertainty == 0.02
    @test read_options(DataOptions, path).seed == 5
    @test read_options(DataOptions, (write_options(path, DataOptions()); path)).missing_uncertainty ===
          :median
    rm(path)
    @test_throws ArgumentError from_dict(HelmholtzOptions, Dict("bogus" => 1))
    # what TOML cannot hold is an error, not a silent loss
    @test_throws ArgumentError to_dict(ConstraintOptions(critical = sin))
    # show
    @test occursin("ridge", sprint(show, MIME("text/plain"), o))
    @test occursin("SolverOptions", sprint(show, o.solver))
    # parameters options
    po = ParametersOptions(patience = 20, keep_best = :validation, restarts = 2)
    @test ThermophysicalDB.backend_keywords(po).patience == 20
    @test !haskey(
        ThermophysicalDB.backend_keywords(ParametersOptions(backend = :clapeyron)),
        :maxiters,
    )
    @test_throws ArgumentError ParametersOptions(keep_best = :test)
    @test read_options(ParametersOptions, (write_options(path, po); path)).restarts == 2
    rm(path)
end
