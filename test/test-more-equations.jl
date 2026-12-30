@testitem "The parameters that each equation has" tags = [:clapeyron] begin
    using Clapeyron
    model(f, name; kwargs...) =
        ClapeyronModel(f([name]; kwargs...); molar_mass = :clapeyron)
    names(m) = keys(default_parameters(m).parameters)
    @test names(model(LJSAFT, "ethanol")) ==
          (:segment, :b, :T_tilde, :epsilon_assoc, :bondvol)
    @test names(model(SanchezLacombe, "carbon dioxide")) == (:segment, :vol, :epsilon)
    @test names(model(BACKSAFT, "methane")) == (:segment, :sigma, :epsilon)
    @test names(model(PCSAFT, "ethanol")) ==
          (:segment, :sigma, :epsilon, :epsilon_assoc, :bondvol)
    for equation in (ADPCSAFT, DAPT)
        found = names(model(equation, "water"))
        @test issubset((:sigma, :epsilon, :epsilon_assoc, :theta_c), found)
    end
    # every one has its entry in the catalogue, with the same start
    m = model(LJSAFT, "ethanol")
    entries = Dict(e.name => e for e in parameter_catalogue(m).entries)
    @test all(n -> haskey(entries, n), names(m))
end

@testitem "A fit of the equations with other parameters" tags = [:clapeyron] begin
    using Clapeyron
    const TDB = ThermophysicalDB
    X = Base.get_extension(TDB, :ThermophysicalDBClapeyronExt)
    db = TDB.Database(TDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/m",
        authors = ["M, M."],
        year = 2001,
        title = "m",
    )
    for (f, name, key, temperatures) in (
        (LJSAFT, "ethanol", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", 290.0:10.0:340.0),
        (SanchezLacombe, "carbon dioxide", "CURLTUGMZLYLDI-UHFFFAOYSA-N", 225.0:5.0:260.0),
        (BACKSAFT, "methane", "VNWKTOKETHGBQD-UHFFFAOYSA-N", 110.0:5.0:140.0),
    )
        m = ClapeyronModel(f([name]); molar_mass = :clapeyron)
        e = add_experiment!(r; components = [key])
        for T in temperatures
            rho = evaluate(m, "Mass density", 1.0e7, T; phase = "Liquid")
            add_measurement!(
                e;
                property = "Mass density",
                unit = "kg/m3",
                value = rho,
                temperature = T,
                pressure = 1.0e4,
                phase = "Liquid",
            )
        end
        d = fit_data(points(db; component = key), m; split = nothing)
        @test fit_loss(d, m) < 1.0e-12
        parameters, fixed = default_parameters(m)
        problem = TDB.FitProblem(d, m, parameters; fixed)
        θ = [first(s) for s in values(parameters)]
        same = problem.build(NamedTuple{keys(parameters)}(θ))
        @test fit_loss(d, same) < 1.0e-12
        # each parameter reaches the equation
        for i in eachindex(θ)
            other = copy(θ)
            other[i] *= 1.05
            changed = problem.build(NamedTuple{keys(parameters)}(other))
            keys(parameters)[i] in (:epsilon_assoc, :bondvol) && continue
            @test fit_loss(d, changed) > 1.0e-8
        end
    end
    # the cross terms follow the components, as in the constructor
    m = LJSAFT(["methane", "ethanol"])
    pair(m) = (m.params.b.values[1, 2], m.params.T_tilde.values[1, 2])
    fresh = deepcopy(m)
    for p in (fresh.params.b, fresh.params.T_tilde)
        p.ismissingvalues[1, 2] = p.ismissingvalues[2, 1] = true
    end
    X.recombine_model!(fresh)
    b, T̃ = fresh.params.b.values, fresh.params.T_tilde.values
    @test pair(fresh)[1] ≈ ((cbrt(b[1, 1]) + cbrt(b[2, 2])) / 2)^3
    @test pair(fresh)[2] ≈ sqrt(T̃[1, 1] * T̃[2, 2])
end

@testitem "A saturation point from the volume of the liquid" tags = [:clapeyron] begin
    using Clapeyron
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    P, Tb = "Vapor or sublimation pressure", "Boiling temperature at pressure P"
    H = "Molar enthalpy of vaporization or sublimation"
    # the start alone is near the equilibrium of an equation that Clapeyron solves
    pr = PCSAFT(["ethanol"])
    ps, vl, vv = Clapeyron.saturation_pressure(pr, 315.0)
    s = X.saturation_start(pr, 315.0, [1.0], true)
    @test s.p ≈ ps rtol = 0.1
    @test s.volumes[1] ≈ vl rtol = 0.01
    @test X.start_temperature(pr, ps) ≈ 315.0 rtol = 0.02
    @test X.saturation_start(pr, 900.0, [1.0], true) === nothing
    # an equation whose own start fails
    m = ClapeyronModel(softSAFT(["ethanol"]); molar_mass = :clapeyron)
    p = evaluate(m, P, 315.0)
    @test 1.0e4 < p < 4.0e4
    @test evaluate(m, Tb, p) ≈ 315.0 rtol = 1.0e-4
    @test 3.0e4 < evaluate(m, H, 315.0) < 6.0e4
    @test isnan(evaluate(m, P, 900.0))
    # bubble and dew points, with and without a measured value
    # (with association between the two, or the equation has two liquids)
    m = ClapeyronModel(
        softSAFT(["ethanol", "water"]; assoc_options = AssocOptions(; combining = :cr1));
        molar_mass = :clapeyron,
    )
    out = [NaN]
    near(property, given, x, guess) = first(
        ThermophysicalDB.evaluate_near!(out, m, property, ([given], [x], [1 - x]), [guess]),
    )
    bubble = near("Bubble pressure", 315.0, 0.5, 1.8e4)
    @test 1.0e4 < bubble < 4.0e4
    @test near("Bubble temperature", bubble, 0.5, 316.0) ≈ 315.0 rtol = 1.0e-4
    @test evaluate(m, "Bubble pressure", 315.0, 0.5, 0.5) ≈ bubble rtol = 1.0e-5
    _, _, _, y = X.saturation_state(X.bubble_pressure, m.model, 315.0, [0.5, 0.5], 1.8e4)
    @test near("Dew pressure", 315.0, y[1], 1.8e4) ≈ bubble rtol = 1.0e-4
end

@testitem "The equations that a fit cannot take" tags = [:clapeyron] begin
    using Clapeyron
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    check(m) = X.check_fittable(ClapeyronModel(m; molar_mass = :clapeyron))
    for m in (
        PR(["ethanol", "water"]),
        PCSAFT(["water"]),
        LKP(["methane"]),
        NRTL(["ethanol", "water"]),
    )
        @test check(m).model === m
    end
    @test_throws "parameters belong to groups" check(HeterogcPCPSAFT(["ethanol"]))
    @test_throws "parameters belong to groups" default_parameters(
        ClapeyronModel(HeterogcPCPSAFT(["ethanol"]); molar_mass = :clapeyron),
    )
    @test_throws "predictive" X.plan_model(SPUNG, ["ethane"], (;))
    @test_throws "no parameters to fit" check(TillnerRothFriend())
    # an equation that gives no number, whatever the reason
    broken = PR(["ethanol"])
    broken.params.a.values .= NaN
    broken.params.b.values .= NaN
    @test_throws "does not calculate PR + PRAlpha" check(broken)
end
