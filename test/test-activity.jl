@testitem "The deviation of each property of a fit" tags = [:unit, :fast] begin
    using ThermophysicalDB
    using ThermophysicalDB: deviation_of, deviation_text, pooled_groups, property_deviations
    gamma, dilute = "Activity coefficient", "Activity coefficient at infinite dilution"
    rho = "Mass density"
    # the logarithm for a positive property and `:asinh` for one that changes sign
    d = property_deviations(PropertyDeviations())
    @test deviation_of(d, gamma).kind === :log && deviation_of(d, dilute).kind === :log
    @test deviation_of(d, rho).kind === :log
    @test deviation_of(d, "Excess molar enthalpy (molar enthalpy of mixing)").kind ===
          :asinh
    @test deviation_of(d, "2nd virial coefficient").kind === :asinh
    # with a default of the user, the activity coefficients keep the logarithm
    relative = PropertyDeviations(; default = :relative)
    @test deviation_of(relative, rho).kind === :relative
    @test deviation_of(relative, gamma).kind === :log
    # one deviation given by the user is that of every property
    one_ = property_deviations(DeviationSpec(:smape))
    @test deviation_of(one_, gamma).kind === :smape &&
          deviation_of(one_, rho).kind === :smape
    # a dictionary changes the properties that it names
    some = property_deviations(Dict(rho => :absolute, gamma => DeviationSpec(:srl)))
    @test deviation_of(some, rho).kind === :absolute
    @test deviation_of(some, gamma).kind === :srl &&
          deviation_of(some, dilute).kind === :log
    @test deviation_of(property_deviations(rho => :log), rho).kind === :log
    @test deviation_of(property_deviations((rho => :log,)), rho).kind === :log
    all_log = PropertyDeviations(rho => :smae; default = :log)
    @test deviation_of(all_log, "Viscosity").kind === :log
    @test_throws ArgumentError property_deviations(Dict(rho => 2.0))
    @test_throws ArgumentError property_deviations(Dict(:rho => :log))
    @test_throws ArgumentError property_deviations(3)
    # the unit of an absolute deviation does not add up with percent
    @test pooled_groups(some, [rho, gamma]) == [false, true]
    @test pooled_groups(property_deviations(DeviationSpec(:absolute)), [rho, gamma]) ==
          [true, true]
    @test deviation_text(d, [rho]) == ("ln(exp / calc)", "%")
    text, unit = deviation_text(some, [rho, gamma])
    @test occursin("exp - calc in unit of the property (Mass density)", text) && unit == "%"
end

@testitem "A fit with another deviation for one property" setup = [FitFixture] tags =
    [:unit, :fast] begin
    using ThermophysicalDB
    using ThermophysicalDB: deviation_value
    model = FunctionModel(
        "Mass density" => ((p, T) -> 900.0 - T / 2),
        "Viscosity" => ((p, T) -> 3.0),
    )
    data = fit_data(FitFixture.fit_db(), model; split = nothing)
    chosen = Dict("Viscosity" => :absolute)
    parts = fit_residuals(data, model; deviation = chosen)
    for (g, r) in zip(data.groups, parts)
        calc = [
            evaluate(model, g.property, map(c -> c[i], g.conditions)...) for i = 1:length(g)
        ]
        expected = g.property == "Viscosity" ? g.y .- calc : 100 .* log.(g.y ./ calc)
        @test r ≈ expected
    end
    # the loss of the fit is the sum of the losses of the groups, each with its deviation
    for loss in (SquaredLoss(), HuberLoss(0.5))
        by_hand =
            sum(sum(ThermophysicalDB.loss_value.(Ref(loss), r)) / length(r) for r in parts)
        @test fit_loss(data, model; loss, deviation = chosen) ≈ by_hand
    end
    # the pooled statistics leave the group with another unit out
    sse, n = ThermophysicalDB.pooled_deviation(
        data,
        model,
        :all,
        ThermophysicalDB.property_deviations(chosen),
    )
    @test n == sum(length(g) for g in data.groups if g.property != "Viscosity")
end

@testmodule ActivityFixture begin
    using ThermophysicalDB, Clapeyron
    const ETHANOL = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
    const WATER = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
    const NAMES = ["ethanol", "water"]
    const KEYS = [ETHANOL, WATER]
    const GAMMA = "Activity coefficient"
    const DILUTE = "Activity coefficient at infinite dilution"
    const ACTIVITY = "(Relative) activity"

    nrtl(a12, a21, b12, b21) = NRTL(
        NAMES;
        puremodel = PR,
        userlocations = (;
            a = [0.0 a12; a21 0.0],
            b = [0.0 b12; b21 0.0],
            c = [0.0 0.3; 0.3 0.0],
        ),
    )
    const TRUTH = nrtl(-0.4, 1.1, 150.0, 250.0)

    # The points of a table with the columns of `table(...; mixture = true)`, from rows
    # `(; property, component, x, T, value, ...)`.
    function source(rows)
        n = length(rows)
        of(name, default) = [get(r, name, default) for r in rows]
        columns = (;
            source = fill("test", n),
            doi = fill("10.0/activity", n),
            year = fill(2026, n),
            components = fill("ethanol + water", n),
            xkind = fill("Mole fraction", n),
            property = String.(of(:property, GAMMA)),
            method = fill("", n),
            phase = String.(of(:phase, "Liquid")),
            temperature = Float64.(of(:T, 320.0)),
            pressure = Float64.(of(:p, NaN)),
            x1 = Float64.(of(:x, NaN)),
            x2 = 1 .- Float64.(of(:x, NaN)),
            x3 = fill(NaN, n),
            value = Float64.(of(:value, 1.0)),
            unit = String.(of(:unit, "1")),
            unc = fill(NaN, n),
            unc_k = fill(NaN, n),
            unc_level = fill(NaN, n),
            unc_k2 = fill(NaN, n),
            compound1 = fill(ETHANOL, n),
            compound2 = fill(WATER, n),
            compound3 = fill("", n),
            xphase1 = fill("Liquid", n),
            xphase2 = fill("Liquid", n),
            xphase3 = fill("", n),
            property_component = fill("", n),
            property_compound = [k == 0 ? "" : KEYS[k] for k in of(:component, 1)],
            phases = fill("Liquid", n),
            experiment = ones(Int, n),
            given1 = Float64.(of(:given1, NaN)),
            given2 = Float64.(of(:given2, NaN)),
            given3 = fill(NaN, n),
            given_kind = String.(of(:kind, "Mole fraction")),
            standard_state = String.(of(:state, "Pure compound")),
        )
        return ThermophysicalDB.PointTable(columns)
    end

    data(rows, model; kwargs...) =
        fit_data(source(rows), model; split = nothing, component_keys = KEYS, kwargs...)
end

@testitem "Activity coefficients and activities of a mixture as data of a fit" setup =
    [ActivityFixture] tags = [:unit] begin
    using ThermophysicalDB, Clapeyron
    using .ActivityFixture: ACTIVITY, DILUTE, GAMMA, TRUTH, data
    m = ClapeyronModel(TRUTH; molar_mass = [0.046069, 0.018015])
    g(x, T) = Clapeyron.activity_coefficient(TRUTH, 101325.0, T, [x, 1 - x])
    M = Clapeyron.mw(TRUTH)
    x_solution = 2.0 / (2.0 + 1000 / M[2])     # 2 mol of ethanol in a kilogram of water
    rows = [
        (; component = 1, x = 0.0, value = g(0.0, 320.0)[1]),
        # at infinite dilution the coefficient relative to that state would be 1
        (;
            component = 2,
            x = 1.0,
            value = g(1.0, 320.0)[2],
            state = "Infinite dilution solute",
        ),
        (; component = 1, x = 0.3, value = g(0.3, 320.0)[1], p = 500.0),
        (; component = 2, x = 0.3, value = g(0.3, 320.0)[2]),
        (; property = ACTIVITY, component = 2, x = 0.4, value = 0.6 * g(0.4, 320.0)[2]),
        (;
            property = ACTIVITY,
            component = 2,
            given1 = 2.0,
            kind = "Molality, mol/kg",
            value = (1 - x_solution) * g(x_solution, 320.0)[2],
        ),
        # left out: another standard state, no component, not positive, an absent component, a gas
        (; component = 1, x = 0.3, value = 2.0, state = "Infinite dilution solute"),
        (; component = 0, x = 0.3, value = 2.0),
        (; component = 1, x = 0.3, value = 0.0),
        (; property = ACTIVITY, component = 1, x = 0.0, value = 0.5),
        (; component = 1, x = 0.3, value = 2.0, phase = "Gas"),
    ]
    d = data(rows, m)
    count_of = Dict(q.property => length(q) for q in d.groups)
    @test count_of == Dict(DILUTE => 2, GAMMA => 2, ACTIVITY => 2)
    @test d.skipped == 5
    # the points without a pressure take the atmospheric one
    pressures = only(q for q in d.groups if q.property==GAMMA).conditions[1]
    @test sort(pressures) ≈ [101325.0, 500000.0]
    @test fit_loss(d, m) < 1e-8
    # each group has its own weight
    weighted = data(rows, m; group_weights = Dict(DILUTE => 0.25))
    @test only(q for q in weighted.groups if q.property == DILUTE).scale == 0.25
    # an equation of state gives the limit too, where Clapeyron alone has no value
    pr = ClapeyronModel(PR(["ethanol", "water"]); molar_mass = :clapeyron)
    limit = evaluate(pr, DILUTE, 101325.0, 323.15, 1, 0.0, 1.0; phase = "Liquid")
    near = Clapeyron.activity_coefficient(
        pr.model,
        101325.0,
        323.15,
        [1e-6, 1 - 1e-6];
        phase = :liquid,
    )
    @test limit ≈ near[1] rtol = 1e-3
    @test isnan(evaluate(pr, DILUTE, 101325.0, 323.15, 3, 0.0, 1.0; phase = "Liquid"))
end

@testitem "The molar masses that convert a molality" tags = [:unit] begin
    using Clapeyron
    const T = ThermophysicalDB
    const WATER, SUGAR = "XLYOFNOQVPJJNP-UHFFFAOYSA-N", "CZMRCDWAGMRECN-UGDNZRGBSA-N"
    compounds = T.CompoundDB()
    T.insert_record!(compounds; names = ["water"], molar_mass = 18.01528, inchikey = WATER)
    # another key than that of the measurements, so only the name finds it
    T.insert_record!(
        compounds;
        names = ["D-sucrose"],
        molar_mass = 342.29648,
        inchikey = "CZMRCDWAGMRECN-UHFFFAOYSA-N",
    )
    source = link_compounds!(T.Database(T.Member[]), compounds)
    tables = (a = [0.0 0.0; 0.0 0.0], b = [0.0 0.0; 0.0 0.0], c = [0.0 0.3; 0.3 0.0])
    nrtl(molar_mass) = ClapeyronModel(
        NRTL(["water", "D-sucrose"]; puremodel = BasicIdeal, userlocations = tables);
        molar_mass,
    )
    @test T.known_masses(nrtl(:clapeyron), [WATER, SUGAR], source) ≈ [18.01528, 342.29648]
    # without a compound database, the masses of the model, when it has them
    @test T.known_masses(nrtl(:clapeyron), [WATER, SUGAR], nothing) === nothing
    given = nrtl([0.018, 0.342])
    @test T.known_masses(given, [WATER, SUGAR], nothing) ≈ [18.0, 342.0]
end

@testitem "The pairs start from the activity coefficients at infinite dilution" setup =
    [ActivityFixture] tags = [:unit] begin
    using ThermophysicalDB, Clapeyron
    using .ActivityFixture: KEYS, NAMES, TRUTH, nrtl, source
    dilute(k, T) = Clapeyron.activity_coefficient(
        TRUTH,
        101325.0,
        T,
        k == 1 ? [0.0, 1.0] : [1.0, 0.0],
    )[k]
    rows = [
        (; component = k, x = k == 1 ? 0.0 : 1.0, T, value = dilute(k, T)) for k = 1:2
        for T = 300.0:10.0:360.0
    ]
    options = (; split = nothing, component_keys = KEYS)
    blank = ClapeyronModel(nrtl(0.0, 0.0, 0.0, 0.0); molar_mass = :clapeyron)
    plan = fit_plan(source(rows), blank; options...)
    origin = Dict(e.name => e.origin for e in plan.catalogue)
    @test origin[:a12] === :dilution && origin[:b21] === :dilution
    @test fit_loss(plan.data, plan.model) < 1e-2 * fit_loss(plan.data, blank)
    # the model of the user is not changed
    @test all(iszero, blank.model.params.a.values)
    result = fit_model(plan; log = nothing)
    @test result.losses.train < 1e-3
    @test occursin("ln(exp / calc)", fit_report(result).title)
    # a pair that has parameters keeps them as its start
    published = ClapeyronModel(nrtl(-0.2, 1.0, 100.0, 200.0); molar_mass = :clapeyron)
    kept = fit_plan(source(rows), published; options...)
    @test first(kept.parameters.a12) == -0.2 && first(kept.parameters.b21) == 200.0
    # the non-randomness is silent while `a` and `b` are zero, and not off that start
    T = ThermophysicalDB
    all_free =
        fit_plan(source(rows), blank; free = (:a12, :a21, :b12, :b21, :c12), options...)
    problem = T.fit_problem(all_free)
    names = collect(T.free_names(problem.space))
    silent = [n === :c12 ? 0.3 : 0.0 for n in names]
    size_of_c(effects) = T.column_norm(effects[:, findfirst(==(:c12), names)])
    @test size_of_c(T.parameter_effects(problem, silent)) < T.LEAST_EFFECT
    @test size_of_c(T.start_effects(problem, silent)) > T.LEAST_EFFECT
    # the `k` of an equation of state
    zero_k = PR(NAMES)
    Clapeyron.set_k!(zero_k, zeros(2, 2))
    pr = ClapeyronModel(zero_k; molar_mass = :clapeyron)
    started = fit_plan(source(rows), pr; options...)
    @test !iszero(first(started.parameters.k12))
    @test fit_loss(started.data, started.model) < fit_loss(started.data, pr)
    # a name that the data do not have would do nothing
    @test_logs (:warn, r"Mass densty") match_mode = :any fit_plan(
        source(rows),
        blank;
        options...,
        deviation = Dict("Mass densty" => :log),
    )
end

@testitem "The excess heat capacity of a mixture" setup = [ActivityFixture] tags = [:unit] begin
    using ThermophysicalDB, Clapeyron
    using .ActivityFixture: TRUTH
    cp = "Excess molar heat capacity"
    for model in (TRUTH, PR(["ethanol", "water"]), PCSAFT(["ethanol", "water"]))
        m = ClapeyronModel(model; molar_mass = :clapeyron)
        value = evaluate(m, cp, 101325.0, 320.0, 0.3, 0.7; phase = "Liquid")
        expected =
            Clapeyron.excess(model, 101325.0, 320.0, [0.3, 0.7], isobaric_heat_capacity)
        @test value ≈ expected rtol = 1e-3
    end
end

@testitem "The deviation of a property that changes sign" tags = [:unit, :fast] begin
    using ThermophysicalDB, ForwardDiff
    using ThermophysicalDB: deviation_value, with_scale
    spec = DeviationSpec(:asinh; unit = :fraction, scale = 1.0)
    # far from zero it is the logarithm, for both signs
    @test deviation_value(spec, 2.0e4, 1.0e4) ≈ log(2) rtol = 1.0e-7
    @test deviation_value(spec, -2.0e4, -1.0e4) ≈ -log(2) rtol = 1.0e-7
    # close to zero it is the difference over twice the scale
    @test deviation_value(spec, 1.0e-3, -2.0e-3) ≈ 1.5e-3 rtol = 1.0e-5
    @test deviation_value(spec, 0.0, 0.0) == 0
    # a model with the wrong sign has a finite deviation that says which way to go
    @test deviation_value(spec, 100.0, -100.0) > deviation_value(spec, 100.0, -10.0) > 0
    # its slope in the calculated value is never zero or infinite, also at zero
    slope(c) = ForwardDiff.derivative(x -> deviation_value(spec, 1.0, x), c)
    @test slope(0.0) ≈ -0.5
    @test all(c -> -0.5 <= slope(c) < 0, (-1.0e3, -1.0, 1.0, 1.0e3))
    # without a scale it is 10 % of the median of the measured sizes, without zeros and NaN
    measured = [-10.0, 0.0, 20.0, 30.0, NaN]
    @test with_scale(DeviationSpec(:asinh), measured).scale ≈ 2.0
    @test with_scale(spec, measured) === spec
    @test with_scale(DeviationSpec(:log), measured) === DeviationSpec(:log)
    @test with_scale(DeviationSpec(:asinh), [0.0, 0.0]).scale == 1.0
    @test deviation([20.0, -10.0], [10.0, 10.0]; kind = :asinh, scale = 2.0) ≈
          100 .* [asinh(5) - asinh(2.5), -2asinh(2.5)]
    @test deviation(measured, zeros(5); kind = :asinh)[3] ≈ 100 * asinh(5)
    @test_throws ArgumentError DeviationSpec(:asinh; scale = 0.0)
    @test_throws ArgumentError DeviationSpec(:asinh; scale = Inf)
end

@testitem "The scale of a group is that of all its points" tags = [:unit, :fast] begin
    using ThermophysicalDB
    using ThermophysicalDB: FitGroup, deviation_of
    # the training points are small and the test points large
    y = [1.0, -2.0, 3.0, 40.0, 50.0]
    T = collect(300.0:304.0)
    name = "Excess molar enthalpy (molar enthalpy of mixing)"
    group = FitGroup(
        name,
        "Liquid",
        "J/mol",
        1.0,
        (:temperature,),
        (T,),
        y,
        ones(Int32, 5),
        (1:3, 4:3, 4:5),
        1.0,
    )
    spec = deviation_of(PropertyDeviations(), group)
    @test spec.kind === :asinh && spec.scale ≈ 0.3
end
