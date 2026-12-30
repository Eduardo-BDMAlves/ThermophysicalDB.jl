@testsnippet DepartureData begin
    using ThermophysicalDB, Clapeyron
    const CO2 = "CURLTUGMZLYLDI-UHFFFAOYSA-N"
    const CH4 = "VNWKTOKETHGBQD-UHFFFAOYSA-N"
    const PAIR = ["carbon dioxide", "methane"]
    # the departure function that the data come from: the generalized one of GERG-2008, scaled
    const TRUE_N = 0.3 .* ThermophysicalDB.GERG2008_GENERALIZED_N
    true_departure() = MultifluidDeparture(:gerg2008_generalized; n = TRUE_N)
    # GERG-2008 with that departure function in place of its own for the pair (and the reducing
    # functions of GERG-2008)
    function true_spec()
        row = only(multifluid_pairs(MultifluidSpec(PAIR; base = :GERG2008)))
        pair = MultifluidPair(
            PAIR...;
            beta_T = row.beta_T,
            gamma_T = row.gamma_T,
            beta_v = row.beta_v,
            gamma_v = row.gamma_v,
            origin = :published,
            departure = true_departure(),
        )
        return MultifluidSpec(PAIR; base = :GERG2008, pairs = [pair])
    end

    # Bubble and dew points and liquid densities of carbon dioxide + methane from a model.
    function departure_database(truth)
        db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
        add_database!(db, "lit"; kind = :literature, dir = mktempdir())
        r = add_reference!(
            db;
            database = "lit",
            doi = "10.1/departure",
            authors = ["A, A."],
            year = 2001,
            title = "departure",
        )
        e = add_experiment!(r; components = [CO2, CH4])
        for T in (220.0, 240.0, 260.0), x in (0.6, 0.75, 0.9)
            z = [x, 1 - x]
            pb = first(Clapeyron.bubble_pressure(truth, T, z))
            pd = first(Clapeyron.dew_pressure(truth, T, z))
            (isfinite(pb) && isfinite(pd)) || continue
            for (value, phase) in ((pb, "Liquid"), (pd, "Gas"))
                add_measurement!(
                    e;
                    property = "Vapor or sublimation pressure",
                    unit = "kPa",
                    value = value / 1000,
                    temperature = T,
                    composition = (x,),
                    phase,
                )
            end
            for p in (10.0e6, 20.0e6)
                add_measurement!(
                    e;
                    property = "Mass density",
                    unit = "kg/m3",
                    value = mass_density(truth, p, T, z; phase = :liquid),
                    temperature = T,
                    pressure = p / 1000,
                    composition = (x,),
                    phase = "Liquid",
                )
            end
        end
        return db
    end
end

@testitem "MultifluidDeparture: a departure function in the description of a model" tags =
    [:clapeyron] setup = [DepartureData] begin
    d = true_departure()
    @test d.n == TRUE_N && d.d == ThermophysicalDB.GERG2008_GENERALIZED_D && d.F == 1.0
    @test MultifluidDeparture(:gerg2008_generalized).n ==
          ThermophysicalDB.GERG2008_GENERALIZED_N
    @test_throws DimensionMismatch MultifluidDeparture([1.0], [1.0, 2.0], [0.0])
    @test_throws "positive" MultifluidDeparture([1.0], [0.0], [1.0])
    @test_throws "structure" MultifluidDeparture(:unknown)
    @test occursin("10 power terms", sprint(show, d))

    # the departure function replaces the one of the base (GERG-2008 has one for the pair)
    spec = true_spec()
    @test only(multifluid_pairs(spec)).departure
    m = ClapeyronModel(spec).model
    S = Clapeyron.departure_functions(m)
    @test Clapeyron.SparseArrays.nnz(S) == 1
    # the same model by hand: the base with the departure function of the pair replaced
    ref = ClapeyronModel(MultifluidSpec(PAIR; base = :GERG2008)).model
    ref.mixing.params.beta_T.values .= m.mixing.params.beta_T.values
    ref.mixing.params.gamma_T.values .= m.mixing.params.gamma_T.values
    ref.mixing.params.beta_v.values .= m.mixing.params.beta_v.values
    ref.mixing.params.gamma_v.values .= m.mixing.params.gamma_v.values
    Sref = Clapeyron.SparseArrays.nonzeros(Clapeyron.departure_functions(ref))
    @test length(Sref) == 1
    Sref[1] = Clapeyron.create_departure(
        Dict(
            :type => "ResidualHelmholtzPower",
            :n => TRUE_N,
            :d => d.d,
            :t => d.t,
            :l => zeros(10),
        ),
        1.0,
    )
    for (V, T, z) in ((1.0e-4, 250.0, [0.7, 0.3]), (2.0e-3, 300.0, [0.4, 0.6]))
        @test Clapeyron.eos_res(m, V, T, z) ≈ Clapeyron.eos_res(ref, V, T, z) rtol = 1e-12
    end
    # in the other order of the components, the function is kept in the order of the base
    reversed = MultifluidSpec(reverse(PAIR); base = :GERG2008, pairs = spec.pairs)
    mr = ClapeyronModel(reversed).model
    @test Clapeyron.SparseArrays.nnz(Clapeyron.departure_functions(mr)) == 1
    @test Clapeyron.eos_res(mr, 1.0e-4, 250.0, [0.3, 0.7]) ≈
          Clapeyron.eos_res(m, 1.0e-4, 250.0, [0.7, 0.3]) rtol = 1e-12
    # a refit of the reducing functions keeps the departure function of the pair
    @test MultifluidSpec(spec, ["methane"]).pairs == MultifluidPair[]
    @test_throws "not a component" MultifluidSpec(spec, ["water"])
end

@testitem "fit_departure: the exact derivatives and the coefficients of the data" tags =
    [:clapeyron] setup = [DepartureData] begin
    E = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    truth = ClapeyronModel(true_spec())
    db = departure_database(truth.model)
    # the start: GERG-2008 with a departure function of zero coefficients for the pair
    start = MultifluidSpec(PAIR; base = :GERG2008)
    data = fit_data(
        points(db),
        ClapeyronModel(start);
        split = nothing,
        component_keys = [CO2, CH4],
    )
    @test ThermophysicalDB.npoints(data) >= 30

    # the derivative of each point in the coefficients is that of the refitted model
    zero_spec = E.with_departures(
        start,
        [(1, 2)],
        ThermophysicalDB.GERG2008_GENERALIZED_D,
        ThermophysicalDB.GERG2008_GENERALIZED_T,
        TRUE_N,
        "test",
    )
    model = deepcopy(ClapeyronModel(zero_spec).model)
    pairs = [
        E.ShiftPair(
            1,
            2,
            ThermophysicalDB.GERG2008_GENERALIZED_D,
            ThermophysicalDB.GERG2008_GENERALIZED_T,
            0,
        ),
    ]
    slots = E.departure_slots(model, pairs)
    points_ = E.departure_points(data, model, 2, :all, Float64[])
    h = 1.0e-5
    for q in eachindex(points_.row)
        dg = points_.groups[points_.group[q]]
        g = data.groups[dg.group]
        i = points_.row[q]
        gradient = zeros(10)
        E.set_coefficients!(model, pairs, slots, TRUE_N)
        value, _ = E.point_value!(gradient, model, pairs, 10, dg, g, i, 0.0)
        for k in (1, 6, 10)
            e = zeros(10)
            e[k] = h
            E.set_coefficients!(model, pairs, slots, TRUE_N .+ e)
            up, _ = E.point_value!(nothing, model, pairs, 10, dg, g, i, 0.0)
            E.set_coefficients!(model, pairs, slots, TRUE_N .- e)
            down, _ = E.point_value!(nothing, model, pairs, 10, dg, g, i, 0.0)
            @test gradient[k] ≈ (up - down) / (2h) rtol = 1e-4 atol = 1e-6 * abs(value)
        end
    end

    # the start of the fit is the loss of fit_loss, and the fit finds the coefficients
    fit = fit_departure(data, start; start = :zero, maxiters = 40)
    @test fit.history.loss[1] ≈ fit_loss(
        data,
        ClapeyronModel(
            E.with_departures(
                start,
                [(1, 2)],
                ThermophysicalDB.GERG2008_GENERALIZED_D,
                ThermophysicalDB.GERG2008_GENERALIZED_T,
                zeros(10),
                "zero",
            ),
        );
        subset = :all,
    ) rtol = 1e-8
    @test fit.retcode === :Success
    @test fit.losses.train < 1e-8 * fit.history.loss[1]
    @test fit.losses.train ≈ last(fit.history.loss) rtol = 1e-6
    @test fit.losses.validation === fit.losses.test === nothing
    @test fit.unsolved == 0 && fit.points == ThermophysicalDB.npoints(data)
    @test fit.names[1] === :n1_12 && length(fit.θ) == 10 && fit.start == zeros(10)
    pair = only(fit.spec.pairs)
    @test pair.origin === :fitted && pair.departure.n == fit.θ
    # the fitted model gives the values of the data
    deviations = reduce(vcat, fit_residuals(data, fit.model))
    @test maximum(abs, deviations) < 1e-4
    @test occursin("points", sprint(show, fit))

    # a ridge keeps the coefficients at the start where the data do not set them
    ridged = fit_departure(data, start; start = :zero, ridge = 1e6, maxiters = 5)
    @test sum(abs2, ridged.θ) < sum(abs2, fit.θ)
    # the same fit as a problem of `fit_parameters`, with the balance and the rules of every fit
    problem = departure_problem(data, start; start = :zero)
    # (the loss of these exact data is zero but for the rounding)
    @test objective(problem, fit.θ) ≈ fit.losses.train atol = 1.0e-12
    result = fit_parameters(problem; backend = :least_squares, maxiters = 40)
    @test result.θ == fit.θ && fit.result.problem.build.structure === :gerg2008_generalized
    wider = with_fitted_pairs(
        MultifluidSpec([reverse(PAIR)..., "nitrogen"]; base = :GERG2008),
        result,
    )
    @test only(wider.pairs).departure.n == fit.θ && only(wider.pairs).origin === :fitted
    @test_throws "not one of the description" with_fitted_pairs(
        MultifluidSpec(["methane", "nitrogen"]; base = :GERG2008),
        result,
    )
    parts = fit_data(
        points(db),
        ClapeyronModel(start);
        split = (0.7, 0.3, 0.0),
        component_keys = [CO2, CH4],
    )
    balanced = fit_departure(
        parts,
        start;
        start = :zero,
        balance = :auto,
        balance_rounds = 1,
        keep_best = :validation,
        ridge = 1.0e-3,
    )
    @test length(balanced.history.weights) == 2
    @test balanced.losses.validation isa Float64
    @test length(balance_report(balanced)) == 2 * length(parts.groups)
    @test [r.weight for r in group_report(balanced)] ≈ balanced.history.weights[end]
    @test_throws "fixed" fit_parameters(
        FitProblem(
            data,
            problem.build,
            ParameterSpace([n => 0.0 for n in fit.names]; fixed = (:n1_12,)),
        );
        backend = :least_squares,
    )

    struct OtherLoss <: ThermophysicalDB.AbstractLoss end
    @test_throws "SquaredLoss" fit_departure(data, start; loss = OtherLoss())
    @test_throws "not two different components" fit_departure(data, start; pairs = [(1, 1)])
end

@testitem "fit_departure: the compositions of two phases and the tie lines" tags =
    [:clapeyron] setup = [DepartureData] begin
    const T = ThermophysicalDB
    E = Base.get_extension(T, :ThermophysicalDBClapeyronExt)
    names = ["carbon dioxide", "methane", "nitrogen"]
    spec(components) = E.with_departures(
        MultifluidSpec(components; base = :GERG2008),
        [(i, j) for i in eachindex(components) for j = (i+1):length(components)],
        T.GERG2008_GENERALIZED_D,
        T.GERG2008_GENERALIZED_T,
        repeat(TRUE_N, length(components) == 2 ? 1 : 3),
        "test",
    )
    group(m, property, phase, conditions, y) = FitGroup(
        property,
        phase,
        "1",
        1.0,
        T.model_args(m, property),
        map(c -> [Float64(c)], conditions),
        [Float64(y)],
        Int32[1],
        (1:1, 2:1, 2:1),
        1.0,
    )
    together(groups) =
        FitData(groups, ["test"], UInt8[], :stratified, true, 0, T.OutlierResult[])
    binary, ternary = ClapeyronModel(spec(names[1:2])), ClapeyronModel(spec(names))
    # near the phases of the model: the solution of the flash does not need the exact ones
    t, p = 230.0, 4.0e6
    x, y = E.flash_state(binary.model, t, p, 1, 0.7)
    names2 = first.(E.COMPOSITION_PROPERTIES)
    two = together([
        group(binary, E.FLASH_PROPERTY, "Liquid", (t, p, 1), x[1] + 0.01),
        group(binary, E.FLASH_PROPERTY, "Gas", (t, p, 2), y[2] - 0.01),
        group(binary, names2[1], "Gas", (t, 1, 0.9, 0.1), 0.5),
        group(binary, names2[2], "Gas", (p, 2, 0.9, 0.1), 0.5),
        group(binary, names2[3], "Liquid", (t, 1, 0.5, 0.5), 0.9),
        group(binary, names2[4], "Liquid", (p, 1, 0.5, 0.5), 0.9),
    ])
    liquid, gas =
        E.tie_line_state(ternary.model, t, p, [0.9, 0.07, 0.03], [0.4, 0.3, 0.3], 2)
    tie(k, own, other, which) =
        group(ternary, E.TIE_LINE_PROPERTY, "", (t, p, k, which, own..., other...), own[k])
    three =
        together([tie(1, liquid, gas, 2), tie(3, liquid, gas, 2), tie(2, gas, liquid, 1)])
    # two liquids and a vapor of nitrogen + ethane, which the equation has at 125 K
    cold = ClapeyronModel(spec(["nitrogen", "ethane"]))
    state = E.three_phase_state(E.Clapeyron.VLLE_pressure, cold.model, 125.0, NaN)
    p3, fractions = state.value, map(first, state.compositions)
    at_t, at_p = E.THREE_PHASE_FRACTIONS
    boiling = together([
        group(cold, E.THREE_PHASE_PRESSURE, "", (125.0,), 1.05p3),
        group(cold, E.THREE_PHASE_TEMPERATURE, "", (p3,), 124.0),
        group(cold, at_t, "Liquid mixture 1", (125.0, 1), fractions[1] + 0.01),
        group(cold, at_t, "Liquid mixture 2", (125.0, 2), 1 - fractions[2] + 0.01),
        group(cold, at_p, "Gas", (p3, 1), fractions[3]),
    ])
    for (m, data) in ((binary, two), (ternary, three), (cold, boiling))
        nc = length(m.components)
        model = deepcopy(m.model)
        indices = [(i, j) for i = 1:nc for j = (i+1):nc]
        pairs = [
            E.ShiftPair(
                i,
                j,
                T.GERG2008_GENERALIZED_D,
                T.GERG2008_GENERALIZED_T,
                10 * (q - 1),
            ) for (q, (i, j)) in enumerate(indices)
        ]
        slots = E.departure_slots(model, pairs)
        nθ = 10 * length(pairs)
        θ = repeat(TRUE_N, length(pairs))
        points_ = E.departure_points(data, model, nc, :all, Float64[])
        for q in eachindex(points_.row)
            dg, g = points_.groups[points_.group[q]], data.groups[points_.group[q]]
            at(θ, gradient = nothing) = begin
                E.set_coefficients!(model, pairs, slots, θ)
                E.point_value!(gradient, model, pairs, nθ, dg, g, 1, 0.0)
            end
            gradient = zeros(nθ)
            value, estimated = at(θ, gradient)
            @test isfinite(value) && !estimated
            # the value is that of the model of a fit
            out = [NaN]
            T.evaluate_near!(out, m, g.property, g.conditions, g.y; phase = g.phase)
            @test value ≈ only(out) rtol = 1e-6
            for k in (1, 6, nθ - 4)
                step = [j == k ? 1.0e-4 : 0.0 for j = 1:nθ]
                slope = (first(at(θ + step)) - first(at(θ - step))) / 2.0e-4
                @test gradient[k] ≈ slope rtol = 1e-3 atol = 1e-6 * max(1, value)
            end
        end
    end
end

@testitem "with_estimated_pairs and fit_multifluid" tags = [:clapeyron] setup =
    [DepartureData] begin
    file = joinpath(
        pkgdir(Clapeyron),
        "database",
        "Empiric",
        "GERG2008",
        "pures",
        "propane~n-propane.json",
    )
    propane = MultifluidPure("propane", file; source = "GERG-2008")
    spec = MultifluidSpec(["propane", PAIR...]; base = :EOS_CG, pures = [propane])
    estimated = with_estimated_pairs(spec)
    rows = multifluid_pairs(estimated)
    @test [r.origin for r in rows] == [:estimated, :estimated, :published]
    m = ClapeyronModel(spec).model
    Tc, vc = m.params.Tr.values, m.params.Vr.values
    @test rows[1].gamma_T ≈ (Tc[1] + Tc[2]) / (2 * sqrt(Tc[1] * Tc[2]))
    @test rows[1].gamma_v ≈ 4 * (vc[1] + vc[2]) / (cbrt(vc[1]) + cbrt(vc[2]))^3
    @test rows[1].beta_T == rows[1].beta_v == 1.0
    # the reducing temperature of the pair is linear in the composition
    me = ClapeyronModel(estimated).model
    x = [0.3, 0.7, 0.0]
    @test Clapeyron.T_scale(me, x, me.mixing, 1.0) ≈ 0.3 * Tc[1] + 0.7 * Tc[2] rtol = 1e-12
    @test with_estimated_pairs(estimated) === estimated
    @test_throws "rule" with_estimated_pairs(spec; rule = :other)

    # by default only the pairs without values get reducing functions of their own
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    new_pair(s) = MultifluidSpec(s, ["propane", PAIR[1]])
    @test X.reducing_optimizer(:auto, new_pair(spec)) === :robust
    @test X.reducing_optimizer(:auto, new_pair(estimated)) === :robust
    @test X.reducing_optimizer(:auto, MultifluidSpec(spec, PAIR)) === nothing
    @test X.reducing_optimizer(nothing, new_pair(spec)) === nothing
    @test X.reducing_optimizer(:robust, MultifluidSpec(spec, PAIR)) === :robust

    # the binary of the data, fitted pair by pair (one pair: no joint fit)
    db = departure_database(ClapeyronModel(true_spec()).model)
    base = MultifluidSpec(PAIR; base = :GERG2008)
    fit = fit_multifluid(db, base; split = nothing, min_points = 10, loss = SquaredLoss())
    @test only(fit.pairs).status === :fitted && fit.joint === nothing
    @test only(fit.pairs).departure isa DepartureFit
    @test isempty(only(fit.pairs).reducing)
    @test only(fit.spec.pairs).departure.n == only(fit.pairs).departure.θ
    @test occursin("1 of 1 pairs fitted", sprint(show, fit))
    same = fit_multifluid(
        db,
        base;
        split = (0.7, 0.3, 0.0),
        min_points = 10,
        data_options = (; weights = :uncertainty),
        fit_options = (; balance = :auto, balance_rounds = 1, patience = 5),
    )
    @test length(only(same.pairs).departure.history.weights) == 2
    few = fit_multifluid(db, base; split = nothing, min_points = 1000)
    @test only(few.pairs).status === :few_points
end

@testitem "fit_model of a multifluid model improves published pairs" tags = [:clapeyron] setup =
    [DepartureData] begin
    db = departure_database(ClapeyronModel(true_spec()).model)
    plan = fit_plan(db, GERG2008, PAIR; min_points = 10)
    @test plan isa MultifluidPlan
    row = only(plan.pairs)
    @test row.selected && row.departure && row.origin === :published
    text = sprint(show, MIME("text/plain"), plan)
    @test occursin("carbon dioxide + methane", text) && occursin("fitted", text)
    @test occursin("every stage is kept", text)
    @test only(edit_plan(plan; pairs = PAIR |> Tuple).pairs).selected
    @test edit_plan(plan; departure = false).options.departure == false
    @test_throws "no option" edit_plan(plan; other = 1)
    @test_throws "chooses the points" edit_plan(plan; properties = ["Mass density"])
    @test_throws "not two different" edit_plan(plan; pairs = [("methane", "water")])
    @test_throws "`min_points`" fit_plan(db, GERG2008, PAIR; min_points = 1000)
    # the parameters of the pairs by name are the plan of the common solver
    @test fit_plan(db, GERG2008, PAIR; pairs = (:beta_T, :gamma_T)) isa FitPlan

    # the losses compared below are those of the fit without the balance of the groups
    plain = edit_plan(plan; fit_options = (; balance = :none))
    fit = fit_model(plain; maxiters = 10, log = :quiet)
    @test fit isa MultifluidFit
    @test only(fit.pairs).status === :fitted
    before, after = only(fit.losses)
    @test after < before / 5
    @test !isempty(only(fit.pairs).reducing)
    @test occursin("->", sprint(show, MIME("text/plain"), fit))
    # the limit of iterations reaches every stage
    io = IOBuffer()
    fit_model(plain; maxiters = 2, log = FitLog(; level = :normal, io))
    text = String(take!(io))
    @test occursin("at most 2 iterations", text)
    # each pair has a summary of its data and of the model that it starts from
    @test occursin("fit: pair ", text) && occursin("stages: ", text)
    @test occursin("initial model: its deviation from the training points", text)

    # the result is that of the fit also when the start is better, as is the model of the data:
    # `losses` has both for the user
    worse = fit_multifluid(
        db,
        true_spec();
        reducing = :robust,
        min_points = 10,
        maxiters = 3,
        ridge = 1.0e3,
    )
    row = only(worse.pairs)
    before, after = only(worse.losses)
    @test row.status === :fitted && after > before
    @test only(worse.spec.pairs).departure.n == row.departure.θ
end

@testitem "fit_model of a multifluid model with a fluid that has no equation" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    const HEXANOL = "ZSIAUFGUXNUGDI-UHFFFAOYSA-N"
    const CO2 = "CURLTUGMZLYLDI-UHFFFAOYSA-N"
    names = ["1-hexanol", "carbon dioxide"]
    keys_ = [HEXANOL, CO2]
    pure, mixture = PR(["1-hexanol"]), PR(names)
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/hexanol",
        authors = ["H, H."],
        year = 2001,
        title = "hexanol",
    )
    density(e, value, T, p; more...) = add_measurement!(
        e;
        property = "Mass density",
        unit = "kg/m3",
        phase = "Liquid",
        temperature = T,
        pressure = p / 1000,
        value,
        more...,
    )
    vapor(e, value, T; more...) = add_measurement!(
        e;
        property = "Vapor or sublimation pressure",
        unit = "kPa",
        phase = "Liquid",
        temperature = T,
        value = value / 1000,
        more...,
    )
    e = add_experiment!(r; components = [HEXANOL])
    for T in range(300, 560; length = 20)
        ps = first(saturation_pressure(pure, T))
        vapor(e, ps, T)
        for p in (1.2 * ps + 1.0e5, 1.0e7, 3.0e7)
            density(e, mass_density(pure, p, T; phase = :liquid), T, p)
        end
    end
    e = add_experiment!(r; components = keys_)
    for T in (340.0, 400.0, 450.0), x in (0.7, 0.8, 0.9)
        z, composition = [x, 1 - x], (x,)
        pb = first(bubble_pressure(mixture, T, z))
        isfinite(pb) || continue
        vapor(e, pb, T; composition)
        for p in (3.0e7, 5.0e7)
            density(e, mass_density(mixture, p, T, z; phase = :liquid), T, p; composition)
        end
    end

    # without an equation, the plan starts from the structure of propane and what is known of the fluid
    plan = fit_plan(
        db,
        SingleFluid,
        ["1-hexanol"];
        component_keys = [HEXANOL],
        acentric = 0.57,
        molar_mass = 102.177,
    )
    @test !plan.options.saturation.from_start && length(plan.terms) == 18
    @test plan.critical_origin == (T = :fitted, p = :fitted, rho = :fitted)
    text = sprint(show, MIME("text/plain"), plan)
    @test occursin("Lemmon", text) && occursin("given by the user", text)

    @test_throws "pures_then_pairs" fit_plan(db, EOS_CG, names; component_keys = keys_)
    fits = fit_model(
        db,
        EOS_CG,
        names;
        component_keys = keys_,
        stages = :pures_then_pairs,
        min_points = 10,
        maxiters = 5,
        log = :quiet,
    )
    fluid = only(fits.pures)
    @test fluid.solution isa HelmholtzFit
    density_row = only(filter(g -> g.property == "Mass density", group_report(fluid)))
    @test density_row.missing == 0 && density_row.rms < 1
    before, after = only(fits.mixture.losses)
    @test only(fits.mixture.pairs).status === :fitted && after < before
    @test fits.joint === nothing

    # the fit of the fluid goes into another plan of the mixture
    again =
        fit_plan(db, EOS_CG, names; component_keys = keys_, pures = fluid, min_points = 10)
    @test occursin("fit_model", sprint(show, MIME("text/plain"), again))
end
