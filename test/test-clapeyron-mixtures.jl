@testsnippet MixtureData begin
    using ThermophysicalDB, Clapeyron
    const CO2 = "CURLTUGMZLYLDI-UHFFFAOYSA-N"
    const CH4 = "VNWKTOKETHGBQD-UHFFFAOYSA-N"
    const N2 = "IJGRMHOSHXDMSA-UHFFFAOYSA-N"
    const COMPONENTS = ["carbon dioxide", "methane"]
    # Critical constants of the pure substances, so that the tests do not depend on the files of
    # Clapeyron.
    const CRITICAL = (;
        Tc = [304.1282, 190.564],
        Pc = [7.3773e6, 4.5992e6],
        Mw = [44.01, 16.043],
        acentricfactor = [0.22394, 0.01142],
    )
    pr(k) = PR(COMPONENTS; userlocations = merge(CRITICAL, (; k = [0 k; k 0])))

    # Bubble and dew points and liquid densities of carbon dioxide + methane from Peng-Robinson
    # with `k12 = 0.1`, in a system written in the other order (methane first), and the vapor
    # pressure of pure carbon dioxide; a point of nitrogen + methane, which the model cannot place.
    function mixture_database(truth)
        db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
        add_database!(db, "lit"; kind = :literature, dir = mktempdir())
        r = add_reference!(
            db;
            database = "lit",
            doi = "10.1/mix",
            authors = ["A, A."],
            year = 2001,
            title = "mix",
        )
        e = add_experiment!(r; components = [CH4, CO2])
        for T in (220.0, 235.0, 250.0), x in (0.75, 0.85, 0.95)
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
                    composition = (1 - x,),
                    phase,
                )
            end
            add_measurement!(
                e;
                property = "Mass density",
                unit = "kg/m3",
                value = mass_density(truth, 10.0e6, T, z; phase = :liquid),
                temperature = T,
                pressure = 10.0e3,
                composition = (1 - x,),
                phase = "Liquid",
            )
        end
        pure = add_experiment!(r; components = [CO2])
        co2 = Clapeyron.split_model(truth)[1]
        for T in (230.0, 250.0)
            add_measurement!(
                pure;
                property = "Vapor or sublimation pressure",
                unit = "kPa",
                value = first(saturation_pressure(co2, T)) / 1000,
                temperature = T,
                phase = "Liquid",
            )
        end
        other = add_experiment!(r; components = [N2, CH4])
        add_measurement!(
            other;
            property = "Mass density",
            unit = "kg/m3",
            value = 400.0,
            temperature = 150.0,
            pressure = 5.0e3,
            composition = (0.5,),
            phase = "Liquid",
        )
        return db
    end
end

@testitem "ClapeyronModel of a mixture: conditions and properties" tags = [:clapeyron] setup =
    [MixtureData] begin
    raw = pr(0.1)
    m = ClapeyronModel(raw; molar_mass = :clapeyron)
    @test model_components(m) == COMPONENTS
    @test model_components(ClapeyronModel(PR, ["methane"]; molar_mass = :clapeyron)) ==
          ["methane"]
    @test model_args(m, "Mass density") == (:pressure, :temperature, :z1, :z2)
    @test model_args(m, "Bubble pressure") == (:temperature, :z1, :z2)
    @test model_args(m, "Dew temperature") == (:pressure, :z1, :z2)
    @test model_args(m, "Molar mass") == (:z1, :z2)
    p, T, z = 5.0e6, 240.0, [0.4, 0.6]
    @test evaluate(m, "Mass density", p, T, z...; phase = "Liquid") ==
          mass_density(raw, p, T, z; phase = :liquid)
    @test evaluate(m, "Mass density", p, T, z...; phase = "Crystal") |> isnan
    @test evaluate(m, "Molar mass", z...) == Clapeyron.molecular_weight(raw, z)
    @test evaluate(m, "Specific volume", p, T, z...; phase = "Liquid") ≈
          1 / mass_density(raw, p, T, z; phase = :liquid)
    x = [0.9, 0.1]
    @test evaluate(m, "Bubble pressure", 230.0, x...) ==
          first(Clapeyron.bubble_pressure(raw, 230.0, x))
    @test evaluate(m, "Dew pressure", 230.0, x...) ==
          first(Clapeyron.dew_pressure(raw, 230.0, x))
    @test evaluate(m, "Bubble temperature", 3.0e6, x...) ==
          first(Clapeyron.bubble_temperature(raw, 3.0e6, x))
    # A pure substance in the model of the mixture is on its saturation line.
    @test evaluate(m, "Bubble pressure", 250.0, 1.0, 0.0) ≈
          first(saturation_pressure(Clapeyron.split_model(raw)[1], 250.0)) rtol = 1e-8
    # The excess enthalpy and volume: the mixture minus its pure components.
    hE = evaluate(
        m,
        "Excess molar enthalpy (molar enthalpy of mixing)",
        p,
        T,
        z...;
        phase = "Liquid",
    )
    pures = Clapeyron.split_model(raw)
    @test hE ≈
          enthalpy(raw, p, T, z; phase = :liquid) -
          sum(z[i] * enthalpy(pures[i], p, T; phase = :liquid) for i = 1:2)
    @test evaluate(m, "Excess molar volume", p, T, 1.0, 0.0; phase = "Liquid") ≈ 0 atol =
        1e-12
    # Many points at once.
    Ts = [220.0, 230.0, 240.0]
    out = zeros(3)
    evaluate!(out, m, "Bubble pressure", (Ts, fill(0.9, 3), fill(0.1, 3)))
    @test out == [evaluate(m, "Bubble pressure", t, 0.9, 0.1) for t in Ts]
    @test_throws DimensionMismatch evaluate(m, "Mass density", p, T, 0.4)
    @test_throws ArgumentError evaluate(m, "Viscosity", p, T, z...)
    # What a point of the data is for the model: bubble or dew by the phase of the composition.
    @test mixture_property(m, "Vapor or sublimation pressure", "Liquid") ==
          "Bubble pressure"
    @test mixture_property(m, "Vapor or sublimation pressure", "Gas") == "Dew pressure"
    @test mixture_property(m, "Boiling temperature at pressure P", "Liquid") ==
          "Bubble temperature"
    @test mixture_property(m, "Vapor or sublimation pressure", "") === nothing
    @test mixture_property(m, "Mass density", "Liquid") == "Mass density"
    @test mixture_property(m, "Viscosity", "Liquid") === nothing
    @test supports_property(m, "Vapor or sublimation pressure")
    @test !supports_property(m, "Viscosity")
end

@testitem "Pair parameters: names, the rules of each equation and Clapeyron" tags =
    [:clapeyron] setup = [MixtureData] begin
    ext = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    m = ClapeyronModel(pr(0.0); molar_mass = :clapeyron)
    @test pair_parameter(m, :k, "carbon dioxide", "methane") === :k12
    @test pair_parameter(m, :l, 2, 1) === :l21
    @test_throws ArgumentError pair_parameter(m, :k, "water", "methane")
    @test_throws ArgumentError pair_parameter(m, :k, 1, 1)
    @test ThermophysicalDB.parse_pair_name(:k12, 2) == (:k, 1, 2)
    @test ThermophysicalDB.parse_pair_name(:lambda_r21, 2) == (:lambda_r, 2, 1)
    @test ThermophysicalDB.parse_pair_name(:k13, 2) === nothing
    @test ThermophysicalDB.parse_pair_name(:segment, 2) === nothing
    @test ThermophysicalDB.parse_pair_name(:k_2_11, 12) == (:k, 2, 11)
    recipe(model, names) = ClapeyronRecipe(
        model,
        nothing,
        names,
        Pair{Symbol,ThermophysicalDB.OwnParameter}[],
        [
            ext.pair_setting(
                model.model,
                n,
                ThermophysicalDB.parse_pair_name(n, 2)...,
                names,
            ) for n in names
        ],
    )
    # A cubic with Clapeyron's own `set_k!`: the model of `k12` is the one built with that `k`.
    r = recipe(m, (:k12,))
    @test r.pairs[1].rule === :upstream
    p, T, z = 5.0e6, 240.0, [0.4, 0.6]
    @test volume(r((; k12 = 0.1)).model, p, T, z) == volume(pr(0.1), p, T, z)
    # its parameters are `Float64` in Clapeyron: the dual numbers go in the twins of the extension
    @test ThermophysicalDB.differentiation_hint(r) === :forward
    # PC-SAFT: `k` and `l` together, against the model that Clapeyron builds with them.
    base = PCSAFT(COMPONENTS)
    P = base.params
    built = PCSAFT(
        COMPONENTS;
        userlocations = (;
            Mw = P.Mw.values,
            segment = P.segment.values,
            sigma = [P.sigma.values[1, 1], P.sigma.values[2, 2]] ./ 1e-10,
            epsilon = [P.epsilon.values[1, 1], P.epsilon.values[2, 2]],
            k = [0 0.07; 0.07 0],
            l = [0 0.02; 0.02 0],
            epsilon_assoc = nothing,
            bondvol = nothing,
            n_H = [0, 0],
            n_e = [0, 0],
        ),
    )
    r = recipe(ClapeyronModel(base; molar_mass = :clapeyron), (:k12, :l12))
    @test volume(r((; k12 = 0.07, l12 = 0.02)).model, p, T, z) ≈ volume(built, p, T, z) rtol =
        1e-14
    # SAFT-VR Mie has no `set_k!`: the cross size is (1 - l) times the arithmetic mean, and the
    # cross energy (1 - k) times that of its combining rule with that size.
    base = SAFTVRMie(COMPONENTS)
    r = recipe(ClapeyronModel(base; molar_mass = :clapeyron), (:k12, :l12))
    @test all(s -> s.rule === :combining, r.pairs)
    Q = r((; k12 = 0.05, l12 = 0.01)).model.params
    σ = (Q.sigma.values[1, 1], Q.sigma.values[2, 2])
    ε = (Q.epsilon.values[1, 1], Q.epsilon.values[2, 2])
    σ12 = 0.99 * (σ[1] + σ[2]) / 2
    @test Q.sigma.values[1, 2] ≈ σ12 rtol = 1e-14
    @test Q.epsilon.values[1, 2] ≈ 0.95 * sqrt(σ[1]^3 * σ[2]^3) / σ12^3 * sqrt(ε[1] * ε[2]) rtol =
        1e-14
    @test Q.epsilon.values[2, 1] == Q.epsilon.values[1, 2]
    # The template is not changed, and the values come back from the model.
    @test base.params.epsilon.values[1, 2] == 144.72
    built = r((; k12 = 0.05, l12 = 0.01)).model
    @test ext.pair_value(built, r.pairs[1]) ≈ 0.05 atol = 1e-12
    @test ext.pair_value(built, r.pairs[2]) ≈ 0.01 atol = 1e-12
    # A pair parameter of the equation, set to its value.
    r = recipe(ClapeyronModel(base; molar_mass = :clapeyron), (:lambda_r12,))
    @test r.pairs[1].rule === :value
    @test r((; lambda_r12 = 13.0)).model.params.lambda_r.values[2, 1] == 13.0
    @test_throws ArgumentError recipe(
        ClapeyronModel(base; molar_mass = :clapeyron),
        (:nope12,),
    )
    # The defaults start at the `k` that the parameters of the model imply.
    defaults =
        default_parameters(ClapeyronModel(PCSAFT(COMPONENTS); molar_mass = :clapeyron))
    @test keys(defaults.parameters) == (:k12,)
    k0 = first(defaults.parameters.k12)
    @test k0 ≈ Clapeyron.get_k(PCSAFT(COMPONENTS))[1, 2]
    defaults = default_parameters(m; pairs = (:k, :l))
    @test defaults.parameters == (k12 = (0.0, -0.9, 0.9), l12 = (0.0, -0.9, 0.9))
end

@testitem "fit_data of a mixture: the order of the model, the phase of the composition" tags =
    [:clapeyron] setup = [MixtureData] begin
    truth = pr(0.1)
    db = mixture_database(truth)
    t = table(points(db); mixture = true)
    @test t.compound1[1] in (CH4, CO2, N2)
    @test all(isempty, t.xphase1)
    @test all(isempty, t.property_component)
    m = ClapeyronModel(truth; molar_mass = :clapeyron)
    data = fit_data(points(db), m; split = nothing, component_keys = [CO2, CH4])
    names = Dict((g.property, g.phase) => g for g in data.groups)
    @test haskey(names, ("Bubble pressure", "Liquid"))
    @test haskey(names, ("Dew pressure", "Gas"))
    @test haskey(names, ("Mass density", "Liquid"))
    # The point of nitrogen + methane is left out.
    @test data.skipped == 1
    # The composition is in the order of the model, carbon dioxide first; the pure carbon dioxide
    # is (1, 0).
    bubble = names[("Bubble pressure", "Liquid")]
    @test bubble.args == (:temperature, :z1, :z2)
    @test all(bubble.conditions[2] .+ bubble.conditions[3] .≈ 1)
    @test count(==(1.0), bubble.conditions[2]) == 2
    @test minimum(bubble.conditions[2]) >= 0.75
    # At the parameters of the data, the model reproduces them.
    @test maximum(abs, reduce(vcat, fit_residuals(data, m))) < 1e-6
    # A table of points needs the columns of a mixture.
    @test_throws ArgumentError fit_data(table(points(db)), m; component_keys = [CO2, CH4])
    @test_throws DimensionMismatch fit_data(points(db), m; component_keys = [CO2])
    # The model of one substance goes on as before.
    pure = ClapeyronModel(Clapeyron.split_model(truth)[1]; molar_mass = :clapeyron)
    d1 = fit_data(points(db; component = CO2, exact = true), pure; split = nothing)
    @test only(d1.groups).property == "Vapor or sublimation pressure"
    # The parameters of a mixture are those of the pairs.
    @test_throws ArgumentError FitProblem(data, m, (segment = (2.0, 1.0, 3.0),))
    @test_throws ArgumentError FitProblem(data, m, [Dict(:param => :k)])
    problem = FitProblem(data, m, (k12 = (0.0, -0.5, 0.5),))
    @test objective(problem, [0.1]) < 1e-12 < objective(problem, [0.0])
    @test_throws ArgumentError fit_parameters(
        problem;
        backend = :clapeyron,
        solver = identity,
    )
end

@testitem "A fit of k12 to bubble and dew points finds its value" tags = [:clapeyron] setup =
    [MixtureData] begin
    using Optimization, OptimizationOptimJL
    db = mixture_database(pr(0.1))
    m = ClapeyronModel(pr(0.0); molar_mass = :clapeyron)
    data = fit_data(points(db), m; split = nothing, component_keys = [CO2, CH4])
    problem = FitProblem(data, m, default_parameters(m).parameters)
    # Peng-Robinson has no derivatives in its parameters: the default chain goes without them
    result = fit_parameters(problem)
    @test result.parameters.k12 ≈ 0.1 atol = 1e-6
end

@testitem "A bubble point started from the measured value" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    m = ClapeyronModel(PR, ["methane", "ethane"])
    # a bubble point of methane + ethane that the default start of Clapeyron 0.6 can miss; from
    # the measured pressure (3.26 MPa) the solver finds the root of the model
    T, z = [283.15], ([0.017], [0.983])
    reference = first(
        Clapeyron.bubble_pressure(
            m.model,
            T[1],
            [0.017, 0.983],
            ChemPotBubblePressure(p0 = 3.0e6),
        ),
    )
    out =
        ThermophysicalDB.evaluate_near!(zeros(1), m, "Bubble pressure", (T, z...), [3.26e6])
    @test out[1] ≈ reference rtol = 1e-8
    @test isapprox(out[1], 3.228e6; rtol = 1e-3)
    # the guess moves the start, not the root: where the default start works, the values agree
    T2, z2 = [180.0], ([0.3], [0.7])
    plain = ThermophysicalDB.evaluate!(zeros(1), m, "Bubble pressure", (T2, z2...))
    near = ThermophysicalDB.evaluate_near!(
        zeros(1),
        m,
        "Bubble pressure",
        (T2, z2...),
        [1.2 * plain[1]],
    )
    @test isfinite(plain[1])
    @test near[1] ≈ plain[1] rtol = 1e-8
    # a density starts its volume solver from the measured value: the same root, with or without
    # the phase
    ρ = ThermophysicalDB.evaluate!(
        zeros(1),
        m,
        "Mass density",
        ([5e6], T2, z2...);
        phase = "Liquid",
    )
    for phase in ("Liquid", "")
        @test ThermophysicalDB.evaluate_near!(
            zeros(1),
            m,
            "Mass density",
            ([5e6], T2, z2...),
            [1.05 * ρ[1]];
            phase,
        ) ≈ ρ rtol = 1e-10
    end
    # a property without a solver ignores the guess, and so does a model that is not a mixture
    @test ThermophysicalDB.evaluate_near!(
        zeros(1),
        m,
        "Isobaric coefficient of expansion",
        ([5e6], T2, z2...),
        [1.0];
        phase = "Liquid",
    ) == ThermophysicalDB.evaluate!(
        zeros(1),
        m,
        "Isobaric coefficient of expansion",
        ([5e6], T2, z2...);
        phase = "Liquid",
    )
    pure = ClapeyronModel(PR, ["ethane"])
    @test ThermophysicalDB.evaluate_near!(
        zeros(1),
        pure,
        "Vapor or sublimation pressure",
        (T2,),
        [1.0],
    ) == ThermophysicalDB.evaluate!(zeros(1), pure, "Vapor or sublimation pressure", (T2,))
end

@testitem "The upper dew pressure of a vapor with two" tags = [:clapeyron] begin
    using Clapeyron, ForwardDiff
    const X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    model = PR(["carbon dioxide", "heptane"])
    T, z = 373.15, [0.9, 0.1]
    dew(guess, t = T) = X.dew_pressure(model, t, z; guess)
    lower, upper = X.dew_pressure(model, T, z), dew(11.0e6)
    @test upper > 5 * lower
    # a guess on the side of the lower root still gives it
    @test dew(1.05 * lower) ≈ lower rtol = 1.0e-6
    # both are equilibria: the same fugacity of each component in the two phases
    for guess in (lower, 11.0e6)
        p, _, _, x = X.saturation_state(X.dew_pressure, model, T, z, guess)
        fugacity(w, phase) = w .* fugacity_coefficient(model, p, T, w; phase)
        @test fugacity(x, :liquid) ≈ fugacity(z, :vapour) rtol = 1.0e-5
        @test maximum(abs, x .- z) > 1.0e-3
    end
    # the stability of the vapor tells the two sides, and the derivative follows the upper branch
    @test X.upper_side(model, T, lower, z) === nothing
    @test X.upper_side(model, T, upper, z).slope < 0
    # a measured pressure where the vapor of the model is already stable, without any other phase
    @test dew(1.2 * upper) ≈ upper rtol = 1.0e-6
    @test ForwardDiff.derivative(t -> dew(upper, t), T) ≈
          (dew(upper, T + 0.05) - dew(upper, T - 0.05)) / 0.1 rtol = 1.0e-3
    # the estimate of the measured state is next to the upper root, also from far above it
    near = X.measured_dew_pressure(model, T, z; guess = 1.2 * upper)
    @test abs(near - upper) < 0.05 * upper
end

@testitem "The dew temperature of a vapor with two, on the measured side" tags =
    [:clapeyron] begin
    using Clapeyron, ForwardDiff
    const X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    model = PR(["carbon dioxide", "heptane"])
    T, z = 353.15, [0.9, 0.1]        # below the highest dew pressure, near 375 K
    p = X.dew_pressure(model, T, z; guess = 11.0e6)
    dew(guess, q = p) = X.dew_temperature(model, q, z; guess)
    # the temperature of the upper dew pressure, from measured values around it
    for guess in (0.97T, T, 1.03T)
        @test dew(guess) ≈ T rtol = 1.0e-6
    end
    # the same root when the measured value or the pressure change in the last digits
    @test all(
        δ -> isapprox(dew(0.97T * (1 + δ), p * (1 - δ)), T; rtol = 1.0e-6),
        (1.0e-12, 1.0e-10, 1.0e-8),
    )
    # the derivative is the inverse of the one of the upper dew pressure
    slope = ForwardDiff.derivative(t -> X.dew_pressure(model, t, z; guess = p), T)
    @test ForwardDiff.derivative(q -> dew(T, q), p) ≈ 1 / slope rtol = 1.0e-4
    # the lower side stays as it was
    low = X.dew_pressure(model, T, z)
    @test dew(1.01T, low) ≈ T rtol = 1.0e-6
    @test abs(X.measured_dew_temperature(model, p, z; guess = 1.03T) - T) < 0.05T
end

@testitem "A dew point is not an equilibrium of two dense phases" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    names, z = ["carbon dioxide", "toluene"], [0.7, 0.3]
    for eos in (PR, PCSAFT)
        model = eos(names)
        critical = X.critical_volume_of(model, z)
        @test critical ≈ sum(z[i] * crit_pure(eos([names[i]]))[3] for i = 1:2) rtol =
            1.0e-10
        root(p, vl, vv; bubble = false) = X.measured_root(
            :p0,
            (p, vl * critical, vv * critical, z),
            8.62e6,
            model,
            z,
            bubble,
        )
        # the root of 437 MPa for a point measured at 8.62 MPa
        @test root(4.37e8, 0.42, 0.33) === nothing
        @test root(4.37e8, 0.42, 0.33; bubble = true) === nothing
        # next to the critical point, a vapor of low density, and a dense one next to the measured point
        @test root(2.0e7, 0.73, 0.85) !== nothing
        @test root(1.0e5, 0.3, 200.0) !== nothing
        @test root(9.0e6, 0.42, 0.33) !== nothing
        # farther than any root of the point
        @test root(9.0e8, 0.3, 200.0) === nothing
        # the points of the model stay, from a measured value that is far from them
        p = X.dew_pressure(model, 400.0, z)
        for guess in (0.2p, p, 3p)
            @test X.dew_pressure(model, 400.0, z; guess) ≈ p rtol = 1.0e-6
        end
    end
end

@testitem "A flash starts from its last solution, and the pures of an excess are calculated once" tags =
    [:clapeyron] setup = [MixtureData] begin
    using ForwardDiff
    const F, X = ThermophysicalDB,
    Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    T, p = 230.0, 3.0e6
    fresh(k) = X.flash_solution(pr(k), T, p, 1, NaN, :liquid)
    before = fresh(0.05)
    @test X.flash_state(pr(0.05), T, p, 1, NaN) == before[1:2]
    @test before[3] === :vle && before[1][1] > before[2][1]
    key = X.flash_key(T, p)
    starts = Dict{Any,Any}(key => (; a = before[1], b = before[2], equilibrium = :vle))
    after = X.continued_flash(pr(0.08), T, p, starts, key)
    @test after[1] ≈ fresh(0.08)[1] rtol = 1.0e-7
    @test after[2] ≈ fresh(0.08)[2] rtol = 1.0e-7
    # without a start, or with one far away, the search is the one from the beginning
    @test X.continued_flash(pr(0.08), T, p, nothing, key) === nothing
    @test X.continued_flash(pr(0.08), T, 2p, starts, X.flash_key(T, 2p)) === nothing
    starts[key] = (; a = [0.999, 0.001], b = [0.5, 0.5], equilibrium = :vle)
    @test X.continued_flash(pr(0.08), T, p, starts, key) === nothing
    # a fit keeps the flashes that it solved
    model = ClapeyronModel(pr(0.05); molar_mass = :clapeyron)
    recipe = F.ClapeyronRecipe(model, nothing, ())
    kept = ClapeyronModel(
        model.model,
        model.constructor,
        model.components,
        (; states = X.States(), starts = recipe.starts),
    )
    conditions = ([T, T], [p, p], [1, 2])
    x = F.evaluate!(zeros(2), kept, X.FLASH_PROPERTY, conditions; phase = "Liquid")
    @test x ≈ before[1]
    F.keep_starts!(recipe, kept)
    @test recipe.starts[key].a ≈ before[1] && recipe.starts[key].b ≈ before[2]
    # the excess properties, with the pure fluids at two states
    args = ([1.0e5, 1.0e5, 2.0e5], [300.0, 300.0, 320.0], [0.2, 0.7, 0.5], [0.8, 0.3, 0.5])
    for (name, f) in (
        ("Excess molar volume", X.excess_volume),
        ("Excess molar enthalpy (molar enthalpy of mixing)", X.excess_enthalpy),
    )
        values = F.evaluate!(zeros(3), model, name, args; phase = "Gas")
        @test values == [
            f(
                model.model,
                args[1][i],
                args[2][i],
                [args[3][i], args[4][i]];
                phase = :vapour,
            ) for i = 1:3
        ]
    end
end

@testitem "A flash next to an azeotrope follows its last solution" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    # carbon dioxide + ethane, with the critical constants here so that the test needs no file of Clapeyron
    critical = (;
        Tc = [304.1282, 305.322],
        Pc = [7.3773e6, 4.8722e6],
        Mw = [44.01, 30.069],
        acentricfactor = [0.22394, 0.0995],
    )
    pr(k) = PR(
        ["carbon dioxide", "ethane"];
        userlocations = merge(critical, (; k = [0 k; k 0])),
    )
    T, p = 250.0, 2.125e6
    a, b, equilibrium = X.flash_solution(pr(0.13), T, p, 1, NaN, :liquid)
    start = X.FlashStart((a, b, equilibrium))
    model = pr(0.128)
    # the halfway point of the last phases has one phase alone with the new parameters
    method = Clapeyron.MichelsenTPFlash(; equilibrium, x0 = a, y0 = b, second_order = true)
    @test X.two_phases(X.clapeyron_flash(model, T, p, (a .+ b) ./ 2, method)) === nothing
    continued = X.continued_flash(model, T, p, start)
    searched = X.flash_solution(model, T, p, 1, NaN, :liquid)
    @test continued[1] ≈ searched[1] rtol = 1.0e-7
    @test continued[2] ≈ searched[2] rtol = 1.0e-7
    # the other side of the azeotrope is another equilibrium
    @test X.continued_flash(model, T, p, X.FlashStart((b, a, equilibrium))) === nothing
end

@testitem "The bubble and dew points of a fit start from their last solutions" tags =
    [:clapeyron] setup = [MixtureData] begin
    const F, X = ThermophysicalDB,
    Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    model = ClapeyronModel(pr(0.0); molar_mass = :clapeyron)
    db = mixture_database(pr(0.1))
    data = fit_data(points(db), model; split = nothing, component_keys = [CO2, CH4])
    problem = FitProblem(data, model, (; k12 = (0.0, -0.3, 0.3)))
    @test isempty(problem.build.starts)
    e = F.FitEvaluation(problem, [0.05], :train)
    F.keep_starts!(problem.build, e.model)
    starts = problem.build.starts
    @test length(starts) ==
          count(k -> X.is_saturation(first(k)), keys(e.model.options.states)) >
          10
    # the same solutions from the kept starts, at the same parameters and at others
    known = F.fresh_starts(problem)
    @test isempty(known.build.starts) && !isempty(starts)
    for k in (0.05, 0.06, 0.1, -0.05)
        @test objective(problem, [k]) ≈ objective(known, [k]) rtol = 1.0e-6 atol = 1.0e-10
    end
    # a point is solved from its own start; one that the solver does not take from there is solved as without it
    continued = map(collect(starts)) do ((f, x, z), start)
        (start.value, X.continued_state(f, pr(0.05), x, z, starts, (f, x, z)))
    end
    found = filter(c -> last(c) !== nothing, continued)
    @test length(found) > length(starts) / 2
    @test all(((value, state),) -> isapprox(first(state), value; rtol = 1.0e-8), found)
    (f, x, z) = first(keys(starts))
    @test X.continued_state(f, pr(0.05), x, z, Dict(), (f, x, z)) === nothing
    # a fit keeps its starts in its own problem, and does it the same way each time
    r = fit_parameters(problem)
    @test r.parameters.k12 ≈ 0.1 atol = 1.0e-4
    @test r.problem.build.starts !== starts && !isempty(r.problem.build.starts)
    @test fit_parameters(problem).θ == r.θ
end

@testitem "Pair parameters of a multifluid model: beta, gamma and F" tags = [:clapeyron] setup =
    [MixtureData] begin
    using Optimization, OptimizationOptimJL
    truth = GERG2008(COMPONENTS)
    m = ClapeyronModel(truth)
    mixing = truth.mixing.params
    # the defaults are the four parameters of the reducing functions, at the published values
    d = default_parameters(m).parameters
    @test keys(d) == (:beta_T12, :gamma_T12, :beta_v12, :gamma_v12)
    @test d.beta_T12[1] == mixing.beta_T.values[1, 2] && d.beta_T12[2:3] == (0.25, 4.0)
    @test d.gamma_v12[1] == mixing.gamma_v.values[1, 2]
    # carbon dioxide + methane has a departure function in GERG-2008, so its F can be fitted
    @test default_parameters(m; pairs = :F).parameters.F12[1] == 1.0
    @test_throws "has no `k`" default_parameters(m; pairs = :k)
    pr_only = ClapeyronModel(GERG2008(["propane", "carbon dioxide"]))
    @test_throws "no departure function" default_parameters(pr_only; pairs = :F)

    # beta is written with its reciprocal (Clapeyron reads only one of the two entries), gamma
    # on both sides, F inside the departure function: each changes the liquid density
    db = mixture_database(truth)
    data = fit_data(points(db), m; split = nothing, component_keys = [CO2, CH4])
    names = (:beta_T12, :gamma_T12, :beta_v12, :gamma_v12, :F12)
    space = NamedTuple{names}(((1.0, 0.5, 2.0) for _ in names))
    problem = FitProblem(data, m, space)
    θ = [1.1, 0.95, 0.9, 1.05, 0.5]
    built = build_model(problem, θ).model
    @test built.mixing.params.beta_T.values[1, 2] == 1.1
    @test built.mixing.params.beta_T.values[2, 1] ≈ 1 / 1.1
    @test built.mixing.params.gamma_T.values[2, 1] == 0.95
    @test built.mixing.params.beta_v.values[2, 1] ≈ 1 / 0.9
    @test only(
        filter(
            !iszero,
            Clapeyron.SparseArrays.nonzeros(built.departure.params.parameters.values),
        ),
    ).F == 0.5
    @test truth.mixing.params.beta_T.values[1, 2] != 1.1  # the template is not changed
    p_of(model) =
        Clapeyron.mass_density(model, 10.0e6, 235.0, [0.15, 0.85]; phase = :liquid)
    p_truth = p_of(truth)
    for k in eachindex(names)
        θk = [
            mixing.beta_T.values[1, 2],
            mixing.gamma_T.values[1, 2],
            mixing.beta_v.values[1, 2],
            mixing.gamma_v.values[1, 2],
            1.0,
        ]
        @test p_of(build_model(problem, θk).model) ≈ p_truth rtol = 1e-10
        θk[k] *= 1.05
        @test !isapprox(p_of(build_model(problem, θk).model), p_truth; rtol = 1e-4)
    end

    # a fit of gamma_T12 from one finds the published value
    start = deepcopy(truth)
    start.mixing.params.gamma_T.values[1, 2] =
        start.mixing.params.gamma_T.values[2, 1] = 1.0
    sm = ClapeyronModel(start)
    fit = FitProblem(data, sm, (gamma_T12 = (1.0, 0.5, 2.0),))
    # a multifluid model cannot carry dual numbers (Clapeyron cannot promote its ancillaries): the
    # default chain goes without derivatives
    result = fit_parameters(fit; maxiters = 100)
    @test result.parameters.gamma_T12 ≈ mixing.gamma_T.values[1, 2] rtol = 1e-4
end

@testitem "Bubble and dew points at the measured state, and fit_pairs" tags = [:clapeyron] setup =
    [MixtureData] begin
    using Optimization, OptimizationOptimJL
    truth = pr(0.1)
    m = ClapeyronModel(truth)
    quick = with_vle(m, :measured)
    @test_throws "are evaluated by" with_vle(m, :fast)
    # at the solved point the fugacities are already equal, so the measured state gives it back
    T, z = 235.0, [0.85, 0.15]   # carbon dioxide first: a point of the data below
    pb, pd = first(Clapeyron.bubble_pressure(truth, T, z)),
    first(Clapeyron.dew_pressure(truth, T, z))
    near(model, property, args, guess) =
        only(ThermophysicalDB.evaluate_near!(zeros(1), model, property, args, [guess]))
    @test near(quick, "Bubble pressure", ([T], [z[1]], [z[2]]), pb) ≈ pb rtol = 1e-4
    @test near(quick, "Dew pressure", ([T], [z[1]], [z[2]]), pd) ≈ pd rtol = 1e-4
    @test near(quick, "Bubble temperature", ([pb], [z[1]], [z[2]]), T) ≈ T rtol = 1e-4
    @test near(quick, "Dew temperature", ([pd], [z[1]], [z[2]]), T) ≈ T rtol = 1e-4
    # away from it, the pressure moves toward the solved value
    @test abs(near(quick, "Bubble pressure", ([T], [z[1]], [z[2]]), 1.1pb) - pb) < 0.1pb
    # a supercritical state has one phase: no value, rather than the trivial K = 1
    @test isnan(near(quick, "Bubble pressure", ([400.0], [0.5], [0.5]), 5.0e6))
    # without a measured value, the points are solved
    @test only(
        ThermophysicalDB.evaluate!(
            zeros(1),
            quick,
            "Bubble pressure",
            ([T], [z[1]], [z[2]]),
        ),
    ) ≈ pb

    db = mixture_database(truth)
    m0 = ClapeyronModel(pr(0.0); molar_mass = :clapeyron)
    data = fit_data(points(db), m0; split = nothing, component_keys = [CO2, CH4])
    problem = FitProblem(data, m0, default_parameters(m0).parameters)
    result = fit_pairs(problem; maxiters = 50, polish = 20, balance = :none)
    @test result.parameters.k12 ≈ 0.1 atol = 1e-5
    # the problem of the user, with the starts of this fit in its own copy
    @test result.problem.data === problem.data && result.problem.space === problem.space
    @test isempty(result.problem.balance) && isempty(problem.build.starts)
    # the balance of the groups stays in the problem of the result
    balanced =
        fit_pairs(problem; maxiters = 20, polish = 10, balance = :auto, balance_rounds = 1)
    @test balanced.problem.balance == balanced.history.weights[end]
    @test balanced.losses.train ≈ objective(balanced.problem, balanced.θ)
    # the grid of the start of a solver that is given needs finite bounds
    @test_throws "finite bounds" fit_pairs(
        FitProblem(data, m0, (k12 = (0.0, -Inf, Inf),));
        optimizer = ThermophysicalDB.NLopt.LN_BOBYQA(),
    )
end

@testitem "MultifluidSpec: a base model, a new fluid, published and fitted pairs" tags =
    [:clapeyron] setup = [MixtureData] begin
    using Optimization, OptimizationOptimJL
    # a pure equation that EOS-CG-2021 does not have: the propane of GERG-2008, from the files of
    # Clapeyron, so that the test needs no CoolProp
    file = joinpath(
        pkgdir(Clapeyron),
        "database",
        "Empiric",
        "GERG2008",
        "pures",
        "propane~n-propane.json",
    )
    propane = MultifluidPure("propane", file; source = "GERG-2008")
    @test propane.source == "GERG-2008" && startswith(propane.json, "{")
    @test MultifluidPure("propane", "[" * propane.json * "]").json == propane.json
    @test_throws "JSON of CoolProp" MultifluidPure("propane", "not json")
    @test_throws "not a component" MultifluidSpec(["methane"]; pures = [propane])
    @test_throws "needs its equation" MultifluidSpec(["methane"]; base = :none)
    @test_throws "given twice" MultifluidSpec(
        COMPONENTS;
        pairs = [MultifluidPair(COMPONENTS...), MultifluidPair(reverse(COMPONENTS)...)],
    )
    @test_throws "positive" MultifluidPair(COMPONENTS...; beta_T = 0)

    spec = MultifluidSpec(["propane", COMPONENTS...]; base = :EOS_CG, pures = [propane])
    pairs = multifluid_pairs(spec)
    @test [p.origin for p in pairs] == [:default, :default, :published]
    @test pairs[3].departure && !pairs[1].departure
    m = ClapeyronModel(spec)
    @test m.components == ["propane", COMPONENTS...]
    @test m.model.references[1] == "Kunz-JCED-2012"
    # the pair of the base is the one of EOS-CG-2021, and the new pairs have beta = gamma = 1
    ref = EOS_CG(COMPONENTS)
    # (the molar volume: the molar masses of the model are those of PubChem, not of the files)
    v_ref = Clapeyron.volume(ref, 10.0e6, 235.0, [0.85, 0.15]; phase = :liquid)
    @test Clapeyron.volume(m.model, 10.0e6, 235.0, [0.0, 0.85, 0.15]; phase = :liquid) ≈
          v_ref rtol = 1e-12
    @test m.model.mixing.params.gamma_v.values[1, 3] == 1.0

    # a pair given in the description replaces the one of the base, in both orders
    given = MultifluidSpec(
        COMPONENTS;
        base = :GERG2008,
        pairs = [
            MultifluidPair(
                reverse(COMPONENTS)...;
                beta_T = 1.25,
                gamma_T = 0.9,
                origin = :published,
            ),
        ],
    )
    g = ClapeyronModel(given).model.mixing.params
    @test g.beta_T.values[1, 2] ≈ 1 / 1.25 && g.beta_T.values[2, 1] ≈ 1.25
    @test g.gamma_T.values[1, 2] == g.gamma_T.values[2, 1] == 0.9
    @test only(multifluid_pairs(given)).beta_T ≈ 1 / 1.25

    # a fit recorded in the description gives the same model when it is built again
    base = MultifluidSpec(COMPONENTS; base = :GERG2008)
    mb = ClapeyronModel(base)
    data = fit_data(
        points(mixture_database(GERG2008(COMPONENTS))),
        mb;
        split = nothing,
        component_keys = [CO2, CH4],
    )
    problem = FitProblem(data, mb, (gamma_T12 = (1.0, 0.5, 2.0),))
    result = fit_parameters(problem; maxiters = 3)
    fitted = with_fitted_pairs(base, result; note = "test")
    row = only(multifluid_pairs(fitted))
    @test row.origin === :fitted &&
          row.note == "test" &&
          row.gamma_T == result.parameters.gamma_T12
    @test row.beta_T == mb.model.mixing.params.beta_T.values[1, 2]   # not fitted: kept
    rebuilt = ClapeyronModel(fitted)
    @test Clapeyron.mass_density(
        rebuilt.model,
        10.0e6,
        235.0,
        [0.85, 0.15];
        phase = :liquid,
    ) == Clapeyron.mass_density(
        result.model.model,
        10.0e6,
        235.0,
        [0.85, 0.15];
        phase = :liquid,
    )
    @test_throws "does not have" with_fitted_pairs(MultifluidSpec(["methane"]), result)
    # the fit of a binary goes into a description with more components
    larger = with_fitted_pairs(spec, result; note = "binary")
    rows = multifluid_pairs(larger)
    @test [r.origin for r in rows] == [:default, :default, :fitted]
    @test rows[3].gamma_T == result.parameters.gamma_T12 && rows[3].note == "binary"
end

@testitem "A bubble point outside the phase envelope: the estimate of the measured state" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    # propane + oxygen of GERG-2008 (beta = gamma = 1) has no bubble point at these states of the
    # archive, from any start
    m = ClapeyronModel(GERG2008(["propane", "oxygen"]))
    args = ([110.22, 120.13], [0.8387, 0.7451], [0.1613, 0.2549])
    measured = [0.3986e6, 0.5e6]
    @test all(
        isnan,
        ThermophysicalDB.evaluate_near!(zeros(2), m, "Bubble pressure", args, measured),
    )
    estimated = [false, false]
    out = ThermophysicalDB.evaluate_near!(
        zeros(2),
        m,
        "Bubble pressure",
        args,
        measured;
        estimated,
    )
    @test all(estimated) && all(isfinite, out)
    # the estimate is the one of the measured state, far above the measurement here
    @test out ≈ ThermophysicalDB.evaluate_near!(
        zeros(2),
        with_vle(m, :measured),
        "Bubble pressure",
        args,
        measured,
    )
    @test all(out .> 5 .* measured)
    # a point with a value is not estimated
    T, z = [180.0], ([0.3], [0.7])
    e1 = [true]
    m2 = ClapeyronModel(GERG2008(["propane", "methane"]))
    ThermophysicalDB.evaluate_near!(
        zeros(1),
        m2,
        "Bubble pressure",
        (T, z...),
        [1.0e6];
        estimated = e1,
    )
    @test !e1[1]
    # the default of a model that gives no estimate
    e2 = [true]
    ThermophysicalDB.evaluate_near!(
        zeros(1),
        ClapeyronModel(PR, ["ethane"]),
        "Vapor or sublimation pressure",
        ([200.0],),
        [1.0e6];
        estimated = e2,
    )
    @test !e2[1]
end

@testitem "The pairs of a multifluid model carry dual numbers" tags = [:clapeyron] setup =
    [MixtureData] begin
    using ForwardDiff
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    gerg = GERG2008(COMPONENTS)
    m = ClapeyronModel(gerg)
    data = fit_data(
        points(mixture_database(gerg)),
        m;
        split = nothing,
        component_keys = [CO2, CH4],
    )
    problem = FitProblem(
        data,
        m,
        (gamma_T12 = (1.0, 0.5, 2.0), beta_v12 = (1.0, 0.5, 2.0), F12 = (1.0, -2.0, 2.0)),
    )
    @test ThermophysicalDB.differentiation_hint(problem.build) === :forward
    θ = [
        gerg.mixing.params.gamma_T.values[1, 2],
        gerg.mixing.params.beta_v.values[1, 2],
        1.0,
    ]
    # the generic mixing rule and departure of a model of numbers are the same model
    seeds =
        [ForwardDiff.Dual{Nothing}(θ[k], ntuple(j -> Float64(j == k), 3)...) for k = 1:3]
    dual = X.mixture_model(problem.build, seeds)
    @test dual.model.mixing isa X.GenericAsymmetricMixing
    @test dual.model.departure isa X.GenericEmpiricDeparture
    V, T, z = 1.0e-4, 250.0, [0.4, 0.6]
    a = Clapeyron.eos_res(dual.model, V, T, z)
    @test ForwardDiff.value(a) == Clapeyron.eos_res(gerg, V, T, z)
    # the residual Helmholtz energy is linear in F: its derivative is the difference of the
    # energies with F = 1 and F = 0, exactly
    zero_F = build_model(problem, [θ[1], θ[2], 0.0]).model
    @test ForwardDiff.partials(a)[3] ≈
          Clapeyron.eos_res(gerg, V, T, z) - Clapeyron.eos_res(zero_F, V, T, z) rtol = 1e-12
    # the loss: the same value with dual numbers, a gradient and a symmetric Hessian through the
    # bubble and dew points of Clapeyron (the implicit function theorem)
    f(x) = objective(problem, x)
    g = ForwardDiff.gradient(f, θ)
    @test all(isfinite, g) && any(!iszero, g)
    H = ForwardDiff.hessian(f, θ)
    @test all(isfinite, H)
    @test H ≈ H' rtol = 1e-8
    # a fit of the pairs of a multifluid model starts with the stages that use these derivatives
    @test first(ThermophysicalDB.default_stages(:forward, 3)) isa LevenbergMarquardtStage
end
@testitem "A fit of pairs of a cubic carries dual numbers in twins" tags = [:clapeyron] setup =
    [MixtureData] begin
    using ForwardDiff, OptimizationOptimJL
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    db = mixture_database(pr(0.1))
    m = ClapeyronModel(pr(0.05); molar_mass = :clapeyron)
    data = fit_data(points(db), m; split = nothing, component_keys = [CO2, CH4])
    problem = FitProblem(data, m, default_parameters(m).parameters)
    # the parameters of Peng-Robinson are `Float64` in Clapeyron: the dual numbers go in the twins
    # of the extension, whose values are those of Clapeyron
    @test ThermophysicalDB.differentiation_hint(problem.build) === :forward
    tag = ForwardDiff.Tag(identity, Float64)
    dual = X.mixture_model(problem.build, [ForwardDiff.Dual{typeof(tag)}(0.05, 1.0)]).model
    @test X.is_twin(dual)
    @test eltype(dual) <: ForwardDiff.Dual
    @test !X.is_twin(m.model)
    p(k) = bubble_pressure(X.mixture_model(problem.build, [k]).model, 230.0, [0.9, 0.1])[1]
    value = Ref(0.0)
    ForwardDiff.derivative(k -> (y = p(k); value[] = ForwardDiff.value(y); y), 0.05)
    @test value[] ≈ p(0.05) rtol = 1e-10
    # the derivative integrates to the change of the value (Gauss-Legendre, 5 points)
    nodes = (
        0.0,
        0.5384693101056831,
        -0.5384693101056831,
        0.906179845938664,
        -0.906179845938664,
    )
    weights = (
        0.5688888888888889,
        0.4786286704993665,
        0.4786286704993665,
        0.2369268850561891,
        0.2369268850561891,
    )
    a, b = 0.04, 0.06
    integral =
        sum(
            w * ForwardDiff.derivative(p, (a + b) / 2 + (b - a) / 2 * x) for
            (x, w) in zip(nodes, weights)
        ) * (b - a) / 2
    # (the tolerance is that of the solver of the bubble point)
    @test integral ≈ p(b) - p(a) rtol = 1e-6
    # a solver with a gradient works, and the default chain starts with Levenberg-Marquardt
    r = fit_parameters(problem; optimizer = OptimizationOptimJL.LBFGS())
    @test only(collect(values(r.parameters))) ≈ 0.1 atol = 1e-4
    @test ThermophysicalDB.default_stages(:forward, 1)[1] isa
          ThermophysicalDB.LevenbergMarquardtStage
    r = fit_parameters(problem)
    @test only(collect(values(r.parameters))) ≈ 0.1 atol = 1e-6
end
@testitem "fit_model of a mixture from the constructor of the equation" tags = [:clapeyron] setup =
    [MixtureData] begin
    db = mixture_database(pr(0.1))
    plan = fit_plan(
        db,
        PR,
        COMPONENTS;
        userlocations = merge(CRITICAL, (; k = [0 0.0; 0.0 0])),
        component_keys = [CO2, CH4],
        property = ["Vapor or sublimation pressure"],
        split = nothing,
        pairs = :k,
    )
    @test keys(plan.parameters) == (:k12,) && isempty(plan.reasons)
    @test plan.options.penalty == 100.0
    @test sort(unique(g.phase for g in plan.data.groups)) == ["Gas", "Liquid"]
    io = IOBuffer()
    result = fit_model(plan; log = FitLog(; io))
    @test result.parameters.k12 ≈ 0.1 atol = 1e-6
    @test occursin("fit: Success", String(take!(io)))
end

@testitem "The derivatives of a flash with a dense phase rich in carbon dioxide" tags =
    [:clapeyron] setup = [MixtureData] begin
    using ForwardDiff
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    H2O = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
    components = ["carbon dioxide", "water"]
    m = ClapeyronModel(SAFTVRMie(components); molar_mass = :clapeyron)
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/flash",
        authors = ["A, A."],
        year = 2001,
        title = "flash",
    )
    e = add_experiment!(r; components = [CO2, H2O])
    add_measurement!(
        e;
        property = "Mass density",
        unit = "kg/m3",
        value = 1000.0,
        temperature = 300.0,
        pressure = 10.0e3,
        composition = (0.99,),
        phase = "Liquid",
    )
    data = fit_data(points(db), m; split = nothing, component_keys = [CO2, H2O])
    problem = FitProblem(data, m, (k12 = (0.06, -0.5, 0.5),))
    # at 375.5 K and 40.3 MPa the phase rich in carbon dioxide is dense: it has no root of a vapour,
    # and the derivatives come from the volumes of the solved phases
    T, p = 375.5, 40.3e6
    flash(k) = begin
        state = X.flash_state(X.mixture_model(problem.build, [k]).model, T, p, 1, 0.0256)
        state === nothing ? [NaN, NaN] : [state[1][1], state[2][1]]
    end
    # the solver stops with an error of up to 1e-10 in the mole fractions, and a small step of the
    # finite difference makes it larger than the difference that the test looks for
    k, h = 0.0584, 1.0e-4
    ad = ForwardDiff.derivative(flash, k)
    fd = (flash(k + h) .- flash(k - h)) ./ (2h)
    @test all(isfinite, flash(k))
    @test all(isfinite, ad)
    @test ad ≈ fd rtol = 1.0e-5
end

@testitem "The NaN of a type in Clapeyron is a point without a value" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    # `oftype(TT, NaN)` with `TT` a type, in `critical_vsat_extrapolation` of Clapeyron 0.6.31 and 0.6.32
    err = try
        oftype(Float64, NaN)
    catch e
        e
    end
    @test X.numerical_failure(err)
    @test !X.numerical_failure(MethodError(convert, (DataType, 1.0)))
    @test !X.numerical_failure(MethodError(sin, ("a",)))
end

@testitem "A mixture from the fits of its pure fluids, with a site of solvation" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    dir = mktempdir()
    like = joinpath(dir, "co2.csv")
    write(
        like,
        """
        Clapeyron Database File,,,
        CPA Like Parameters,,,
        species,b,a,c1,n_H,n_e,source
        carbon dioxide,2.55e-05,0.385,0.0,0,0,test
        """,
    )
    parts = (; cubicmodel = PR, alpha = tcTwuAlpha, translation = PenelouxTranslation)
    co2 = CPA(
        ["carbon dioxide"];
        parts...,
        userlocations = [like],
        alpha_userlocations = (; acentricfactor = [0.2239]),
    )
    water = CPA(["water"]; parts..., alpha_userlocations = (; acentricfactor = [0.3443]))
    water.params.a.values[1] = 0.13                  # as a fit would leave it
    components = ["carbon dioxide", "water"]
    m = X.plan_model(
        CPA,
        components,
        parts;
        pures = (ClapeyronModel(co2), water),
        sites = ("carbon dioxide" => (e = 1,),),
    )
    mix = m.model
    @test mix.params.a.values[1, 1] == 0.385
    @test mix.params.a.values[2, 2] == 0.13
    @test mix.cubicmodel.alpha.params.acentricfactor.values == [0.2239, 0.3443]
    @test mix.sites.n_sites[1] == [1]
    # the solvation starts from half the energy of water and its volume (modified CR-1)
    eps = mix.params.epsilon_assoc.values
    @test 0.5 * maximum(eps.values) in eps.values
    catalogue = parameter_catalogue(m)
    origin(name) = only(e.origin for e in catalogue.entries if e.name === name)
    @test origin(:a_1) === :fitted
    @test origin(:a_2) === :fitted
    @test isfinite(first(bubble_pressure(mix, 323.15, [0.01, 0.99])))
    # carbon dioxide is not in the files of the CPA: without `sites` it has none
    alone = X.plan_model(CPA, components, parts; pures = (co2, water)).model
    @test all(iszero, alone.sites.n_sites[1]) && !all(iszero, alone.sites.n_sites[2])
    @test alone.params.a.values[1, 1] == 0.385
    # the fits must have the submodels of the mixture
    @test_throws ArgumentError X.plan_model(
        CPA,
        components,
        (; cubicmodel = PR, alpha = TwuAlpha, translation = PenelouxTranslation);
        pures = (co2, water),
    )
    @test_throws ArgumentError X.plan_model(CPA, components, parts; pures = (co2, co2))
    @test_throws ArgumentError X.plan_model(
        CPA,
        components,
        parts;
        sites = ("methane" => (e = 1,),),
    )
end

@testitem "Two components that associate with themselves associate with each other in a plan" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    const X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    names = ["water", "ethanol"]
    make(eos, components; kwargs...) =
        X.plan_model(eos, components, (; kwargs...); groups = :none)
    volumes(m) = Clapeyron.raw_values(m.model.params.bondvol)
    cross(m) = volumes(m)[X.association_entries(m.model.params.bondvol, 1, 2)]
    # Clapeyron has no volume for this pair
    alone = PCPSAFT(names)
    @test X.pairs_without_association(alone) == [(1, 2)]
    m = make(PCPSAFT, names)
    own = alone.params.bondvol
    κ = [Clapeyron.raw_values(own)[only(X.association_entries(own, i, i))] for i = 1:2]
    @test !isempty(cross(m)) && all(≈(sqrt(κ[1] * κ[2])), cross(m))
    @test m.model.assoc_options.combining === :cr1
    entries = parameter_catalogue(m)
    @test only(e for e in entries if e.name === :bondvol12).origin === :combining
    # the options of the user are taken as they are
    none = make(PCPSAFT, names; assoc_options = AssocOptions(combining = :nocombining))
    @test isempty(cross(none)) && none.model.assoc_options.combining === :nocombining
    @test !any(e -> e.name === :bondvol12, parameter_catalogue(none))
    other = make(PCPSAFT, names; assoc_options = AssocOptions(combining = :elliott))
    @test !isempty(cross(other)) && !(cross(other)[1] ≈ cross(m)[1])
    @test only(e for e in parameter_catalogue(other) if e.name === :bondvol12).origin !==
          :combining
    # the derivatives in the parameters of the pair are numbers, also for the sites that do not bond
    space = merge(
        map(
            k -> default_parameters(m; pairs = k).parameters,
            (:k, :l, :epsilon_assoc, :bondvol),
        )...,
    )
    at(θ, combined) = X.mixture_model(
        ThermophysicalDB.ClapeyronRecipe(
            combined,
            nothing,
            keys(space),
            Pair{Symbol,ThermophysicalDB.OwnParameter}[],
            [
                X.pair_setting(combined.model, n, k, 1, 2, keys(space)) for
                (n, k) in zip(keys(space), (:k, :l, :epsilon_assoc, :bondvol))
            ],
        ),
        θ,
    )
    density(θ) =
        evaluate(at(θ, m), "Mass density", 1.0e5, 300.0, 0.5, 0.5; phase = "Liquid")
    θ = collect(Float64, first.(values(space)))
    J = ThermophysicalDB.block_jacobian(z -> [density(z)], θ)
    @test all(isfinite, J) && all(!iszero, J)
    for j in eachindex(θ)
        h = 1.0e-4 * max(abs(θ[j]), 0.1)
        step = [i == j ? h : 0.0 for i in eachindex(θ)]
        @test J[j] ≈ (density(θ .+ step) - density(θ .- step)) / 2h rtol = 1.0e-3
    end
    # a component that does not associate with itself, and an equation without association
    @test make(PCPSAFT, ["water", "hexane"]).model.assoc_options.combining === :nocombining
    @test isempty(X.pairs_without_association(PR(["carbon dioxide", "methane"])))
end

@testitem "The parameters of a pair that the data determine are free by default" tags =
    [:clapeyron] setup = [MixtureData] begin
    const F = ThermophysicalDB
    db = mixture_database(pr(0.1))
    make(; kwargs...) = fit_plan(
        db,
        PR,
        COMPONENTS;
        userlocations = merge(CRITICAL, (; k = [0 0.0; 0.0 0])),
        component_keys = [CO2, CH4],
        property = ["Vapor or sublimation pressure"],
        split = nothing,
        kwargs...,
    )
    free(plan) = [n for n in keys(plan.parameters) if !(n in plan.fixed)]
    plan = make()
    @test F.pair_candidates(plan.build)[1:2] == [:k12, :l12]
    # `l` is free, or the plan says why it is not
    @test :k12 in free(plan)
    @test (:l12 in free(plan)) != haskey(plan.reasons, :l12)
    # the choice of the user is worth more, and nothing is measured then
    @test free(make(; pairs = :k)) == [:k12]
    @test free(make(; free = :l12)) == [:l12]
    @test free(make(; free = (:k12, :l12))) == [:k12, :l12]
    held = make(; fixed = :l12)
    @test free(held) == [:k12] && :l12 in held.held && isempty(held.reasons)
    # a reason is that of the plan, not of a parameter that the user changed
    left = F.FitPlan(
        (
            f === :reasons ? Dict(:l12 => "a reason") : getfield(held, f) for
            f in fieldnames(F.FitPlan)
        )...,
    )
    @test occursin("a reason", sprint(show, MIME("text/plain"), left))
    @test isempty(edit_plan(left; free = :l12).reasons)
    # the effects are those of the points: the change of the residuals with the parameter
    problem = F.fit_problem(make(; free = (:k12, :l12)))
    effects = F.parameter_effects(problem, [0.05, 0.0])
    @test size(effects, 2) == 2 && all(isfinite, effects)
    @test all(>(F.LEAST_EFFECT), map(F.column_norm, eachcol(effects)))
    # a fit says that of its result
    @test F.undetermined_parameters(F.fit_problem(make(; pairs = :k)), [0.1]) == []
end

@testitem "fit_model of a mixture in stages: the pure fluids, then the pairs" tags =
    [:clapeyron] setup = [MixtureData] begin
    db = mixture_database(pr(0.1))
    methane = PR(
        ["methane"];
        userlocations = (;
            Tc = [190.564],
            Pc = [4.5992e6],
            Mw = [16.043],
            acentricfactor = [0.01142],
        ),
    )
    staged(; options...) = fit_model(
        db,
        PR,
        COMPONENTS;
        pures = (methane,),
        pure_options = (
            "carbon dioxide" => (; free = (:acentricfactor,), split = nothing),
        ),
        component_keys = [CO2, CH4],
        property = ["Vapor or sublimation pressure"],
        split = nothing,
        pairs = :k,
        log = :quiet,
        options...,
    )
    r = staged()
    co2 = r.pures[1]
    @test co2 isa FitResult
    free(r) = [n for (i, n) in enumerate(keys(r.parameters)) if !r.problem.space.fixed[i]]
    @test free(co2) == [:acentricfactor]
    @test r.pures[2] === methane
    @test r.joint === nothing
    # the mixture keeps the fitted acentric factor of carbon dioxide and fits the pair
    @test r.mixture.model.model.alpha.params.acentricfactor.values[1] ≈
          co2.parameters.acentricfactor
    @test r.mixture.parameters.k12 ≈ 0.1 atol = 0.02
    io = IOBuffer()
    together = staged(; stages = :recombine, log = FitLog(; io)).joint
    # each fit has its title in the log
    text = String(take!(io))
    @test occursin("=== fit 1 of 3: carbon dioxide ===", text)
    @test occursin("=== fit 2 of 3: carbon dioxide + methane ===", text)
    @test occursin("=== fit 3 of 3: the pure fluids and the pairs together ===", text)
    @test count("result: the parameters before and after the fit", text) == 3
    @test free(together) == [:k12, :acentricfactor_1]
    @test together.losses.train <= r.mixture.losses.train * (1 + 1e-8)
    # everything in one fit, from the values of Clapeyron, and only the pairs
    joint = staged(; stages = :joint)
    @test joint isa FitResult
    @test Set(free(joint)) == Set([:k12, :acentricfactor_1])
    @test joint.parameters.k12 ≈ 0.1 atol = 0.02
    pairs_only = staged(; stages = :pairs, pure_options = (;))
    @test free(pairs_only) == [:k12]
    # the last fit has the points of the pure fluid too
    @test length(joint.problem.data) > length(pairs_only.problem.data)
    @test_throws ArgumentError staged(; stages = :pairs)
    @test_throws ArgumentError fit_model(db, PR, COMPONENTS; stages = :together)
    @test_throws ArgumentError fit_model(db, PR, COMPONENTS; joint = true)
    @test_throws ArgumentError fit_model(db, PR, ["methane"]; stages = :pairs)
end

@testitem "The compositions of the phases in equilibrium" tags = [:clapeyron] setup =
    [MixtureData] begin
    using ForwardDiff
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    raw = pr(0.1)
    m = ClapeyronModel(raw; molar_mass = :clapeyron)
    T, x = 230.0, [0.9, 0.1]        # far from the retrograde dew points
    p, _, _, y = Clapeyron.bubble_pressure(raw, T, x)
    # the vapor of a bubble point and the liquid of a dew point, of each component
    for k = 1:2
        @test evaluate(m, "Bubble vapor mole fraction at temperature", T, k, x...) ≈ y[k] rtol =
            1e-8
        @test evaluate(m, "Bubble vapor mole fraction at pressure", p, k, x...) ≈ y[k] rtol =
            1e-6
        @test evaluate(m, "Dew liquid mole fraction at temperature", T, k, y...) ≈ x[k] rtol =
            1e-5
        @test evaluate(m, "Dew liquid mole fraction at pressure", p, k, y...) ≈ x[k] rtol =
            1e-5
        # the flash at the same temperature and pressure has the same two phases
        flash = "Equilibrium mole fraction"
        @test evaluate(m, flash, T, p, k; phase = "Liquid") ≈ x[k] rtol = 1e-6
        @test evaluate(m, flash, T, p, k; phase = "Gas") ≈ y[k] rtol = 1e-6
    end
    @test isnan(evaluate(m, "Bubble vapor mole fraction at temperature", T, 3, x...))
    # one phase only: a gas at low pressure has no flash
    @test isnan(evaluate(m, "Equilibrium mole fraction", 300.0, 1.0e5, 1; phase = "Gas"))

    # the flash of Clapeyron from a measured value of either phase, and without one
    for (k, guess) in ((1, 0.88), (2, 1.05 * y[2]), (1, NaN))
        liquid, vapor = X.flash_state(raw, T, p, k, guess)
        @test liquid ≈ x rtol = 1e-6
        @test vapor ≈ y rtol = 1e-6
        φl = X.fugacity_coefficients(raw, T, p, liquid, false)
        φv = X.fugacity_coefficients(raw, T, p, vapor, true)
        @test liquid .* φl ≈ vapor .* φv rtol = 1e-7
    end
    @test X.measured_feed(1, 1.5) === nothing && X.measured_feed(3, 0.5) === nothing
    @test X.measured_feed(2, 0.25) == [0.75, 0.25]
    # a feed of one phase is not one of the two phases of the mixture
    @test X.flash_state(raw, 300.0, 1.0e5, 1, 0.5) === nothing
    # a measured value far from the phases of the model: the feeds move until they are between them
    ethanol = PR(["carbon dioxide", "ethanol"])
    liquid, vapor = X.flash_state(ethanol, 303.2, 5.94e6, 1, 0.589)
    @test liquid[1] ≈ 0.846659 atol = 1e-5
    @test vapor[1] ≈ 0.996223 atol = 1e-5

    # which property a "Mole fraction" of the archive is
    named(known, own, has_T, has_p) =
        ThermophysicalDB.mixture_property(m, "Mole fraction", known, own, has_T, has_p)
    @test named("Liquid", "Gas", true, false) == "Bubble vapor mole fraction at temperature"
    @test named("Liquid", "Gas", false, true) == "Bubble vapor mole fraction at pressure"
    @test named("Gas", "Liquid", true, false) == "Dew liquid mole fraction at temperature"
    @test named("Gas", "Liquid", false, true) == "Dew liquid mole fraction at pressure"
    @test named("Liquid", "Liquid", true, true) == "Equilibrium mole fraction"
    @test named("Liquid", "Liquid", true, false) === nothing
    @test named("Liquid", "Gas", false, false) === nothing
    @test named("Crystal", "Gas", true, false) === nothing
    @test ThermophysicalDB.group_rank(m, "Bubble vapor mole fraction at pressure") == 1
    @test ThermophysicalDB.group_rank(m, "Bubble pressure") == 0
end

@testitem "Fit of the compositions of the phases, linked to their bubble points" tags =
    [:clapeyron] setup = [MixtureData] begin
    truth = pr(0.1)
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/vle",
        authors = ["A, A."],
        year = 2001,
        title = "vle",
    )
    e = add_experiment!(r; components = [CO2, CH4])
    for T in (220.0, 230.0, 240.0), x in (0.7, 0.8, 0.9)
        p, _, _, y = Clapeyron.bubble_pressure(truth, T, [x, 1 - x])
        common = (; temperature = T, composition = (x,))
        add_measurement!(
            e;
            property = "Vapor or sublimation pressure",
            unit = "kPa",
            value = p / 1000,
            phase = "Liquid",
            common...,
        )
        add_measurement!(
            e;
            property = "Mole fraction",
            value = y[2],
            phase = "Gas",
            common...,
        )
    end
    # the archive says which phase the composition is of and which component is measured
    t = table(points(db); mixture = true, composition = :mole_fraction)
    columns = parent(t)
    n = length(columns.property)
    fraction = columns.property .== "Mole fraction"
    columns = merge(
        columns,
        (; xphase1 = fill("Liquid", n), property_compound = ifelse.(fraction, CH4, "")),
    )
    m = ClapeyronModel(pr(0.02); molar_mass = :clapeyron)
    data = fit_data(
        ThermophysicalDB.PointTable(columns),
        m;
        split = nothing,
        component_keys = [CO2, CH4],
    )
    names = [g.property for g in data.groups]
    @test sort(names) == ["Bubble pressure", "Bubble vapor mole fraction at temperature"]
    # the two values of an experiment share its weight
    @test all(g -> all(≈(0.5), g.weights), data.groups)
    problem = FitProblem(data, m, (k12 = (0.02, -0.3, 0.3),))
    @test fit_loss(data, ClapeyronModel(truth; molar_mass = :clapeyron)) < 1e-8
    result = fit_parameters(problem)
    @test result.parameters.k12 ≈ 0.1 atol = 1e-6
end
