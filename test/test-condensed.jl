# The temperatures of two liquids and of a liquid with a crystal, and the constants of Henry, as data of a fit.

@testmodule CondensedFixture begin
    using ThermophysicalDB, Clapeyron
    using ThermophysicalDB: ForwardDiff
    const LLE = "Liquid-liquid equilibrium temperature"
    const SLE = "Solid-liquid equilibrium temperature"
    const HENRY = ThermophysicalDB.HENRY_CONSTANTS
    const KEYS = ["LFQSCWFLJHTTHZ-UHFFFAOYSA-N", "XLYOFNOQVPJJNP-UHFFFAOYSA-N"]
    const P = 101325.0

    wrap(m) = ClapeyronModel(m; molar_mass = :clapeyron)

    # The points of a table with the columns of `table(...; mixture = true)`, from rows
    # `(; property, x, value, ...)`, for a binary model.
    function source(rows)
        n = length(rows)
        of(name, default) = [get(r, name, default) for r in rows]
        columns = (;
            source = fill("test", n),
            doi = fill("10.0/condensed", n),
            year = fill(2026, n),
            components = fill("one + two", n),
            xkind = fill("Mole fraction", n),
            property = String.(of(:property, LLE)),
            method = fill("", n),
            phase = fill("Liquid", n),
            temperature = Float64.(of(:T, NaN)),
            pressure = Float64.(of(:p, P / 1000)),
            x1 = Float64.(of(:x, NaN)),
            x2 = 1 .- Float64.(of(:x, NaN)),
            x3 = fill(NaN, n),
            value = Float64.(of(:value, 1.0)),
            unit = String.(of(:unit, "K")),
            unc = fill(NaN, n),
            unc_k = fill(NaN, n),
            unc_level = fill(NaN, n),
            unc_k2 = fill(NaN, n),
            compound1 = fill(KEYS[1], n),
            compound2 = fill(KEYS[2], n),
            compound3 = fill("", n),
            xphase1 = fill("Liquid", n),
            xphase2 = fill("Liquid", n),
            xphase3 = fill("", n),
            property_component = fill("", n),
            property_compound = [k == 0 ? "" : KEYS[k] for k in of(:component, 0)],
            phases = String.(of(:phases, "Liquid; Liquid")),
        )
        return ThermophysicalDB.PointTable(columns)
    end

    data(rows, model; kwargs...) =
        fit_data(source(rows), model; split = nothing, component_keys = KEYS, kwargs...)

    # The value and the derivative in `k12`, by dual numbers and by finite differences.
    function in_k12(m, property, args...; guess, at = 0.02)
        problem = FitProblem(
            data(
                [(; property, x = args[end-1], value = guess, component = 1, T = 300.0)],
                m,
            ),
            m,
            (k12 = (at, -0.5, 0.5),),
        )
        value(θ) = first(
            ThermophysicalDB.evaluate_near!(
                Vector{eltype(θ)}(undef, 1),
                problem.build((; k12 = θ[1])),
                property,
                map(a -> [a], args),
                [guess],
            ),
        )
        h = 1.0e-4
        return value([at]),
        only(ForwardDiff.gradient(value, [at])),
        (value([at + h]) - value([at - h])) / 2h
    end
end

@testitem "The temperature at which two liquids separate" setup = [CondensedFixture] tags =
    [:unit] begin
    using ThermophysicalDB, Clapeyron
    using .CondensedFixture: KEYS, LLE, P, data, in_k12, source, wrap
    extension = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    pcsaft(k) = PCSAFT(
        ["methanol", "cyclohexane"];
        userlocations = (;
            Mw = [32.042, 84.16],
            segment = [1.5255, 2.5303],
            sigma = [3.23, 3.8499],
            epsilon = [188.9, 278.11],
            k = [0.0 k; k 0.0],
            n_H = [1, 0],
            n_e = [1, 0],
            epsilon_assoc = Dict((("methanol", "e"), ("methanol", "H")) => 2899.5),
            bondvol = Dict((("methanol", "e"), ("methanol", "H")) => 0.035176),
        ),
    )
    truth = wrap(pcsaft(0.051))
    compositions = (0.1, 0.3, 0.7, 0.85)
    T = [evaluate(truth, LLE, P, x, 1 - x) for x in compositions]
    @test all(isfinite, T)
    # at that temperature the two liquids have the same fugacity of each component
    for (x, Tx) in zip(compositions, T)
        w = extension.liquid_liquid_state(truth.model, P, [x, 1 - x], Tx)[4]
        f = map(([x, 1 - x], w)) do z
            Clapeyron.fugacity_coefficient(truth.model, P, Tx, z; phase = :liquid) .* z
        end
        @test abs(w[1] - x) > 0.01
        @test f[1] ≈ f[2] rtol = 1e-8
    end
    # the flash that starts the search ends in equilibrium too (that of Clapeyron alone stops before)
    found = extension.search_two_phases(
        truth.model,
        303.0,
        P,
        [0.5, 0.5],
        (; ss_iters = 21, nacc = 5);
        equilibrium = :lle,
    )
    f = map(last(found).compositions) do z
        Clapeyron.fugacity_coefficient(truth.model, P, 303.0, z; phase = :liquid) .* z
    end
    @test f[1] ≈ f[2] rtol = 1e-8
    value, ad, fd = in_k12(truth, LLE, P, 0.3, 0.7; guess = T[2], at = 0.051)
    @test isfinite(value)
    @test ad ≈ fd rtol = 1e-3
    # a fit finds the parameter of the pair again
    rows = [(; x, value = Tx) for (x, Tx) in zip(compositions, T)]
    d = data(rows, truth)
    @test only(d.groups).property == LLE && length(only(d.groups)) == 4
    @test fit_loss(d, truth) < 1e-8
    result = fit_model(
        source(rows),
        wrap(pcsaft(0.056));
        split = nothing,
        component_keys = KEYS,
        free = (k12 = (0.056, 0.0, 0.1),),
        log = nothing,
    )
    @test result.parameters.k12 ≈ 0.051 atol = 1e-4
    # a mixture that is one liquid at every temperature near the measured one
    ideal = wrap(PR(["hexane", "heptane"]))
    @test isnan(evaluate(ideal, LLE, P, 0.5, 0.5))
end

@testitem "The two liquids of an activity model at the measured temperature" setup =
    [CondensedFixture] tags = [:unit] begin
    using ThermophysicalDB, Clapeyron
    using .CondensedFixture: KEYS, LLE, P, data, source, wrap
    nrtl(a) = NRTL(
        ["methanol", "cyclohexane"];
        puremodel = BasicIdeal,
        userlocations = (;
            a = [0.0 a; a 0.0],
            b = [0.0 0.0; 0.0 0.0],
            c = [0.0 0.2; 0.2 0.0],
        ),
    )
    truth = wrap(nrtl(1.5))
    # the model is symmetric, so its two liquids are x and 1 - x at any temperature
    phases = Clapeyron.LLE(truth.model, 300.0; v0 = [0.05, 0.95])
    x = phases[1][1]
    @test 0.01 < x < 0.4
    @test phases[2][1] ≈ 1 - x rtol = 1e-6
    rows = [(; x, value = 300.0), (; x = 1 - x, value = 300.0)]
    d = data(rows, truth)
    g = only(d.groups)
    # the temperature is a condition, and the value is the fraction of the scarcer component
    @test g.property == ThermophysicalDB.LIQUID_FRACTION && g.unit == "1"
    @test g.y ≈ [x, x] && all(==(300.0), g.conditions[1])
    @test sort(g.conditions[3]) == [1.0, 2.0]
    @test fit_loss(d, truth) < 1e-6
    result = fit_model(
        source(rows),
        wrap(nrtl(1.7));
        split = nothing,
        component_keys = KEYS,
        free = (a12 = (1.7, 1.0, 3.0), a21 = (1.7, 1.0, 3.0)),
        log = nothing,
    )
    @test result.parameters.a12 ≈ 1.5 atol = 1e-2
    # a pair whose parameters give one liquid starts from the two measured ones
    plan = fit_plan(source(rows), wrap(nrtl(0.5)); split = nothing, component_keys = KEYS)
    origin = Dict(e.name => e.origin for e in plan.catalogue)
    @test origin[:a12] === :two_liquids
    @test fit_loss(plan.data, plan.model) < 1e-2 * fit_loss(plan.data, wrap(nrtl(0.5)))
    # one that has two liquids at every point stays
    kept = fit_plan(source(rows), wrap(nrtl(1.7)); split = nothing, component_keys = KEYS)
    @test first(kept.parameters.a12) == 1.7
    # no fugacity of a solute without an equation of state
    @test !ThermophysicalDB.supports_property(truth, ThermophysicalDB.HENRY_CONSTANTS[1])
end

@testitem "The temperature at which a crystal forms" setup = [CondensedFixture] tags =
    [:unit] begin
    using ThermophysicalDB, Clapeyron
    using .CondensedFixture: KEYS, LLE, P, SLE, data, in_k12, source, wrap
    names = ["water", "ethanol"]
    composite = CompositeModel(names; fluid = PCSAFT, solid = SolidHfus)
    m = wrap(composite)
    # the fluid is the model of the package, and the solid is one of its options
    @test m.model isa PCSAFT && m.options.solid.model isa SolidHfus
    @test Clapeyron.CompositeModel(m).solid === m.options.solid.model
    @test_throws ArgumentError Clapeyron.CompositeModel(wrap(PCSAFT(names)))
    for x in (0.95, 0.8)
        @test evaluate(m, SLE, P, x, 1 - x) ≈
              Clapeyron.sle_solubility_T(composite, [x, 1 - x], P) rtol = 1e-6
    end
    # the pure liquid freezes at the melting temperature of its solid
    @test evaluate(m, SLE, P, 1.0, 0.0) ≈ 273.15 rtol = 1e-6
    value, ad, fd = in_k12(m, SLE, P, 0.9, 0.1; guess = 265.0)
    @test isfinite(value)
    @test ad ≈ fd rtol = 1e-3
    @test !ThermophysicalDB.supports_property(wrap(PCSAFT(names)), SLE)
    @test ThermophysicalDB.supports_property(m, SLE)
    # an activity model with a solid, and a fit from the names
    truth = wrap(CompositeModel(names; liquid = NRTL, solid = SolidHfus))
    @test truth.model isa NRTL
    crystal = "Liquid; Crystal"
    rows = [
        (; property = SLE, x, value = evaluate(truth, SLE, P, x, 1 - x), phases = crystal) for x in (0.95, 0.9, 0.8, 0.7)
    ]
    # the crystal of a hydrate is not that of a component
    hydrate = (; first(rows)..., phases = "Liquid; Crystal of intercomponent compound 1")
    d = data([rows; hydrate], truth)
    @test length(only(d.groups)) == 4 && d.skipped == 1
    @test fit_loss(d, truth) < 1e-8
    plan = fit_plan(
        source(rows),
        PCSAFT,
        names;
        solid = SolidHfus,
        split = nothing,
        component_keys = KEYS,
    )
    @test only(plan.data.groups).property == SLE
    result = fit_model(plan; log = nothing)
    @test fit_loss(plan.data, result.model) < fit_loss(plan.data, plan.model)
    @test Clapeyron.CompositeModel(result.model).solid isa SolidHfus
    @test_throws "of a mixture" fit_plan(source(rows), PCSAFT, ["water"]; solid = SolidHfus)
end

@testitem "The constants of Henry" setup = [CondensedFixture] tags = [:unit] begin
    using ThermophysicalDB, Clapeyron
    using .CondensedFixture: HENRY, KEYS, data, in_k12, source, wrap
    eos = PR(["carbon dioxide", "water"])
    m = wrap(eos)
    T = 298.15
    H, Hb, Hc = (evaluate(m, p, T, 1, 0.0, 1.0) for p in HENRY)
    # the fugacity of the solute in the vapor of a dilute bubble point, over its mole fraction
    x = 1.0e-7
    p, vl, vv, y = Clapeyron.bubble_pressure(eos, T, [x, 1 - x])
    φ = Clapeyron.fugacity_coefficient(eos, p, T, y; phase = :v)
    @test H ≈ y[1] * φ[1] * p / x rtol = 1e-3
    # the scales, with the molar mass and the molar volume of the solvent
    water = PR(["water"])
    @test Hb / H ≈ Clapeyron.molecular_weight(water) rtol = 1e-6
    @test Hc / H ≈ Clapeyron.saturation_pressure(water, T)[2] rtol = 1e-6
    # the amount of the solute in the conditions does not count
    @test evaluate(m, HENRY[1], T, 1, 0.3, 0.7) ≈ H
    @test isnan(evaluate(m, HENRY[1], T, 1, 1.0, 0.0))
    @test isnan(evaluate(m, HENRY[1], T, 3, 0.0, 1.0))
    value, ad, fd = in_k12(m, HENRY[1], T, 1.0, 0.0, 1.0; guess = H)
    @test isfinite(value)
    @test ad ≈ fd rtol = 1e-3
    rows = [
        (; property = HENRY[1], T, component = 1, x = 0.0, value = H / 1000, unit = "kPa"),
        # an amount that the source gives in another scale: a binary has one solvent
        (; property = HENRY[2], T, component = 1, value = Hb / 1000, unit = "kPa*kg/mol"),
        (; property = HENRY[3], T, component = 1, value = Hc, unit = "kPa*dm3/mol"),
        # no component
        (; property = HENRY[1], T, x = 0.0, value = H / 1000, unit = "kPa"),
    ]
    d = data(rows, m)
    @test sort([g.property for g in d.groups]) == sort(collect(HENRY)) && d.skipped == 1
    @test fit_loss(d, m) < 1e-8
end
