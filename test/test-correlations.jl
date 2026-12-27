# The correlations of Clapeyron as models of a fit: the saturation line, the volume of the liquid and the melting of a
# crystal, alone and as the parts of a `CompositeModel`.

@testmodule CorrelationFixture begin
    using ThermophysicalDB, Clapeyron
    const NAME = "toluene"
    const MASS = 0.092138
    wrap(m) = ClapeyronModel(m; molar_mass = MASS)

    # A table of points `(; property, T, p, value, unit)`, with the temperature in K and the pressure in kPa.
    function source(rows)
        n = length(rows)
        of(name, default) = [get(r, name, default) for r in rows]
        columns = (;
            source = fill("test", n),
            doi = fill("10.0/correlation", n),
            year = fill(2026, n),
            components = fill(NAME, n),
            property = String.(of(:property, "")),
            method = fill("", n),
            phase = String.(of(:phase, "Liquid")),
            temperature = Float64.(of(:T, NaN)),
            pressure = Float64.(of(:p, NaN)),
            x1 = fill(NaN, n),
            x2 = fill(NaN, n),
            x3 = fill(NaN, n),
            value = Float64.(of(:value, NaN)),
            unit = String.(of(:unit, "")),
            unc = fill(NaN, n),
            unc_k2 = fill(NaN, n),
            phases = String.(of(:phases, "Liquid; Gas")),
        )
        return ThermophysicalDB.PointTable(columns)
    end

    const PSAT = "Vapor or sublimation pressure"
    const BOIL = "Boiling temperature at pressure P"
    const FUSION = "Molar enthalpy of transition or fusion"
    # the equation of Clapeyron beyond the range of its own data
    function pressures(model)
        X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
        p(T) = saturation_pressure(X.without_range(model), T)[1] / 1000
        return [(; property = PSAT, T, value = p(T), unit = "kPa") for T = 290.0:20:470.0]
    end
    densities(model) = [
        (;
            property = "Mass density",
            T,
            p = 101.325,
            value = MASS / volume(model, 101325.0, T),
            unit = "kg/m3",
        ) for T = 290.0:20:470.0
    ]
end

@testitem "The value of each correlation and its derivatives" setup = [CorrelationFixture] tags =
    [:unit] begin
    using ThermophysicalDB, Clapeyron
    using ThermophysicalDB: ForwardDiff
    using .CorrelationFixture: BOIL, MASS, NAME, PSAT, densities, pressures, source, wrap
    P = 101325.0
    for eos in (AntoineEqSat, DIPPR101Sat, LeeKeslerSat)
        model = eos([NAME])
        m = wrap(model)
        p = saturation_pressure(model, 350.0)[1]
        @test evaluate(m, PSAT, 350.0) ≈ p
        @test evaluate(m, BOIL, p) ≈ 350.0 rtol = 1e-8
        @test evaluate(m, "Normal boiling temperature") ≈ evaluate(m, BOIL, P)
        @test !ThermophysicalDB.supports_property(m, "Mass density")
    end
    for eos in (RackettLiquid, YamadaGunnLiquid, COSTALD, DIPPR105Liquid)
        model = eos([NAME])
        m = wrap(model)
        v = volume(model, P, 350.0)
        @test evaluate(m, "Molar volume", 350.0; phase = "Liquid") ≈ v
        @test evaluate(m, "Mass density", 350.0; phase = "Liquid") ≈ MASS / v
        @test evaluate(m, "Amount density", 350.0; phase = "Liquid") ≈ 1 / v
        @test isnan(evaluate(m, "Mass density", 350.0; phase = "Gas"))
        @test !ThermophysicalDB.supports_property(m, PSAT)
    end
    @test_throws ArgumentError ClapeyronModel(
        AntoineEqSat([NAME, "benzene"]);
        molar_mass = :clapeyron,
    )

    # the derivatives in every fitted parameter, with a boiling temperature among the points
    for eos in
        (AntoineEqSat, DIPPR101Sat, LeeKeslerSat, RackettLiquid, COSTALD, DIPPR105Liquid)
        model = eos([NAME])
        m = wrap(model)
        saturated = ThermophysicalDB.supports_property(m, PSAT)
        rows =
            saturated ?
            [
                pressures(model)
                (; property = BOIL, p = P / 1000, value = 383.0, unit = "K")
            ] : densities(model)
        d = fit_data(source(rows), m; split = nothing)
        problem = FitProblem(d, m, ThermophysicalDB.default_parameters(m).parameters)
        x0 = [first(v) for v in values(ThermophysicalDB.default_parameters(m).parameters)]
        names = keys(ThermophysicalDB.default_parameters(m).parameters)
        for g in d.groups
            value(x) = begin
                model_x = problem.build(NamedTuple{names}(Tuple(x)))
                out = Vector{eltype(x)}(undef, length(g))
                evaluate!(out, model_x, g.property, Tuple(g.conditions); phase = g.phase)
                sum(out ./ g.y)
            end
            exact = ForwardDiff.gradient(value, x0)
            for k in eachindex(x0)
                h = 1.0e-6 * abs(x0[k])
                step = [j == k ? h : 0.0 for j in eachindex(x0)]
                @test exact[k] ≈ (value(x0 + step) - value(x0 - step)) / 2h rtol = 1e-4
            end
        end
    end
end

@testitem "Fits of the correlations of a pure fluid" setup = [CorrelationFixture] tags =
    [:unit] begin
    using ThermophysicalDB, Clapeyron
    using .CorrelationFixture: FUSION, NAME, PSAT, densities, pressures, source, wrap
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    options = (; split = nothing, log = nothing)
    # the parameters of the whole model from the data of each part
    truth = CompositeModel(
        [NAME];
        gas = BasicIdeal,
        saturation = AntoineEqSat,
        liquid = RackettLiquid,
    )
    saturation, liquid = truth.fluid.saturation, truth.fluid.liquid
    start = deepcopy(truth)
    start.fluid.saturation.params.A.values[1] *= 1.01
    start.fluid.liquid.params.Zc.values[1] *= 1.02
    far = (; property = "Mass density", T = 300.0, p = 5.0e4, value = 900.0, unit = "kg/m3")
    hot =
        (; property = "Mass density", T = 600.0, p = 101.325, value = 300.0, unit = "kg/m3")
    rows = [pressures(saturation); densities(liquid); far; hot]
    m = wrap(start)
    @test ThermophysicalDB.plan_submodels(m)[1:2] ==
          [:saturation => "AntoineEqSat", :liquid => "RackettLiquid"]
    d = @test_logs (:info, r"1 points of the liquid above 1.0 MPa") (
        :info,
        r"1 points at the critical temperature",
    ) match_mode = :any fit_data(source(rows), m; split = nothing)
    @test sum(length, d.groups) == 20
    # the user's range of pressure keeps the point at 50 MPa
    targets = ThermophysicalDB.pure_targets(m, plotdata(source(rows)), true)
    @test count(isempty, targets) == 1
    result = fit_model(source(rows), m; options...)
    @test keys(result.parameters) ==
          (:saturation_A, :saturation_B, :saturation_C, :liquid_Zc)
    @test result.parameters.liquid_Zc ≈ liquid.params.Zc.values[1] rtol = 1e-6
    @test saturation_pressure(result.model.model, 390.0)[1] ≈
          saturation_pressure(X.without_range(saturation), 390.0)[1] rtol = 1e-5
    # the range of the new correlation is that of its data
    fitted = result.model.model.fluid.saturation.params
    @test fitted.Tmin.values[1] == 290.0 && fitted.Tmax.values[1] == 470.0

    # the regressions that start a substance without coefficients
    for (eos, data) in (
        (AntoineEqSat, pressures(saturation)),
        (DIPPR101Sat, pressures(DIPPR101Sat([NAME]))),
        (DIPPR105Liquid, densities(DIPPR105Liquid([NAME]))),
    )
        model = eos([NAME])
        open = ClapeyronModel(
            model,
            eos,
            [NAME],
            (; open_parts = [Symbol[]], correlation_mass = CorrelationFixture.MASS),
        )
        groups = fit_data(source(data), open; split = nothing)
        started = X.correlation_start(open, groups)
        @test sqrt(fit_loss(groups, started)) < 0.5        # percent
        origins = [e.origin for e in ThermophysicalDB.parameter_catalogue(started).entries]
        @test :regression in origins
    end
    few = fit_data(source(pressures(saturation)[1:2]), wrap(saturation); split = nothing)
    open = ClapeyronModel(saturation, AntoineEqSat, [NAME], (; open_parts = [Symbol[]]))
    @test_throws ArgumentError X.correlation_start(open, few)

    # the solid: the transition between two crystals is not a fusion
    melting = [
        (; property = "Normal melting temperature", value = 395.0, unit = "K"),
        (; property = FUSION, value = 18.0, unit = "kJ/mol"),
        (;
            property = FUSION,
            value = 2.0,
            unit = "kJ/mol",
            phases = "Crystal 1; Crystal 2",
        ),
    ]
    melting = [
        (; r..., phase = "Crystal", phases = get(r, :phases, "Liquid; Crystal")) for
        r in melting
    ]
    solid = fit_model(
        source(melting),
        ClapeyronModel(SolidHfus(["benzoic acid"]); molar_mass = 0.12212);
        options...,
    )
    @test solid.parameters.Tm ≈ 395.0 rtol = 1e-8
    @test solid.parameters.Hfus ≈ 18000.0 rtol = 1e-8
    # and that solid in a mixture
    placed = X.plan_solid(["hexane", "benzoic acid"], (; solid = solid.model.model))
    @test placed.model === solid.model.model && length(placed.mapping) == 1
    @test_throws ArgumentError X.plan_solid(
        ["hexane", "water"],
        (; solid = solid.model.model),
    )
end
