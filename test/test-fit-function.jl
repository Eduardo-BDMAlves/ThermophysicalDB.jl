@testitem "property_function: the result of a fit as f(p, T), in SI, broadcast and with quantities" setup =
    [HistoryFixture] tags = [:unit] begin
    using ThermophysicalDB, Optimization, OptimizationOptimJL, ForwardDiff, Unitful
    db = HistoryFixture.history_db()
    stub = HistoryFixture.build((a = 900.0, b = 0.3, c = 1.1))
    # two properties, to see that the function must be asked for one of them
    data = fit_data(
        points(db; component = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", exact = true),
        stub;
        property = ["Mass density", "Viscosity"],
        split = (0.6, 0.2, 0.2),
    )
    function build_two(p)
        return FunctionModel(
            "Mass density" => ((P, T) -> p.a - p.b * T),
            "Viscosity" => ((P, T) -> 1.0e-3 * (p.a - p.b * T)),
        )
    end
    problem = FitProblem(
        data,
        build_two,
        ParameterSpace(a = (900.0, 500.0, 1500.0), b = (0.3, 0.0, 2.0)),
    )
    result =
        fit_parameters(problem; optimizer = OptimizationOptimJL.LBFGS(), history = :none)
    a, b = result.parameters.a, result.parameters.b

    # a fit of two properties has no default
    @test_throws ArgumentError property_function(result)
    @test_throws ArgumentError property_function(result, "Heat capacity")
    @test_throws ArgumentError property_function(result, "Mass density"; phase = "Gas")

    f = property_function(result, "Mass density")
    @test f isa FittedFunction
    @test f.property == "Mass density" && f.unit == "kg/m3" && f.phase == "Liquid"
    @test f.args == (:pressure, :temperature)
    @test occursin("Mass density", sprint(show, f))

    # SI: pascal and kelvin in, the SI unit out
    @test f(1.0e5, 300.0) ≈ a - b * 300.0
    @test property_function(result, "Viscosity")(1.0e5, 300.0) ≈ 1.0e-3 * (a - b * 300.0)
    # the composition as in Clapeyron: ignored for one component, refused for a mixture
    @test f(1.0e5, 300.0, nothing) == f(1.0e5, 300.0)
    @test f(1.0e5, 300.0, 1.0) == f(1.0e5, 300.0)
    @test f(1.0e5, 300.0, [1.0]) == f(1.0e5, 300.0)
    @test_throws ArgumentError f(1.0e5, 300.0, [0.5, 0.5])
    # many points: a broadcast, with scalars too
    values = f.([1.0e5, 2.0e5], [300.0, 310.0])
    @test values ≈ [a - b * 300.0, a - b * 310.0]
    @test f.(1.0e5, [300.0, 310.0]) ≈ [a - b * 300.0, a - b * 310.0]
    @test length(f.(1.0e5, [300.0, 310.0, 320.0])) == 3

    # quantities: converted, and the result is a quantity in the unit of the data
    q = f(100u"kPa", 26.85u"°C")
    @test q isa Unitful.AbstractQuantity
    @test Unitful.dimension(q) == Unitful.dimension(u"kg/m^3")
    @test ustrip(u"kg/m^3", q) ≈ f(1.0e5, 300.0)
    @test ustrip(u"kg/m^3", f(1u"bar", 300u"K")) ≈ f(1.0e5, 300.0)
    @test_throws ArgumentError f(1.0e5, 300u"K")      # plain numbers and quantities do not mix
    @test_throws Exception f(100u"K", 300u"K")        # a temperature is not a pressure

    # a figure takes the fit as its model: the property is the one of the data of the figure
    for (property, factor) in ("Mass density" => 1.0, "Viscosity" => 1.0e-3)
        d = plotdata(
            points(db; component = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", exact = true, property),
        )
        T = ThermophysicalDB.column(d, :temperature)
        si = ThermophysicalDB.unit_si_factor(first(ThermophysicalDB.column(d, :unit)))
        @test ThermophysicalDB.model_values(d, result) ≈ factor .* (a .- b .* T) ./ si
        same(m) = only(plot_deviation_map(d; model = m, spec = true).panels).colorrange
        @test same(result) == same(result.model)
        @test plot_residuals(d; model = [result, result.model], spec = true) isa
              ThermophysicalDB.FigureSpec
    end
    @test ThermophysicalDB.model_label(result) == "FunctionModel"

    # the shortcut of a fit with one property, and the property of a fit that has only one
    one_data = fit_data(
        points(db; component = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", exact = true),
        stub;
        property = "Mass density",
        split = (0.6, 0.2, 0.2),
    )
    one = fit_parameters(
        FitProblem(
            one_data,
            build_two,
            ParameterSpace(a = (900.0, 500.0, 1500.0), b = (0.3, 0.0, 2.0)),
        );
        optimizer = OptimizationOptimJL.LBFGS(),
        history = :none,
    )
    @test one(1.0e5, 300.0) ≈ property_function(one)(1.0e5, 300.0)
    @test one(1.0e5, 300.0) ≈ one.parameters.a - one.parameters.b * 300.0
    # the function is made with the result, not at each call
    @test property_function(one) === one.callable
    @test build_model(one) === one.model
    @test_throws ArgumentError result(1.0e5, 300.0)   # two properties: which one?

    # a model that is not a fit (a reference) has the same interface; the unit is the one given
    reference = FunctionModel("Mass density" => ((P, T) -> 1000.0 - T / 2))
    g = property_function(reference, "Mass density"; unit = "kg/m3")
    @test g(1.0e5, 300.0) == 850.0
    @test ustrip(u"kg/m^3", g(100u"kPa", 300u"K")) ≈ 850.0
    # models without presets say so (and the package does not depend on Clapeyron for it)
    @test_throws ArgumentError ThermophysicalDB.default_parameters(reference)
    h = property_function(reference, "Mass density")
    @test h(1.0e5, 300.0) == 850.0
    @test_throws ArgumentError h(100u"kPa", 300u"K")   # no unit: no quantity
end
