@testitem "models: evaluate and evaluate! with function models" tags = [:unit, :fast] begin
    using ThermophysicalDB
    # One function for every property: f(p, T).
    m = FunctionModel((p, T) -> p / 1000 + T)
    @test model_args(m, "Mass density") == (:pressure, :temperature)
    @test evaluate(m, "Mass density", 101325.0, 300.0) ≈ 101.325 + 300.0
    out = zeros(3)
    evaluate!(out, m, "Mass density", ([1.0e3, 2.0e3, 3.0e3], [10.0, 20.0, 30.0]))
    @test out == [11.0, 22.0, 33.0]

    # A function per property, with its own conditions.
    m2 = FunctionModel(
        "Mass density" => (p, T) -> 2T,
        "Vapor or sublimation pressure" => ((T -> 10T), (:temperature,));
    )
    @test model_args(m2, "Mass density") == (:pressure, :temperature)
    @test model_args(m2, "Vapor or sublimation pressure") == (:temperature,)
    out = zeros(2)
    evaluate!(out, m2, "Vapor or sublimation pressure", ([300.0, 310.0],))
    @test out == [3000.0, 3100.0]
    @test_throws ArgumentError evaluate(m2, "Viscosity", 1.0, 2.0)
    @test_throws ArgumentError model_args(m2, "Viscosity")

    # A point where the function is not defined is a NaN; another error goes up.
    nan = FunctionModel((p, T) -> T < 0 ? throw(DomainError(T)) : T)
    out = zeros(3)
    evaluate!(out, nan, "x", ([1.0, 1.0, 1.0], [5.0, -1.0, 7.0]))
    @test out[1] == 5.0 && isnan(out[2]) && out[3] == 7.0
    boom = FunctionModel((p, T) -> error("boom"))
    @test_throws ErrorException evaluate!(zeros(1), boom, "x", ([1.0], [1.0]))
    # Conditions and output must have the same length.
    @test_throws DimensionMismatch evaluate!(zeros(2), m, "x", ([1.0], [1.0, 2.0]))

    # A type of model that defines only the scalar method gets the batch method, with the phase.
    struct PhaseModel <: AbstractModel end
    ThermophysicalDB.evaluate(::PhaseModel, property::AbstractString, p, T; phase = "") =
        phase == "Liquid" ? 1000.0 + T : 1.0 + T
    out = zeros(2)
    evaluate!(out, PhaseModel(), "Mass density", ([1.0, 1.0], [1.0, 2.0]); phase = "Liquid")
    @test out == [1001.0, 1002.0]
    # A type without methods says so.
    struct Empty <: AbstractModel end
    @test_throws ArgumentError evaluate(Empty(), "Mass density", 1.0, 2.0)
    # The batch method accepts another element type (for automatic differentiation).
    d = zeros(ComplexF64, 1)
    @test evaluate!(d, m, "x", ([1.0e3], [1.0]))[1] == 2.0
end

@testitem "models: the figures evaluate a model of type AbstractModel by phase" tags =
    [:unit, :fast] begin
    using ThermophysicalDB
    struct PhaseModel2 <: AbstractModel end
    ThermophysicalDB.evaluate(::PhaseModel2, property::AbstractString, p, T; phase = "") =
        phase == "Liquid" ? 1000.0 + T : 1.0 + T
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/a",
        authors = ["A, B."],
        year = 2020,
        title = "t",
    )
    e = add_experiment!(r; components = ["LFQSCWFLJHTTHZ-UHFFFAOYSA-N"])
    for (T, ph) in ((290.0, "Liquid"), (300.0, "Gas"), (310.0, "Liquid"))
        add_measurement!(
            e;
            property = "Mass density",
            unit = "kg/m3",
            value = 800.0,
            temperature = T,
            pressure = 101.325,
            phase = ph,
        )
    end
    d = plotdata(points(db))
    v = ThermophysicalDB.model_values(d, PhaseModel2())
    phases = ThermophysicalDB.column(d, :phase)
    T = ThermophysicalDB.column(d, :temperature)
    @test v == [ph == "Liquid" ? 1000.0 + t : 1.0 + t for (t, ph) in zip(T, phases)]
    # the conditions are those that the model says for the property, unless `args` gives them
    struct HeatModel <: AbstractModel end
    ThermophysicalDB.model_args(::HeatModel, ::AbstractString) = (:temperature,)
    ThermophysicalDB.evaluate(::HeatModel, property::AbstractString, t; phase = "") =
        2.0 * t
    @test ThermophysicalDB.model_values(d, HeatModel()) == 2.0 .* T
    @test ThermophysicalDB.model_values(d, HeatModel(); args = (:temperature,)) == 2.0 .* T
    # The same model runs once: the second call gives the stored values.
    @test ThermophysicalDB.model_values(d, PhaseModel2()) === v ||
          ThermophysicalDB.model_values(d, PhaseModel2()) == v
end

@testitem "models: a model works in SI and the figures convert to the unit of the points" tags =
    [:unit, :fast] begin
    using ThermophysicalDB
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/a",
        authors = ["A, B."],
        year = 2020,
        title = "t",
    )
    e = add_experiment!(r; components = ["LFQSCWFLJHTTHZ-UHFFFAOYSA-N"])
    add_measurement!(
        e;
        property = "Mass density",
        unit = "kg/m3",
        value = 800.0,
        temperature = 300.0,
        pressure = 101.325,
        phase = "Liquid",
    )
    # In kg/m3 nothing changes; in g/cm3 the model that gives 800 kg/m3 is 0.8 g/cm3.
    d = plotdata(points(db))
    @test ThermophysicalDB.model_values(d, (p, T) -> 800.0) == [800.0]
    g = plotdata(points(db); unit = "g/cm3")
    @test ThermophysicalDB.model_values(g, (p, T) -> 800.0) ≈ [0.8]
    @test ThermophysicalDB.model_values(g, FunctionModel((p, T) -> 800.0)) ≈ [0.8]
end
