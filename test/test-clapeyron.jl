@testitem "ClapeyronModel: phases, primitives and the registry" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    ext = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    # The phase comes from the data; no phase takes the stable root.
    @test ext.clapeyron_phase("Liquid") === :liquid
    @test ext.clapeyron_phase("Liquid (saturated)") === :liquid
    @test ext.clapeyron_phase("Gas") === :vapour
    @test ext.clapeyron_phase("Vapor (saturated)") === :vapour
    @test ext.clapeyron_phase("Fluid (supercritical or subcritical phases)") === :stable
    @test ext.clapeyron_phase("Liquid + Vapor (saturated)") === :stable
    @test ext.clapeyron_phase("") === :stable
    @test ext.clapeyron_phase("Crystal 1") === nothing
    @test ext.clapeyron_phase("Liquid crystal of unknown type") === nothing

    m = ClapeyronModel(PCSAFT, ["ethanol"]; molar_mass = :clapeyron)
    raw = PCSAFT(["ethanol"])
    p, T = 101325.0, 300.0
    @test sprint(show, m) == "ClapeyronModel(PCSAFT, [\"ethanol\"])"
    @test evaluate(m, "Mass density", p, T; phase = "Liquid") ==
          mass_density(raw, p, T; phase = :liquid)
    @test evaluate(m, "Mass density", p, T; phase = "Gas") ==
          mass_density(raw, p, T; phase = :vapour)
    @test evaluate(m, "Mass density", p, T) == mass_density(raw, p, T; phase = :stable)
    @test evaluate(m, "Mass density", p, T; phase = "Crystal") |> isnan
    @test evaluate(m, "Speed of sound", p, T; phase = "Liquid") ==
          speed_of_sound(raw, p, T; phase = :liquid)
    @test evaluate(m, "Molar heat capacity at constant pressure", p, T; phase = "Liquid") ==
          isobaric_heat_capacity(raw, p, T; phase = :liquid)
    # Saturation line: one argument, no phase.
    @test model_args(m, "Vapor or sublimation pressure") == (:temperature,)
    @test model_args(m, "Boiling temperature at pressure P") == (:pressure,)
    @test model_args(m, "Mass density") == (:pressure, :temperature)
    @test evaluate(m, "Vapor or sublimation pressure", 350.0) ==
          first(saturation_pressure(raw, 350.0))
    @test evaluate(m, "Vapor or sublimation pressure", 700.0) |> isnan    # above the critical point
    @test evaluate(m, "Molar enthalpy of vaporization or sublimation", 350.0) ==
          enthalpy_vap(raw, 350.0)
    # Batch evaluation equals the point by point one.
    Ts = [290.0, 300.0, 310.0, 320.0]
    ps = fill(p, 4)
    out = zeros(4)
    evaluate!(out, m, "Mass density", (ps, Ts); phase = "Liquid")
    @test out == [evaluate(m, "Mass density", p, T; phase = "Liquid") for T in Ts]
    evaluate!(out, m, "Mass density", (ps, Ts); phase = "Crystal")
    @test all(isnan, out)
    @test_throws DimensionMismatch evaluate!(out, m, "Mass density", (ps, Ts[1:2]))
    # A property that the registry does not have, and a registered one.
    @test_throws ArgumentError evaluate(m, "Viscosity", p, T)
    @test "Mass density" in registered_properties(:clapeyron)
    register_property!(
        :clapeyron,
        "Mass density (test)",
        (model, p, T; phase) -> 2 * mass_density(model, p, T; phase),
    )
    @test evaluate(m, "Mass density (test)", p, T; phase = "Liquid") ≈
          2 * mass_density(raw, p, T; phase = :liquid)
    # A built model.
    @test evaluate(
        ClapeyronModel(raw; molar_mass = :clapeyron),
        "Mass density",
        p,
        T;
        phase = "Liquid",
    ) == evaluate(m, "Mass density", p, T; phase = "Liquid")
end

@testitem "ClapeyronModel in the data of a fit and in the loss" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    hexane = "VLKZTOKYHMAPTN-UHFFFAOYSA-N"
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    raw = PCSAFT(["hexane"])
    for i = 1:2
        r = add_reference!(
            db;
            database = "lit",
            doi = "10.1/c$i",
            authors = ["A$i, A."],
            year = 2000 + i,
            title = "c$i",
        )
        e = add_experiment!(r; components = [hexane])
        for T = 280.0:10.0:320.0
            add_measurement!(
                e;
                property = "Mass density",
                unit = "kg/m3",
                value = mass_density(raw, 101325.0, T; phase = :liquid) * (1 + 0.001 * i),
                temperature = T,
                pressure = 101.325,
                phase = "Liquid",
            )
            add_measurement!(
                e;
                property = "Vapor or sublimation pressure",
                unit = "kPa",
                value = first(saturation_pressure(raw, T)) / 1000 * (1 - 0.002 * i),
                temperature = T,
                phase = "Liquid (saturated)",
            )
        end
    end
    m = ClapeyronModel(PCSAFT, ["hexane"]; molar_mass = :clapeyron)
    data = fit_data(points(db), m; split = nothing)
    @test length(data.groups) >= 2
    dens = fit_residuals(data, m)
    # Deviations are the offsets that were put in the points (0.1 % and 0.2 % in density), in percent.
    @test all(isfinite, reduce(vcat, dens))
    @test maximum(abs, reduce(vcat, dens)) < 0.5
    @test isfinite(fit_loss(data, m))
    # The figures and the table take the same model (values come back in the unit of the data).
    d = plotdata(db; component = hexane, property = "Mass density", phase = "Liquid")
    @test all(isfinite, ThermophysicalDB.model_values(d, m))
end

@testitem "ClapeyronModel: derived properties and properties without conditions" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    m = ClapeyronModel(PCSAFT, ["ethanol"]; molar_mass = :clapeyron)
    raw = PCSAFT(["ethanol"])
    p, T = 101325.0, 300.0
    Mw = Clapeyron.molecular_weight(raw)
    liquid(name) = evaluate(m, name, p, T; phase = "Liquid")
    @test liquid("Specific volume") ≈ 1 / mass_density(raw, p, T; phase = :liquid)
    @test liquid("Specific heat capacity at constant pressure") ≈
          isobaric_heat_capacity(raw, p, T; phase = :liquid) / Mw
    @test liquid("Specific heat capacity at constant volume") ≈
          isochoric_heat_capacity(raw, p, T; phase = :liquid) / Mw
    # The volumetric heat capacity is the density times the specific heat capacity.
    @test liquid("Heat capacity at constant pressure per volume") ≈
          liquid("Mass density") * liquid("Specific heat capacity at constant pressure")
    @test liquid("Heat capacity ratio cp/cv") ≈
          liquid("Molar heat capacity at constant pressure") /
          liquid("Molar heat capacity at constant volume")
    @test liquid("Adiabatic compressibility") ≈
          1 / (liquid("Mass density") * liquid("Speed of sound")^2)
    # Thermodynamics: the adiabatic compressibility is smaller than the isothermal one.
    @test liquid("Adiabatic compressibility") < liquid("Isothermal compressibility")
    @test liquid("Thermal pressure coefficient") ≈
          liquid("Isobaric coefficient of expansion") / liquid("Isothermal compressibility")
    # No conditions: the critical point and the normal boiling temperature.
    Tc, pc, Vc = crit_pure(raw)
    @test evaluate(m, "Critical temperature") == Tc
    @test evaluate(m, "Critical pressure") == pc
    @test evaluate(m, "Critical density") ≈ Mw / Vc
    @test evaluate(m, "Critical specific volume") ≈ Vc / Mw
    @test evaluate(m, "Critical compressibility factor") ≈ pc * Vc / (8.31446261815324 * Tc)
    @test evaluate(m, "Normal boiling temperature") ≈
          first(saturation_temperature(raw, 101325.0))
    @test model_args(m, "Critical temperature") == ()
    out = zeros(3)
    evaluate!(out, m, "Critical temperature", ())
    @test out == fill(Tc, 3)
    # On the saturation line.
    @test evaluate(m, "Molar entropy of vaporization or sublimation", 350.0) ≈
          enthalpy_vap(raw, 350.0) / 350.0
    # A derived property needs conditions that it has, and registered dependencies.
    @test_throws ArgumentError register_derived!(
        :clapeyron,
        "bad",
        ("Vapor or sublimation pressure",),
        identity;
        args = (:pressure,),
    )
    @test_throws ArgumentError register_derived!(:clapeyron, "bad", ("Nothing",), identity)
end

@testitem "ClapeyronModel: a property without conditions in the data of a fit" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    hexane = "VLKZTOKYHMAPTN-UHFFFAOYSA-N"
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/c",
        authors = ["A, A."],
        year = 2001,
        title = "c",
    )
    e = add_experiment!(r; components = [hexane])
    add_measurement!(e; property = "Critical temperature", unit = "K", value = 507.6)
    add_measurement!(e; property = "Critical temperature", unit = "K", value = 507.4)
    m = ClapeyronModel(PCSAFT, ["hexane"]; molar_mass = :clapeyron)
    data = fit_data(points(db), m; split = nothing)
    @test length(data.groups) == 1 && data.groups[1].conditions == ()
    Tc = first(crit_pure(PCSAFT(["hexane"])))
    @test fit_residuals(data, m)[1] ≈ 100 .* log.([507.6, 507.4] ./ Tc) rtol = 1e-3
end

@testitem "fit_data keeps the properties that the Clapeyron model gives" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    hexane = "VLKZTOKYHMAPTN-UHFFFAOYSA-N"
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/s",
        authors = ["A, A."],
        year = 2001,
        title = "s",
    )
    e = add_experiment!(r; components = [hexane])
    add_measurement!(
        e;
        property = "Mass density",
        unit = "kg/m3",
        value = 650.0,
        temperature = 300.0,
        pressure = 101.325,
        phase = "Liquid",
    )
    add_measurement!(
        e;
        property = "Viscosity",
        unit = "Pa s",
        value = 3.0e-4,
        temperature = 300.0,
        pressure = 101.325,
        phase = "Liquid",
    )
    m = ClapeyronModel(PCSAFT, ["hexane"]; molar_mass = :clapeyron)
    @test supports_property(m, "Mass density") && !supports_property(m, "Viscosity")
    @test supports_property(FunctionModel(identity), "anything")
    data = fit_data(points(db), m; split = nothing)
    @test [g.property for g in data.groups] == ["Mass density"]
    @test_throws ArgumentError fit_data(
        points(db),
        m;
        property = "Viscosity",
        split = nothing,
    )
end

@testitem "ClapeyronModel: fit recipe and both backends" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, ForwardDiff
    hexane = "VLKZTOKYHMAPTN-UHFFFAOYSA-N"
    truth = PCSAFT(["hexane"])
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/r",
        authors = ["R, R."],
        year = 2001,
        title = "r",
    )
    e = add_experiment!(r; components = [hexane])
    for T = 280.0:10.0:330.0, p in (1.0e5, 2.0e7)
        add_measurement!(
            e;
            property = "Mass density",
            unit = "kg/m3",
            value = mass_density(truth, p, T; phase = :liquid),
            temperature = T,
            pressure = p / 1000,
            phase = "Liquid",
        )
        add_measurement!(
            e;
            property = "Speed of sound",
            unit = "m/s",
            value = speed_of_sound(truth, p, T; phase = :liquid),
            temperature = T,
            pressure = p / 1000,
            phase = "Liquid",
        )
    end
    model = ClapeyronModel(PCSAFT, ["hexane"]; molar_mass = :clapeyron)
    data = fit_data(points(db), model; split = nothing)
    seg, sig, eps =
        truth.params.segment[1], truth.params.sigma[1] / 1.0e-10, truth.params.epsilon[1]

    # P2: the parameters as a `NamedTuple` of (initial, lower, upper); sigma is in angstrom.
    problem = FitProblem(
        data,
        model,
        (segment = (seg, 1.0, 5.0), sigma = (sig, 2.0, 5.0), epsilon = (eps, 100.0, 500.0)),
    )
    @test problem.build isa ClapeyronRecipe
    @test free_names(problem.space) == (:segment, :sigma, :epsilon)
    # At the parameters of the data the model is the data: the loss is zero.
    @test objective(problem, free_initial(problem.space)) < 1.0e-12
    # The model of the problem keeps the template unchanged (no aliasing between builds).
    other = build_model(problem, [seg + 0.3, sig, eps])
    @test other isa ClapeyronModel
    @test other.model.params.segment[1] ≈ seg + 0.3
    @test model.model.params.segment[1] == seg
    @test build_model(problem, free_initial(problem.space)).model.params.segment[1] == seg
    # The differentiation goes through the equation (dual numbers in the parameters).
    θ = [seg * 1.05, sig * 0.98, eps * 1.02]
    g = ForwardDiff.gradient(x -> objective(problem, x), θ)
    h = 1.0e-6
    fd = map(1:3) do i
        up = copy(θ)
        up[i] *= 1 + h
        dn = copy(θ)
        dn[i] *= 1 - h
        (objective(problem, up) - objective(problem, dn)) / (2 * h * θ[i])
    end
    @test g ≈ fd rtol = 1.0e-4

    # P1: the dictionaries of Clapeyron's estimation give the same problem.
    same = FitProblem(
        data,
        model,
        [
            Dict(:param => :segment, :guess => seg, :lower => 1.0, :upper => 5.0),
            Dict(
                :param => :sigma,
                :guess => sig,
                :lower => 2.0,
                :upper => 5.0,
                :factor => 1.0e-10,
            ),
            Dict(:param => :epsilon, :guess => eps, :lower => 100.0, :upper => 500.0),
        ],
    )
    @test objective(same, θ) ≈ objective(problem, θ)
    @test free_lower(same.space) == free_lower(problem.space)

    # The backend of Clapeyron's estimation minimizes the very same function.
    ext = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    estimation = ext.clapeyron_estimation(problem, problem.build, :train)
    @test Clapeyron.EstimationUtils.objective_function(estimation)(θ) ≈
          objective(problem, θ)
    # A solver of the user (here a coordinate search, with no package) recovers the parameters.
    function solver(f, x0, lower, upper)
        x = copy(x0)
        step = 0.05 .* abs.(x)
        best = f(x)
        for _ = 1:200
            for i in eachindex(x), s in (1, -1)
                y = copy(x)
                y[i] = clamp(y[i] + s * step[i], lower[i], upper[i])
                fy = f(y)
                if fy < best
                    x, best = y, fy
                end
            end
            step .*= 0.8
        end
        return x
    end
    start = fit_parameters(problem; backend = :clapeyron, solver, initial = θ)
    @test start isa FitResult
    @test start.losses.train < objective(problem, θ)
    @test start.retcode === :Success
    # Fixed parameters stay where they are.
    fixed = FitProblem(
        data,
        model,
        (segment = (seg, 1.0, 5.0), sigma = (sig, 2.0, 5.0), epsilon = (eps, 100.0, 500.0));
        fixed = :sigma,
    )
    @test free_names(fixed.space) == (:segment, :epsilon)
    res = fit_parameters(
        fixed;
        backend = :clapeyron,
        solver,
        initial = [seg * 1.02, eps * 0.99],
    )
    @test res.parameters.sigma == sig

    # Errors: no solver, a problem that is not of Clapeyron, an unknown backend, wrong parameters.
    @test_throws ArgumentError fit_parameters(problem; backend = :clapeyron)
    @test_throws ArgumentError fit_parameters(problem; backend = :nothing)
    plain = FitProblem(
        data,
        p -> FunctionModel("Mass density" => (p, T) -> p.a),
        ParameterSpace(a = 1.0),
    )
    @test_throws ArgumentError fit_parameters(plain; backend = :clapeyron, solver)
    @test_throws ArgumentError FitProblem(data, model, (segment = "two",))
    @test_throws ArgumentError FitProblem(data, model, [Dict(:param => :segment)])
    @test_throws ArgumentError FitProblem(data, model, 3)
end

@testitem "ClapeyronModel: the molar mass comes from the compound database" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    db = ThermophysicalDB.CompoundDB()
    register_compound!(
        db;
        names = ["toluene", "methylbenzene"],
        inchikey = "YXFVVABEGXRONW-UHFFFAOYSA-N",
        cas = "108-88-3",
        formula = "C7H8",
        molar_mass = 92.13842,
    )
    register_compound!(
        db;
        names = ["twin"],
        inchikey = "AAAAAAAAAAAAAA-UHFFFAOYSA-N",
        molar_mass = 10.0,
    )
    register_compound!(
        db;
        names = ["twin"],
        inchikey = "BBBBBBBBBBBBBB-UHFFFAOYSA-N",
        molar_mass = 20.0,
    )
    @test component_molar_mass("toluene"; database = db, online = false) ≈ 0.09213842
    @test component_molar_mass("108-88-3"; database = db, online = false) ≈ 0.09213842
    @test_throws ArgumentError component_molar_mass(
        "nothing like it";
        database = db,
        online = false,
    )
    @test_throws ArgumentError component_molar_mass("twin"; database = db, online = false)

    raw = PCSAFT(["toluene"])
    default_mass = Clapeyron.molecular_weight(raw)             # the parameter files: 92.14 g/mol
    m = ClapeyronModel(PCSAFT, ["toluene"]; database = db)
    @test evaluate(m, "Molar mass") ≈ 0.09213842
    @test evaluate(m, "Molar mass") != default_mass
    # Every mass quantity has the molar mass of the database, and the molar ones are untouched.
    p, T = 101325.0, 300.0
    rho = evaluate(m, "Mass density", p, T; phase = "Liquid")
    @test rho ≈ Clapeyron.molar_density(raw, p, T; phase = :liquid) * 0.09213842
    @test evaluate(m, "Specific volume", p, T; phase = "Liquid") ≈ 1 / rho
    @test evaluate(m, "Molar volume", p, T; phase = "Liquid") ==
          Clapeyron.volume(raw, p, T; phase = :liquid)
    cp = evaluate(m, "Molar heat capacity at constant pressure", p, T; phase = "Liquid")
    @test evaluate(
        m,
        "Specific heat capacity at constant pressure",
        p,
        T;
        phase = "Liquid",
    ) ≈ cp / 0.09213842
    # The model that was given is not the one that is changed when it is built from a name, the
    # other sources of the molar mass, and the errors.
    @test Clapeyron.molecular_weight(PCSAFT(["toluene"])) == default_mass
    kept = ClapeyronModel(PCSAFT, ["toluene"]; molar_mass = :clapeyron)
    @test evaluate(kept, "Molar mass") == default_mass
    given = ClapeyronModel(PCSAFT, ["toluene"]; molar_mass = 0.1)
    @test evaluate(given, "Molar mass") ≈ 0.1
    wrapped = ClapeyronModel(PCSAFT(["toluene"]); database = db)
    @test evaluate(wrapped, "Molar mass") ≈ 0.09213842
    @test model_label(m) == "PCSAFT"
    @test model_label(ClapeyronModel(SAFTVRMie, ["toluene"]; molar_mass = :clapeyron)) ==
          "SAFTVRMie"
    @test_throws ArgumentError ClapeyronModel(PCSAFT, ["toluene"]; molar_mass = :wrong)
    @test_throws ArgumentError ClapeyronModel(PCSAFT, ["toluene"]; molar_mass = -1.0)
    @test_throws ArgumentError ClapeyronModel(PCSAFT, ["toluene"]; molar_mass = [0.1, 0.2])
    # The fitted copies keep the molar mass (the recipe copies and promotes the model).
    pdb = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(pdb, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        pdb;
        database = "lit",
        doi = "10.1/m",
        authors = ["M, M."],
        year = 2001,
        title = "m",
    )
    e = add_experiment!(r; components = ["YXFVVABEGXRONW-UHFFFAOYSA-N"])
    for T = 290.0:10.0:330.0
        add_measurement!(
            e;
            property = "Mass density",
            unit = "kg/m3",
            value = 870.0 - 0.9 * (T - 290.0),
            temperature = T,
            pressure = 101.325,
            phase = "Liquid",
        )
    end
    data = fit_data(points(pdb), m; split = nothing)
    prob = FitProblem(data, m, (; segment = (2.8, 1.0, 5.0)))
    built = build_model(prob, free_initial(prob.space))
    @test evaluate(built, "Molar mass") ≈ 0.09213842
end

@testitem "ClapeyronModel: the weights of the points are the same in both backends" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    hexane = "VLKZTOKYHMAPTN-UHFFFAOYSA-N"
    truth = PCSAFT(["hexane"])
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/w",
        authors = ["W, W."],
        year = 2002,
        title = "w",
    )
    e = add_experiment!(r; components = [hexane])
    for (k, T) in enumerate(280.0:10.0:330.0)
        value = mass_density(truth, 1.0e5, T; phase = :liquid)
        add_measurement!(
            e;
            property = "Mass density",
            unit = "kg/m3",
            value,
            temperature = T,
            pressure = 100.0,
            phase = "Liquid",
            unc = k <= 3 ? 0.0005 * value : 0.01 * value,
            unc_k = 2.0,
        )
    end
    model = ClapeyronModel(PCSAFT, ["hexane"]; molar_mass = :clapeyron)
    plain = fit_data(points(db), model; split = nothing)
    data = fit_data(points(db), model; split = nothing, weights = :uncertainty)
    @test !isempty(only(data.groups).weights)
    seg, sig, eps =
        truth.params.segment[1], truth.params.sigma[1] / 1.0e-10, truth.params.epsilon[1]
    parameters =
        (segment = (seg, 1.0, 5.0), sigma = (sig, 2.0, 5.0), epsilon = (eps, 100.0, 500.0))
    problem = FitProblem(data, model, parameters)
    θ = [seg * 1.03, sig * 0.99, eps * 1.01]
    ext = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    estimation = ext.clapeyron_estimation(problem, problem.build, :train)
    f = Clapeyron.EstimationUtils.objective_function(estimation)
    @test f(θ) ≈ objective(problem, θ)
    # The weights make a difference: the weighted loss is not the plain one.
    @test objective(problem, θ) != objective(FitProblem(plain, model, parameters), θ)
end

@testitem "The properties of a fit share the states of the model" tags = [:unit] begin
    using ThermophysicalDB, Clapeyron, ForwardDiff
    using ThermophysicalDB: evaluate!, evaluate_near!
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    keeping(m) = ClapeyronModel(
        m.model,
        m.constructor,
        m.components,
        merge(m.options, (; states = X.States())),
    )
    values_of(m, property, args; phase = "Liquid") =
        evaluate!(zeros(length(first(args))), m, property, args; phase)
    names = ["ethanol", "water"]
    # (a cubic compiles much faster than a SAFT)
    pure = ClapeyronModel(PR, names[1:1]; idealmodel = ReidIdeal)
    kept = keeping(pure)
    # two states, the first one twice
    p, T = [1.0e5, 5.0e6, 1.0e5], [300.0, 330.0, 300.0]
    explicit = [
        name for (name, spec) in ThermophysicalDB.PROPERTY_REGISTRY[X.FAMILY] if
        X.at_volume(spec.f) !== nothing
    ]
    @test length(explicit) == 15
    for name in explicit
        plain = values_of(pure, name, (p, T))
        @test all(isfinite, plain) && values_of(kept, name, (p, T)) == plain
    end
    store = X.shared_states(kept, Float64, Val(1))
    @test length(store.volumes) == 2
    @test X.shared_states(pure, Float64, Val(1)) === nothing
    # the saturation line
    line = [
        name for (name, spec) in ThermophysicalDB.PROPERTY_REGISTRY[X.FAMILY] if
        X.from_saturation(spec.f) !== nothing && spec.args == (:temperature,)
    ]
    @test length(line) == 4
    for name in line
        @test values_of(kept, name, (T,)) ≈ values_of(pure, name, (T,)) rtol = 1.0e-12
    end
    @test length(store.saturations) == 2
    boiling = "Boiling temperature at pressure P"
    @test values_of(kept, boiling, (p,)) == values_of(pure, boiling, (p,))
    # a mixture, and the densities next to the measured ones
    mixture = ClapeyronModel(PR, names; idealmodel = ReidIdeal)
    both = keeping(mixture)
    args = (p, T, fill(0.4, 3), fill(0.6, 3))
    for name in ("Speed of sound", "Molar heat capacity at constant pressure")
        @test values_of(both, name, args) == values_of(mixture, name, args)
    end
    density = values_of(mixture, "Mass density", args)
    near(m, guess) =
        evaluate_near!(zeros(3), m, "Mass density", args, guess; phase = "Liquid")
    @test near(both, density .* 1.01) ≈ density rtol = 1.0e-8
    @test length(X.shared_states(both, Float64, Val(2)).near) == 2
    # the derivative goes with the volume, and other parameters have other states
    saft = ClapeyronModel(PCSAFT, names[1:1]; idealmodel = ReidIdeal)
    e0 = saft.model.params.epsilon[1]
    density_of(e, keep) = begin
        model = Clapeyron.promote_model(typeof(e), saft.model)
        model === saft.model && (model = deepcopy(model))
        model.params.epsilon[1] = e
        m = ClapeyronModel(model, saft.constructor, saft.components, saft.options)
        keep && (m = keeping(m))
        out = Vector{typeof(e)}(undef, 3)
        evaluate!(out, m, "Mass density", (p, T); phase = "Liquid")
        evaluate!(out, m, "Amount density", (p, T); phase = "Liquid")
    end
    slope(keep) = ForwardDiff.derivative(e -> density_of(e, keep), e0)
    @test slope(true) == slope(false) && all(!iszero, slope(true))
    other = ClapeyronModel(
        deepcopy(kept.model),
        kept.constructor,
        kept.components,
        kept.options,
    )
    @test isempty(X.shared_states(other, Float64, Val(1)).volumes)
end
