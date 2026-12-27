@testsnippet IdealGasData begin
    using ThermophysicalDB, Clapeyron
    const X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    const ETHANOL = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
    const CP = "Molar heat capacity at constant pressure"
    # the coefficients of the data, and those that a fit starts from
    const TRUE_REID = (a = [30.0], b = [0.07], c = [3.4e-4], d = [-4.5e-7], e = [1.7e-10])
    const WRONG_REID = (a = [40.0], b = [0.05], c = [3.0e-4], d = [-4.5e-7], e = [1.7e-10])
    cp0(ideal, T) = Clapeyron.VT_isobaric_heat_capacity(ideal, 1.0, T)
    truth() = PCSAFT(["ethanol"]; idealmodel = ReidIdeal, ideal_userlocations = TRUE_REID)

    # Liquid densities and heat capacities of ethanol from PC-SAFT, the heat capacities `shift`
    # higher; and the heat capacity of the ideal gas, or not, with an entropy of its own reference.
    function ideal_database(; gas::Bool, shift = 1.0)
        db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
        add_database!(db, "lit"; kind = :literature, dir = mktempdir())
        r = add_reference!(
            db;
            database = "lit",
            doi = "10.1/i",
            authors = ["I, I."],
            year = 2001,
            title = "i",
        )
        e = add_experiment!(r; components = [ETHANOL])
        m = truth()
        put(property, unit, value, T, phase) = add_measurement!(
            e;
            property,
            unit,
            value,
            temperature = T,
            pressure = 100.0,
            phase,
        )
        for T = 280.0:10.0:340.0
            put(
                "Mass density",
                "kg/m3",
                mass_density(m, 1.0e5, T; phase = :liquid),
                T,
                "Liquid",
            )
            cp = isobaric_heat_capacity(m, 1.0e5, T; phase = :liquid)
            put(CP, "J/K/mol", shift * cp, T, "Liquid")
        end
        gas || return db
        for T = 200.0:100.0:1000.0
            put(CP, "J/K/mol", cp0(m.idealmodel, T), T, "Ideal gas")
            put("Molar entropy", "J/K/mol", 280.0 + 0.1T, T, "Ideal gas")
        end
        return db
    end
    plan(db; kwargs...) = fit_plan(
        db,
        PCSAFT,
        ["ethanol"];
        idealmodel = ReidIdeal,
        ideal_userlocations = WRONG_REID,
        component_keys = [ETHANOL],
        split = nothing,
        kwargs...,
    )
    free(p) = [k for k in keys(p.parameters) if !(k in p.fixed)]
    ideal_free(p) = filter(n -> startswith(String(n), "ideal_"), free(p))
end

@testitem "Points of the ideal gas are those of the ideal part of the model" tags =
    [:clapeyron] setup = [IdealGasData] begin
    raw = truth()
    m = ClapeyronModel(raw; molar_mass = :clapeyron)
    @test evaluate(m, CP, 1.0e5, 400.0; phase = "Ideal gas") ≈ cp0(raw.idealmodel, 400.0)
    @test evaluate(m, CP, 1.0e5, 400.0; phase = "Gas") > cp0(raw.idealmodel, 400.0) + 1
    out = zeros(2)
    ThermophysicalDB.evaluate!(
        out,
        m,
        CP,
        ([1.0e5, 1.0e5], [300.0, 400.0]);
        phase = "Ideal gas",
    )
    @test out ≈ cp0.(Ref(raw.idealmodel), [300.0, 400.0])
end

@testitem "The ideal gas in a plan" tags = [:clapeyron] setup = [IdealGasData] begin
    db = ideal_database(; gas = true)
    p = plan(db)
    # fitted to the data of the ideal gas, and fixed
    @test isempty(ideal_free(p)) && !isempty(free(p))
    @test all(g -> g.phase != "Ideal gas", p.data.groups)
    @test all(
        T -> isapprox(
            cp0(p.model.model.idealmodel, T),
            cp0(truth().idealmodel, T);
            rtol = 1.0e-3,
        ),
        200:100:1000,
    )
    text = repr(MIME("text/plain"), p)
    @test occursin("9 heat capacities of the ideal gas", text)
    @test occursin(r"ideal_a +fixed at .*\(data of the ideal gas\)", text)
    # also with parameters of the user, who can take the coefficients too
    @test p.model.model.idealmodel.params.a.values ≈
          plan(db; free = :epsilon).model.model.idealmodel.params.a.values
    q = plan(db; free = (:epsilon, :ideal_a))
    @test free(q) == [:epsilon, :ideal_a] || free(q) == [:ideal_a, :epsilon]
    @test any(g -> g.phase == "Ideal gas", q.data.groups)
    # without those data: with the equation
    liquid = ideal_database(; gas = false)
    @test ideal_free(plan(liquid)) == [:ideal_a, :ideal_b, :ideal_c]
    @test length(free(plan(liquid))) > 3
    @test Set(free(plan(liquid; free = :epsilon, ideal = :fit))) ==
          Set([:epsilon, :ideal_a, :ideal_b, :ideal_c])
    @test isempty(ideal_free(plan(liquid; property = "Mass density")))
    # fixed: nothing changes the values of the ideal gas, which then is not data
    q = plan(db; ideal = :fixed)
    @test isempty(ideal_free(q))
    @test all(g -> g.phase != "Ideal gas", q.data.groups)
    @test q.model.model.idealmodel.params.a.values == WRONG_REID.a
    # the choice of the user goes first
    @test free(plan(db; free = :epsilon)) == [:epsilon]
    # only data of the ideal gas: only its coefficients change
    @test free(plan(db; property = CP, phase = "Ideal gas")) ==
          [:ideal_a, :ideal_b, :ideal_c]
    @test_throws ArgumentError plan(db; ideal = :always)
    # an ideal gas without coefficients
    basic(; kwargs...) = fit_plan(
        db,
        PCSAFT,
        ["ethanol"];
        component_keys = [ETHANOL],
        split = nothing,
        kwargs...,
    )
    @test isempty(ideal_free(basic(; idealmodel = BasicIdeal)))
    @test_throws ArgumentError basic(; idealmodel = BasicIdeal, ideal = :fit)
end

@testitem "The ideal gas of an equation when the user chooses none" tags = [:clapeyron] setup =
    [IdealGasData] begin
    ideal(p) = p.model.model.idealmodel
    choose(db; kwargs...) = fit_plan(
        db,
        PCSAFT,
        ["ethanol"];
        component_keys = [ETHANOL],
        split = nothing,
        kwargs...,
    )
    db, liquid = ideal_database(; gas = true), ideal_database(; gas = false)
    # fitted to the data of the ideal gas alone, or with the equation without them
    p = choose(db)
    @test ideal(p) isa ReidIdeal && isempty(ideal_free(p))
    @test cp0(ideal(p), 500.0) ≈ cp0(truth().idealmodel, 500.0) rtol = 1.0e-3
    p = choose(liquid)
    @test ideal(p) isa ReidIdeal && ideal_free(p) == [:ideal_a, :ideal_b, :ideal_c]
    # the model that the fit builds has it too
    @test only(unique(typeof(ideal(p)) for p in (p, choose(liquid; free = :epsilon)))) <:
          ReidIdeal
    # nothing in these data depends on it, or the user chose another
    @test ideal(choose(db; property = "Mass density")) isa BasicIdeal
    @test ideal(choose(db; idealmodel = BasicIdeal)) isa BasicIdeal
    # the pure fluids give theirs to the mixture, also when only one has such data
    names = ["ethanol", "water"]
    build(pures; kwargs...) =
        X.plan_model_and_ideal(PCSAFT, names, (; kwargs...); pures, source = nothing)
    pures = (choose(liquid).model, PCSAFT(["water"]))
    m, later = build(pures)
    @test m.model.idealmodel isa ReidIdeal && isempty(later)
    @test_throws ArgumentError build(pures; idealmodel = ReidIdeal)
    m, later = build(())
    @test m.model.idealmodel isa BasicIdeal
    @test later.default_ideal().model.idealmodel isa ReidIdeal
end

@testitem "The points of sublimation of a pure fluid" tags = [:clapeyron] begin
    using Clapeyron
    const WATER = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
    solid = CompositeModel("water"; solid = IAPWS06(), fluid = IAPWS95())
    # the measured pressure of ice at 250 K is 76.0 Pa (IAPWS)
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    ice(T) = X.sublimation_pressure(solid, T)
    @test ice(250.0) ≈ 76.0 rtol = 2.0e-3
    steam(T) = first(Clapeyron.saturation_pressure(solid.fluid, T))
    db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
    add_database!(db, "lit"; kind = :literature, dir = mktempdir())
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/s",
        authors = ["S, S."],
        year = 2001,
        title = "s",
    )
    e = add_experiment!(r; components = [WATER])
    for (phase, p, temperatures) in
        (("Crystal", ice, 240.0:10.0:270.0), ("Liquid", steam, 290.0:10.0:350.0))
        for T in temperatures
            add_measurement!(
                e;
                property = "Vapor or sublimation pressure",
                unit = "kPa",
                value = p(T) / 1000,
                temperature = T,
                phase,
            )
        end
    end
    sizes(d) = Dict(g.property => length(g) for g in d.groups)
    # a fluid alone leaves them out, and says so
    fluid = ClapeyronModel(IAPWS95(); molar_mass = :clapeyron)
    d = @test_logs (:info, r"4 points of sublimation") match_mode = :any fit_data(
        points(db),
        fluid;
        split = nothing,
    )
    @test sizes(d) == Dict("Vapor or sublimation pressure" => 7) && d.skipped == 4
    # a solid with an equation takes them, with its own equilibrium
    composite = ClapeyronModel(solid; molar_mass = :clapeyron)
    d = fit_data(points(db), composite; split = nothing)
    @test sizes(d) ==
          Dict("Vapor or sublimation pressure" => 7, "Sublimation pressure" => 4)
    @test fit_loss(d, composite) < 1.0e-10
    @test evaluate(composite, "Sublimation temperature", ice(260.0)) ≈ 260.0 rtol = 1.0e-6
    # a correlation is of the line that the user has in mind
    struct Line <: ThermophysicalDB.AbstractModel end
    @test ThermophysicalDB.sublimation_property(Line(), "x") == "x"
end

@testitem "The coefficients of the ideal gas: from their data, or fitted with the equation" tags =
    [:clapeyron] setup = [IdealGasData] begin
    deviation(ideal, T) = abs(cp0(ideal, T) / cp0(truth().idealmodel, T) - 1)
    ideal(r) = r.model.model.idealmodel
    only_ideal = (:ideal_a, :ideal_b, :ideal_c)
    # liquid heat capacities 5 % too high do not move a curve that was measured ...
    fixed = fit_model(plan(ideal_database(; gas = true, shift = 1.05); free = :epsilon))
    @test maximum(T -> deviation(ideal(fixed), T), 200.0:100.0:1000.0) < 1.0e-3
    # ... and without those data the curve follows the liquid
    together =
        fit_model(plan(ideal_database(; gas = false, shift = 1.05); free = only_ideal))
    @test deviation(ideal(together), 310.0) > 0.04
    calculated = isobaric_heat_capacity(together.model.model, 1.0e5, 310.0; phase = :liquid)
    measured = 1.05 * isobaric_heat_capacity(truth(), 1.0e5, 310.0; phase = :liquid)
    @test calculated ≈ measured rtol = 5.0e-3
end

@testitem "The models of the ideal gas that a fit reaches" tags = [:clapeyron] setup =
    [IdealGasData] begin
    reid = ReidIdeal(["ethanol"])
    for (model, names) in (
        AlyLeeIdeal => (:ideal_A, :ideal_B, :ideal_D),
        PPDSIdeal => (:ideal_B, :ideal_C, :ideal_D),
        ShomateIdeal => (:ideal_a, :ideal_b, :ideal_c),
    )
        # ethanol has no values of Aly-Lee and Shomate in Clapeyron: they follow the curve of Reid
        m = X.plan_model(PCSAFT, ["ethanol"], (; idealmodel = model))
        @test keys(ThermophysicalDB.ideal_parameters(m)) == names
        @test all(
            T -> isapprox(cp0(m.model.idealmodel, T), cp0(reid, T); rtol = 0.03),
            250:50:1000,
        )
        origin = only(e.origin for e in parameter_catalogue(m) if e.name === first(names))
        @test origin === (model === PPDSIdeal ? :clapeyron : :reid)
    end
    # none for those of groups or of the molar mass, which have a catalogue all the same
    m = ClapeyronModel(PCSAFT(["ethanol"]; idealmodel = CPLNGEstIdeal))
    @test isempty(ThermophysicalDB.ideal_parameters(m))
    @test :segment in [e.name for e in parameter_catalogue(m)]
end
