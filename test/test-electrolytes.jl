@testsnippet SaltData begin
    using ThermophysicalDB, Clapeyron
    const T = ThermophysicalDB
    const X = Base.get_extension(T, :ThermophysicalDBClapeyronExt)
    const WATER = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
    const NACL = "FAPWRFPIFSIZLT-UHFFFAOYSA-M"
    const KCL = "WCUXLLCKKVVCTQ-UHFFFAOYSA-M"
    const NABR = "JHJLBTNAGRQEKS-UHFFFAOYSA-M"
    const KBR = "IOLCXVTUBQKXJR-UHFFFAOYSA-M"

    # A compound database with the ions, whose names are those of the real one.
    const COMPOUNDS = let db = T.CompoundDB()
        # an ion has its element's name, so each record without a key takes one of its own
        rows = (
            (["water"], "H2O/h1H2", 18.01528, WATER),
            (
                ["ethanol"],
                "C2H6O/c1-2-3/h3H,2H2,1H3",
                46.06844,
                "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            ),
            (["sodium chloride"], "ClH.Na/h1H;/q;+1/p-1", 58.44277, NACL),
            (["disodium dichloride"], "2ClH.2Na/h2*1H;;/q;;2*+1/p-2", 116.88554, ""),
            (["potassium chloride"], "ClH.K/h1H;/q;+1/p-1", 74.5513, KCL),
            (["sodium bromide"], "BrH.Na/h1H;/q;+1/p-1", 102.89377, NABR),
            (["potassium bromide"], "BrH.K/h1H;/q;+1/p-1", 119.0023, KBR),
            (
                ["epsomite"],
                "Mg.H2O4S.7H2O/c;1-5(2,3)4;;;;;;;/h;(H2,1,2,3,4);7*1H2/q+2;;;;;;;;/p-2",
                246.5,
                "",
            ),
            (["sodium"], "Na", 22.98977, ""),
            (["sodium", "sodium ion"], "Na/q+1", 22.98977, ""),
            (["potassium", "potassium ion"], "K/q+1", 39.0983, ""),
            (["calcium(2+)"], "Ca/q+2", 40.078, ""),
            (["copper(1+)"], "Cu/q+1", 63.546, ""),
            (["copper(2+)"], "Cu/q+2", 63.546, ""),
            (["chloride", "chloride ion"], "ClH/h1H/p-1", 35.453, ""),
            (["bromide", "bromide ion"], "BrH/h1H/p-1", 79.904, ""),
        )
        for (letter, (names, inchi, molar_mass, key)) in zip('A':'Z', rows)
            inchikey = isempty(key) ? letter^14 * "-UHFFFAOYSA-N" : key
            T.insert_record!(db; names, inchi = "InChI=1S/" * inchi, molar_mass, inchikey)
        end
        db
    end
    ions_of(inchi) = [(i.inchi, i.charge, i.count) for i in something(T.salt_ions(inchi))]
    electrolyte(eos, args...; kwargs...) =
        ElectrolyteModel(eos, args...; database = COMPOUNDS, kwargs...)

    # Solutions of the salts in molality, from `model` (whose salts are the names of `COMPOUNDS`).
    function salt_database(
        model;
        molalities = (0.5, 1.5, 3.0),
        temperatures = (298.15, 320.0),
    )
        db = T.Database(T.Member[])
        add_database!(db, "lit"; kind = :literature, dir = mktempdir())
        link_compounds!(db, COMPOUNDS)
        r = add_reference!(
            db;
            database = "lit",
            doi = "10.1/salt",
            authors = ["A, A."],
            year = 2001,
            title = "salt",
        )
        n = length(model.system.keys)
        for (j, key) in enumerate(model.system.keys[2:end])
            e = add_experiment!(
                r;
                components = [WATER, key],
                composition_scale = :molality,
                compounds = COMPOUNDS,
            )
            for t in temperatures, b in molalities
                salt = b * 18.01528e-3 / (1 + b * 18.01528e-3)
                z = zeros(n)
                z[1], z[j+1] = 1 - salt, salt
                add!(property, unit, value; pressure = 101.325) = add_measurement!(
                    e;
                    property,
                    unit,
                    value,
                    temperature = t,
                    pressure,
                    composition = (NaN, b),
                    phase = "Liquid",
                )
                rho = evaluate(model, "Mass density", 101325.0, t, z...; phase = "Liquid")
                phi = evaluate(
                    model,
                    "Osmotic coefficient",
                    101325.0,
                    t,
                    z...;
                    phase = "Liquid",
                )
                add!("Mass density", "kg/m3", rho)
                # without its pressure, as many of the archive
                add!("Osmotic coefficient", "", phi; pressure = NaN)
                p = evaluate(model, "Bubble pressure", t, z...)
                add!("Vapor or sublimation pressure", "kPa", p / 1000; pressure = NaN)
            end
        end
        return db
    end
end

@testitem "The ions of a salt are read from its InChI" tags = [:clapeyron] setup =
    [SaltData] begin
    na, cl = ("Na/q+1", 1, 1), ("ClH/h1H/p-1", -1, 1)
    @test ions_of("InChI=1S/ClH.Na/h1H;/q;+1/p-1") == [na, cl]
    @test ions_of("InChI=1S/Ca.2ClH/h;2*1H/q+2;;/p-2") ==
          [("Ca/q+2", 2, 1), ("ClH/h1H/p-1", -1, 2)]
    sulfate = "H2O4S/c1-5(2,3)4/h(H2,1,2,3,4)/p-2"
    @test ions_of("InChI=1S/2Na.H2O4S/c;;1-5(2,3)4/h;;(H2,1,2,3,4)/q2*+1;/p-2") ==
          [("Na/q+1", 1, 2), (sulfate, -2, 1)]
    nitrate = "NO3/c2-1(3)4/q-1"
    @test ions_of("InChI=1S/2NO3.Zn/c2*2-1(3)4;/q2*-1;+2") ==
          [("Zn/q+2", 2, 1), (nitrate, -1, 2)]
    @test ions_of("InChI=1S/Na.H2O/h;1H2/q+1;/p-1") == [na, ("H2O/h1H2/p-1", -1, 1)]
    # the salts of ammonia, with the charge nowhere or in the anion alone
    ammonium = "H3N/h1H3/p+1"
    @test ions_of("InChI=1S/ClH.H3N/h1H;1H3") == [(ammonium, 1, 1), cl]
    @test ions_of("InChI=1S/NO3.H3N/c2-1(3)4;/h;1H3/q-1;/p+1") ==
          [(ammonium, 1, 1), (nitrate, -1, 1)]
    # a compound that is not a salt, a hydrate and two molecules without charge
    @test T.salt_ions("InChI=1S/H2O/h1H2") === nothing
    @test T.salt_ions(
        "InChI=1S/Mg.H2O4S.7H2O/c;1-5(2,3)4;;;;;;;/h;(H2,1,2,3,4);7*1H2/q+2;;;;;;;;/p-2",
    ) === nothing
    @test T.salt_ions("InChI=1S/CH4O.H2O/c1-2;/h2H,1H3;1H2") === nothing
end

@testitem "The salts and the ions of a solution" tags = [:clapeyron] setup = [SaltData] begin
    known = X.CLAPEYRON_IONS
    s = T.electrolyte_system(
        COMPOUNDS,
        ["water", "sodium chloride", "sodium bromide"];
        known,
    )
    @test s.solvents == ["water"] && s.salts == ["sodium chloride", "sodium bromide"]
    @test s.ions == ["sodium", "chloride", "bromide"] && s.charges == [1, -1, -1]
    @test s.stoichiometry == [1 1; 1 0; 0 1]
    # from the ions: every salt of them, without the dimer
    e = T.electrolyte_system(
        COMPOUNDS,
        ["water"],
        ["sodium", "potassium", "chloride"];
        known,
    )
    @test Set(e.salts) == Set(["sodium chloride", "potassium chloride"])
    # an element is its ion when it has one, and copper has two
    @test T.find_ion(COMPOUNDS, "calcium") == ("Ca/q+2", 2)
    @test_throws "2 ions" T.find_ion(COMPOUNDS, "copper")
    @test T.ion_name(COMPOUNDS, T.SaltIon("Cu/q+2", 2, 1), known) == "copper"
    @test T.ion_name(COMPOUNDS, T.SaltIon("Cu/q+1", 1, 1), known) == "copper(1+)"
    @test_throws "no ion is called" T.find_ion(COMPOUNDS, "water")
    @test_throws "hydrate" T.electrolyte_system(COMPOUNDS, ["water", "epsomite"]; known)
    @test_throws "none of the components is a salt" T.electrolyte_system(
        COMPOUNDS,
        ["water"];
        known,
    )
    @test_throws "no salt of calcium" T.electrolyte_system(
        COMPOUNDS,
        ["water"],
        ["sodium", "calcium", "chloride"];
        known,
    )
    # one ion of a group of salts keeps its value; a salt alone tells none apart
    @test T.separable_ions([1 0; 0 1; 1 1], [1, 1, -1]) == [1, 2]
    @test isempty(T.separable_ions([1 0; 0 1; 1 0; 0 1], [1, 1, -1, -1]))
end

@testitem "The properties of a solution are those of Clapeyron" tags = [:clapeyron] setup =
    [SaltData] begin
    # the molar masses are those of the compound database: the file of ePC-SAFT has that of KBr for Br
    bromide = electrolyte(ePCSAFT, ["water", "sodium bromide"])
    @test bromide.model.neutralmodel.params.Mw.values == [18.01528, 22.98977, 79.904]
    raw = electrolyte(ePCSAFT, ["water", "sodium bromide"]; molar_mass = :clapeyron)
    @test raw.model.neutralmodel.params.Mw.values[3] ≈ 119.002
    p, t, x = 1.0e5, 298.15, 0.03
    m = electrolyte(ePCSAFT, ["water", "sodium chloride"])
    @test model_components(m) == ["water", "sodium chloride"]
    @test model_args(m, "Mean ionic activity coefficient") ==
          (:pressure, :temperature, :z1, :z2, :component)
    value(property, conditions...) = evaluate(m, property, conditions...; phase = "Liquid")
    @test value("Mass density", p, t, 1 - x, x) ≈
          mass_density(m.model, p, t, [1 - x, x, x]; phase = :liquid)
    @test value("Specific volume", p, t, 1 - x, x) ≈
          1 / value("Mass density", p, t, 1 - x, x)
    salts = [("NaCl", ("sodium" => 1, "chloride" => 1))]
    b = [x / (1 - x) / 18.01528e-3]
    @test value("Mean ionic activity coefficient", p, t, 1 - x, x, 2) ≈
          only(mean_ionic_activity_coefficient(m.model, salts, p, t, b)) rtol = 1e-6
    @test value("Osmotic coefficient", p, t, 1 - x, x) ≈
          only(osmotic_coefficient(m.model, salts, p, t, b)) rtol = 1e-6
    # the vapour pressure is close to that of the activity of the solvent and the pure solvent
    pure =
        first(saturation_pressure(Clapeyron.split_model(m.model.neutralmodel, [[1]])[1], t))
    @test value("Bubble pressure", t, 1 - x, x) ≈
          pure * value("(Relative) activity", p, t, 1 - x, x, 1) rtol = 2e-3
    out = zeros(1)
    T.evaluate_near!(out, m, "Bubble pressure", ([t], [1 - x], [x]), [2pure])
    @test only(out) ≈ value("Bubble pressure", t, 1 - x, x) rtol = 1e-7
    @test isnan(evaluate(m, "Mass density", p, t, 1 - x, x; phase = "Gas"))
    @test_throws ArgumentError value("Viscosity", p, t, 1 - x, x)
    @test_throws DimensionMismatch value("Mass density", p, t, x)
    # a point without its pressure is at that of the air
    fill_in(property) =
        T.adapt_condition(m, property, :pressure, [NaN, 2.0e5], () -> [300.0, 300.0])
    @test fill_in("Osmotic coefficient") == [101325.0, 2.0e5]
    @test isequal(fill_in("Mass density"), [NaN, 2.0e5])
end

@testitem "The derivatives of a solution in the parameters of the ions" tags = [:clapeyron] setup =
    [SaltData] begin
    using ForwardDiff
    m = electrolyte(ePCSAFT, ["water", "sodium chloride"])
    parameters = [
        X.salt_parameters(m);
        X.solvent_ion_parameters(m, [1]);
        X.diameter_parameters(m)[1:1]
    ]
    @test [q.name for q in parameters] == [:k_sodium_chloride, :k_water_sodium, :sigma_sodium]
    θ = [X.ion_value(m, q) for q in parameters]
    function value(property, conditions, guess, x)
        out = Vector{eltype(x)}(undef, 1)
        T.evaluate_near!(out, X.with_ions(m, parameters, x), property, conditions, guess)
        return only(out)
    end
    state = ([1.0e5], [320.0], [0.96], [0.04])
    for (property, conditions, guess) in (
        ("Mass density", state, [1000.0]),
        ("Mean ionic activity coefficient", (state..., [2.0]), [0.7]),
        ("Bubble pressure", state[2:end], [9.0e3]),
    )
        f = x -> value(property, conditions, guess, x)
        gradient = ForwardDiff.gradient(f, θ)
        for i in eachindex(θ)
            h = [j == i ? 1.0e-4 : 0.0 for j in eachindex(θ)]
            @test gradient[i] ≈ (f(θ + h) - f(θ - h)) / 2.0e-4 rtol = 1e-3
        end
    end
end

@testitem "A fit of salts in stages recovers the parameters" tags = [:clapeyron] setup =
    [SaltData] begin
    names = ["water", "sodium chloride", "potassium chloride"]
    m = electrolyte(ePCSAFT, names)
    moved = (; k_water_sodium = 2.30, k_water_potassium = 1.45)
    chosen = filter(q -> haskey(moved, q.name), X.solvent_ion_parameters(m))
    truth = X.with_ions(m, chosen, [moved[q.name] for q in chosen])
    db = salt_database(truth)
    fit = fit_model(db, ePCSAFT, names; log = :quiet)
    @test fit.joint === nothing
    for (name, value) in pairs(moved)
        @test fit.ions.parameters[name] ≈ value atol = 1e-3
    end
    # the second stage has nothing left to fit: the values of the files stay
    for q in X.salt_parameters(m)
        @test fit.salts.parameters[q.name] ≈ X.ion_value(m, q) atol = 5e-3
    end
    # the plan of a stage, and the same salts from their ions
    plan =
        fit_plan(db, ePCSAFT, ["water"], ["sodium", "potassium", "chloride"]; stage = :ions)
    @test Set(setdiff(keys(plan.parameters), plan.fixed)) == Set(keys(moved))
    @test Set(plan.model.system.salts) == Set(names[2:end])
    @test_throws "`stage`" fit_plan(db, ePCSAFT, names; stage = :other)
    @test_throws "`stages`" fit_model(db, ePCSAFT, names; stages = :other)
end

@testitem "A fit of one salt has the pair of its ions" tags = [:clapeyron] setup =
    [SaltData] begin
    names = ["water", "sodium chloride"]
    m = electrolyte(ePCSAFT, names)
    truth = X.with_ions(m, X.salt_parameters(m), [0.45])
    db = salt_database(truth)
    fit = fit_model(db, ePCSAFT, names; log = :quiet)
    @test fit.ions === nothing
    @test fit.salts.parameters.k_sodium_chloride ≈ 0.45 atol = 1e-3
    @test_throws "share ions" fit_model(db, ePCSAFT, names; stages = :ions_then_salts)
    @test_throws "there is no data for it" fit_plan(
        db,
        ePCSAFT,
        ["water", "potassium bromide"],
    )
end

@testitem "The molar masses of a plan are those of the compound database" tags =
    [:clapeyron] setup = [SaltData] begin
    db = T.Database(T.Member[])
    compounds = T.CompoundDB()
    T.insert_record!(compounds; names = ["methane"], molar_mass = 16.0425)
    link_compounds!(db, compounds)
    mass(m) = m.model.params.Mw.values
    @test mass(X.plan_model(PCSAFT, ["methane"], (;); source = db)) == [16.0425]
    @test mass(X.plan_model(PCSAFT, ["methane"], (;); source = nothing)) ==
          PCSAFT(["methane"]).params.Mw.values
    # a compound that the database does not have keeps the value of Clapeyron
    @test mass(X.plan_model(PCSAFT, ["ethane"], (;); source = db)) ==
          PCSAFT(["ethane"]).params.Mw.values
end

@testitem "Heat capacity, speed of sound, solubility and vapour of mixed solvents" tags =
    [:clapeyron] setup = [SaltData] begin
    using ThermophysicalDB: ForwardDiff
    p, t, x = 1.0e5, 298.15, 0.03
    m = electrolyte(ePCSAFT, ["water", "sodium chloride"]; solid = SolidKs)
    n = [1 - x, x, x]
    value(m, property, conditions...) =
        evaluate(m, property, conditions...; phase = "Liquid")
    cp = isobaric_heat_capacity(m.model, p, t, n; phase = :liquid)
    @test value(m, "Molar heat capacity at constant pressure", p, t, 1 - x, x) ≈ cp
    mass = (1 - x) * 18.01528e-3 + x * 58.44277e-3
    @test value(m, "Specific heat capacity at constant pressure", p, t, 1 - x, x) ≈
          cp / mass rtol = 1e-4
    @test value(m, "Speed of sound", p, t, 1 - x, x) ≈
          speed_of_sound(m.model, p, t, n; phase = :liquid)
    # the ideal gas of the solvent is that of Clapeyron, and an ion is an atom
    ideal = m.model.idealmodel.params.a.values
    @test ideal[1] ≈ ReidIdeal(["water"]).params.a.values[1]
    @test ideal[2] ≈ ideal[3] ≈ 2.5 * Clapeyron.R̄
    @test X.ion_heat_capacity("H2O4S/c1-5(2,3)4/h(H2,1,2,3,4)/p-2") ≈ 4 * Clapeyron.R̄
    basic = electrolyte(ePCSAFT, ["water", "sodium chloride"]; idealmodel = BasicIdeal)
    @test !T.supports_property(basic, "Speed of sound")
    @test_throws ArgumentError value(basic, "Speed of sound", p, t, 1 - x, x)

    # the solubility is that of Clapeyron
    solubility = value(m, T.SOLUBILITY, p, t, 1.0, 0.0, 2)
    composite = CompositeModel(m)
    s = sle_solubility(
        composite,
        p,
        t,
        [1.0, 0, 0];
        solute = ["sodium chloride"],
        x0 = [-1.0],
    )
    @test solubility ≈ s[2] / (s[1] + s[2]) rtol = 1e-6
    @test !T.supports_property(basic, T.SOLUBILITY)
    @test_throws ArgumentError electrolyte(
        ePCSAFT,
        ["water", "sodium chloride"];
        solid = SolidHfus,
    )
    @test_throws ArgumentError electrolyte(
        ePCSAFT,
        ["water", "sodium chloride"];
        hydrates = ("sodium chloride" => 2,),
    )
    # a hydrate dissolves more salt when its water is scarce
    hydrate(water) = electrolyte(
        ePCSAFT,
        ["water", "sodium chloride"];
        solid = SolidKs,
        solid_userlocations = (; Gform = [9000.0], Hform = [-3900.0]),
        hydrates = ("sodium chloride" => water,),
    )
    @test value(hydrate(0), T.SOLUBILITY, p, t, 1.0, 0.0, 2) ≈ solubility rtol = 1e-6
    @test value(hydrate(2), T.SOLUBILITY, p, t, 1.0, 0.0, 2) > solubility

    # a component without amount, another solvent or another salt, changes nothing
    two = electrolyte(
        ePCSAFT,
        ["water", "sodium chloride", "potassium chloride"];
        solid = SolidKs,
    )
    @test value(two, T.SOLUBILITY, p, t, 1.0, 0.0, 0.0, 2) ≈ solubility rtol = 1e-5
    # Clapeyron has no crystal of this salt
    @test isnan(value(two, T.SOLUBILITY, p, t, 1.0, 0.0, 0.0, 3))
    # a saturated solution has a ratio of 1, with another salt too, and one with less salt a lower one
    @test value(m, T.SATURATION, p, t, 1 - solubility, solubility, 2) ≈ 1 rtol = 1e-6
    @test value(two, T.SATURATION, p, t, 1 - solubility, solubility, 0.0, 2) ≈ 1 rtol = 1e-5
    @test value(m, T.SATURATION, p, t, 1 - x, x, 2) < 1
    @test isnan(value(two, T.SATURATION, p, t, 0.9, 0.05, 0.05, 3))
    @test !T.supports_property(basic, T.SATURATION)
    # the solubility of a salt in steam is not of the solution
    @test T.takes_solubility(m, "Liquid")
    @test !T.takes_solubility(m, "Fluid (supercritical or subcritical phases)")

    # the derivatives in the parameters, those of the crystal among them
    parameters = X.all_ion_parameters(m)
    x0 = [X.ion_value(m, q) for q in parameters]
    for (property, conditions) in (
        "Speed of sound" => (p, t, 1 - x, x),
        "Specific heat capacity at constant pressure" => (p, t, 1 - x, x),
        T.SOLUBILITY => (p, t, 1.0, 0.0, 2),
        T.SATURATION => (p, t, 1 - x, x, 2),
    )
        f(θ) = begin
            out = Vector{eltype(θ)}(undef, 1)
            T.evaluate!(
                out,
                X.with_ions(m, parameters, θ),
                property,
                map(c -> [c], conditions);
                phase = "Liquid",
            )
            only(out)
        end
        exact = ForwardDiff.gradient(f, x0)
        for k in eachindex(x0)
            h = X.is_crystal(parameters[k]) ? 1.0 : 1.0e-5
            step = [j == k ? h : 0.0 for j in eachindex(x0)]
            @test exact[k] ≈ (f(x0 + step) - f(x0 - step)) / 2h rtol = 1e-3 atol = 1e-8
        end
    end
end

@testitem "The crystals of a solution of two salts as data of a fit" tags = [:clapeyron] setup =
    [SaltData] begin
    names = ["water", "sodium chloride", "potassium chloride"]
    m = electrolyte(
        ePCSAFT,
        names;
        solid = SolidKs,
        solid_userlocations = (;
            # from the solubility products in molality, 38 and 7.9, in the scale of the mole fraction
            Gform = [10900.0, 14800.0],
            Hform = [3900.0, 17200.0],
            Tref = [298.15, 298.15],
        ),
    )
    water, sodium, potassium = keys_ = m.system.keys
    # a table without a database takes the molar masses of the model
    @test T.component_masses(m) ≈ [18.015, 58.443, 74.551] rtol = 1e-3
    halite, sylvite, both = sodium, potassium, "$sodium; $potassium"
    # `value` is the amount of `solute`, and `given` (the solution) or `solvent` (without the solute) that of the other
    row(
        solute,
        value,
        crystals;
        experiment = 1,
        given = NaN,
        solvent = NaN,
        scale = "Molality",
        kind = "Molality, mol/kg",
        phases = "Liquid; Crystal",
    ) = (; solute, value, crystals, experiment, given, solvent, scale, kind, phases)
    rows = [
        # the measured salt has the crystal, and then the other one
        row(potassium, 1.5, sylvite; given = 4.0),
        row(potassium, 1.5, halite; given = 5.5, experiment = 2),
        row(potassium, 1.5, sylvite; solvent = 4.0, experiment = 3),
        # both amounts are measured: two crystals are two conditions, and one crystal is one
        row(sodium, 5.0, both; experiment = 4, phases = "Liquid; Crystal; Crystal"),
        row(potassium, 2.2, both; experiment = 4, phases = "Liquid; Crystal; Crystal"),
        row(sodium, 5.6, halite; experiment = 5),
        row(potassium, 1.0, halite; experiment = 5),
        # the crystal is not known, and the other amount is a concentration
        row(potassium, 1.5, ""; given = 4.0, experiment = 6),
        row(
            potassium,
            1.5,
            sylvite;
            solvent = 4.0,
            experiment = 7,
            kind = "Amount concentration (molarity), mol/dm3",
        ),
    ]
    n = length(rows)
    of(f) = map(f, rows)
    amount(r, key, name) = r.solute != key && key != water ? getfield(r, name) : NaN
    kind(name) = [isfinite(getfield(r, name)) ? r.kind : "" for r in rows]
    source = T.PointTable((;
        source = fill("test", n),
        doi = fill("10.0/salts", n),
        year = fill(2026, n),
        components = fill(join(names, " + "), n),
        xkind = fill("", n),
        property = of(r -> r.scale),
        method = fill("", n),
        phase = fill("Liquid", n),
        temperature = fill(298.15, n),
        pressure = fill(101.325, n),
        x1 = fill(NaN, n),
        x2 = fill(NaN, n),
        x3 = fill(NaN, n),
        value = of(r -> r.value),
        unit = fill("mol/kg", n),
        unc = fill(NaN, n),
        unc_k = fill(NaN, n),
        unc_level = fill(NaN, n),
        unc_k2 = fill(NaN, n),
        compound1 = fill(water, n),
        compound2 = fill(sodium, n),
        compound3 = fill(potassium, n),
        xphase1 = fill("", n),
        xphase2 = fill("", n),
        xphase3 = fill("", n),
        property_component = of(r -> r.solute),
        property_compound = of(r -> r.solute),
        phases = of(r -> r.phases),
        crystals = of(r -> r.crystals),
        experiment = of(r -> r.experiment),
        given1 = fill(NaN, n),
        given2 = of(r -> amount(r, sodium, :given)),
        given3 = of(r -> amount(r, potassium, :given)),
        given_kind = kind(:given),
        solvent1 = fill(NaN, n),
        solvent2 = of(r -> amount(r, sodium, :solvent)),
        solvent3 = of(r -> amount(r, potassium, :solvent)),
        solvent_kind = kind(:solvent),
    ))
    data = @test_logs (:info, r"1 points of solutions of two salts.*crystal") (
        :info,
        r"1 points of solutions of two salts.*both amounts",
    ) match_mode = :any T.fit_data(source, m; split = nothing, component_keys = keys_)
    g = only(data.groups)
    @test g.property == T.SATURATION && all(==(1.0), g.y) && length(g) == 6
    crystal = Int.(last(g.conditions))
    @test sort(crystal) == [2, 2, 2, 3, 3, 3]
    molality(k) = 1000 / 18.01528 .* g.conditions[2+k] ./ g.conditions[3]
    found =
        Set(zip(round.(molality(2); digits = 2), round.(molality(3); digits = 2), crystal))
    @test found ==
          Set([(4.0, 1.5, 3), (5.5, 1.5, 2), (5.0, 2.2, 2), (5.0, 2.2, 3), (5.6, 1.0, 2)])
    calculated = map(g.conditions...) do conditions...
        evaluate(m, T.SATURATION, conditions...; phase = "Liquid")
    end
    @test all(isfinite, calculated) && all(0.5 .< calculated .< 2)
end

@testitem "The vapour pressure of two solvents with a salt" tags = [:clapeyron] setup =
    [SaltData] begin
    using ThermophysicalDB: ForwardDiff
    m = electrolyte(ePCSAFT, ["water", "ethanol", "sodium chloride"]; solid = SolidKs)
    t, z = 330.0, [0.6, 0.35, 0.05]
    n = X.ion_amounts(m.system, z)
    p = evaluate(m, "Bubble pressure", t, z...)
    @test p ≈ first(bubble_pressure(m.model, t, n ./ sum(n))) rtol = 1e-6
    # the pair of the solvents is a parameter that the user frees
    pair = only(X.solvent_parameters(m))
    @test pair.name === :k_water_ethanol
    @test !haskey(T.default_parameters(m).parameters, pair.name)
    k = X.ion_value(m, pair)
    pressure(k) = evaluate(X.with_ions(m, [pair], [k]), "Bubble pressure", t, z...)
    function dual_pressure(k)
        out = Vector{typeof(k)}(undef, 1)
        T.evaluate!(
            out,
            X.with_ions(m, [pair], [k]),
            "Bubble pressure",
            ([t], [z[1]], [z[2]], [z[3]]),
        )
        return only(out)
    end
    @test ForwardDiff.derivative(dual_pressure, k) ≈
          (pressure(k + 1e-4) - pressure(k - 1e-4)) / 2e-4 rtol = 1e-3
    # the boiling temperature is the inverse of the vapour pressure, from any start
    boiling(m; start...) =
        X.solution_boiling(Dict{Vector{Float64},Any}(), m, p, z; start...)
    @test evaluate(m, "Bubble temperature", p, z...) ≈ t rtol = 1e-7
    @test boiling(m; guess = 350.0) ≈ t rtol = 1e-7
    # the vapour is that of Clapeyron, at the temperature or at the pressure
    y = last(bubble_pressure(m.model, t, n ./ sum(n)))
    fraction(m, property, at) = evaluate(m, property, at, z..., 1; phase = "Gas")
    @test fraction(m, X.VAPOUR_AT_TEMPERATURE, t) ≈ y[1] rtol = 1e-6
    @test fraction(m, X.VAPOUR_AT_PRESSURE, p) ≈ y[1] rtol = 1e-6
    @test isnan(evaluate(m, X.VAPOUR_AT_TEMPERATURE, t, z..., 3; phase = "Gas"))
    for (property, at) in
        (("Bubble temperature", p), (X.VAPOUR_AT_TEMPERATURE, t), (X.VAPOUR_AT_PRESSURE, p))
        last_ = property == "Bubble temperature" ? () : ([1],)
        function at_pair(k)
            out = Vector{typeof(k)}(undef, 1)
            args = ([at], [z[1]], [z[2]], [z[3]], last_...)
            T.evaluate!(out, X.with_ions(m, [pair], [k]), property, args)
            return only(out)
        end
        @test ForwardDiff.derivative(at_pair, k) ≈
              (at_pair(k + 1e-4) - at_pair(k - 1e-4)) / 2e-4 rtol = 1e-3
    end
    # and the solubility in the two solvents
    solubility =
        evaluate(m, T.SOLUBILITY, 1.0e5, 298.15, 0.8, 0.2, 0.0, 3; phase = "Liquid")
    @test 0 < solubility < 1
    @test_throws ArgumentError electrolyte(
        ePCSAFT,
        ["water", "ethanol", "sodium chloride"];
        solid = SolidKs,
        hydrates = ("sodium chloride" => 2,),
    )
end
