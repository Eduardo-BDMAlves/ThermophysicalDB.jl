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
