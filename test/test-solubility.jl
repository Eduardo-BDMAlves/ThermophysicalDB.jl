# The solubilities of crystals as data of a fit: the composition of the solvent that the source gives, the scales
# of the solute and the value of a model with a solid.

@testitem "The scales of a solubility and of its solvent" tags = [:unit] begin
    const T = ThermophysicalDB
    # 1 mol of solute (100 g/mol) in 9 mol of solvent (20 g/mol)
    M, Ms, x = 100.0, 20.0, 0.1
    @test T.solute_fraction("Mole fraction", x, M, NaN) == x
    @test T.solute_fraction("Mass fraction", 100 / 280, M, Ms) ≈ x
    @test T.solute_fraction("Mass ratio of solute to solvent", 100 / 180, M, Ms) ≈ x
    @test T.solute_fraction("Molality", 1 / 0.18, M, Ms) ≈ x
    # 2 mol of a (40 g/mol) and 3 mol of b (20 g/mol)
    ratio(pair) = pair[1] / pair[2]
    Ma, Mb = 40.0, 20.0
    kinds = (
        "Mole fraction" => 0.4,
        "Mass fraction" => 80 / 140,
        "Molality, mol/kg" => 2 / 0.06,
        "Amount ratio of component to other component of binary solvent" => 2 / 3,
        "Mass ratio of component to other component of binary solvent" => 80 / 60,
    )
    for (kind, a) in kinds
        @test ratio(T.solvent_moles(kind, a, NaN, Ma, Mb)) ≈ 2 / 3
        # the amount of the other component
        @test ratio(T.solvent_moles(kind, NaN, a, Mb, Ma)) ≈ 3 / 2
    end
    @test ratio(T.solvent_moles("Mass fraction", 80 / 140, 60 / 140, Ma, Mb)) ≈ 2 / 3
    @test T.solvent_moles("Volume fraction", 0.4, NaN, Ma, Mb) === nothing
    @test T.solvent_moles("Mole fraction", NaN, NaN, Ma, Mb) === nothing
    @test T.is_solubility("Mole fraction", "Liquid", "Liquid; Crystal")
    @test !T.is_solubility("Mole fraction", "Gas", "Gas; Crystal")
    @test !T.is_solubility(
        "Mole fraction",
        "Liquid",
        "Liquid; Crystal of intercomponent compound 1",
    )
end

@testitem "The composition of a solution of two salts" tags = [:unit] begin
    const T = ThermophysicalDB
    # 2 mol of a (50 g/mol) and 3 mol of b (80 g/mol) in 1 kg of water (18 g/mol)
    M = (50.0, 80.0, 18.0)
    na, nb, nw = 2.0, 3.0, 1000 / 18.0
    x = (na, nb, nw) ./ (na + nb + nw)
    mass = 1000 + 100 + 240
    a = (
        ("Molality", 2.0),
        ("Mass fraction", 100 / mass),
        ("Mole fraction", x[1]),
        ("Mass ratio of solute to solvent", 0.1),
    )
    b = (
        ("Molality, mol/kg", 3.0),
        ("Mass fraction", 240 / mass),
        ("Mole fraction", x[2]),
        ("Mass ratio of solute to solvent", 0.24),
    )
    solved(p, q) = T.two_salt_fractions(p, q, M[3])
    for (s1, v1) in a, (s2, v2) in b
        found = solved(T.amount_equation(s1, v1, 1, M), T.amount_equation(s2, v2, 2, M))
        @test all(found .≈ x)
    end
    # the amount of the water instead of that of b, and the amounts relative to the solvent without a
    measured = T.amount_equation("Mass fraction", 100 / mass, 1, M)
    @test all(solved(measured, T.amount_equation("Mass fraction", 1000 / mass, 3, M)) .≈ x)
    solvent = T.amount_equation("Mass fraction", 240 / 1240, 2, M, 1)
    @test all(solved(measured, solvent) .≈ x)
    per_mixture = T.amount_equation("Molality", 2 / 1.24, 1, M, 1)
    @test all(solved(per_mixture, solvent) .≈ x)
    @test T.amount_equation("Amount concentration (molarity), mol/dm3", 1.0, 2, M) ===
          nothing
    @test solved(measured, nothing) === nothing
    # fractions that add up to more than 1
    @test solved(
        T.amount_equation("Mass fraction", 0.6, 1, M),
        T.amount_equation("Mass fraction", 0.6, 2, M),
    ) === nothing
end

@testmodule SolubilityFixture begin
    using ThermophysicalDB, Clapeyron
    const NAMES = ["water", "ethanol", "paracetamol"]
    const KEYS = [
        "XLYOFNOQVPJJNP-UHFFFAOYSA-N",
        "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
        "RZVAJINKPMORJF-UHFFFAOYSA-N",
    ]
    const MASSES = [0.018015, 0.046069, 0.15116]

    fluid(a13, a23) = NRTL(
        NAMES;
        puremodel = BasicIdeal,
        userlocations = (;
            a = [0.0 0.3 a13; 0.2 0.0 a23; 1.5 0.4 0.0],
            b = zeros(3, 3),
            c = [0.0 0.3 0.3; 0.3 0.0 0.3; 0.3 0.3 0.0],
        ),
    )
    composite(a13, a23) = CompositeModel(NAMES; liquid = fluid(a13, a23), solid = SolidHfus)
    wrap(m) = ClapeyronModel(m; molar_mass = MASSES)

    # The points of a table with the columns of `table(...; mixture = true)`, from rows of a solute in water and
    # ethanol `(; T, value, w, ...)`, with `w` the amount of ethanol in the solvent.
    function source(rows)
        n = length(rows)
        of(name, default) = [get(r, name, default) for r in rows]
        columns = (;
            source = fill("test", n),
            doi = fill("10.0/solubility", n),
            year = fill(2026, n),
            components = fill("water + ethanol + paracetamol", n),
            xkind = fill("", n),
            property = String.(of(:property, "Mole fraction")),
            method = fill("", n),
            phase = String.(of(:phase, "Liquid")),
            temperature = Float64.(of(:T, 300.0)),
            pressure = Float64.(of(:p, 101.325)),
            x1 = fill(NaN, n),
            x2 = fill(NaN, n),
            x3 = fill(NaN, n),
            value = Float64.(of(:value, NaN)),
            unit = String.(of(:unit, "")),
            unc = fill(NaN, n),
            unc_k = fill(NaN, n),
            unc_level = fill(NaN, n),
            unc_k2 = fill(NaN, n),
            compound1 = fill(KEYS[1], n),
            compound2 = fill(KEYS[2], n),
            compound3 = fill(KEYS[3], n),
            xphase1 = fill("", n),
            xphase2 = fill("", n),
            xphase3 = fill("", n),
            property_component = fill("paracetamol", n),
            property_compound = [KEYS[k] for k in of(:solute, 3)],
            phases = String.(of(:phases, "Liquid; Crystal")),
            solvent1 = fill(NaN, n),
            solvent2 = Float64.(of(:w, NaN)),
            solvent3 = fill(NaN, n),
            solvent_kind = String.(of(:kind, "Mole fraction")),
        )
        return ThermophysicalDB.PointTable(columns)
    end
end

@testitem "The solubility of a crystal in a mixed solvent" setup = [SolubilityFixture] tags =
    [:unit] begin
    using ThermophysicalDB, Clapeyron
    using ThermophysicalDB: ForwardDiff, SOLUBILITY
    using .SolubilityFixture: KEYS, MASSES, composite, fluid, source, wrap
    options = (; split = nothing, component_keys = KEYS)
    model = composite(3.0, 0.8)
    m = wrap(model)
    P = 101325.0
    for (T, w) in ((290.0, 0.5), (310.0, 0.2))
        x = evaluate(m, SOLUBILITY, P, T, 3, 1 - w, w, 0.0)
        @test x ≈ Clapeyron.sle_solubility(
            model,
            P,
            T,
            [1 - w, w, 0.0];
            solute = ["paracetamol"],
        )[3] rtol = 1e-6
        # the crystal forms in that liquid at the same temperature
        z = [(1 - x) * (1 - w), (1 - x) * w, x]
        extension = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
        @test abs(extension.solid_condition(model, P, T, z, 3)) < 1e-8
    end
    # one solvent, the amount of the solute does not count, and no crystal above its melting temperature
    @test 0 < evaluate(m, SOLUBILITY, P, 300.0, 3, 0.0, 1.0, 0.0) < 1
    @test evaluate(m, SOLUBILITY, P, 300.0, 3, 0.4, 0.4, 0.2) ≈
          evaluate(m, SOLUBILITY, P, 300.0, 3, 0.5, 0.5, 0.0)
    @test isnan(evaluate(m, SOLUBILITY, P, 460.0, 3, 0.5, 0.5, 0.0))
    @test isnan(evaluate(m, SOLUBILITY, P, 300.0, 3, 0.0, 0.0, 1.0))
    # without a solid there is no solubility
    @test !ThermophysicalDB.supports_property(wrap(fluid(3.0, 0.8)), SOLUBILITY)

    # every scale is the same measurement
    value(T, w) = evaluate(m, SOLUBILITY, P, T, 3, 1 - w, w, 0.0)
    M = 1000 .* MASSES
    x = value(300.0, 0.4)
    solvent = 0.6 * M[1] + 0.4 * M[2]
    solute = x / (1 - x) * M[3]
    rows = [
        (; T = 290.0, w = 0.5, value = value(290.0, 0.5)),
        (; T = 310.0, w = 0.2, value = value(310.0, 0.2), p = NaN),
        (; w = 0.4, value = solute / (solute + solvent), property = "Mass fraction"),
        (;
            w = 0.4 * M[2] / solvent,
            kind = "Mass fraction",
            value = 1000 * x / (1 - x) / solvent,
            property = "Molality",
            unit = "mol/kg",
        ),
        (; T = 295.0, w = 0.7, value = value(295.0, 0.7)),
        # left out: a solvent that is not known, another crystal and a gas
        (; value = 0.01),
        (; w = 0.5, kind = "Volume fraction", value = 0.01),
        (; w = 0.5, value = 0.01, phases = "Liquid; Crystal of intercomponent compound 1"),
        (; w = 0.5, value = 0.01, phase = "Gas", phases = "Gas; Crystal"),
    ]
    d = fit_data(source(rows), m; options...)
    @test count(g -> g.property == SOLUBILITY, d.groups) == 1
    g = only(q for q in d.groups if q.property == SOLUBILITY)
    @test length(g) == 5 && g.unit == "1"
    @test fit_loss(d, m) < 1e-8

    problem = FitProblem(d, m, (a13 = (3.0, 0.0, 6.0),))
    loss(θ) = first(
        ThermophysicalDB.evaluate_near!(
            Vector{eltype(θ)}(undef, 1),
            problem.build((; a13 = θ[1])),
            SOLUBILITY,
            map(a -> [a], (P, 300.0, 3.0, 0.6, 0.4, 0.0)),
            [x],
        ),
    )
    h = 1.0e-5
    @test only(ForwardDiff.gradient(loss, [3.0])) ≈ (loss([3.0 + h]) - loss([3.0 - h])) / 2h rtol =
        1e-5
    # the fit finds the parameters again
    result = fit_model(
        source(rows),
        wrap(composite(2.6, 1.0));
        options...,
        free = (a13 = (2.6, 0.0, 6.0), a23 = (1.0, -2.0, 3.0)),
        log = nothing,
    )
    @test result.parameters.a13 ≈ 3.0 atol = 1e-3
    @test result.parameters.a23 ≈ 0.8 atol = 1e-3
end

@testitem "A solid of some of the components, and the two liquids of a binary" setup =
    [SolubilityFixture] tags = [:unit] begin
    using ThermophysicalDB, Clapeyron
    using ThermophysicalDB: SOLUBILITY
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    P = 101325.0
    # Clapeyron has no melting data of hexane
    names = ["ethanol", "hexane", "benzoic acid"]
    solid = @test_logs (:info, r"no crystal of hexane") X.plan_solid(
        names,
        (; solid = SolidHfus),
    )
    fluid = NRTL(
        names;
        puremodel = BasicIdeal,
        userlocations = (;
            a = [0.0 0.5 0.2; 0.6 0.0 1.5; 0.1 1.0 0.0],
            b = zeros(3, 3),
            c = [0.0 0.3 0.3; 0.3 0.0 0.3; 0.3 0.3 0.0],
        ),
    )
    m = ClapeyronModel(
        X.with_solid(fluid, names, solid);
        molar_mass = [0.04607, 0.08618, 0.12212],
    )
    @test 0 < evaluate(m, SOLUBILITY, P, 300.0, 3, 0.5, 0.5, 0.0) < 1
    # the crystal of ethanol keeps its place, and hexane has none
    @test 0 < evaluate(m, SOLUBILITY, P, 150.0, 1, 0.0, 1.0, 0.0) < 1
    @test isnan(evaluate(m, SOLUBILITY, P, 150.0, 2, 1.0, 0.0, 0.0))

    # each measured liquid is compared with the closer one
    binary = NRTL(
        ["water", "benzoic acid"];
        puremodel = BasicIdeal,
        userlocations = (; a = [0.0 5.0; 1.0 0.0], b = zeros(2, 2), c = [0.0 0.2; 0.2 0.0]),
    )
    b = ClapeyronModel(binary; molar_mass = [0.018015, 0.12212])
    flash(guess, phase) = only(
        ThermophysicalDB.evaluate_near!(
            [NaN],
            b,
            "Equilibrium mole fraction",
            ([400.0], [P], [2.0]),
            [guess];
            phase,
        ),
    )
    low, high = flash(0.01, "Liquid mixture 1"), flash(0.9, "Liquid mixture 1")
    @test low < high
    @test flash(0.01, "Liquid mixture 2") ≈ low rtol = 1e-8
    @test flash(0.9, "Liquid mixture 2") ≈ high rtol = 1e-8
    γ(x) = Clapeyron.activity_coefficient(binary, P, 400.0, [1 - x, x])
    @test [1 - low, low] .* γ(low) ≈ [1 - high, high] .* γ(high) rtol = 1e-6
end
