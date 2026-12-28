# Properties at the states that a model solves first: along the saturation line, at the critical point of a mixture
# and in the vapor over a liquid.

@testitem "The heat capacity of the saturated liquid" tags = [:clapeyron] begin
    using Clapeyron
    const SATURATED = "Molar heat capacity at saturation pressure"
    for equation in (PR(["water"]; idealmodel = ReidIdeal), SingleFluid("water"))
        m = ClapeyronModel(equation; molar_mass = :clapeyron)
        entropy(T) = Clapeyron.VT_entropy(equation, saturation_pressure(equation, T)[2], T)
        T, h = 450.0, 0.01
        value = evaluate(m, SATURATED, T; phase = "Liquid")
        @test value ≈ T * (entropy(T + h) - entropy(T - h)) / 2h rtol = 1.0e-6
        # there is no vapour pressure above the critical temperature, and the property is of the liquid
        @test isnan(evaluate(m, SATURATED, 700.0; phase = "Liquid"))
        @test isnan(evaluate(m, SATURATED, T; phase = "Gas"))
        @test isnan(evaluate(m, SATURATED, T; phase = "Crystal"))
    end
end

@testitem "The critical point of a mixture in a fit" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, ForwardDiff
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    names = ["methane", "propane"]
    model(k) = (m = PR(names); set_k!(m, [0.0 k; k 0.0]); m)
    m = ClapeyronModel(model(0.02); molar_mass = :clapeyron)
    z = (0.4, 0.6)
    Tc, pc, Vc = crit_mix(m.model, collect(z))
    @test evaluate(m, "Critical temperature", z...) ≈ Tc
    @test evaluate(m, "Critical pressure", z...) ≈ pc
    @test evaluate(m, "Critical molar volume", z...) ≈ Vc
    # one component has no amount
    @test evaluate(m, "Critical temperature", 0.0, 1.0) ≈ crit_pure(PR(["propane"]))[1]
    recipe = X.ClapeyronRecipe(
        m,
        nothing,
        (:k12,),
        Pair{Symbol,ThermophysicalDB.OwnParameter}[],
        [X.pair_setting(m.model, :k12, :k, 1, 2, (:k12,))],
    )
    for property in ("Critical temperature", "Critical pressure", "Critical molar volume")
        function at(k)
            out = Vector{typeof(k)}(undef, 1)
            ThermophysicalDB.evaluate!(
                out,
                X.mixture_model(recipe, [k]),
                property,
                map(x -> [x], z),
            )
            return only(out)
        end
        @test ForwardDiff.derivative(at, 0.02) ≈ (at(0.021) - at(0.019)) / 0.002 rtol =
            1.0e-3
    end
end

@testitem "The partial pressure of a component over a liquid" tags = [:clapeyron] begin
    using Clapeyron
    equation = PR(["propane", "butane"])
    m = ClapeyronModel(equation; molar_mass = :clapeyron)
    T, z = 300.0, [0.3, 0.7]
    p, _, _, y = bubble_pressure(equation, T, z)
    partial(k) = evaluate(m, "Partial pressure", T, k, z...)
    @test partial(1) ≈ y[1] * p rtol = 1.0e-6
    @test partial(1) + partial(2) ≈ p rtol = 1.0e-6
    @test isnan(partial(3))
end

@testitem "The composition of a solution from the amount of its solute" tags = [:unit] begin
    const T = ThermophysicalDB
    keys_ = ["water", "ethanol", "salt"]
    M = [18.0, 46.0, 58.0]
    # a molality in one solvent, and the amount of the solute in two solvents, in three scales
    n = 5
    column(x) = fill(x, n)
    table = (;
        value = column(NaN),
        property = column(""),
        compound1 = column("water"),
        compound2 = ["salt", "ethanol", "ethanol", "ethanol", "ethanol"],
        compound3 = ["", "salt", "salt", "salt", "salt"],
        given1 = column(NaN),
        given2 = [1.0, NaN, NaN, NaN, NaN],
        given3 = [NaN, 1.0, 0.1, 0.1, 1.0],
        given_kind = [
            "Molality, mol/kg",
            "Molality, mol/kg",
            "Mole fraction",
            "Mass fraction",
            "Molality, mol/kg",
        ],
        solvent1 = [NaN, 0.5, 0.5, 0.5, NaN],
        solvent2 = column(NaN),
        solvent3 = column(NaN),
        solvent_kind = ["", "Mole fraction", "Mole fraction", "Mole fraction", ""],
    )
    data = T.PlotData(T.PointTable(table))
    amounts = T.solution_amounts!([fill(NaN, n) for _ in keys_], data, keys_, () -> M)
    x(i) = [c[i] for c in amounts]
    @test x(1) ≈ [1000 / 18, 0, 1] ./ (1000 / 18 + 1)
    # a kilogram of the solvent has 1000 / 32 moles
    @test x(2) ≈ [500 / 32, 500 / 32, 1] ./ (1000 / 32 + 1)
    @test x(3) ≈ [0.45, 0.45, 0.1]
    @test x(4) ≈ [0.45 / 32, 0.45 / 32, 0.1 / 58] ./ (0.9 / 32 + 0.1 / 58)
    # the solvent of the last point has two components and no composition
    @test all(isnan, x(5))
end

@testitem "Values relative to the pure solvent" tags = [:clapeyron] begin
    using Clapeyron
    const T = ThermophysicalDB
    names = ["water", "ethanol"]
    m = ClapeyronModel(PR(names; idealmodel = ReidIdeal); molar_mass = :clapeyron)
    x = [0.8, 0.2]
    at(property, z) = evaluate(m, property, 101325.0, 298.15, z...; phase = "Liquid")
    density, heat = "Mass density", "Molar heat capacity at constant pressure"
    difference = "Mass density [difference from reference state]"
    apparent = "Apparent molar heat capacity"
    solvent, proportion = T.PURE_SOLVENT,
    "Pure components in the same proportion at the same temperature and pressure"
    n = 5
    column(v) = fill(v, n)
    solution, pure = at(heat, x), at(heat, [1.0, 0.0])
    data = T.PlotData(
        T.PointTable((;
            property = [difference, apparent, difference, difference, density],
            phase = column("Liquid"),
            temperature = column(298.15),
            pressure = [101.325, 101.325, 101.325, NaN, 101.325],
            compound1 = column("water"),
            compound2 = column("ethanol"),
            compound3 = column(""),
            given1 = column(NaN),
            given2 = column(0.2),
            given3 = column(NaN),
            reference_state = [solvent, "", proportion, solvent, ""],
            value = [
                (at(density, x) - at(density, [1.0, 0.0])) / 1000,
                (solution - 0.8 * pure) / 0.2,
                1.0,
                1.0,
                7.0,
            ],
        )),
    )
    # an apparent volume is worked out like the apparent heat capacity
    @test T.supports_relative(m, "Apparent molar volume")
    volume = [at("Molar volume", x), at("Molar volume", [1.0, 0.0])]
    phi = map(field -> field[2:2], parent(data.table))
    phi = merge(
        phi,
        (;
            property = ["Apparent molar volume"],
            value = [(volume[1] - 0.8 * volume[2]) / 0.2],
        ),
    )
    placed, _, _ = T.place_relative!(
        ["Molar volume"],
        [[a] for a in x],
        T.PlotData(T.PointTable(phi)),
        m,
        names,
        (phi.value, ["m3/mol"], [1.0e-8]),
    )
    @test only(placed) ≈ volume[1]
    values_ =
        (data.table.value, ["g/cm3", "J/K/mol", "g/cm3", "g/cm3", "g/cm3"], fill(0.1, n))
    fitted = [density, heat, density, density, density]
    amounts = [fill(a, n) for a in x]
    value, unit, unc = T.place_relative!(fitted, amounts, data, m, names, values_)
    @test value[1] ≈ at(density, x) / 1000
    @test value[2] ≈ solution
    @test unc ≈ [0.1, 0.02, 0.1, 0.1, 0.1]
    # another reference and an unknown pressure stay out, and an absolute value is as it was
    @test fitted == [density, heat, "", "", density]
    @test value[5] == 7.0
    @test T.solvent_of_solution([0.5, 0.3, 0.2], [false, false, true]) ≈ [0.625, 0.375, 0]
    @test T.solvent_of_solution([0.5, 0.5], [false, false]) === nothing
end

@testitem "The binodal of a mixture of three liquids" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, ForwardDiff
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    names = ["water", "ethanol", "benzene"]
    model = UNIFAC(names; puremodel = BasicIdeal)
    T, p = 298.15, 101325.0
    # a tie line of the flash: both of its ends are on the binodal
    a, b, share = X.liquids_of_feed(model, T, p, [0.45, 0.1, 0.45], [0.45, 0.1, 0.45])
    @test 0 < share < 1
    for z in (a, b), k in (1, 3)
        @test X.binodal_fraction(model, T, p, k, z) ≈ z[k] rtol = 1.0e-5
        # from a point inside and one outside of the region of two liquids
        for d in (0.02, -0.02)
            0 < z[k] + d < 1 || continue
            moved = X.along_line(z, k, z[k] + d)
            @test X.binodal_fraction(model, T, p, k, moved) ≈ z[k] rtol = 1.0e-5
        end
    end
    @test isnan(X.binodal_fraction(model, T, p, 1, [0.0, 0.5, 0.5]))
    # the derivative in a parameter of a fit, with two liquids that hardly mix and one that mixes with both
    a = [0.0 0.3 3.0; 0.3 0.0 0.5; 3.0 0.5 0.0]
    c = [0.0 0.3 0.2; 0.3 0.0 0.3; 0.2 0.3 0.0]
    nrtl = NRTL(
        names;
        puremodel = BasicIdeal,
        userlocations = (; a, b = zeros(3, 3), c, Mw = [18.0, 46.0, 78.0]),
    )
    recipe = X.ClapeyronRecipe(
        ClapeyronModel(nrtl; molar_mass = :clapeyron),
        nothing,
        (:a13,),
        Pair{Symbol,ThermophysicalDB.OwnParameter}[],
        [X.pair_setting(nrtl, :a13, :a, 1, 3, (:a13,))],
    )
    a0 = 3.0
    function at(a)
        out = Vector{typeof(a)}(undef, 1)
        args = ([T], [p], [1.0], [0.85], [0.1], [0.05])
        ThermophysicalDB.evaluate!(
            out,
            X.mixture_model(recipe, [a]),
            ThermophysicalDB.BINODAL,
            args,
        )
        return only(out)
    end
    slope = ForwardDiff.derivative(at, a0)
    @test isfinite(slope) && slope != 0
    @test slope ≈ (at(a0 + 1.0e-3) - at(a0 - 1.0e-3)) / 2.0e-3 rtol = 1.0e-3
end
