@testmodule FitFixture begin
    using ThermophysicalDB

    # Three references; the densities are exactly 1000 - T/2 (at 100 kPa) and the viscosities
    # exactly T/100, so that a model with these formulas has zero deviation.
    function fit_db()
        db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
        add_database!(db, "lit"; kind = :literature, dir = mktempdir())
        for (i, n) in enumerate((6, 3, 2))
            r = add_reference!(
                db;
                database = "lit",
                doi = "10.1/ref$i",
                authors = ["Author$i, A."],
                year = 2000 + i,
                title = "Title $i",
            )
            e = add_experiment!(r; components = ["LFQSCWFLJHTTHZ-UHFFFAOYSA-N"])
            for k = 1:n
                T = 280.0 + 5k + 10i
                add_measurement!(
                    e;
                    property = "Mass density",
                    unit = "kg/m3",
                    value = 1000.0 - T / 2,
                    temperature = T,
                    pressure = 100.0,
                    phase = "Liquid",
                )
            end
            i == 1 && add_measurement!(
                e;
                property = "Viscosity",
                unit = "Pa*s",
                value = 3.0,
                temperature = 300.0,
                pressure = 100.0,
                phase = "Liquid",
            )
        end
        return db
    end
end

@testitem "fit_data: groups by property and phase, split by reference" setup = [FitFixture] tags =
    [:unit, :fast] begin
    using ThermophysicalDB
    model = FunctionModel(
        "Mass density" => ((p, T) -> 1000.0 - T / 2),
        "Viscosity" => ((p, T) -> T / 100),
    )
    db = FitFixture.fit_db()
    data = fit_data(points(db), model; split = (0.5, 0.0, 0.5), split_by = :reference)
    @test length(data.groups) == 2
    @test sort([g.property for g in data.groups]) == ["Mass density", "Viscosity"]
    @test length(data) == 12 && data.skipped == 0
    @test length(data.references) == 3
    # Whole references in a subset: the 6 points of reference 1 are in training, the other
    # two (3 + 2 points) in test; the viscosity, of reference 1, follows it.
    dens = first(g for g in data.groups if g.property == "Mass density")
    @test dens.ranges == (1:6, 7:6, 7:11) && dens.args == (:pressure, :temperature)
    visc = first(g for g in data.groups if g.property == "Viscosity")
    @test visc.ranges == (1:1, 2:1, 2:1)
    @test ThermophysicalDB.npoints(data, :train) == 7 &&
          ThermophysicalDB.npoints(data, :test) == 5
    # Conditions are in pascal and kelvin: the table has kPa.
    @test all(==(1.0e5), dens.conditions[1])
    # The points of the subsets are together (training: reference 1; test: 2 and 3, in a random order).
    @test all(==(1), dens.reference[dens.ranges[1]])
    @test Set(dens.reference[dens.ranges[3]]) == Set(Int32[2, 3])
    @test occursin("2 groups", sprint(show, data))
    # The same seed gives the same split, another may differ in the order of equal sizes.
    @test fit_data(
        points(db),
        model;
        split = (0.5, 0.0, 0.5),
        split_by = :reference,
        seed = 1,
    ).reference_subset == data.reference_subset
    # No split: everything is training.
    all_train = fit_data(points(db), model; split = nothing)
    @test ThermophysicalDB.npoints(all_train, :train) == 12 &&
          ThermophysicalDB.npoints(all_train, :test) == 0
    # One property only.
    one = fit_data(points(db), model; property = "Viscosity")
    @test length(one.groups) == 1 && length(one) == 1
    @test_throws ArgumentError fit_data(
        points(db),
        model;
        property = "Thermal conductivity",
    )
    @test_throws ArgumentError fit_data(points(db), model; split = (0.0, 0.0, 0.0))
    @test_throws ArgumentError fit_data(points(db), model; group_weights = :other)
end

@testitem "split_by_reference balances the points of whole references" tags = [:unit, :fast] begin
    using ThermophysicalDB
    keys_ = ["r$i" for i = 1:10]
    sizes = [50, 40, 30, 20, 10, 10, 10, 10, 10, 10]
    s = split_by_reference(sizes, keys_, (0.7, 0.15, 0.15))
    total = sum(sizes)
    share(k) = sum(sizes[s .== k]) / total
    @test abs(share(1) - 0.7) < 0.1 && share(2) > 0 && share(3) > 0
    # The split does not depend on the order of the references.
    perm = [3, 1, 2, 10, 5, 4, 9, 8, 7, 6]
    s2 = split_by_reference(sizes[perm], keys_[perm], (0.7, 0.15, 0.15))
    @test s2 == s[perm]
    # A single reference goes to training.
    @test split_by_reference([5], ["a"], (0.7, 0.15, 0.15)) == [0x01]
    @test_throws ArgumentError split_by_reference([5], ["a"], (1, 2))
end

@testitem "fit_loss and fit_residuals" setup = [FitFixture] tags = [:unit, :fast] begin
    using ThermophysicalDB
    exact = FunctionModel(
        "Mass density" => ((p, T) -> 1000.0 - T / 2),
        "Viscosity" => ((p, T) -> 3.0),
    )
    db = FitFixture.fit_db()
    data = fit_data(points(db), exact; split = nothing)
    @test fit_loss(data, exact) == 0.0
    @test all(all(iszero, r) for r in fit_residuals(data, exact))
    # A model that is 1 % too high for the density: the deviation is ln(e / c) = -1 %.
    high = FunctionModel(
        "Mass density" => ((p, T) -> exp(0.01) * (1000.0 - T / 2)),
        "Viscosity" => ((p, T) -> 3.0),
    )
    res = fit_residuals(data, high)
    dens = findfirst(g -> g.property == "Mass density", data.groups)
    @test all(≈(-1.0), res[dens])
    # Mean over the points of each group: (1/2) * 1^2 for the density, 0 for the viscosity.
    @test fit_loss(data, high) ≈ 0.5
    # Sum: the 11 density points count one each.
    sum_data = fit_data(points(db), exact; split = nothing, group_weights = :sum)
    @test fit_loss(sum_data, high) ≈ 11 * 0.5
    # A multiplier of the group.
    weighted = fit_data(
        points(db),
        exact;
        split = nothing,
        group_weights = Dict("Mass density" => 4.0),
    )
    @test fit_loss(weighted, high) ≈ 4 * 0.5
    # Huber: delta = 0.5 (percent) makes the loss of a deviation of 1 equal to 0.5 * (1 - 0.25).
    @test fit_loss(data, high; loss = HuberLoss(0.5)) ≈ 0.5 * (1 - 0.25)
    @test_throws ArgumentError HuberLoss(0)
    # Other deviation: the absolute one, in kg/m3.
    abs_dev = DeviationSpec(:absolute)
    r = fit_residuals(data, high; deviation = abs_dev)
    @test all(<(0), r[dens])
    # A point where the model gives no value counts as the penalty.
    broken = FunctionModel(
        "Mass density" => ((p, T) -> T > 310 ? throw(DomainError(T)) : 1000.0 - T / 2),
        "Viscosity" => ((p, T) -> 3.0),
    )
    @test isnan(sum(fit_residuals(data, broken)[dens]))
    @test fit_loss(data, broken; penalty = 10.0) > 0
    # The element type of the values: the loss in BigFloat is the same number.
    @test fit_loss(data, high; T = BigFloat) ≈ 0.5
    # Subsets without points are refused.
    @test_throws ArgumentError fit_loss(data, exact; subset = :test)
    @test_throws ArgumentError fit_loss(data, exact; subset = :other)
end

@testitem "fit_data: the values of a property come in one unit" setup = [FitFixture] tags =
    [:unit, :fast] begin
    using ThermophysicalDB
    db = FitFixture.fit_db()
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/units",
        authors = ["U, U."],
        year = 2010,
        title = "Units",
    )
    e = add_experiment!(r; components = ["LFQSCWFLJHTTHZ-UHFFFAOYSA-N"])
    add_measurement!(
        e;
        property = "Mass density",
        unit = "g/cm3",
        value = 0.8,
        temperature = 300.0,
        pressure = 100.0,
        phase = "Liquid",
    )
    model = FunctionModel((p, T) -> 800.0)
    # The table gives one unit for the property, so a point in g/cm3 is converted.
    data = fit_data(points(db; property = "Mass density"), model; split = nothing)
    g = only(data.groups)
    @test g.unit == "kg/m3" && length(g) == 12
    @test count(≈(800.0), g.y) == 1
end

@testitem "fit_data: the points of each subset come in a random order, the same for a seed" setup =
    [FitFixture] tags = [:unit, :fast] begin
    using ThermophysicalDB
    model = FunctionModel(
        "Mass density" => ((p, T) -> 1000.0 - T / 2),
        "Viscosity" => ((p, T) -> 3.0),
    )
    db = FitFixture.fit_db()
    sel = points(db; property = "Mass density")
    ordered = fit_data(sel, model; split = nothing, shuffle = false)
    shuffled = fit_data(sel, model; split = nothing)
    g0, g1 = only(ordered.groups), only(shuffled.groups)
    # The selection comes sorted by article and temperature; the shuffled order is a
    # permutation of it that is not sorted.
    @test issorted(g0.reference)
    @test sort(g1.y) == sort(g0.y) && sort(g1.conditions[2]) == sort(g0.conditions[2])
    @test g1.y != g0.y
    # y and the conditions are shuffled together: the density is 1000 - T / 2.
    @test all(g1.y .≈ 1000.0 .- g1.conditions[2] ./ 2)
    # The same seed gives the same order, another seed another one.
    again = only(fit_data(sel, model; split = nothing).groups)
    other = only(fit_data(sel, model; split = nothing, seed = 2).groups)
    @test again.y == g1.y && other.y != g1.y
    # With a split, the shuffle is inside each subset: the subsets keep their ranges.
    split =
        only(fit_data(sel, model; split = (0.5, 0.0, 0.5), split_by = :reference).groups)
    train, test = split.ranges[1], split.ranges[3]
    @test length(unique(split.reference[train])) == 1
    @test Set(split.reference[test]) == Set(Int32[2, 3])
    @test split.reference[test] != sort(split.reference[test])
    # The generator gives the same numbers in every session (fixed values).
    g = ThermophysicalDB.SplitMix64(0x0000000000000001)
    @test ThermophysicalDB.next!(g) == 0x910a2dec89025cc1
end

@testitem "ParameterSpace: initial values, bounds and fixed parameters" tags =
    [:unit, :fast] begin
    using ThermophysicalDB
    s = ParameterSpace(
        segment = (2.0, 1.0, 5.0),
        sigma = (3.5, 2.5, 4.5),
        scale = 7,
        epsilon_assoc = (2500.0, 1000.0, 4000.0);
        fixed = (:epsilon_assoc,),
    )
    @test free_names(s) == (:segment, :sigma, :scale)
    @test free_initial(s) == [2.0, 3.5, 7.0]
    @test free_lower(s) == [1.0, 2.5, -Inf] && free_upper(s) == [5.0, 4.5, Inf]
    p = parameter_values(s, [2.5, 3.0, 8.0])
    @test p == (segment = 2.5, sigma = 3.0, scale = 8.0, epsilon_assoc = 2500.0)
    # Another element type goes through (the dual numbers of the differentiation).
    pb = parameter_values(s, BigFloat[2, 3, 4])
    @test pb.epsilon_assoc isa BigFloat && pb.segment isa BigFloat
    @test_throws DimensionMismatch parameter_values(s, [1.0])
    @test occursin("epsilon_assoc = 2500.0", sprint(show, s)) &&
          occursin("(fixed)", sprint(show, s))
    # Wrong spaces.
    @test_throws ArgumentError ParameterSpace()
    @test_throws ArgumentError ParameterSpace(a = (5.0, 1.0, 2.0))
    @test_throws ArgumentError ParameterSpace(a = (1.0, 2.0, 1.0))
    @test_throws ArgumentError ParameterSpace(a = "x")
    @test_throws ArgumentError ParameterSpace(a = 1.0; fixed = (:b,))
    @test_throws ArgumentError ParameterSpace(a = 1.0; fixed = :a)
end

@testitem "FitProblem: the objective of a model built from the parameters" setup =
    [FitFixture] tags = [:unit, :fast] begin
    using ThermophysicalDB
    build(p) = FunctionModel(
        "Mass density" => ((pr, T) -> p.a - p.b * T),
        "Viscosity" => ((pr, T) -> p.c),
    )
    model0 = build((a = 1000.0, b = 0.5, c = 3.0))
    data = fit_data(points(FitFixture.fit_db()), model0)
    space = ParameterSpace(
        a = (900.0, 500.0, 1500.0),
        b = (0.4, 0.0, 2.0),
        c = (3.0, 1.0, 5.0);
        fixed = :c,
    )
    prob = FitProblem(data, build, space)
    @test occursin("FitProblem(", sprint(show, prob))
    exact = [1000.0, 0.5]
    @test objective(prob, exact) == 0.0
    @test ThermophysicalDB.npoints(data, :validation) == 0 ||
          objective(prob, exact; subset = :validation) == 0.0
    @test objective(prob, [1010.0, 0.5]) > 0
    # The model that the parameters build.
    @test model_args(build_model(prob, exact), "Mass density") == (:pressure, :temperature)
    # The same loss for another element type.
    @test objective(prob, BigFloat[1010, 0.5]) ≈ objective(prob, [1010.0, 0.5])
    # Losses by subset: the subsets without points give `nothing`.
    losses = subset_losses(prob, [1010.0, 0.5])
    @test losses.train > 0 &&
          (losses.validation === nothing) ==
          (ThermophysicalDB.npoints(data, :validation) == 0)
    # The loss is zero only at the right parameters: a coarse scan finds the minimum.
    grid = [(a, b) for a = 990.0:10.0:1010.0, b = 0.4:0.05:0.6]
    best = argmin([objective(prob, [a, b]) for (a, b) in grid])
    @test grid[best] == (1000.0, 0.5)
    # A function that does not build a model is refused.
    bad = FitProblem(data, p -> 1.0, space)
    @test_throws ArgumentError objective(bad, exact)
    @test_throws DimensionMismatch objective(prob, [1.0])
end

@testitem "fit_data: split_by chooses points at random, by article or in the whole group" setup =
    [FitFixture] tags = [:unit, :fast] begin
    using ThermophysicalDB
    model = FunctionModel(
        "Mass density" => ((p, T) -> 1000.0 - T / 2),
        "Viscosity" => ((p, T) -> 3.0),
    )
    sel = points(FitFixture.fit_db(); property = "Mass density")   # 6 + 3 + 2 points
    counts(g) = map(length, g.ranges)
    # Stratified (default): every article has points in training; sizes are rounded by article.
    strat = only(fit_data(sel, model).groups)
    @test all(k -> k in strat.reference[strat.ranges[1]], Int32[1, 2, 3])
    # Rounded by article: 6 points are 4 + 1 + 1, 3 are 2 + 0 + 1 and 2 are 1 + 0 + 1.
    @test counts(strat) == (7, 1, 3)
    # By point, in the whole group: the shares of the group, 70/15/15 of 11 points (8 / 2 / 1).
    point = only(fit_data(sel, model; split_by = :point).groups)
    @test counts(point) == (8, 2, 1)
    # The same seed, the same choice; another seed another one.
    @test only(fit_data(sel, model; split_by = :point).groups).y == point.y
    @test only(fit_data(sel, model; split_by = :point, seed = 3).groups).y != point.y
    # Training, validation and test do not share points.
    all_y =
        vcat(point.y[point.ranges[1]], point.y[point.ranges[2]], point.y[point.ranges[3]])
    @test sort(all_y) == sort(point.y)
    # split = nothing and split_by do not mix with a wrong name.
    @test_throws ArgumentError fit_data(sel, model; split_by = :article)
    # The reference split does not look at the points of an article apart.
    ref = only(fit_data(sel, model; split_by = :reference).groups)
    @test length(unique(ref.reference[ref.ranges[1]])) >= 1
end

@testitem "fit_data: the values are in SI, whatever the unit of the table" setup =
    [FitFixture] tags = [:unit, :fast] begin
    using ThermophysicalDB
    db = FitFixture.fit_db()
    r = add_reference!(
        db;
        database = "lit",
        doi = "10.1/si",
        authors = ["S, S."],
        year = 2011,
        title = "SI",
    )
    e = add_experiment!(r; components = ["LFQSCWFLJHTTHZ-UHFFFAOYSA-N"])
    add_measurement!(
        e;
        property = "Viscosity",
        unit = "mPa*s",
        value = 3000.0,
        temperature = 300.0,
        pressure = 100.0,
        phase = "Liquid",
    )
    model = FunctionModel("Viscosity" => ((p, T) -> 3.0))
    # The table converts a property to one unit: here Pa*s (the first point is 3.0 Pa*s).
    data = fit_data(points(db; property = "Viscosity"), model; split = nothing)
    g = only(data.groups)
    @test all(≈(3.0), g.y)
    @test g.to_si ≈ (g.unit == "Pa*s" ? 1.0 : 1.0e-3)
    # With the unit of the figures: the model still works in SI.
    in_mpas =
        fit_data(points(db; property = "Viscosity"), model; split = nothing, unit = "mPa*s")
    h = only(in_mpas.groups)
    @test h.unit == "mPa*s" && h.to_si ≈ 1.0e-3 && all(≈(3.0), h.y)
    @test fit_loss(in_mpas, model) < 1.0e-12
    # A unit that cannot be converted says so.
    @test_throws ArgumentError ThermophysicalDB.unit_si_factor("no such unit")
    @test ThermophysicalDB.unit_si_factor("g/cm3") == 1000.0 &&
          ThermophysicalDB.unit_si_factor("mPa s") ≈ 1.0e-3
end

@testmodule WeightFixture begin
    using ThermophysicalDB

    # One article with 30 densities along 1000 - T/2, one of them wrong (a unit mistake), and
    # uncertainties of 0.1 % for the first half of the points, 1 % for the second half and none
    # for the last three.
    function weight_db(; wrong = 14)
        db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
        add_database!(db, "lit"; kind = :literature, dir = mktempdir())
        r = add_reference!(
            db;
            database = "lit",
            doi = "10.1/w",
            authors = ["W, W."],
            year = 2010,
            title = "w",
        )
        e = add_experiment!(r; components = ["LFQSCWFLJHTTHZ-UHFFFAOYSA-N"])
        for k = 1:30
            T = 280.0 + 2k
            value = 1000.0 - T / 2 + 0.05 * sin(7k)
            k == wrong && (value *= 2)
            u = k <= 15 ? 0.001 * value : k <= 27 ? 0.01 * value : NaN
            add_measurement!(
                e;
                property = "Mass density",
                unit = "kg/m3",
                value,
                temperature = T,
                pressure = 100.0,
                phase = "Liquid",
                unc = u,
                unc_k = 2.0,
            )
        end
        return db
    end
end

@testitem "fit_data: weights by uncertainty" setup = [WeightFixture] tags = [:unit, :fast] begin
    using ThermophysicalDB
    model = FunctionModel("Mass density" => ((p, T) -> 1000.0 - T / 2))
    db = WeightFixture.weight_db()
    plain = fit_data(points(db), model; split = nothing)
    @test isempty(only(plain.groups).weights)
    data = fit_data(
        points(db),
        model;
        split = nothing,
        weights = :uncertainty,
        shuffle = false,
    )
    g = only(data.groups)
    w = g.weights
    @test length(w) == 30
    # The mean of the weights is 1, so that the scale of the loss of the group does not change.
    @test sum(w) / 30 ≈ 1
    # A point with a tenth of the uncertainty counts a hundred times more (within the ratio of
    # 100 to the median one), and the points without uncertainty have the median weight.
    precise = findall(g.conditions[2] .< 311)
    loose = findall(311 .< g.conditions[2] .< 335)
    @test maximum(w[loose]) < minimum(w[precise])
    @test w[precise[1]] / w[loose[1]] ≈ 100 rtol = 1.0e-6
    missing_points = findall(g.conditions[2] .> 335)
    # (the median of the weights of the points that have an uncertainty, before the mean is set to 1)
    @test length(unique(round.(w[missing_points]; sigdigits = 10))) == 1
    # The precise points are the majority here, so the median weight is theirs.
    @test minimum(w[loose]) < w[missing_points[1]] ≈ maximum(w[precise])
    # The loss is the weighted one: a point that counts more adds more.
    biased =
        FunctionModel("Mass density" => ((p, T) -> 1000.0 - T / 2 + (T < 311 ? 1.0 : 0.0)))
    equal_loss = fit_loss(plain, biased)
    weighted_loss = fit_loss(data, biased)
    @test weighted_loss > equal_loss
    # `:drop` leaves out the points without uncertainty, a number assumes one.
    dropped = fit_data(
        points(db),
        model;
        split = nothing,
        weights = :uncertainty,
        missing_uncertainty = :drop,
    )
    @test length(dropped) == 27
    assumed = fit_data(
        points(db),
        model;
        split = nothing,
        weights = :uncertainty,
        missing_uncertainty = 0.05,
        shuffle = false,
    )
    @test length(assumed) == 30
    @test only(assumed.groups).weights[findall(
        only(assumed.groups).conditions[2] .> 335,
    )[1]] < w[loose[1]]
    # The floor and the ratio keep the weights from running away.
    capped = fit_data(
        points(db),
        model;
        split = nothing,
        weights = :uncertainty,
        weight_ratio = 2.0,
        shuffle = false,
    )
    cw = only(capped.groups).weights
    @test maximum(cw) / minimum(cw) <= 4 + 1.0e-9
    @test_throws ArgumentError fit_data(points(db), model; weights = :nothing)
    @test_throws ArgumentError fit_data(
        points(db),
        model;
        weights = :uncertainty,
        missing_uncertainty = :nothing,
    )
    @test_throws ArgumentError fit_data(points(db), model; weight_ratio = 0.5)
end

@testitem "fit_data: outliers left out before the groups" setup = [WeightFixture] tags =
    [:unit, :fast] begin
    using ThermophysicalDB
    model = FunctionModel("Mass density" => ((p, T) -> 1000.0 - T / 2))
    db = WeightFixture.weight_db(; wrong = 14)
    all_points = fit_data(points(db), model; split = nothing)
    @test length(all_points) == 30
    @test isempty(all_points.screening)
    clean = fit_data(points(db), model; split = nothing, outliers = true)
    @test length(clean) == 29
    @test length(clean.screening) == 1
    @test length(clean.screening[1].outliers.rows) == 1
    @test occursin("1 outliers left out", sprint(show, clean))
    # The fit loss without the point that was wrong is the small one of the noise.
    @test fit_loss(clean, model) < 1.0e-3 * fit_loss(all_points, model)
    # The options of `find_outliers` go as a NamedTuple, and the selection keywords still work.
    again = fit_data(
        db,
        model;
        split = nothing,
        outliers = (; level = 0.01),
        component = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
        exact = true,
    )
    @test length(again) == 29
    both = fit_data(
        points(db),
        model;
        split = nothing,
        outliers = true,
        weights = :uncertainty,
    )
    @test length(only(both.groups).weights) == 29
    @test_throws ArgumentError fit_data(points(db), model; outliers = 3)
    @test_throws ArgumentError fit_data(
        points(db),
        model;
        outliers = true,
        disputed = :nothing,
    )
    @test_throws ArgumentError fit_data(table(points(db)), model; outliers = true)
end
