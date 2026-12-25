@testmodule RegionData begin
    using ThermophysicalDB

    const D = "Mass density"

    # The densities (kg/m3) at `T` (K) and `p` (Pa) as a table of points of two references, and a
    # measured critical point when `critical` gives it.
    function density_table(T, p, value; critical = nothing)
        db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
        add_database!(db, "lit"; kind = :literature, dir = mktempdir())
        for i = 1:2
            r = add_reference!(
                db;
                database = "lit",
                doi = "10.1/ref$i",
                authors = ["Author$i, A."],
                year = 2000 + i,
                title = "Title $i",
            )
            e = add_experiment!(r; components = ["ATUOYWHBWRKTHZ-UHFFFAOYSA-N"])
            for k = i:2:length(T)
                add_measurement!(
                    e;
                    property = D,
                    unit = "kg/m3",
                    phase = "Fluid",
                    value = value[k],
                    temperature = T[k],
                    pressure = p[k] / 1000,
                )
            end
            (i == 1 && critical !== nothing) || continue
            Tc, pc = critical
            for (property, v, unit) in
                (("Critical temperature", Tc, "K"), ("Critical pressure", pc / 1000, "kPa"))
                add_measurement!(e; property, unit, value = v, phase = "Gas")
            end
        end
        return points(db)
    end
end

@testitem "The points near the critical point are a group of a fit" setup = [RegionData] begin
    using .RegionData: density_table, D
    using ThermophysicalDB:
        FitGroup, region_groups, join_regions, near_critical, phase_label
    # an equation with a critical point at 300 K and 5 MPa: a linear density
    struct NearModel <: ThermophysicalDB.AbstractModel end
    ThermophysicalDB.supports_property(::NearModel, p::AbstractString) = p == D
    ThermophysicalDB.region_context(::NearModel) =
        (; Tc = 300.0, pc = 5.0e6, saturation = T -> 5.0e6 * exp(-7 * (300 / T - 1)))
    n = 60
    T = [k % 3 == 0 ? 303.0 : 330.0 + k for k = 1:n]
    p = [k % 3 == 0 ? 5.1e6 : 9.0e6 + 1.0e4 * k for k = 1:n]
    rows = density_table(T, p, 500.0 .+ (1:n))
    model = NearModel()
    whole = fit_data(rows, model; regions = nothing)
    split_ = fit_data(rows, model)
    @test length(whole.groups) == 1 && length(split_.groups) == 2
    far, near = split_.groups
    @test far.region === :all && near.region === :near_critical
    @test all(==(303.0), near.conditions[findfirst(==(:temperature), near.args)])
    @test length(near) == 20
    # the same points in the same subsets, and the scales share the weight of the property
    for s in (:train, :validation, :test)
        @test ThermophysicalDB.npoints(split_, s) == ThermophysicalDB.npoints(whole, s)
        r = only(whole.groups)
        joined = only(join_regions(split_).groups)
        @test sort(joined.y[ThermophysicalDB.subset_range(joined, s)]) ==
              sort(r.y[ThermophysicalDB.subset_range(r, s)])
    end
    @test near.scale ≈
          0.2 * length(near.ranges[1]) / ThermophysicalDB.npoints(split_, :train)
    @test phase_label(near) == "Fluid, near critical" && phase_label(far) == "Fluid"

    # the weight of the region, on top of that of the property
    weighted(w) = fit_data(rows, model; group_weights = w).groups
    @test weighted(Dict((D, :near_critical) => 0.4))[2].scale ≈ 2 * near.scale
    @test weighted(Dict((D, :near_critical) => 0.4))[1].scale ≈ far.scale
    @test weighted(Dict(D => 3.0, :near_critical => 0.5))[2].scale ≈ 7.5 * near.scale
    # the weight of a property goes before that of every property
    both = weighted(Dict((D, :near_critical) => 0.4, :near_critical => 0.5))
    @test both[2].scale ≈ 2 * near.scale
    # other weights of the same data are those that `fit_data` would have given
    for w in (Dict(D => 3.0, :near_critical => 0.5), Dict(D => 2.0), :mean, :sum)
        remade = ThermophysicalDB.with_multipliers(split_, w)
        direct = fit_data(rows, model; group_weights = w)
        @test [g.scale for g in remade.groups] ≈ [g.scale for g in direct.groups]
        @test remade.mean == direct.mean
    end
    @test ThermophysicalDB.region_weight(split_, near) ≈ 0.2
    @test_throws "near_critical" weighted(Dict((D, :vapor) => 0.2))
    @test_throws "key" weighted(Dict(1 => 0.2))
    @test all(g -> g.scale == 1.0, fit_data(rows, model; group_weights = :sum).groups)

    # the critical point of the user, and limits that leave every point on one side
    @test length(fit_data(rows, model; critical = (; T = 600.0, p = 5.0e6)).groups) == 1
    @test_throws "`T`" fit_data(rows, model; critical = (; T = 600.0))
    @test_throws "RegionOptions" fit_data(rows, model; regions = 1)
    all_near = fit_data(
        rows,
        model;
        regions = RegionOptions(; critical_above = 2.0, rule = :both),
        group_weights = Dict(:near_critical => 0.5),
    )
    @test only(all_near.groups).region === :near_critical
    @test only(all_near.groups).scale == 0.5
    @test_logs (:warn, r"no group") match_mode = :any fit_data(
        rows,
        model;
        regions = nothing,
        group_weights = Dict(:near_critical => 0.5),
    )

    # a saturation point has the saturation pressure of the model
    ctx = ThermophysicalDB.region_context(model)
    @test near_critical(RegionOptions(), 299.5, NaN, ctx)
    @test !near_critical(RegionOptions(), 290.0, NaN, ctx)
end

@testitem "The weight of the critical region in a fit of an equation of state" tags =
    [:clapeyron] setup = [RegionData] begin
    using Clapeyron
    using .RegionData: density_table, D
    model = ClapeyronModel(PR(["propane"]); molar_mass = :clapeyron)
    Tc, pc, _ = crit_pure(model.model)
    states = [
        (T, p) for T in (0.7Tc, 0.8Tc, 1.01Tc, 1.02Tc, 1.03Tc, 1.3Tc) for
        p in (1.02pc, 1.05pc, 1.08pc, 3pc, 5pc, 8pc)
    ]
    n = length(states)
    calc = [evaluate(model, D, p, T) for (T, p) in states]
    inside = [1.0 <= T / Tc <= 1.05 && p <= 1.1pc for (T, p) in states]
    value = calc .* ifelse.(inside, 1.2, 1.01)
    rows = density_table(first.(states), last.(states), value)
    # the loss is the same with the region apart, and its weight acts on it alone
    loss(; kwargs...) = begin
        data = fit_data(rows, model; split = nothing, kwargs...)
        ThermophysicalDB.fit_loss(data, model)
    end
    @test loss(; group_weights = Dict(:near_critical => 1.0)) ≈ loss(; regions = nothing) rtol =
        1e-12
    @test loss(; weights = :equal, group_weights = Dict((D, :near_critical) => 0.0)) <
          0.02 * loss(; regions = nothing)

    data = fit_data(rows, model; split = nothing)
    problem = FitProblem(data, model, (Tc = (Tc, 0.9Tc, 1.1Tc),))
    report = group_report(problem, model)
    @test [r.region for r in report] == [:all, :near_critical]
    @test report[2].n == count(inside)
    @test report[2].rms > 10 * report[1].rms
    # the region shows after a long phase in the lines of a plan
    long = ThermophysicalDB.with_fields(
        data.groups[2];
        phase = "Fluid (supercritical or subcritical phases)",
    )
    text = sprint(
        ThermophysicalDB.show_data,
        ThermophysicalDB.with_fields(data; groups = [long]),
        String[],
    )
    @test occursin("Fluid (supercritic, near critical", text)
    # the statistics make their regions from all the points of the property
    stats = ThermophysicalDB.fit_statistics(data, model)
    @test count(r -> r.region === :all, stats.rows) == 1
    @test only(r.n for r in stats.rows if r.region === :all) == n

    # the plan says the default weight, and takes another before the fit
    plan = @test_logs (:info, r"default weight 0\.2.*edit_plan") match_mode = :any fit_plan(
        rows,
        model;
        split = nothing,
    )
    @test occursin("weight 0.2", sprint(show, MIME("text/plain"), plan))
    edited = edit_plan(plan; group_weights = Dict(:near_critical => 1.0))
    @test sum(g -> g.scale, edited.data.groups) ≈ 1.0
    @test occursin("weight 1", sprint(show, MIME("text/plain"), edited))
    @test plan.data.groups[2].scale ≈ 0.2 * edited.data.groups[2].scale
    @test_logs fit_plan(
        rows,
        model;
        split = nothing,
        group_weights = Dict(:near_critical => 0.5),
    )

    # the critical point measured in the data is used before that of the model
    more = density_table(first.(states), last.(states), value; critical = (2Tc, pc))
    moved = fit_data(more, model; split = nothing)
    @test all(g -> g.region === :all, moved.groups)
end
