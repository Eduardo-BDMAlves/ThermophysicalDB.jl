@testmodule RegionData begin
    using ThermophysicalDB

    const D = "Mass density"

    # The densities (kg/m3) at `T` (K) and `p` (Pa) as a table of points of two references, and a
    # measured critical point when `critical` gives it.
    function density_table(T, p, value; critical = nothing, phase = "Fluid")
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
                    phase,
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
        joined_regions, near_critical, phase_label, region_weight, with_weights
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
    whole = fit_data(rows, model; critical_region = nothing)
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
        joined = only(first(joined_regions(split_)).groups)
        @test sort(joined.y[ThermophysicalDB.subset_range(joined, s)]) ==
              sort(r.y[ThermophysicalDB.subset_range(r, s)])
    end
    @test near.scale ≈
          0.2 * length(near.ranges[1]) / ThermophysicalDB.npoints(split_, :train)
    @test phase_label(near) == "Fluid, near critical" && phase_label(far) == "Fluid"

    # the region does not depend on the phase, and its radius is an option
    supercritical = "Fluid (supercritical or subcritical phases)"
    described = fit_data(density_table(T, p, 500.0 .+ (1:n); phase = supercritical), model)
    @test [length(g) for g in described.groups] == [length(far), 20]
    small = fit_data(rows, model; critical_region = CriticalRegion(radius = 0.02))
    @test only(small.groups).region === :all
    @test split_.critical_region.point == (; T = 300.0, p = 5.0e6)
    @test occursin("within 0.05 of the critical point (300", string(split_.critical_region))
    @test whole.critical_region === nothing

    # the weight of the region, on top of that of the property
    weighted(w; kwargs...) =
        fit_data(rows, model; critical_region = CriticalRegion(weight = w), kwargs...).groups
    @test weighted(0.4)[2].scale ≈ 2 * near.scale
    @test weighted(0.4)[1].scale ≈ far.scale
    @test weighted(0.5; group_weights = Dict(D => 3.0))[2].scale ≈ 7.5 * near.scale
    # by property, with the default weight for the others
    @test weighted(Dict(D => 0.4))[2].scale ≈ 2 * near.scale
    @test weighted(Dict("Speed of sound" => 0.4))[2].scale ≈ near.scale
    @test region_weight(split_.critical_region, D) == 0.2
    # changes of the same data are what `fit_data` would have given
    for (w, r) in (
        (Dict(D => 3.0), CriticalRegion(weight = 0.5)),
        (Dict(D => 3.0), CriticalRegion(weight = 0.0)),
        (:mean, CriticalRegion(radius = 2.0)),
        (:mean, CriticalRegion(radius = 0.02)),
        (:mean, nothing),
        (:sum, nothing),
        (:sum, CriticalRegion(weight = 0.5)),
    )
        direct = fit_data(rows, model; group_weights = w, critical_region = r)
        for origin in
            (split_, whole, with_weights(split_, model, w, CriticalRegion(weight = 0.0)))
            remade = with_weights(origin, model, w, r)
            @test [g.scale for g in remade.groups] ≈ [g.scale for g in direct.groups]
            @test [g.region for g in remade.groups] == [g.region for g in direct.groups]
            @test [sort(g.y) for g in remade.groups] == [sort(g.y) for g in direct.groups]
            @test [g.ranges for g in remade.groups] == [g.ranges for g in direct.groups]
            @test remade.mean == direct.mean
        end
    end
    @test only(fit_data(rows, model; group_weights = :sum).groups).scale == 1.0
    @test_throws "CriticalRegion(weight" fit_data(
        rows,
        model;
        group_weights = Dict((D, :near_critical) => 0.2),
    )
    @test_throws "CriticalRegion or nothing" fit_data(rows, model; critical_region = 0.1)
    @test_throws "radius" CriticalRegion(radius = 0.0)
    @test_throws "weight" CriticalRegion(weight = -1.0)
    @test_throws "weight" CriticalRegion(weight = Dict(D => NaN))
    @test_throws "`T`" CriticalRegion(point = (; T = 600.0))

    # the critical point of the user, and a region that has every point
    moved = CriticalRegion(point = (; T = 600.0, p = 5.0e6))
    @test length(fit_data(rows, model; critical_region = moved).groups) == 1
    all_near = only(
        fit_data(rows, model; critical_region = CriticalRegion(radius = 2.0, weight = 0.5)).groups,
    )
    @test all_near.region === :near_critical && all_near.scale == 0.5

    # the distance to the critical point, and the saturation pressure of the model without a pressure
    saturation = ThermophysicalDB.region_context(model).saturation
    region = split_.critical_region
    @test near_critical(region, 300 * 1.03, 5.0e6 * 1.03, saturation)
    @test near_critical(region, 300 * 0.97, 5.0e6 * 0.97, saturation)
    @test !near_critical(region, 300 * 1.04, 5.0e6 * 1.04, saturation)
    @test !near_critical(region, 300.0, 1.0e9, saturation)
    @test near_critical(region, 299.5, NaN, saturation)
    @test !near_critical(region, 290.0, NaN, saturation)
    @test !near_critical(region, 301.0, NaN, saturation)
end

@testitem "The weight of the critical region in a fit of an equation of state" tags =
    [:clapeyron] setup = [RegionData] begin
    using Clapeyron
    using .RegionData: density_table, D
    model = ClapeyronModel(PR(["propane"]); molar_mass = :clapeyron)
    Tc, pc, _ = crit_pure(model.model)
    states = [
        (T, p) for T in (0.7Tc, 0.8Tc, 1.01Tc, 1.02Tc, 1.03Tc, 1.3Tc) for
        p in (1.01pc, 1.02pc, 1.03pc, 3pc, 5pc, 8pc)
    ]
    n = length(states)
    calc = [evaluate(model, D, p, T) for (T, p) in states]
    inside = [1.0 <= T / Tc <= 1.05 && p <= 1.1pc for (T, p) in states]
    value = calc .* ifelse.(inside, 1.2, 1.01)
    rows = density_table(first.(states), last.(states), value)
    # the loss is the same with the region apart, and its weight acts on it alone
    loss(; kwargs...) = begin
        data = fit_data(rows, model; split = nothing, kwargs...)
        # (a sum of squares: the Huber loss already limits what the region adds)
        ThermophysicalDB.fit_loss(data, model; loss = SquaredLoss())
    end
    @test loss(; critical_region = CriticalRegion(weight = 1.0)) ≈
          loss(; critical_region = nothing) rtol = 1e-12
    @test loss(; critical_region = CriticalRegion(weight = Dict(D => 0.0))) <
          0.02 * loss(; critical_region = nothing)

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
    # the statistics have all the points of the property, and those of the fit near the critical point
    stats = ThermophysicalDB.fit_statistics(data, model)
    @test count(r -> r.region === :all, stats.rows) == 1
    @test only(r.n for r in stats.rows if r.region === :all) == n
    cell(region) = only(r for r in stats.rows if r.region === region)
    @test cell(:near_critical).n == count(inside)
    @test cell(:away_from_critical).n == n - count(inside)
    @test cell(:near_critical).mean_abs > 10 * cell(:away_from_critical).mean_abs
    plain = ThermophysicalDB.fit_statistics(
        data,
        model;
        options = ReportOptions(by_region = false),
    )
    @test only(plain.rows).region === :all

    # the plan says the default weight, and takes another before the fit
    plan = @test_logs (
        :info,
        r"near the critical point, within 0\.05.*points, weight 0\.2.*edit_plan"s,
    ) match_mode = :any fit_plan(rows, model; split = nothing, group_weights = :mean)
    @test occursin("weight 0.2", sprint(show, MIME("text/plain"), plan))
    edited = edit_plan(plan; critical_region = CriticalRegion(weight = 1.0))
    @test sum(g -> g.scale, edited.data.groups) ≈ 1.0
    @test occursin("weight 1", sprint(show, MIME("text/plain"), edited))
    @test plan.data.groups[2].scale ≈ 0.2 * edited.data.groups[2].scale
    @test_logs (:info, r"points, weight 0\.5") match_mode = :any fit_plan(
        rows,
        model;
        split = nothing,
        critical_region = CriticalRegion(weight = 0.5),
    )
    # another radius, no region, and other weights of the properties with the same region
    @test edit_plan(plan; critical_region = CriticalRegion(radius = 0.03)).data.groups[2] |>
          length < count(inside)
    @test only(edit_plan(plan; critical_region = nothing).data.groups).scale == 1.0
    doubled = edit_plan(plan; group_weights = Dict(D => 2.0)).data
    @test [g.scale for g in doubled.groups] ≈ 2 .* [g.scale for g in plan.data.groups]
    @test only(edit_plan(plan; group_weights = :sum).data.groups).region === :all

    # the critical point measured in the data is used before that of the model
    more = density_table(first.(states), last.(states), value; critical = (2Tc, pc))
    moved = fit_data(more, model; split = nothing)
    @test all(g -> g.region === :all, moved.groups)
    # also when a filter leaves it out of the points
    only_density = points(more; property = D)
    component_keys = ["ATUOYWHBWRKTHZ-UHFFFAOYSA-N"]
    filtered = fit_data(only_density, model; split = nothing, component_keys)
    @test filtered.critical_region.point.T ≈ 2Tc
    # and without a measured one, that of the model
    @test data.critical_region.point.T ≈ Tc
end
