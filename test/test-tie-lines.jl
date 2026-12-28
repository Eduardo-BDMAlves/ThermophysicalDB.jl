@testmodule TieLineData begin
    using ThermophysicalDB: ThermophysicalDB as TDB
    using ThermophysicalDB: add_database!, add_reference!, add_experiment!, add_measurement!

    const KEYS = [
        "XLYOFNOQVPJJNP-UHFFFAOYSA-N",   # water
        "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",   # ethanol
        "VLKZOEOYAKHREP-UHFFFAOYSA-N",   # hexane
    ]

    # What the archive says about its points and that a user cannot give: the phase of a composition
    # and the component of a mole fraction.
    function extra!(ds, scope, row, key, text)
        x = ds.extras
        push!(x.scope, TDB.scope_code(scope))
        push!(x.row, Int32(row))
        push!(x.key, TDB.narrow(UInt8, TDB.intern!(ds.extra_keys, key), "extra field"))
        push!(x.number, NaN)
        push!(x.text, TDB.intern!(ds.extra_texts, text))
        return nothing
    end

    # A database with one experiment for each pair of `phases`. Its points are `(; phase, component, value,
    # T, p, x)`: a mole fraction of the component number `component`, or another `property` in kPa or K.
    function database(experiments)
        db = TDB.Database(TDB.Member[])
        add_database!(db, "lit"; kind = :literature, dir = mktempdir())
        r = add_reference!(
            db;
            database = "lit",
            doi = "10.1/tie",
            authors = ["A, A."],
            year = 2001,
            title = "tie lines",
        )
        marks = Tuple{Symbol,Int,String,String}[]
        row = 0
        for (number, e) in enumerate(experiments)
            keys_ = get(e, :keys, KEYS)
            scale = get(e, :scale, nothing)
            ref = add_experiment!(r; components = keys_, composition_scale = scale)
            push!(marks, (:experiment, number, "phases", join(e.phases, "; ")))
            for (j, phase) in enumerate(e.of)
                isempty(phase) || push!(
                    marks,
                    (:experiment, number, "variable_phase:composition:$j", phase),
                )
            end
            for q in e.points
                property = get(q, :property, "Mole fraction")
                add_measurement!(
                    ref;
                    property,
                    unit = get(q, :unit, ""),
                    value = q.value,
                    temperature = q.T,
                    pressure = q.p,
                    composition = q.x,
                    phase = q.phase,
                )
                row += 1
                property in ("Mole fraction", "Mass fraction") && push!(
                    marks,
                    (:measurement, row, "property_component", keys_[q.component]),
                )
            end
        end
        ds = TDB.member_dataset(only(db.members))
        foreach(m -> extra!(ds, m...), marks)
        return db
    end

    const LIQUIDS = ("Liquid mixture 1", "Liquid mixture 2")

    # The three points of a tie line of a ternary that fixes the first mole fraction of the first phase.
    function three_points(T, p, a, b; phases = LIQUIDS)
        x = (a[1], NaN, NaN)
        return [
            (; phase = phases[1], component = 2, value = a[2], T, p, x),
            (; phase = phases[2], component = 1, value = b[1], T, p, x),
            (; phase = phases[2], component = 2, value = b[2], T, p, x),
        ]
    end
    liquids(points) = (; phases = LIQUIDS, of = (LIQUIDS[1], "", ""), points)
end

@testitem "tie_lines puts the points of one measurement together" setup = [TieLineData] begin
    using Tables
    using .TieLineData: database, liquids, three_points, KEYS, LIQUIDS
    a, b = (0.9, 0.08, 0.02), (0.05, 0.15, 0.8)
    complete = [
        three_points(300.0, 100.0, a, b)
        three_points(310.0, 100.0, (0.8, 0.15, 0.05), (0.1, 0.2, 0.7))
    ]
    db = database([liquids(complete)])
    lines = tie_lines(db)
    @test length(lines) == 2
    row = lines[1]
    @test (row.temperature, row.pressure, row.npoints) == (300.0, 100.0, 3)
    @test (row.phase1, row.phase2) == LIQUIDS
    # the fraction that no point has is what is missing to one, without a rounding error
    @test (row.x1, row.x2, row.x3) == a && (row.y1, row.y2, row.y3) == b
    @test [row.compound1, row.compound2, row.compound3] == KEYS
    @test row.doi == "10.1/tie"

    # a table, that keeps its points when it is filtered
    @test Tables.istable(lines) && Tables.columns(lines).x1 == [0.9, 0.8]
    @test lines.temperature == lines[:temperature] == [300.0, 310.0]
    warm = filter(r -> r.temperature > 305, lines)
    @test length(warm) == 1 && warm[1].x1 == 0.8
    @test length(points(warm)) == 3 && length(points(lines)) == 6
    @test length(points(lines; temperature = (299, 301))) == 3
    @test tie_lines(points(warm)).x1 == [0.8]
    @test lines[lines.temperature .< 305].x1 == [0.9]
    @test length(tie_lines(db; temperature = (305, 315))) == 1
    @test isempty(tie_lines(db; temperature = (400, 500)))
    @test_throws "no column" lines.other
    @test_throws BoundsError lines[3]
    text = sprint(show, MIME("text/plain"), lines)
    @test occursin("2 tie lines of 1 system", text) && occursin("Liquid mixture 2", text)
end

@testitem "tie_lines counts the measurements that it leaves out" setup = [TieLineData] begin
    using .TieLineData: database, liquids, three_points, LIQUIDS
    a, b = (0.9, 0.08, 0.02), (0.05, 0.15, 0.8)
    good = three_points(300.0, 100.0, a, b)
    left(db) = getfield(tie_lines(db), :left_out)
    # one mole fraction of a phase is not enough
    @test left(database([liquids(good[1:2])])).incomplete == 1
    # two values for one mole fraction
    again = merge(good[3], (; value = 0.16))
    @test left(database([liquids([good; again])])).repeated == 1
    # three phases
    gas = (; phases = (LIQUIDS..., "Gas"), of = (LIQUIDS[1], "", ""), points = good)
    @test left(database([gas])).three_phases == 1
    # mole fractions that add up to more than one
    @test left(database([liquids([good[1:2]; merge(good[3], (; value = 0.99))])])).incomplete ==
          1
    # a solid is not one of two fluids
    solid = (; phases = ("Liquid", "Crystal"), of = ("Liquid", "", ""), points = good)
    none = tie_lines(database([solid]))
    @test isempty(none) && all(iszero, getfield(none, :left_out))
end

@testitem "tie_lines takes the temperature from another experiment of the article" setup =
    [TieLineData] begin
    using .TieLineData: database, KEYS
    x, p, T = (0.3, NaN), 100.0, NaN
    composition = (;
        phases = ("Liquid", "Gas"),
        of = ("Liquid", ""),
        keys = KEYS[1:2],
        points = [(; phase = "Gas", component = 1, value = 0.2, T, p, x)],
    )
    boiling =
        (; property = "Boiling temperature at pressure P", unit = "K", phase = "Liquid")
    state = merge(composition, (; points = [(; boiling..., value = 351.0, T, p, x)]))
    lines = tie_lines(database([composition, state]))
    @test length(lines) == 1
    row = lines[1]
    @test (row.temperature, row.pressure, row.npoints) == (351.0, 100.0, 2)
    @test (row.phase1, row.phase2) == ("Liquid", "Gas")
    @test (row.x1, row.x2, row.y1, row.y2) == (0.3, 0.7, 0.2, 0.8)
    @test isnan(row.x3) && isnan(row.y3)
    @test isnan(only(tie_lines(database([composition])).temperature))
end

@testitem "The tie lines of a ternary in a fit" tags = [:clapeyron] setup = [TieLineData] begin
    using ThermophysicalDB, Clapeyron, ForwardDiff
    using .TieLineData: database, liquids, three_points, KEYS
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    TIE = X.TIE_LINE_PROPERTY
    names = ["water", "ethanol", "hexane"]
    raw(k13) = (m = PR(names); set_k!(m, [0.0 -0.1 k13; -0.1 0.0 0.05; k13 0.05 0.0]); m)
    truth = raw(0.4)
    T, p = 300.0, 1.0e5
    water, hexane = [0.9, 0.0999, 1.0e-4], [0.01, 0.05, 0.94]
    solve(m, own = water, other = hexane) = X.tie_line_state(m, T, p, own, other)
    a, b = solve(truth)
    @test sum(a) ≈ 1 && sum(b) ≈ 1
    φ(m, w) = X.fugacity_coefficients(m, T, p, w, false)
    @test a .* φ(truth, a) ≈ b .* φ(truth, b) rtol = 1.0e-7
    # the feed is on the tie line: the two phases and the feed are on one straight line
    feed = (water .+ hexane) ./ 2
    β = (feed .- a) ./ (b .- a)
    @test maximum(β) - minimum(β) < 1.0e-6
    # each phase is the one that it was compared with, in either order
    @test solve(truth, hexane, water)[1] ≈ b rtol = 1.0e-6
    # a component that no phase has
    pair = solve(truth, [0.999, 0.0, 0.001], [0.01, 0.0, 0.99])
    @test pair !== nothing && pair[1][2] == 0 && all(isfinite, pair[1])

    measured = [
        solve(truth, [1 - e - 1.0e-4, e, 1.0e-4], [0.01, e / 2, 0.99 - e / 2]) for
        e in (0.02, 0.05, 0.1, 0.15)
    ]
    db = database([
        liquids(reduce(vcat, [three_points(T, p / 1000, x, y) for (x, y) in measured])),
    ])
    m = ClapeyronModel(truth; molar_mass = :clapeyron)
    data = fit_data(points(db), m; split = nothing, component_keys = KEYS)
    @test all(g -> g.property == TIE, data.groups)
    @test sort(length.(data.groups)) == [4, 8]
    # the three points of a measurement share its weight
    @test all(g -> all(≈(1 / 3), g.weights), data.groups)
    @test fit_loss(data, m) < 1.0e-8
    # a selection of the rows is a selection of points
    some = points(tie_lines(db)[1:2])
    @test length(fit_data(some, m; split = nothing, component_keys = KEYS)) == 6
    # the points of a measurement are in the same subset
    halves = fit_data(points(db), m; split = (0.5, 0.5, 0.0), component_keys = KEYS)
    subset = Dict{Float64,Set{Int}}()
    for g in halves.groups, (k, range) in enumerate(g.ranges), i in range
        c = Dict(zip(g.args, g.conditions))
        key = sum(
            j ->
                c[ThermophysicalDB.own_arg(j)][i] * c[ThermophysicalDB.other_arg(j)][i],
            1:3,
        )
        push!(get!(subset, round(key; sigdigits = 8), Set{Int}()), k)
    end
    @test length(subset) == 4 && all(s -> length(s) == 1, values(subset))

    # the derivatives in the parameters are those of finite differences
    problem = FitProblem(data, m, (k13 = (0.3, 0.0, 0.8), k12 = (-0.05, -0.4, 0.4)))
    at(θ) = reduce(vcat, solve(X.mixture_model(problem.build, θ).model))
    θ, h = [0.38, -0.08], 1.0e-5
    J = ForwardDiff.jacobian(at, θ)
    for j = 1:2
        δ = [i == j ? h : 0.0 for i = 1:2]
        @test J[:, j] ≈ (at(θ .+ δ) .- at(θ .- δ)) ./ (2h) rtol = 1.0e-4
    end
    result = fit_parameters(problem; log = :quiet)
    @test result.parameters.k13 ≈ 0.4 atol = 1.0e-4
    @test result.parameters.k12 ≈ -0.1 atol = 1.0e-4
end

@testitem "Tie lines and binaries in mass fractions" tags = [:clapeyron] setup =
    [TieLineData] begin
    using ThermophysicalDB, Clapeyron
    using .TieLineData: database, liquids, three_points, KEYS, LIQUIDS
    M = [18.015, 46.069, 86.178]
    mass(x) = Tuple(x .* M[1:length(x)] ./ sum(x .* M[1:length(x)]))
    a, b = (0.9, 0.08, 0.02), (0.05, 0.15, 0.8)
    in_mass(e) = merge(
        e,
        (;
            scale = :mass_fraction,
            points = [merge(q, (; property = "Mass fraction")) for q in e.points],
        ),
    )
    moles = liquids(three_points(300.0, 100.0, a, b))
    masses = in_mass(liquids(three_points(310.0, 100.0, mass(a), mass(b))))
    db = database([moles, masses])
    names = ["water", "ethanol", "hexane"]
    m = ClapeyronModel(PR(names); molar_mass = :clapeyron)
    data = fit_data(points(db), m; split = nothing, component_keys = KEYS)
    # the two scales are in the same groups, with the same values
    @test sort(length.(data.groups)) == [2, 4]
    for g in data.groups
        c = Dict(zip(g.args, g.conditions))
        cold, warm =
            findall(==(300.0), c[:temperature]), findall(==(310.0), c[:temperature])
        @test sort(g.y[cold]) ≈ sort(g.y[warm]) rtol = 1.0e-3
        for j = 1:3, of in (ThermophysicalDB.own_arg, ThermophysicalDB.other_arg)
            @test c[of(j)][first(cold)] ≈ c[of(j)][first(warm)] rtol = 1.0e-3
        end
    end
    # the fraction of a binary at a temperature and a pressure
    x, y = (0.98, 0.02), (0.1, 0.9)
    binary(f) = (;
        phases = LIQUIDS,
        of = ("", ""),
        keys = KEYS[1:2],
        points = [
            (;
                phase = LIQUIDS[k],
                component = 1,
                value = w[1],
                T = 300.0,
                p = 100.0,
                x = (NaN, NaN),
            ) for (k, w) in enumerate((f(x), f(y)))
        ],
    )
    pair = ClapeyronModel(PR(names[1:2]); molar_mass = :clapeyron)
    of(e) =
        fit_data(points(database([e])), pair; split = nothing, component_keys = KEYS[1:2])
    @test sort(reduce(vcat, [g.y for g in of(in_mass(binary(mass))).groups])) ≈ sort(reduce(vcat, [g.y for g in of(binary(identity)).groups])) rtol =
        1.0e-3
    # the table has the mole fractions too, or says that a molar mass is missing
    lines = tie_lines(database([masses]))
    left = getfield(lines, :left_out)
    @test length(lines) == 1 ? lines[1].x1 ≈ a[1] : left.no_molar_mass == 1
    mixed = merge(masses, (; scale = nothing))
    @test getfield(tie_lines(database([mixed])), :left_out).incomplete == 1
end

@testitem "A tie line that the model does not have is estimated from the fugacities" tags =
    [:clapeyron] setup = [TieLineData] begin
    using ThermophysicalDB, Clapeyron
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    TIE = X.TIE_LINE_PROPERTY
    names = ["water", "ethanol", "hexane"]
    raw(k13) = (m = PR(names); set_k!(m, [0.0 -0.1 k13; -0.1 0.0 0.05; k13 0.05 0.0]); m)
    model(k) = ClapeyronModel(raw(k); molar_mass = :clapeyron)
    T, p = 300.0, 1.0e5
    a, b = X.tie_line_state(raw(0.4), T, p, [0.9, 0.0999, 1.0e-4], [0.01, 0.05, 0.94])
    args = ([T], [p], [1.0], [0.0], ([w] for w in a)..., ([w] for w in b)...)
    function near(m)
        out, estimated = [NaN], [false]
        ThermophysicalDB.evaluate_near!(out, m, TIE, args, [a[1]]; estimated)
        return out[1], estimated[1]
    end
    @test near(model(0.4)) == (evaluate(model(0.4), TIE, map(only, args)...), false)
    # without two phases there is no value, and a fit gets the estimate
    one_phase = model(-0.6)
    @test isnan(evaluate(one_phase, TIE, map(only, args)...))
    value, estimated = near(one_phase)
    @test estimated && 0 < value < 1
    # the estimate of the model that has the measured equilibrium is the measured value
    guess = X.estimate_tie_lines!([NaN], [false], model(0.4), args)
    @test only(guess) ≈ a[1] rtol = 1.0e-7
    # a binary and a model of one substance have no such property
    @test ThermophysicalDB.tie_line_property(
        ClapeyronModel(PR(names[1:2]); molar_mass = :clapeyron),
    ) === nothing
end

@testitem "Tie lines of two liquids with a model of activity coefficients alone" tags =
    [:clapeyron] setup = [TieLineData] begin
    using ThermophysicalDB, Clapeyron
    using .TieLineData: database, liquids, three_points, KEYS
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    names = ["water", "ethanol", "hexane"]
    raw = NRTL(
        names;
        userlocations = (
            a = [0.0 0.2 4.0; 0.1 0.0 0.8; 3.0 0.9 0.0],
            b = zeros(3, 3),
            c = [0.0 0.3 0.2; 0.3 0.0 0.3; 0.2 0.3 0.0],
        ),
    )
    T, p = 300.0, 1.0e5
    measured = [
        X.tie_line_state(raw, T, p, [0.97 - e, e, 0.03], [0.03, e, 0.97 - e]) for
        e in (0.02, 0.05)
    ]
    @test all(!isnothing, measured)
    for (x, y) in measured
        γ(w) = Clapeyron.activity_coefficient(raw, p, T, w)
        @test x .* γ(x) ≈ y .* γ(y) rtol = 1.0e-7
        @test maximum(abs, x .- y) > 0.5
    end
    m = ClapeyronModel(raw; molar_mass = :clapeyron)
    db = database([
        liquids(reduce(vcat, [three_points(T, p / 1000, x, y) for (x, y) in measured])),
    ])
    data = fit_data(points(db), m; split = nothing, component_keys = KEYS)
    @test length(data) == 6 && fit_loss(data, m) < 1.0e-8
    # it has no gas to compare with
    @test ThermophysicalDB.tie_line_property(m) == X.TIE_LINE_PROPERTY
    @test ThermophysicalDB.tie_line_property(m, true) === nothing
end

@testitem "The tie line of a liquid and a gas" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    model = PR(["propane", "butane", "pentane"])
    T, p = 300.0, 3.0e5
    liquid, gas = [0.2, 0.4, 0.4], [0.6, 0.3, 0.1]
    x, y = X.tie_line_state(model, T, p, liquid, gas, 2)
    @test sum(x) ≈ 1 && sum(y) ≈ 1
    @test x .* X.fugacity_coefficients(model, T, p, x, false) ≈
          y .* X.fugacity_coefficients(model, T, p, y, true) rtol = 1.0e-7
    # the light component is in the gas, the heavy one in the liquid
    @test y[1] > x[1] && y[3] < x[3]
    # the same tie line with the phases given in the other order
    @test all(X.tie_line_state(model, T, p, gas, liquid, 1) .≈ (y, x))
end

@testitem "The curves of a ternary diagram from its tie lines" begin
    using Random: Xoshiro, shuffle
    using ThermophysicalDB: DrawnTieLine, order_tie_lines, region_boundary, ternary_xy
    using ThermophysicalDB: tie_line_distance, triangle_fractions, groups_within
    at(x) = ternary_xy(x[2], x[3])
    @test collect(triangle_fractions(at((0.2, 0.3, 0.5)))) ≈ [0.2, 0.3, 0.5]

    # a region that starts at an edge and ends at a critical point, in no order and some turned
    b(s) = 0.45 * s
    half(s) = 0.45 * sqrt(1 - s^2)
    phase(s, sign) =
        ((1 - b(s)) / 2 + sign * half(s), b(s), (1 - b(s)) / 2 - sign * half(s))
    steps = sin.(range(0, 0.98 * pi / 2; length = 80))
    dome =
        [DrawnTieLine(at(phase(s, 1)), at(phase(s, -1)), (:liquid, :liquid)) for s in steps]
    rng = Xoshiro(1)
    mixed = [rand(rng, Bool) ? reverse(l) : l for l in shuffle(rng, dome)]
    region = only(order_tie_lines(mixed))
    heights = [triangle_fractions(l.a)[2] for l in region]
    @test length(region) == 80 && (issorted(heights) || issorted(heights; rev = true))
    @test maximum(tie_line_distance.(region[1:(end-1)], region[2:end])) < 0.03
    # one line that goes around the critical point, from the edge to the edge
    line = only(region_boundary(region, []))
    @test length(line) == 160
    @test abs(triangle_fractions(line[1])[2]) < 1e-9 &&
          abs(triangle_fractions(line[end])[2]) < 1e-9

    # a region that ends on both edges is two lines, and other phases are another region
    far = [
        DrawnTieLine(
            at((0.1, 0.9 - t, t)),
            at((0.4, 0.6 - 0.6t, 0.6t)),
            (:liquid, :vapour),
        ) for t in range(0, 0.9; length = 60)
    ]
    regions = order_tie_lines(shuffle(rng, [mixed; far]))
    @test sort(length.(regions)) == [60, 80]
    open_ = regions[findfirst(r -> length(r) == 60, regions)]
    @test length(region_boundary(open_, [])) == 2
    # next to a region of three phases a short tie line is not a critical point
    corner = [[region[end].a, region[end].b, at((0.1, 0.1, 0.8))]]
    turned = [[region[1].a, region[1].b, at((0.1, 0.1, 0.8))]]
    @test length(region_boundary(region, [corner; turned])) == 2
    @test isempty(order_tie_lines(DrawnTieLine[]))

    # close values are several groups, each within the tolerance of its middle
    groups = groups_within(collect(0.0:0.4:4.0), 0.5)
    @test length(groups) == 4 && reduce(vcat, groups) == 1:11
end

@testitem "The measured tie lines of a ternary with models" setup = [TieLineData] begin
    using ThermophysicalDB: FigureSpec, plot_ternary, plotdata, ternary_xy
    using .TieLineData: database, liquids, three_points
    a, b = (0.9, 0.08, 0.02), (0.05, 0.15, 0.8)
    db = database([
        liquids(
            [
                three_points(300.0, 100.0, a, b)
                three_points(300.2, 100.0, (0.8, 0.15, 0.05), (0.1, 0.2, 0.7))
                three_points(320.0, 100.0, (0.7, 0.2, 0.1), (0.2, 0.2, 0.6))
            ],
        ),
    ])
    kinds(panel, kind) = [l for l in panel.layers if l.kind === kind]
    thick(panel) = [l for l in kinds(panel, :lines) if l.width == 2.0]

    lines = tie_lines(db)
    alone = plot_ternary(lines; spec = true)
    @test length(alone.panels) == 2 && all(p -> !p.frame && p.aspect_equal, alone.panels)
    points_ = only(kinds(alone.panels[1], :scatter))
    @test length(points_) == 4 && isempty(thick(alone.panels[1]))
    @test (points_.x[1], points_.y[1]) == ternary_xy(a[2], a[3])
    @test occursin("300.1 K", alone.panels[1].title) &&
          occursin("100 kPa", alone.panels[1].title)

    # a function gives the phases in SI; the second model has a region of three phases
    calls = Tuple{Float64,Float64}[]
    function two(T, p)
        push!(calls, (T, p))
        return [[[0.9 - t, 2t, 0.1 - t], [0.1 - t, 2t, 0.9 - t]] for t = 0:0.01:0.1]
    end
    three(T, p) = [[[0.8, 0.1, 0.1], [0.1, 0.8, 0.1], [0.1, 0.1, 0.8]]]
    f = plot_ternary(
        db;
        model = ["two" => two, "three" => three],
        tie_lines = 3,
        spec = true,
    )
    @test length(f.panels) == 2 && f.panels[1].tag == "(a)"
    @test calls[1][1] ≈ 300.1 && calls[1][2] ≈ 1.0e5
    @test length(kinds(f.panels[1], :polygon)) == 1
    curves = thick(f.panels[1])
    @test [l.label for l in curves] == ["two", "", "three"]
    @test curves[1].color != curves[3].color && length(curves[1]) == 11
    model_lines(f) = count(l -> l.kind === :lines && l.alpha == 0.45, f.panels[1].layers)
    @test model_lines(f) == 3
    @test model_lines(plot_ternary(db; model = two, tie_lines = 0, spec = true)) == 0

    # which temperatures, and what cannot be drawn
    warm = plot_ternary(db; model = two, at = 320, spec = true)
    @test only(warm.panels).title == "T = 320 K, p = 100 kPa"
    @test length(plot_ternary(db; model = two, maxpanels = 1, spec = true).panels) == 1
    @test length(
        plot_ternary(db; model = two, temperature = (319, 321), spec = true).panels,
    ) == 1
    @test_throws "at 400" plot_ternary(lines; at = 400, spec = true)
    @test_throws "no tie lines" plot_ternary(lines[1:0]; spec = true)
    @test_throws "no keyword" plot_ternary(lines; color = :value, spec = true)
    @test_throws "tie lines" plot_ternary(plotdata(points(db)); model = two, spec = true)
end

@testitem "The phase diagram of Clapeyron for a ternary" tags = [:clapeyron] setup =
    [TieLineData] begin
    using Clapeyron
    using ThermophysicalDB: ternary_phases
    using .TieLineData: KEYS
    names = ["water", "ethanol", "hexane"]
    model = UNIFAC(names; puremodel = PR)
    T, p = 335.0, 101325.0
    phases = ternary_phases(ClapeyronModel(model; molar_mass = :clapeyron), T, p, KEYS)
    @test count(e -> length(e.compositions) == 3, phases) == 1
    @test Set(reduce(vcat, [e.states for e in phases])) == Set([:liquid, :vapour])
    # two liquids in equilibrium have the same activities
    x, y = first(e for e in phases if e.states == [:liquid, :liquid]).compositions
    @test x .* activity_coefficient(model, p, T, x) ≈
          y .* activity_coefficient(model, p, T, y) rtol = 1e-4

    # the order is that of the data, and without a gas there are only liquids
    turned =
        ClapeyronModel(UNIFAC, names[[3, 1, 2]]; puremodel = PR, molar_mass = :clapeyron)
    liquids = ternary_phases(turned, T, p, KEYS; gas = false)
    @test all(e -> e.states == [:liquid, :liquid], liquids)
    water, hexane = extrema(first, reduce(vcat, [e.compositions for e in liquids]))
    @test water < 0.05 && hexane > 0.95
    @test all(e -> all(w -> sum(w) ≈ 1, e.compositions), liquids)
    @test_throws "three components" ternary_phases(turned, T, p, [KEYS[1:2]; "other"])
end
