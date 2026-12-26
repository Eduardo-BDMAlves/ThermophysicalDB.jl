@testitem "HelmholtzTerms of a published structure" begin
    using ThermophysicalDB
    for (name, counts) in (
        :propane_lemmon2009 => (5, 6, 7, 0),
        :span_wagner_nonpolar => (6, 6, 0, 0),
        :span_wagner_polar => (5, 7, 0, 0),
    )
        terms = HelmholtzTerms(name)
        @test terms.counts == counts
        @test all(iszero, terms.n)
    end
    @test_throws ArgumentError HelmholtzTerms(:unknown)
    # without Clapeyron the template says what it needs, or it is the wrong call
    @test_throws Exception helmholtz_template("a fluid")
end

@testitem "save_multifluid and load_multifluid keep the whole description" begin
    using ThermophysicalDB
    file = joinpath(
        pkgdir(ThermophysicalDB),
        "docs",
        "src",
        "assets",
        "propane-lemmon2009.json",
    )
    departure = MultifluidDeparture(:gerg2008_generalized; F = 0.7)
    spec = MultifluidSpec(
        ["propane", "methane", "carbon dioxide"];
        base = :EOS_CG,
        pures = [MultifluidPure("propane", file; source = "Lemmon et al. (2009)")],
        pairs = [
            MultifluidPair(
                "propane",
                "methane";
                beta_T = 0.1 + 0.2,
                gamma_T = 1 / 3,
                departure,
                note = "a \"note\", β",
            ),
            MultifluidPair(
                "propane",
                "carbon dioxide";
                gamma_v = 1.01,
                origin = :estimated,
            ),
        ],
    )
    mktempdir() do dir
        path = joinpath(dir, "model.json")
        @test save_multifluid(path, spec) == path
        @test readdir(dir) == ["model.json"]
        back = load_multifluid(path)
        @test back.base === spec.base && back.components == spec.components
        for (a, b) in zip(back.pairs, spec.pairs), name in fieldnames(MultifluidPair)
            @test getfield(a, name) == getfield(b, name)
        end
        @test only(back.pures).name == "propane"
        @test only(back.pures).source == "Lemmon et al. (2009)"
        JSON = ThermophysicalDB.JSON
        @test JSON.parse(only(back.pures).json) == JSON.parse(only(spec.pures).json)
        # a second time, the same file
        again = joinpath(dir, "again.json")
        save_multifluid(again, back)
        @test JSON.parse(read(again, String)) == JSON.parse(read(path, String))

        write(path, "{\"a\": 1}")
        @test_throws ArgumentError load_multifluid(path)
        write(path, "{\"format\": \"thermophysicaldb-multifluid\", \"version\": 99}")
        @test_throws ArgumentError load_multifluid(path)
    end
end

@testitem "A fluid without an equation: template, fit and a component of EOS-CG" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    file = joinpath(
        pkgdir(ThermophysicalDB),
        "docs",
        "src",
        "assets",
        "propane-lemmon2009.json",
    )
    reference = SingleFluid(read(file, String))
    critical = (T = 369.89, p = 4.2512e6, rho = 5000.0)
    constants = (; critical, molar_mass = 44.0956, acentric = 0.1521)
    template = helmholtz_template("new fluid"; constants..., ideal = ReidIdeal(["propane"]))
    @test template isa SingleFluid
    @test crit_pure(template) == (critical.T, critical.p, 1 / critical.rho)
    @test all(iszero, HelmholtzTerms(template).n)
    # no residual terms: an ideal gas, with the heat capacity of the ideal model
    @test Clapeyron.pressure(template, 1.0, 300.0) ≈ 8.31446261815324 * 300 rtol = 1e-12
    cv0(m) = Clapeyron.VT_isochoric_heat_capacity(m, 1.0, 300.0)
    @test cv0(template) ≈ cv0(ReidIdeal(["propane"])) rtol = 1e-4
    @test cv0(helmholtz_template("new fluid"; constants...)) ≈ 3 * 8.31446261815324
    # the first ancillary equations, by corresponding states (they only start the solvers)
    line(m) = m.ancillaries.fluid
    for T in (200.0, 300.0, 360.0)
        ps, vl, vv = saturation_pressure(reference, T)
        @test saturation_pressure(line(template).saturation, T)[1] ≈ ps rtol = 0.05
        @test volume(line(template).liquid, ps, T) ≈ vl rtol = 0.05
        @test volume(line(template).gas, ps, T) ≈ vv rtol = 0.12
    end
    @test_throws ArgumentError helmholtz_template(
        "a";
        critical = (T = 300.0,),
        molar_mass = 40,
        acentric = 0.1,
    )
    @test_throws ArgumentError helmholtz_template(
        "a";
        constants...,
        ideal = PR(["propane"]),
    )
    @test_throws ArgumentError helmholtz_template("a"; constants..., structure = :unknown)

    # data made with the reference equation: the fit finds it, with the ideal gas of the template
    function group(name, phase, unit, args, conditions, values, u)
        n = length(values)
        return ThermophysicalDB.FitGroup(
            name,
            phase,
            unit,
            1.0,
            args,
            conditions,
            values,
            fill(Int32(1), n),
            (1:n, (n+1):n, (n+1):n),
            1.0,
            Float64[],
            fill(u, n),
        )
    end
    function densities(phase, ph, states)
        p, T = first.(states), last.(states)
        rho = [44.0956e-3 * molar_density(reference, p, T; phase = ph) for (p, T) in states]
        return group(
            "Mass density",
            phase,
            "kg/m3",
            (:pressure, :temperature),
            (p, T),
            rho,
            2e-4,
        )
    end
    psat(T) = saturation_pressure(reference, T)[1]
    Ts = collect(range(180.0, 365.0; length = 30))
    groups = [
        densities(
            "Liquid",
            :liquid,
            [
                (psat(T) + dp, T) for T = 150.0:15.0:360.0 for
                dp in (1e5, 3e6, 1e7, 3e7, 6e7)
            ],
        ),
        densities(
            "Gas",
            :vapour,
            [(f * psat(T), T) for T = 220.0:20.0:360.0 for f in (0.2, 0.5, 0.9)],
        ),
        densities(
            "Fluid",
            :unknown,
            [(p, T) for T = 375.0:15.0:600.0 for p in (1e6, 3e6, 5e6, 8e6, 2e7, 6e7)],
        ),
        group(
            "Vapor or sublimation pressure",
            "Liquid + Vapor (saturated)",
            "Pa",
            (:temperature,),
            (Ts,),
            psat.(Ts),
            1e-3,
        ),
    ]
    data = ThermophysicalDB.FitData(
        groups,
        ["ref"],
        UInt8[],
        :stratified,
        true,
        0,
        ThermophysicalDB.OutlierResult[],
    )
    fit = fit_helmholtz(
        data,
        HelmholtzTerms(template),
        template;
        subset = :all,
        critical,
        critical_point = true,
        robust = :none,
    )
    for T in (200.0, 280.0, 350.0)
        ps, vl, vv = saturation_pressure(fit.fluid, T)
        pr, vlr, vvr = saturation_pressure(reference, T)
        @test ps ≈ pr rtol = 5e-3
        @test vl ≈ vlr rtol = 1e-3
        @test vv ≈ vvr rtol = 5e-3
        # the ancillary equations are those of the fitted equation
        @test saturation_pressure(line(fit.fluid).saturation, T)[1] ≈ ps rtol = 2e-3
        @test volume(line(fit.fluid).liquid, ps, T) ≈ vl rtol = 5e-3
        @test volume(line(fit.fluid).gas, ps, T) ≈ vv rtol = 5e-3
    end
    # the measure that says whether the balance of the properties made a fit worse
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    scaled(f, k) = ThermophysicalDB.with_fields(
        f;
        groups = [merge(g, (; rms = k * max(g.rms, 1.0))) for g in f.groups],
    )
    @test X.group_misfit(scaled(fit, 1.0)) ≈ X.group_misfit(fit) atol = 1e-12
    @test X.group_misfit(scaled(fit, 3.0)) ≈ X.group_misfit(fit) + log(3)
    @test X.group_misfit(scaled(fit, NaN)) == Inf
    # the exponents of the ideal part have a sign: positive ones gave an equation of NaN
    @test_throws ArgumentError fit_helmholtz(
        data,
        HelmholtzTerms(template),
        template;
        subset = :all,
        ideal = :fit,
        ideal_exponents = [2.0],
    )

    # a component of EOS-CG, with a name that has commas, saved and read
    name = "1,2,3-new fluid"
    spec = MultifluidSpec(
        [name, "carbon dioxide", "nitrogen"];
        base = :EOS_CG,
        pures = [MultifluidPure(name, fit)],
        pairs = [
            MultifluidPair(
                name,
                "carbon dioxide";
                gamma_T = 0.95,
                departure = MultifluidDeparture(:gerg2008_generalized; F = 0.1),
            ),
        ],
    )
    spec = with_estimated_pairs(spec)
    @test [p.origin for p in multifluid_pairs(spec)] == [:fitted, :estimated, :published]
    volume_of(s, z) =
        Clapeyron.volume(ClapeyronModel(s; molar_mass = :clapeyron).model, 5.0e6, 350.0, z)
    z = [0.3, 0.6, 0.1]
    # the same model with a name without commas, and from its file
    plain(n) = n == name ? "new fluid" : n
    renamed = MultifluidSpec(
        plain.(spec.components);
        base = :EOS_CG,
        pures = [MultifluidPure("new fluid", fit)],
        pairs = [
            MultifluidPair(
                plain(p.a),
                plain(p.b);
                p.beta_T,
                p.gamma_T,
                p.beta_v,
                p.gamma_v,
                p.departure,
                p.origin,
            ) for p in spec.pairs
        ],
    )
    @test volume_of(spec, z) == volume_of(renamed, z)
    back = mktempdir(dir -> load_multifluid(save_multifluid(joinpath(dir, "m.json"), spec)))
    @test volume_of(back, z) == volume_of(spec, z)
    # the new fluid alone in the mixture is the fitted equation
    @test volume_of(spec, [1.0, 0.0, 0.0]) ≈ Clapeyron.volume(fit.fluid, 5.0e6, 350.0) rtol =
        1e-8
    # an absent component: the edges of the composition have a value in the default (stable) phase
    m = ClapeyronModel(spec; molar_mass = :clapeyron)
    alone = 44.0956e-3 / Clapeyron.volume(fit.fluid, 1.0e6, 400.0)
    @test evaluate(m, "Mass density", 1.0e6, 400.0, 1.0, 0.0, 0.0) ≈ alone rtol = 1e-8
    @test isfinite(evaluate(m, "Mass density", 1.0e6, 400.0, 0.5, 0.5, 0.0))
end
