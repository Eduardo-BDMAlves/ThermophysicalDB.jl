@testsnippet CatalogueModels begin
    using ThermophysicalDB, Clapeyron
    const TWO = ["ethanol", "water"]
    wrap(model) = ClapeyronModel(model; molar_mass = :clapeyron)
    names_of(model; kw...) = [e.name for e in parameter_catalogue(wrap(model))]
    fitted_of(model) = [e.name for e in parameter_catalogue(wrap(model)) if e.default]
    # The model that a fit builds from `parameters`.
    function built(model, parameters::NamedTuple)
        data = FitData(ThermophysicalDB.FitGroup[], String[], UInt8[], :none, false, 0)
        recipe = FitProblem(data, wrap(model), parameters).build
        return recipe(
            NamedTuple{recipe.names}(Float64(parameters[n]) for n in recipe.names),
        ).model
    end
end

@testitem "The catalogue of a pure substance: alpha, translation and ideal gas" tags =
    [:clapeyron] setup = [CatalogueModels] begin
    pr = PR(["ethanol"]; idealmodel = ReidIdeal)
    @test fitted_of(pr) == [:acentricfactor]
    @test Set([:Tc, :Pc, :ideal_a, :ideal_b, :ideal_c, :ideal_d, :ideal_e]) ⊆
          Set(names_of(pr))
    # the critical volume decides the shift of Peneloux, so the shift itself is not a parameter
    twu = names_of(PR(["ethanol"]; alpha = TwuAlpha, translation = PenelouxTranslation))
    @test Set([:alpha_M, :alpha_N, :alpha_L, :Vc]) ⊆ Set(twu)
    @test !(:translation_v_shift in twu) && !(:acentricfactor in twu)
    # tcPR keeps an acentric factor that its alpha function does not use
    tc = names_of(tcPR(["ethanol"]))
    @test :translation_v_shift in tc && !(:acentricfactor in tc)
    @test occursin(
        "alpha_M",
        repr(MIME("text/plain"), parameter_catalogue(wrap(tcPR(["ethanol"])))),
    )
    for e in parameter_catalogue(wrap(pr))
        @test e.lower < e.value < e.upper
    end
end

@testitem "The catalogue of a mixture: only the parameters that the mixing rule uses" tags =
    [:clapeyron] setup = [CatalogueModels] begin
    @test names_of(PR(TWO))[1:2] == [:k12, :l12]
    mhv1 = PR(TWO; mixing = MHV1Rule, activity = NRTL)
    @test fitted_of(mhv1) == [:a12, :a21, :b12, :b21]
    @test !(:k12 in names_of(mhv1)) && :l12 in names_of(mhv1)
    @test :k12 in names_of(PR(TWO; mixing = WSRule, activity = Wilson))
    @test fitted_of(NRTL(TWO)) == [:a12, :a21, :b12, :b21]
    @test fitted_of(aspenNRTL(TWO)) == [:t012, :t021, :t112, :t121]
    @test fitted_of(Wilson(TWO)) == [:g12, :g21]
    @test fitted_of(UNIQUAC(TWO)) == [:a12, :a21]
    @test fitted_of(Margules(TWO)) == [:A12, :A21]
    # one parameter for both orders of a pair
    @test fitted_of(FloryHuggins(TWO, [1.0, 1.0])) == [:a12, :b12]
    @test isempty(parameter_catalogue(wrap(UNIFAC(TWO))))
    @test_throws ArgumentError default_parameters(wrap(UNIFAC(TWO)))
    # `k12` does nothing in MHV1, and NRTL has none
    @test_throws ArgumentError default_parameters(wrap(mhv1); pairs = :k)
    @test_throws ArgumentError default_parameters(wrap(NRTL(TWO)); pairs = :k)
    # the CPA has its mixing rule, and the activity model of it, in its cubic part
    for mixing in (HVRule, MHV1Rule)
        cpa = CPA(TWO; mixing, activity = NRTL)
        @test fitted_of(cpa) == [:a12, :a21, :b12, :b21]
        @test !(:k12 in names_of(cpa))
        @test_throws "HVRule" default_parameters(
            wrap(CPA(TWO; mixing = HVRule, activity = NRTL));
            pairs = :k,
        )
    end
    @test fitted_of(CPA(TWO; mixing = HVRule, activity = Margules)) == [:A12, :A21]
    @test fitted_of(CPA(TWO)) == [:k12]
end

@testitem "The parameters of the catalogue reach the equation" tags = [:clapeyron] setup =
    [CatalogueModels] begin
    for model in (
        NRTL(TWO),
        aspenNRTL(TWO),
        Wilson(TWO),
        UNIQUAC(TWO),
        Margules(TWO),
        PR(TWO; mixing = MHV1Rule, activity = NRTL),
        PR(TWO; mixing = HVRule, activity = UNIQUAC),
        CPA(TWO; mixing = HVRule, activity = NRTL),
        PR(["ethanol"]; alpha = TwuAlpha, idealmodel = ReidIdeal),
    )
        value(m) =
            length(m) == 1 ? isobaric_heat_capacity(m, 1.0e5, 400.0) :
            m isa Clapeyron.ActivityModel ?
            Clapeyron.excess_gibbs_free_energy(m, 1.0e5, 330.0, [0.4, 0.6]) :
            Clapeyron.eos(m, 1.0e-4, 330.0, [0.4, 0.6])
        for e in parameter_catalogue(wrap(model))
            # in the range of the model, at a value that is not its own
            x = e.value + 0.1 * (e.upper - e.value)
            before = value(built(model, NamedTuple{(e.name,)}((e.value,))))
            after = value(built(model, NamedTuple{(e.name,)}((x,))))
            @test isfinite(after) && !isapprox(before, after; rtol = 1.0e-9)
        end
    end
    # van Laar needs both of its parameters, with the same sign
    laar = built(VanLaar(TWO), (; A12 = 1.0, A21 = 2.0))
    @test Clapeyron.excess_gibbs_free_energy(laar, 1.0e5, 330.0, [0.4, 0.6]) > 0
    @test all(e -> e.lower > 0, parameter_catalogue(wrap(VanLaar(TWO))))
    @test all(
        e -> e.upper < 0,
        parameter_catalogue(wrap(built(VanLaar(TWO), (; A12 = -1.0, A21 = -2.0)))),
    )
    # the two orders of a pair are two parameters
    nrtl = built(NRTL(TWO), (; a12 = 0.5, a21 = 1.5, b12 = 10.0, b21 = 20.0))
    @test nrtl.params.a.values[1, 2] == 0.5 && nrtl.params.a.values[2, 1] == 1.5
    inside = built(PR(TWO; mixing = MHV1Rule, activity = NRTL), (; a12 = 0.5, a21 = 1.5))
    @test inside.mixing.activity.params.a.values[1, 2] == 0.5
    # the coefficients of Reid give the heat capacity of the ideal gas
    reid = built(
        PR(["ethanol"]; idealmodel = ReidIdeal),
        (; ideal_a = 60.0, ideal_b = 0.0, ideal_c = 0.0, ideal_d = 0.0, ideal_e = 0.0),
    )
    @test isobaric_heat_capacity(reid, 1.0, 400.0) ≈ 60.0 rtol = 1.0e-4
end

@testitem "The parameters of the submodels of the CPA and of the components of a mixture" tags =
    [:clapeyron] setup = [CatalogueModels] begin
    using ForwardDiff
    shifted = CPA(
        ["ethanol"];
        idealmodel = ReidIdeal,
        translation = ConstantTranslation,
        translation_userlocations = (; v_shift = [0.0]),
    )
    # the shift of `ConstantTranslation` is fitted by default, also from zero, with bounds of both signs
    @test :translation_v_shift in fitted_of(shifted)
    spec = default_parameters(ClapeyronModel(shifted)).parameters.translation_v_shift
    @test spec[1] == 0.0 && isfinite(spec[2]) && spec[2] < 0.0 < spec[3] < Inf
    # `c1` is one parameter, although the alpha function has it too, and nothing in another alpha
    @test !(:alpha_c1 in names_of(shifted))
    twu = CPA(["ethanol"]; alpha = TwuAlpha)
    @test Set([:alpha_M, :alpha_N, :alpha_L]) ⊆ Set(fitted_of(twu)) &&
          !(:c1 in names_of(twu))
    @test :Pc in names_of(CPA(["ethanol"]; translation = PenelouxTranslation))
    # the `a` and `b` of the CPA are not those of the ideal gas of Reid
    same = built(shifted, (; a = 0.9, b = 4.9e-5))
    @test same.idealmodel.params.a[1] == shifted.idealmodel.params.a[1]
    @test same.idealmodel.params.coeffs[1] == shifted.idealmodel.params.coeffs[1]
    # the shift moves the volume and nothing else
    v = volume(built(shifted, (; translation_v_shift = 2.0e-6)), 1.0e5, 300.0)
    @test v ≈ volume(shifted, 1.0e5, 300.0) - 2.0e-6 rtol = 1.0e-8

    # a mixture: the model is the one that Clapeyron builds from the same values, with its `k`
    K = [0.0 0.07; 0.07 0.0]
    fresh(Tc, Pc) = PR(TWO; userlocations = (; Mw = [46.0, 18.0], Tc, Pc, k = K))
    start = fresh([513.0, 647.0], [6.1e6, 2.2e7])
    @test Set([:k12, :Tc_1, :Pc_2, :acentricfactor_1]) ⊆ Set(names_of(start))
    @test fitted_of(start) == [:k12]
    moved = built(start, (; Tc_1 = 520.0, Pc_2 = 2.1e7))
    reference = fresh([520.0, 647.0], [6.1e6, 2.1e7])
    @test moved.params.a.values ≈ reference.params.a.values rtol = 1.0e-13
    @test moved.params.b.values ≈ reference.params.b.values rtol = 1.0e-13
    # the same in a pure substance
    one = built(PR(["ethanol"]), (; Tc = 520.0, Pc = 5.0e6))
    @test one.params.a[1] ≈
          PR(["ethanol"]; userlocations = (; Mw = [46.0], Tc = [520.0], Pc = [5.0e6])).params.a[1] rtol =
        1.0e-13

    # the association of a component and between two
    saft = PCSAFT(TWO)
    @test Set([:segment_1, :sigma_2, :epsilon_assoc_1, :epsilon_assoc12, :bondvol12]) ⊆
          Set(names_of(saft))
    m = built(saft, (; epsilon_assoc12 = 2000.0, epsilon_assoc_1 = 2700.0, sigma_2 = 3.1))
    @test Clapeyron.raw_values(m.params.epsilon_assoc)[1:3] == [2700.0, 2000.0, 2000.0]
    @test m.params.sigma[2, 2] ≈ 3.1e-10
    @test_throws ArgumentError built(saft, (; segment_3 = 1.0))
    # the derivative in a parameter of a component integrates to the change of the value
    data = FitData(ThermophysicalDB.FitGroup[], String[], UInt8[], :none, false, 0)
    for (model, name, a, b) in ((saft, :segment_1, 2.3, 2.4), (start, :Tc_1, 510.0, 512.0))
        r = FitProblem(data, wrap(model), NamedTuple{(name,)}((a,))).build
        f(x) = pressure(r(NamedTuple{(name,)}((x,))).model, 6.0e-5, 330.0, [0.4, 0.6])
        nodes = (
            0.0,
            0.5384693101056831,
            -0.5384693101056831,
            0.906179845938664,
            -0.906179845938664,
        )
        weights = (
            0.5688888888888889,
            0.4786286704993665,
            0.4786286704993665,
            0.2369268850561891,
            0.2369268850561891,
        )
        integral =
            sum(
                w * ForwardDiff.derivative(f, (a + b) / 2 + (b - a) / 2 * x) for
                (x, w) in zip(nodes, weights)
            ) * (b - a) / 2
        @test integral ≈ f(b) - f(a) rtol = 1.0e-7
    end
end

@testitem "The density of an activity model without molar masses" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    names = ["ethanol", "water"]
    aspen = ClapeyronModel(aspenNRTL(names; puremodel = PR); molar_mass = :clapeyron)
    # without interaction both are the mixture of the pure fluids
    nrtl = NRTL(names; puremodel = PR)
    foreach(x -> x.values .= 0, (nrtl.params.a, nrtl.params.b))
    foreach(
        x -> x.values .= 0,
        (getfield(aspen.model.params, k) for k in (:t0, :t1, :t2, :t3)),
    )
    plain = ClapeyronModel(nrtl; molar_mass = :clapeyron)
    args = (101.325e3, 298.15, 0.3, 0.7)
    density(m) = evaluate(m, "Mass density", args...; phase = "Liquid")
    @test density(aspen) ≈ density(plain) rtol = 1.0e-10
    @test ThermophysicalDB.component_masses(aspen) ≈
          ThermophysicalDB.component_masses(plain) rtol = 1.0e-6
    @test !supports_property(aspen, "Speed of sound")
end
