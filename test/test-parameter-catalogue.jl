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
    @test names_of(PR(TWO)) == [:k12, :l12]
    mhv1 = PR(TWO; mixing = MHV1Rule, activity = NRTL)
    @test fitted_of(mhv1) == [:a12, :a21, :b12, :b21]
    @test !(:k12 in names_of(mhv1)) && :l12 in names_of(mhv1)
    @test :k12 in names_of(PR(TWO; mixing = WSRule, activity = Wilson))
    @test fitted_of(NRTL(TWO)) == [:a12, :a21, :b12, :b21]
    @test fitted_of(aspenNRTL(TWO)) == [:t012, :t021, :t112, :t121]
    @test fitted_of(Wilson(TWO)) == [:g12, :g21]
    @test fitted_of(UNIQUAC(TWO)) == [:a12, :a21]
    @test fitted_of(Margules(TWO)) == [:A12, :A21]
    @test isempty(parameter_catalogue(wrap(UNIFAC(TWO))))
    @test_throws ArgumentError default_parameters(wrap(UNIFAC(TWO)))
    # `k12` does nothing in MHV1, and NRTL has none
    @test_throws ArgumentError default_parameters(wrap(mhv1); pairs = :k)
    @test_throws ArgumentError default_parameters(wrap(NRTL(TWO)); pairs = :k)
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
