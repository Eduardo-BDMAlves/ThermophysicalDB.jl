@testitem "Twins: the values of Clapeyron, and the dual numbers of the parameters" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, ForwardDiff
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    D = ForwardDiff.Dual{ForwardDiff.Tag{typeof(sin),Float64},Float64,1}
    models = (
        PR(["methane", "ethane"]),
        PR(["methane", "ethane"]; alpha = TwuAlpha, translation = PenelouxTranslation),
        SRK(["methane", "ethane"]),
        PR(["ethanol", "water"]; mixing = MHV1Rule, activity = NRTL),
        PR(["ethanol", "water"]; mixing = HVRule, activity = Wilson),
        CPA(["methanol", "water"]),
        CPA(["ethanol", "water"]; mixing = HVRule, activity = NRTL),
        softSAFT(["methane", "ethane"]),
    )
    for m in models
        @test X.needs_twin(m) && X.has_twin(m)
        t = X.dual_twin(Float64, m)
        @test X.is_twin(t) && !X.is_twin(m)
        # the same equations: the value to the last bit
        @test Clapeyron.eos_res(t, 1.0e-4, 300.0, [0.4, 0.6]) ==
              Clapeyron.eos_res(m, 1.0e-4, 300.0, [0.4, 0.6])
        d = X.dual_twin(D, m)
        @test eltype(d) === D
        # the model of the values, for the solvers of Clapeyron, is a twin of numbers
        @test eltype(Clapeyron.Solvers.primalval(d)) === Float64
        # also from nested dual numbers (a Hessian)
        nested = X.dual_twin(ForwardDiff.Dual{ForwardDiff.Tag{typeof(cos),D},D,1}, m)
        @test eltype(Clapeyron.Solvers.primalval(nested)) === Float64
    end
    # a model without parameters fixed to Float64 needs no twin
    @test !X.needs_twin(PCSAFT(["methane", "ethane"]))
end

@testitem "Twins: the derivatives written by hand are those of the formulas of Clapeyron" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, ForwardDiff
    using LinearAlgebra: normalize
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    V0, T0 = 1.0e-4, 300.0
    amounts(m) = normalize([0.4, 0.6, 0.3, 0.2, 0.5][1:length(m)], 1)
    # the residual Helmholtz energy and its derivatives in the volume and the temperature, whose
    # dual numbers Clapeyron combines with those of the parameters
    fs = (
        m -> Clapeyron.eos_res(m, V0, T0, amounts(m)),
        m -> ForwardDiff.derivative(V -> Clapeyron.eos_res(m, V, T0, amounts(m)), V0),
        m -> ForwardDiff.derivative(T -> Clapeyron.eos_res(m, V0, T, amounts(m)), T0),
    )
    # an entry of a parameter: where it is in the model, and which entry
    entry(path, i...) = (path, i)
    Tc(i) = entry(m -> m.params.Tc, i)
    ω(i) = entry(m -> m.alpha.params.acentricfactor, i)
    activity(name, i, j) = entry(m -> getproperty(m.mixing.activity.params, name), i, j)
    cases = (
        (PR(["methane", "ethane"]), [Tc(1), ω(2)]),
        # Clapeyron has a path of its own for one component, and another for more than four
        (PR(["ethane"]), [Tc(1), ω(1)]),
        (PR(["methane", "ethane", "propane", "butane", "pentane"]), [Tc(1), ω(5)]),
        (PR(["methane", "ethane"]; alpha = PR78Alpha), [Tc(1), ω(2)]),
        (SRK(["methane", "ethane"]), [Tc(2), ω(1)]),
        (PR(["methane", "ethane"]; alpha = MTAlpha), [Tc(1), ω(2)]),
        (
            PR(["methane", "ethane"]; alpha = TwuAlpha),
            [
                entry(m -> m.alpha.params.L, 1),
                entry(m -> m.alpha.params.M, 2),
                entry(m -> m.alpha.params.N, 1),
                Tc(2),
            ],
        ),
        (
            PR(["ethanol", "water"]; mixing = MHV1Rule, activity = NRTL),
            [activity(:a, 1, 2), activity(:b, 2, 1), activity(:c, 1, 2), ω(1)],
        ),
        (
            PR(["ethanol", "water"]; mixing = MHV1Rule, activity = UNIQUAC),
            [activity(:a, 1, 2), activity(:a, 2, 1), ω(1)],
        ),
        (
            PR(["ethanol", "water"]; mixing = HVRule, activity = Wilson),
            [activity(:g, 1, 2), activity(:g, 2, 1), ω(1)],
        ),
    )
    for (model, entries) in cases
        θ0 = [path(model).values[i...] for (path, i) in entries]
        g(f) = θ -> begin
            m = X.dual_twin(eltype(θ), model)
            for (k, (path, i)) in enumerate(entries)
                path(m).values[i...] = θ[k]
            end
            Clapeyron.recombine!(m)
            f(m)
        end
        for f in fs
            results = map((true, false)) do on
                X.HAND_RULES[] = on
                (g(f)(θ0), ForwardDiff.gradient(g(f), θ0), ForwardDiff.hessian(g(f), θ0))
            end
            X.HAND_RULES[] = true
            rules, formulas = results
            @test rules[1] ≈ formulas[1] rtol = 1e-14
            @test rules[2] ≈ formulas[2] rtol = 1e-12
            @test rules[3] ≈ formulas[3] rtol = 1e-10
            @test all(isfinite, rules[2]) && any(!iszero, rules[2])
        end
    end
end

@testitem "Twins: a pure fluid with the ideal gas of Reid, and its critical point" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, ForwardDiff
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    # the integral of a derivative (Gauss-Legendre, 5 points) is the difference of the values
    nodes =
        [-0.906179845938664, -0.5384693101056831, 0, 0.5384693101056831, 0.906179845938664]
    weights = [
        0.23692688505618908,
        0.47862867049936647,
        0.5688888888888889,
        0.47862867049936647,
        0.23692688505618908,
    ]
    integral(f, a, b) =
        sum(w * f((a + b) / 2 + (b - a) / 2 * x) for (w, x) in zip(weights, nodes)) *
        (b - a) / 2
    for (eos, name) in ((PCSAFT, :epsilon), (CPA, :c1))
        m = eos(["ethanol"]; idealmodel = ReidIdeal)
        # the ideal gas needs a twin (its coefficients are tuples), also when the equation does not
        @test X.needs_twin(m) && X.has_twin(m)
        function with(t)
            d = X.dual_twin(typeof(t), m)
            getproperty(d.params, name).values[1] *= t
            return d
        end
        cp(t) = isobaric_heat_capacity(with(t), 1.0e5, 300.0; phase = :liquid)
        properties = (cp, t -> crit_pure(with(t))[1], t -> crit_pure(with(t))[2])
        for f in properties
            df(t) = ForwardDiff.derivative(f, t)
            @test integral(df, 0.99, 1.01) ≈ f(1.01) - f(0.99) rtol = 1e-7
        end
        # the second derivative: the dual numbers nest (once, for the time of its compilation)
        eos === PCSAFT || continue
        g(t) = ForwardDiff.derivative(properties[2], t)
        @test integral(t -> ForwardDiff.derivative(g, t), 0.99, 1.01) ≈ g(1.01) - g(0.99) rtol =
            1e-7
    end
end

@testitem "Twins: Clapeyron calls the derivatives written by hand" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, ForwardDiff
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    C = Clapeyron
    # A version of Clapeyron that takes another path past a rule still gives the right derivatives,
    # by the dual numbers through its formula, so only the compiled methods show it: those with the
    # tag of this test come from the evaluation below.
    struct RuleProbe end
    D = ForwardDiff.Dual{ForwardDiff.Tag{RuleProbe,Float64},Float64,1}
    called(f, types...) = begin
        method = which(f, Tuple{types...})
        parentmodule(method) === X && any(
            i -> occursin("RuleProbe", string(i.specTypes)),
            Base.specializations(method),
        )
    end
    evaluated(m, z) = (d = X.dual_twin(D, m); C.eos_res(d, 1.0e-4, 300.0, z); d)
    F, V = Float64, Vector{Float64}
    gases, polar = ["methane", "ethane"], ["ethanol", "water"]
    for alpha in
        (PRAlpha, PR78Alpha, SoaveAlpha, C.Soave2019Alpha, MTAlpha, TwuAlpha, Twu88Alpha)
        d = evaluated(PR(gases; alpha), [0.4, 0.6])
        @test called(C.alpha_function_i, typeof(d), F, F, V, typeof(d.alpha), Int)
    end
    d = evaluated(PR(gases), [0.4, 0.6])
    M = Matrix{D}
    @test called(C.mixing_rule, typeof(d), F, F, V, typeof(d.mixing), Vector{D}, M, M)
    for activity in (NRTL, UNIQUAC)
        a = evaluated(PR(polar; mixing = MHV1Rule, activity), [0.4, 0.6]).mixing.activity
        @test called(C.excess_g_res, typeof(a), F, F, V)
    end
    a = evaluated(PR(polar; mixing = HVRule, activity = Wilson), [0.4, 0.6]).mixing.activity
    @test called(C.excess_g_wilson, typeof(a), F, F, V, V)
end

@testitem "Twins: the saturation of a pure cubic from its superancillary equations" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    for eos in (PR, RK, vdW)
        m = eos(["ethane"])
        t = X.dual_twin(Float64, m)
        @test X.is_twin(t)
        T = 0.8 * crit_pure(m)[1]
        p = saturation_pressure(m, T)[1]
        for method in (SuperAncSaturation(), ChemPotVSaturation())
            @test saturation_pressure(t, T, method) == saturation_pressure(m, T, method)
        end
        @test isfinite(saturation_pressure(t, T, SuperAncSaturation())[1])
        @test saturation_temperature(t, p) == saturation_temperature(m, p)
        @test saturation_temperature(t, p)[1] ≈ T rtol = 1e-8
    end
end
