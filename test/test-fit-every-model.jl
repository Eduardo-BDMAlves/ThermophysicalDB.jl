@testitem "Derivatives of the models that Clapeyron cannot derive by itself" tags =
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
    z = [0.4, 0.6]
    # each model with one of its parameters changed by `change!`, and a property of it
    pressure_of(m) = Clapeyron.pressure(m, 1.0e-3, 400.0, z)
    bubble(m) = first(Clapeyron.bubble_pressure(m, 350.0, z))
    cases = (
        # the critical volume gives RKPR its third parameter, by an equation solved for it
        (
            RKPR(["ethanol", "water"]),
            (m, t) -> (m.params.Vc.values[1] *= t; X.recombine_model!(m)),
            pressure_of,
        ),
        (
            NRTL(["ethanol", "water"]),
            (m, t) -> (m.params.a.values[1, 2] = t; m.params.c.values[1, 2] = 0.3),
            bubble,
        ),
        (
            softSAFT2016(["ethanol", "water"]),
            (m, t) -> (m.params.epsilon.values[1, 1] *= t),
            pressure_of,
        ),
        (
            SAFTVRQMie(["hydrogen", "helium"]),
            (m, t) -> (m.params.epsilon.values[1, 1] *= t; X.recombine_model!(m)),
            m -> Clapeyron.pressure(m, 1.0e-3, 60.0, z),
        ),
        # the derivative in the temperature too
        (
            SAFTVRQMie(["hydrogen"]),
            (m, t) -> (m.params.sigma.values[1, 1] *= t),
            m -> Clapeyron.VT_entropy_res(m, 1.0e-3, 60.0, Clapeyron.SA[1.0]),
        ),
    )
    for (model, change!, property) in cases
        function f(t)
            m = X.dual_twin(typeof(t), model)
            change!(m, t)
            return property(m)
        end
        difference = f(1.05) - f(0.95)
        @test isfinite(difference) && !iszero(difference)
        @test integral(t -> ForwardDiff.derivative(f, t), 0.95, 1.05) ≈ difference rtol =
            1e-6
    end
    # the second derivative of the parameter of RKPR
    first_one(Z) = ForwardDiff.derivative(X.rkpr_delta, Z)
    @test integral(Z -> ForwardDiff.derivative(first_one, Z), 0.24, 0.26) ≈
          first_one(0.26) - first_one(0.24) rtol = 1e-8
    # the values are those of Clapeyron
    rkpr = RKPR(["ethanol", "water"])
    twin = X.dual_twin(Float64, rkpr)
    twin.params.delta.ismissingvalues .= true
    @test Clapeyron.c_premixing(twin).values ≈ rkpr.params.delta.values rtol = 1e-10
    quantum = SAFTVRQMie(["hydrogen", "helium"])
    again = X.recombine_model!(deepcopy(quantum))
    @test Clapeyron.eos_res(again, 1.0e-3, 60.0, z) ≈
          Clapeyron.eos_res(quantum, 1.0e-3, 60.0, z) rtol = 1e-12
    # with the quantum diameters and energies, which the package calculates for a fit
    twin = X.dual_twin(Float64, quantum)
    for f in (Clapeyron.σeff, Clapeyron.ϵeff, Clapeyron.d)
        @test f(twin, 1.0e-3, 60.0, z) ≈ f(quantum, 1.0e-3, 60.0, z) rtol = 1e-9
    end
    # the pure fluids of an activity model stay plain numbers
    nrtl = X.dual_twin(ForwardDiff.Dual{Nothing,Float64,1}, NRTL(["ethanol", "water"]))
    @test eltype(nrtl.puremodel.pure[1]) === Float64
end

@testitem "Plans of the models with a start or a parameter that others do not have" tags =
    [:clapeyron] setup = [GasData] begin
    names = ["ethanol", "water"]
    keys_ = ["LFQSCWFLJHTTHZ-UHFFFAOYSA-N", "XLYOFNOQVPJJNP-UHFFFAOYSA-N"]
    options = (; split = nothing)
    density = (("Mass density", "kg/m3", (1.0e5, 5.0e6)),)
    temperatures = 300.0:10.0:340.0
    liquid(m, n, k) = calculated_data(m, n, k, density; temperatures, phase = "Liquid")
    free(p) = [n for n in keys(p.parameters) if !(n in p.fixed)]
    mixture = liquid(PR(names), names, keys_)
    # van Laar is 0/0 where its parameters are zero, which is where Clapeyron leaves them
    plan = fit_plan(mixture, PR, names; mixing = MHV1Rule, activity = VanLaar, options...)
    @test issubset((:A12, :A21), free(plan))
    # the plan itself takes the derivatives of RKPR, to choose the terms of the pair that are free
    @test :k12 in free(fit_plan(mixture, RKPR, names; options...))
    # association without a volume of the sites
    water = liquid(PR(["water"]), ["water"], keys_[2:2])
    for equation in (ADPCSAFT, DAPT)
        @test :epsilon_assoc in free(fit_plan(water, equation, ["water"]; options...))
    end
    # an equation that comes out ready says so
    propane = liquid(PR(["propane"]), ["propane"], [PROPANE])
    @test_throws "finished Helmholtz equation" fit_plan(
        propane,
        XiangDeiters,
        ["propane"];
        options...,
    )
    # and so does a selection without points
    empty_ = points(propane; temperature = (0.0, 1000.0), pressure = (1.0e8, 1.0e9))
    @test_throws "there are no points to fit" fit_plan(empty_, PR, ["propane"]; options...)
end

@testitem "a model that keeps its components in a part of it" tags = [:clapeyron] begin
    using Clapeyron
    model = ClapeyronModel(SPUNG(["propane"]); molar_mass = :clapeyron)
    @test model.components == ["propane"]
    @test evaluate(model, "Mass density", 1.0e6, 298.15; phase = "Liquid") ≈
          mass_density(model.model, 1.0e6, 298.15; phase = :liquid)
end

@testitem "Fits of models whose setters fail in Clapeyron" tags = [:clapeyron] setup =
    [GasData] begin
    density = (("Mass density", "kg/m3", (1.0e6, 5.0e6)),)
    # SAFT-VRQ Mie has no sites, and Clapeyron asks for them after it sets a parameter
    hydrogen = SAFTVRQMie(["hydrogen"])
    data = calculated_data(
        hydrogen,
        ["hydrogen"],
        ["UFHFLCQGNIYNRP-UHFFFAOYSA-N"],
        density;
        temperatures = 60.0:20.0:200.0,
        phase = "Gas",
    )
    r = fit_model(
        data,
        SAFTVRQMie,
        ["hydrogen"];
        split = nothing,
        log = nothing,
        maxiters = 3,
    )
    @test first(r.losses) < 1.0e-3
    θ = merge(r.parameters, (; epsilon = 1.1 * r.parameters.epsilon))
    changed = r.problem.build(θ).model
    expected = deepcopy(r.model.model)
    expected.params.epsilon.values .*= 1.1
    @test Clapeyron.eos_res(changed, 1.0e-3, 60.0) ≈
          Clapeyron.eos_res(expected, 1.0e-3, 60.0) rtol = 1e-12
    # the `k` of this rule of Sanchez-Lacombe is out of the reach of `set_k!`
    pair = ClapeyronModel(SL, ["carbon dioxide", "ethane"]; mixing = Clapeyron.SLKRule)
    X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    setting = X.pair_setting(pair.model, :k12, :k, 1, 2, (:k12,))
    changed = deepcopy(pair.model)
    X.set_all_pairs!(changed, [setting], [0.1])
    expected = deepcopy(pair.model)
    expected.mixing.params.k.values .= [0.0 0.1; 0.1 0.0]
    @test Clapeyron.eos_res(changed, 1.0e-3, 300.0, [0.4, 0.6]) ≈
          Clapeyron.eos_res(expected, 1.0e-3, 300.0, [0.4, 0.6]) rtol = 1e-12
end
