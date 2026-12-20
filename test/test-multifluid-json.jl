@testitem "coolprop_json: Clapeyron reads back the same pure fluid" tags = [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    JSON = ThermophysicalDB.JSON
    E = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    file = joinpath(
        pkgdir(ThermophysicalDB),
        "docs",
        "src",
        "assets",
        "propane-lemmon2009.json",
    )
    fluids = vcat(
        collect(EOS_CG(["water", "carbon dioxide", "argon"]).pures),
        collect(GERG2008(["methane", "n-hexane"]).pures),
        [SingleFluid(read(file, String)), SingleFluid("water")],
    )
    same(a, b) = a == b || (isnan(a) && isnan(b))
    for f in fluids
        g = SingleFluid(E.coolprop_json(f))
        # every coefficient: the Helmholtz energy, the properties and the ancillary equations
        @test all(
            Clapeyron.eos(f, v, t) == Clapeyron.eos(g, v, t) for
            v in (1.0e-4, 1.0e-3, 1.0e-1), t in (250.0, 400.0, 600.0)
        )
        for k in fieldnames(typeof(f.properties))
            @test same(getfield(f.properties, k), getfield(g.properties, k))
        end
        T = 0.8 * f.properties.Tc
        @test Clapeyron.saturation_pressure(f, T)[1] ≈
              Clapeyron.saturation_pressure(g, T)[1]
    end
    # An ancillary equation that is a Chebyshev expansion (a superancillary), written as CoolProp
    # writes them. (Clapeyron 0.6 reads a term c1 tau log(tau) of the ideal part and then drops it,
    # so that part of the writer cannot be read back yet.)
    doc = JSON.parse(E.coolprop_json(SingleFluid(read(file, String))))
    cheb(c) = [
        Dict("xmin" => 85.0, "xmax" => 200.0, "coef" => c),
        Dict("xmin" => 200.0, "xmax" => 369.89, "coef" => 2 .* c),
    ]
    doc["ANCILLARIES"] = Dict(
        "jexpansions_p" => cheb([1.0e5, 2.0e4, 10.0]),
        "jexpansions_rhoL" => cheb([1.0e4, -2.0e3]),
        "jexpansions_rhoV" => cheb([10.0, 5.0, 1.0]),
    )
    f = SingleFluid(JSON.json(doc))
    @test f.ancillaries.fluid.saturation.data.type === :superanc
    g = SingleFluid(E.coolprop_json(f))
    @test all(
        Clapeyron.eos(f, 1.0e-3, t) ≈ Clapeyron.eos(g, 1.0e-3, t) for t in (150.0, 300.0)
    )
    for (a, b) in (
        (f.ancillaries.fluid.saturation.data, g.ancillaries.fluid.saturation.data),
        (f.ancillaries.fluid.liquid.data, g.ancillaries.fluid.liquid.data),
        (f.ancillaries.fluid.gas.data, g.ancillaries.fluid.gas.data),
    )
        @test b.type === :superanc
        @test a.superanc.range == b.superanc.range && a.superanc.coeffs == b.superanc.coeffs
    end
end

@testitem "MultifluidPure from a fitted or a Clapeyron pure fluid builds the same model" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron
    file = joinpath(
        pkgdir(ThermophysicalDB),
        "docs",
        "src",
        "assets",
        "propane-lemmon2009.json",
    )
    from_file = MultifluidPure("propane", file; source = "Lemmon et al. (2009)")
    from_fluid = MultifluidPure(
        "propane",
        SingleFluid(read(file, String));
        source = "Lemmon et al. (2009)",
    )
    @test from_fluid.source == "Lemmon et al. (2009)"
    z = [0.4, 0.6]
    volumes = map((from_file, from_fluid)) do pure
        spec = MultifluidSpec(["propane", "methane"]; base = :EOS_CG, pures = [pure])
        Clapeyron.volume(ClapeyronModel(spec).model, 5.0e6, 300.0, z)
    end
    @test volumes[1] == volumes[2]
    # A model without a base: both fluids are given, as fitted equations would be.
    methane = only(GERG2008(["methane"]).pures)
    spec = MultifluidSpec(
        ["propane", "methane"];
        base = :none,
        pures = [from_fluid, MultifluidPure("methane", methane; source = "GERG-2008")],
    )
    m = ClapeyronModel(spec).model
    @test isfinite(Clapeyron.volume(m, 5.0e6, 300.0, z))
end
