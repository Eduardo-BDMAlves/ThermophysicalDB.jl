@testsnippet GroupData begin
    using ThermophysicalDB, Clapeyron, GCIdentifier
    const X = Base.get_extension(ThermophysicalDB, :ThermophysicalDBClapeyronExt)
    # A database without points, whose compounds have only names and structures.
    const SOURCE = let compounds = ThermophysicalDB.CompoundDB()
        for (name, smiles) in (
            "2,2,4-trimethylpentane" => "CC(C)(C)CC(C)C",
            "1-heptanol" => "CCCCCCCO",
            "hexane" => "CCCCCC",
            "2-methylicosane" => "CCCCCCCCCCCCCCCCCCC(C)C",
            "neon" => "[Ne]",
        )
            ThermophysicalDB.insert_record!(compounds; names = [name], smiles)
        end
        db = ThermophysicalDB.Database(ThermophysicalDB.Member[])
        link_compounds!(db, compounds)
    end
    plan_model(eos, components, submodels = (;); kwargs...) =
        X.plan_model(eos, components, submodels; source = SOURCE, kwargs...)
    origins(m) = Dict(e.name => e.origin for e in parameter_catalogue(m))
    vapor_pressure(m, T) = first(saturation_pressure(m, T))
end

@testitem "The groups of a compound come from its structure" tags = [:clapeyron] setup =
    [GroupData] begin
    T = ThermophysicalDB
    @test T.component_smiles(SOURCE, "hexane") == "CCCCCC"
    @test T.component_smiles(SOURCE, "nothing like it") === nothing
    @test T.component_smiles(nothing, "hexane") === nothing
    # a name of the model that the database does not have, with its key
    keyed = T.keyed_source(SOURCE, ["n-C6"], ["hexane"])
    @test T.component_smiles(keyed, "n-C6") == "CCCCCC"
    @test Dict(T.identify_groups("CCCCCC", Val(:SAFTgammaMie))) ==
          Dict("CH3" => 2, "CH2" => 4)
    # the groups of the user go before those of the structure
    mine = ("hexane" => ["CH3" => 1],)
    @test X.component_groups(mine, SOURCE, "hexane", :SAFTgammaMie) == ["CH3" => 1]
    each = ("hexane" => (; UNIFAC = ["CH2" => 6]),)
    @test X.component_groups(each, SOURCE, "hexane", :UNIFAC) == ["CH2" => 6]
    @test Dict(X.component_groups(each, SOURCE, "hexane", :Joback)) ==
          Dict("-CH3" => 2, "-CH2-" => 4)
    # a structure that the groups do not cover
    @test X.component_groups(:auto, SOURCE, "neon", :UNIFAC) === nothing
end

@testitem "A pure fluid without parameters starts from its groups" tags = [:clapeyron] setup =
    [GroupData] begin
    # the component model gives what the model of groups gives
    octane = ["CH3" => 5, "CH2" => 1, "CH" => 1, "C" => 1]
    name = "2,2,4-trimethylpentane"
    m = plan_model(SAFTVRMie, [name])
    gc = SAFTgammaMie([(name, octane)]).vrmodel
    @test vapor_pressure(m.model, 350.0) ≈ vapor_pressure(gc, 350.0) rtol = 1.0e-6
    @test origins(m)[:epsilon] === :groups
    # the same through the association, whose sites have other names in the groups
    ethanol = ["CH3" => 1, "CH2" => 1, "OH" => 1]
    m = plan_model(PCSAFT, ["ethanol"]; groups = ("ethanol" => ethanol,))
    gc = HomogcPCPSAFT([("ethanol", ethanol)]).pcpmodel
    @test vapor_pressure(m.model, 350.0) ≈ vapor_pressure(gc, 350.0) rtol = 1.0e-6
    # without `groups` the parameters of Clapeyron stay
    @test plan_model(PCSAFT, ["ethanol"]).model.params.epsilon.values ==
          PCSAFT(["ethanol"]).params.epsilon.values
    # a cubic with its translation and the ideal gas
    icosane = "2-methylicosane"
    parts = (; translation = PenelouxTranslation, idealmodel = ReidIdeal)
    m = plan_model(PR, [icosane], parts)
    joback = JobackIdeal([(icosane, ["-CH3" => 3, "-CH2-" => 17, ">CH-" => 1])])
    @test only(m.model.params.Tc.values) ≈ only(Clapeyron.JobackGC.T_c(joback))
    @test only(m.model.idealmodel.params.coeffs.values)[1] ≈
          only(joback.params.coeffs.values)[1]
    @test origins(m)[:Tc] === :groups
    # the acentric factor of hexane is 0.301
    @test X.lee_kesler_acentric(341.9, 507.6, 3.025e6) ≈ 0.301 atol = 0.01
end

@testitem "Groups that are not known, or not wanted" tags = [:clapeyron] setup = [GroupData] begin
    @test_throws ArgumentError plan_model(PR, ["neither here nor there"])
    @test_throws MissingException plan_model(PR, ["2-methylicosane"]; groups = :none)
    @test_throws ArgumentError plan_model(PR, ["hexane"]; groups = :some)
    @test_throws ArgumentError plan_model(PR, ["hexane"]; groups = ("water" => [],))
    @test_throws ArgumentError plan_model(
        PR,
        ["hexane"];
        groups = ("hexane" => (; COSMO = []),),
    )
end

@testitem "A pair without parameters starts from UNIFAC" tags = [:clapeyron] setup =
    [GroupData] begin
    names = ["hexane", "1-heptanol"]
    groups = [
        ("hexane", ["CH3" => 2, "CH2" => 4]),
        ("1-heptanol", ["CH3" => 1, "CH2" => 6, "OH (P)" => 1]),
    ]
    target = X.log_activities(UNIFAC(groups; puremodel = BasicIdeal))
    distance(model) = sqrt(sum(abs2, X.log_activities(model) .- target) / length(target))
    ideal = sqrt(sum(abs2, target) / length(target))
    pure = (; puremodel = BasicIdeal)
    m = plan_model(NRTL, names, pure)
    @test distance(m.model) < 0.1 * ideal
    @test origins(m)[:a12] === :unifac && origins(m)[:b21] === :unifac
    @test origins(m)[:c12] === :package
    # the non-randomness that the package gave is fitted, one value for both orders of the pair
    @test (:c12 in keys(default_parameters(m).parameters)) &&
          !(:c21 in keys(default_parameters(m).parameters))
    # also in a pair that UNIFAC does not have; Clapeyron leaves it at zero
    gas = plan_model(NRTL, ["carbon dioxide", "heptane"], pure)
    @test gas.model.params.c.values == [0.0 0.3; 0.3 0.0]
    @test default_parameters(gas).parameters.c12[1] == 0.3
    # a published one is not, and a zero of the user stays
    @test !(
        :c12 in
        keys(default_parameters(plan_model(NRTL, ["ethanol", "water"], pure)).parameters)
    )
    zero_c = (; a = [0.0 1.0; 1.0 0.0], b = zeros(2, 2), c = zeros(2, 2))
    user =
        plan_model(NRTL, ["carbon dioxide", "heptane"], (; pure..., userlocations = zero_c))
    @test iszero(user.model.params.c.values)
    # the origin is of each component: Clapeyron has hexane and not 1-heptanol
    m = plan_model(SAFTVRMie, names)
    @test origins(m)[:epsilon_1] === :clapeyron && origins(m)[:epsilon_2] === :groups
    # an equation of state: closer than without the pair, and only in `k`
    m = plan_model(PR, names)
    @test origins(m)[:k12] === :unifac
    @test distance(m.model) < distance(PR(names))
    # off, and for a pair that has parameters
    off = plan_model(PR, names; groups = :none)
    @test iszero(off.model.params.a.values[1, 2] - PR(names).params.a.values[1, 2])
    known = plan_model(NRTL, ["ethanol", "water"], pure)
    @test known.model.params.a.values == NRTL(["ethanol", "water"]; pure...).params.a.values
    # no start from groups that UNIFAC has no interaction for
    @test X.has_interactions(UNIFAC(groups; puremodel = BasicIdeal))
end
