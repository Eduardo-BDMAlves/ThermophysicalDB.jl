@testitem "fit statistics: deviation by property, regions and subsets" begin
    using ThermophysicalDB
    using ThermophysicalDB:
        positive_property, classify_region, sorted_quantile, deviation_stats
    # the deviation that fits a property
    @test positive_property("Mass density") &&
          positive_property("Molar heat capacity at constant volume")
    @test positive_property("Speed of sound") &&
          positive_property("Vapor or sublimation pressure")
    @test !positive_property("Second virial coefficient") &&
          !positive_property("Joule-Thomson coefficient")
    @test auto_deviation("Mass density").kind === :log
    @test auto_deviation("Second virial coefficient").kind === :absolute
    @test auto_deviation("Mass density"; unit = :fraction).unit === :fraction
    # regions
    ctx = (Tc = 650.0, pc = 2.2e7, saturation = T -> T < 650 ? 1.0e5 * (T / 373.0)^8 : NaN)
    ro = RegionOptions()
    @test classify_region(ro, 300.0, 1.0e7, ctx) === :compressed_liquid
    @test classify_region(ro, 300.0, 1.0e3, ctx) === :vapor
    @test classify_region(ro, 700.0, 1.0e5, ctx) === :gas
    @test classify_region(ro, 660.0, 2.3e7, ctx) === :near_critical          # a little above both
    @test classify_region(ro, 640.0, 2.2e7, ctx) === :near_critical          # a little below Tc
    @test classify_region(ro, 700.0, 2.2e7, ctx) === :near_critical          # 1.08 Tc at pc: within the box above
    @test classify_region(ro, 700.0, 1.0e9, ctx) === :near_critical          # Tr <= 1.10 and pr >= 0.95: the rule is `or` in T and p
    @test classify_region(ro, 760.0, 1.0e9, ctx) === :gas                    # far above in T: not near-critical
    @test classify_region(ro, 600.0, 1.0e9, ctx) === :compressed_liquid      # high pressure, cold
    @test classify_region(ro, 400.0, NaN, ctx) === :saturation               # a vapor pressure or saturated density
    close = (Tc = 650.0, pc = 2.2e7, saturation = T -> 0.99 * 2.2e7)         # a saturation pressure near pc
    @test classify_region(ro, 645.0, NaN, close) === :near_critical
    @test classify_region(ro, 800.0, NaN, ctx) === :unclassified
    # without a saturation pressure the label of the phase decides
    nosat = (Tc = 650.0, pc = 2.2e7, saturation = T -> NaN)
    @test classify_region(ro, 300.0, 1.0e7, nosat; phase = "Liquid") === :compressed_liquid
    @test classify_region(ro, 300.0, 1.0e3, nosat; phase = "Gas") === :vapor
    # limits of the near-critical box are options
    # both limits above: the dense fluid and the gas far from the critical point are out
    box = RegionOptions(rule = :both)
    @test classify_region(box, 660.0, 2.3e7, ctx) === :near_critical
    @test classify_region(box, 700.0, 1.0e9, ctx) === :gas
    @test classify_region(box, 640.0, 1.0e9, ctx) === :compressed_liquid
    @test_throws ArgumentError RegionOptions(rule = :other)
    wide = RegionOptions(critical_below = 0.2, critical_above = 0.5)
    @test classify_region(wide, 560.0, 2.0e7, ctx) === :near_critical
    @test classify_region(ro, 560.0, 2.0e7, ctx) === :compressed_liquid
    @test_throws ArgumentError RegionOptions(critical_below = 1.0)
    # statistics of a vector of deviations
    st = deviation_stats([1.0, -1.0, 2.0, NaN, -2.0], 0.95)
    @test st.mean_abs ≈ 1.5 && st.bias ≈ 0.0 && st.max_abs == 2.0 && st.rms ≈ sqrt(2.5)
    @test st.median_abs ≈ 1.5 && 1.9 < st.tail_abs <= 2.0
    @test isnan(deviation_stats([NaN], 0.95).rms)
    @test sorted_quantile([1.0, 2.0, 3.0, 4.0], 0.5) == 2.5
    # options of the report
    ro2 = ReportOptions()
    @test ro2.subsets == [:train, :validation, :test] && ro2.deviation === :auto
    @test_throws ArgumentError ReportOptions(subsets = Symbol[])
    @test_throws ArgumentError ReportOptions(subsets = [:foo])
    @test_throws ArgumentError ReportOptions(deviation = :nope)
    @test_throws ArgumentError ReportOptions(quantile = 1.0)
    @test ThermophysicalDB.deviation_spec(
        ReportOptions(deviation = :relative),
        "Mass density",
    ).kind === :relative
    path = tempname() * ".toml"
    write_options(
        path,
        ReportOptions(
            subsets = [:test],
            regions = RegionOptions(critical_above = 0.2),
            min_points = 5,
        ),
    )
    back = read_options(ReportOptions, path)
    @test back.subsets == [:test] &&
          back.regions.critical_above == 0.2 &&
          back.min_points == 5
    rm(path)
end

@testitem "ReportOptions: subsets as a tuple or a vector" begin
    using ThermophysicalDB
    @test ReportOptions(subsets = (:validation, :test)).subsets == [:validation, :test]
    @test ReportOptions(subsets = [:test]).subsets == [:test]
    @test_throws ArgumentError ReportOptions(subsets = (:other,))
    @test_throws ArgumentError ReportOptions(subsets = ())
end
