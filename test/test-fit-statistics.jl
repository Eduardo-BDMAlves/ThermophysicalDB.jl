@testitem "fit statistics: deviation by property, regions and subsets" begin
    using ThermophysicalDB
    using ThermophysicalDB: positive_property, sorted_quantile, deviation_stats
    # the deviation that fits a property
    @test positive_property("Mass density") &&
          positive_property("Molar heat capacity at constant volume")
    @test positive_property("Speed of sound") &&
          positive_property("Vapor or sublimation pressure")
    @test !positive_property("2nd virial coefficient") &&
          !positive_property("Joule-Thomson coefficient")
    @test positive_property("Boiling temperature at pressure P") &&
          positive_property("Mole fraction")
    # a part of the name is not enough
    @test !positive_property("Excess molar volume") &&
          !positive_property("Apparent molar heat capacity")
    @test auto_deviation("Mass density").kind === :log
    @test auto_deviation("2nd virial coefficient").kind === :absolute
    @test auto_deviation("Mass density"; unit = :fraction).unit === :fraction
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
    write_options(path, ReportOptions(subsets = [:test], by_region = false, min_points = 5))
    back = read_options(ReportOptions, path)
    @test back.subsets == [:test] && !back.by_region && back.min_points == 5
    rm(path)
end

@testitem "ReportOptions: subsets as a tuple or a vector" begin
    using ThermophysicalDB
    @test ReportOptions(subsets = (:validation, :test)).subsets == [:validation, :test]
    @test ReportOptions(subsets = [:test]).subsets == [:test]
    @test_throws ArgumentError ReportOptions(subsets = (:other,))
    @test_throws ArgumentError ReportOptions(subsets = ())
end
