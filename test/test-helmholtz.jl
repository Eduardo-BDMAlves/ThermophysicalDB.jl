@testitem "HelmholtzTerms: the kernels against finite differences, linearity and errors" tags =
    [:unit] begin
    using ThermophysicalDB
    # One term of each family (the polynomial one twice) with arbitrary but smooth parameters.
    terms = HelmholtzTerms(;
        n = [0.8, -1.3, 0.4, -0.7, 0.2, 0.05],
        t = [0.25, 1.5, 3.0, 0.8, 2.0],
        d = [1.0, 2.0, 1.0, 2.0, 1.0],
        l = [1.0],
        g = [1.0],
        eta = [10.0],
        beta = [20.0],
        gamma = [1.1],
        epsilon = [0.9],
        A = [0.32],
        B = [0.2],
        C = [28.0],
        D = [700.0],
        a = [3.5],
        b = [0.85],
        betana = [0.3],
    )
    @test term_counts(terms) == (3, 1, 1, 1)
    @test length(terms) == 6
    @test occursin("3 polynomial", sprint(show, terms))

    # Centred differences of the value and of the first derivatives.
    function check(δ, τ)
        v = residual_derivatives(terms, δ, τ)
        f(x, y) = residual_derivatives(terms, x, y)[1]
        hδ = 1.0e-6 * δ
        hτ = 1.0e-6 * τ
        fd_d = (f(δ + hδ, τ) - f(δ - hδ, τ)) / (2hδ)
        fd_t = (f(δ, τ + hτ) - f(δ, τ - hτ)) / (2hτ)
        g(x, y, k) = residual_derivatives(terms, x, y)[k]
        fd_dd = (g(δ + hδ, τ, 2) - g(δ - hδ, τ, 2)) / (2hδ)
        fd_dt = (g(δ + hδ, τ, 3) - g(δ - hδ, τ, 3)) / (2hδ)
        fd_tt = (g(δ, τ + hτ, 3) - g(δ, τ - hτ, 3)) / (2hτ)
        return isapprox(v[2], fd_d; rtol = 1.0e-6, atol = 1.0e-9) &&
               isapprox(v[3], fd_t; rtol = 1.0e-6, atol = 1.0e-9) &&
               isapprox(v[4], fd_dd; rtol = 1.0e-5, atol = 1.0e-8) &&
               isapprox(v[5], fd_dt; rtol = 1.0e-5, atol = 1.0e-8) &&
               isapprox(v[6], fd_tt; rtol = 1.0e-5, atol = 1.0e-8)
    end
    @test all(check(δ, τ) for δ in (0.3, 0.7, 1.3, 2.1), τ in (0.6, 0.95, 1.2, 1.8))

    # The sum of the unit terms times the coefficients is the energy, and the energy is linear in n.
    δ, τ = 0.8, 1.15
    v = residual_derivatives(terms, δ, τ)
    s = ntuple(
        j -> sum(terms.n[k] * unit_derivatives(terms, k, δ, τ)[j] for k = 1:length(terms)),
        6,
    )
    @test all(isapprox.(v, s; rtol = 1.0e-13))
    doubled = with_coefficients(terms, 2 .* terms.n)
    @test all(isapprox.(residual_derivatives(doubled, δ, τ), 2 .* v; rtol = 1.0e-13))
    @test doubled.t === terms.t           # the structure is shared, not copied
    @test term_counts(doubled) == term_counts(terms)


    # The third derivative in delta against a centred difference of the second one, term by term.
    for k = 1:length(terms), (δ, τ) in ((0.4, 0.8), (0.85, 1.1), (1.3, 0.95), (2.1, 1.6))
        h = 1.0e-6 * δ
        fd =
            (
                unit_derivatives(terms, k, δ + h, τ)[4] -
                unit_derivatives(terms, k, δ - h, τ)[4]
            ) / (2h)
        @test unit_third_derivative(terms, k, δ, τ) ≈ fd rtol = 1.0e-5 atol = 1.0e-7
    end
    @test_throws BoundsError unit_third_derivative(terms, 0, 1.0, 1.0)

    # No allocations in the kernel.
    residual_derivatives(terms, δ, τ)
    @test (@allocated residual_derivatives(terms, δ, τ)) == 0

    # Errors.
    @test_throws ArgumentError HelmholtzTerms(; n = [1.0], t = [1.0, 2.0], d = [1.0, 2.0])
    @test_throws ArgumentError HelmholtzTerms(; n = [1.0, 2.0], t = [1.0, 2.0], d = [1.0])
    @test_throws ArgumentError HelmholtzTerms(;
        n = [1.0],
        t = [1.0],
        d = [1.0],
        l = [1.0, 2.0],
    )
    @test_throws ArgumentError with_coefficients(terms, [1.0])
    @test_throws BoundsError unit_derivatives(terms, 7, 1.0, 1.0)
    # Without a SingleFluid of Clapeyron the builder says what is needed.
    @test_throws ArgumentError helmholtz_fluid(terms, 1)
end
