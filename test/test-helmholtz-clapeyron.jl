@testitem "HelmholtzTerms and SingleFluid: the same equation in both directions" tags =
    [:clapeyron] begin
    using ThermophysicalDB, Clapeyron, ForwardDiff
    for name in ("water", "carbon dioxide")
        fluid = SingleFluid(name)
        terms = HelmholtzTerms(fluid)
        @test sum(term_counts(terms)) > 20
        @test term_counts(terms)[4] > 0            # both reference equations have non-analytic terms

        # The kernel against ForwardDiff of the residual energy of Clapeyron, in the reduced variables.
        ref(x) = Clapeyron.reduced_a_res(fluid, x[1], x[2])
        for (δ, τ) in ((0.2, 0.7), (0.7, 1.1), (1.4, 0.9), (2.2, 1.6), (2.8, 1.3))
            v = residual_derivatives(terms, δ, τ)
            x = [δ, τ]
            g = ForwardDiff.gradient(ref, x)
            H = ForwardDiff.hessian(ref, x)
            @test v[1] ≈ ref(x) rtol = 1.0e-12 atol = 1.0e-14
            @test v[2] ≈ g[1] rtol = 1.0e-11 atol = 1.0e-13
            @test v[3] ≈ g[2] rtol = 1.0e-11 atol = 1.0e-13
            @test v[4] ≈ H[1, 1] rtol = 1.0e-10 atol = 1.0e-12
            @test v[5] ≈ H[1, 2] rtol = 1.0e-10 atol = 1.0e-12
            @test v[6] ≈ H[2, 2] rtol = 1.0e-10 atol = 1.0e-12
        end

        # The round trip gives the same fluid: properties of Clapeyron agree with the original.
        copy_fluid = helmholtz_fluid(terms, fluid)
        @test copy_fluid isa SingleFluid
        @test copy_fluid !== fluid
        T = name == "water" ? 400.0 : 300.0
        V = name == "water" ? 2.0e-5 : 1.0e-4
        @test pressure(copy_fluid, V, T) == pressure(fluid, V, T)
        @test speed_of_sound(copy_fluid, 2.0e6, T + 80) ==
              speed_of_sound(fluid, 2.0e6, T + 80)
        @test saturation_pressure(copy_fluid, T)[1] ≈ saturation_pressure(fluid, T)[1] rtol =
            1.0e-12
        @test crit_pure(copy_fluid)[1] ≈ crit_pure(fluid)[1]

        # Changing the coefficients changes the Clapeyron model as the kernel says: p = rho R T (1 + delta alpha_delta)
        # for the residual part, plus the ideal part (delta alpha_delta = 0 for the ideal gas).
        n2 = copy(terms.n)
        n2[3] *= 1.01
        new_terms = with_coefficients(terms, n2)
        new_fluid = helmholtz_fluid(new_terms, fluid)
        pr = fluid.properties
        ρ = 1.0 / V
        δ, τ = ρ / pr.rhor, pr.Tr / T
        p_kernel = ρ * pr.Rgas * T * (1 + δ * residual_derivatives(new_terms, δ, τ)[2])
        @test pressure(new_fluid, V, T) ≈ p_kernel rtol = 1.0e-10
        @test pressure(new_fluid, V, T) != pressure(fluid, V, T)
        # the template is untouched
        @test pressure(fluid, V, T) == pressure(copy_fluid, V, T)
    end
end
