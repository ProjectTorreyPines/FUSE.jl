using FUSE
using Test
import FUSE.QuadGK
import Random

# NEUCG neutral transport against an independent Monte Carlo solution of the same problem: infinite cylinder,
# velocity-independent rates, Maxwellian wall source, charge-exchange neutrals born from the local ion
# Maxwellian, no reflection at the wall

"""
Monte Carlo neutral density in `nbins` equal radial bins, by delta tracking with a collision estimator
"""
function neucg_monte_carlo(r, ne, nH, Te, Ti, mi, Twall; npart, nbins, seed=1)
    rng = Random.Xoshiro(seed)
    a = r[end]
    cmskev = 100.0 * sqrt(2.0 * 1e3 * FUSE.IMAS.mks.e / FUSE.IMAS.mks.m_p)
    ion = @. ne * FUSE.eir(Te)
    loss = @. ion + nH * FUSE.cxr(Ti / mi)
    σ = @. cmskev * sqrt(Ti / mi) / sqrt(2)
    σw = cmskev * sqrt(Twall / mi) / sqrt(2)
    Amax = maximum(loss)
    tally = zeros(nbins)
    for _ in 1:npart
        x, y = a, 0.0
        vx = -σw * sqrt(-2 * log(rand(rng))) # flux-weighted inward velocity
        vy = σw * randn(rng)
        while true
            t = -log(rand(rng)) / Amax
            v2 = vx^2 + vy^2
            b = x * vx + y * vy
            (-b + sqrt(max(b^2 - v2 * (x^2 + y^2 - a^2), 0.0))) / v2 <= t && break # leaves the plasma
            x += vx * t
            y += vy * t
            ρ = hypot(x, y)
            tally[min(nbins, floor(Int, ρ / a * nbins) + 1)] += 1
            u = rand(rng) * Amax
            if u < FUSE.neucg_interp(r, loss, ρ)
                u < FUSE.neucg_interp(r, ion, ρ) && break # ionized
                s = FUSE.neucg_interp(r, σ, ρ)
                vx = s * randn(rng)
                vy = s * randn(rng)
            end
        end
    end
    edges = range(0, a, nbins + 1)
    return (edges[1:end-1] .+ edges[2:end]) ./ 2, tally ./ diff(edges .^ 2)
end

@testset "NEUCG" begin
    @testset "G function fits" begin
        G(x, n) = 2 / sqrt(π) * QuadGK.quadgk(η -> η^n * exp(-η^2 - x / η), 0, Inf; rtol=1e-12)[1]
        for x in (1e-4, 5e-3, 0.05, 0.5, 3.0, 10.0, 20.0)
            @test FUSE.g0(x) ≈ G(x, 0) rtol = 5e-4
            @test FUSE.g1(x) ≈ G(x, 1) rtol = 5e-4
        end
    end

    @testset "against Monte Carlo: $name" for (name, a, mi, Twall, nef, Tef, Tif) in (
        ("Burrell Fig. 3", 45.0, 1.0, 1e-3, x -> (5 - 4x^2) * 1e13, x -> 1 - 0.9x^2, x -> 1 - 0.9x^2),
        ("pedestal, Ti ≠ Te", 60.0, 2.0, 1e-2,
            x -> x < 0.92 ? 4e13 + 2e13 * (1 - (x / 0.92)^2) : 1e13 + 3e13 * (1 - x) / 0.08,
            x -> x < 0.92 ? 0.8 + 2.2 * (1 - (x / 0.92)^2) : 0.08 + 0.72 * (1 - x) / 0.08,
            x -> 1.5 * (x < 0.92 ? 0.8 + 2.2 * (1 - (x / 0.92)^2) : 0.08 + 0.72 * (1 - x) / 0.08)))

        x = sin.(range(0, π / 2, 61))
        x[1] = 0.0
        r = a .* x
        ne, Te, Ti = nef.(x), Tef.(x), Tif.(x)
        nn = FUSE.neucg_solve(r, ne, ne, Te, Ti, mi, Twall)
        @test all(>(0), nn)

        nbins = 12
        rc, nmc = neucg_monte_carlo(r, ne, ne, Te, Ti, mi, Twall; npart=400_000, nbins)
        # bin averages of the NEUCG density (interpolating its logarithm) and of the ionization rate
        lognn = log.(nn)
        ion = ne .* FUSE.eir.(Te)
        nc = zeros(nbins)
        ionc = zeros(nbins)
        for b in 1:nbins
            ρs = range((b - 1) * a / nbins, b * a / nbins, 201)
            nc[b] = FUSE.trapz(ρs, [exp(FUSE.neucg_interp(r, lognn, ρ)) * ρ for ρ in ρs]) / FUSE.trapz(ρs, ρs)
            ionc[b] = FUSE.trapz(ρs, [exp(FUSE.neucg_interp(r, lognn, ρ)) * FUSE.neucg_interp(r, ion, ρ) * ρ for ρ in ρs]) / FUSE.trapz(ρs, ρs) / nc[b]
        end
        # same total ionization
        nmc ./= sum(nmc .* ionc .* rc)
        nc ./= sum(nc .* ionc .* rc)
        k = rc ./ a .> 0.3
        @test maximum(abs.(nc[k] ./ nmc[k] .- 1)) < 0.15 # Monte Carlo noise is ~5% in the inner bins
    end
end
