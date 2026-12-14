using FUSE
using GeneralizedPerturbedEquilibrium
using Test

@testset "ActorGPEC" begin
    ini, act = FUSE.case_parameters(:D3D, :default)
    dd = FUSE.init(ini, act)

    # another actor's entry in the same time slice must survive
    mhd = resize!(dd.mhd_linear.time_slice; wipe=false)
    resize!(mhd.toroidal_mode, "perturbation_type.name" => "Troyon no-wall", "n_tor" => 1)

    actor = FUSE.ActorGPEC(dd, act)

    modes = dd.mhd_linear.time_slice[].toroidal_mode
    @test length(modes) == 2
    @test modes[1].perturbation_type.name == "Troyon no-wall"
    mode = modes[2]
    @test mode.perturbation_type.name == "GPEC no-wall"
    @test mode.n_tor == 1
    @test mode.energy_perturbed == actor.δW[1].second
    @test isfinite(mode.energy_perturbed)

    # the Riccati integrator gives the same δW as the default Forward one
    @test act.ActorGPEC.integrator == :forward
    riccati = FUSE.ActorGPEC(deepcopy(dd), act; integrator=:riccati)
    @test riccati.δW[1].first == 1
    @test riccati.δW[1].second ≈ actor.δW[1].second rtol = 1e-3

    # the default poloidal harmonic range is converged: widening it barely changes δW
    wide = FUSE.ActorGPEC(deepcopy(dd), act; delta_mlow=8, delta_mhigh=8)
    @test wide.δW[1].second ≈ actor.δW[1].second rtol = 1e-2

    # local Mercier and ballooning stability, only when asked for
    @test actor.local_stability === nothing
    loc = FUSE.ActorGPEC(deepcopy(dd), act; local_stability_flag=true)
    @test loc.local_stability !== nothing
end
