using FUSE
using Test

@testset "ActorPedestal L-H power threshold model" begin
    ini, act = FUSE.case_parameters(:ITER; init_from=:scalars)
    dd = IMAS.dd()
    FUSE.init(dd, ini, act)

    @test act.ActorPedestal.LH_power_model == IMAS.default_L_to_H_model
    @test ismissing(act.ActorPedestal, :mode_transitions)

    # without `mode_transitions` the mode follows the power threshold of the selected model
    for LH_power_model in (:Martin2008, :DeLucca2026)
        expected = IMAS.satisfies_h_mode_conditions(dd; model=LH_power_model)
        FUSE.ActorPedestal(dd, act; model=:none, LH_power_model, rho_nml=0.8, rho_ped=0.9, ip_from=:equilibrium, βn_from=:core_profiles, ne_from=:core_profiles, zeff_from=:core_profiles)
        @test (@ddtime(dd.summary.global_quantities.h_mode.value) == 1) == expected
    end

    # the two models are different scalings
    @test IMAS.scaling_L_to_H_power(dd; model=:Martin2008) != IMAS.scaling_L_to_H_power(dd; model=:DeLucca2026)
end
