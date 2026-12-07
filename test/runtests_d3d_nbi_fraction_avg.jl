using FUSE
using Test

@testset "nbi_power_weighted_fractions" begin
    t = collect(range(0.0, 5.0, 501))
    F = repeat([0.6, 0.3, 0.1], 1, length(t))
    P = fill(2e6, length(t))
    # beam off in the window: no fractions
    @test FUSE.nbi_power_weighted_fractions(t, zero(P), F, 1.0, 4.0) === nothing
    # only times with power count: the E/3 share of beam-off samples is ignored
    F2 = copy(F)
    F2[:, t.<2.0] .= [0.2, 0.2, 0.6]
    P2 = ifelse.(t .< 2.0, 0.0, 2e6)
    @test FUSE.nbi_power_weighted_fractions(t, P2, F2, 0.0, 5.0) ≈ [0.6, 0.3, 0.1]
    # weighted by the power launched: 1 MW of a then 3 MW of b for equal durations
    a, b = [0.7, 0.2, 0.1], [0.5, 0.3, 0.2]
    F3 = ifelse.(t' .< 2.5, a, b)
    P3 = ifelse.(t .< 2.5, 1e6, 3e6)
    @test FUSE.nbi_power_weighted_fractions(t, P3, F3, 0.0, 5.0) ≈ (a .+ 3 .* b) ./ 4 rtol = 1e-2
end

@testset "d3d_nbi_power_weighted_fractions! reaches ActorSimpleNB" begin
    t = collect(range(0.0, 5.0, 501))
    file = joinpath(mktempdir(), "nbi_ods_0.h5")
    FUSE.HDF5.h5open(file, "w") do f
        f["nbi/time"] = t
        f["nbi/unit/0/name"] = "on"
        f["nbi/unit/0/power_launched/data"] = fill(2e6, length(t))
        f["nbi/unit/0/beam_power_fraction/data"] = repeat([0.6, 0.3, 0.1], 1, length(t))
        f["nbi/unit/1/name"] = "off"
        f["nbi/unit/1/power_launched/data"] = zeros(length(t))
        f["nbi/unit/1/beam_power_fraction/data"] = repeat([0.6, 0.3, 0.1], 1, length(t))
    end
    function ini_with_units(names)
        ini = FUSE.ParametersInits()
        ini.general.dd = FUSE.IMAS.dd()
        ini.ods.filename = file
        for name in names
            nbu = resize!(ini.general.dd.nbi.unit, length(ini.general.dd.nbi.unit) + 1)[end]
            nbu.name = name
            nbu.beam_power_fraction.time = [0.0]
            nbu.beam_power_fraction.data = reshape([0.8, 0.3, 0.2], :, 1)
        end
        return ini
    end
    # a unit with power in the window: its fractions are replaced and ActorSimpleNB is told to read them
    ini, act = ini_with_units(["on", "off"]), FUSE.ParametersActors()
    @test act.ActorSimpleNB.power_fractions === :beam_current_fraction
    @test FUSE.d3d_nbi_power_weighted_fractions!(ini, act, 1.0, 4.0) == 1
    @test act.ActorSimpleNB.power_fractions === :beam_power_fraction
    @test vec(ini.general.dd.nbi.unit[1].beam_power_fraction.data) ≈ [0.6, 0.3, 0.1]
    @test vec(ini.general.dd.nbi.unit[2].beam_power_fraction.data) ≈ [0.8, 0.3, 0.2]
    # nothing replaced: the actor keeps its setting
    ini, act = ini_with_units(["off"]), FUSE.ParametersActors()
    @test FUSE.d3d_nbi_power_weighted_fractions!(ini, act, 1.0, 4.0) == 0
    @test act.ActorSimpleNB.power_fractions === :beam_current_fraction
end
