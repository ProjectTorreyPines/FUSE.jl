using FUSE
using Test

# an equilibrium + core_profiles dd with slices at 0.1:0.1:0.8 s; the `bad` equilibrium slices get a
# rectangular grid with no ψ, so flux_surfaces throws on them (the others have no profiles_2d and are skipped)
function dd_with_bad_eq(bad=Int[])
    dd = IMAS.dd()
    eq = dd.equilibrium
    eq.time = collect(0.1:0.1:0.8)
    eq.vacuum_toroidal_field.b0 = collect(1.0:8.0)
    resize!(eq.time_slice, length(eq.time))
    for (k, eqt) in enumerate(eq.time_slice)
        eqt.time = eq.time[k]
        if k in bad
            resize!(eqt.profiles_2d, 1)
            eqt.profiles_2d[1].grid_type.index = 1
        end
    end
    for t in eq.time
        resize!(dd.core_profiles.profiles_1d, t)
    end
    dd.core_profiles.time = eq.time
    return dd
end

@testset "droppable_time_slices" begin
    # runs at the ends and single ones in between are dropped
    @test FUSE.droppable_time_slices([1, 2, 5, 8], 8) == ([1, 2, 5, 8], nothing)
    # two in a row in between end the shot there
    @test FUSE.droppable_time_slices([1, 4, 5], 8) == ([1, 4, 5, 6, 7, 8], 4)
    @test_throws ErrorException FUSE.droppable_time_slices([2, 3], 8)
    @test_throws ErrorException FUSE.droppable_time_slices(1:8, 8)
end

@testset "flux_surfaces!" begin
    dd = dd_with_bad_eq([1, 2, 5, 8])
    # a failed slice's magnetic axis is cleared, so the next slice does not start its search there
    eqt5 = dd.equilibrium.time_slice[5]
    eqt5.global_quantities.magnetic_axis.r, eqt5.global_quantities.magnetic_axis.z = -1e70, 0.0
    bad_time_slices = FUSE.BadTimeSlices()
    FUSE.flux_surfaces!(dd, bad_time_slices)
    @test ismissing(eqt5.global_quantities.magnetic_axis, :r)
    @test dd.equilibrium.time ≈ [0.3, 0.4, 0.6, 0.7] && dd.core_profiles.time ≈ [0.3, 0.4, 0.6, 0.7]
    @test [x.time for x in bad_time_slices.records] ≈ [0.1, 0.2, 0.5, 0.8]
    @test all(x -> x.stage == "equilibrium flux surfaces", bad_time_slices.records)
    # off: IMAS.flux_surfaces as before, its threaded error (TaskFailedException) thrown
    @test_throws Exception FUSE.flux_surfaces!(dd_with_bad_eq([4, 5]), nothing)
end

@testset "init_dropping_bad_start!" begin
    ini = FUSE.ParametersInits()
    ini.general.dd = dd_with_bad_eq()
    ini.time.simulation_start = 0.2
    dd = IMAS.dd()
    setup() = (ini.time.simulation_start < 0.35 ? error("bad start") : (dd.global_time = ini.time.simulation_start))
    bad_time_slices = FUSE.BadTimeSlices()
    FUSE.init_dropping_bad_start!(setup, dd, ini, bad_time_slices)
    @test ini.time.simulation_start ≈ 0.4 && dd.global_time ≈ 0.4
    @test [x.time for x in bad_time_slices.records] ≈ [0.2, 0.3]
    @test ini.general.dd.equilibrium.time ≈ [0.1, 0.4, 0.5, 0.6, 0.7, 0.8]
    @test_throws ErrorException FUSE.init_dropping_bad_start!(() -> error("bad start"), IMAS.dd(), ini, nothing)
    # a prepare() failure is not the start slice's: thrown at once, nothing dropped
    bad_time_slices = FUSE.BadTimeSlices()
    @test_throws ErrorException FUSE.init_dropping_bad_start!(() -> nothing, IMAS.dd(), ini, bad_time_slices; prepare=() -> error("no data"))
    @test isempty(bad_time_slices.records)
    # an init() that fails while it has the start moved to a later time did not fail at the start:
    # thrown at once, start restored, nothing dropped
    ini.general.dd = dd_with_bad_eq()
    ini.time.simulation_start = 0.2
    later() = (ini.time.simulation_start = 0.6; error("bad slice at 0.6 s"))
    @test_throws ErrorException FUSE.init_dropping_bad_start!(later, IMAS.dd(), ini, bad_time_slices)
    @test ini.time.simulation_start == 0.2
    @test isempty(bad_time_slices.records)
    @test length(ini.general.dd.equilibrium.time) == 8
end

@testset "slice_failure" begin
    @test FUSE.slice_failure(ErrorException("no flux surfaces"))
    @test FUSE.slice_failure(BoundsError([1], 2))
    @test !FUSE.slice_failure(InterruptException())
    @test !FUSE.slice_failure(UndefVarError(:x))
    # bad data provokes a MethodError too: it drops the slice, with a warning
    @test FUSE.slice_failure(MethodError(+, (nothing, 1)))
    bad_time_slices = FUSE.BadTimeSlices()
    times = collect(0.1:0.1:0.8)
    @test (@test_logs (:warn, r"may be an error of the code") (:warn, r"dropped 1 of 8") FUSE.each_time_slice!(k -> k == 3 ? nothing + 1 : nothing, bad_time_slices, times, "stage")) == [3]
    @test [x.time for x in bad_time_slices.records] ≈ [0.3]
    # an error of the code on some slices is thrown, not recorded as bad slices
    bad_time_slices = FUSE.BadTimeSlices()
    @test_throws UndefVarError FUSE.each_time_slice!(k -> k == 3 ? throw(UndefVarError(:x)) : nothing, bad_time_slices, times, "stage")
    @test isempty(bad_time_slices.records)
    @test FUSE.each_time_slice!(k -> k == 3 ? error("bad data") : nothing, bad_time_slices, times, "stage") == [3]
    @test [x.time for x in bad_time_slices.records] ≈ [0.3]
    ini = FUSE.ParametersInits()
    ini.general.dd = dd_with_bad_eq()
    ini.time.simulation_start = 0.2
    @test_throws UndefVarError FUSE.init_dropping_bad_start!(() -> throw(UndefVarError(:x)), IMAS.dd(), ini, bad_time_slices)
    @test length(bad_time_slices.records) == 1 && length(ini.general.dd.equilibrium.time) == 8
end

@testset "d3d_efit_fallback_bad_slices!" begin
    fallback_bad = FUSE.BadTimeSlices()
    FUSE.record!(fallback_bad, 0.25, "equilibrium flux surfaces", ErrorException("no axis"), "dropped")
    FUSE.record!(fallback_bad, 0.65, "equilibrium flux surfaces", ErrorException("no axis"), "dropped")
    prov = Dict{String,Any}("primary_tree" => "EFIT02", "fallback_tree" => "EFIT01", "gaps" => [Dict("t_lo" => 0.2, "t_hi" => 0.4, "n_filled" => 1)])
    bad_time_slices = FUSE.BadTimeSlices()
    FUSE.d3d_efit_fallback_bad_slices!(bad_time_slices, fallback_bad, prov)
    @test [x.time for x in bad_time_slices.records] ≈ [0.25]
    @test bad_time_slices.records[1].stage == "EFIT01 fallback: equilibrium flux surfaces"
    # no gaps: the fallback replaced a primary tree with too few slices, every bad slice counts
    prov["gaps"] = []
    bad_time_slices = FUSE.BadTimeSlices()
    FUSE.d3d_efit_fallback_bad_slices!(bad_time_slices, fallback_bad, prov)
    @test [x.time for x in bad_time_slices.records] ≈ [0.25, 0.65]
end

@testset "bad_time_slices.json of a failed case" begin
    run(dir; kw...) = FUSE.run_postdictive_case!(IMAS.dd(), IMAS.dd(), :no_such_device, 0; savedir=dir, reconstruction=false, verbose=false, kw_case_parameters=Dict{Symbol,Any}(), kw...)
    mktempdir() do dir
        @test_throws Exception run(dir; drop_bad_time_slices=true)
        @test isfile(joinpath(dir, "bad_time_slices.json"))
    end
    mktempdir() do dir
        @test_throws Exception run(dir)
        @test !isfile(joinpath(dir, "bad_time_slices.json"))
    end
end

@testset "restore_equilibrium_slice!" begin
    # three slices that carry their own time, and an equilibrium.time that is one entry short:
    # the current slice can only be found through its own time
    dd = IMAS.dd()
    eq = dd.equilibrium
    for t in (0.1, 0.2, 0.3)
        dd.global_time = t
        eqt = resize!(eq.time_slice)
        eqt.global_quantities.ip = t * 1e6
    end
    eq.time = [0.1, 0.2]
    bkp = deepcopy(eq.time_slice[2])
    eqt = eq.time_slice[]
    eqt.global_quantities.beta_pol = 1.0 # a partially written solve
    FUSE.restore_equilibrium_slice!(dd, bkp)
    @test eq.time_slice[] === eqt
    @test eqt.time == 0.3
    @test eqt.global_quantities.ip == 0.2e6
    @test ismissing(eqt.global_quantities, :beta_pol)
end
