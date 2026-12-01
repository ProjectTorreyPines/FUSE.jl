using FUSE
using Test

@testset "ActorDynamicPlasma.replay_before_sources" begin
    ini, act = FUSE.case_parameters(:ITER; init_from=:scalars)
    dd = IMAS.dd()
    FUSE.init(dd, ini, act)
    # replayed profiles: 20% hotter one step later
    δt = 0.1
    replay_dd = deepcopy(dd)
    IMAS.new_timeslice!(replay_dd.core_profiles, dd.global_time + δt)
    cp1d = replay_dd.core_profiles.profiles_1d[end]
    cp1d.electrons.temperature = 1.2 .* cp1d.electrons.temperature
    act.ActorReplay.replay_dd = replay_dd
    act.ActorCoreTransport.model = :replay
    # bootstrap source at the end of the step, relative to the bootstrap current of the profiles there
    function jbs_lag(replay_before_sources)
        dd1 = deepcopy(dd)
        FUSE.ActorDynamicPlasma(dd1, act; Δt=δt, Nt=1, replay_before_sources,
            evolve_current=false, evolve_equilibrium=false, evolve_pedestal=false, evolve_sawteeth=false)
        jbs = findfirst(:bootstrap_current, dd1.core_sources.source).profiles_1d[].j_parallel
        jbs_t = IMAS.Sauter_neo2021_bootstrap(dd1.equilibrium.time_slice[], dd1.core_profiles.profiles_1d[])
        return maximum(abs, jbs .- jbs_t) / maximum(abs, jbs_t)
    end
    @test jbs_lag(false) > 0.01
    @test jbs_lag(true) < 1e-6
end

@testset "ActorDynamicPlasma.current_after_sources" begin
    ini, act = FUSE.case_parameters(:ITER; init_from=:scalars)
    dd = IMAS.dd()
    FUSE.init(dd, ini, act)
    # replayed profiles: 20% hotter one step later
    δt = 0.1
    replay_dd = deepcopy(dd)
    IMAS.new_timeslice!(replay_dd.core_profiles, dd.global_time + δt)
    cp1d = replay_dd.core_profiles.profiles_1d[end]
    cp1d.electrons.temperature = 1.2 .* cp1d.electrons.temperature
    act.ActorReplay.replay_dd = replay_dd
    act.ActorCoreTransport.model = :replay
    kw = (Δt=δt, Nt=1, evolve_equilibrium=false, evolve_pedestal=false, evolve_sawteeth=false)
    # it needs the replay to run before the sources, and a current to evolve
    @test_throws AssertionError FUSE.ActorDynamicPlasma(deepcopy(dd), act; kw..., current_after_sources=true)
    @test_throws AssertionError FUSE.ActorDynamicPlasma(deepcopy(dd), act; kw..., replay_before_sources=true, current_after_sources=true, evolve_current=false)
    function run(current_after_sources)
        dd1 = deepcopy(dd)
        actor = FUSE.ActorDynamicPlasma(dd1, act; kw..., replay_before_sources=true, current_after_sources)
        return dd1, actor.actor_jt.jt_actor
    end
    dd0, _ = run(false)
    dd1, qed1 = run(true)
    cp0, cp1 = dd0.core_profiles.profiles_1d[], dd1.core_profiles.profiles_1d[]
    # the current is evolved once, over the whole step (not half of it as in phase 1 of the first step), from a state that is then released
    @test qed1.par.Δt ≈ δt
    @test qed1.QO_init === nothing
    # it reaches the requested plasma current, with a current profile that differs from the one evolved before the sources
    @test IMAS.Ip(cp1, dd1.equilibrium.time_slice[]) ≈ IMAS.get_from(dd1, Val(:ip), :pulse_schedule) rtol = 1e-3
    @test maximum(abs, cp1.j_total .- cp0.j_total) / maximum(abs, cp1.j_total) > 1e-3
end
