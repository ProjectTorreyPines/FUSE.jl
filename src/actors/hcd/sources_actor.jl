#= ======== =#
#  ActorSources  #
#= ======== =#
@actor_parameters_struct ActorSources{T} begin
    ec_model::Switch{Symbol} = Switch{Symbol}([:ECsimple, :TORBEAM, :replay, :none], "-", "EC source actor to run"; default=:ECsimple)
    ic_model::Switch{Symbol} = Switch{Symbol}([:ICsimple, :replay, :none], "-", "IC source actor to run"; default=:ICsimple)
    lh_model::Switch{Symbol} = Switch{Symbol}([:LHsimple, :replay, :none], "-", "LH source actor to run"; default=:LHsimple)
    nb_model::Switch{Symbol} = Switch{Symbol}([:NBsimple, :RABBIT, :replay, :none], "-", "NB source actor to run"; default=:NBsimple)
    pellet_model::Switch{Symbol} = Switch{Symbol}([:PLsimple, :PAM, :replay, :none], "-", "Pellet source actor to run"; default=:PLsimple)
    neutral_model::Switch{Symbol} = Switch{Symbol}([:NEUCG, :KN1Dlite, :replay, :none], "-", "Neutral gas fueling actor to run"; default=:NEUCG)
    modify_electron_density::Entry{Bool} = Entry{Bool}( "-", "Modify electron density"; default=false)
    fast_density_knee::Entry{T} = Entry{T}("-", "Soft cap of the fast ion density: unchanged below this fraction of its limit, saturating above (1.0: hard clamp); used wherever actors call `IMAS.intrinsic_sources!`"; default=1.0,
        check=x -> @assert x >= 0.0 "must be: fast_density_knee >= 0.0")
end

mutable struct ActorSources{D,P} <: CompoundAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorSources{P}}
    act::ParametersAllActors{P}
    ec_actor::Union{ActorSimpleEC{D,P},ActorTORBEAM{D,P},ActorReplay{D,P},ActorNoOperation{D,P}}
    ic_actor::Union{ActorSimpleIC{D,P},ActorReplay{D,P},ActorNoOperation{D,P}}
    lh_actor::Union{ActorSimpleLH{D,P},ActorReplay{D,P},ActorNoOperation{D,P}}
    nb_actor::Union{ActorSimpleNB{D,P},ActorRABBIT{D,P},ActorReplay{D,P},ActorNoOperation{D,P}}
    pellet_actor::Union{ActorSimplePL{D,P},ActorPAM{D,P},ActorReplay{D,P},ActorNoOperation{D,P}}
    neutral_actor::Union{ActorNeutralFueling{D,P},ActorKN1DLiteFueling{D,P},ActorReplay{D,P},ActorNoOperation{D,P}}
end

"""
    ActorSources(dd::IMAS.DD, act::ParametersAllActors; kw...)

Unified heating, current drive, and fueling system coordinator for all auxiliary power systems.

This compound actor orchestrates multiple heating and current drive subsystem actors through a
single interface, providing centralized control over all auxiliary power and particle sources.

Managed subsystems:
- **Electron Cyclotron (EC)**: ECsimple, TORBEAM, or replay modes
- **Ion Cyclotron (IC)**: ICsimple or replay modes
- **Lower Hybrid (LH)**: LHsimple or replay modes
- **Neutral Beam Injection (NB)**: NBsimple, RABBIT, or replay modes
- **Pellet fueling**: PLsimple, PAM, or replay modes
- **Neutral gas fueling**: NEUCG, KN1Dlite (kinetic, KN1DJl), or replay modes

Key features:
- Model selection switches for each subsystem (simple physics, advanced codes, replay, or off)
- Automatic hardware setup and validation (launcher/antenna count consistency)
- Sequential execution with proper dependencies (neutral fueling runs last)
- Centralized intrinsic source integration via IMAS.intrinsic_sources!()
- Unified replay capability for all subsystems

Execution order:
1. EC heating/current drive
2. IC heating
3. LH current drive
4. NB heating/current drive/momentum
5. Pellet particle sources
6. Neutral gas fueling (depends on energy confinement time from HCD)
7. Source integration and consistency checks

!!! note

    Reads from hardware descriptions (`dd.ec_launchers`, `dd.ic_antennas`, etc.) and
    pulse schedules (`dd.pulse_schedule`), and coordinates updates to `dd.core_sources`, `dd.waves`, etc.
"""
function ActorSources(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorSources(dd, act.ActorSources, act; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function ActorSources(dd::IMAS.DD, par::FUSEparameters__ActorSources, act::ParametersAllActors; kw...)
    logging_actor_init(ActorSources)
    par = OverrideParameters(par; kw...)

    noop = ActorNoOperation(dd, act.ActorNoOperation)
    actor = ActorSources(dd, par, act, noop, noop, noop, noop, noop, noop)

    @assert length(dd.pulse_schedule.ec.beam) == length(dd.ec_launchers.beam) "length(dd.pulse_schedule.ec.beam)=$(length(dd.pulse_schedule.ec.beam)) VS length(dd.ec_launchers.beam)=$(length(dd.ec_launchers.beam))"
    # fill missing EC launcher hardware details
    if par.ec_model in (:ECsimple, :TORBEAM)
        eqt = dd.equilibrium.time_slice[]
        for (k, ecb) in enumerate(dd.ec_launchers.beam)
            setup_ec(ecb, eqt, dd.wall, act.ActorSimpleEC.actuator[k])
        end
    end
    if par.ec_model == :ECsimple
        actor.ec_actor = ActorSimpleEC(dd, act.ActorSimpleEC)
    elseif par.ec_model == :TORBEAM
        actor.ec_actor = ActorTORBEAM(dd, act.ActorTORBEAM)
    elseif par.ec_model == :replay
        actor.ec_actor = ActorReplay(dd, act.ActorReplay, ActorSimpleEC(dd, act.ActorSimpleEC))
    end

    @assert length(dd.pulse_schedule.ic.antenna) == length(dd.ic_antennas.antenna) "length(dd.pulse_schedule.ic.antenna)=$(length(dd.pulse_schedule.ic.antenna)) VS length(dd.ic_antennas.antenna)=$(length(dd.ic_antennas.antenna))"
    if par.ic_model == :ICsimple
        actor.ic_actor = ActorSimpleIC(dd, act.ActorSimpleIC)
    elseif par.ic_model == :replay
        actor.ic_actor = ActorReplay(dd, act.ActorReplay, ActorSimpleIC(dd, act.ActorSimpleIC))
    end

    @assert length(dd.pulse_schedule.lh.antenna) == length(dd.lh_antennas.antenna) "length(dd.pulse_schedule.lh.antenna)=$(length(dd.pulse_schedule.lh.antenna)) VS length(dd.lh_antennas.antenna)=$(length(dd.lh_antennas.antenna))"
    if par.lh_model == :LHsimple
        actor.lh_actor = ActorSimpleLH(dd, act.ActorSimpleLH)
    elseif par.lh_model == :replay
        actor.lh_actor = ActorReplay(dd, act.ActorReplay, ActorSimpleLH(dd, act.ActorSimpleLH))
    end

    @assert length(dd.pulse_schedule.nbi.unit) == length(dd.nbi.unit) "length(dd.pulse_schedule.nbi.unit)=$(length(dd.pulse_schedule.nbi.unit)) VS length(dd.nbi.unit)=$(length(dd.nbi.unit))"
    if par.nb_model == :NBsimple
        actor.nb_actor = ActorSimpleNB(dd, act.ActorSimpleNB)
    elseif par.nb_model == :RABBIT
        actor.nb_actor = ActorRABBIT(dd, act.ActorRABBIT)
    elseif par.nb_model == :replay
        actor.nb_actor = ActorReplay(dd, act.ActorReplay, ActorSimpleNB(dd, act.ActorSimpleNB))
    end

    @assert length(dd.pulse_schedule.pellet.launcher) == length(dd.pellets.launcher) "length(dd.pulse_schedule.pellet.launcher)=$(length(dd.pulse_schedule.pellet.launcher)) VS length(dd.pellets.launcher)=$(length(dd.pellets.launcher))"
    if par.pellet_model == :PLsimple
        actor.pellet_actor = ActorSimplePL(dd, act.ActorSimplePL)
    elseif par.pellet_model == :PAM
        actor.pellet_actor = ActorPAM(dd, act.ActorPAM)
    elseif par.pellet_model == :replay
        actor.pellet_actor = ActorReplay(dd, act.ActorReplay, ActorSimplePL(dd, act.ActorSimplePL))
    end

    if par.neutral_model == :NEUCG
        actor.neutral_actor = ActorNeutralFueling(dd, act.ActorNeutralFueling)
    elseif par.neutral_model == :KN1Dlite
        actor.neutral_actor = ActorKN1DLiteFueling(dd, act.ActorKN1DLiteFueling)
    elseif par.neutral_model == :replay
        actor.neutral_actor = ActorReplay(dd, act.ActorReplay, ActorNeutralFueling(dd, act.ActorNeutralFueling))
    end

    return actor
end

"""
    _step(actor::ActorSources)

Runs through the selected source actor's step
"""
function _step(actor::ActorSources)
    dd = actor.dd

    if !isempty(dd.ec_launchers.beam)
        step(actor.ec_actor)
    end

    if !isempty(dd.ic_antennas.antenna)
        step(actor.ic_actor)
    end

    if !isempty(dd.lh_antennas.antenna)
        step(actor.lh_actor)
    end

    if !isempty(dd.nbi.unit)
        step(actor.nb_actor)
    end

    if !isempty(dd.pellets.launcher)
        step(actor.pellet_actor)
    end

    # neutral actor must be last since it relies on tau_e_thermal calculation, which depends on HCD sources
    step(actor.neutral_actor)

    # Call IMAS.intrinsic_sources!(dd) since most would expect sources to be consistent when coming out of this actor
    IMAS.intrinsic_sources!(dd; modify_electron_density=actor.par.modify_electron_density, actor.par.fast_density_knee)

    return actor
end

"""
    _finalize(actor::ActorSources)

Finalizes the selected CHD actor's finalize
"""
function _finalize(actor::ActorSources)
    dd = actor.dd

    if !isempty(dd.ec_launchers.beam)
        finalize(actor.ec_actor)
    end

    if !isempty(dd.ic_antennas.antenna)
        finalize(actor.ic_actor)
    end

    if !isempty(dd.lh_antennas.antenna)
        finalize(actor.lh_actor)
    end

    if !isempty(dd.nbi.unit)
        finalize(actor.nb_actor)
    end

    if !isempty(dd.pellets.launcher)
        finalize(actor.pellet_actor)
    end

    finalize(actor.neutral_actor)

    return actor
end

# ==========

function _step(replay_actor::ActorReplay, actor::ActorSimpleEC, replay_dd::IMAS.DD)
    IMAS.copy_timeslice!(actor.dd.ec_launcher, replay_dd.ec_launcher, actor.dd.global_time)
    copy_source_timeslice!(actor.dd, replay_dd, :ec)
    return replay_actor
end

function _step(replay_actor::ActorReplay, actor::ActorSimpleIC, replay_dd::IMAS.DD)
    IMAS.copy_timeslice!(actor.dd.ic_antenna, replay_dd.ic_antenna, actor.dd.global_time)
    copy_source_timeslice!(actor.dd, replay_dd, :ic)
    return replay_actor
end

function _step(replay_actor::ActorReplay, actor::ActorSimpleLH, replay_dd::IMAS.DD)
    IMAS.copy_timeslice!(actor.dd.lh_antenna, replay_dd.lh_antenna, actor.dd.global_time)
    copy_source_timeslice!(actor.dd, replay_dd, :lh)
    return replay_actor
end

function _step(replay_actor::ActorReplay, actor::ActorSimpleNB, replay_dd::IMAS.DD)
    IMAS.copy_timeslice!(actor.dd.nbi, replay_dd.nbi, actor.dd.global_time)
    copy_source_timeslice!(actor.dd, replay_dd, :nbi)
    return replay_actor
end

function _step(replay_actor::ActorReplay, actor::ActorSimplePL, replay_dd::IMAS.DD)
    IMAS.copy_timeslice!(actor.dd.pellet, replay_dd.pellet, actor.dd.global_time)
    copy_source_timeslice!(actor.dd, replay_dd, :pellet)
    return replay_actor
end

function _step(replay_actor::ActorReplay, actor::ActorNeutralFueling, replay_dd::IMAS.DD)
    copy_source_timeslice!(actor.dd, replay_dd, :gas_puff)
    return replay_actor
end

# ==========

function copy_source_timeslice!(dd::IMAS.DD, replay_dd::IMAS.DD, identifier::Symbol)
    for replay_source in findall(identifier, replay_dd.core_sources.source)
        source = resize!(dd.core_sources.source, :identifier, "identifier.name" => replay_source.name; wipe=false)
        IMAS.copy_timeslice!(source, replay_source, actor.dd.global_time)
    end
end
