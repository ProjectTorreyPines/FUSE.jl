import RABBIT
using Plots

#= =========== =#
#  ActorRABBIT  #
#= =========== =#
@actor_parameters_struct ActorRABBIT{T} begin
end

mutable struct ActorRABBIT{D,P} <: SingleAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorRABBIT{P}}
    rabbit_params::RABBIT.RabbitParams
end

function ActorRABBIT(dd::IMAS.DD, par::FUSEparameters__ActorRABBIT; kw...)
    logging_actor_init(ActorRABBIT)
    if eltype(dd) <: ForwardDiff.Dual
        throw(ArgumentError("ActorRABBIT does not support a Dual-typed dd: RABBIT is an external code that runs in Float64. Use ActorSources.nb_model = :NBsimple to propagate derivatives through the source."))
    end
    par = OverrideParameters(par; kw...)
    return ActorRABBIT(dd, par, RABBIT.RabbitParams())
end

"""
    ActorRABBIT(dd::IMAS.DD, act::ParametersAllActors; kw...)

Calculates neutral beam injection (NBI) heating, current drive, and fast ion physics
using the RABBIT code. RABBIT provides detailed modeling of beam-plasma
interactions including collisional processes, beam thermalization, and current drive.

The actor interfaces with the external RABBIT code to perform:
- Detailed beam ionization and thermalization calculations
- Power deposition to electrons and ions
- Current drive from beam-driven currents
- Toroidal momentum input from NBI
- Fast ion particle source generation

RABBIT is run at `dd.global_time` for the steady-state fast-ion distribution.

!!! note

    Requires RABBIT external code. Reads data from `dd.nbi`, `dd.pulse_schedule`, `dd.wall`,
    core profiles and equilibrium data, stores results in `dd.distributions`,
    `dd.distribution_sources` and `dd.core_sources`
"""
function ActorRABBIT(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorRABBIT(dd, act.ActorRABBIT; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function _step(actor::ActorRABBIT)
    dd = actor.dd
    for (ps, nbu) in zip(dd.pulse_schedule.nbi.unit, dd.nbi.unit)
        @ddtime(nbu.power_launched.data = max(0.0, @ddtime(ps.power.reference)))
    end
    RABBIT.run_rabbit(dd, actor.rabbit_params)
    return actor
end
