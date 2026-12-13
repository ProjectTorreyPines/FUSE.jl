#= ================== =#
#  ActorDynamicPlasma  #
#= ================== =#
@actor_parameters_struct ActorDynamicPlasma{T} begin
    Δt::Entry{Float64} = Entry{Float64}("s", "Evolve for Δt"; default=missing)
    Nt::Entry{Int} = Entry{Int}("-", "Number of time steps during evolution"; default=missing)
    evolve_transport::Entry{Bool} = Entry{Bool}("-", "Evolve the transport"; default=true)
    evolve_pedestal::Entry{Bool} = Entry{Bool}("-", "Evolve the pedestal"; default=true)
    evolve_sources::Entry{Bool} = Entry{Bool}("-", "Evolve the heating and current drive"; default=true)
    evolve_current::Entry{Bool} = Entry{Bool}("-", "Evolve the plasma current"; default=true)
    evolve_equilibrium::Entry{Bool} = Entry{Bool}("-", "Evolve the equilibrium"; default=true)
    evolve_pf_active::Entry{Bool} = Entry{Bool}("-", "Evolve the PF currents"; default=false)
    evolve_sawteeth::Entry{Bool} = Entry{Bool}("-", "Evolve current and sources with sawteeth"; default=true)
    ip_controller::Entry{Bool} = Entry{Bool}("-", "Use controller to change v_loop to match desired Ip"; default=false)
    time_derivatives_sources::Entry{Bool} = Entry{Bool}("-", "Include time-derivative sources"; default=true)
    replay_before_sources::Entry{Bool} =
        Entry{Bool}("-", "In phase 2, run pedestal and transport (e.g. the replay of measured profiles) before the sources, so the bootstrap current at t is computed from the profiles at t"; default=false)
    current_after_sources::Entry{Bool} =
        Entry{Bool}("-", "Evolve the current in phase 2 over the full step, after the sources (requires replay_before_sources and the QED current model), so j_total at t is driven by the profiles at t"; default=false)
    max_consecutive_substep_failures::Entry{Int} =
        Entry{Int}("-",
            "Abort after this many consecutive failures of the same substep. 1 = fail fast on the first failure (the pre-guard behaviour); 0 = never abort, survive any number. " *
            "Missing resolves to 10 when ActorZMQ is enabled, 2 when dropping bad time slices (`bad_time_slices`: a single failed step is survived, two in a row end the run) and 1 otherwise: " *
            "the failures are counted per substep, so different substeps failing in turn do not add up. " *
            "a coupled run has to ride out a non-reproducible partner, a standalone study should still fail loudly.";
            default=missing)
    #== display and debugging parameters ==#
    verbose::Entry{Bool} = act_common_parameters(; verbose=false)
end

mutable struct ActorDynamicPlasma{D,P} <: CompoundAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorDynamicPlasma{P}}
    act::ParametersAllActors{P}
    actor_tr::ActorCoreTransport{D,P}
    actor_ped::ActorPedestal{D,P}
    actor_src::ActorSources{D,P}
    actor_jt::ActorCurrent{D,P}
    actor_eq::ActorEquilibrium{D,P}
    actor_pf::ActorPFactive{D,P}
    actor_saw::ActorSawteethSource{D,P}
    actor_zmq::ActorZMQ{D,P}
    actor_publish::ActorZMQPublish{D,P}
    substep_failures::Dict{Symbol,Int}       # total guarded-substep failures, by substep
    substep_consecutive::Dict{Symbol,Int}    # current consecutive-failure streak, by substep
    bad_time_slices::Union{Nothing,BadTimeSlices}  # where survived and fatal substep failures are recorded
end

"""
    ActorDynamicPlasma(dd::IMAS.DD, act::ParametersAllActors; kw...)

Evolves plasma profiles forward in time using coupled physics models.

This compound actor advances the plasma state through time by coordinating multiple
physics models with proper temporal splitting and time step management. It handles
the complex coupling between transport, current evolution, heating, equilibrium,
and magnetic control systems.

Time integration strategy:

  - Uses second-order accurate time-stepping with sub-cycling
  - Splits fast (equilibrium, PF) and slow (transport, pedestal) physics appropriately
  - Handles time-dependent boundary conditions from pulse schedule
  - Supports plasma current control via feedback systems

Evolution workflow (each time step):

 1. **Phase 1**: Current evolution and heating sources (δt steps)
 2. **Phase 2**: Pedestal and transport evolution (δt steps)
 3. **Both phases**: Sawteeth, equilibrium, and PF control (δt/2 sub-steps)

Sources are computed before pedestal and transport, so in phase 2 the bootstrap current is computed from the
previous step's profiles. With `replay_before_sources` pedestal and transport run first, so (e.g. when replaying
measured profiles) the bootstrap at t uses the profiles at t. With `current_after_sources` the current evolution
moves from phase 1 to the end of phase 2, over the full step, so j_total and q at t are driven by the same profiles.

Key features:

  - Configurable evolution of individual physics components
  - Optional plasma current feedback control via loop voltage
  - Time derivative sources for energy and particle balance
  - Progress tracking and convergence monitoring
  - Automatic cleanup of post-simulation time data

Physics models coordinated:

  - **ActorCurrent**: Current density diffusion and resistive evolution
  - **ActorSources**: Time-dependent heating and current drive
  - **ActorPedestal**: Pedestal evolution and L-H transitions
  - **ActorCoreTransport**: Transport flux evolution
  - **ActorSawteethSource**: Sawtooth instability cycling
  - **ActorEquilibrium**: MHD equilibrium with evolving profiles
  - **ActorPFactive**: PF coil current control for plasma shape

Control options:

  - `ip_controller`: Feedback control of plasma current via loop voltage
  - Individual physics component enable/disable switches
  - Configurable time step size and number of steps
"""
function ActorDynamicPlasma(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorDynamicPlasma(dd, act.ActorDynamicPlasma, act; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function ActorDynamicPlasma(dd::IMAS.DD, par::FUSEparameters__ActorDynamicPlasma, act::ParametersAllActors;
    bad_time_slices::Union{Nothing,BadTimeSlices}=nothing, kw...)
    logging_actor_init(ActorDynamicPlasma)
    par = OverrideParameters(par; kw...)

    actor_tr = ActorCoreTransport(dd, act.ActorCoreTransport, act)

    if act.ActorCoreTransport.model == :FluxMatcher && act.ActorFluxMatcher.relax != 1.0
        @info "ActorDynamicPlasma: Setting ActorFluxMatcher.relax = 1.0 (was $(act.ActorFluxMatcher.relax))"
        actor_tr.tr_actor.par.relax = 1.0
    end

    # allows users to hardwire `rho_nml` and `rho_ped` (same logic here as in ActorStationaryPlasma)
    if act.ActorCoreTransport.model == :FluxMatcher && ismissing(act.ActorPedestal, :rho_nml)
        rho_nml = actor_tr.tr_actor.par.rho_transport[end-1]
    elseif ismissing(act.ActorPedestal, :rho_nml)
        rho_nml = act.ActorFluxMatcher.rho_transport[end-1]
    else
        rho_nml = act.ActorPedestal.rho_nml
    end
    if act.ActorCoreTransport.model == :FluxMatcher && ismissing(act.ActorPedestal, :rho_ped)
        rho_ped = actor_tr.tr_actor.par.rho_transport[end]
    elseif ismissing(act.ActorPedestal, :rho_ped)
        rho_ped = act.ActorFluxMatcher.rho_transport[end]
    else
        rho_ped = act.ActorPedestal.rho_ped
    end
    ne_from = ismissing(act.ActorPedestal, :ne_from) ? :pulse_schedule : act.ActorPedestal.ne_from
    actor_ped = ActorPedestal(
        dd,
        act.ActorPedestal,
        act;
        ip_from=:pulse_schedule,
        βn_from=:core_profiles,
        ne_from,
        zeff_from=:pulse_schedule,
        rho_nml,
        rho_ped)

    actor_src = ActorSources(dd, act.ActorSources, act)

    # Enforce ActorCurrent.model = :QED if evolving sawteeth
    if par.evolve_sawteeth && act.ActorCurrent.model != :QED
        @info "ActorDynamicPlasma: Setting ActorCurrent.model = :QED (was $(act.ActorCurrent.model)) because evolve_sawteeth = true"
        actor_jt = ActorCurrent(dd, act.ActorCurrent, act; ip_from=:pulse_schedule, vloop_from=:pulse_schedule, model=:QED)
    else
        actor_jt = ActorCurrent(dd, act.ActorCurrent, act; ip_from=:pulse_schedule, vloop_from=:pulse_schedule)
    end

    # Enforce ActorQED.qmin_desired = 0.0 if NOT evolving sawteeth with QED
    if actor_jt.par.model == :QED
        if par.evolve_sawteeth && act.ActorQED.qmin_desired <= 0.0
            @info "ActorDynamicPlasma: Setting ActorQED.qmin_desired = 1.0 (was $(act.ActorQED.qmin_desired)) because evolve_sawteeth = true"
            actor_jt.jt_actor.par.qmin_desired = 1.0
        elseif !par.evolve_sawteeth && act.ActorQED.qmin_desired > 0.0
            @info "ActorDynamicPlasma: Setting ActorQED.qmin_desired = 0.0 (was $(act.ActorQED.qmin_desired)) because evolve_sawteeth = false"
            actor_jt.jt_actor.par.qmin_desired = 0.0
        end
    end

    actor_eq = ActorEquilibrium(dd, act.ActorEquilibrium, act; ip_from=:pulse_schedule)

    actor_pf = ActorPFactive(dd, act.ActorPFactive)

    qmin_saw = act.ActorSawteethSource.qmin_desired
    if actor_jt.jt_actor isa ActorQED
        qmin_qed = actor_jt.jt_actor.par.qmin_desired
        if qmin_saw != qmin_qed
            @info "ActorDynamicPlasma: Setting ActorSawteethSource.qmin_desired = ActorQED.qmin_desired = $(qmin_qed) (was $(qmin_saw))"
            qmin_saw = actor_jt.jt_actor.par.qmin_desired
        end
    end
    actor_saw = ActorSawteethSource(dd, act.ActorSawteethSource; period=max(par.Δt / par.Nt, act.ActorSawteethSource.period), qmin_desired=qmin_saw)

    actor_zmq = ActorZMQ(dd, act)

    if par.current_after_sources
        @assert par.replay_before_sources "ActorDynamicPlasma: current_after_sources requires replay_before_sources"
        @assert par.evolve_current && actor_jt.jt_actor isa ActorQED "ActorDynamicPlasma: current_after_sources requires evolve_current with ActorCurrent.model = :QED"
    end

    actor_publish = ActorZMQPublish(dd, act)

    return ActorDynamicPlasma(dd, par, act, actor_tr, actor_ped, actor_src, actor_jt, actor_eq, actor_pf, actor_saw, actor_zmq, actor_publish,
        Dict{Symbol,Int}(), Dict{Symbol,Int}(), bad_time_slices)
end

function _step(actor::ActorDynamicPlasma)
    dd = actor.dd
    par = actor.par
    Nt = par.Nt

    t0 = prepare_dynamic_step!(actor)
    t1 = t0 + par.Δt

    substeps_per_2loop = 11
    par.verbose && ProgressMeter.ijulia_behavior(:clear)
    prog = ProgressMeter.Progress(Nt * substeps_per_2loop; dt=0.0, showspeed=true, enabled=par.verbose)
    old_logging = actor_logging(dd, false)

    try
        for kk in 1:(2 * Nt)
            phase = mod(kk + 1, 2) + 1
            progr = (prog, t0, t1, phase)
            dynamic_step!(actor, kk, t0; progr)
            # # Stop early if GSLite signaled end of simulation (uncomment when done signal is confirmed)
            # if actor.actor_zmq.par.enabled && !actor.actor_zmq.is_connected
            #     @info "ActorDynamicPlasma: GSLite signaled end of simulation, stopping early at t=$(dd.global_time) s"
            #     break
            # end
        end

    catch e
        @warn "ActorDynamicPlasma failed at $(dd.global_time) [s], trimming the last time slice which might be in a corrupted state"
        IMAS.trim_time!(dd, (-Inf, dd.global_time - 1E-6))
        rethrow(e)
    finally
        actor_logging(dd, old_logging)
        disconnect!(actor.actor_zmq)
        disconnect!(actor.actor_publish)
        report_substep_failures(actor)
    end

    return actor
end

"""
    prepare_dynamic_step!(actor::ActorDynamicPlasma) -> t0::Float64

Prepare actor for manual time stepping. Call once before `dynamic_step!`.

Trims future time data and returns `t0` (the current `dd.global_time`).
Pass this `t0` value to subsequent `dynamic_step!` calls.
"""
function prepare_dynamic_step!(actor::ActorDynamicPlasma)
    t0 = actor.dd.global_time
    IMAS.trim_time!(actor.dd, (-Inf, t0); trim_pulse_schedule=false)
    return t0
end

"""
    dynamic_step!(actor::ActorDynamicPlasma, kk::Int, t0::Float64; progr=nothing)

Execute a single half-step iteration of the dynamic plasma evolution.

# Arguments
- `actor`: The initialized ActorDynamicPlasma
- `kk`: Iteration index (1-based), from 1 to `2 * par.Nt`
- `t0`: Start time returned by `prepare_dynamic_step!(actor)`

# Notes
- Phase is computed as `mod(kk + 1, 2) + 1` (1 for odd kk, 2 for even)
- Phase 1 (odd kk): evolves j_ohmic
- Phase 2 (even kk): runs pedestal, transport, time derivative sources
- Both phases: runs sawteeth, equilibrium, PF active, and sources
- `replay_before_sources`: phase 2 runs pedestal and transport before the sources; `current_after_sources`: j_ohmic
  evolves in phase 2 over δt, after the sources, instead of in phase 1

# Example
```julia
actor = ActorDynamicPlasma(dd, act.ActorDynamicPlasma, act)
t0 = prepare_dynamic_step!(actor)

Nt = actor.par.Nt
for kk in 1:(2*Nt)
    dynamic_step!(actor, kk, t0)
    # inspect dd state here if debugging
end
finalize(actor)
```
"""
# Coupled-robustness fault boundary: run one physics substep; if it throws,
# restore the core_profiles + equilibrium time slices and continue (the
# plasma holds for this substep, the next exchange retries). The PCS side is
# non-reproducible run-to-run, so FUSE must survive every trajectory —
# site-specific guards cannot enumerate all cold/low-power failure modes
# (observed: critical_energy DomainError, TGLFNN P_PRIME_LOC, solver ldiv!
# MethodError, interp1d "x must be sorted", manion_scale assertion).
#
# Surviving is not the same as being right: a skipped substep advances time
# without applying its operator, so the trajectory silently stops solving the
# equations it claims to. Failures are therefore counted per substep, a streak
# of `par.max_consecutive_substep_failures` in the same substep aborts the run,
# and `report_substep_failures` prints the tally at the end so a completed run
# cannot hide them. Set the parameter to 0 to never abort.

"""
    effective_substep_failure_limit(actor::ActorDynamicPlasma)

How many consecutive failures of one substep to tolerate before aborting.

Left unset, this resolves differently depending on who is driving: a coupled run
is talking to a partner that is not reproducible run-to-run, so it has to ride
out transients (10); a study dropping bad time slices survives a single failed
step and ends the run at two in a row (2); a standalone study otherwise has no
such excuse and should fail on the first failure the way it did before the
guards existed (1). Set the parameter explicitly to override, 0 to never abort.
"""
function effective_substep_failure_limit(actor::ActorDynamicPlasma)
    par = actor.par
    ismissing(par, :max_consecutive_substep_failures) || return par.max_consecutive_substep_failures
    actor.actor_zmq.par.enabled && return 10
    return actor.bad_time_slices === nothing ? 1 : 2
end

"Is this substep enabled? A disabled substep is a no-op and needs no guard or snapshot."
function substep_enabled(par, v::Val)
    name = first(typeof(v).parameters)
    name === :run_transport && return par.evolve_transport
    name === :run_pedestal && return par.evolve_pedestal
    name === :run_sources && return par.evolve_sources
    name === :evolve_j_ohmic && return par.evolve_current
    name === :run_equilibrium && return par.evolve_equilibrium
    name === :run_pf_active && return par.evolve_pf_active
    name === :run_sawteeth && return par.evolve_sawteeth
    return true
end

function guarded_substep(actor::ActorDynamicPlasma, v::Val, δt::Float64; progr=nothing, kw...)
    dd = actor.dd
    par = actor.par
    name = first(typeof(v).parameters)

    # a disabled substep cannot fail: skip the snapshot rather than paying for it
    if !substep_enabled(par, v)
        substep(actor, v, δt; progr, kw...)
        return actor
    end

    cp1d_bkp = deepcopy(dd.core_profiles.profiles_1d[])
    eqt_bkp = deepcopy(dd.equilibrium.time_slice[])
    try
        substep(actor, v, δt; progr, kw...)
        actor.substep_consecutive[name] = 0
    catch e
        isa(e, InterruptException) && rethrow(e)
        # dropping bad time slices excuses a step the data made fail, not an error of the code
        (actor.bad_time_slices === nothing || slice_failure(e)) || rethrow(e)
        actor.substep_failures[name] = get(actor.substep_failures, name, 0) + 1
        streak = get(actor.substep_consecutive, name, 0) + 1
        actor.substep_consecutive[name] = streak
        limit = effective_substep_failure_limit(actor)
        if limit > 0 && streak >= limit
            if limit == 1
                @error "ActorDynamicPlasma: substep $(name) failed at t=$(dd.global_time) s — aborting (max_consecutive_substep_failures = 1). Set it higher to let the run continue on restored profiles."
            else
                @error "ActorDynamicPlasma: substep $(name) failed $(streak) times in a row at t=$(dd.global_time) s — aborting rather than continuing on a trajectory that is no longer solving the equations"
            end
            actor.bad_time_slices === nothing || record!(actor.bad_time_slices, dd.global_time, "run: $name", e, "run ended here")
            rethrow(e)
        end
        actor.bad_time_slices === nothing || record!(actor.bad_time_slices, dd.global_time, "run: $name", e, "substep skipped, profiles restored")
        @warn "ActorDynamicPlasma: substep $(name) failed ($(sprint(showerror, e))) — restoring profiles/equilibrium and continuing [$(streak) in a row, $(actor.substep_failures[name]) total]" maxlog = 20
        empty!(dd.core_profiles.profiles_1d[])
        IMAS.fill!(dd.core_profiles.profiles_1d[], cp1d_bkp)
        empty!(dd.equilibrium.time_slice[])
        IMAS.fill!(dd.equilibrium.time_slice[], eqt_bkp)
    end
    return actor
end

"""
    report_substep_failures(actor::ActorDynamicPlasma)

Print the guarded-substep failure tally. Called at the end of every run so a
run that survived by skipping physics says so, instead of reporting success.
`@warn maxlog` hides repeats, this does not.
"""
function report_substep_failures(actor::ActorDynamicPlasma)
    counts = copy(actor.substep_failures)

    # the flux matcher soft-fails inside run_transport without throwing, so it
    # never reaches the guard above: fold its own tally in here
    tr = actor.actor_tr
    if hasfield(typeof(tr), :tr_actor) && hasfield(typeof(tr.tr_actor), :soft_failures)
        for (k, v) in tr.tr_actor.soft_failures
            counts[Symbol("flux_matcher.", k)] = v
        end
    end

    isempty(counts) && return nothing
    total = sum(values(counts))
    lines = join(("  $(k): $(v)" for (k, v) in sort!(collect(counts); by=x -> -x[2])), "\n")
    @warn "ActorDynamicPlasma: $(total) step(s) fell back instead of solving; those operators did not advance their physics\n$(lines)"
    return nothing
end

function dynamic_step!(actor::ActorDynamicPlasma, kk::Int, t0::Float64; progr=nothing)
    dd = actor.dd
    par = actor.par

    Δt = par.Δt
    Nt = par.Nt
    δt = Δt / Nt

    # Compute target time for this step
    time0 = t0 + kk * (δt / 2)
    phase = mod(kk + 1, 2) + 1  # 1 for odd kk, 2 for even kk

    # Prepare time dependent arrays of structures
    # NOTE: dd.core_profiles is different because it is updated
    # by actor_jt at the 1/2 steps, but also
    # by actor_tr and actor_ped at the 1/2 steps.
    # For dd.core_profiles we thus create a new time slice
    # at the 1/2 steps which is then retimed at the 2/2 steps.
    dd.global_time = time0  # this is the --end-- time, the one we are working on
    substep(actor, Val(:time_advance), δt / 2; progr, retime_core_profiles=(phase == 2))

    # ZMQ: receive data from GSLite at Phase 1 start
    if phase == 1
        receive!(actor.actor_zmq)
    end

    if phase == 2 && par.replay_before_sources
        guarded_substep(actor, Val(:run_pedestal), δt; progr)
        guarded_substep(actor, Val(:run_transport), δt; progr)
        qed = par.current_after_sources ? actor.actor_jt.jt_actor : nothing
        try
            # the current diffuses over [t-δt, t] from the state before the sources at t
            qed === nothing || (qed.QO_init = qed_initial_state(qed))
            guarded_substep(actor, Val(:run_sources), δt / 2; progr)
            guarded_substep(actor, Val(:run_sawteeth), δt / 2; progr)
            qed === nothing || guarded_substep(actor, Val(:evolve_j_ohmic), δt; progr)
        finally
            qed === nothing || (qed.QO_init = nothing)
        end
    else
        guarded_substep(actor, Val(:run_sources), δt / 2; progr)

        # apply sawteeth to sources after sources have been recomputed
        guarded_substep(actor, Val(:run_sawteeth), δt / 2; progr)

        if phase == 1
            par.current_after_sources || guarded_substep(actor, Val(:evolve_j_ohmic), kk == 1 ? δt / 2 : δt; progr)
        else
            guarded_substep(actor, Val(:run_pedestal), kk == 1 ? δt / 2 : δt; progr)
            guarded_substep(actor, Val(:run_transport), kk == 1 ? δt / 2 : δt; progr)
        end
    end

    # sync core_profiles/core_sources/core_transport grids to the equilibrium used in core_profiles,
    # so that new_timeslice! in the next step copies consistent (not stale) grid values
    latest_equilibrium_grids!(actor.dd)

    guarded_substep(actor, Val(:run_equilibrium), δt / 2; progr)
    guarded_substep(actor, Val(:run_pf_active), δt / 2; progr)

    # ZMQ: send results to GSLite at Phase 2 end, then publish the step's dd
    if phase == 2
        send!(actor.actor_zmq)
        publish!(actor.actor_publish)
    end

    return actor
end

function substep(
    actor::ActorDynamicPlasma,
    ::Val{:time_advance},
    δt::Float64;
    progr=nothing,
    retime_equilibrium::Bool=false,
    retime_core_sources::Bool=false,
    retime_core_profiles::Bool=false
)
    # time_advance
    dd = actor.dd
    if retime_equilibrium
        IMAS.retime!(dd.equilibrium)
    else
        IMAS.new_timeslice!(dd.equilibrium)
    end
    if retime_core_sources
        IMAS.retime!(dd.core_sources)
    else
        IMAS.new_timeslice!(dd.core_sources)
    end
    if retime_core_profiles
        IMAS.retime!(dd.core_profiles)
    else
        IMAS.new_timeslice!(dd.core_profiles)
    end
end

function substep(actor::ActorDynamicPlasma, ::Val{:evolve_j_ohmic}, δt::Float64; progr=nothing, kw...)
    par = actor.par
    # evolve j_ohmic
    if progr !== nothing
        prog, t0, t1, phase = progr
        ProgressMeter.next!(prog; showvalues=progress_ActorDynamicPlasma(t0, t1, actor.actor_jt, phase))
    end
    if par.evolve_current
        if actor.actor_jt.par.model == :QED
            if par.ip_controller
                # take vloop from controller
                actor.actor_jt.jt_actor.par.solve_for = :vloop
                actor.actor_jt.jt_actor.par.vloop_from = :controllers__ip
            else
                actor.actor_jt.jt_actor.par.solve_for = :ip
                actor.actor_jt.jt_actor.par.ip_from = :pulse_schedule
            end
            actor.actor_jt.jt_actor.par.Δt = δt
        end
        finalize(step(actor.actor_jt))
    end
end

function substep(actor::ActorDynamicPlasma, ::Val{:run_pedestal}, δt::Float64; progr=nothing, kw...)
    par = actor.par
    # run pedestal actor
    if progr !== nothing
        prog, t0, t1, phase = progr
        ProgressMeter.next!(prog; showvalues=progress_ActorDynamicPlasma(t0, t1, actor.actor_ped, phase))
    end
    if par.evolve_pedestal
        finalize(step(actor.actor_ped))
    end
end

function substep(actor::ActorDynamicPlasma, ::Val{:run_transport}, δt::Float64; progr=nothing, kw...)
    par = actor.par
    # run transport actor
    if progr !== nothing
        prog, t0, t1, phase = progr
        ProgressMeter.next!(prog; showvalues=progress_ActorDynamicPlasma(t0, t1, actor.actor_tr, phase))
    end
    if par.evolve_transport
        if actor.actor_tr.par.model == :FluxMatcher
            if par.time_derivatives_sources
                actor.actor_tr.tr_actor.par.Δt = δt
            else
                actor.actor_tr.tr_actor.par.Δt = Inf
            end
        end
        finalize(step(actor.actor_tr))
    end
end

function substep(actor::ActorDynamicPlasma, ::Val{:run_equilibrium}, δt::Float64; progr=nothing, kw...)
    par = actor.par
    # run equilibrium actor
    if progr !== nothing
        prog, t0, t1, phase = progr
        ProgressMeter.next!(prog; showvalues=progress_ActorDynamicPlasma(t0, t1, actor.actor_eq, phase))
    end
    if par.evolve_equilibrium
        finalize(step(actor.actor_eq))
    end
end

function substep(actor::ActorDynamicPlasma, ::Val{:run_sources}, δt::Float64; progr=nothing, kw...)
    par = actor.par
    # run sources actor
    if progr !== nothing
        prog, t0, t1, phase = progr
        ProgressMeter.next!(prog; showvalues=progress_ActorDynamicPlasma(t0, t1, actor.actor_src, phase))
    end
    if par.evolve_sources
        finalize(step(actor.actor_src))
    end
end

function substep(actor::ActorDynamicPlasma, ::Val{:run_sawteeth}, δt::Float64; progr=nothing, kw...)
    # run sawteeth actor
    if progr !== nothing
        prog, t0, t1, phase = progr
        ProgressMeter.next!(prog; showvalues=progress_ActorDynamicPlasma(t0, t1, actor.actor_saw, phase))
    end
    if actor.par.evolve_sawteeth
        finalize(step(actor.actor_saw))
    end
end

function substep(actor::ActorDynamicPlasma, ::Val{:run_pf_active}, δt::Float64; progr=nothing, kw...)
    par = actor.par
    # run pf_active actor
    if progr !== nothing
        prog, t0, t1, phase = progr
        ProgressMeter.next!(prog; showvalues=progress_ActorDynamicPlasma(t0, t1, actor.actor_pf, phase))
    end
    if par.evolve_pf_active
        finalize(step(actor.actor_pf))
    end
end

function progress_ActorDynamicPlasma(t0::Float64, t1::Float64, actor::AbstractActor, phase::Int)
    dd = actor.dd
    # display-only: never let a transiently inconsistent dd kill the run
    # (observed: get_from(:ip) cubic-interp length assertion right after an
    # equilibrium-slice restore on a GSLite-coupled shot)
    try
        cp1d = dd.core_profiles.profiles_1d[]
        return (
            ("    start time", t0),
            ("      end time", t1),
            ("          time", dd.global_time),
            ("         stage", "$(name(actor)) ($phase/2)"),
            ("       Ip [MA]", IMAS.get_from(dd, Val(:ip), :core_profiles) / 1E6),
            ("     Ti0 [keV]", cp1d.t_i_average[1] / 1E3),
            ("     Te0 [keV]", cp1d.electrons.temperature[1] / 1E3),
            ("ne0 [10²⁰ m⁻³]", cp1d.electrons.density_thermal[1] / 1E20),
            ("     max(zeff)", maximum(cp1d.zeff)),
            ("   ω0 [krad/s]", cp1d.rotation_frequency_tor_sonic[1] / 1E3)
        )
    catch e
        isa(e, InterruptException) && rethrow(e)
        return (
            ("    start time", t0),
            ("      end time", t1),
            ("          time", dd.global_time),
            ("         stage", "$(name(actor)) ($phase/2)"),
        )
    end
end

"""
    plot_plasma_overview(dd::IMAS.DD, time0::Float64)

Plot layout useful to get an overview of a (time dependent) plasma simulation.

Animation in time gets typically done this way:

    #a = @animate for k in 1:length(dd.core_profiles.time)
    @manipulate for k in 1:length(dd.core_profiles.time)
        time0 = dd.core_profiles.time[k]
        FUSE.plot_plasma_overview(dd, time0)
        #savefig("frame_\$(lpad(k-1, 4, '0')).png")
    end
    g = gif(a, "ITER_time_dep.gif", fps=24)
    display(g)

Inclusinon in BEAMER presentation can then be done with:

    \\animategraphics[loop,autoplay,controls,poster=0,width=\\linewidth]{24}{frame_}{0000}{0120}
"""
function plot_plasma_overview(dd::IMAS.DD, time0::Float64=dd.global_time;
    min_power::Float64=0.0,
    aggregate_radiation::Bool=true,
    aggregate_hcd::Bool=true,
    rotation_quantity::Symbol=:sonic,
    dd1::Union{Nothing,IMAS.DD}=nothing,
    size=(1800, 1000),
    kw...)

    GC.safepoint()
    old_gc = GC.enable(false)

    try
        cp1d = dd.core_profiles.profiles_1d[time0]

        # equilibrium cx
        plot_eq_cx = plot()
        if !isempty(dd.build.layer)
            plot!(dd.build; time0, legend=false, equilibrium=false, pf_active=false, label="")
        end
        if dd1 !== nothing
            plot!(dd1.equilibrium.time_slice[time0]; cx=true, color=:black)
        end
        if dd !== dd1
            plot!(dd.equilibrium.time_slice[time0]; cx=true)
        end
        plot!(dd.pf_active; time0, colorbar=nothing)
        plot!(dd.pulse_schedule.position_control, nothing; time0, color=:red)
        out = convex_outline(dd.pf_active.coil)
        if !isempty(out.r)
            plot!(; xlim=[0.0, maximum(out.r)], ylim=extrema(out.z))
        end
        for cw in dd.waves.coherent_wave
            if !isempty(cw.beam_tracing) && time0 >= cw.beam_tracing[1].time
                plot!(cw.beam_tracing[time0]; time0, alpha=0.5, label="")
            end
        end
        plot!(; title="Time = $(@sprintf("%.4f", time0)) [s]", ylabel="", xlabel="")

        # equilibrium top view
        plot_eq_top = plot(; framestyle=:origin, guidefontalign=:bottom)
        plot!(dd.equilibrium.time_slice[time0]; cx=true, top=true)
        for cw in dd.waves.coherent_wave
            if !isempty(cw.beam_tracing) && time0 >= cw.beam_tracing[1].time
                plot!(cw.beam_tracing[time0]; alpha=0.5, top=true)
            end
        end
        if !isempty(dd.wall)
            plot!(dd.wall; top=true)
        end
        plot!(; ylabel="", xlabel="")

        # Ip and Vloop
        plot_ip = plot(; title="Ip [MA] - Vloop [V]")
        if dd1 === nothing
            if !ismissing(dd.pulse_schedule.flux_control, :time)
                plot!(dd.pulse_schedule.flux_control.time,
                    dd.pulse_schedule.flux_control.i_plasma.reference / 1E6;
                    seriestype=:time,
                    color=:black,
                    label="Ip reference [MA]",
                    lw=2.0,
                    ls=:dash,
                    legend_position=:left,
                    background_color_legend=Plots.Colors.RGBA(1.0, 1.0, 1.0, 0.6),
                    legend_foreground_color=:transparent
                )
            end
        else
            plot!(
                dd1.core_profiles.time,
                dd1.core_profiles.global_quantities.ip / 1E6;
                ylim=extrema(dd1.core_profiles.global_quantities.ip / 1E6),
                seriestype=:time,
                color=:black,
                primary=false
            )
        end
        plot!(
            dd.core_profiles.time,
            dd.core_profiles.global_quantities.ip / 1E6;
            ylim=extrema(dd.core_profiles.global_quantities.ip / 1E6),
            seriestype=:time,
            color=:blue,
            label="Ip  [MA]",
            lw=2.0
        )
        # plot!(
        #     dd.equilibrium.time,
        #     [eqt.global_quantities.ip for eqt in dd.equilibrium.time_slice] / 1E6;
        #     ylim=extrema([eqt.global_quantities.ip for eqt in dd.equilibrium.time_slice]/ 1E6),
        #     seriestype=:time,
        #     color=:magenta,
        #     label="Ip  [MA]",
        #     lw=2.0
        # )
        plot!([NaN], [NaN]; color=:red, label="Vloop [V]", lw=2.0)
        vline!([time0]; label="", color=:gray)
        #plot_vloop = plot!(twinx())[2]

        tx = twinx()
        # if dd1 !== nothing
        #     time, data = IMAS.vloop_time(dd1.core_profiles, dd1.equilibrium; method=:area)
        #     plot!(
        #         tx,
        #         time,
        #         data;
        #         seriestype=:time,
        #         color=:black,
        #         label="",
        #         lw=2.0
        #     )
        # end
        if IMAS.controller(dd.controllers, "ip") !== nothing
            time, data = IMAS.vloop_time(dd.controllers)
        else
            time, data = IMAS.vloop_time(dd.core_profiles, dd.equilibrium; method=:area)
        end
        plot!(
            tx,
            time,
            data;
            seriestype=:time,
            color=:red,
            label="",
            lw=2.0
        )

        # core_profiles electrons temperatures
        plot_Te = plot()
        if dd1 !== nothing
            plot!(dd1.core_profiles.profiles_1d[time0].electrons, :temperature; color=:black, only=1, normalization=1E-3, xlabel="", ylabel="", label="Experiment")
            if IMAS.hasdata(dd1.thomson_scattering)
                plot!(dd1.thomson_scattering, :t_e; time0, lw=2.0, normalization=1E-3, xlabel="", ylabel="", label="", primary=false)
            end
        end
        if dd !== dd1
            plot!(cp1d.electrons, :temperature; only=1, lw=2.0, normalization=1E-3, xlabel="", ylabel="", label="Simulated")
        end
        plot!(; title="Electrons temperature [KeV]", xlabel="", ylabel="")

        # core_profiles ions temperatures
        plot_Ti = plot()
        if dd1 !== nothing
            plot!(dd1.core_profiles.profiles_1d[time0], :t_i_average; color=:black, only=1, normalization=1E-3, xlabel="", ylabel="", label="")
            if IMAS.hasdata(dd1.charge_exchange)
                plot!(dd1.charge_exchange, :t_i; time0, lw=2.0, normalization=1E-3, xlabel="", ylabel="", label="", primary=false)
            end
        end
        if dd !== dd1
            plot!(cp1d, :t_i_average; only=1, lw=2.0, normalization=1E-3, xlabel="", ylabel="", label="")
        end
        plot!(; title="Ions temperature [KeV]", xlabel="", ylabel="", label="")

        # core_profiles densities
        plot_n = plot()
        if dd1 !== nothing
            plot!(dd1.core_profiles.profiles_1d[time0]; color=:black, only=2)
            if IMAS.hasdata(dd1.thomson_scattering)
                plot!(dd1.thomson_scattering, :n_e; time0, lw=2.0, xlabel="", ylabel="", label="", primary=false)
            end
            if IMAS.hasdata(dd1.charge_exchange)
                plot!(
                    dd1.charge_exchange,
                    :n_imp;
                    time0,
                    lw=2.0,
                    xlabel="",
                    ylabel="",
                    label="",
                    normalization=dd1.core_profiles.profiles_1d[time0].ion[2].element[1].z_n,
                    primary=false
                )
            end
        end
        if dd !== dd1
            plot!(cp1d; only=2, lw=2.0, legend=:left)
        end
        plot!(; title="Densities [m⁻³]", xlabel="", ylabel="", label="", legend_foreground_color=:transparent)

        # core_profiles rotation
        plot_rotation = plot()
        @assert rotation_quantity in (:toroidal, :sonic)
        if rotation_quantity == :sonic
            if dd1 !== nothing
                if !ismissing(dd1.core_profiles.profiles_1d[time0], :rotation_frequency_tor_sonic)
                    plot!(dd1.core_profiles.profiles_1d[time0], :rotation_frequency_tor_sonic; color=:black, only=1, normalization=1E-3, xlabel="", ylabel="", label="")
                end
                if IMAS.hasdata(dd1.charge_exchange)
                    plot!(dd1.charge_exchange, :ω_tor; time0, lw=2.0, normalization=1E-3, xlabel="", ylabel="", label="", primary=false)
                end
            end
            if dd !== dd1
                if !ismissing(cp1d, :rotation_frequency_tor_sonic)
                    plot!(cp1d, :rotation_frequency_tor_sonic; only=1, lw=2.0, normalization=1E-3, xlabel="", ylabel="", label="")
                end
            end
        else
            if dd1 !== nothing
                if !ismissing(dd1.core_profiles.profiles_1d[time0].ion[1], :rotation_frequency_tor)
                    plot!(dd1.core_profiles.profiles_1d[time0].ion[1], :rotation_frequency_tor; color=:black, only=1, normalization=1E-3, xlabel="", ylabel="", label="")
                end
                if IMAS.hasdata(dd1.charge_exchange)
                    plot!(dd1.charge_exchange, :ω_tor; time0, lw=2.0, normalization=1E-3, xlabel="", ylabel="", label="", primary=false)
                end
            end
            if dd !== dd1
                if !ismissing(cp1d.ion[1], :rotation_frequency_tor)
                    plot!(cp1d.ion[1], :rotation_frequency_tor; only=1, lw=2.0, normalization=1E-3, xlabel="", ylabel="", label="")
                end
            end
        end
        if rotation_quantity == :sonic
            # rotation_frequency_tor_sonic is the ExB frequency ω_E = -dΦ/dψ, not a species toroidal rotation
            rotation_title = "ExB Rotation ω_E [Krad/s]"
        else
            rotation_title = "$(isempty(cp1d.ion) ? "Ion" : cp1d.ion[1].label) Toroidal Rotation [Krad/s]"
        end
        plot!(; title=rotation_title, xlabel="", ylabel="", label="")

        # ========

        # core_sources
        plot_j = plot()
        plot!(
            dd.core_sources;
            time0,
            only=5,
            min_power,
            aggregate_radiation,
            aggregate_hcd,
            legend=:topleft,
            legend_foreground_color=:transparent,
            title="Parallel current source [MA/m²]",
            normalization=1E-6,
            ylabel="",
            xlabel=""
        )

        plot_Qe = plot()
        plot!(
            dd.core_sources;
            time0,
            only=1,
            min_power,
            aggregate_radiation,
            aggregate_hcd,
            legend=:topleft,
            legend_foreground_color=:transparent,
            title="Electrons power source [MW/m³]",
            normalization=1E-6,
            ylabel="",
            xlabel=""
        )

        plot_Qi = plot()
        plot!(
            dd.core_sources;
            time0,
            only=2,
            min_power,
            aggregate_radiation,
            aggregate_hcd,
            legend=:topleft,
            legend_foreground_color=:transparent,
            title="Ions power source [MW/m³]",
            normalization=1E-6,
            ylabel="",
            xlabel=""
        )

        plot_Ga = plot()
        plot!(
            dd.core_sources;
            time0,
            only=3,
            min_power,
            aggregate_radiation,
            aggregate_hcd,
            legend=:topleft,
            legend_foreground_color=:transparent,
            title="Particle source [s⁻¹/m³]",
            ylabel="",
            xlabel=""
        )

        plot_Pi = plot()
        plot!(
            dd.core_sources;
            time0,
            only=4,
            min_power,
            aggregate_radiation,
            aggregate_hcd,
            legend=:topleft,
            legend_foreground_color=:transparent,
            title="Rotation sources [Nm]",
            ylabel="",
            xlabel=""
        )

        # ========

        # q
        plot_q = plot(; title="Safety factor q")
        if dd1 !== nothing
            plot!(dd1.equilibrium.time_slice[time0].profiles_1d, :q; color=:black, coordinate=:rho_tor_norm, label="Experiment q")
        end
        sinq = sign(sum(dd.equilibrium.time_slice[time0].profiles_1d.q))
        plot!(dd.equilibrium.time_slice[time0].profiles_1d, :q; lw=2.0, coordinate=:rho_tor_norm, label="Modeled q")
        hline!([sinq * 1]; label="", ls=:dash, color=:black)
        if sinq > 0
            plot!(; ylim=(0, 5))
        else
            plot!(; ylim=(-5, 0))
        end

        # hcd
        plot_hcd = plot(; title="Injected power [MW]")
        plot!(dd.summary.heating_current_drive; ylabel="")
        vline!([time0]; label="", color=:gray)

        # # fusion power
        plot_fusion = plot()
        # plot!(dd.summary.fusion.power, :value; lw=2.0, label="", ylabel="Fusion power [MW]", normalization=5*1E-6, title="Fusion power")
        # vline!([time0]; label="")


        # transport
        plot_trQe = plot()
        plot!(dd.core_transport; time0, only=1, legend=:topleft, legend_foreground_color=:transparent)
        plot_trQi = plot()
        plot!(dd.core_transport; time0, only=2, legend=:topleft, legend_foreground_color=:transparent)
        plot_trGa = plot()
        plot!(dd.core_transport; time0, only=3, legend=:topleft, legend_foreground_color=:transparent)
        plot_trPi = plot()
        plot!(dd.core_transport; time0, only=4, legend=:topleft, legend_foreground_color=:transparent)

        # # inverse scale lengths
        # max_scale = 5
        # subplot = 14
        # plot!(cp1d.grid.rho_tor_norm, -IMAS.calc_z(cp1d.grid.rho_tor_norm, cp1d.electrons.temperature, :backward); lw=2.0)
        # subplot = 15
        # plot!(cp1d.grid.rho_tor_norm, -IMAS.calc_z(cp1d.grid.rho_tor_norm, cp1d.t_i_average, :backward); ylim=(-max_scale, max_scale), lw=2.0)
        # subplot = 16
        # plot!(cp1d.grid.rho_tor_norm, -IMAS.calc_z(cp1d.grid.rho_tor_norm, cp1d.electrons.density_thermal, :backward); ylim=(-max_scale, max_scale), lw=2.0)

        l = @layout grid(3, 6)
        kw = Dict(kw...)
        mm = Plots.Measures.mm
        p = plot(
            plot_eq_cx, plot_ip, plot_Te, plot_Ti, plot_n, plot_rotation,
            plot_eq_top, plot_j, plot_Qe, plot_Qi, plot_Ga, plot_Pi,
            plot_hcd, plot_q, plot_trQe, plot_trQi, plot_trGa, plot_trPi,
            ; layout=l, left_margin=0 * mm, bottom_margin=0 * mm, size, kw...)

        return p
    finally
        GC.enable(old_gc)
    end
end

function plot_summary(dd::IMAS.DD; kw...)
    return plot_summary(dd.summary; kw...)
end

function plot_summary(summary::IMAS.summary; kw...)
    for leaf in AbstractTrees.Leaves(summary)
        if typeof(leaf.value) <: Vector
            display(plot(leaf.ids, leaf.field; title=IMAS.location(leaf.ids, leaf.field), kw...))
        end
    end
end
