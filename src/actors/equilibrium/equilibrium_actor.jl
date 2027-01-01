#= ================ =#
#  ActorEquilibrium  #
#= ================ =#
@actor_parameters_struct ActorEquilibrium{T} begin
    #== actor parameters ==#
    model::Switch{Symbol} = Switch{Symbol}([:TEQUILA, :FRESCO, :EGGO, :CHEASE, :replay, :none], "-", "Equilibrium actor to run"; default=:TEQUILA)
    symmetrize::Entry{Bool} = Entry{Bool}("-", "Force equilibrium up-down symmetry with respect to magnetic axis"; default=false)
    vacuum_ip_threshold::Entry{Float64} = Entry{Float64}("A", "Below this |Ip| (taken via `ip_from`, which cannot be :equilibrium) only the coils vacuum field is computed with ActorFRESCO(vacuum_only=true), e.g. before breakdown"; default=0.0)
    #== data flow parameters ==#
    ψbound_from::Switch{Symbol} = Switch{Symbol}([:none, :vloop_edge, :vloop_area], "-",
        "How the flux of the plasma boundary changes in time: `:none` holds it, `:vloop_edge` and `:vloop_area` advance it by the loop voltage (at the plasma edge, or area-averaged) times the time since the solver's last call";
        default=:none)
    ψbound_ohmic::Entry{Bool} = Entry{Bool}("-", "Advance the current of the ohmic coils that the equilibrium solver does not fit (function `:flux` without `:shaping`) together with the flux of the plasma boundary, so that they supply it"; default=false)
    j_p_from::Switch{Symbol} = Switch{Symbol}([:equilibrium, :core_profiles], "-", "Take j_tor and pressure profiles from this IDS"; default=:core_profiles)
    psin_cut::Entry{T} = Entry{T}(
        "-",
        "With j_p_from=:core_profiles, j_tor and pressure at psi_norm <= psin_cut are replaced by a symmetric bridge across the axis";
        default=0.02,
        check=x -> @assert 0.0 <= x < 1.0 "must be: 0.0 <= psin_cut < 1.0"
    )
    ip_from::Switch{Symbol} = switch_get_from(:ip)
    vacuum_r0_b0_from::Switch{Symbol} = switch_get_from(:vacuum_r0_b0; default=:pulse_schedule)
    #== display and debugging parameters ==#
    do_plot::Entry{Bool} = act_common_parameters(; do_plot=false)
end

mutable struct ActorEquilibrium{D,P} <: CompoundAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorEquilibrium{P}}
    act::ParametersAllActors{P}
    eq_actor::Union{Nothing,ActorTEQUILA{D,P},ActorFRESCO{D,P},ActorEGGO{D,P},ActorCHEASE{D,P},ActorReplay{D,P},ActorNoOperation{D,P}}
end

"""
    ActorEquilibrium(dd::IMAS.DD, act::ParametersAllActors; kw...)

Unified interface for tokamak MHD equilibrium solvers with automatic data preparation and postprocessing.

This compound actor coordinates different equilibrium solver codes through a single interface,
handling data flow preparation and postprocessing while allowing flexible solver selection.

Supported equilibrium solvers:
- **TEQUILA**: Fixed-boundary equilibrium solver
- **FRESCO**: Free-boundary rectangular grid Grad-Shafranov solver  
- **EGGO**: Machine learning-based free-boundary equilibrium reconstruction
- **CHEASE**: External fixed-boundary equilibrium solver
- **Replay**: Use equilibrium data from experimental or simulation archives

Key features:
- **Automatic data preparation**: Extracts pressure/current profiles, boundary shape, and control targets
- **Flexible profile sources**: Can use profiles from core_profiles (self-consistent) or equilibrium (re-solve)
- **Control integration**: Uses pulse_schedule position_control for boundary and X-point targets
- **Geometric postprocessing**: Adds flux surfaces, symmetrization, and consistency checks
- **Error handling**: Comprehensive error reporting with diagnostic plots

Data flow control:
- Profile sources: core_profiles (default) or equilibrium  
- Scalar sources: pulse_schedule, core_profiles, or equilibrium
- Automatic zero-gradient boundary conditions on axis
- Geometric factors preservation across iterations

The actor handles the complete equilibrium workflow: data extraction → solver execution → 
flux surface reconstruction → validation and visualization.

!!! note

    Reads from `dd.core_profiles`, `dd.pulse_schedule.position_control`, and optionally `dd.wall`, 
    `dd.pf_active`. Updates `dd.equilibrium` with the solved MHD equilibrium.
"""
function ActorEquilibrium(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorEquilibrium(dd, act.ActorEquilibrium, act; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function ActorEquilibrium(dd::IMAS.DD, par::FUSEparameters__ActorEquilibrium, act::ParametersAllActors; kw...)
    logging_actor_init(ActorEquilibrium)
    par = OverrideParameters(par; kw...)

    noop = ActorNoOperation(dd, act.ActorNoOperation)
    actor = ActorEquilibrium(dd, par, act, noop)

    if par.model == :FRESCO
        actor.eq_actor = ActorFRESCO(dd, act.ActorFRESCO, act)
    elseif par.model == :CHEASE
        actor.eq_actor = ActorCHEASE(dd, act.ActorCHEASE, act)
    elseif par.model == :TEQUILA
        actor.eq_actor = ActorTEQUILA(dd, act.ActorTEQUILA, act)
    elseif par.model == :EGGO
        actor.eq_actor = ActorEGGO(dd, act.ActorEGGO, act)
    elseif par.model == :replay
        actor.eq_actor = ActorReplay(dd, act.ActorReplay, actor)
    end

    return actor
end

"""
    _step(actor::ActorEquilibrium)

Clears and initializes data in eqt for equilibrium actors to run properly, then calls the `step()` function of the selected equilibrium actor
"""
function _step(actor::ActorEquilibrium)
    dd = actor.dd
    par = actor.par

    # below the Ip threshold (e.g. before breakdown) only compute the coils vacuum field
    if is_vacuum_step(actor)
        ActorFRESCO(dd, actor.act; vacuum_only=true, par.vacuum_r0_b0_from)
        return actor
    end

    if par.do_plot
        if !isempty(dd.equilibrium.time_slice)
            plot(dd.equilibrium; label="before ActorEquilibrium")
        else
            plot()
        end
    end

    if par.model !== :none
        # Snapshot the incoming slice: prepare() clears it in place, and if the
        # equilibrium solve then fails to converge (see _finalize) the snapshot
        # is restored so downstream actors keep a self-consistent equilibrium.
        if !isempty(dd.equilibrium.time_slice)
            getfield(dd, :_aux)[:_eq_slice_backup] = deepcopy(dd.equilibrium.time_slice[])
        end
        # flux of the plasma boundary at this time (before prepare() clears the slice the loop voltage is taken on)
        advance_ψbound!(actor.eq_actor, dd, par.ψbound_from; par.ψbound_ohmic)

        # initialize eqt for equilibrium actors
        prepare(actor)
    end

    # step selected equilibrium actor
    step(actor.eq_actor)

    return actor
end

"""
    restore_equilibrium_slice!(dd::IMAS.dd, bkp::IMAS.equilibrium__time_slice)

Replaces the content of the current equilibrium time slice with the snapshot `bkp`, keeping the time of the slice
"""
function restore_equilibrium_slice!(dd::IMAS.dd, bkp::IMAS.equilibrium__time_slice)
    # look the slice up once: empty! also clears its time, and a second
    # `time_slice[]` lookup would then have to find the slice without it
    eqt = dd.equilibrium.time_slice[]
    time0 = eqt.time
    empty!(eqt) # empty! first: fill! merges and would leave partially-written fields behind
    IMAS.fill!(eqt, bkp)
    eqt.time = time0
    return eqt
end

"""
    _finalize(actor::ActorEquilibrium)

Calls the `finalize()` function of the selected equilibrium actor and populates flux surfaces information
"""
function _finalize(actor::ActorEquilibrium)
    dd = actor.dd
    par = actor.par

    # vacuum-only time slice was already written by ActorFRESCO in _step: no flux surfaces to trace
    if is_vacuum_step(actor)
        return actor
    end

    # finalize selected equilibrium actor
    finalize(actor.eq_actor)

    # If the solver reported non-convergence (e.g. ActorFRESCO.converged), the
    # sub-actor skipped writing its solution; the slice is the empty shell
    # prepare() left behind. Restore the pre-prepare snapshot (a complete,
    # already-traced equilibrium) and skip the post-processing on it.
    aux = getfield(dd, :_aux)  # ThreadSafeDict: no 3-arg pop!, use get+delete!
    bkp = get(aux, :_eq_slice_backup, nothing)
    bkp === nothing || delete!(aux, :_eq_slice_backup)
    if hasfield(typeof(actor.eq_actor), :converged) && !actor.eq_actor.converged && bkp !== nothing
        @warn "ActorEquilibrium: $(par.model) did not converge — restored previous equilibrium slice" maxlog = 20
        restore_equilibrium_slice!(dd, bkp)
        return actor
    end

    if par.model ∉ (:none, :replay)
        eqt = dd.equilibrium.time_slice[]

        # symmetrize equilibrium if requested and number of X-points is even
        x_points = IMAS.x_points(dd.pulse_schedule.position_control.x_point)
        if par.symmetrize && mod(length(x_points), 2) != 1
            IMAS.symmetrize_equilibrium!(eqt)
        end

        # add flux surfaces information
        fw = IMAS.first_wall(dd.wall)
        try
            IMAS.flux_surfaces(eqt, fw.r, fw.z)
        catch e
            # diagnostic plot only when plotting was requested AND the slice
            # actually carries a rectangular psi map — an unguarded plot here
            # crashed on `nothing.grid` and hangs headless GR
            eqt2d = findfirst(:rectangular, eqt.profiles_2d)
            if par.do_plot && eqt2d !== nothing
                display(current())
                contour(eqt2d.grid.dim1, eqt2d.grid.dim2, eqt2d.psi'; aspect_ratio=:equal)
                plot!(fw.r, fw.z; color=:gray)
                display(contour!(eqt2d.grid.dim1, eqt2d.grid.dim2, eqt2d.psi'; levels=[0], lw=3, color=:black, colorbar_entry=false))
            end
            isa(e, InterruptException) && rethrow(e)
            rethrow_if_dual(eltype(dd), e)
            # a converged solve can still write a psi map whose contour walk
            # runs off the grid (observed: BoundsError [66,65]/[0,65] in
            # contour_from_midplane! on GSLite-coupled shots); with the
            # pre-prepare snapshot available, keep the previous equilibrium
            # instead of killing the whole run
            if bkp !== nothing
                @warn "ActorEquilibrium: flux_surfaces failed after $(par.model) solve — restored previous equilibrium slice" exception = e maxlog = 20
                restore_equilibrium_slice!(dd, bkp)
                return actor
            end
            rethrow(e)
        end

        # an unconverged equilibrium can trace without error but with degenerate
        # surfaces, which then blows up far away in downstream physics (e.g.
        # Sauter bootstrap asserting on minor radius); fail fast here instead
        a_eq = eqt.profiles_1d.r_outboard .- eqt.profiles_1d.r_inboard
        bad = [k for k in eachindex(a_eq) if !isfinite(a_eq[k]) || (k > 1 && a_eq[k] <= 0.0)]
        if !isempty(bad)
            if bkp !== nothing
                @warn "ActorEquilibrium: traced flux surfaces are degenerate after $(par.model) solve — restored previous equilibrium slice" n_bad = length(bad) maxlog = 20
                restore_equilibrium_slice!(dd, bkp)
                return actor
            end
            error("ActorEquilibrium (model=$(par.model)): traced flux surfaces are degenerate " *
                  "(r_outboard - r_inboard non-positive/non-finite at $(length(bad))/$(length(a_eq)) surfaces, first at indices $(first(bad, 5))); " *
                  "the equilibrium solve likely did not converge")
        end
    end

    if par.do_plot
        try
            display(plot!(dd.equilibrium; label="after ActorEquilibrium"))
        catch e
            if isa(e, BoundsError)
                display(plot(dd.equilibrium; label="after ActorEquilibrium"))
            else
                rethrow(e)
            end
        end
    end

    return actor
end

"""
    is_vacuum_step(actor::ActorEquilibrium)

Returns true if |Ip| (taken via `ip_from`) is below `vacuum_ip_threshold`, so that only the coils vacuum field is computed
"""
function is_vacuum_step(actor::ActorEquilibrium)
    par = actor.par
    if par.vacuum_ip_threshold <= 0.0
        return false
    end
    # a vacuum slice has ip=0, so taking ip from the equilibrium would never leave vacuum mode
    @assert par.ip_from != :equilibrium "ActorEquilibrium: vacuum_ip_threshold > 0 requires ip_from != :equilibrium"
    return abs(IMAS.get_from(actor.dd, Val(:ip), par.ip_from)) < par.vacuum_ip_threshold
end

"""
    prepare(actor::ActorEquilibrium)

Prepare `dd.equilibrium` to run equilibrium actors

  - Clear equilibrium__time_slice
  - Set Ip, Bt from core_profiles, equilibrium, or pulse_schedule
  - Use position control from pulse_schedule
  - Use j_tor,pressure from core_profiles (for self-consistent iterations) or equilibrium (to re-solve equilibrium with different solver)
"""
function prepare(actor::ActorEquilibrium)
    dd = actor.dd
    par = actor.par
    act = actor.act

    ps = dd.pulse_schedule
    pc = ps.position_control

    # make sure j_tor and pressure on axis come in with zero gradient
    if par.j_p_from == :core_profiles
        @assert !isempty(dd.core_profiles.time)
        cp1d = dd.core_profiles.profiles_1d[]
        index = cp1d.grid.psi_norm .> par.psin_cut
        psi0 = cp1d.grid.psi
        rho_tor_norm0 = cp1d.grid.rho_tor_norm
        rho_pol_norm_sqrt0 = vcat(-reverse(sqrt.(cp1d.grid.psi_norm[index])), sqrt.(cp1d.grid.psi_norm[index]))
        j_tor0 = vcat(reverse(cp1d.j_phi[index]), cp1d.j_phi[index])
        pressure0 = vcat(reverse(cp1d.pressure[index]), cp1d.pressure[index])
        j_itp = IMAS.interp1d(rho_pol_norm_sqrt0, j_tor0, :pchip)
        p_itp = IMAS.interp1d(rho_pol_norm_sqrt0, pressure0, :pchip)
    elseif par.j_p_from == :equilibrium
        @assert !isempty(dd.equilibrium.time)
        eqt1d = dd.equilibrium.time_slice[].profiles_1d
        @assert !ismissing(eqt1d, :psi) "ActorEquilibrium: j_p_from=:equilibrium but the last equilibrium time slice has no profiles (vacuum-only slice?)"
        psi0 = eqt1d.psi
        rho_tor_norm0 = eqt1d.rho_tor_norm
        rho_pol_norm_sqrt0 = IMAS.sqrt0.(eqt1d.psi_norm)
        j_tor0 = eqt1d.j_phi
        pressure0 = eqt1d.pressure
        if !issorted(rho_pol_norm_sqrt0)
            idx = sortperm(rho_pol_norm_sqrt0)
            rho_pol_norm_sqrt0 = rho_pol_norm_sqrt0[idx]
            j_tor0 = j_tor0[idx]
            pressure0 = pressure0[idx]
        end
        j_itp = IMAS.interp1d(rho_pol_norm_sqrt0, j_tor0, :pchip)
        p_itp = IMAS.interp1d(rho_pol_norm_sqrt0, pressure0, :pchip)
    else
        @assert par.j_p_from in (:core_profiles, :equilibrium)
    end

    # get ip and b0 before wiping eqt in case ip_from=:equilibrium
    ip = IMAS.get_from(dd, Val(:ip), actor.par.ip_from)
    r0, b0 = IMAS.get_from(dd, Val(:vacuum_r0_b0), actor.par.vacuum_r0_b0_from)

    # geometric factors
    past_time_slice = false
    # a previous vacuum-only slice has no flux-surface geometry to reuse
    if !isempty(dd.equilibrium.time_slice) && !ismissing(dd.equilibrium.time_slice[].profiles_1d, :psi)
        past_time_slice = true
        eqt = dd.equilibrium.time_slice[]
        psi = eqt.profiles_1d.psi
        gm1 = eqt.profiles_1d.gm1
        gm8 = eqt.profiles_1d.gm8
        gm9 = eqt.profiles_1d.gm9
    end

    # add/clear time-slice
    eqt = resize!(dd.equilibrium.time_slice)
    resize!(eqt.profiles_2d, 1)
    eqt1d = dd.equilibrium.time_slice[].profiles_1d

    # scalar quantities
    eqt.global_quantities.ip = ip
    eqt.global_quantities.vacuum_toroidal_field.b0 = b0
    eqt.global_quantities.vacuum_toroidal_field.r0 = r0

    # boundary from position control
    eqt.boundary.outline.r, eqt.boundary.outline.z = IMAS.boundary(pc)

    # boundary scalars from position control
    eqt.boundary.minor_radius = @ddtime(pc.minor_radius.reference)
    eqt.boundary.geometric_axis.r = @ddtime(pc.geometric_axis.r.reference)
    eqt.boundary.geometric_axis.z = @ddtime(pc.geometric_axis.z.reference)
    eqt.boundary.elongation = @ddtime(pc.elongation.reference)
    eqt.boundary.tilt = @ddtime(pc.tilt.reference)
    eqt.boundary.triangularity = @ddtime(pc.triangularity.reference)
    eqt.boundary.squareness = @ddtime(pc.squareness.reference)
    eqt.boundary.ovality = @ddtime(pc.ovality.reference)
    eqt.boundary.twist = @ddtime(pc.twist.reference)

    # x-points from position control
    # NOTE: we use get_time_array(...,:constant) instead of @ddtime because x-points can suddenly jump
    if !isempty(getproperty(pc, :x_point, []))
        n = 0
        empty!(eqt.boundary.x_point)
        for k in eachindex(pc.x_point)
            rx = IMAS.get_time_array(pc.x_point[k].r, :reference, :constant)
            zx = IMAS.get_time_array(pc.x_point[k].z, :reference, :constant)
            if rx > 0.0 && !isnan(rx) && !isnan(zx)
                n += 1
                resize!(eqt.boundary.x_point, n)
                eqt.boundary.x_point[n].r = rx
                eqt.boundary.x_point[n].z = zx
            end
        end
    end

    # stike-points from position control
    # NOTE: we use get_time_array(...,:constant) instead of @ddtime because strike-points can suddenly jump
    if !isempty(getproperty(pc, :strike_point, []))
        n = 0
        empty!(eqt.boundary.strike_point)
        for k in eachindex(pc.strike_point)
            rs = IMAS.get_time_array(pc.strike_point[k].r, :reference, :constant)
            zs = IMAS.get_time_array(pc.strike_point[k].z, :reference, :constant)
            if rs > 0.0 && !isnan(rs) && !isnan(zs)
                n += 1
                resize!(eqt.boundary.strike_point, n)
                eqt.boundary.strike_point[n].r = rs
                eqt.boundary.strike_point[n].z = zs
            end
        end
    end

    # set j_tor and pressure, forcing zero derivative on axis
    eqt1d = dd.equilibrium.time_slice[].profiles_1d
    eqt1d.psi = psi0
    eqt1d.rho_tor_norm = rho_tor_norm0
    eqt1d.j_phi = j_itp.(IMAS.sqrt0.(eqt1d.psi_norm))
    eqt1d.pressure = p_itp.(IMAS.sqrt0.(eqt1d.psi_norm))

    # calculate pressure and j_tor using geometry from previous iteration
    # this is for equilibrium codes that cannot solve directly from pressure and current
    if past_time_slice
        psin = @. (psi-psi[1])/(psi[end]-psi[1])
        psin0 = @. (psi0-psi0[1])/(psi0[end]-psi0[1])

        pressure = IMAS.interp1d(psin0, eqt1d.pressure).(psin)
        j_tor = IMAS.interp1d(psin0, eqt1d.j_phi).(psin)
        tmp = IMAS.calc_pprime_ffprim_f(psi, gm8, gm9, gm1, r0, b0; pressure, j_tor)
        eqt1d.dpressure_dpsi = IMAS.interp1d(psin, tmp.dpressure_dpsi).(psin0)
        eqt1d.f_df_dpsi = IMAS.interp1d(psin, tmp.f_df_dpsi).(psin0)
        #eqt1d.f = IMAS.interp1d(psi, tmp.f).(psi0)
        Rcenter = eqt.global_quantities.vacuum_toroidal_field.r0
        Btcenter = eqt.global_quantities.vacuum_toroidal_field.b0
        fend = Btcenter * Rcenter
        f2 = 2 * IMAS.cumtrapz(eqt1d.psi, eqt1d.f_df_dpsi)
        f2 .= f2 .+ - f2[end] .+ fend^2
        f = sign(fend) .* sqrt.(abs.(f2))
    end

    # if available, restore coil currents and magnetic measurements from experiment
    # these may be needed if equilibrium solver is run in reconstruction mode.
    # The equilibrium solvers will overwrite the coil currents,
    # and the synthetic diagnostics will overwrite the magnetics and flux loops
    if !ismissing(act.ActorReplay, :replay_dd)

        # pf_active.coil
        if !isempty(act.ActorReplay.replay_dd.pf_active.coil) && IMAS.hasdata(act.ActorReplay.replay_dd.pf_active.coil[1].current, :data)
            act.ActorReplay.replay_dd.global_time = dd.global_time
            for (coil, replay_coil) in zip(dd.pf_active.coil, act.ActorReplay.replay_dd.pf_active.coil)
                @ddtime(coil.current.data = @ddtime(replay_coil.current.data))
                if IMAS.hasdata(replay_coil.current, :data_σ)
                    @ddtime(coil.current.data_σ = @ddtime(replay_coil.current.data_σ))
                end
            end
        end

        # pf_passive.loop
        if !isempty(act.ActorReplay.replay_dd.pf_passive.loop) && IMAS.hasdata(act.ActorReplay.replay_dd.pf_passive.loop[1], :current)
            act.ActorReplay.replay_dd.global_time = dd.global_time
            for (loop, replay_loop) in zip(dd.pf_passive.loop, act.ActorReplay.replay_dd.pf_passive.loop)
                @ddtime(loop.current = @ddtime(replay_loop.current))
                if IMAS.hasdata(replay_loop, :current_σ)
                    @ddtime(loop.current_σ = @ddtime(replay_loop.current_σ))
                end
            end
        end

        # magnetics.b_field_pol_probe
        if !isempty(act.ActorReplay.replay_dd.magnetics.b_field_pol_probe) && IMAS.hasdata(act.ActorReplay.replay_dd.magnetics.b_field_pol_probe[1].field, :data)
            for (probe, replay_probe) in zip(dd.magnetics.b_field_pol_probe, act.ActorReplay.replay_dd.magnetics.b_field_pol_probe)
                @ddtime(probe.field.data = @ddtime(replay_probe.field.data))
                if IMAS.hasdata(replay_probe.field, :data_σ)
                    @ddtime(probe.field.data_σ = @ddtime(replay_probe.field.data_σ))
                end
            end
        end

        # magnetics.flux_loop
        if !isempty(act.ActorReplay.replay_dd.magnetics.flux_loop) && IMAS.hasdata(act.ActorReplay.replay_dd.magnetics.flux_loop[1].flux, :data)
            for (loop, replay_loop) in zip(dd.magnetics.flux_loop, act.ActorReplay.replay_dd.magnetics.flux_loop)
                @ddtime(loop.flux.data = @ddtime(replay_loop.flux.data))
                if IMAS.hasdata(replay_loop.flux, :data_σ)
                    @ddtime(loop.flux.data_σ = @ddtime(replay_loop.flux.data_σ))
                end
            end
        end
    end

    return dd
end

"""
    advance_ψbound!(eq_actor, dd::IMAS.DD, ψbound_from::Symbol)

Advances the flux that the equilibrium solver gives the plasma boundary from the time of the solver's last call to
`dd.global_time`, with the loop voltage of the plasma: `ψbound += Vloop * δt` (COCOS 11: `Vloop = dψ_boundary/dt`,
as `IMAS.vloop(dd.equilibrium)`), so that the free-boundary coil currents (the ohmic coils') supply the flux the
plasma consumes. Nothing changes at the solver's first call (it takes its starting level), when time has not
advanced (iterations at one time hold the level), or without the profiles the loop voltage is taken on.
"""
function advance_ψbound!(eq_actor::Union{ActorFRESCO,ActorTEQUILA}, dd::IMAS.DD, ψbound_from::Symbol; ψbound_ohmic::Bool=false)
    if eq_actor.ψbound === nothing || ψbound_from == :none
        return eq_actor
    end
    δt = dd.global_time - eq_actor.ψbound_time
    if !(δt > 0.0 && isfinite(δt)) || isempty(dd.core_profiles.profiles_1d) || isempty(dd.equilibrium.time_slice)
        return eq_actor
    end
    cp1d = dd.core_profiles.profiles_1d[]
    eqt = dd.equilibrium.time_slice[]
    if ismissing(eqt.profiles_1d, :f) || ismissing(eqt.profiles_1d, :gm1) || ismissing(cp1d, :j_ohmic)
        return eq_actor
    end
    vloop = IMAS.vloop(cp1d, eqt; method=(ψbound_from == :vloop_edge ? :edge : :area))
    eq_actor.ψbound += vloop * δt
    eq_actor.ψbound_time = dd.global_time
    if ψbound_ohmic
        advance_ohmic_coils!(dd, vloop * δt)
    end
    return eq_actor
end

function advance_ψbound!(eq_actor, dd::IMAS.DD, ψbound_from::Symbol; kw...)
    return eq_actor
end

"""
    advance_ohmic_coils!(dd::IMAS.DD, Δψ::Real)

Changes the current per turn of the ohmic coils that are not shaping coils (the ones the free-boundary coil fits
leave alone), all by the same amount, such that their flux averaged over the plasma boundary changes by `Δψ`
"""
function advance_ohmic_coils!(dd::IMAS.DD, Δψ::Real)
    icoils = [coil for coil in dd.pf_active.coil if IMAS.is_ohmic_coil(coil) && !VacuumFields.is_active(coil)]
    eqt = dd.equilibrium.time_slice[]
    if isempty(icoils) || ismissing(eqt.boundary.outline, :r)
        return dd
    end
    # flux at the boundary for one ampere per turn in every ohmic coil
    coils = [VacuumFields.MultiCoil(icoil) for icoil in icoils]
    for coil in coils
        VacuumFields.set_current_per_turn!(coil, 1.0)
    end
    pr = eqt.boundary.outline.r
    pz = eqt.boundary.outline.z
    ψ1 = sum(sum(VacuumFields.ψ(coil, r, z) for coil in coils) for (r, z) in zip(pr, pz)) / length(pr)
    for icoil in icoils
        VacuumFields.set_current_per_turn!(icoil, VacuumFields.current_per_turn(icoil) + Δψ / ψ1)
    end
    return dd
end

"""
    latest_equilibrium_grids!(dd)

Empties grids at the `dd.global_time` of `core_profiles`, `core_sources` and `core_transport`
so that the IMAS.jl expressions take the grid info from latest equilibrium. This is necessary
when iterating between equilibrium and other actors.

See: IMAS/src/expressions/onetime.jl
"""
function latest_equilibrium_grids!(dd::IMAS.DD)
    # core_profiles
    old_rho_tor_norm = dd.core_profiles.profiles_1d[].grid.rho_tor_norm
    empty!(dd.core_profiles.profiles_1d[].grid)
    dd.core_profiles.profiles_1d[].grid.rho_tor_norm = old_rho_tor_norm

    # core_sources
    for source in dd.core_sources.source
        old_rho_tor_norm = source.profiles_1d[].grid.rho_tor_norm
        empty!(source.profiles_1d[].grid)
        source.profiles_1d[].grid.rho_tor_norm = old_rho_tor_norm
    end

    # core_transport
    for model in dd.core_transport.model
        old_rho_tor_norm = model.profiles_1d[].grid_flux.rho_tor_norm
        empty!(model.profiles_1d[].grid_flux)
        model.profiles_1d[].grid_flux.rho_tor_norm = old_rho_tor_norm
    end
end

"""
    IMAS2Equilibrium(eqt::IMAS.equilibrium__time_slice)

Convert IMAS.equilibrium__time_slice to MXHEquilibrium.jl EFIT structure
"""
function IMAS2Equilibrium(eqt::IMAS.equilibrium__time_slice)
    eqt2d = findfirst(:rectangular, eqt.profiles_2d)
    dim1 = range(eqt2d.grid.dim1[1], eqt2d.grid.dim1[end], length(eqt2d.grid.dim1))
    @assert norm(dim1 .- eqt2d.grid.dim1) / norm(eqt2d.grid.dim1) < 1E-3
    dim2 = range(eqt2d.grid.dim2[1], eqt2d.grid.dim2[end], length(eqt2d.grid.dim2))
    @assert norm(dim2 .- eqt2d.grid.dim2) / norm(eqt2d.grid.dim2) < 1E-3
    psi = range(eqt.profiles_1d.psi[1], eqt.profiles_1d.psi[end], length(eqt.profiles_1d.psi))
    @assert norm(psi .- eqt.profiles_1d.psi) / norm(eqt.profiles_1d.psi) < 1E-3

    return MXHEquilibrium.efit(
        MXHEquilibrium.cocos(11), # COCOS
        dim1, # Radius/R range
        dim2, # Elevation/Z range
        psi, # Polodial Flux range (polodial flux from magnetic axis)
        eqt2d.psi, # Polodial Flux on RZ grid (polodial flux from magnetic axis)
        eqt.profiles_1d.f, # Polodial Current
        eqt.profiles_1d.pressure, # Plasma pressure
        eqt.profiles_1d.q, # Q profile
        eqt.profiles_1d.psi .* 0, # Electric Potential
        (eqt.global_quantities.magnetic_axis.r, eqt.global_quantities.magnetic_axis.z), # Magnetic Axis (raxis,zaxis)
        Int(sign(eqt.profiles_1d.f[end]) * sign(eqt.global_quantities.ip)) # sign(dot(J,B))
    )
end

function _step(replay_actor::ActorReplay, actor::ActorEquilibrium, replay_dd::IMAS.DD)
    IMAS.copy_timeslice!(actor.dd.equilibrium, replay_dd.equilibrium, actor.dd.global_time)
    return replay_actor
end