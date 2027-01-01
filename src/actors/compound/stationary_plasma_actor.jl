#= ===================== =#
#  ActorStationaryPlasma  #
#= ===================== =#
@actor_parameters_struct ActorStationaryPlasma{T} begin
    max_iterations::Entry{Int} = Entry{Int}("-", "max number of transport-equilibrium iterations"; default=5)
    convergence_error::Entry{T} = Entry{T}("-", "Convergence error threshold (relative change in current and pressure profiles)"; default=5E-2)
    couple_sol::Entry{Bool} = Entry{Bool}(
        "-",
        "Run ActorSOL at each iteration and use its separatrix Te (and Ti) as the pedestal boundary condition, through ActorSOLPedestal (see `act.ActorSOLPedestal` for relaxation and iterations)";
        default=false)
    #== display and debugging parameters ==#
    do_plot::Entry{Bool} = act_common_parameters(; do_plot=false)
    verbose::Entry{Bool} = act_common_parameters(; verbose=false)
end

mutable struct ActorStationaryPlasma{D,P} <: CompoundAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorStationaryPlasma{P}}
    act::ParametersAllActors{P}
    actor_tr::ActorCoreTransport{D,P}
    actor_ped::Union{ActorPedestal{D,P},ActorNoOperation{D,P}}
    actor_src::ActorSources{D,P}
    actor_jt::ActorCurrent{D,P}
    actor_eq::ActorEquilibrium{D,P}
    actor_saw::ActorSawteethSource{D,P}
    actor_solped::Union{Nothing,ActorSOLPedestal{D,P}}
    ad_info::Dict{Symbol,Any} # diagnostics of the derivative iteration (only filled for Dual element types)
end

"""
    ActorStationaryPlasma(dd::IMAS.DD, act::ParametersAllActors; kw...)

Iteratively solves for self-consistent stationary plasma equilibrium and transport.

This compound actor finds steady-state plasma solutions by iterating between plasma
physics models until convergence. It balances current drive, heating, transport,
and equilibrium to achieve a consistent stationary state.

Core iteration workflow:
1. **Current Evolution**: Updates current density from current drive and resistive diffusion
2. **Heating & Current Drive**: Calculates power deposition and driven current from external sources
3. **Pedestal**: Determines edge boundary conditions and pedestal profiles
4. **Core Transport**: Evolves temperature and density profiles based on transport fluxes
5. **Sawteeth**: Applies sawtooth mixing to maintain realistic q-profiles
6. **Equilibrium**: Solves MHD equilibrium with updated pressure and current profiles

The iteration continues until the relative changes in current density and pressure
profiles fall below the convergence threshold. Each iteration updates the flux surface
geometry based on the latest equilibrium solution.

Key convergence criteria:
- Relative change in current density profile (volume-averaged)
- Relative change in pressure profile (volume-averaged)
- Combined error must be below `convergence_error` threshold
- Maximum iterations limit prevents infinite loops

Actors coordinated:
- **ActorCurrent**: Current density evolution (Ohmic + driven + bootstrap)
- **ActorSources**: Heating and current drive power deposition
- **ActorPedestal**: Edge pressure and temperature boundary conditions
- **ActorCoreTransport**: Core transport flux calculations
- **ActorSawteethSource**: Sawtooth crash mixing and q-profile flattening
- **ActorEquilibrium**: MHD equilibrium solution with updated profiles
- **ActorSOLPedestal** (only if `couple_sol=true`, in place of ActorPedestal): runs a SOL model (ActorSOL,
  e.g. `:solwidth` or `:box`) after the sources and uses its separatrix Te (and Ti, if the SOL model solves for it)
  as the pedestal boundary condition, iterating SOL and pedestal within each pass if `ActorSOLPedestal.max_iterations > 1`.
  On the first pass Te_sep takes the SOL value, then it is under-relaxed by `ActorSOLPedestal.relaxation`.
  The relative change of `Te_sep` (and `Ti_sep`) over the pass and the remaining gap to the SOL values
  are included in the convergence error.

!!! note

    Stores converged plasma state in `dd.equilibrium`, `dd.core_profiles`,
    `dd.core_sources`, `dd.core_transport`
"""
function ActorStationaryPlasma(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorStationaryPlasma(dd, act.ActorStationaryPlasma, act; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function ActorStationaryPlasma(dd::IMAS.DD, par::FUSEparameters__ActorStationaryPlasma, act::ParametersAllActors; kw...)
    logging_actor_init(ActorStationaryPlasma)
    par = OverrideParameters(par; kw...)

    actor_tr = ActorCoreTransport(dd, act.ActorCoreTransport, act)

    # allows users to hardwire `rho_nml` and `rho_ped` (same logic here as in ActorDynamicPlasma)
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
    actor_ped = ActorPedestal(
        dd,
        act.ActorPedestal,
        act;
        ip_from=:core_profiles,
        βn_from=:core_profiles,
        ne_from=:pulse_schedule,
        zeff_from=:pulse_schedule,
        rho_nml,
        rho_ped)

    actor_src = ActorSources(dd, act.ActorSources, act)

    actor_jt = ActorCurrent(dd, act.ActorCurrent, act; ip_from=:pulse_schedule, vloop_from=:pulse_schedule)

    actor_eq = ActorEquilibrium(dd, act.ActorEquilibrium, act; ip_from=:core_profiles)

    actor_saw = ActorSawteethSource(dd, act.ActorSawteethSource)

    if par.couple_sol
        @assert actor_ped isa ActorPedestal "ActorStationaryPlasma: couple_sol=true requires ActorPedestal"
        actor_solped = ActorSOLPedestal(dd, act.ActorSOLPedestal, act, actor_ped)
    else
        actor_solped = nothing
    end

    return ActorStationaryPlasma(dd, par, act, actor_tr, actor_ped, actor_src, actor_jt, actor_eq, actor_saw, actor_solped, Dict{Symbol,Any}())
end

function _step(actor::ActorStationaryPlasma)
    dd = actor.dd
    par = actor.par

    if par.do_plot
        pe = plot(dd.equilibrium; color=:gray, label="", coordinate=:rho_tor_norm)
        pp = plot(dd.core_profiles; color=:gray, label="")
        ps = plot(dd.core_sources; color=:gray, label="")

        println("initial")
        @printf("Jtor0  = %.2f MA/m²\n", getproperty(dd.core_profiles.profiles_1d[], :j_phi, [0.0])[1] / 1e6)
        @printf("P0     = %.2f kPa\n", getproperty(dd.core_profiles.profiles_1d[], :pressure, [0.0])[1] / 1e3)
        @printf("βn_MHD = %.2f\n", dd.equilibrium.time_slice[].global_quantities.beta_tor_norm)
        @printf("βn_tot = %.2f\n", @ddtime(dd.summary.global_quantities.beta_tor_norm.value))
        @printf("ne_ped = %.2e m⁻³\n", @ddtime(dd.summary.local.pedestal.n_e.value))
        @printf("Te_ped = %.2e eV\n", @ddtime(dd.summary.local.pedestal.t_e.value))
        @printf(" ρ_ped = %.4f\n", @ddtime(dd.summary.local.pedestal.position.rho_tor_norm))
    end

    # set actors switches specific to this workflow
    if typeof(actor.actor_eq) <: ActorCHEASE
        chease_par = actor.actor_eq.eq_actor.par
        orig_par_chease = deepcopy(chease_par)
        chease_par.rescale_eq_to_ip = true
    end

    # set Δt of the time-dependent actors
    if actor.actor_jt.par.model == :QED
        actor.actor_jt.jt_actor.par.Δt = Inf
    end
    if actor.actor_tr.par.model == :FluxMatcher
        actor.actor_tr.tr_actor.par.Δt = Inf
    end

    (par.verbose && !par.do_plot) && ProgressMeter.ijulia_behavior(:clear)
    was_logging = actor_logging(dd)
    is_logging = was_logging && !(par.verbose && !par.do_plot)
    actor_logging(dd, is_logging)
    prog = ProgressMeter.Progress((par.max_iterations + 1) * 6 + 2; dt=0.0, showspeed=true, enabled=par.verbose && !par.do_plot)
    total_error = Float64[]
    cp1d = dd.core_profiles.profiles_1d[]
    try

        if is_logging
            logging(Logging.Info, :actors, " "^workflow_depth(actor.dd) * "--------------- 1/$(par.max_iterations)")
        end

        # unless `par.max_iterations==1` we want to iterate at least twice to ensure consistency between equilibrium and profiles
        while length(total_error) < 2 || (total_error[end] > par.convergence_error)

            # get current and pressure profiles before updating them
            j_tor_before = cp1d.j_phi
            pressure_before = cp1d.pressure

            error_te_sep = stationary_pass!(actor, prog, total_error)

            # evaluate change in current and pressure profiles after the update
            j_tor = cp1d.j_phi
            dj2 = (k, x) -> (j_tor[k] .- j_tor_before[k])^2
            j2 = (k, x) -> j_tor_before[k]^2
            error_jtor = trapz(cp1d.grid.area, dj2) / trapz(cp1d.grid.area, j2)
            pressure = cp1d.pressure
            dp2 = (k, x) -> (pressure[k] .- pressure_before[k])^2
            p2 = (k, x) -> pressure_before[k]^2
            error_pressure = trapz(cp1d.grid.volume, dp2) / trapz(cp1d.grid.volume, p2)
            # the convergence history and every decision based on it use value parts only
            push!(total_error, IMAS.force_float64(sqrt(error_jtor + error_pressure + error_te_sep) / 2.0))

            if par.do_plot
                plot!(pe, dd.equilibrium; label="", coordinate=:rho_tor_norm)
                plot!(pp, dd.core_profiles; label="", legend=nothing)
                plot!(ps, dd.core_sources; label="", legend=nothing)

                @printf("\n")
                @printf(" Jtor0 = %.2f MA m²\n", cp1d.j_phi[1] / 1e6)
                @printf("    P0 = %.2f kPa\n", cp1d.pressure[1] / 1e3)
                @printf("βn_MHD = %.2f\n", dd.equilibrium.time_slice[].global_quantities.beta_tor_norm)
                @printf("βn_tot = %.2f\n", @ddtime(dd.summary.global_quantities.beta_tor_norm.value))
                @printf("ne_ped = %.2e m⁻³\n", @ddtime(dd.summary.local.pedestal.n_e.value))
                @printf("Te_ped = %.2e eV\n", @ddtime(dd.summary.local.pedestal.t_e.value))
                @printf(" ρ_ped = %.4f\n", @ddtime(dd.summary.local.pedestal.position.rho_tor_norm))
                @printf(" ϵ jtor = %.4f\n", error_jtor)
                @printf(" ϵ pres = %.4f\n", error_pressure)
                if actor.actor_solped !== nothing
                    @printf("Te_sep = %.1f eV\n", actor.actor_ped.par.Te_sep)
                    solves_separatrix_ti(actor.actor_solped.actor_sol.SOL_actor) && @printf("Ti_sep = %.1f eV\n", actor.actor_ped.par.Ti_sep)
                    @printf("ϵ Tsep = %.4f\n", error_te_sep)
                end
                @info("Iteration = $(length(total_error)) , convergence error = $(round(total_error[end],digits = 5)), threshold = $(par.convergence_error)")
            end

            if is_logging
                logging(
                    Logging.Info,
                    :actors,
                    " "^workflow_depth(actor.dd) *
                    "--------------- $(length(total_error))/$(par.max_iterations) @ $(@sprintf("%3.2f",100*total_error[end]/par.convergence_error))%"
                )
            end

            callback(actor, :iteration_end; total_error)

            if (total_error[end] > par.convergence_error) && (length(total_error) == par.max_iterations)
                if is_logging
                    @warn "Max number of iterations ($(par.max_iterations)) has been reached with convergence error of (1)$(collect(map(x->round(x,digits = 3),total_error)))($(length(total_error))) compared to threshold of $(par.convergence_error)"
                end
                break
            elseif par.max_iterations == 1
                break
            end
        end

        # with a Dual element type, converge the derivative parts at the solution just found
        if eltype(dd) <: ForwardDiff.Dual
            stationary_sensitivity!(actor, prog, total_error)
        end

    finally
        if typeof(actor.actor_eq) <: ActorCHEASE
            actor.actor_eq.eq_actor.par = orig_par_chease
        end
        actor_logging(dd, was_logging)
    end
    ProgressMeter.finish!(prog; showvalues=progress_ActorStationaryPlasma(total_error, actor))

    if par.do_plot
        display(pe)
        display(pp)
        display(ps)
    end

    return actor
end

"""
    stationary_pass!(actor::ActorStationaryPlasma, prog, total_error::Vector{Float64})

One pass of the stationary loop: sources, pedestal (SOL + pedestal if `couple_sol`), transport, current, sawteeth, equilibrium

Returns the squared relative change of the separatrix temperature(s) set by the SOL coupling (0.0 if not coupled)
"""
function stationary_pass!(actor::ActorStationaryPlasma, prog, total_error::Vector{Float64})
    dd = actor.dd
    par = actor.par

    # core_profiles, core_sources, core_transport grids from latest equilibrium
    latest_equilibrium_grids!(dd)

    # run sources to get updated current drive
    ProgressMeter.next!(prog; showvalues=progress_ActorStationaryPlasma(total_error, actor, actor.actor_src))
    finalize(step(actor.actor_src))

    error_te_sep = 0.0
    if actor.actor_solped === nothing
        # run pedestal actor
        ProgressMeter.next!(prog; showvalues=progress_ActorStationaryPlasma(total_error, actor, actor.actor_ped))
        finalize(step(actor.actor_ped))
    else
        # run SOL and pedestal actors, using the SOL separatrix Te (and Ti) as pedestal boundary condition
        # (on the first pass Te_sep jumps to the SOL value, the first pass is not part of the convergence error)
        ProgressMeter.next!(prog; showvalues=progress_ActorStationaryPlasma(total_error, actor, actor.actor_solped))
        finalize(step(actor.actor_solped; first_update=isempty(total_error)))
        if !isempty(total_error)
            error_te_sep = separatrix_change(actor.actor_solped)
        end
    end

    # run transport actor
    ProgressMeter.next!(prog; showvalues=progress_ActorStationaryPlasma(total_error, actor, actor.actor_tr))
    finalize(step(actor.actor_tr))

    # evolve j_ohmic
    ProgressMeter.next!(prog; showvalues=progress_ActorStationaryPlasma(total_error, actor, actor.actor_jt))
    finalize(step(actor.actor_jt))

    # run sawteeth actor
    ProgressMeter.next!(prog; showvalues=progress_ActorStationaryPlasma(total_error, actor, actor.actor_saw))
    finalize(step(actor.actor_saw))

    # run equilibrium actor with the updated beta
    ProgressMeter.next!(prog; showvalues=progress_ActorStationaryPlasma(total_error, actor, actor.actor_eq))
    finalize(step(actor.actor_eq))

    return error_te_sep
end

"""
    stationary_sensitivity!(actor::ActorStationaryPlasma, prog, total_error::Vector{Float64})

Converges the derivative parts of a Dual-typed dd at the stationary solution.

The stationary loop is a fixed-point iteration `x ← G(x, θ)` that is stopped on value parts, exactly as a
Float64 run. The derivatives `S = dx/dθ` of its fixed point obey `S = (∂G/∂x) S + ∂G/∂θ`, and they
converge later than the values. This function iterates that relation at the solution: it repeats the
pass with the value parts reset to the solution after every pass, so that only the derivative parts
evolve, until the derivatives of the current and pressure profiles change by less than
`convergence_error` in the same norm that the loop uses for the values, or four times `max_iterations`
extra passes are done (derivatives converge at the rate of the loop, which is usually stopped by its
iteration limit before that rate has brought the values to the threshold). The flux matcher keeps its solution during these passes and only updates its derivatives.

The history of the derivative changes is stored in `actor.ad_info[:sensitivity_error]`.
"""
function stationary_sensitivity!(actor::ActorStationaryPlasma, prog, total_error::Vector{Float64})
    dd = actor.dd
    par = actor.par
    cp1d = dd.core_profiles.profiles_1d[]
    N = IMAS.npartials(dd)

    solution = IMAS.value_dd(dd)
    fm = actor.actor_tr.par.model == :FluxMatcher ? actor.actor_tr.tr_actor : nothing

    history = Float64[]
    skipped = 0
    try
        if fm !== nothing
            fm.reuse_solution = true
        end
        for iteration in 1:(4 * max(par.max_iterations, 1))
            dj_before = partials_matrix(cp1d.j_phi)
            dp_before = partials_matrix(cp1d.pressure)

            stationary_pass!(actor, prog, total_error)
            skipped = IMAS.replace_values!(dd, solution)

            dj = partials_matrix(cp1d.j_phi)
            dp = partials_matrix(cp1d.pressure)
            area = dual_values(cp1d.grid.area)
            volume = dual_values(cp1d.grid.volume)
            change = 0.0
            for k in 1:N
                nj = trapz(area, dj[:, k] .^ 2)
                np = trapz(volume, dp[:, k] .^ 2)
                ej = nj > 0.0 ? trapz(area, (dj[:, k] .- dj_before[:, k]) .^ 2) / nj : 0.0
                ep = np > 0.0 ? trapz(volume, (dp[:, k] .- dp_before[:, k]) .^ 2) / np : 0.0
                change = max(change, sqrt(ej + ep) / 2.0)
            end
            push!(history, change)
            if change <= par.convergence_error
                break
            end
        end
    finally
        if fm !== nothing
            fm.reuse_solution = false
        end
    end
    actor.ad_info[:sensitivity_error] = history
    actor.ad_info[:sensitivity_converged] = !isempty(history) && history[end] <= par.convergence_error
    actor.ad_info[:leaves_not_reset] = skipped
    return actor
end

function progress_ActorStationaryPlasma(total_error::Vector{Float64}, actor::ActorStationaryPlasma, step_actor::Union{Nothing,AbstractActor}=nothing)
    dd = actor.dd
    par = actor.par
    cp1d = dd.core_profiles.profiles_1d[]
    tmp = [
        (par.max_iterations == 1 ? "                 iteration" : "         iteration (min 2)", "$(length(total_error))/$(par.max_iterations)"),
        ("required convergence error", par.convergence_error),
        ("       convergence history", isempty(total_error) ? "N/A" : reverse(total_error)),
        ("                     stage", step_actor === nothing ? "N/A" : "$(name(step_actor))"),
        ("                   Ip [MA]", IMAS.get_from(dd, Val(:ip), :equilibrium) / 1E6),
        ("                 Ti0 [keV]", cp1d.t_i_average[1] / 1E3),
        ("                 Te0 [keV]", cp1d.electrons.temperature[1] / 1E3),
        ("            ne0 [10²⁰ m⁻³]", cp1d.electrons.density_thermal[1] / 1E20),
        ("                 max(zeff)", maximum(cp1d.zeff)),
        ("               ω0 [krad/s]", cp1d.rotation_frequency_tor_sonic[1] / 1E3)
    ]
    return tuple(tmp...)
end
