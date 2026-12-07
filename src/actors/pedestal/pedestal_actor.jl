#= ============= =#
#  ActorPedestal  #
#= ============= =#
@actor_parameters_struct ActorPedestal{T} begin
    #== common pedestal parameters==#
    rho_nml::Entry{T} = Entry{T}("-", "Defines rho at which the no man's land region starts")
    rho_ped::Entry{T} = Entry{T}("-", "Defines rho at which the pedestal region starts") # rho_nml < rho_ped
    T_ratio_pedestal::Entry{T} =
        Entry{T}("-", "Ratio of ion to electron temperatures (or rho at which to sample for that ratio, if negative; or rho_nml-(rho_ped-rho_nml) if 0.0)"; default=1.0)
    Te_sep::Entry{T} = Entry{T}("eV", "Separatrix electron temperature"; default=80.0, check=x -> @assert x > 0 "Te_sep must be > 0")
    Ti_sep::Entry{T} = Entry{T}("eV", "Separatrix ion temperature (if not set, Ti_sep = Te_sep * Ti/Te from `T_ratio_pedestal`)"; check=x -> @assert x > 0 "Ti_sep must be > 0")
    Ti_ped_model::Switch{Symbol} = Switch{Symbol}(
        [:ratio, :increment, :heat_flux, :fingerprint],
        "-",
        "Split of the pedestal pressure between Te_ped and Ti_ped: `:ratio` Ti_ped = r Te_ped; `:increment` Ti_ped-Ti_sep = r (Te_ped-Te_sep) (r from `T_ratio_pedestal`); " *
        "`:heat_flux` pedestal power balance with χi/χe = `chi_i_over_chi_e`; `:fingerprint` pedestal power balance with χi = χi_neo + f χe (f from `fingerprint_mode`)";
        default=:ratio)
    fingerprint_mode::Switch{Symbol} = Switch{Symbol}(
        [:MHD, :MTM, :ETG, :ITG_TEM, :custom],
        "-",
        "Dominant pedestal transport mode for `Ti_ped_model=:fingerprint`, setting the turbulent χi/χe (MHD-like=1, MTM=ETG=0.1, ITG/TEM=2, `:custom`=`chi_i_over_chi_e`)";
        default=:MHD)
    chi_i_over_chi_e::Entry{T} = Entry{T}(
        "-",
        "Pedestal χi/χe for `Ti_ped_model=:heat_flux`, and turbulent χi/χe for `Ti_ped_model=:fingerprint` with `fingerprint_mode=:custom`";
        default=1.0,
        check=x -> @assert x >= 0.0 "chi_i_over_chi_e must be >= 0")
    chi_i_neo_model::Switch{Symbol} = Switch{Symbol}([:changhinton, :none], "-", "Neoclassical ion χ added to the turbulent one for `Ti_ped_model=:fingerprint`"; default=:changhinton)
    Ti_ped_self_consistent::Entry{Bool} = Entry{Bool}(
        "-",
        "For `Ti_ped_model=:heat_flux|:fingerprint` with EPED-like models: solve (bracketed bisection) for the Ti_ped that is consistent with the collisional exchange source and χi_neo recomputed on the resulting profiles. Note that the core profiles are shifted with the pedestal and do not otherwise respond";
        default=false)
    ip_from::Switch{Symbol} = switch_get_from(:ip)
    βn_from::Switch{Symbol} = switch_get_from(:βn)
    ne_from::Switch{Symbol} = switch_get_from(:ne_ped)
    zeff_from::Switch{Symbol} = switch_get_from(:zeff_ped)
    mode_transitions::Entry{Dict{Float64,Symbol}} = Entry{Dict{Float64,Symbol}}(
        "s",
        "Times at which the plasma transitions to a given mode [:L_mode, :H_mode]. If missing, the L-H transition will be based on `IMAS.satisfies_h_mode_conditions(dd)` with the `LH_power_model` power threshold."
    )
    #== actor parameters==#
    density_match::Switch{Symbol} = Switch{Symbol}([:ne_line, :ne_ped], "-", "Matching density based on ne_ped or line averaged density"; default=:ne_ped)
    model::Switch{Symbol} = Switch{Symbol}([:EPED, :WPED, :dynamic, :analytic, :replay, :none], "-", "Pressure edge model"; default=:EPED)
    rotation_model::Switch{Symbol} = Switch{Symbol}(
        [:linear, :replay, :nn_pedestal, :none],
        "-",
        "Rotation edge model: `:linear` (linear edge), `:replay` (core+edge from replay_dd), `:nn_pedestal` (use NN-predicted ω_ped, requires `ne_from=:nn_predictor`), `:none` (do nothing — preserve existing rotation profile)";
        default=:none)
    #== L to H and H to L transition model ==#
    tau_t::Entry{T} = Entry{T}("s", "Edge temperature LH transition tanh evolution time (95% of full transition)")
    tau_n::Entry{T} = Entry{T}("s", "Edge density LH transition tanh evolution time (95% of full transition)")
    density_ratio_L_over_H::Entry{T} = Entry{T}("-", "n_Lmode / n_Hmode")
    zeff_ratio_L_over_H::Entry{T} = Entry{T}("-", "zeff_Lmode / zeff_Hmode")
    LH_power_model::Switch{Symbol} = Switch{Symbol}(
        [:Martin2008, :DeLucca2026], "-",
        "L-H power threshold model used when `mode_transitions` is missing: `:Martin2008` (ITPA scaling with metallic wall, isotope, and ∇B drift corrections) or `:DeLucca2026` (first-principles scaling of arXiv:2605.00624, with density minimum)";
        default=IMAS.default_L_to_H_model)
    #== nn_predictor model and input sources ==#
    nn_model::Switch{Symbol} = Switch{Symbol}(
        [:fuse29, :fuse_efit], "-",
        "Pedestal predictor used when `ne_from=:nn_predictor`: `:fuse29` (29 actuators including the 20 coil currents) or `:fuse_efit` (no coil currents; measured Ip, 14 boundary-shape quantities of the equilibrium and the loop voltage instead)";
        default=:fuse29)
    nn_efit_form::Switch{Symbol} = Switch{Symbol}(
        [:single, :averaged], "-",
        "fuse_efit form: `:single` (one network, the frozen delivered model) or `:averaged` (eight networks averaged every tick: lower error, ~10x the cost, 1.5 GB download)";
        default=:single)
    nn_state_source::Switch{Symbol} = Switch{Symbol}(
        [:simulation, :replay], "-",
        "Source of the fuse_efit plasma-state inputs (Ip, boundary shape, loop voltage): `:simulation` (FUSE's own evolving equilibrium and current diffusion, or GSLite's when coupled through ZMQ) or `:replay` (the experimental equilibrium in `act.ActorReplay.replay_dd`, to separate the model's error from the equilibrium's)";
        default=:simulation)
    fpe_source::Switch{Symbol} = Switch{Symbol}([:zmq, :dd], "-", "Source of FPE actuator inputs for nn_predictor: `:zmq` (from ActorZMQ via dd._aux) or `:dd` (directly from dd fields, no ZMQ required)"; default=:zmq)
    nn_ped_quantities::Switch{Symbol} = Switch{Symbol}(
        [:ne_lh, :all], "-",
        "NN predictor outputs to apply: `:ne_lh` (ne_ped and L/H classification only, Te/Ti from EPED/WPED) or `:all` (ne_ped, te_ped, ti_ped, and rotation from NN)";
        default=:ne_lh)
    nn_hmode_enter::Entry{T} = Entry{T}("-", "Pedestal predictor H-mode gate: enter H-mode when the predicted hmode probability rises above this (Schmitt trigger). Missing: the model's own default, 0.7 for fuse29 (docs/GATING.md of the model), the form's balanced validation threshold for fuse_efit (0.54 for `:single`)")
    nn_hmode_exit::Entry{T} = Entry{T}("-", "Pedestal predictor H-mode gate: leave H-mode when the predicted hmode probability falls below this (must be <= nn_hmode_enter). Missing: the model's own default, 0.3 for fuse29, the form's conservative validation threshold for fuse_efit (0.50 for `:single`)")
    nn_warmup_time::Entry{Float64} = Entry{Float64}("s", "The predictor's recurrent state starts from zero (shot start). If the simulation starts mid-shot, replay the actuators from this time on the model's 50 ms grid before the first prediction so the state is warmed up (~1 s is enough). Missing: start from a zero state at the first call.")
    #== display and debugging parameters ==#
    do_plot::Entry{Bool} = act_common_parameters(; do_plot=false)
end

mutable struct ActorPedestal{D,P} <: CompoundAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorPedestal{P}}
    act::ParametersAllActors{P}
    ped_actor::Union{ActorWPED{D,P},ActorEPED{D,P},ActorAnalyticPedestal{D,P},ActorReplay{D,P},ActorNoOperation{D,P}}
    wped_actor::ActorWPED{D,P}
    eped_actor::ActorEPED{D,P}
    analytic_actor::ActorAnalyticPedestal{D,P}
    replay_actor::Union{ActorReplay{D,P},ActorNoOperation{D,P}}
    noop_actor::ActorNoOperation{D,P}
    state::Vector{Symbol}
    t_lh::Float64
    t_hl::Float64
    previous_time::Float64
    cp1d_transition::IMAS.core_profiles__profiles_1d{D}
    nn_predictor::Union{Nothing,Fuse29NN,FuseEfitNN}
    nn_prediction::Union{Nothing,NamedTuple}
end

"""
    ActorPedestal(dd::IMAS.DD, act::ParametersAllActors; kw...)

Comprehensive pedestal modeling with support for multiple models and L-H mode transitions.

This compound actor manages pedestal physics by selecting from available pedestal models
and handling mode transitions between L-mode and H-mode operation. It coordinates multiple
specialized pedestal actors and provides dynamic transition capabilities.

Available pedestal models:
- `:EPED`: EPED neural network model for pedestal predictions
- `:WPED`: Width-based energy balance pedestal model
- `:analytic`: Analytic scaling laws for spherical tokamaks
- `:dynamic`: Time-dependent L-H transitions with smoothing
- `:replay`: Replays pedestal data from experimental reference
- `:none`: No pedestal modifications

Key features:
- Automatic L-H mode detection based on power threshold criteria
- Dynamic mode transitions with configurable time constants
- Density matching options (pedestal or line-averaged)
- Rotation profile modeling (linear, experimental replay)
- Consistent Ti/Te ratio handling across all models

Mode transition physics:
- Supports user-defined transition times or automatic power threshold detection
- Smooth temporal evolution using tanh functions with configurable time scales
- Separate evolution times for temperature and density transitions
- Configurable density and Zeff ratios between L-mode and H-mode

Split of the pedestal pressure between electrons and ions (`Ti_ped_model`, for `:EPED`, `:WPED`, `:analytic`, `:dynamic`):
- `:ratio` (default): Ti_ped = r Te_ped, with r from `T_ratio_pedestal`
- `:increment`: Ti_ped - Ti_sep = r (Te_ped - Te_sep), so a separatrix Ti ≠ Te (e.g. from ActorSOLWidth) carries to the pedestal top
- `:heat_flux`: pedestal power balance ΔT = Q Δr / (e n χ S) for each channel, with the power crossing the pedestal
  top from `dd.core_sources` and χi/χe = `chi_i_over_chi_e`
- `:fingerprint`: as `:heat_flux` but with χi = χi_neo + f χe, where χi_neo is Chang-Hinton (`chi_i_neo_model`) and
  f is the turbulent χi/χe of the dominant pedestal mode (`fingerprint_mode`, see `FUSE.PEDESTAL_FINGERPRINTS`)

For EPED-like models χe is the value that makes the temperature increments match the predicted pedestal pressure;
for WPED it follows from the optimized Te_ped. By default the power crossing the pedestal and χi_neo are those of the
profiles before the pedestal update: with `Ti_ped_self_consistent=true` (EPED-like models only) Ti_ped is solved for
by bisection so that it is consistent with the collisional exchange source and χi_neo recomputed on the resulting profiles
(the trial Ti_ped of each evaluation is in `ti_split.Ti_ped_history`). The result (Te_ped, Ti_ped, χe, χi, inferred De/χe vs fingerprint, ...)
is stored in `actor.ped_actor.ti_split`.
"""
function ActorPedestal(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorPedestal(dd, act.ActorPedestal, act; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function ActorPedestal(dd::IMAS.DD{D}, par::FUSEparameters__ActorPedestal{P}, act::ParametersAllActors{P}; kw...) where {D<:Real,P<:Real}
    logging_actor_init(ActorPedestal)
    par = OverrideParameters(par; kw...)

    # The :ne_line branch of run_selected_pedestal_model temporarily overrides ne_from to
    # :core_profiles before calling pedestal_density_tanh, so the NN density is computed and
    # then discarded. The config still reads ne_from=:nn_predictor and nothing logs the
    # override, which makes this combination look like the NN is driving the density when it
    # is not. cases/D3D.jl selects :ne_line by default for every shot with experimental
    # profiles, so this is the default a D3D user lands on.
    if par.ne_from == :nn_predictor && par.density_match == :ne_line
        @warn "ActorPedestal: ne_from=:nn_predictor with density_match=:ne_line — the $(par.nn_model) density is " *
              "computed and then discarded (the :ne_line branch overrides ne_from to :core_profiles; the " *
              "magnitude comes from the line-averaged target instead). To let the NN drive the density set " *
              "ini.core_profiles.ne_setting=:ne_ped and act.ActorPedestal.density_match=:ne_ped *before* " *
              "FUSE.init! — init_pulse_schedule asserts the two agree."
    end

    eped_actor =
        ActorEPED(dd, act.ActorEPED; par.rho_nml, par.rho_ped, par.T_ratio_pedestal, par.Te_sep, par.ip_from, par.βn_from, ne_from=:core_profiles, zeff_from=:core_profiles,
            par.Ti_ped_model, par.fingerprint_mode, par.chi_i_over_chi_e, par.chi_i_neo_model, par.Ti_ped_self_consistent)
    wped_actor =
        ActorWPED(dd, act.ActorWPED; par.rho_nml, par.rho_ped, par.T_ratio_pedestal, par.Te_sep, par.ip_from, par.βn_from, ne_from=:core_profiles, zeff_from=:core_profiles,
            par.Ti_ped_model, par.fingerprint_mode, par.chi_i_over_chi_e, par.chi_i_neo_model, par.Ti_ped_self_consistent)
    analytic_actor =
        ActorAnalyticPedestal(
            dd,
            act.ActorAnalyticPedestal;
            par.rho_nml,
            par.rho_ped,
            par.T_ratio_pedestal,
            par.Te_sep,
            par.ip_from,
            par.βn_from,
            ne_from=:core_profiles,
            zeff_from=:core_profiles,
            par.Ti_ped_model,
            par.fingerprint_mode,
            par.chi_i_over_chi_e,
            par.chi_i_neo_model,
            par.Ti_ped_self_consistent
        )
    noop = ActorNoOperation(dd, act.ActorNoOperation)
    actor = ActorPedestal(dd, par, act, noop, wped_actor, eped_actor, analytic_actor, noop, noop, Symbol[], -Inf, -Inf, -Inf, IMAS.core_profiles__profiles_1d{D}(), nothing, nothing)
    actor.replay_actor = ActorReplay(dd, act.ActorReplay, actor)
    return actor
end

"""
    _step(actor::ActorPedestal)

Orchestrates pedestal model selection and mode transition logic.

The step function manages the complex workflow of:
1. Determining current plasma mode (L-mode, H-mode) from power balance or user input
2. Selecting and running the appropriate pedestal model
3. Handling dynamic L-H transitions with proper temporal smoothing
4. Applying rotation models if requested
5. Updating plasma profiles with pedestal boundary conditions

For dynamic mode transitions, tracks transition times and applies gradual profile
evolution to avoid numerical discontinuities.
"""
function _step(actor::ActorPedestal{D,P}) where {D<:Real,P<:Real}
    dd = actor.dd
    par = actor.par
    cp1d = dd.core_profiles.profiles_1d[]

    # separatrix boundary condition may have been changed since construction
    sync_separatrix!(actor)

    # Run the pedestal predictor (par.nn_model: fuse29 or fuse_efit) once per time
    # step. One call provides ne, Te, Ti and T_rot at rho_tor = 0.85 plus the
    # H-mode probability; the recurrent state is kept on the model's own 50 ms
    # grid (exactly one model tick per 50 ms of simulated time, however often the
    # actor is evaluated within a step).
    if par.ne_from == :nn_predictor
        pedestal_nn_predict!(actor)
    end
    if !ismissing(par, :mode_transitions)
        causal_transition_time = IMAS.nearest_causal_time(sort!(collect(keys(par.mode_transitions))), dd.global_time).causal_time
        mode = par.mode_transitions[causal_transition_time]
    elseif par.ne_from == :nn_predictor && actor.nn_prediction !== nothing
        nnp = actor.nn_prediction
        @info "t = $(dd.global_time) s | $(par.nn_model): hmode_prob = $(round(nnp.hmode_prob; digits=3)) -> $(nnp.is_h_mode ? "H" : "L")-mode, ne(ρ=$(nnp.rho_ref)) = $(round(nnp.ne; digits=3))e19 m⁻³, ticks = $(nnp.n_ticks)"
        # Hysteretic gate decided in pedestal_nn_advance! (enter > nn_hmode_enter, exit < nn_hmode_exit)
        mode = nnp.is_h_mode ? :H_mode : :L_mode
    elseif IMAS.satisfies_h_mode_conditions(dd; threshold_multiplier=1.2, model=par.LH_power_model)
        mode = :H_mode
    elseif !IMAS.satisfies_h_mode_conditions(dd; threshold_multiplier=0.8, model=par.LH_power_model)
        mode = :L_mode
    elseif isempty(actor.state)
        if IMAS.satisfies_h_mode_conditions(dd; model=par.LH_power_model)
            mode = :H_mode
        else
            mode = :L_mode
        end
    else
        mode = actor.state[end]
    end
    push!(actor.state, mode)
    @ddtime(dd.summary.global_quantities.h_mode.value = Int(mode == :H_mode))

    if par.model == :none
        actor.ped_actor = actor.noop_actor
        finalize(step(actor.ped_actor))

    elseif par.model == :replay
        actor.ped_actor = actor.replay_actor
        finalize(step(actor.ped_actor))

    else
        if par.model == :EPED
            actor.ped_actor = actor.eped_actor
            run_selected_pedestal_model(actor; density_factor=1.0, zeff_factor=1.0)

        elseif par.model == :WPED
            actor.ped_actor = actor.wped_actor
            run_selected_pedestal_model(actor; density_factor=1.0, zeff_factor=1.0)

        elseif par.model == :analytic
            actor.ped_actor = actor.analytic_actor
            run_selected_pedestal_model(actor; density_factor=1.0, zeff_factor=1.0)

        elseif par.model == :dynamic
            @assert par.ne_from in (:pulse_schedule, :nn_predictor) ":dynamic pedestal model requires `act.ActorPedestal.ne_from` ∈ (:pulse_schedule, :nn_predictor)"
            @assert actor.previous_time < dd.global_time "subsequent calls to :dynamic pedestal model require dd.global_time advance"

            if length(actor.state) < 2
                # initialization
                actor.t_lh = -Inf
                actor.t_hl = -Inf
                actor.cp1d_transition = deepcopy(cp1d)
                # save initial L-mode ratio for use in future H→L back-transitions

            elseif length(actor.state) >= 2 && actor.state[end-1:end] == [:L_mode, :H_mode]
                # L to H
                actor.t_lh = (actor.previous_time + dd.global_time) / 2.0
                actor.cp1d_transition = deepcopy(cp1d)

            elseif length(actor.state) >= 2 && actor.state[end-1:end] == [:H_mode, :L_mode]
                # H to L
                actor.t_hl = (actor.previous_time + dd.global_time) / 2.0
                actor.cp1d_transition = deepcopy(cp1d)
            end

            if mode == :L_mode
                # L-mode
                α_t = LH_dynamics(par.tau_t, actor.t_hl, dd.global_time) # from 0 -> 1
                α_n = LH_dynamics(par.tau_n, actor.t_hl, dd.global_time) # from 0 -> 1

                actor.ped_actor = actor.wped_actor
                density_factor = 1.0 * (1 - α_n) + par.density_ratio_L_over_H * α_n
                zeff_factor = 1.0 * (1 - α_n) + par.zeff_ratio_L_over_H * α_n

                run_selected_pedestal_model(actor; density_factor, zeff_factor)

                Te_now = (1 .- α_t) .* actor.cp1d_transition.electrons.temperature .+ α_t .* cp1d.electrons.temperature
                Ti_now = (1 .- α_t) .* actor.cp1d_transition.ion[1].temperature .+ α_t .* cp1d.ion[1].temperature

                cp1d.electrons.temperature = Te_now
                for ion in cp1d.ion
                    ion.temperature = Ti_now
                end

            else
                # H-mode
                α_t = LH_dynamics(par.tau_t, actor.t_lh, dd.global_time) # from 0 -> 1
                α_n = LH_dynamics(par.tau_n, actor.t_lh, dd.global_time) # from 0 -> 1

                actor.ped_actor = actor.eped_actor
                density_factor = par.density_ratio_L_over_H * (1 - α_n) + 1.0 * α_n
                zeff_factor = par.zeff_ratio_L_over_H * (1 - α_n) + 1.0 * α_n

                run_selected_pedestal_model(actor; density_factor, zeff_factor)

                Te_now = (1 .- α_t) .* actor.cp1d_transition.electrons.temperature .+ α_t .* cp1d.electrons.temperature
                Ti_now = (1 .- α_t) .* actor.cp1d_transition.ion[1].temperature .+ α_t .* cp1d.ion[1].temperature

                cp1d.electrons.temperature = Te_now
                for ion in cp1d.ion
                    ion.temperature = Ti_now
                end
            end

        end

        if par.rotation_model == :linear
            # linear pedestal rotation with zero boundary condition at the edge
            rho = cp1d.grid.rho_tor_norm
            i_nml = IMAS.argmin_abs(rho, par.rho_nml)
            i_ped = IMAS.argmin_abs(rho, par.rho_ped)
            ω_core = IMAS.freeze!(cp1d.ion[1], :rotation_frequency_tor)
            if i_nml == i_ped
                dωdr_nml = IMAS.gradient(rho, -ω_core; method=:backward)[i_nml]
            else
                dωdr_nml = (ω_core[i_nml] - ω_core[i_ped]) / (rho[i_ped] - rho[i_nml])
            end
            ω_edge_linear = (1.0 .- rho) * dωdr_nml
            ω_core[i_nml+1:end] = ω_edge_linear[i_nml+1:end]
            ω_core[1:i_nml] = ω_core[1:i_nml] .- ω_core[i_nml] .+ ω_edge_linear[i_nml]
            # ω_core is the rotation of the first ion: the ExB rotation follows from it,
            # and the rotation of the other ions from the ExB rotation, by radial force balance
            cp1d.ion[1].rotation_frequency_tor = ω_core
            IMAS.ωtor2sonic!(cp1d; ind=1)
            for ion in cp1d.ion[2:end]
                IMAS.sonic2ωtor!(cp1d, ion)
            end

        elseif par.rotation_model == :replay
            # Edge from replay, core from simulation (opposite of FluxMatcher)
            # NOTE: We must also copy ion.rotation_frequency_tor, not just sonic rotation,
            # because ion rotation is the measured quantity.
            time0 = dd.global_time
            rho = cp1d.grid.rho_tor_norm
            replay_cp1d = actor.replay_actor.replay_dd.core_profiles.profiles_1d[time0]
            i_nml = IMAS.argmin_abs(rho, par.rho_nml)
            i_ped = IMAS.argmin_abs(rho, par.rho_ped)

            # Sonic rotation: core from simulation, edge from replay, shift to match
            ω_core = IMAS.freeze!(cp1d, :rotation_frequency_tor_sonic)
            ω_edge = replay_cp1d.rotation_frequency_tor_sonic
            ω_core[i_nml+1:end] = ω_edge[i_nml+1:end]
            ω_core[1:i_nml] = ω_core[1:i_nml] .- ω_core[i_nml] .+ ω_edge[i_nml]
            cp1d.rotation_frequency_tor_sonic = ω_core

            # Ion rotation: same blending (core from simulation, edge from replay)
            for (ion, replay_ion) in zip(cp1d.ion, replay_cp1d.ion)
                if IMAS.hasdata(replay_ion, :rotation_frequency_tor)
                    ω_ion_core = IMAS.freeze!(ion, :rotation_frequency_tor)
                    ω_ion_edge = replay_ion.rotation_frequency_tor
                    ω_ion_core[i_nml+1:end] = ω_ion_edge[i_nml+1:end]
                    ω_ion_core[1:i_nml] = ω_ion_core[1:i_nml] .- ω_ion_core[i_nml] .+ ω_ion_edge[i_nml]
                    ion.rotation_frequency_tor = ω_ion_core
                end
            end
        end

    end

    actor.previous_time = dd.global_time

    return actor
end

function _finalize(actor::ActorPedestal{D,P}) where {D<:Real,P<:Real}
    dd = actor.dd

    cp1d = dd.core_profiles.profiles_1d[]
    summary_ped = dd.summary.local.pedestal
    rho = cp1d.grid.rho_tor_norm

    IMAS.enforce_quasi_neutrality!(cp1d, :electrons)

    position = 1 - IMAS.pedestal_tanh_width_half_maximum(rho, cp1d.electrons.temperature)
    @ddtime summary_ped.position.rho_tor_norm = position
    @ddtime summary_ped.n_e.value = IMAS.interp1d(rho, cp1d.electrons.density_thermal).(position)
    @ddtime summary_ped.zeff.value = IMAS.interp1d(rho, cp1d.zeff).(position)
    @ddtime summary_ped.t_e.value = IMAS.interp1d(rho, cp1d.electrons.temperature).(position)
    @ddtime summary_ped.t_i_average.value = IMAS.interp1d(rho, cp1d.t_i_average).(position)

    # uncertainty of the EPED-NN pedestal height, carried over to the pedestal temperatures
    # (σ_frac is 0.0 when the model has no uncertainty to report, in which case nothing is written)
    if actor.par.model == :EPED && actor.eped_actor.σ_frac > 0.0
        @ddtime summary_ped.t_e.value_σ = @ddtime(summary_ped.t_e.value) * actor.eped_actor.σ_frac
        @ddtime summary_ped.t_i_average.value_σ = @ddtime(summary_ped.t_i_average.value) * actor.eped_actor.σ_frac
    end

    return actor
end

"""
    LH_dynamics(τ::Float64, t_LH::Float64, t_now::Float64)

Returns a parameter that follows a tanh like response where τ represent the value of 0.95 @ τ time starting from t_LH
"""
function LH_dynamics(τ::Float64, t_LH::Float64, t_now::Float64)
    if t_LH == -Inf
        return 1.0
    elseif t_now <= t_LH
        return 0.0
    end
    α = tanh.((2pi .* (t_now .- t_LH .- τ / 2.0)) ./ τ) / 2.0 + 0.5
    α0 = tanh.((2pi .* (.-τ / 2.0)) ./ τ) / 2.0 + 0.5
    α = (α .- α0) ./ (1 - α0)
    return α
end

"""
    pedestal_density_tanh(dd::IMAS.DD, par::OverrideParameters{P,FUSEparameters__ActorPedestal{P}}; density_factor::Float64, zeff_factor::Float64) where {P<:Real}

The edge density must be defined independently of the pedestal model

The EPED and WPED models only operate on the temperature profiles
"""
function pedestal_density_tanh(dd::IMAS.DD, par::OverrideParameters{P,FUSEparameters__ActorPedestal{P}};
                               density_factor::Float64, zeff_factor::Float64,
                               nn_prediction::Union{Nothing,NamedTuple}=nothing) where {P<:Real}
    cp1d = dd.core_profiles.profiles_1d[]
    rho = cp1d.grid.rho_tor_norm

    # Throughout FUSE, the "pedestal" values are defined at rho=0.9
    rho09 = 0.9

    # density pedestal width to match the existing temperature pedestal width
    w_ped = IMAS.pedestal_tanh_width_half_maximum(rho, cp1d.electrons.temperature)

    ne_old = copy(cp1d.electrons.density_thermal)
    if par.ne_from == :nn_predictor
        @assert nn_prediction !== nothing "ne_from=:nn_predictor requires nn_prediction (call pedestal_nn_predict! first)"
        # the predictors' `ne` is the electron density AT rho_tor = nn_prediction.rho_ref (0.85),
        # valid in every regime — pin the profile there rather than at rho=0.9.
        ne_ped = _nn_float64(nn_prediction.ne) * 1e19 * density_factor
        rho_pin = nn_prediction.rho_ref
        @info "ActorPedestal: nn_predictor ne(ρ=$(rho_pin)) = $(round(IMAS.force_float64(nn_prediction.ne) * density_factor; digits=3)) x 10^19 m^-3"
    else
        ne_ped = IMAS.get_from(dd, Val(:ne_ped), par.ne_from, rho09) * density_factor
        rho_pin = rho09
    end
    cp1d.electrons.density_thermal[end] = ne_ped / 4.0
    ne = IMAS.blend_core_edge_Hmode(cp1d.electrons.density_thermal, rho, ne_ped, w_ped, par.rho_nml, par.rho_ped; method=:scale)
    cp1d.electrons.density_thermal = ne = _scale_profile_at(rho, ne, rho_pin, ne_ped)
    IMAS.unfreeze!(cp1d.electrons, :density)
    ratio = ne ./ ne_old

    for ion in cp1d.ion
        if !ismissing(ion, :density_thermal)
            ion.density_thermal = ion.density_thermal .* ratio
            ni_ped = IMAS.interp1d(rho, ion.density_thermal).(rho09)
            ion.density_thermal[end] = ni_ped / 4.0
            ni = IMAS.blend_core_edge_Hmode(ion.density_thermal, rho, ni_ped, w_ped, par.rho_nml, par.rho_ped; method=:scale)
            ion.density_thermal = IMAS.ped_height_at_09(rho, ni, ni_ped)
            IMAS.unfreeze!(ion, :density)
        end
    end

    #NOTE: Zeff can change after a pedestal actor is run, even though actors like EPED and WPED only operate on the temperature profiles.
    # This is because in FUSE the calculation of Zeff is temperature dependent.
    zeff_ped = IMAS.get_from(dd, Val(:zeff_ped), par.zeff_from, rho09) * zeff_factor
    IMAS.scale_ion_densities_to_target_zeff!(cp1d, rho09, zeff_ped)

    return nothing
end

"""
    _scale_profile_at(rho, profile, rho_at, value)

Scale `profile` so that it equals `value` at `rho_at` (generalises
`IMAS.ped_height_at_09`, which pins at rho = 0.9).
"""
function _scale_profile_at(rho::AbstractVector{<:Real}, profile::AbstractVector{<:Real}, rho_at::Real, value::Real)
    return profile ./ IMAS.interp1d(rho, profile).(rho_at) .* value
end

const PA_M3_PER_TORR_L = 0.133322 # 1 Torr·L/s = 0.133322 Pa·m³/s

"""
    fuse29_coil_convention_check(nn::Fuse29NN, coils, aux::Dict) -> Union{Nothing,String}

Warn once per dd (flag `aux[:fuse29_coil_convention_checked]`) when the F-coil currents over the
whole stored trace are implausible for DIII-D: all below 500 A (divided by the turns, the omas
D3D mapping bug live since v0.96.0, not repaired by the loader) or any above 3× the training
p99 (multiplied by the turns). A correct F-coil set peaks at 6–9 kA, a divided one near 154 A.
Returns the message, `nothing` when the currents look right.
"""
function fuse29_coil_convention_check(nn::Fuse29NN, coils, aux)
    get(aux, :fuse29_coil_convention_checked, false) && return nothing
    aux[:fuse29_coil_convention_checked] = true
    nn.actuator_ranges === nothing && return nothing
    ch = nn.actuator_ranges["channels"]
    fmax = 0.0
    p99 = 0.0
    nF = 0
    for coil in coils
        name = lowercase(strip(coil.name))
        (length(name) == 3 && name[1] == 'f' && haskey(ch, name)) || continue
        (ismissing(coil.current, :data) || isempty(coil.current.data)) && continue
        nF += 1
        fmax = max(fmax, maximum(abs, coil.current.data))
        p99 = max(p99, max(abs(Float64(ch[name]["pct"]["1"])), abs(Float64(ch[name]["pct"]["99"]))))
    end
    nF == 0 && return nothing
    msg = if fmax < 500.0
        "fuse29: F-coil currents peak at $(round(fmax; digits=1)) A over the stored trace (training p99 ≈ $(round(p99; digits=0)) A): pf_active.coil[].current looks divided by turns_with_sign (omas D3D mapping ≥ v0.96.0, gafusion/omas#449); load the shot through case_parameters(:D3D) or call repair_pf_active_omas_turns!"
    elseif fmax > 3p99
        "fuse29: F-coil currents peak at $(round(fmax; digits=0)) A over the stored trace (training p99 ≈ $(round(p99; digits=0)) A): pf_active.coil[].current looks multiplied by turns_with_sign (amp-turns, not the per-turn current)"
    else
        nothing
    end
    msg === nothing || @warn msg
    return msg
end

# Momentum carried per watt by a beam unit, relative to all its power being at the full energy: Σ_k f_k √k
# over the energy components k = 1, 2, 3 (energy E / k, speed v / √k). `fP` holds the unit's power fractions
# and `fI` its current fractions, as (component, time) arrays or `nothing`, read at samples `jP` and `jI`.
# The power fractions are used when that sample has them, else those implied by the current fractions
# (P_k ∝ f_k / k), else 1.
function _nbi_momentum_weight(fP, jP::Int, fI, jI::Int)
    for (F, j, by_current) in ((fP, jP, false), (fI, jI, true))
        (F === nothing || !(1 <= j <= size(F, 2))) && continue
        total = 0.0
        weighted = 0.0
        usable = true
        for k in axes(F, 1)
            f = F[k, j]
            if !(isfinite(f) && f >= 0.0)
                usable = false
                break
            end
            power = by_current ? f / k : f
            total += power
            weighted += power * sqrt(k)
        end
        usable && total > 0.0 && return weighted / total
    end
    return 1.0
end

# injected torque from the beam geometry, as a mean over the tick interval (time - period, time] of
# Σ_units Σ_k 2 P_k R_tang / v_k × direction, over the energy components k. A beam of power P carries
# momentum at the rate 2 P / v (P = Ṅ m v² / 2, force = Ṅ m v), as in ActorSimpleNB.
#
# This is what DIII-D's injected-torque signal (PTDATA bmstinj, the trained input) measures: in flat-top it
# reads 2.07 N·m on 193190 and 6.38 N·m on 199055, and this estimate gives 2.09 N·m and 5.85 N·m (the
# launched power in `dd` is 7 % above and 6 % below PTDATA's on those shots). With all the power at the full
# energy it would be 1.86 N·m and 5.18 N·m.
#
# Energy and fractions are read sample by sample, not at `time`: DIII-D beams are chopped, and the stored
# energy and fractions of a beam are zero while it is off, so one sample taken in an off phase would drop a
# beam that delivered power during the interval.
function _nbi_torque_estimate(dd::IMAS.DD, time::Float64, period::Float64)
    tinj = 0.0
    found = false
    fraction_data(field) = (ismissing(field, :data) || isempty(field.data)) ? nothing : field.data
    for unit in dd.nbi.unit
        (ismissing(unit.power_launched, :data) || isempty(unit.power_launched.data)) && continue
        (ismissing(unit.energy, :data) || isempty(unit.energy.data)) && continue
        isempty(unit.beamlets_group) && continue
        bg = unit.beamlets_group[1]
        ismissing(bg, :tangency_radius) && continue
        tP, P = unit.power_launched.time, unit.power_launched.data
        tE, E = unit.energy.time, unit.energy.data
        (isempty(tP) || length(tP) != length(P) || length(tE) != length(E)) && continue
        E_peak = maximum(E)
        E_peak > 0.0 || continue
        A = ismissing(unit.species, :a) ? 2.0 : unit.species.a
        dir = ismissing(bg, :direction) ? 1 : (bg.direction == 0 ? 1 : sign(bg.direction))
        fP = fraction_data(unit.beam_power_fraction)
        fI = fraction_data(unit.beam_current_fraction)
        nP = fP === nothing ? 0 : size(fP, 2)
        nI = fI === nothing ? 0 : size(fI, 2)
        tfP = (nP == 0 || ismissing(unit.beam_power_fraction, :time)) ? Float64[] : unit.beam_power_fraction.time
        tfI = (nI == 0 || ismissing(unit.beam_current_fraction, :time)) ? Float64[] : unit.beam_current_fraction.time
        # sample of another trace (n samples at times tx) that goes with power sample i
        at(tx, n, i) = n == length(tP) ? i : (length(tx) == n ? clamp(searchsortedlast(tx, tP[i]), 1, n) : clamp(i, 1, n))

        i1 = searchsortedlast(tP, time - period) + 1
        i2 = searchsortedlast(tP, time)
        if i2 < i1   # no sample in the interval: the latest one at or before `time` (the first one before the record starts)
            i1 = i2 = clamp(i2, 1, length(tP))
        end
        acc = 0.0
        for i in i1:i2
            P[i] > 0.0 || continue
            Ei = E[at(tE, length(E), i)]
            Ei > 0.0 || (Ei = E_peak)
            vb = sqrt(2.0 * Ei * IMAS.mks.e / (A * IMAS.mks.m_u)) # energy in eV
            weight = _nbi_momentum_weight(fP, nP == 0 ? 0 : at(tfP, nP, i), fI, nI == 0 ? 0 : at(tfI, nI, i))
            acc += 2.0 * P[i] / vb * bg.tangency_radius * dir * weight
        end
        tinj += acc / (i2 - i1 + 1)
        found = true
    end
    return found ? tinj : nothing
end

# ── Input sourcing shared by the pedestal predictors (fuse29 and fuse_efit) ──

# Latest causal sample (t_i <= time) of a `(times=..., values=...)` record that ActorZMQ keeps in
# dd._aux; falls back to the first sample if all entries are in the future (e.g. just after a rewind).
function _nn_aux_value_at(aux, key::Symbol, time::Float64)
    haskey(aux, key) || return nothing
    rec = aux[key]
    (hasproperty(rec, :times) && hasproperty(rec, :values)) || return nothing
    isempty(rec.times) && return nothing
    idx = findlast(τ -> τ <= time + 1e-9, rec.times)
    idx === nothing && (idx = 1)
    return rec.values[idx]
end

# Mean of the samples of such a record over the tick interval (time - period, time], the same convention as
# `_nn_window_mean` for the `:dd` source; the latest causal sample when the interval holds none (a host that
# exchanges less often than once per tick). One sample per tick gives that sample.
function _nn_aux_window_mean(aux, key::Symbol, time::Float64, period::Float64)
    haskey(aux, key) || return nothing
    rec = aux[key]
    (hasproperty(rec, :times) && hasproperty(rec, :values)) || return nothing
    isempty(rec.times) && return nothing
    idx = findall(τ -> time - period + 1e-9 < τ <= time + 1e-9, rec.times)
    isempty(idx) && return _nn_aux_value_at(aux, key, time)
    return sum(rec.values[idx]) / length(idx)
end

function _nn_interp_at(t::AbstractVector, y::AbstractVector, time::Float64, scheme::Symbol)
    (isempty(t) || length(t) != length(y)) && return nothing
    length(t) == 1 && return y[1]
    return IMAS.interp1d(t, y, scheme)(time)
end

# Mean of `y` over the tick interval (time - period, time], for sources that are
# modulated faster than the tick. Point-sampling those is not a coarse estimate but
# a wrong one: DIII-D beams are chopped, and because the chop period divides the
# 50 ms tick the sample lands on the same phase every tick — for shot 200000 that
# reads 0 MW at every tick from t = 2.5 to 4.0 s while the true mean is 0.95 MW.
# The training convention is a windowed mean as well (IO_CONTRACT.md: actuators are
# a 3-tap causal box over 20 ms samples, i.e. ~(t_k - 60 ms, t_k]).
# Falls back to point sampling when the trace is too coarse to average.
function _nn_window_mean(t::AbstractVector, y::AbstractVector, time::Float64, period::Float64)
    (isempty(t) || length(t) != length(y)) && return nothing
    length(t) == 1 && return y[1]
    lo = time - period
    n = 0
    acc = zero(float(eltype(y)))
    @inbounds for k in eachindex(t)
        if lo < t[k] <= time
            acc += y[k]
            n += 1
        end
    end
    n == 0 && return _nn_interp_at(t, y, time, :constant)
    return acc / n
end

"""
    _pedestal_nn_common_actuators(dd::IMAS.DD; source::Symbol, time::Float64, period::Float64) -> Dict{String,Float64}

The actuator channels that fuse29 and fuse_efit share, for the `period` interval
ending at `time`, in the models' physical units. Only channels that have a
source appear in the result:

| key | units | `:zmq` | `:dd` |
|---|---|---|---|
| `pinj` | MW | `dd._aux[:zmq_Pnbi]` (W) / 1e6 | Σ `dd.pulse_schedule.nbi.unit[].power.reference` (W) / 1e6, window mean |
| `tinj` | N·m | Σ `dd._aux[:zmq_tinj_per_beam]`; else Σ NBI `core_sources` `torque_tor` within one tick of `time`; else the beam geometry as `:dd` | injected torque from the beam geometry, Σ `dd.nbi.unit[]` Σ_k 2 P_k R_tang / v_k × direction over the energy components (window mean of the launched power); without beam data, Σ NBI `core_sources` `torque_tor` within one tick of `time` |
| `ech` | MW | `dd._aux[:zmq_Pech]` (W) / 1e6 | Σ `dd.pulse_schedule.ec.beam[].power_launched.reference` (W) / 1e6, window mean; without EC in the pulse schedule Σ `dd.ec_launchers.beam[].power_launched` |
| `gasa_cal..gase_cal` | Torr·L/s | `dd._aux[:zmq_gas[a-e]_cal]` | `dd.pulse_schedule.density_control.valve[]` named `GASA..GASE`, `flow_rate.reference`; without scheduled flows `dd.gas_injection.valve[]`, `flow_rate` (Pa·m³/s → Torr·L/s, window mean) |
| `bt` | T (signed) | `dd.equilibrium.vacuum_toroidal_field.b0` at `time` | same |
"""
function _pedestal_nn_common_actuators(dd::IMAS.DD; source::Symbol, time::Float64, period::Float64)
    vals = Dict{String,eltype(dd)}()   # dual numbers of a dual dd keep their derivatives
    aux = getfield(dd, :_aux)

    function _set!(name::AbstractString, value)
        value === nothing && return
        isfinite(value) || return
        vals[name] = value
        return
    end
    _window_mean(t, y) = _nn_window_mean(t, y, time, period)

    if source == :dd
        # pinj — total NBI power from pulse_schedule (W -> MW)
        if !isempty(dd.pulse_schedule.nbi.unit) && !isempty(dd.pulse_schedule.nbi.time)
            Pnbi = 0.0
            found = false
            for unit in dd.pulse_schedule.nbi.unit
                if !ismissing(unit.power, :reference) && !isempty(unit.power.reference)
                    v = _window_mean(dd.pulse_schedule.nbi.time, unit.power.reference)
                    v === nothing && continue
                    Pnbi += v
                    found = true
                end
            end
            found && _set!("pinj", Pnbi / 1e6)
        end

        # ech — total EC power (W -> MW): the scheduled launched power, as for the beams; without EC in the pulse
        # schedule the launched power in ec_launchers (in a time-dependent simulation the EC actor writes that one
        # at each step from the pulse schedule, smoothed and clipped)
        ps_ec = dd.pulse_schedule.ec
        Pech = 0.0
        found = false
        if !ismissing(ps_ec, :time) && !isempty(ps_ec.time)
            for beam in ps_ec.beam
                if !ismissing(beam.power_launched, :reference) && !isempty(beam.power_launched.reference)
                    v = _window_mean(ps_ec.time, beam.power_launched.reference)
                    v === nothing && continue
                    Pech += v
                    found = true
                end
            end
        end
        if !found
            for beam in dd.ec_launchers.beam
                if !ismissing(beam, :power_launched) && !isempty(beam.power_launched.time)
                    v = _window_mean(beam.power_launched.time, beam.power_launched.data)
                    v === nothing && continue
                    Pech += v
                    found = true
                end
            end
        end
        found && _set!("ech", max(0.0, Pech) / 1e6)      # a measured schedule has noise around zero

        # gasa..gase_cal — gas valve flows (IMAS Pa·m³/s -> Torr·L/s), when the loader provides them.
        # From the pulse schedule when it carries them, as for the beam power: a time-dependent simulation trims
        # every time series of `dd` but the pulse schedule to its start time, and no actor evolves the valves, so
        # `dd.gas_injection` would hold each flow at its value at the start of the simulation for the whole run.
        dc = dd.pulse_schedule.density_control
        scheduled = !ismissing(dc, :time) && any(!ismissing(valve.flow_rate, :reference) && !isempty(valve.flow_rate.reference) for valve in dc.valve)
        if scheduled
            for valve in dc.valve
                (ismissing(valve, :name) || ismissing(valve.flow_rate, :reference)) && continue
                m = match(r"^GAS([A-E])", uppercase(strip(valve.name)))
                m === nothing && continue
                v = _window_mean(dc.time, valve.flow_rate.reference)
                v === nothing && continue
                _set!("gas$(lowercase(m.captures[1]))_cal", v / PA_M3_PER_TORR_L)
            end
        else
            for valve in dd.gas_injection.valve
                m = match(r"^GAS([A-E])", uppercase(strip(valve.name)))
                m === nothing && continue
                if !ismissing(valve.flow_rate, :data) && !isempty(valve.flow_rate.data)
                    v = _window_mean(valve.flow_rate.time, valve.flow_rate.data)
                    v === nothing && continue
                    _set!("gas$(lowercase(m.captures[1]))_cal", v / PA_M3_PER_TORR_L)
                end
            end
        end

    elseif source == :zmq
        # means over the tick, as for the `:dd` source and as in the training data: a sample taken at the
        # exchange time alone can sit on the same phase of a modulated source at every tick
        let v = _nn_aux_window_mean(aux, :zmq_Pnbi, time, period); v === nothing || _set!("pinj", v / 1e6); end
        let v = _nn_aux_window_mean(aux, :zmq_Pech, time, period); v === nothing || _set!("ech", v / 1e6); end
        for (k, name) in zip(
                (:zmq_gasa_cal, :zmq_gasb_cal, :zmq_gasc_cal, :zmq_gasd_cal, :zmq_gase_cal),
                ("gasa_cal",    "gasb_cal",    "gasc_cal",    "gasd_cal",    "gase_cal"))
            v = _nn_aux_window_mean(aux, k, time, period)
            v === nothing || _set!(name, v)
        end

    else
        error("pedestal NN inputs: source must be :zmq or :dd, got $(repr(source))")
    end

    # tinj — the *injected* torque, which is what the models were trained on (PTDATA bmstinj). In :zmq mode
    # that is the measured value streamed by GSLite (dd._aux[:zmq_tinj_per_beam], summed over beams), with
    # the model torque in core_sources (NBI identifier index = 2) and then the beam geometry as fallbacks,
    # as before. In :dd mode it is the beam-geometry estimate from the launched power first, which follows
    # the measurement to +1 % (193190) and -8 % (199055), and the model torque only without beam data: that
    # is the torque the beam actor deposits, and on 199055 it was 16 % to 22 % above bmstinj, enough to
    # raise the predicted pedestal rotation by 2 to 4 krad/s in both models.
    # The beam actor itself is never rescaled: its energy/particles/current/momentum outputs stay mutually
    # consistent, and only this NN input is pinned to the injected torque.
    tinj_set = false
    if source == :zmq
        let v = _nn_aux_window_mean(aux, :zmq_tinj_per_beam, time, period)
            if v !== nothing
                _set!("tinj", sum(v))
                tinj_set = true
            end
        end
    end
    if !tinj_set && source == :dd
        v = _nbi_torque_estimate(dd, time, period)
        if v !== nothing
            _set!("tinj", v)
            tinj_set = true
        end
    end
    # Model torque only when core_sources were computed within one tick of `time`:
    # on an experimental dd straight from init! they exist at simulation_start only,
    # and holding that value for the whole shot (0.11 N m on 200000 with 3.5 MW of
    # beams) would be far off.
    tinj = 0.0
    found_tinj = false
    for src in dd.core_sources.source
        if src.identifier.index == 2 && !isempty(src.global_quantities)
            gq_times = [gq.time for gq in src.global_quantities]
            k = argmin(abs.(gq_times .- time))
            abs(gq_times[k] - time) <= period + 1e-9 || continue
            gq = src.global_quantities[k]
            if !ismissing(gq, :torque_tor)
                tinj += gq.torque_tor
                found_tinj = true
            end
        end
    end
    if !tinj_set && found_tinj
        _set!("tinj", tinj)
    elseif !tinj_set
        v = _nbi_torque_estimate(dd, time, period)
        v === nothing || _set!("tinj", v)
    end

    # bt — signed vacuum toroidal field at `time` for both paths
    # (b0's time coordinate is dd.equilibrium.time, resolved by get_time_array)
    let vtf = dd.equilibrium.vacuum_toroidal_field
        if !ismissing(vtf, :b0) && !isempty(vtf.b0)
            v = try
                IMAS.get_time_array(vtf, :b0, time, :constant)
            catch
                time <= dd.equilibrium.time[1] ? vtf.b0[1] : vtf.b0[end]
            end
            _set!("bt", v)
        end
    end

    return vals
end

"""
    build_fuse29_actuators(nn::Fuse29NN, dd::IMAS.DD; source::Symbol=:zmq, time::Float64=dd.global_time) -> (u::Vector{Float32}, live::Vector{Bool})

Assemble the 29-channel fuse29 actuator vector, in **raw physical units** and
in `FUSE29_ACTUATOR_NAMES` order, for the 50 ms interval ending at `time`.
Channels with no source are left at the training-split **median** (the model
authors' recommended stand-in; the mean vector is jointly unphysical and zeros
put the coil channels several sigma out) and their `live` flag stays `false`.

`source = :zmq` reads the live GSLite signals stored in `dd._aux` by
`ActorZMQ.receive!` (mean of the samples in the tick ending at `time`, else the latest causal sample); `source = :dd` reads
standard IMAS fields (no ZMQ required).

| channel | units | `:zmq` | `:dd` |
|---|---|---|---|
| `pinj` | MW | `dd._aux[:zmq_Pnbi]` (W) / 1e6 | Σ `dd.pulse_schedule.nbi.unit[].power.reference` (W) / 1e6 |
| `tinj` | N·m | Σ `dd._aux[:zmq_tinj_per_beam]` (measured, from GSLite wire; fallbacks: model `torque_tor`, then the beam geometry) | injected torque from the beam geometry, Σ `dd.nbi.unit[]` Σ_k 2 P_k R_tang / v_k × direction over the energy components (window mean of the launched power); without beam data, Σ `dd.core_sources` NBI (`identifier.index == 2`) `global_quantities` `torque_tor` at `time` (within one tick) |
| `ech_total` | MW † | `dd._aux[:zmq_Pech]` (W) / 1e6 | Σ `dd.pulse_schedule.ec.beam[].power_launched.reference` (W) / 1e6; without EC in the pulse schedule Σ `dd.ec_launchers.beam[].power_launched` |
| `f1a..f9b` | A | `dd._aux[:zmq_I_coil][7..24]` (PCF1A..PCF9B) | `replay_dd.pf_active.coil` (else `dd`) named `F1A..F9B`, `current` as stored (the IMAS per-turn current is the PTDATA signal; see the convention note) |
| `ecoila`, `ecoilb` | A | `dd._aux[:zmq_I_coil][1]`, `[4]` (PCECOILA, PCECOILB) | `replay_dd.pf_active.coil` (else `dd`) named `ECOILA`, `ECOILB`, as stored |
| `gasa_cal..gase_cal` | Torr·L/s | `dd._aux[:zmq_gas[a-e]_cal]` | `dd.pulse_schedule.density_control.valve[]` named `GASA..GASE`, `flow_rate.reference`; without scheduled flows `dd.gas_injection.valve[]`, `flow_rate` (Pa·m³/s → Torr·L/s, window mean) |
| `bt` | T (signed) | `dd.equilibrium.vacuum_toroidal_field.b0` at `time` | same |

`I_coil` is the 24-element PCS coil-current vector (PCECOILA, PCE89DN, PCE567UP,
PCECOILB, PCE89UP, PCE567DN, PCF1A..PCF9A, PCF1B..PCF9B); the internal C-coil
segments at 2,3,5,6 are not model inputs.

† `ech_total` carries a scale factor inherited from the upstream DIII-D
pipeline: its training p99 is ~30 "MW", above the installed ECH power, and the
median is 0. A nominal-MW value sits inside the training distribution, so pass
MW and let `fuse29_check_units` judge; treat a mismatch on this channel as
expected rather than as evidence the wiring is wrong.

The predecessor's `pohm`, `ip` and `ipspr15v` inputs are gone: they are plasma
responses, not commands, and fuse29 deliberately does not take them.

Coil-current convention: IMAS stores `pf_active.coil[].current` per turn, and for the DIII-D
F-coils (one 55–58-turn element) that per-turn current is the PTDATA signal itself: a
free-boundary refit of the EFIT02 boundary (shot 200000, 3.04 s) needs F6A = −227.7 kA-turns
= −4.14 kA × 55, the undivided PTDATA value, on every F-coil. fuse29 was trained on PTDATA,
so the current is read as stored. The omas D3D mapping divides the F-coil PTDATA by the turns
(gafusion/omas#449: added as dead code in v0.92.0, live since v0.96.0, 2026-04-08), so a dd exported with it (FDP export,
any fetch on a released omas) carries F-coils 55–58× too small; `case_parameters(:D3D)`
repairs that (`repair_pf_active_omas_turns!`) and `fuse29_coil_convention_check` warns once
per dd when the F-coil currents are implausible either way. Verified on shots 199055 and
200000 (FDP exports): H-mode gate agreement with the LH analysis 99 % / 97 % with repaired
currents, 14 % / 58 % with the divided ones.
"""
function build_fuse29_actuators(nn::Fuse29NN, dd::IMAS.DD; source::Symbol=:zmq, time::Float64=dd.global_time,
                                replay_dd::Union{Nothing,IMAS.DD}=nothing)
    u = fuse29_median_actuators(nn)
    if eltype(dd) <: ForwardDiff.Dual
        u = convert(Vector{eltype(dd)}, u)   # the actuators keep their derivatives; `fuse29_step` then runs the Julia graph
    end
    live = falses(FUSE29_N_ACTUATORS)
    aux = getfield(dd, :_aux)

    function _set!(name::AbstractString, value)
        value === nothing && return
        isfinite(value) || return
        idx = findfirst(==(name), nn.actuator_names)
        idx === nothing && error("build_fuse29_actuators: channel \"$name\" is not in the bundle contract")
        u[idx] = value
        live[idx] = true
        return
    end

    # heating, torque, fuelling and field: shared with fuse_efit (`ech` is fuse29's `ech_total`)
    for (name, value) in _pedestal_nn_common_actuators(dd; source, time, period=nn.period_s)
        _set!(name == "ech" ? "ech_total" : name, value)
    end

    if source == :dd
        # coil currents from dd.pf_active — DIII-D names as loaded from the OMFIT/D3D machine mapping
        coil_name_map = Dict(
            "ECOILA" => "ecoila", "ECOILB" => "ecoilb",
            "F1A" => "f1a", "F2A" => "f2a", "F3A" => "f3a", "F4A" => "f4a", "F5A" => "f5a",
            "F6A" => "f6a", "F7A" => "f7a", "F8A" => "f8a", "F9A" => "f9a",
            "F1B" => "f1b", "F2B" => "f2b", "F3B" => "f3b", "F4B" => "f4b", "F5B" => "f5b",
            "F6B" => "f6b", "F7B" => "f7b", "F8B" => "f8b", "F9B" => "f9b"
        )
        # Prefer the experimental coil currents when a replay dd is available. The
        # free-boundary solver overwrites dd.pf_active.coil[].current every step
        # (ActorFRESCO._finalize -> VacuumFields.set_current_per_turn!), and in :dd
        # mode nothing constrains that solve to the real machine: recovering "some"
        # coil set that reproduces the boundary is an underdetermined problem, so the
        # currents it lands on are physically fine but unrelated to PTDATA — on shot
        # 199055 they run from 9x too large to sign-flipped. The contract wants the
        # PTDATA point, which is what the replay dd still carries. Reading it back
        # took the mode gate from 75/100 to 100/100 and ne from 26.2% to 12.7%.
        coil_source = replay_dd === nothing ? dd.pf_active.coil : replay_dd.pf_active.coil
        isempty(coil_source) && (coil_source = dd.pf_active.coil)
        for coil in coil_source
            ch_name = get(coil_name_map, uppercase(strip(coil.name)), nothing)
            ch_name === nothing && continue
            if !ismissing(coil.current, :data) && !isempty(coil.current.data)
                # As stored: the IMAS per-turn current of a DIII-D F-coil is the PTDATA signal
                # (see the convention note in the docstring). A dd exported by the omas D3D
                # mapping of v0.96.0+ holds PTDATA / turns (F6A -53.6 A instead of -3065 A on
                # 199055) and must be repaired by the loader first. Coils are the strongest
                # channel group for ne (f6b: dne = 3.22 in sensitivity_s0.json, four times pinj).
                v = _nn_interp_at(coil.current.time, coil.current.data, time, :linear)
                v === nothing && continue
                _set!(ch_name, v)
            end
        end
        fuse29_coil_convention_check(nn, coil_source, aux)

    elseif source == :zmq
        let v = _nn_aux_value_at(aux, :zmq_I_coil, time)
            if v !== nothing
                length(v) >= 1 && _set!("ecoila", v[1])
                length(v) >= 4 && _set!("ecoilb", v[4])
                f_names = ("f1a", "f2a", "f3a", "f4a", "f5a", "f6a", "f7a", "f8a", "f9a",
                           "f1b", "f2b", "f3b", "f4b", "f5b", "f6b", "f7b", "f8b", "f9b")
                for (k, name) in enumerate(f_names)
                    length(v) >= 6 + k || break
                    _set!(name, v[6+k])
                end
            end
        end
    end

    return u, live
end

"""
    fuse29_predict!(actor::ActorPedestal)

Advance the fuse29 pedestal predictor to `dd.global_time` and store the result
in `actor.nn_prediction`. Loads the model lazily (cached per process) and keeps
the per-shot recurrent state in `dd._aux[:fuse29]` (a [`Fuse29Tracker`](@ref)),
so the model sees exactly one tick per 50 ms of simulated time regardless of
how often the actor is evaluated: catch-up ticks when the host step is longer
than 50 ms, zero-order hold when it is shorter, re-step from the last committed
state on a repeated/iterated step, and a fresh zero state (with a warning) when
time is rewound. `par.nn_warmup_time` replays the actuators from that time on
the first call so a mid-shot start does not begin from a cold state (the model
needs ~1 s to settle from zeros).

The H-mode gate defaults to enter > 0.7, leave < 0.3 (`nn_hmode_enter` /
`nn_hmode_exit` override it). Every tick is also recorded in
`dd._aux[:pedestal_nn_history]` (see [`pedestal_nn_history`](@ref)).

`nn_prediction` fields: `ne` (1e19 m⁻³), `te_ped`, `ti_ped` (keV), `t_rot_ped`
(krad/s) — profile values at `rho_ref` = 0.85, valid in every regime;
`neped_prmtan`, `teped_prmtan`, `rho_sym`, `ne_top_loc` — tanh-fit pedestal
height/location, `NaN` unless `is_h_mode`; `hmode_prob`, `is_h_mode` (Schmitt
trigger with `nn_hmode_enter`/`nn_hmode_exit`), `raw`, `rho_ref`, `time`, `n_ticks`.
"""
function fuse29_predict!(actor::ActorPedestal)
    dd = actor.dd
    par = actor.par

    if !(actor.nn_predictor isa Fuse29NN)
        actor.nn_predictor = load_pedestal_nn()
        @info "ActorPedestal: loaded fuse29 pedestal predictor $(actor.nn_predictor)"
    end
    nn = actor.nn_predictor::Fuse29NN
    aux = getfield(dd, :_aux)
    # experimental dd kept aside by init!, still holding the PTDATA coil currents
    replay_dd = ismissing(actor.act.ActorReplay, :replay_dd) ? nothing : actor.act.ActorReplay.replay_dd
    t_now = dd.global_time
    eps = 1e-3 * nn.period_s

    tr = get(aux, :fuse29, nothing)
    if !(tr isa Fuse29Tracker) || t_now < tr.committed_time - eps
        if tr isa Fuse29Tracker
            @warn "ActorPedestal: fuse29 time rewound from $(tr.committed_time) s to $t_now s; restarting the recurrent state from zero"
        end
        t_start = t_now - nn.period_s
        if !ismissing(par, :nn_warmup_time)
            t_start = min(par.nn_warmup_time, t_start)
        end
        tr = Fuse29Tracker(nn, t_start)
        aux[:fuse29] = tr
        # Hand-off time: ticks before this are replay, ticks from here on are live.
        aux[:fuse29_handoff] = t_now
    end
    handoff = get(aux, :fuse29_handoff, t_now)

    last_u = fill(NaN32, FUSE29_N_ACTUATORS)
    function actuators_at(t::Float64)
        # Warm-up (replay) steps read FUSE's own stored experimental traces even when
        # the live path is :zmq. GSLite pushes current values only, so `dd._aux` holds
        # no pre-history and a :zmq warm-up would feed the training median on all 29
        # channels, which is worse than not warming up at all. `dd` carries the whole
        # shot from `init!`, so the replay phase can source from it and the live phase
        # switches to the wire at hand-off.
        src = t < handoff - eps ? :dd : par.fpe_source
        u, live = build_fuse29_actuators(nn, dd; source=src, time=t, replay_dd)
        u_values = eltype(u) <: ForwardDiff.Dual ? IMAS.force_float64.(u) : u
        if !tr.units_checked && src == par.fpe_source
            tr.units_checked = true
            for w in fuse29_check_units(nn, u_values)
                @warn "ActorPedestal: fuse29 unit check — $w"
            end
            missing_ch = [String(name) for (name, l) in zip(nn.actuator_names, live) if !l]
            if !isempty(missing_ch)
                @warn "ActorPedestal: fuse29 channels with no `$(par.fpe_source)` source, held at the training median: $(join(missing_ch, ", "))"
            end
        end
        exc = fuse29_in_distribution(nn, u_values)
        isempty(exc) || @debug "ActorPedestal: fuse29 actuators outside training p1..p99 at t=$t s" excursions = exc
        last_u .= u_values
        return u
    end

    enter = ismissing(par, :nn_hmode_enter) ? FUSE29_HMODE_ENTER : Float64(par.nn_hmode_enter)
    exit = ismissing(par, :nn_hmode_exit) ? min(FUSE29_HMODE_EXIT, enter) : Float64(par.nn_hmode_exit)
    pred, is_h, n = fuse29_advance!(tr, nn, t_now, actuators_at; hmode_enter=enter, hmode_exit=exit)
    actor.nn_prediction = fuse29_prediction(nn, pred, is_h; time=t_now, n_ticks=n)
    pedestal_nn_record!(aux, :fuse29, nn.actuator_names, String[], nn.head_names, t_now, last_u, Float32[], pred, is_h, n)
    return actor
end

"""
    pedestal_nn_apply!(actor::ActorPedestal)

When `par.ne_from == :nn_predictor` and `par.nn_ped_quantities == :all`, blend
the predicted (fuse29 or fuse_efit) edge temperatures and rotation into `cp1d` on top of
whatever the underlying pedestal actor produced, so downstream consumers (and
`_finalize`'s `dd.summary.local.pedestal` writes) reflect them.

- `nn_prediction.te_ped`    (keV at rho_ref) -> `cp1d.electrons.temperature`
- `nn_prediction.ti_ped`    (keV at rho_ref) -> every `cp1d.ion[*].temperature`
- `nn_prediction.t_rot_ped` (krad/s at rho_ref) -> every `cp1d.ion[*].rotation_frequency_tor`,
   ONLY when `par.rotation_model == :nn_pedestal` (explicit opt-in). The default
   `:none` leaves rotation untouched.

These heads are profile values at `rho_ref` (0.85) and are valid in every
regime: in H-mode the profile is given a tanh pedestal and pinned to the NN
value at `rho_ref`; in L-mode the edge is scaled WPED-style
(`IMAS.blend_core_edge_Lmode`) to hit the NN value at `rho_ref`, without
manufacturing a pedestal.
"""
function pedestal_nn_apply!(actor::ActorPedestal)
    par = actor.par
    nn = actor.nn_prediction
    (par.ne_from == :nn_predictor && nn !== nothing) || return actor

    # When :ne_lh, Te/Ti/rotation come from EPED/WPED; NN used only for ne and L/H.
    if par.nn_ped_quantities == :ne_lh
        return actor
    end

    is_h_mode = !isempty(actor.state) && actor.state[end] == :H_mode
    cp1d = actor.dd.core_profiles.profiles_1d[]
    rho = cp1d.grid.rho_tor_norm
    rho_ref = nn.rho_ref
    w_ped = IMAS.pedestal_tanh_width_half_maximum(rho, cp1d.electrons.temperature)

    # Snapshot Ti/Te ratio *before* we mutate Te so the Ti separatrix boundary
    # stays consistent with the post-ped_actor profiles.
    Ti_over_Te = ti_te_ratio(cp1d, par.T_ratio_pedestal, par.rho_nml, par.rho_ped)

    function _apply_edge(profile::AbstractVector, value_eV::Real, sep::Real)
        prof = copy(profile)
        prof[end] = sep
        if is_h_mode
            prof = IMAS.blend_core_edge_Hmode(prof, rho, value_eV, w_ped, par.rho_nml, par.rho_ped; method=:scale)
            return _scale_profile_at(rho, prof, rho_ref, value_eV)
        else
            return IMAS.blend_core_edge_Lmode(prof, rho, value_eV, rho_ref)
        end
    end

    Te_ped_keV = nn.te_ped
    if isfinite(Te_ped_keV) && Te_ped_keV > 0
        cp1d.electrons.temperature = _apply_edge(cp1d.electrons.temperature, Te_ped_keV * 1e3, Float64(par.Te_sep))
    end

    Ti_ped_keV = nn.ti_ped
    if isfinite(Ti_ped_keV) && Ti_ped_keV > 0
        Ti_sep = Float64(separatrix_ti(par, Ti_over_Te))
        for ion in cp1d.ion
            if !ismissing(ion, :temperature)
                ion.temperature = _apply_edge(ion.temperature, Ti_ped_keV * 1e3, Ti_sep)
            end
        end
    end

    # rotation_frequency_tor can be negative, so we cannot use blend_core_edge_Hmode
    # (which uses log internally — see the :replay rotation branch in _step).
    # Use a simple scale-to-target at rho_ref, falling back to a constant offset
    # if the existing trace passes through zero there. We also refresh
    # cp1d.rotation_frequency_tor_sonic so FINN's
    # `profile_from_rotation_shear_transport` sees the NN pedestal value as BC.
    T_rot_krads = nn.t_rot_ped
    if isfinite(T_rot_krads) && par.rotation_model == :nn_pedestal
        ω_ped = T_rot_krads * 1e3
        any_ion_rot = false
        for ion in cp1d.ion
            if !ismissing(ion, :rotation_frequency_tor)
                ω = copy(ion.rotation_frequency_tor)
                ω_at_ref = IMAS.interp1d(rho, ω).(rho_ref)
                ω = iszero(ω_at_ref) ? ω .+ ω_ped : ω .* (ω_ped / ω_at_ref)
                ion.rotation_frequency_tor = ω
                any_ion_rot = true
            end
        end
        if any_ion_rot
            IMAS.ωtor2sonic!(cp1d)
        end
        @info "ActorPedestal: nn_predictor T_rot(ρ=$(rho_ref)) = $(round(IMAS.force_float64(T_rot_krads); digits=3)) krad/s"
    end

    return actor
end

"""
    run_selected_pedestal_model(actor::ActorPedestal; density_factor::Float64, zeff_factor::Float64)

Runs selected pedestal model this prevents code duplication for using different par.model settings
"""
function run_selected_pedestal_model(actor::ActorPedestal; density_factor::Float64, zeff_factor::Float64)
    dd = actor.dd
    par = actor.par

    eq = dd.equilibrium
    eqt = eq.time_slice[]
    cp1d = dd.core_profiles.profiles_1d[]
    if par.density_match == :ne_ped
        pedestal_density_tanh(dd, par; density_factor, zeff_factor, nn_prediction=actor.nn_prediction)
        finalize(step(actor.ped_actor))

    elseif par.density_match == :ne_line
        # NOTE: All pedestal actors take ne_ped as input
        # Here we convert the desirred pulse_schedule ne_line to ne_ped
        @assert par.ne_from in (:pulse_schedule, :nn_predictor) ":ne_line density_match requires ne_from ∈ (:pulse_schedule, :nn_predictor)"

        # save original ne_from so we can restore it (not hardcode :pulse_schedule)
        original_ne_from = par.ne_from

        try
            # run pedestal model on scaled density
            # (inside the `try`, so that `ne_from` is restored also when the density pedestal throws)
            par.ne_from = :core_profiles
            pedestal_density_tanh(dd, par; density_factor=1.0, zeff_factor, nn_prediction=actor.nn_prediction)

            # scale thermal densities to match desired line average (and temperatures accordingly, in case they matter)
            # we can do this because EPED and WPED only operate on temperature profiles
            nel_wanted = IMAS.ne_line(dd.pulse_schedule) * density_factor
            nel = IMAS.ne_line(eqt, cp1d)
            factor = nel_wanted / nel
            cp1d.electrons.density_thermal = cp1d.electrons.density_thermal * factor
            IMAS.unfreeze!(cp1d.electrons, :density)
            for ion in cp1d.ion
                if !ismissing(ion, :density_thermal)
                    ion.density_thermal = ion.density_thermal * factor
                    IMAS.unfreeze!(ion, :density)
                end
            end
            cp1d.electrons.temperature = cp1d.electrons.temperature / factor
            for ion in cp1d.ion
                if !ismissing(ion, :temperature)
                    ion.temperature = ion.temperature / factor
                end
            end

            # run the pedestal model
            finalize(step(actor.ped_actor))

        finally
            par.ne_from = original_ne_from
        end

    else
        error("act.ActorPedestal.density_match can be either one of [:ne_ped, :ne_line]")
    end

    # Apply NN-predicted Te / Ti / T_rot pedestal values on top of whatever
    # the underlying ped_actor produced. No-op unless par.ne_from == :nn_predictor.
    pedestal_nn_apply!(actor)

    return actor
end

"""
    sync_separatrix!(actor::ActorPedestal)

Pushes `Te_sep` and `Ti_sep` (and the parameters of the pedestal Te/Ti split: `Ti_ped_model`, `fingerprint_mode`,
`chi_i_over_chi_e`, `chi_i_neo_model`, `Ti_ped_self_consistent`) of ActorPedestal down to its sub-pedestal actors,
so that changes to `actor.par` made after construction (e.g. `Te_sep` / `Ti_sep` set by a
SOL model coupled in ActorStationaryPlasma) are honored at the next step
"""
function sync_separatrix!(actor::ActorPedestal)
    par = actor.par
    Ti_sep = getproperty(par, :Ti_sep, missing)
    for sub_actor in (actor.eped_actor, actor.wped_actor, actor.analytic_actor)
        sub_actor.par.Te_sep = par.Te_sep
        sub_actor.par.Ti_sep = Ti_sep
        sub_actor.par.Ti_ped_model = par.Ti_ped_model
        sub_actor.par.fingerprint_mode = par.fingerprint_mode
        sub_actor.par.chi_i_over_chi_e = par.chi_i_over_chi_e
        sub_actor.par.chi_i_neo_model = par.chi_i_neo_model
        sub_actor.par.Ti_ped_self_consistent = par.Ti_ped_self_consistent
    end
    return actor
end

"""
    separatrix_ti(par, Ti_over_Te::Real)

Separatrix ion temperature: `par.Ti_sep` if set, otherwise `par.Te_sep * Ti_over_Te`
"""
function separatrix_ti(par, Ti_over_Te::Real)
    Ti_sep = getproperty(par, :Ti_sep, missing)
    return ismissing(Ti_sep) ? par.Te_sep * Ti_over_Te : Ti_sep
end

function ti_te_ratio(cp1d, T_ratio_pedestal, rho_nml, rho_ped)
    if T_ratio_pedestal == 0.0
        # take ratio inside of the plasma core
        return IMAS.interp1d(cp1d.grid.rho_tor_norm, cp1d.t_i_average ./ cp1d.electrons.temperature)(rho_nml - (rho_ped - rho_nml))
    elseif T_ratio_pedestal <= 0.0
        return IMAS.interp1d(cp1d.grid.rho_tor_norm, cp1d.t_i_average ./ cp1d.electrons.temperature)(abs(T_ratio_pedestal))
    else
        return T_ratio_pedestal
    end
end

function _step(replay_actor::ActorReplay, actor::ActorPedestal, replay_dd::IMAS.DD)
    dd = actor.dd
    par = actor.par

    time0 = dd.global_time
    cp1d = dd.core_profiles.profiles_1d[time0]
    replay_cp1d = replay_dd.core_profiles.profiles_1d[time0]
    rho = cp1d.grid.rho_tor_norm

    # densities
    cp1d.electrons.density_thermal = IMAS.blend_core_edge(cp1d.electrons.density_thermal, replay_cp1d.electrons.density_thermal, rho, par.rho_nml, par.rho_ped; method=:shift)
    IMAS.unfreeze!(cp1d.electrons, :density)
    for (ion, replay_ion) in zip(cp1d.ion, replay_cp1d.ion)
        if !ismissing(ion, :density)
            ion.density = IMAS.blend_core_edge(ion.density, replay_ion.density, rho, par.rho_nml, par.rho_ped; method=:shift)
            IMAS.unfreeze!(ion, :density_thermal)
            if IMAS.hasdata(ion, :density_fast)
                ion.density_fast .= min.(ion.density_fast, ion.density)  # can't have more fast than total
            end
        end
    end

    # temperatures
    cp1d.electrons.temperature = IMAS.blend_core_edge(cp1d.electrons.temperature, replay_cp1d.electrons.temperature, rho, par.rho_nml, par.rho_ped)
    for (ion, replay_ion) in zip(cp1d.ion, replay_cp1d.ion)
        if !ismissing(ion, :temperature)
            ion.temperature = IMAS.blend_core_edge(ion.temperature, replay_ion.temperature, rho, par.rho_nml, par.rho_ped)
        end
    end

    # rotation (core from simulation, edge from replay)
    # NOTE: Cannot use blend_core_edge for rotation because it uses log internally,
    # and rotation can be negative. Use manual index-based shifting instead.
    i_nml = IMAS.argmin_abs(rho, par.rho_nml)
    ω_core = cp1d.rotation_frequency_tor_sonic
    ω_edge = replay_cp1d.rotation_frequency_tor_sonic
    ω_core[i_nml+1:end] = ω_edge[i_nml+1:end]
    ω_core[1:i_nml] = ω_core[1:i_nml] .- ω_core[i_nml] .+ ω_edge[i_nml]
    cp1d.rotation_frequency_tor_sonic = ω_core

    # Ion rotation: same blending
    for (ion, replay_ion) in zip(cp1d.ion, replay_cp1d.ion)
        if IMAS.hasdata(replay_ion, :rotation_frequency_tor)
            ω_ion_core = ion.rotation_frequency_tor
            ω_ion_edge = replay_ion.rotation_frequency_tor
            ω_ion_core[i_nml+1:end] = ω_ion_edge[i_nml+1:end]
            ω_ion_core[1:i_nml] = ω_ion_core[1:i_nml] .- ω_ion_core[i_nml] .+ ω_ion_edge[i_nml]
            ion.rotation_frequency_tor = ω_ion_core
        end
    end

    return replay_actor
end
