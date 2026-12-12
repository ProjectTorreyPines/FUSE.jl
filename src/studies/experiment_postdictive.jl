#= ================ =#
#  StudyPostdictive  #
#= ================ =#

"""
    study_parameters(::Val{:Postdictive})

Runs postdictive simulations for specified device and shots with configurable parameters
"""
function study_parameters(::Val{:Postdictive})
    return FUSEparameters__ParametersStudyPostdictive{Real}()
end

Base.@kwdef mutable struct FUSEparameters__ParametersStudyPostdictive{T<:Real} <: ParametersStudy{T}
    _parent::WeakRef = WeakRef(nothing)
    _name::Symbol = :StudyPostdictive
    server::Switch{String} = study_common_parameters(; server="localhost")
    n_workers::Entry{Int} = study_common_parameters(; n_workers=missing)
    release_workers_after_run::Entry{Bool} = study_common_parameters(; release_workers_after_run=true)
    save_folder::Entry{String} = Entry{String}("-", "Folder to save the postdictive runs into")
    kw_case_parameters::Entry{Dict{Symbol,Any}} = Entry{Dict{Symbol,Any}}("-", "Keyword arguments passed to case_parameters"; default=Dict{Symbol,Any}())
    redirect_output::Entry{Bool} = Entry{Bool}("-", "Redirect stdout and stderr to log.txt file"; default=true)
    verbose::Entry{Bool} = Entry{Bool}("-", "Turn on verbose progress output"; default=true)

    # Postdictive-specific parameters
    device::Entry{Symbol} = Entry{Symbol}("-", "Device to run postdictive simulations for")
    shots::Entry{Vector{Int}} = Entry{Vector{Int}}("-", "List of shot numbers")
    reconstruction::Entry{Bool} = Entry{Bool}("-", "Run postdiction in reconstruction mode")
    start_time::Entry{Float64} = Entry{Float64}("s", "Override simulation start time"; default=missing)
    end_time::Entry{Float64} = Entry{Float64}("s", "Simulation end time (missing: end of the equilibrium time basis; later times are clipped to it)"; default=missing)
    δt::Entry{Float64} = Entry{Float64}("s", "Macro time step of ActorDynamicPlasma (with δt_exact = false, the largest step ≤ δt that ends at end_time)"; default=0.05, check=x -> @assert x > 0 "δt must be > 0")
    δt_exact::Entry{Bool} = Entry{Bool}("-", "true: steps of exactly δt (Nt = floor(Δt / δt)), ending up to one step before end_time; false: Nt = ceil(Δt / δt) steps that end at end_time"; default=false)
    qed_δt::Entry{Float64} = Entry{Float64}("s", "ActorQED internal time step (sets ActorQED.Nt per macro step; missing: ActorQED.Nt as is)"; default=missing, check=x -> @assert x > 0 "qed_δt must be > 0")
    qmin_desired::Entry{Float64} = Entry{Float64}("-", "ActorQED and ActorSawteethSource qmin_desired (ActorDynamicPlasma sets ActorQED.qmin_desired to 1.0 if ≤ 0 with evolve_sawteeth and to 0.0 without, and passes it to ActorSawteethSource)"; default=1.0, check=x -> @assert x >= 0 "qmin_desired must be >= 0")
    sawteeth_period::Entry{Float64} = Entry{Float64}("s", "ActorSawteethSource.period: keep flattening this long after the last sawtooth"; default=0.25)
    # DIII-D IDA-lite kinetic profiles
    ida_lite_dir::Entry{String} = Entry{String}("-", "Directory of IDA_<shot>_.cdf files replayed instead of the profile fit where they cover (missing: off)"; default=missing)
    ida_lite_filter_dir::Entry{String} = Entry{String}("-", "Directory of <shot>/ida_lite_filtering_provenance.json, whose bad slices are dropped (missing: none)"; default=missing)
    ida_lite_allow_zipfit_base::Entry{Bool} = Entry{Bool}("-", "Replay IDA-lite on a shot whose profiles fell back to ZIPFIT (< 5 CER channels) on the ZIPFIT time basis, instead of interpolating them to a slice per step"; default=false)
    kw_ida_lite::Entry{Dict{Symbol,Any}} = Entry{Dict{Symbol,Any}}("-", "Keyword arguments passed to apply_ida_lite_profiles!"; default=Dict{Symbol,Any}())
    nbi_power_weighted_fractions::Entry{Bool} = Entry{Bool}("-", "DIII-D: beam component fractions power-weighted over the simulated window and used by ActorSimpleNB (sets its power_fractions to :beam_power_fraction; false: per-component maximum over the shot, read by ActorSimpleNB only if that switch is set; other devices: ignored)"; default=true)
    drop_bad_time_slices::Entry{Bool} =
        Entry{Bool}("-", "Drop the experimental time slices that cannot be used, and survive a single failed step of the run, instead of failing the shot " *
                         "(the case must support `bad_time_slices`, e.g. :D3D); what was dropped and why goes to bad_time_slices.json"; default=false)
end

mutable struct StudyPostdictive{T<:Real} <: AbstractStudy
    sty::OverrideParameters{T,FUSEparameters__ParametersStudyPostdictive{T}}
    act::ParametersActors # actor parameters forced on every case; unset (missing) ones keep the case and study settings
end

function StudyPostdictive(sty::ParametersStudy; kw...)
    sty = OverrideParameters(sty; kw...)
    study = StudyPostdictive(sty, unset_parameters!(ParametersActors()))
    parallel_environment(sty.server, sty.n_workers)
    return study
end

"""
    _run(study::StudyPostdictive)

Runs the Postdictive study with sty settings in parallel on designated cluster
"""
function _run(study::StudyPostdictive)
    sty = study.sty

    @assert (sty.n_workers == 0 || sty.n_workers == length(Distributed.workers())) "The number of workers = $(length(Distributed.workers())) isn't the number of workers you requested = $(sty.n_workers)"

    # parallel run
    @info "StudyPostdictive: running $(length(sty.shots)) postdictive simulations with $(sty.n_workers) workers on $(sty.server)"

    ProgressMeter.@showprogress map(shot -> run_postdictive_case(study, shot; sty.kw_case_parameters), sty.shots)

    # Release workers after run
    if sty.release_workers_after_run
        Distributed.rmprocs(Distributed.workers())
        @info "StudyPostdictive: released workers"
    end

    return study
end

"""
    run_postdictive_case(study::StudyPostdictive, shot::Int; kw_case_parameters::Dict{Symbol,Any})

Run a single postdictive case for a given device and shot
"""
function run_postdictive_case(study::StudyPostdictive, shot::Int; kw_case_parameters::Dict{Symbol,Any})
    sty = study.sty
    device = sty.device

    savedir = abspath(joinpath(sty.save_folder, "$(device)_$(shot)__$(Dates.now())__$(getpid())"))
    @info savedir
    if !isdir(savedir)
        mkdir(savedir)
    end
    SimulationParameters.par2json(sty, joinpath(savedir, "sty.json"))

    io_out = sty.redirect_output ? joinpath(savedir, "log.txt") : nothing
    io_err = sty.redirect_output ? joinpath(savedir, "log.txt") : nothing
    redirect_stdio(stdout=io_out, stderr=io_err) do
        cd(savedir) do
            # these may be unset (missing), which reading them as sty.<name> refuses
            start_time, end_time, qed_δt, ida_lite_dir, ida_lite_filter_dir =
                (getproperty(sty, name, missing) for name in (:start_time, :end_time, :qed_δt, :ida_lite_dir, :ida_lite_filter_dir))
            ida_lite_path = ismissing(ida_lite_dir) ? missing : ida_lite_file(ida_lite_dir, shot)
            @assert ida_lite_path !== nothing "no IDA_$(shot)_.cdf in $(ida_lite_dir)"
            filter_json = ismissing(ida_lite_filter_dir) ? "" : joinpath(ida_lite_filter_dir, string(shot), "ida_lite_filtering_provenance.json")
            bad_times = isfile(filter_json) ? ida_lite_bad_times(filter_json) : Float64[]
            run_postdictive_case(device, shot; savedir, sty.reconstruction, sty.verbose, start_time, end_time, sty.δt, sty.δt_exact, qed_δt,
                sty.qmin_desired, sty.sawteeth_period, sty.nbi_power_weighted_fractions, sty.drop_bad_time_slices, act_overrides=study.act, ida_lite_path, ida_lite_bad_times=bad_times, sty.ida_lite_allow_zipfit_base, sty.kw_ida_lite, kw_case_parameters)
        end
    end
end

function run_postdictive_case(device::Symbol, shot::Int; kw_case_parameters::Dict{Symbol,Any}, kw...)
    dd = IMAS.dd()
    dd_exp = IMAS.dd()
    run_postdictive_case!(dd, dd_exp, device, shot; kw_case_parameters, kw...)
    return (dd=dd, dd_exp=dd_exp)
end

function run_postdictive_case!(dd::IMAS.DD, dd_exp::IMAS.DD, device::Symbol, shot::Int;
    savedir::AbstractString=abspath("."), drop_bad_time_slices::Bool=false, kw...)
    bad_time_slices = drop_bad_time_slices ? BadTimeSlices() : nothing
    try
        return _run_postdictive_case!(dd, dd_exp, device, shot; savedir, bad_time_slices, kw...)
    finally
        # also when the case fails: what was dropped until then is what the failure has to be read with
        if bad_time_slices !== nothing && !isempty(savedir)
            open(joinpath(savedir, "bad_time_slices.json"), "w") do io
                JSON.print(io, bad_time_slices.records, 1)
            end
        end
    end
end

function _run_postdictive_case!(
    dd::IMAS.DD,
    dd_exp::IMAS.DD,
    device::Symbol,
    shot::Int;
    savedir::AbstractString=abspath("."),
    save_gif::Bool=false,
    reconstruction::Bool,
    verbose::Bool,
    start_time::Union{Float64,Missing}=missing,
    end_time::Union{Float64,Missing}=missing,
    δt::Float64=0.05,
    δt_exact::Bool=false,
    qed_δt::Union{Float64,Missing}=missing,
    qmin_desired::Float64=1.0,
    sawteeth_period::Float64=0.25,
    nbi_power_weighted_fractions::Bool=true,
    act_overrides::Union{Nothing,ParametersAllActors}=nothing,
    ida_lite_path::Union{String,Missing}=missing,
    ida_lite_bad_times::AbstractVector{<:Real}=Float64[],
    ida_lite_allow_zipfit_base::Bool=false,
    kw_ida_lite::Dict{Symbol,Any}=Dict{Symbol,Any}(),
    bad_time_slices::Union{Nothing,BadTimeSlices}=nothing,
    kw_case_parameters::Dict{Symbol,Any}
)

    isterminal = isa(stdout, Base.TTY) && (get(ENV, "CI", nothing) != "true")
    if !isterminal && verbose
        @info "StudyPostdictive: verbose output requested but stdout is not a terminal; setting verbose=false"
        verbose = false
    end

    # Get case parameters
    @info "StudyPostdictive: case_parameters($(repr(device)), $shot; $(repr(kw_case_parameters))...)"
    # DIII-D: the source tree of each equilibrium slice (case_parameters' EFIT_fallback_tree)
    efit_provenance = device === :D3D ? Dict{String,Any}() : nothing
    kw_case = copy(kw_case_parameters)
    efit_provenance === nothing || (kw_case[:efit_provenance] = efit_provenance)
    bad_time_slices === nothing || (kw_case[:bad_time_slices] = bad_time_slices)
    ini, act = FUSE.case_parameters(device, shot; kw_case...)
    if !ismissing(start_time)
        ini.time.simulation_start = start_time
    end

    # time window, from the simulation start (which init_dropping_bad_start! may move)
    function time_window()
        start = ini.time.simulation_start # start_time should be early in the shot, when otherwise ohmic current will be wrong
        stop = ini.general.dd.equilibrium.time[end]
        if !ismissing(end_time)
            stop = min(end_time, stop)
        end
        steps = δt_exact ? floor(Int, (stop - start) / δt) : ceil(Int, (stop - start) / δt)
        @assert steps >= 1 "empty time window: simulation start $start s, end $stop s, δt $δt s"
        return (; t0=start, Nt=steps, Δt=δt_exact ? steps * δt : stop - start)
    end

    # the time window and what follows from it, redone if init_dropping_bad_start! moves the start
    ida = nothing
    function prepare()
        (; t0, Nt, Δt) = time_window()
        if nbi_power_weighted_fractions && device === :D3D
            # also switches ActorSimpleNB to these fractions (study.act, applied later, can still override)
            d3d_nbi_power_weighted_fractions!(ini, act, t0, t0 + Δt)
        end
        ida = nothing
        if !ismissing(ida_lite_path)
            @assert device === :D3D "IDA-lite profiles are DIII-D only"
            sim_times = postdictive_instants(t0, Δt, Nt)
            base = core_profiles_time_base(ini.general.dd.equilibrium.time, ida_lite_time(ida_lite_path), sim_times)
            # refit as case_parameters did
            kw_fit = filter(kv -> first(kv) in (:time_averaging, :rho_averaging), kw_case_parameters)
            reseeded = reseed_core_profiles_time!(ini.general.dd, act, base; interpolate_fallback=!ida_lite_allow_zipfit_base, kw_fit...) > 0
            # pairing failures are errors on the reseeded basis (kw_ida_lite may override)
            kw_ida = merge(Dict{Symbol,Any}(:strict_pairing => reseeded), kw_ida_lite)
            ida = apply_ida_lite_profiles!(ini.general.dd, ida_lite_path; bad_times=ida_lite_bad_times, sim_times=sim_times[1:2:end], kw_ida...)
        end
    end

    # init
    init_dropping_bad_start!(dd, ini, bad_time_slices; prepare) do
        @info "StudyPostdictive: ini.time.simulation_start = $(ini.time.simulation_start)"
        FUSE.init!(dd, ini, act)
    end
    (; t0, Nt, Δt) = time_window()

    # keep aside the dd with experimental data
    IMAS.fill!(dd_exp, dd)

    # identify LH transitions
    @info "StudyPostdictive: LH_analysis"
    experiment_LH = FUSE.LH_analysis(dd; do_plot=false)

    act.ActorPedestal.model = :dynamic
    act.ActorPedestal.tau_n = experiment_LH.tau_n
    act.ActorPedestal.tau_t = experiment_LH.tau_t
    act.ActorEPED.ped_factor = 0.8
    act.ActorPedestal.T_ratio_pedestal = 1.0 # Ti/Te in the pedestal
    act.ActorWPED.ped_to_core_fraction = missing

    # density and Zeff from experiment
    act.ActorPedestal.density_ratio_L_over_H = 1.0
    act.ActorPedestal.zeff_ratio_L_over_H = 1.0

    # LH-transition at user-defined times
    act.ActorPedestal.mode_transitions = experiment_LH.mode_transitions

    act.ActorEquilibrium.model = :FRESCO
    act.ActorFRESCO.nR = 65
    act.ActorFRESCO.nZ = 65
    #act.ActorEGGO.timeslice_average = 4

    act.ActorNeutralFueling.τp_over_τe = 0.25

    act.ActorFluxMatcher.evolve_plasma_sources = true
    act.ActorFluxMatcher.algorithm = :default
    act.ActorFluxMatcher.max_iterations = -100 # negative to avoid print of warnings
    act.ActorFluxMatcher.evolve_pedestal = false
    act.ActorFluxMatcher.evolve_Te = :flux_match
    act.ActorFluxMatcher.evolve_Ti = :flux_match
    act.ActorFluxMatcher.evolve_densities = :flux_match
    act.ActorFluxMatcher.evolve_rotation = :replay
    act.ActorFluxMatcher.relax = 1.0
    act.ActorFluxMatcher.z_max = (core=20.0, edge=100.0, rho_transition=0.80) 
    act.ActorFluxMatcher.rho_transport = 0.15:0.1:0.85

    act.ActorPedestal.rotation_model = :replay

    act.ActorSawteethSource.flat_factor = 1.0
    act.ActorSawteethSource.period = sawteeth_period # turn off flattening after this long with no sawteeth events
    act.ActorQED.qmin_desired = qmin_desired
    act.ActorSawteethSource.qmin_desired = qmin_desired
    act.ActorTGLF.model = :GKNN
    act.ActorTGLF.tglfnn_model = "sat3_em_d3d_azf-1_withnegD"

    # time
    dd.global_time = t0
    act.ActorDynamicPlasma.Nt = Nt
    act.ActorDynamicPlasma.Δt = Δt
    if !ismissing(qed_δt)
        act.ActorQED.Nt = max(1, round(Int, Δt / Nt / qed_δt))
    end

    # choose what to evolve
    act.ActorDynamicPlasma.evolve_current = true
    act.ActorDynamicPlasma.evolve_equilibrium = true
    act.ActorDynamicPlasma.evolve_transport = true
    act.ActorDynamicPlasma.evolve_sources = true
    act.ActorDynamicPlasma.evolve_pf_active = false
    act.ActorDynamicPlasma.evolve_pedestal = true
    act.ActorDynamicPlasma.evolve_sawteeth = true

    if reconstruction
        act.ActorCoreTransport.model = :replay
        act.ActorPedestal.model = :replay

        act.ActorPFactive.boundary_weight = 1.0
        act.ActorPFactive.magnetic_probe_weight = 1.0
        act.ActorPFactive.flux_loop_weight = 1.0
        act.ActorPFactive.strike_points_weight = 0.0
        act.ActorPFactive.x_points_weight = 1.0
    else
        act.ActorPFactive.boundary_weight = 1.0
        act.ActorPFactive.magnetic_probe_weight = 0.0
        act.ActorPFactive.flux_loop_weight = 0.0
        act.ActorPFactive.strike_points_weight = 0.0
        act.ActorPFactive.x_points_weight = 1.0
    end

    if act_overrides !== nothing
        apply_act_overrides!(act, act_overrides)
    end

    if !reconstruction
        # it's best to start from a transport simulation that is flux-matched
        ped_mod = act.ActorPedestal.model
        act.ActorPedestal.model = :WPED
        FUSE.ActorFluxMatcher(dd, act; verbose, evolve_plasma_sources=true, evolve_pedestal=true, max_iterations=1000, do_plot=false);
        act.ActorPedestal.model = ped_mod
    end

    # Run the simulation
    try
        @info "StudyPostdictive: ActorDynamicPlasma(dd, act)"
        FUSE.ActorDynamicPlasma(dd, act; verbose, bad_time_slices)
    catch e
        if isa(e, InterruptException)
            rethrow(e)
        else
            @error repr(e)
        end
    end

    # save simulation data to directory
    if !isempty(savedir)
        @info "StudyPostdictive: IMAS.benchmark(dd, dd_exp, dd.core_profiles.time);"
        bnch = IMAS.benchmark(dd, dd_exp, dd.core_profiles.time);

        @info "StudyPostdictive: saving simulation results to: $(savedir)"
        @info "StudyPostdictive: save act.json"
        tmp = act.ActorReplay.replay_dd
        act.ActorReplay.replay_dd = IMAS.dd()
        SimulationParameters.par2json(act,joinpath(savedir, "act.json"))
        act.ActorReplay.replay_dd = tmp

        @info "StudyPostdictive: save dd_sim.json"
        IMAS.imas2json(dd, joinpath(savedir, "dd_sim.json"))

        @info "StudyPostdictive: save dd_exp.json"
        IMAS.imas2json(dd_exp, joinpath(savedir, "dd_exp.json"))

        @info "StudyPostdictive: save dd_benchmark.json"
        IMAS.imas2json(bnch.dd, joinpath(savedir, "dd_benchmark.json"))

        if efit_provenance !== nothing
            open(joinpath(savedir, "efit_provenance.json"), "w") do io
                JSON.print(io, merge(efit_provenance, Dict("checks" => OrderedCollections.OrderedDict(efit_provenance["checks"]))), 1)
            end
        end

        if ida !== nothing
            open(joinpath(savedir, "ida_provenance.json"), "w") do io
                JSON.print(io, ida_lite_provenance(ida), 1)
            end
        end

        open(joinpath(savedir, "step_provenance.json"), "w") do io
            JSON.print(io, Dict("start" => t0, "δt" => Δt / Nt, "Nt" => Nt, "end" => t0 + Δt, "reached" => dd.global_time), 1)
        end

        if save_gif
            @info "StudyPostdictive: save animated gif"
            mkdir(joinpath(savedir, "gif"))
            animated_plasma_overview(dd, joinpath(savedir, "gif"), dd_exp)
        end
    end

    return (; act, t0, Δt, Nt, efit_provenance, ida)
end

function animated_plasma_overview(dd::IMAS.DD, dir::AbstractString, dd1::Union{IMAS.dd,Nothing}=nothing; aggregate_hcd::Bool=true, fps::Int=12)
    fulldir = abspath(dir)
    @assert isdir(fulldir) "$fulldir directory does not exist"
    a = Plots.@animate for (k, time0) in enumerate(dd.equilibrium.time)
        try
            FUSE.plot_plasma_overview(dd, Float64(time0); dd1, aggregate_hcd)
            savefig(abspath(joinpath(fulldir, "$(@sprintf("%04d", k)).png")))
        catch e
            plot()
        end
    end
    Plots.gif(a, abspath(joinpath(fulldir, "dd.gif")); fps)
end