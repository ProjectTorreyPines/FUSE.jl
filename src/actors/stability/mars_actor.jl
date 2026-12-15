using Interpolations
import CHEASE
import MARS
using MARS: MARSnamelist, MarsOverrides

"""
MARS FEEDBACK `INCFEED` for each `par.feedback` mode (MARS manual Table 9). `INCFEED=0` makes
FEEDCTRL return before reading any coil input (feedback.f:109), so `par.feedback != :none` is
what decides whether the coil machinery runs at all.

Both modes here drive 3D coils and so always need a fitted coil surface. MARS's `INCFEED=20`
and `21` (Δ' by basis functions) do not — they are exempt from the IFEED/ISENS checks at
feedback.f:146 and from the coil machinery at marsq.f:5185/5244/5651/5740 — so adding one of
those is the point at which "coils on" and "surface fitted" stop being the same question.
"""
const MARS_INCFEED = Dict(
    :none            => 0,
    :vacuum_field    => 4,   # vacuum field due to external current sources
    :plasma_response => 8)   # plasma response to external current sources


Base.@kwdef mutable struct FUSEparameters__ActorMars{T<:Real} <: ParametersActor{T}
    _parent::WeakRef = WeakRef(nothing)
    _name::Symbol = :not_set
    _time::Float64 = NaN
    do_plot::Entry{Bool} = act_common_parameters(; do_plot=false)
    m_max_plot::Entry{Int} = Entry{Int}("-",
        "Upper cutoff on the poloidal mode number m when plotting eigenmode harmonic profiles " *
        "|Q_m|(s): harmonics with m < m_max_plot are drawn. Mirrors the Python pipeline's m_max " *
        "convention (plot every harmonic below the cutoff), which is more robust across runs with " *
        "differing harmonic content than MATLAB's fixed m=1:5 list."; default=10)
    EQDSK::Entry{Bool} = Entry{Bool}("-",
        "Whether CHEASE reads its equilibrium input from a g-file instead of the EXPEQ built from dd " *
        "(the current default chain). NOT YET IMPLEMENTED — reserved for future g-file input support."; default=false)
    chease_exec::Entry{String} =
        Entry{String}("-", "Path to CHEASE executable"; default="/fusion/projects/codes/mars/CHEASE/chease.x")
    mars_exec::Entry{String} =
        Entry{String}("-", "Path to MARS executable"; default="/fusion/projects/codes/mars/MARSQ/marsq.x")
    mpirun_exec::Entry{String} =
        Entry{String}("-", "mpirun/mpiexec executable used when num_orbits>0 (REORBIT tracing requires MPI even though MARS itself does not). Set to a full path if `mpirun` on PATH does not match the MPI marsq.x was built against (e.g. a conda-installed mpirun shadowing the system one)."; default="mpirun")
    offset::Entry{Float64} = Entry{Float64}("-", "Offset for conforming first wall (RW) in units of length"; default=0.2)
    n_points::Entry{Int} = Entry{Int}("-", "Number of points for discretizing plasma boundary and surrounding walls "; default=201)
    GS_rhs::Switch{Symbol} = Switch{Symbol}([:FFpr, :Jtor, :Jpar], "-", "Specification of Grad-Shaf RHS current"; default=:FFpr)
    wall_resistivity_type::Switch{Symbol} = Switch{Symbol}([:Constant, :Variable], "-", "Wall Resistivity Model"; default=:Constant)
    wall_type::Switch{Symbol} = Switch{Symbol}([:no_wall, :conformal, :resistive_wall], "-", "Machine wall shape to use for MARS"; default=:no_wall)
    num_surfaces::Entry{Int} = Entry{Int}("-", "Number of surfaces to specify"; default=1)
    feedback::Switch{Symbol} = Switch{Symbol}([:none, :vacuum_field, :plasma_response], "-",
        "External-coil model, and the single switch that turns the coil machinery on: it owns the MARS " *
        "FEEDBACK namelist's INCFEED, and at INCFEED=0 FEEDCTRL returns before reading any coil input " *
        "(feedback.f:109). Both coil modes fit a surface through the coils, add it to EXPEQ as an extra, " *
        "never-resistive vacuum surface (CHEASE then meshes a surface through the coils) and derive " *
        "NCOIL/IFEED/ISENS/FCCHI/FWCHI on it; coils come from dd.coils_non_axisymmetric, else from coils_RZ. " *
        "Values (INCFEED per MARS manual Table 9):\n" *
        "  :none            INCFEED=0, no coils\n" *
        "  :vacuum_field    INCFEED=4, vacuum field due to external current sources. The validated path.\n" *
        "  :plasma_response INCFEED=8, plasma response to external current sources. NOT validated here.\n" *
        "INCFEED cannot be set through mars_overrides. MARS's other modes are out of reach on purpose: most " *
        "use sensor coils (ISENS/NSENS) this actor does not configure"; default=:none)
    coils_RZ::Entry{Vector{Float64}} = Entry{Vector{Float64}}("m",
        "Poloidal coil segments [R1, Z1, R2, Z2, R1, Z1, ...], four numbers per coil row, corresponding to the " *
        "beginning/end R,Z coords  when dd.coils_non_axisymmetric holds no coils"; default=Float64[])
    coil_set::Entry{String} = Entry{String}("-",
        "Name prefix of the dd.coils_non_axisymmetric coils used for the fitted coil surface (MARS takes one " *
        "coil surface, so one set at a time), e.g. \"I\" or \"C\" for the DIII-D I- or C-coils"; default="I")
    coil_current::Entry{Float64} = Entry{Float64}("A",
        "Physical current per coil, converted to MARS FEEDBACK FEEDI " *
        "(amp-turns: multiplied by the coils' `turns`). The toroidal array geometry — number of " *
        "coils, their toroidal centres and extent — is taken from dd.coils_non_axisymmetric, so " *
        "only the current is set here. 0 leaves FEEDI to mars_overrides.FEEDBACK[:FEEDI]"; default=0.0)
    coil_phase::Entry{Vector{Float64}} = Entry{Vector{Float64}}("°",
        "Phase of the coil current for each poloidal coil row (e.g. upper, lower), applied as " *
        "FEEDI·exp(i·phase). A single value is used for every row; empty means zero"; default=Float64[])
    coil_pattern::Entry{Vector{Float64}} = Entry{Vector{Float64}}("-",
        "Relative current in each toroidal coil of a row, ordered by increasing toroidal angle in " *
        "[0, 2π). Empty uses the standard DIII-D pattern for the run's toroidal harmonic n " *
        "(MARS.coil_toroidal_pattern). This is an experimental choice, not geometry, hence a parameter"; default=Float64[])
    growth_rate_guess::Entry{Vector{Float64}} =
        Entry{Vector{Float64}}("-", "Initial guess [Re, Im] for the complex eigenvalue for linear stability runs (sets MARS TALPHA1), in the Alfvén-time-normalized units MARS reports: Re = growth rate·τ_A, Im = frequency·τ_A. A single element is taken as a real guess. Set this to something large and preferably real to end up with something tractable."; default=[0.1, 0.0])
    run_equilibrium::Entry{Bool} = Entry{Bool}("-", "Whether to run equilibrium solver"; default=true)
    wall_time_constants::Entry{Vector{Float64}} =
        Entry{Vector{Float64}}("-", "Resistive wall time constant τ_w per wall surface, in Alfvén times (MARS TAUW). Length must equal the number of resistive walls; a single-element vector is applied to every wall. Ignored when wall_type=:no_wall"; default=[1.0e4])
    restart_equilibrium::Entry{Bool} = Entry{Bool}("-", "Whether to restart from existing equilibrium"; default=false)
    current_scaling::Switch{Symbol} = Switch{Symbol}([:fixed_ip, :fixed_q, :none], "-",
        "How CHEASE rescales the equilibrium (owns the NCSCAL namelist parameter, and CURRT " *
        "for :fixed_ip — neither may be set via chease_overrides). :fixed_ip (NCSCAL=2) holds " *
        "the total plasma current at dd's Ip, deriving CURRT from it; this is what the CHEASE " *
        "manual §3.6 recommends for a pressure/beta scan, since it best conserves the q-profile " *
        "shape. :fixed_q (NCSCAL=1) instead holds q=QSPEC at radius s=CSSPEC (set both via " *
        "chease_overrides). :none (NCSCAL=4) applies no scaling, so neither Ip nor q is held. " *
        "The manual's fix-qmin variant is reached by combining :fixed_q with NQMIN=1 via " *
        "chease_overrides, which auto-locates CSSPEC at the q minimum (CHEASE.jl >= 1.3)."; default=:none)
    beta_fac::Entry{Float64} = Entry{Float64}("-",
        "Pressure scale factor for a beta scan; sets CHEASE's CFBAL namelist parameter. CHEASE applies " *
        "it as RPPF *= CFBAL immediately on READING EXPEQ (chease.f, \"Simple pressure profile scaling ... " *
        "Could be useful for finding beta_N limits\"), so it rescales dP/dψ for the equilibrium THIS run " *
        "solves — no restart needed. That Fortran block is guarded by NBLOPT==0 (the default) and its " *
        "comment notes it \"works only if current I^* is given\", i.e. it is meant to be used with " *
        "current_scaling=:fixed_ip (NCSCAL=2) or :fixed_q(NCSCAL=1)." * 
        "Successive ActorMars calls on the SAME dd do NOT compound: " *
        "update_equilibrium_from_chease! writes back only pressure and q, whereas EXPEQ is built from " *
        "dpressure_dpsi / f_df_dpsi / boundary.outline, which it leaves untouched (only pressure[end] " *
        "feeds back, a ~0.1% effect) — a same-dd scan was measured identical to a fresh-dd scan to 4 " *
        "decimals. That would change if the write-back is ever extended to dpressure_dpsi or f_df_dpsi. " *
        "Cannot be combined with chease_overrides.CFBAL."; default=1.0)
    chease_relax::Entry{Float64} = Entry{Float64}("-",
        "Under-relaxation of CHEASE's nonlinear Grad-Shafranov iteration (CHEASE namelist RELAX; " *
        "0 = none). CHEASE's built-in 0.2 is too little for strong, narrow pedestals: the iteration " *
        "settles into a 2-cycle at residual ~1e-2 and CHEASE returns a different equilibrium than " *
        "the input profiles define (seen on a pedestal scan: q_edge 11.3 vs 12.6, Ip -12%), with no " *
        "error. 0.5 converged those cases to residual ~1e-9 and reproduced the g-file q and Ip; " *
        "0.8 and 0.95 gave the same equilibrium. RELAX is not a field of CHEASE.jl's CHEASEnamelist, " *
        "so it is appended to datain."; default=0.5)
    chease_extra::Entry{String} = Entry{String}("-",
        "Extra CHEASE namelist entries appended to datain, for parameters that CHEASE.jl's " *
        "CHEASEnamelist lacks (e.g. the sigma-mesh edge packing \"NMESHC=1, NPOIDC=2, SOLPDC=0.7, " *
        "CPLACE=0.95,0.99,1.0, CWIDTH=0.1,0.02,0.05\"). Comma-separated `NAME=value` items; array values " *
        "are comma-separated too. Appended after RELAX, so a RELAX given here wins."; default="")
    run_MHD::Entry{Bool} = Entry{Bool}("-", "Whether to run MARS-Q MHD code"; default=true)  
    eigenvalue_search::Switch{Symbol} = Switch{Symbol}([:single, :most_unstable], "-",
        "How the MARS eigenvalue is obtained. :single runs MARS once at the shift growth_rate_guess and " *
        "reports the eigenvalue its inverse iteration ends on, converged or not. :most_unstable searches " *
        "for the most unstable ideal-MHD mode of the run's n (see search_most_unstable!): MARS at the real " *
        "shift growth_rate_guess[1], accepting a converged or plateaued eigenvalue (a plateau that drifted " *
        "off is polished by rerunning at its value), then a rerun at search_shift_factor·γ to certify a mode " *
        "found near the shift, or at search_shift_weak when none was found. The result is in actor.search; " *
        "dd.mhd_linear gets the accepted mode, and no growth rate when no mode is found. It relies on " *
        "static ideal MHD (unstable modes real, stable spectrum imaginary); with flow or resistivity it only " *
        "returns the eigenvalue nearest the shift"; default=:single)
    search_shift_weak::Entry{Float64} = Entry{Float64}("-",
        "eigenvalue_search=:most_unstable: real shift of the rerun that looks for a weak mode when the first " *
        "shift finds none"; default=0.04)
    search_shift_factor::Entry{Float64} = Entry{Float64}("-",
        "eigenvalue_search=:most_unstable: a mode with γ > 0.8·shift is rerun at search_shift_factor·γ, so " *
        "that no other unstable eigenvalue can lie above it"; default=2.5)
    search_psin_core::Entry{Float64} = Entry{Float64}("-",
        "eigenvalue_search=:most_unstable: a mode whose Σ_m|ξ¹_m|² peaks inside ψN = search_psin_core is " *
        "reported as core_dominated (and not re-shifted)"; default=0.5)
    search_psin_edge::Entry{Float64} = Entry{Float64}("-",
        "eigenvalue_search=:most_unstable: actor.search.edge_fraction is the share of Σ_m|ξ¹_m|² beyond " *
        "ψN = search_psin_edge"; default=0.8)
    m_max_margin::Entry{Int} = Entry{Int}("-",
        "When set, MARS's upper poloidal harmonic M2 = ⌈|n|·q_max⌉ + m_max_margin, with q_max of the " *
        "equilibrium MARS runs on (after CHEASE), instead of the namelist M2")
    chease_nchi_per_m::Entry{Int} = Entry{Int}("-",
        "When set, CHEASE NCHI is raised to at least chease_nchi_per_m·(M2+2) (rounded up to a multiple " *
        "of 4), with M2 estimated from the q of dd before CHEASE (m_max_margin rule if set, else the " *
        "namelist M2). 4 resolves the highest harmonic well; CHEASE's compiled NPCHI caps NCHI")
    run_mode::Switch{Symbol} = Switch{Symbol}([:local, :batch], "-", "Whether to run MARS locally or submit to batch system"; default=:local)
    mars_coord::Switch{Symbol} = Switch{Symbol}([:normal, :transfer], "-", "Whether to run on the CHEASE coords or transfer to a geometric poloidal angle based coord. system"; default=:normal)
    batch_submit_cmd::Entry{String} = Entry{String}("-", "Batch submission command used when run_mode=:batch"; default="sbatch")
    num_orbits::Entry{Int} = Entry{Int}("-", "Number of orbits to simulate in particle tracing"; default=0)
    save_dir::Entry{String} =
        Entry{String}("-", "Directory in which to run CHEASE/MARS. If empty, a temporary directory is created and recorded here so it can be reused (e.g. for restart_equilibrium or run_MHD-only follow-up runs via `save_dir=actor.par.save_dir`)"; default="")
    clear_workdir::Entry{Bool} =
        Entry{Bool}("-",
            "Remove the auto-created temporary run directory after the run (ignored when save_dir is " *
            "provided). The do_plot figures are written into that directory alongside the deck, so " *
            "clearing it discards them too: set save_dir, or leave this false, to keep them"; default=false)
end


mutable struct ActorMars{D,P} <: SingleAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorMars{P}}
    chease_inputs::Union{Nothing,CHEASE.CHEASEnamelist}
    mars_inputs::Union{Nothing,MARSnamelist}
    mars_outputs::Union{Nothing,MARS.MarsOutputs}
    search::Union{Nothing,NamedTuple}

    function ActorMars(
        dd::IMAS.DD{D}, 
        par::FUSEparameters__ActorMars{P}; 
        chease_overrides = NamedTuple(),
        mars_overrides = MarsOverrides(),
        chease_inputs = nothing,
        mars_inputs = nothing,
        kw...
    ) where {D<:Real,P<:Real}

        logging_actor_init(ActorMars)

        # Apply OverrideParameters FIRST (FUSE convention)
        par = OverrideParameters(par; kw...)

        # -------------------------
        # Create default CHEASE namelist
        # -------------------------
        nl = chease_inputs === nothing ? CHEASE.CHEASEnamelist() : chease_inputs

        # -------------------------
        # Apply user overrides
        # -------------------------
        for k in (:NCSCAL, :CURRT, :CFBAL)
            if k ∈ keys(chease_overrides)
                error("$k cannot be set via chease_overrides because there is an actor parameter " *
                      "corresponding to it.")
            end
        end
        for (k, v) in pairs(chease_overrides)
            if k ∉ fieldnames(CHEASE.CHEASEnamelist)
                error("Unknown namelist entry '$k'")
            end
            setfield!(nl, k, v)
        end

        # -------------------------
        # Create default MARS namelist and apply overrides
        # -------------------------
        # Namelist entries an actor parameter owns: the actor sets them itself (in run_MARS), so
        # a mars_overrides value would be silently discarded. Checked across every block, since
        # MARS.apply_overrides! files an unknown key into that block's `extras` and would write it
        # into the wrong namelist group instead of failing.
        par_owned = (NCONVCS=:mars_coord, TALPHA1=:growth_rate_guess, INCFEED=:feedback)
        for block in fieldnames(MarsOverrides), (k, owner) in pairs(par_owned)
            k ∈ keys(getfield(mars_overrides, block)) &&
                error("$k cannot be set via mars_overrides (found in the $block block) — use the " *
                      "$owner actor parameter instead.")
        end

        # The fitted coil surface derives the FEEDBACK geometry, so an override of it would be
        # discarded. Checked here so a mis-specified run fails before CHEASE, not after it.
        if par.feedback != :none
            for k in (:NCOIL, :IFEED, :ISENS, :FCCHI, :FWCHI)
                k ∈ keys(mars_overrides.FEEDBACK) &&
                    error("$k cannot be set via mars_overrides when feedback=:$(par.feedback) — the fitted " *
                          "coil surface derives it.")
            end
            par.coil_current != 0.0 && :FEEDI ∈ keys(mars_overrides.FEEDBACK) &&
                error("FEEDI cannot be set via mars_overrides when coil_current is set — " *
                      "coil_current derives it. Use one or the other.")
        end
        mars_nl = mars_inputs === nothing ? MARSnamelist() : mars_inputs
        MARS.apply_overrides!(mars_nl, mars_overrides)

        # ------------------------- 
        # Final actor construction
        # -------------------------
        return new{D,P}(dd, par, nl, mars_nl, nothing, nothing)
    end
end


"""
    ActorMars(dd::IMAS.DD, act::ParametersAllActors; kw...) 

"""
function ActorMars(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorMars(dd, act.ActorMars; kw...)
    step(actor)
    finalize(actor)
    return actor
end


"""
    _label_recipe_series!(plt, label::AbstractString)

IMAS's equilibrium recipe hard-codes `label := ""` on its own series (a forced
default, so a `label` kwarg passed to `plot(dd.equilibrium; label=...)` is silently
discarded — it never reaches the legend). Post-process the resulting plot object
instead: fill in `label` on any still-blank *primary* series (non-primary series,
e.g. the recipe's own dashed q=1 reference line, stay excluded from the legend
regardless of label, so they're left alone).
"""
function _label_recipe_series!(plt, label::AbstractString)
    for sp in plt.subplots, s in sp.series_list
        if s[:primary] && isempty(s[:label])
            s[:label] = label
        end
    end
    return plt
end

function _step(actor::ActorMars)
    dd = actor.dd
    par = actor.par
    chease_namelist = actor.chease_inputs
    mars_namelist = actor.mars_inputs

    # Fail fast on an inconsistent wall setup, before any CHEASE/MARS work. Checked here
    # rather than in run_CHEASE so it applies even when run_equilibrium=false.
    validate_wall_configuration(par)
    validate_vacuum_mesh(par, mars_namelist, chease_namelist)

    # Plot the before_CHEASE equilibrium
    plt = nothing
    if par.do_plot && !isempty(dd.equilibrium.time_slice)
        println("Plotting initial equilibrium...")
        plt = FUSE.Plots.plot(dd.equilibrium; color=:gray, label="before CHEASE", linewidth=3)
        _label_recipe_series!(plt, "before CHEASE")
    end

    # Determine the working directory for CHEASE/MARS execution.
    # If save_dir is empty we create a temporary directory and record its path in
    # par.save_dir, so the caller can reuse it (restart_equilibrium / run_MHD-only)
    # by passing `save_dir=actor.par.save_dir` to the next ActorMars call.
    created_workdir = isempty(par.save_dir)
    run_dir = created_workdir ? mktempdir() : abspath(par.save_dir)
    mkpath(run_dir)
    par.save_dir = run_dir
    @info "ActorMars running in $run_dir"

    # The working directory is process-global, so concurrent ActorMars calls (several tasks in
    # one Julia process) serialize their cd'd Julia file I/O on MARS_CWD_LOCK and release it
    # only while CHEASE/MARS run (run_released!), so the external codes still overlap.
    # A single call never contends for the lock and behaves exactly as before.
    lock(MARS_CWD_LOCK)
    old_dir = pwd()
    task_local_storage(:mars_dirs, (run_dir, old_dir))
    try
        cd(run_dir)

        # poloidal resolution rules, from the q of dd before CHEASE
        if !ismissing(par, :chease_nchi_per_m) && !isempty(dd.equilibrium.time_slice)
            n_tor = abs(mars_namelist.BASIC.RNTOR)
            m2 = ismissing(par, :m_max_margin) ? mars_namelist.BASIC.M2 :
                 ceil(Int, n_tor * maximum(abs, dd.equilibrium.time_slice[].profiles_1d.q)) + par.m_max_margin
            chease_namelist.NCHI = max(chease_namelist.NCHI, 4 * cld(par.chease_nchi_per_m * (m2 + 2), 4))
        end

        #run equilibrium solver to generate initial conditions for MARS
        if par.run_equilibrium
            @info "Running CHEASE equilibrium solver with EQDSK=$(par.EQDSK)."
            run_CHEASE(dd, par, chease_namelist; plt)
            # Overwrite dd.equilibrium with CHEASE's own recomputed pressure/q (from NGA)
            # here rather than in _finalize, so the whole equilibrium story — solve,
            # write back to dd, draw before/after — stays in one place with one live
            # figure handle. Must run before the clear_workdir cleanup below.
            update_equilibrium_from_chease!(dd, par, chease_namelist; plt)
        end

        # run MARS
        if par.run_MHD
            if !ismissing(par, :m_max_margin)
                n_tor = abs(mars_namelist.BASIC.RNTOR)
                mars_namelist.BASIC.M2 = ceil(Int, n_tor * maximum(abs, dd.equilibrium.time_slice[].profiles_1d.q)) + par.m_max_margin
            end
            if par.eigenvalue_search == :most_unstable
                actor.mars_outputs, actor.search = search_most_unstable!(dd, par, mars_namelist)
            else
                actor.mars_outputs = run_MARS(dd, par, mars_namelist)
            end
        end

    finally
        cd(old_dir)
        delete!(task_local_storage(), :mars_dirs)
        unlock(MARS_CWD_LOCK)
    end

    # single display of the finished before/after figure (cf. ActorStationaryPlasma)
    plt !== nothing && _show_plot(plt, par, "equilibrium_before_after")

    # Only auto-clean a directory we created ourselves, and only if requested.
    # When chaining runs that depend on each other's files, set clear_workdir=false.
    if created_workdir && par.clear_workdir
        rm(run_dir; force=true, recursive=true)
    end

    return actor
end


"""
    _finalize(actor::ActorMars)

Store the MARS results into `dd.mhd_linear`:

- growth rate and frequency (`Re(γ)·τ_A`, `Im(γ)·τ_A`, normalized to the Alfvén time)
  in `time_slice[].toroidal_mode[].growthrate` / `.frequency` (see [`store_mode_scalars!`](@ref))
- the toroidal mode number `n_tor` and the dominant poloidal mode number
- the mode structure (displacement eigenfunction, and perturbed velocity if available)
  in `time_slice[].toroidal_mode[].plasma` (see [`store_mode_structure!`](@ref))

When `par.do_plot`, displays the eigenmode harmonic profiles `|Q_m|(s)` for each quantity
MARS actually wrote (ξ⊥, v¹, b¹); the same plots are available on demand via
`plot(actor; quantity=...)` — see [`plot_ActorMars`](@ref).

Does nothing if MARS was not run (e.g. an equilibrium-only run). The `dd.equilibrium`
write-back from CHEASE happens in [`_step`](@ref), not here — see
[`update_equilibrium_from_chease!`](@ref).
"""
function _finalize(actor::ActorMars)
    dd = actor.dd
    par = actor.par

    out = actor.mars_outputs
    out === nothing && return actor

    ml = dd.mhd_linear
    ml.code.name = "MARSQ"
    ml.model_type.index = 1            # global calculation
    ml.model_type.name = "global"
    ml.equations.index = 2             # full MHD
    ml.equations.name = "full"
    ml.ideal_flag = Int(out.ideal)
    ml.ids_properties.comment = "MARS-F/Q linear MHD stability. growthrate and frequency converted " *
                                "to SI from the MARS Alfvén-normalized eigenvalue using the on-axis Alfvén time."

    # On-axis Alfvén time τ_A(0) = R0·sqrt(μ0·ρ0)/B0, used by MARS to normalize the eigenvalue.
    # MARS reports Re(γ)·τ_A (growthrate) and Im(γ)·τ_A (angular frequency); convert back to SI.
    eqt = dd.equilibrium.time_slice[]
    B0 = abs(eqt.global_quantities.vacuum_toroidal_field.b0)
    R0 = dd.equilibrium.vacuum_toroidal_field.r0
    cp1d = dd.core_profiles.profiles_1d[]
    ρ_mass = IMAS.total_mass_density(cp1d)             # [kg/m^3] on the core_profiles grid
    s_cp = sqrt.(cp1d.grid.psi_norm)                   # MARS radial coordinate s = sqrt(ψ_norm)
    τA0 = R0 * sqrt(IMAS.mks.μ_0 * ρ_mass[1]) / B0              # on-axis Alfvén time [s]

    mhd = resize!(ml.time_slice; wipe=false)
    mode = resize!(mhd.toroidal_mode, "n_tor" => out.n_tor)
    store_mode_scalars!(mode, out, τA0)

    # mode structure (eigenfunction)
    if out.mode !== nothing
        ms = out.mode
        ρ_s = IMAS.interp1d(s_cp, ρ_mass).(ms.s)
        τA_profile = R0 .* sqrt.(IMAS.mks.μ_0 .* ρ_s) ./ B0
        grid_type = mars_grid_type(actor.chease_inputs, par.run_equilibrium; par.mars_coord)
        store_mode_structure!(mode, ms, τA_profile; grid_type)

        # eigenmode harmonic profiles |Q_m|(s), one figure per available quantity.
        # Skips quantities MARS did not write (e.g. :bnormal without BPLASMA.OUT).
        if par.do_plot
            for quantity in (:xi, :vnormal, :bnormal)
                _harmonic_profile_series(mode.plasma, quantity) === nothing && continue
                _show_plot(FUSE.Plots.plot(actor; quantity), par, "mode_$quantity")
            end
        end
    end

    return actor
end


function run_CHEASE(dd::IMAS.DD, par, chease_namelist; plt=nothing)

    chease_exec = par.chease_exec
    @assert chease_namelist !== nothing "CHEASE namelist not initialized"

    # CFBAL rescales pressure gradient/edge pressure in the EXPEQ.OUT this run writes out
    # (chease.f RPPF/PREDGE *= CFBAL at output time) — applies regardless of clean/restart.
    setfield!(chease_namelist, :CFBAL, par.beta_fac)

    if par.restart_equilibrium
        if isfile("EXPEQ.OUT")
            @info "Restarting CHEASE from existing equilibrium files."
            # Implement logic to copy existing equilibrium files to current directory
            @info "Replacing EXPEQ with EXPEQ.OUT from previous run for the restart."
            cp("EXPEQ.OUT", "EXPEQ"; force=true)
            # EXPEQ.OUT is in normalized CHEASE units; re-apply the SAME B0/R0 normalization
            # as the original equilibrium (from dd) so the restart does not fall back to the
            # CHEASE defaults (R0EXP=3.0, B0EXP=1.5) and silently rescale the equilibrium.
            B0, R0 = chease_normalization(dd)
            setfield!(chease_namelist, :B0EXP, B0)
            setfield!(chease_namelist, :R0EXP, R0)
        else
            error("Invalid CHEASE run configuration: there is NO EXPEQ.OUT to restart from. Do a CLEAN restart)")
        end
    else
        @info "Clean CHEASE run from dd."
        # extract B0 and R0 for CHEASE normalization and overwrite namelist entries
        B0, R0, NSTTP = write_EXPEQ_file(dd, par; plt)
        setfield!(chease_namelist, :B0EXP, B0)
        setfield!(chease_namelist, :R0EXP, R0)
        setfield!(chease_namelist, :NSTTP, NSTTP)
    end
   
    # Equilibrium rescaling (NCSCAL), owned by par.current_scaling — see its docstring and
    # CHEASE manual §3.6 ("How to perform pressure scan?"). For :fixed_ip, CURRT is CHEASE's
    # dimensionless total current and must be derived from dd's Ip; leaving it at the
    # CHEASEnamelist default (0.3) would silently rescale the equilibrium to an unrelated
    # current, which is precisely the setting a beta scan relies on to hold Ip.
    if par.current_scaling == :fixed_ip
        Ip = dd.equilibrium.time_slice[].global_quantities.ip
        CURRT = abs(Ip / (R0 * B0 / IMAS.mks.μ_0))   # same normalization CHEASE.jl's own writer uses
        setfield!(chease_namelist, :NCSCAL, 2)
        setfield!(chease_namelist, :CURRT, CURRT)
        @info "current_scaling=:fixed_ip — holding Ip=$(round(Ip/1e6; digits=4)) MA (NCSCAL=2, CURRT=$(round(CURRT; digits=6)))"
    elseif par.current_scaling == :fixed_q
        setfield!(chease_namelist, :NCSCAL, 1)
        @info "current_scaling=:fixed_q — holding q=$(chease_namelist.QSPEC) at s=$(chease_namelist.CSSPEC) (NCSCAL=1); Ip will float"
    elseif par.current_scaling == :none
        setfield!(chease_namelist, :NCSCAL, 4)
        @info "current_scaling=:none — no equilibrium rescaling (NCSCAL=4); neither Ip nor q is held"
    else
        error("Unknown current_scaling: $(par.current_scaling)")
    end

    # NVEXP selects the vacuum radial mesh. NVEXP=8 builds an exponential mesh anchored on the
    # FIRST WALL radius RW(2), so chease.f:4447 gates it on `NV.GT.4 .AND. NWBPS.GT.2` — with
    # num_surfaces=1 there is no wall, no branch matches, and CHEASE aborts with
    # `STOP 'INVALID NVEXP OR NV'` (chease.f:4696). Fall back to 1 (equidistant mesh with
    # wall-position matching), which has no such requirement.
    # Valid NVEXP per chease.f: 0,1,2,3,4,5,6,8,10,20,50,60,80,800 — anything else STOPs.
    # Avoid 4: it Newton-iterates for the mesh ratio and can die with `STOP 'NO_CONV'` or
    # `STOP 'NVEXP=4 REXT'`. 1,2,3,5,6 are safe here.
    # A coil surface counts here: it is a bounding surface for CHEASE, though never a wall for MARS.
    if par.num_surfaces + (par.feedback != :none) == 1 && chease_namelist.NVEXP == 8
        @info "num_surfaces=1 leaves no wall for NVEXP=8 to anchor on (CHEASE would abort) — overriding NVEXP=1"
        NVEXP = 1
        setfield!(chease_namelist, :NVEXP, NVEXP)
    end

    # Write CHEASE namelist file
    CHEASE.write_CHEASEnamelist(chease_namelist, "datain")
    # RELAX is not a CHEASEnamelist field: add it as the last entry of the namelist group
    # (when an entry repeats, the last one wins in a Fortran namelist read).
    datain = readlines("datain")
    iend = findlast(l -> strip(l) == "&END", datain)
    iend === nothing && error("datain written by CHEASE.jl has no &END line")
    extra = ["  RELAX = $(par.chease_relax),"]
    # par.chease_extra: "A=1, B=0.1,0.2, C=3" → one "  NAME = values," line per entry
    for m in eachmatch(r"([A-Za-z][A-Za-z0-9_]*)\s*=\s*((?:[^=,]+)(?:,(?![^,=]*=)[^=,]+)*)", par.chease_extra)
        push!(extra, "  $(uppercase(m[1])) = $(strip(m[2])),")
    end
    for (k, l) in enumerate(extra)
        insert!(datain, iend + k - 1, l)
    end
    write("datain", join(datain, "\n") * "\n")

    # Clean up any stale CHEASE output files
    for f in readdir(pwd())
        if startswith(f, "OUT") && occursin("MAR", f)
            @info "Checking deleting: $f" 
            rm(f; force=true)
        end
    end

    # Execute CHEASE
    @assert isfile("datain") "CHEASE input file datain not found"
    @info "Executing CHEASE from $chease_exec"
    isfile(chease_exec) || error("CHEASE executable not found: $chease_exec")

    # One shared handle for stdout and stderr: passing the same file NAME to both opens it twice
    # with independent offsets, and stderr then overwrites the start of the stdout log.
    ok = open("log_chease", "w") do log
        run_released!(pipeline(`$(chease_exec)`, stdin="datain", stdout=log, stderr=log))
    end
    ok || error("CHEASE failed — see log_chease")
    # CHEASE reports an input above a compiled array size (e.g. NCHI > NPCHI) with RECOMPILE and
    # carries on with a truncated mesh
    any(contains("RECOMPILE"), eachline("log_chease")) &&
        error("CHEASE hit a compiled array limit (NCHI=$(chease_namelist.NCHI), NPSI=$(chease_namelist.NPSI)) — see log_chease")
    # Stale OUT*MAR were removed above and CHEASE opens them STATUS='NEW', so they exist only if
    # this run got that far; a CHEASE that dies part-way still leaves most of log_chease behind.
    isfile("OUTRMAR") && isfile("OUTVMAR") || error("CHEASE did not produce OUTRMAR/OUTVMAR — see log_chease")

    # CHEASE does not fail when its nonlinear GS iteration stalls: it writes out whatever the
    # last iterate was, which can be a different equilibrium from the input profiles. Its
    # "NOT CONVERGED" message is printed even for good runs (EPSLON=1e-10 is rarely met), so
    # judge by the final residual instead.
    residuals = Float64[]
    for l in eachline("log_chease")
        m = match(r"RESIDU\s*=\s*([-+0-9.EeDd]+)", l)
        m === nothing || push!(residuals, parse(Float64, replace(m[1], r"[Dd]" => "E")))
    end
    if !isempty(residuals) && residuals[end] > 1e-5
        @warn "CHEASE nonlinear iteration stalled at residual $(residuals[end]) (RELAX=$(par.chease_relax)): " *
              "the output equilibrium may not match the input profiles (check q and Ip against the input). " *
              "Increase par.chease_relax."
    end

    # basic checks on CHEASE output. Key names below match CHEASE's own log labels
    keys = ["GEXP", "Q_ZERO", "Q AT 95% FLUX SURFACE", "Q_EDGE", "TOTAL CURRENT"]
    info = MARS.julia_grep(keys, "log_chease"; extract_values=true)
    @info "CHEASE equilibrium summary" βN = get(info, "GEXP", missing) Ip_A = get(info, "TOTAL CURRENT", missing) q0 = get(info, "Q_ZERO", missing) q95 = get(info, "Q AT 95% FLUX SURFACE", missing) q_edge = get(info, "Q_EDGE", missing)

    # The vacuum mesh, as soon as CHEASE has produced it. This is the only mesh figure a
    # CHEASE-only run (run_MHD=false) or a feedback=:none run ever gets: the MARS-side plot lives
    # in configure_coils!, which run_MARS reaches only with feedback on. IFEED is unknown here —
    # locating the coil surface is configure_coils!'s job — so the coil surface appears as one of
    # the grey surfaces, with the coils themselves marked for reference.
    # Guarded because CHEASE has converged by this point but update_equilibrium_from_chease! has
    # not yet written its results back to dd: a backend problem must not discard a good equilibrium.
    if par.do_plot
        try
            coils = par.feedback != :none && !isempty(dd.coils_non_axisymmetric.coil) ?
                    coil_endpoints(dd, par) : nothing
            plot_vacuum_mesh(par, coils, chease_namelist.NV)
        catch e
            @warn "could not plot the CHEASE vacuum mesh; the equilibrium itself is unaffected" exception = e
        end
    end

    return nothing
end


function run_MARS(dd::IMAS.DD, par, mars_namelist)

    # Coils first: the feedback surface's mesh index (IFEED) must be known to keep it out of IWALL.
    ifeed = configure_feedback!(mars_namelist, dd, par)

    # Resistive-wall settings (NWALL/IWALL/TAUW) are derived from par.wall_type and the
    # CHEASE-computed wall position, never left at struct defaults.
    configure_wall!(mars_namelist, par; ifeed)

    # Coordinate system, owned by par.mars_coord. NCONVCS=1 makes MARS rebuild its mesh on
    # the geometric (polar) angle θ = atan2(Z-Z_axis, R-R_axis) right after reading OUT*MAR
    # (GEOMCS_PLASMA/GEOMCS_VACUUM, marsq.f:1595/1812), so every metric element is continuous
    # across the plasma-vacuum interface (newrun.inc:449). NCONVCS=0 keeps CHEASE's own
    # poloidal angle (set by NER/NEGP). This changes the angle the XPLASMA/BPLASMA harmonics
    # are expanded in; see mars_grid_type.
    # newrun.inc:444: NCONVB1=1 computes PANGLE on the PEST mesh and requires NCONVCS=0, so the
    # override has to happen before NCONVCS is written from par.mars_coord below.
    if mars_namelist.NUMERIC.NCONVB1 == 1 && par.mars_coord == :transfer
        @info("NCONVB1=1 (PANGLE computation) requires NCONVCS=0 (newrun.inc:444), but " *
              "mars_coord=:transfer sets NCONVCS=1 — overriding mars_coord to :normal")
        par.mars_coord = :normal
    end
    setfield!(mars_namelist.NUMERIC, :NCONVCS, mars_nconvcs(par.mars_coord))

    # Initial eigenvalue guess, owned by par.growth_rate_guess as [Re, Im] (a single element is a real guess)
    mars_namelist.BASIC.TALPHA1 = complex(par.growth_rate_guess...)

    # Run REORBIT: NREORBIT is driven entirely by par.num_orbits. It must be set BEFORE RUN.IN is
    # written below: the file is what MARS reads, and nprocs (further down) is derived from the same par.
    setfield!(mars_namelist.REORBIT, :NREORBIT, par.num_orbits)

    # Write final MARS namelist into run directory for MARS execution
    MARS.write_MARS_namelist(mars_namelist, "RUN.IN")

    # Determine which profiles to pull from dd, i.e. experiment
    write_exp_profiles(dd, mars_namelist)

    # REORBIT opens its per-particle files and the per-rank MPI logs with POSITION='APPEND'
    # (reorbit.f:361, mpienv.f:140) and never removes them, so a rerun in the same directory would
    # append to the old ones. Only .OUT: RE_LOSS.IN is an INPUT (initial conditions, reorbit.f:3414).
    foreach(rm, filter(f -> occursin(r"^(RE_TRACE|RE_LOSS|LOG_MPI)\d*\.OUT$", f), readdir()))

    # Execute MARS
    mars_exec = par.mars_exec
    @assert isfile("RUN.IN") "MARS input file RUN.IN not found"
    isfile(mars_exec) || error("MARS executable not found: $mars_exec")

    # MARS itself is serial; REORBIT particle tracing (reorbit.f) is the only part that needs MPI.
    # MARS enters MPI mode only for NREORBIT>1 (mpienv.f: ISMPIRUN=2), so num_orbits<=1 is a SERIAL
    # run: launching ranks anyway makes every rank run the whole solve into the same directory.
    # In MPI mode rank 0 is the master and the other ranks are workers it feeds orbits to
    # dynamically (reorbit.f's RE_TRACING task farm), so any worker count >= 1 works and orbits
    # simply queue; only MORE ranks than num_orbits+1 is a problem (the extras block forever).
    # Locally the rank count is capped at the logical core count, so a large num_orbits queues
    # instead of launching hundreds of ranks; in batch mode the allocation sets the limit.
    nprocs = par.num_orbits > 1 ? par.num_orbits + 1 : 1
    par.run_mode == :local && (nprocs = min(nprocs, Sys.CPU_THREADS))

    if par.run_mode == :batch
        @info "Submitting MARS job to batch system with command: $(par.batch_submit_cmd) and script: mars_job.sh"
        ok = run_batch_mars(mars_exec, par, nprocs)
    elseif par.run_mode == :local
        # Open MPI refuses more ranks than physical cores ("not enough slots") unless told to oversubscribe
        mpi_flags = nprocs > 1 && occursin("Open MPI", read(`$(par.mpirun_exec) --version`, String)) ? ["--oversubscribe"] : String[]
        run_cmd = nprocs > 1 ? `time $(par.mpirun_exec) $mpi_flags -n $nprocs $(mars_exec)` : `time $(mars_exec)`
        @info "Running MARS interactively with command: $run_cmd"
        # one shared handle for stdout and stderr (see run_CHEASE)
        ok = open("log_mars", "w") do log
            run_released!(pipeline(run_cmd, stdout=log, stderr=log))
        end
    else
        error("Unknown run mode: $(par.run_mode). Supported modes are :local and :batch.")
    end


    ok || error("MARS failed — see log_mars")

    # MARS signals failure through its STOP line, not the exit status, and leaves the previous
    # run's *.OUT in place when it aborts — check before reading anything back.
    MARS.check_MARS_finished("log_mars")
    # A namelist MARS cannot read is reported, then MARS still ends with STOP NORMAL (marsq.f:4157)
    any(contains("ERROR AT NAMELIST READ"), eachline("log_mars")) && error("MARS could not read RUN.IN — see log_mars")

    # Display growth rate and iteration count. A linear response run (NCASE=2, e.g. the
    # INCFEED=4/8 coil runs) has no eigenvalue and writes an EMPTY RESULT.OUT; that is normal,
    # so record the run without eigenvalue scalars rather than failing.
    if filesize("RESULT.OUT") == 0
        @info "RESULT.OUT is empty (no eigenvalue — expected for a NCASE=$(mars_namelist.BASIC.NCASE) " *
              "response run); dd.mhd_linear will get the mode structure but no growth rate/frequency."
        iter, growth, freq = -1, NaN, NaN
    else
        iter, growth, freq = MARS.parse_MARS_results("RESULT.OUT")
        @info "MARS iterations = $iter"
        @info "Growth rate = $growth"
        @info "Frequency = $freq"
    end
    MARS.check_MARS_convergence("log_mars")

    # Collect results for storage into dd.mhd_linear (see _finalize).
    # growth/freq are Re(γ)·τ_A and Im(γ)·τ_A, normalized to the Alfvén time.
    n_tor = round(Int, mars_namelist.BASIC.RNTOR)
    ideal = iszero(mars_namelist.BASIC.ETA)

    # Mode structure (eigenfunction): needs the displacement harmonics (XPLASMA.OUT)
    # and the radial grid s (RMZM_F.OUT, written by MARS on the first parameter pass).
    mode = nothing
    if isfile("XPLASMA.OUT") && isfile("RMZM_F.OUT")
        m_pol, xi1, xi2, xi3 = MARS.read_MARS_eigenfunction("XPLASMA.OUT")
        # XPLASMA.OUT zeroes its first radial row for every harmonic, but ξ¹ ∝ s^(|m|-1) means
        # |m|=1 is finite on axis — see MARS.fix_axis_regularity! for the evidence and provenance.
        fixed_m = MARS.fix_axis_regularity!(m_pol, xi1)
        if !isempty(fixed_m)
            @warn "Corrected on-axis displacement for m=$fixed_m: XPLASMA.OUT writes 0 at s=0 for " *
                  "all harmonics, but ξ¹ ∝ s^(|m|-1) leaves |m|=1 finite there (VPLASMA's v¹, which " *
                  "shares the same radial structure since v=γξ, carries the non-zero value). Copied " *
                  "the adjacent radial point into s=0, as RZplot/MacReadVPLASMA.m:41 does. " *
                  "dd.mhd_linear therefore differs from XPLASMA.OUT in exactly these $(length(fixed_m)) point(s)."
        end
        s, R0EXP, RM, ZM, Ns1, s_full, B0EXP = MARS.read_MARS_geometry("RMZM_F.OUT")
        chi, R, Z = MARS.mars_flux_surface_RZ(RM, ZM, R0EXP, Ns1)
        v1 = v2 = v3 = nothing
        if isfile("VPLASMA.OUT")
            _, v1, v2, v3 = MARS.read_MARS_eigenfunction("VPLASMA.OUT")
        end
        # Perturbed magnetic field. BPLASMA.OUT has NO equilibrium block (unlike X/VPLASMA)
        # and spans plasma+vacuum. MARS writes it B0EXP-normalized; scale to Tesla for dd.
        b1 = b2 = b3 = nothing
        if isfile("BPLASMA.OUT")
            _, b1, b2, b3 = MARS.read_MARS_eigenfunction("BPLASMA.OUT"; has_equilibrium_block=false)
            b1 .*= B0EXP
            b2 .*= B0EXP
            b3 .*= B0EXP
        end
        mode = MARS.MarsModeStructure(s, m_pol, xi1, xi2, xi3, v1, v2, v3, b1, b2, b3, s_full, chi, R, Z)
    else
        @info "XPLASMA.OUT and/or RMZM_F.OUT not found; mode structure will not be stored in dd."
    end

    # NITMAX iterations means MARS's own convergence test never passed (iter = -1: no eigenvalue)
    converged = 0 <= iter < mars_namelist.BASIC.NITMAX
    λ, d = MARS.read_MARS_iteration_history("log_mars")
    return MARS.MarsOutputs(n_tor, iter, growth, freq, ideal, mode, converged, λ, d, MARS.read_MARS_inversion_error("log_mars"))
end


"""
    parse_NGA(filename::AbstractString) -> (csm, p, dpdpsi, q)

Parse the `NGA` file CHEASE writes on every run (its own ASCII export of the CSM=s
mesh, pressure, dP/dψ, and q profiles — the block chease.f labels "SECTION ADDED TO
MATCH WITH GA'S EQUILIBRIUM CODE"). `p`/`dpdpsi` are in CHEASE's internal normalized
units; `q` is dimensionless already. `csm` is CHEASE's own equidistant s-mesh.
"""
function parse_NGA(filename::AbstractString)
    lines = readlines(filename)
    npsi1 = parse(Int, strip(lines[1]))

    function read_block(label::AbstractString)
        i = findfirst(l -> occursin(label, l), lines)
        i === nothing && error("NGA: block \"$label\" not found in $filename")
        vals = Float64[]
        j = i + 1
        while length(vals) < npsi1
            append!(vals, parse.(Float64, split(lines[j])))
            j += 1
        end
        return vals
    end

    csm    = read_block("CSM - MESH")
    p      = read_block("P (CSM)")
    dpdpsi = read_block("DP/DPSI(CSM)")
    q      = read_block("Q (CSM)")

    return csm, p, dpdpsi, q
end

"""
    update_equilibrium_from_chease!(dd::IMAS.DD, par, chease_inputs; plt=nothing)

Overwrite `dd.equilibrium.time_slice[].profiles_1d` pressure and q with CHEASE's own
recomputed profiles, read from the `NGA` file CHEASE writes on every run.

`NGA` carries CHEASE-normalized pressure, converted back to SI here using the `B0EXP`
from the namelist actually used. When `plt` is a figure handle (the "before CHEASE" plot
created in [`_step`](@ref)), the post-CHEASE profiles are overlaid onto it.

No-op (with a warning) if `NGA` is absent, e.g. when `clear_workdir` removed it.
"""
function update_equilibrium_from_chease!(dd::IMAS.DD, par, chease_inputs; plt=nothing)
    nga_file = joinpath(par.save_dir, "NGA")
    if !isfile(nga_file)
        @warn "$nga_file not found (clear_workdir may have removed it) — dd.equilibrium not updated from CHEASE."
        return nothing
    end

    csm, p_raw, _, q_new = parse_NGA(nga_file)
    psi_norm_chease = csm .^ 2   # CSM assumed = s = sqrt(psi_norm)

    p_new = p_raw .* chease_inputs.B0EXP^2 ./ IMAS.mks.μ_0

    eqt1d = dd.equilibrium.time_slice[].profiles_1d
    psi_norm_dd = eqt1d.psi_norm

    eqt1d.pressure = IMAS.interp1d(psi_norm_chease, p_new).(psi_norm_dd)
    eqt1d.q = IMAS.interp1d(psi_norm_chease, q_new).(psi_norm_dd)

    # "after" half of the before/after comparison, drawn onto the handle from _step
    if plt !== nothing
        FUSE.Plots.plot!(plt, dd.equilibrium; label="after CHEASE", linewidth=2.5)
        _label_recipe_series!(plt, "after CHEASE")
    end

    return nothing
end


"""
    store_mode_scalars!(mode, out::MARS.MarsOutputs, τA0::Real)

Store the MARS eigenvalue scalars into one `toroidal_mode`: toroidal mode number, and
growth rate / frequency converted from MARS's Alfvén-normalized eigenvalue to SI using
the on-axis Alfvén time `τA0`.
"""
function store_mode_scalars!(mode, out::MARS.MarsOutputs, τA0::Real)
    mode.n_tor = out.n_tor
    # A linear response run has no eigenvalue (empty RESULT.OUT -> NaN in run_MARS): leave
    # growthrate/frequency unset rather than writing NaN into dd.
    if isfinite(out.growthrate) && isfinite(out.frequency)
        mode.growthrate = out.growthrate / τA0         # [1/s]
        mode.frequency = out.frequency / τA0 / (2π)    # [Hz] (MARS gives angular frequency ω·τ_A)
    end
    mode.perturbation_type.name = "MHD"
    mode.perturbation_type.description = "MARS-F/Q linear MHD eigenmode"
    return nothing
end


"""
    mars_nconvcs(mars_coord::Symbol) -> Int

MARS `NCONVCS` for `par.mars_coord`: `:normal -> 0` (stay in CHEASE's poloidal angle),
`:transfer -> 1` (rebuild the mesh on the geometric poloidal angle, newrun.inc:449).
"""
function mars_nconvcs(mars_coord::Symbol)
    mars_coord == :normal && return 0
    mars_coord == :transfer && return 1
    error("Unknown mars_coord: $mars_coord. Supported values are :normal and :transfer.")
end


"""
    mars_grid_type(chease_inputs, run_equilibrium::Bool; mars_coord=:normal) -> Union{Nothing,Tuple{Int,String}}

DD `grid_type` for the eigenfunction's `(s, m)` harmonic grid, derived from the poloidal angle
MARS actually expanded the harmonics in.

With `mars_coord = :transfer` (`NCONVCS=1`) that angle is MARS's own geometric angle
`θ = atan2(Z-Z_axis, R-R_axis)` (GEOMCS_PLASMA, marsq.f), independent of CHEASE, so the answer
is index 26 (`inverse_rhopolnorm_polar_fourier`) whether or not this actor ran CHEASE. The
rest of this docstring describes `mars_coord = :normal` (`NCONVCS=0`), where MARS stays in
the magnetic coordinate system CHEASE was run in.

MARS manual §2.3: the poloidal angle χ is fixed by the Jacobian `J = C(ψ)·R^α·|∇ψ|^µ` with
`α = NER`, `µ = NEGP`. `(α,µ) = (2,0)` is PEST-like straight-field-line; `(α,µ) = (1,-1)` is
equal-arc, which the manual states explicitly is **not** a SFL system. CHEASE.jl defaults to
`(1,-1)`, i.e. equal-arc — the manual's recommended choice for pressure-driven kink/RWM, which
balloon on the low field side.

The radial label is `s = sqrt(ψ_norm)` either way, so only the poloidal-angle half of the
identifier changes: index 24 (`..._straight_field_line_fourier`) vs 25 (`..._equal_arc_fourier`).

Getting this right matters for interpretation, not just bookkeeping: the familiar
"dominant m ≈ n·q" rule holds only in a SFL system, so a spectrum labelled SFL but computed
in equal-arc would be mis-read.

Returns `nothing` when the coordinate system cannot be established — either the equilibrium
came from outside this actor (`run_equilibrium=false`, e.g. `OUT*MAR` copied in, so
`chease_inputs` need not describe it) or `NER`/`NEGP` are a combination with no DD
counterpart. Callers should then leave `grid_type` unset rather than assert a guess.
"""
function mars_grid_type(chease_inputs, run_equilibrium::Bool; mars_coord::Symbol=:normal)
    mars_coord == :transfer && return (26, "inverse_rhopolnorm_polar_fourier")
    if !run_equilibrium
        @warn "run_equilibrium=false: the MARS equilibrium (OUT*MAR) was not produced by this " *
              "actor, so the CHEASE NER/NEGP in chease_inputs need not describe it — leaving " *
              "mhd_linear grid_type unset rather than guessing the poloidal angle convention."
        return nothing
    end
    chease_inputs === nothing && return nothing

    α, µ = chease_inputs.NER, chease_inputs.NEGP
    if (α, µ) == (2, 0)
        return (24, "inverse_rhopolnorm_straight_field_line_fourier")
    elseif (α, µ) == (1, -1)
        return (25, "inverse_rhopolnorm_equal_arc_fourier")
    else
        @warn "CHEASE Jacobian exponents (NER=$α, NEGP=$µ) are neither PEST/SFL (2,0) nor " *
              "equal-arc (1,-1) (MARS manual §2.3), so the poloidal angle has no DD grid_type " *
              "counterpart — leaving mhd_linear grid_type unset."
        return nothing
    end
end


"""
    store_mode_structure!(mode, ms::MARS.MarsModeStructure, τA_profile::AbstractVector; grid_type=nothing)

Store the MARS eigenfunction into `mode.plasma`: the `(s, m)` harmonic grid, the Alfvén-time
profile, the real-space `R(s,χ)`/`Z(s,χ)` geometry used for R,Z-space plotting, the
displacement harmonics (perpendicular/parallel), and the perturbed velocity when MARS wrote
`VPLASMA.OUT`. Also records the dominant poloidal harmonic on `mode`.

`grid_type` is the `(index, name)` pair from [`mars_grid_type`](@ref); when `nothing`, the DD
`grid_type` is left unset rather than asserting an unverified poloidal-angle convention.
"""
function store_mode_structure!(mode, ms::MARS.MarsModeStructure, τA_profile::AbstractVector; grid_type=nothing)
    pl = mode.plasma

    # radial label s = sqrt(ψ_norm) (dim1), poloidal Fourier modes m (dim2).
    # The poloidal angle convention (SFL vs equal-arc) comes from CHEASE's NER/NEGP —
    # see mars_grid_type; left unset when it cannot be established.
    if grid_type !== nothing
        pl.grid_type.index, pl.grid_type.name = grid_type
    end
    pl.grid.dim1 = ms.s
    pl.grid.dim2 = ms.m_pol

    # Alfvén time profile τ_A(s) on the MARS radial grid
    pl.tau_alfven = τA_profile

    # Real-space flux-surface geometry R(s,χ), Z(s,χ) for plotting the mode in R,Z space.
    # The displacement harmonics ξₘ(s) live on (s, m); reconstruct ξ(s,χ)=Σₘ ξₘ(s)·e^{imχ}
    # on this same χ grid and evaluate at (R, Z) to plot.
    cs = pl.coordinate_system
    cs.grid_type.index = 2   # inverse: radial label (dim1) and poloidal angle (dim2)
    cs.grid_type.name = "inverse"
    cs.grid.dim1 = ms.s
    cs.grid.dim2 = ms.chi
    cs.r = ms.R
    cs.z = ms.Z

    # dominant poloidal harmonic = the one with the largest normal displacement
    idom = argmax(vec(maximum(abs.(ms.xi1); dims=1)))
    mode.m_pol_dominant = ms.m_pol[idom]

    # displacement ξ: normal contravariant component -> perpendicular, parallel-like -> parallel
    pl.displacement_perpendicular.real = real.(ms.xi1)
    pl.displacement_perpendicular.imaginary = imag.(ms.xi1)
    pl.displacement_parallel.real = real.(ms.xi3)
    pl.displacement_parallel.imaginary = imag.(ms.xi3)

    # perturbed velocity (3 contravariant components), if MARS wrote VPLASMA.OUT
    if ms.v1 !== nothing
        pl.velocity_perturbed.coordinate1.real = real.(ms.v1)
        pl.velocity_perturbed.coordinate1.imaginary = imag.(ms.v1)
        pl.velocity_perturbed.coordinate2.real = real.(ms.v2)
        pl.velocity_perturbed.coordinate2.imaginary = imag.(ms.v2)
        pl.velocity_perturbed.coordinate3.real = real.(ms.v3)
        pl.velocity_perturbed.coordinate3.imaginary = imag.(ms.v3)
    end

    # perturbed magnetic field [T], if MARS wrote BPLASMA.OUT. Unlike ξ and v this spans
    # plasma+vacuum, so it is split across the two DD nodes that exist for exactly that:
    # coordinate1 is the DD's "first coordinate (radial)", i.e. b-normal.
    if ms.b1 !== nothing
        ns_plasma = length(ms.s)

        pl.b_field_perturbed.coordinate1.real = real.(ms.b1[1:ns_plasma, :])
        pl.b_field_perturbed.coordinate1.imaginary = imag.(ms.b1[1:ns_plasma, :])
        pl.b_field_perturbed.coordinate2.real = real.(ms.b2[1:ns_plasma, :])
        pl.b_field_perturbed.coordinate2.imaginary = imag.(ms.b2[1:ns_plasma, :])
        pl.b_field_perturbed.coordinate3.real = real.(ms.b3[1:ns_plasma, :])
        pl.b_field_perturbed.coordinate3.imaginary = imag.(ms.b3[1:ns_plasma, :])

        # Vacuum region. BPLASMA's vacuum rows live on MARS's OWN vacuum grid (namelist NV),
        # which is NOT in general the CHEASE vacuum grid carried by RMZM_F.OUT (Ns2 = NVEQ1-1).
        # They coincide only when NV == Ns2; overriding NV makes the counts differ. Storing the
        # rows against the RMZM_F grid in that case would silently pair b-field values with the
        # wrong radial coordinates, so only store when the two actually agree.
        n_vac_rows = size(ms.b1, 1) - ns_plasma
        n_vac_grid = length(ms.s_full) - ns_plasma
        if n_vac_rows > 0
            if n_vac_rows == n_vac_grid
                vac = mode.vacuum
                if grid_type !== nothing
                    vac.grid_type.index, vac.grid_type.name = grid_type
                end
                vac.grid.dim1 = ms.s_full[ns_plasma+1:end]
                vac.grid.dim2 = ms.m_pol
                vac.b_field_perturbed.coordinate1.real = real.(ms.b1[ns_plasma+1:end, :])
                vac.b_field_perturbed.coordinate1.imaginary = imag.(ms.b1[ns_plasma+1:end, :])
                vac.b_field_perturbed.coordinate2.real = real.(ms.b2[ns_plasma+1:end, :])
                vac.b_field_perturbed.coordinate2.imaginary = imag.(ms.b2[ns_plasma+1:end, :])
                vac.b_field_perturbed.coordinate3.real = real.(ms.b3[ns_plasma+1:end, :])
                vac.b_field_perturbed.coordinate3.imaginary = imag.(ms.b3[ns_plasma+1:end, :])
            else
                @warn "BPLASMA.OUT has $n_vac_rows vacuum rows (MARS NV grid) but RMZM_F.OUT " *
                      "provides $n_vac_grid vacuum grid points (CHEASE NVEQ1-1); these are different " *
                      "grids, so the vacuum perturbed field is NOT stored in dd.mhd_linear " *
                      "(the plasma region is stored normally). Set MARS NV to match to store both."
            end
        end
    end

    return nothing
end


"""
    chease_normalization(dd::IMAS.DD) -> (B0, R0)

CHEASE/MARS normalization extracted from the equilibrium: `B0 = |B₀|` (vacuum toroidal
field at `R0`) and `R0` (vacuum toroidal field reference major radius). Used for both clean
and restart CHEASE runs so the equilibrium normalization is preserved across restarts.
"""
function chease_normalization(dd::IMAS.DD)
    time_slice = dd.equilibrium.time_slice[]
    B0 = abs(time_slice.global_quantities.vacuum_toroidal_field.b0)
    R0 = dd.equilibrium.vacuum_toroidal_field.r0
    return B0, R0
end


"""
    validate_vacuum_mesh(par, mars_namelist, chease_namelist)

Check MARS's `NV` against the CHEASE vacuum radial mesh it indexes into.

`NV` selects where the ideal-wall boundary condition sits on that mesh (MARS manual §5.1):
`NV=1` puts it on the plasma surface (no vacuum region at all), `NV` = the CHEASE `NV` puts it
at the far field `REXT` (effectively no wall), and intermediate values scan the ideal-wall
radius. The manual states MARS's `NV` "does not have to be equal to (but should not exceed)
the CHEASE input NV" — exceeding it indexes past the end of the vacuum mesh, which MARS does
not check.

Only enforced when this actor actually ran CHEASE (`run_equilibrium=true`) *and* MARS will use
the mesh (`run_MHD=true`). With a supplied `OUT*MAR` the CHEASE namelist here need not describe
the equilibrium that produced it, so there would be nothing trustworthy to compare against.
"""
function validate_vacuum_mesh(par, mars_namelist, chease_namelist)
    (par.run_equilibrium && par.run_MHD) || return nothing
    (mars_namelist === nothing || chease_namelist === nothing) && return nothing

    nv_mars = mars_namelist.BASIC.NV
    nv_chease = chease_namelist.NV

    if nv_mars < 1
        error("Invalid MARS NV = $nv_mars: NV indexes the vacuum radial mesh and must be >= 1 " *
              "(NV=1 places the ideal wall on the plasma surface).")
    end
    if nv_mars > nv_chease
        error(
            "MARS NV = $nv_mars exceeds the CHEASE vacuum mesh NV = $nv_chease. MARS's NV indexes " *
            "the vacuum radial mesh CHEASE built (NV=1 -> ideal wall on the plasma surface, " *
            "NV=$nv_chease -> far field at REXT); MARS manual §5.1 requires it not to exceed the " *
            "CHEASE NV, and MARS itself does not check this. Either lower the MARS NV " *
            "(mars_overrides.BASIC[:NV]) or raise the CHEASE NV (chease_overrides=(NV=...,))."
        )
    end
    return nothing
end


"""
    validate_wall_configuration(par)

Check that `wall_type` and `num_surfaces` agree, in both directions, and that the implied
number of resistive walls is supported.

`num_surfaces` counts *bounding surfaces* (plasma boundary + walls), so the number of
resistive walls is `num_surfaces - 1` and MARS's `NWALL` must equal it — see
[`configure_wall!`](@ref), which derives `NWALL` from `num_surfaces` on that basis.

A resistive wall needs an actual wall contour in the equilibrium: `write_EXPEQ_file` only
builds one when `num_surfaces > 1`, so `wall_type != :no_wall` with the default
`num_surfaces == 1` would send CHEASE no wall at all and silently produce a no-wall
(far-field boundary at `REXT`) result instead of the requested resistive-wall one.
"""
function validate_wall_configuration(par)
    if par.wall_type == :no_wall && par.num_surfaces > 1
        error(
            "Invalid wall configuration: num_surfaces = $(par.num_surfaces) > 1 but " *
            "wall_type = :no_wall. Set a wall_type (:conformal or :resistive_wall), or set " *
            "num_surfaces = 1."
        )
    end
    if par.wall_type != :no_wall && par.num_surfaces <= 1
        error(
            "Invalid wall configuration: wall_type = $(par.wall_type) requires a wall surface " *
            "in the equilibrium, but num_surfaces = $(par.num_surfaces). Set " *
            "num_surfaces > 1 so a wall contour is written to EXPEQ, or set " *
            "wall_type = :no_wall."
        )
    end
    # NWALL = num_surfaces - 1. Multi-wall (NWALL > 1) is not supported yet: CHEASE reports
    # a single wall index NW, so the positions of any further walls cannot be derived.
    if par.num_surfaces > 2
        error(
            "Unsupported wall configuration: num_surfaces = $(par.num_surfaces) implies " *
            "$(par.num_surfaces - 1) resistive walls, but only NWALL <= 1 is supported " *
            "(CHEASE reports a single wall index NW, so additional wall positions cannot be " *
            "determined). Set num_surfaces <= 2."
        )
    end
    return nothing
end


"""
    configure_wall!(mars_namelist, par)

Set the MARS resistive-wall inputs `NWALL`, `IWALL` and `TAUW` from `par`, so they can never
be left at struct defaults that do not correspond to the equilibrium actually being run.

- `wall_type == :no_wall` forces `NWALL = 0`, which is genuinely *no wall*. MARS's vacuum mesh
  runs from the plasma boundary (s=1) out to CHEASE's `REXT` (s=6 in the shipped examples), so
  the B1=0 condition BOWALL applies at the last grid point (marsq.f:3200) exists only to close
  the system and sits far enough out to approximate a wall at infinity.

  Forcing it matters because MARS validates `IWALL` only with the bounds test
  `IWALL(J) > 1 && IWALL(J) < NV` (marsq.f:2144) against that same mesh, which exists
  regardless of how many surfaces CHEASE computed. A leftover `NWALL = 1, IWALL = 22` is
  silently accepted and puts a resistive shell at s≈1.30 — just outside the plasma, nowhere
  near the far field — instead of being ignored.

- otherwise `IWALL` is re-derived from the CHEASE-reported wall index `NW` in `log_chease`
  (e.g. `NW=20` ↔ s=1.2308, matching CHEASE's own reported `RW`), and `TAUW` is taken from
  `par.wall_time_constants`. With a coil surface (`ifeed`, its mesh index), that surface is
  excluded, so it is never a resistive wall.
"""
function configure_wall!(mars_namelist, par; ifeed=nothing)
    basic = mars_namelist.BASIC

    if par.wall_type == :no_wall
        if basic.NWALL != 0
            @info "wall_type=:no_wall — forcing NWALL=0 (no wall; boundary condition at the far-field mesh edge REXT)"
        end
        setfield!(basic, :NWALL, 0)
        setfield!(basic, :IWALL, Int[])
        setfield!(basic, :TAUW, Float64[])
        return nothing
    end

    # Number of resistive walls is set by the equilibrium geometry, not by whatever length
    # IWALL happens to have: num_surfaces counts plasma boundary + walls. Guaranteed to be
    # exactly 1 here by validate_wall_configuration (num_surfaces == 2).
    n_walls = par.num_surfaces - 1

    # Wall position: CHEASE reports the wall grid index as `NW` in log_chease.
    iwall = copy(basic.IWALL)
    if ifeed !== nothing && isfile("log_chease") && isfile("OUTVMAR")
        # CHEASE has no notion of a coil surface: it echoes `RW(J)` for every EXPEQ bounding surface
        # and reports a single `NW`, which may be the coil surface's rather than a wall's.
        # So we sift through log_chease for every RW index and drop the coil surface from that set;
        # the remaining NW is what should go into MARS as IWALL.
        RW = unique(parse(Float64, m[1]) for m in eachmatch(r"RW\(J\)=\s*(\S+)", read("log_chease", String)))
        s = MARS.read_OUTVMAR("OUTVMAR")[1]
        NW = setdiff([argmin(abs.(s .- rw)) for rw in RW if 1 < rw < maximum(RW)], ifeed)
        length(NW) == n_walls ||
            error("expected $n_walls wall surface(s) in CHEASE's vacuum mesh after excluding the coil " *
                  "surface IFEED=$ifeed, got $NW from RW(J)=$RW — a wall and the coil surface cannot " *
                  "share a mesh surface, and MARS does not check IWALL against IFEED")
        @info "Setting IWALL from CHEASE wall index NW = $(NW[1]) (log_chease RW, coil surface IFEED=$ifeed excluded)"
        isempty(iwall) ? push!(iwall, NW[1]) : (iwall[1] = NW[1])
    elseif isfile("log_chease")
        NW_dict = MARS.julia_grep(["NW"], "log_chease"; extract_values=true)
        if haskey(NW_dict, "NW")
            NW = NW_dict["NW"]
            @info "Setting IWALL from CHEASE wall index NW = $NW (log_chease)"
            isempty(iwall) ? push!(iwall, NW) : (iwall[1] = NW)
        else
            @warn "NW not found in log_chease; IWALL left at $iwall — verify it indexes the " *
                  "intended vacuum mesh position, MARS only bounds-checks it"
        end
    else
        @warn "log_chease not found (run_equilibrium=false?); IWALL left at $iwall — verify it " *
              "indexes the intended vacuum mesh position, MARS only bounds-checks it"
    end

    isempty(iwall) && error("wall_type=$(par.wall_type) but no wall position could be determined for IWALL")

    # Drop any extra user-supplied entries: CHEASE wrote only n_walls wall contour(s), and MARS
    # would read conductivity data for walls that do not exist in OUTVMAR.
    if length(iwall) > n_walls
        @warn "IWALL had $(length(iwall)) entries but num_surfaces=$(par.num_surfaces) " *
              "implies $n_walls wall(s); discarding extra entries $(iwall[n_walls+1:end])"
        iwall = iwall[1:n_walls]
    end

    # Wall time constants: a single value is broadcast to every wall.
    tauw = collect(float.(par.wall_time_constants))
    if length(tauw) == 1 && n_walls > 1
        tauw = fill(tauw[1], n_walls)
    elseif length(tauw) != n_walls
        error(
            "wall_time_constants has $(length(tauw)) entries but there are $n_walls wall " *
            "surface(s) (num_surfaces = $(par.num_surfaces)). Provide one τ_w per wall, " *
            "or a single value to apply to all."
        )
    end

    setfield!(basic, :NWALL, n_walls)
    setfield!(basic, :IWALL, iwall)
    setfield!(basic, :TAUW, tauw)

    @info "Resistive wall(s): NWALL=$(basic.NWALL), IWALL=$(basic.IWALL), TAUW=$(basic.TAUW)"
    return nothing
end


"""
    configure_coils!(mars_namelist, dd, par) -> IFEED or nothing

Set MARS FEEDBACK `NCOIL`, `IFEED`, `FCCHI`, `FWCHI` from the coils ([`coil_endpoints`](@ref))
and CHEASE's vacuum mesh (OUTVMAR/OUTRMAR in the run directory): all coils on the mesh surface
nearest to them, which is the coil surface CHEASE meshed, with their angles in the coordinate
`par.mars_coord` selects. No MARS run is needed.

Called by [`configure_feedback!`](@ref), which owns `INCFEED` and the checks around it.
"""
function configure_coils!(mars_namelist, dd::IMAS.DD, par)
    par.feedback == :none && return nothing
    coils = coil_endpoints(dd, par)
    s, R, Z = MARS.read_OUTVMAR("OUTVMAR")
    R0EXP, R00, Z00 = MARS.read_OUTRMAR_header("OUTRMAR")
    surfaces = 2:min(mars_namelist.BASIC.NV, length(s))
    IFEED, FCCHI, FWCHI, dist = MARS.coil_feed_params(R, Z, R0EXP, coils;
        nconvcs=mars_nconvcs(par.mars_coord), origin=(R00, Z00), surfaces)

    fb = mars_namelist.FEEDBACK
    ncoil = size(coils, 1)
    fb.NCOIL, fb.IFEED, fb.FCCHI, fb.FWCHI = ncoil, IFEED, FCCHI, FWCHI

    # The coil surface has to stay inside CHEASE's far-field edge REXT
    REXT = maximum(s)
    s[IFEED] < REXT || error("the coil surface landed on CHEASE's far-field boundary " *
                             "(s=$(s[IFEED]), REXT=$REXT); there is no vacuum region outside the " *
                             "coils left for MARS to apply its boundary condition in")
    @info "Coils: NCOIL=$(fb.NCOIL), IFEED=$IFEED (s=$(round(s[IFEED]; digits=4)) of REXT=$REXT), " *
          "FCCHI=$(round.(FCCHI; digits=5)), FWCHI=$(round.(FWCHI; digits=5)); " *
          "coil ends lie within $(round(maximum(dist); sigdigits=3)) m of the surface"

    # vacuum mesh as MARS sees it (surfaces 1:NV, every 8th χ line), with the coil surface IFEED and the coils
    par.do_plot && plot_vacuum_mesh(par, coils, mars_namelist.BASIC.NV; ifeed=IFEED, zoom=true,
        title="MARS vacuum mesh", name="mars_vacuum_mesh")
    return IFEED
end


"""
    _show_plot(p, par, name) -> p

Display `p`, and save it as `name.png` in `par.save_dir`, the directory this run executed in.

Saves before displaying: a headless session with no GR workstation throws on `display`, and the
figure is more useful on disk than the exception is in the log.
"""
function _show_plot(p, par, name::AbstractString)
    # The run directory, not a directory of its own: the figures are artifacts of this run like
    # datain and log_chease, and keeping them there means a scan cannot overwrite one case's
    # figures with the next one's. isdir rather than mkpath so a run whose temporary directory
    # clear_workdir has already removed does not resurrect it to hold nothing but a PNG.
    if !isempty(par.save_dir) && isdir(par.save_dir)
        file = joinpath(abspath(par.save_dir), "$name.png")
        FUSE.Plots.savefig(p, file)
        @info "Figure saved to $file"
    end
    display(p)
    return p
end


"""
    plot_vacuum_mesh(par, coils, nv; ifeed=nothing, zoom=false, title, name) -> plot

Draw CHEASE's vacuum mesh from `OUTVMAR`/`OUTRMAR` in the current directory: surfaces `1:nv`
and every 8th χ line in grey, the plasma boundary in black, the coil surface `ifeed` in red when
one is given, and the poloidal projection of each row of `coils` in blue. `zoom` crops to the
coil surface, whose detail the far-field mesh out to `REXT` would otherwise swamp.

Reads the mesh from file rather than taking it as an argument so it can run anywhere CHEASE has
already written its output: at the end of [`run_CHEASE`](@ref), where no `IFEED` exists yet, and
from [`configure_coils!`](@ref) once the coil surface has been located.
"""
function plot_vacuum_mesh(par, coils, nv::Int; ifeed=nothing, zoom::Bool=false,
    title::AbstractString="CHEASE vacuum mesh", name::AbstractString="chease_vacuum_mesh")
    s, R, Z = MARS.read_OUTVMAR("OUTVMAR")
    R0EXP, = MARS.read_OUTRMAR_header("OUTRMAR")
    last_surf = min(nv, length(s))
    Rm, Zm = R[1:last_surf, :] .* R0EXP, Z[1:last_surf, :] .* R0EXP
    wrap = [1:size(Rm, 2); 1]
    p = FUSE.Plots.plot(Rm[:, wrap]', Zm[:, wrap]'; color=:gray, linewidth=0.3, label="",
        aspect_ratio=:equal, xlabel="R [m]", ylabel="Z [m]",
        title="$title, surfaces 1:$last_surf", titlefontsize=10)
    plot!(p, Rm[:, 1:8:end], Zm[:, 1:8:end]; color=:gray, linewidth=0.3, label="")
    plot!(p, Rm[1, wrap], Zm[1, wrap]; color=:black, linewidth=2, label="plasma boundary")
    show_feed = ifeed !== nothing && 1 <= ifeed <= last_surf
    show_feed && plot!(p, Rm[ifeed, wrap], Zm[ifeed, wrap]; color=:red, linewidth=2,
        label="coil surface IFEED=$ifeed (s=$(round(s[ifeed]; digits=4)))")
    if coils !== nothing
        for (k, c) in enumerate(eachrow(coils))
            plot!(p, c[[1, 3]], c[[2, 4]]; color=:blue, linewidth=4, label=k == 1 ? "coils" : "")
        end
    end
    if zoom && show_feed
        rc, zc = extrema(Rm[ifeed, :]), extrema(Zm[ifeed, :])
        pad = 0.25 * max(rc[2] - rc[1], zc[2] - zc[1])
        plot!(p; xlims=(rc[1] - pad, rc[2] + pad), ylims=(zc[1] - pad, zc[2] + pad))
    end
    return _show_plot(p, par, name)
end


"""
    configure_coil_current!(mars_namelist, dd, par)

Set MARS FEEDBACK `FEEDI` from the physical `par.coil_current` [A], one entry per poloidal coil
row, phased by `par.coil_phase`. Does nothing when `coil_current == 0`, which leaves `FEEDI` to
`mars_overrides.FEEDBACK[:FEEDI]`.

The conversion needs the *toroidal* array — how many coils there are, their centres, their
toroidal extent and their turns ([`coil_tor_geometry`](@ref)) — which is independent of where the
feedback surface sits, so this applies to every `par.feedback` coil mode. Without that geometry
in `dd` only the plain normalization `I·turns/(R0·B0/μ₀)` is available; see
[`MARS.calculate_MARS_coil_current`](@ref).
"""
function configure_coil_current!(mars_namelist, dd::IMAS.DD, par)
    par.coil_current == 0.0 && return nothing

    fb = mars_namelist.FEEDBACK
    ncoil = fb.NCOIL
    B0, R0 = chease_normalization(dd)
    n_tor = abs(mars_namelist.BASIC.RNTOR)
    geom = coil_tor_geometry(dd, par)
    length(geom) == ncoil || isempty(geom) ||
        error("coil_tor_geometry found $(length(geom)) coil row(s) but NCOIL = $ncoil")
    pattern = isempty(par.coil_pattern) ? nothing : par.coil_pattern

    # MARS.coil_toroidal_pattern tabulates DIII-D's experimental waveforms and guards on N == 6,
    # but six coils per row is not an identification: another machine's six-coil array would get
    # them silently. Only this function knows the machine, so the warning lives here.
    if pattern === nothing
        machine = ismissing(dd.dataset_description.data_entry, :machine) ? "" :
                  dd.dataset_description.data_entry.machine
        machine in ("D3D", "DIII-D") ||
            @warn "no coil_pattern given, so FEEDI falls back to the DIII-D n=$(Int(n_tor)) " *
                  "waveform from MARS.coil_toroidal_pattern" *
                  (isempty(machine) ? "" : " on machine \"$machine\"") *
                  ". The toroidal waveform is an experimental choice, not geometry — set the " *
                  "coil_pattern actor parameter to give this machine's own."
    end

    phases = if isempty(par.coil_phase)
        zeros(ncoil)
    elseif length(par.coil_phase) == 1
        fill(float(par.coil_phase[1]), ncoil)
    elseif length(par.coil_phase) == ncoil
        collect(float.(par.coil_phase))
    else
        error("coil_phase has $(length(par.coil_phase)) entries but there are $ncoil coil row(s); " *
              "give one phase per row, a single value for all, or none")
    end

    amp = map(1:ncoil) do k
        g = isempty(geom) ? (; phi_centres=nothing, dphi=nothing, turns=1.0) : geom[k]
        MARS.calculate_MARS_coil_current(par.coil_current, R0, B0; n=n_tor, g.phi_centres, g.dphi, pattern, g.turns)
    end
    fb.FEEDI = amp .* cis.(deg2rad.(phases))
    @info "Coil current: $(par.coil_current) A -> FEEDI" FEEDI = round.(fb.FEEDI; sigdigits=5) n_tor turns = isempty(geom) ? 1.0 : [g.turns for g in geom] dphi_deg = isempty(geom) ? missing : round.(rad2deg.([g.dphi for g in geom]); digits=2)
    return nothing
end


"""
    configure_feedback!(mars_namelist, dd, par) -> IFEED or nothing

Everything MARS's FEEDBACK namelist needs, gated by `par.feedback`. Returns the feedback-surface
mesh index `IFEED` when coils are in play, `nothing` otherwise (the caller passes it to
[`configure_wall!`](@ref) so the coil surface is never mistaken for a resistive wall).

`par.feedback` owns `INCFEED`, and `INCFEED = 0` is a hard stop on the MARS side: `FEEDCTRL`
returns at `feedback.f:109` before reading a single coil input. So `:none` sets it and leaves —
no coil surface, no geometry, no `FEEDI`. Otherwise:

  - `NCOIL`/`IFEED`/`FCCHI`/`FWCHI` come from the fitted coil surface ([`configure_coils!`](@ref))
  - `FEEDI` comes from `par.coil_current` ([`configure_coil_current!`](@ref))

then the checks MARS itself only makes once it is running:

  - `1 ≤ IFEED < NV` (`feedback.f:147`, `STOP 'IFEED'`)
  - `length(FEEDI) == NCOIL`, all-zero `FEEDI` rejected: `INCFEED=4` with `FEEDI=0` segfaults

`ISENS` is set to `IFEED`, not left alone: MARS defaults `ISENS(0)` to `IFEED` itself
(`feedback.f:76`, manual Table 9 "IFEED,0"), but `ISENS` is in the namelist (`newrun.inc:18`)
and `MARS.write_MARS_namelist` emits every field, so `RUN.IN` always carries an `ISENS` that is read
*after* that default and overwrites it — leaving it would stop MARS with `ISENS(0)`
(`feedback.f:151`) whenever the coil surface is more than one mesh row from it.
"""
function configure_feedback!(mars_namelist, dd::IMAS.DD, par)
    fb = mars_namelist.FEEDBACK
    setfield!(fb, :INCFEED, MARS_INCFEED[par.feedback])
    if par.feedback == :none
        @info "feedback=:none — INCFEED=0, MARS runs with no external coils"
        return nothing
    end

    ifeed = configure_coils!(mars_namelist, dd, par)
    configure_coil_current!(mars_namelist, dd, par)
    setfield!(fb, :ISENS, ifeed)

    nv = mars_namelist.BASIC.NV
    1 <= ifeed < nv ||
        error("IFEED = $ifeed is outside the vacuum mesh MARS accepts, 1 <= IFEED < NV = $nv " *
              "(feedback.f:147, STOP 'IFEED')")
    length(fb.FEEDI) == fb.NCOIL ||
        error("NCOIL = $(fb.NCOIL) coil row(s) but FEEDI has $(length(fb.FEEDI)) entries; set the " *
              "coil_current actor parameter, or one coil current per row via mars_overrides.FEEDBACK[:FEEDI]")
    all(iszero, fb.FEEDI) &&
        error("FEEDI is all zero with INCFEED=$(fb.INCFEED), which segfaults MARS — there is no coil " *
              "current to drive the run. Set the coil_current actor parameter, or FEEDI via mars_overrides.")

    @info "Feedback: INCFEED=$(fb.INCFEED) (feedback=:$(par.feedback)), NCOIL=$(fb.NCOIL), IFEED=$ifeed, ISENS=$(fb.ISENS)"
    return ifeed
end


"""
    search_most_unstable!(dd::IMAS.DD, par, mars_namelist) -> (mars_outputs, search)

Most unstable ideal-MHD mode of the namelist's toroidal mode number, by repeated
[`run_MARS`](@ref) calls in the current (ActorMars run) directory, at the real shifts set
through `par.growth_rate_guess` (left at the shift of the accepted run).

In static ideal MHD the stable spectrum is imaginary and unstable modes are real, so with a
real shift σ above the largest growth rate the most unstable mode is the eigenvalue nearest σ.

 1. MARS at `σ = growth_rate_guess[1]`. The eigenvalue is accepted when MARS converges, or when
    its iteration history has a plateau ([`MARS.find_eigenvalue_plateau`](@ref)): MARS's own
    test (every eigenvector component within 1e-7) is very strict. A plateau followed by drift
    is polished by rerunning at the plateau value.
 2. An accepted mode with `γ > 0.8σ` that is not core-localized is rerun at
    `search_shift_factor·γ`, so that it is certifiably the most unstable. Nothing accepted:
    rerun at `search_shift_weak`; still nothing means no unstable mode was found.

Returns the `MARS.MarsOutputs` of the accepted run, with `growthrate`/`frequency` set to the accepted
eigenvalue (the plateau value for a plateau; NaN, and no mode structure, when no mode was found),
and a named tuple with `status` (`converged`, `plateau`, `polished`, `core_dominated` (the mode
peaks inside ψN = `search_psin_core`; reported, not discarded), `stable` or `nan`), `gamma`,
`omega`, `sigma` (shift of the accepted run), `iters`, `gamma_certified_below` (no other
eigenvalue in `(γ, 2σ-γ)`), `gamma_upper` (`stable`: no unstable eigenvalue above it, from the
closest approach of the iteration), `edge_fraction`, `psin_peak`, `core` and `n_mars_runs`.
The `*.OUT` files left in the run directory are those of the last MARS run.
"""
function search_most_unstable!(dd::IMAS.DD, par, mars_namelist)
    b = mars_namelist.BASIC
    (b.ETA != 0 || b.ROTE != 0 || b.IVISC != 0) &&
        @warn "eigenvalue_search=:most_unstable assumes static ideal MHD (ETA=0, ROTE=0, IVISC=0); with " *
              "ETA=$(b.ETA), ROTE=$(b.ROTE), IVISC=$(b.IVISC) it only finds the eigenvalue nearest each shift"
    σ_start = real(par.growth_rate_guess[1])
    runs = 0

    function solve(σ)
        par.growth_rate_guess = [σ, 0.0]
        runs += 1
        return run_MARS(dd, par, mars_namelist)
    end
    # one shift: accept a converged or plateaued eigenvalue, polishing a plateau that drifted off
    function solve_at(σ)
        out = solve(σ)
        λ, d = out.eigenvalue_history, out.shift_distance_history
        dmin = isempty(d) ? NaN : minimum(filter(isfinite, d[max(1, end ÷ 2):end]); init=Inf)
        pl = MARS.find_eigenvalue_plateau(λ)
        if out.converged
            return (; status="converged", γ=out.growthrate, ω=out.frequency, out, σ, dmin)
        elseif pl !== nothing && pl.hi >= length(λ) - 1
            return (; status="plateau", γ=pl.value, ω=imag(λ[end]), out, σ, dmin)
        elseif pl !== nothing
            out2 = solve(pl.value)
            return (; status=(out2.converged ? "polished" : "plateau_unpolished"),
                γ=(out2.converged ? out2.growthrate : pl.value), ω=out2.frequency, out=out2, σ, dmin)
        else
            return (; status="no_plateau", γ=NaN, ω=NaN, out, σ, dmin)
        end
    end
    accepted(s) = s.status in ("converged", "plateau", "polished")
    metrics(s) = s.out.mode === nothing ? (NaN, NaN) : MARS.mode_edge_metrics(s.out.mode; psin_edge=par.search_psin_edge)

    s = solve_at(σ_start)
    γup = NaN
    if accepted(s) && isfinite(s.γ) && !(metrics(s)[2] < par.search_psin_core) && s.γ > 0.8 * s.σ
        s2 = solve_at(par.search_shift_factor * s.γ)
        accepted(s2) && (s = s2)
    elseif !accepted(s)
        s2 = solve_at(par.search_shift_weak)
        γup = min(σ_start - s.dmin, accepted(s2) ? Inf : par.search_shift_weak - s2.dmin)
        s = s2
    end

    out = s.out
    status, γ, ω, fedge, ψpk, γcert = s.status, s.γ, s.ω, NaN, NaN, NaN
    if accepted(s) && isfinite(γ)
        γ < s.σ && (γcert = 2s.σ - γ)
        fedge, ψpk = metrics(s)
        ψpk < par.search_psin_core && (status = "core_dominated")
    else
        status = accepted(s) ? "nan" : "stable"
        isnan(γup) && status == "stable" && (γup = s.σ - s.dmin)
        γ = ω = NaN
        out.mode = nothing
    end
    out.growthrate, out.frequency = γ, ω
    par.growth_rate_guess = [s.σ, 0.0]
    @info "MARS most unstable n=$(round(Int, abs(b.RNTOR))) mode: $status, γτ_A = $γ ($runs MARS runs)"
    return out, (status=status, gamma=γ, omega=ω, sigma=s.σ, iters=out.iterations, gamma_certified_below=γcert,
        gamma_upper=γup, edge_fraction=fedge, psin_peak=ψpk, core=(status == "core_dominated"), n_mars_runs=runs)
end

"Serializes the cd'd part of concurrent ActorMars calls (see `_step(::ActorMars)`)."
const MARS_CWD_LOCK = ReentrantLock()

"""
    run_released!(cmd) -> Bool

Start `cmd` from the current directory (the ActorMars run directory), then give the working
directory and `MARS_CWD_LOCK` back to other tasks while it runs, and take both back before
returning, so the caller's relative-path I/O after the run still sees its own directory.
Outside an ActorMars step (no `:mars_dirs` in task-local storage) this is `success(cmd)`.
"""
function run_released!(cmd)
    dirs = get(task_local_storage(), :mars_dirs, nothing)
    dirs === nothing && return success(cmd)
    run_dir, home = dirs
    proc = Base.run(cmd; wait=false)  # the child inherits run_dir as its working directory
    cd(home)
    unlock(MARS_CWD_LOCK)
    try
        Base.wait(proc)
    finally
        lock(MARS_CWD_LOCK)
        cd(run_dir)
    end
    return success(proc)
end

function run_batch_mars(mars_exec, par, nprocs)

    run_line = nprocs > 1 ? "time $(par.mpirun_exec) -n $nprocs $mars_exec" : "time $mars_exec"

    script = """
    #!/bin/bash
    #SBATCH --job-name=mars_job
    #SBATCH --ntasks=$nprocs
    #SBATCH --output=log_mars
    #SBATCH --error=log_mars

    cd $(pwd())

    $run_line
    """

    script_file = "mars_job.sh"
    open(script_file, "w") do io
        write(io, script)
    end

    run(`chmod +x $script_file`)

    run(`$(par.batch_submit_cmd) $script_file`)

    return true
end

"""
    get_wall_data(machine::String) -> outline with `.r`, `.z`
    Retrieve limiter (ITER) or vacuum vessel (DIII-D) boundary data for specified machine wall type. 
    This function reads pre-defined JSON files containing the R,Z coordinates of the limiter for 
        different machines (e.g., D3D, ITER, ASDEX, MAST, KSTAR) and returns the R and Z coordinates as vectors. 
        The wall_type argument specifies which machine's limiter data to retrieve.

    """

function get_wall_data(machine::String)
    return IMAS.json2imas(mars_sample_file(machine, "_mars_wall.json")).wall.description_2d[].limiter.unit[1].outline
end


"""
    mars_sample_file(machine, suffix) -> path

Path to one of FUSE's `sample/` machine files, e.g. `mars_sample_file("DIII-D", "_machine.json")`.

`machine` is spelled as `dd.dataset_description.data_entry.machine` spells it, which is
`"DIII-D"` on saved D3D shots while the files are named `D3D_*` — hence the mapping rather
than a plain `machine * suffix`.
"""
function mars_sample_file(machine::AbstractString, suffix::AbstractString)
    stem = get(Dict("D3D" => "D3D", "DIII-D" => "D3D", "ITER" => "ITER"), machine, nothing)
    stem === nothing &&
        error("Unknown machine: $machine. Supported machines are 'D3D', 'DIII-D', 'ITER' for now.")
    path = joinpath(__FUSE__, "sample", stem * suffix)
    isfile(path) || error("$path does not exist")
    return path
end


"""
    with_machine_coils!(dd; machine) -> dd

Give `dd` the machine's non-axisymmetric coils from `sample/<machine>_machine.json`, if it has
none, and return `dd`. `machine` defaults to `dd.dataset_description.data_entry.machine`.

`coils_non_axisymmetric` is static machine hardware: nothing in it depends on the shot, the
time slice or the equilibrium. A `dd` saved before `sample/D3D_machine.json` existed simply has
none, and can have it merged in rather than being regenerated.

`FUSE.case_parameters(:D3D, ods_file)` already does this, by comma-chaining `D3D_machine.json`
ahead of the shot so that `load_ods` merges both and `init!` copies the coils across. This is
for a `dd` loaded straight from file with no `init!` — an archived shot, typically — which is
the one route that would otherwise leave [`coil_endpoints`](@ref) with nothing to work from.
"""
function with_machine_coils!(dd::IMAS.DD; machine::AbstractString="")
    isempty(dd.coils_non_axisymmetric.coil) || return dd

    if isempty(machine)
        ismissing(dd.dataset_description.data_entry, :machine) &&
            error("dd.dataset_description.data_entry.machine is not set; pass machine=\"D3D\" explicitly")
        machine = dd.dataset_description.data_entry.machine
    end

    ods = IMAS.json2imas(mars_sample_file(machine, "_machine.json"))
    isempty(ods.coils_non_axisymmetric.coil) &&
        error("sample/$(machine)_machine.json holds no coils_non_axisymmetric")
    dd.coils_non_axisymmetric = deepcopy(ods.coils_non_axisymmetric)

    @info "Loaded $(length(dd.coils_non_axisymmetric.coil)) non-axisymmetric coils for $machine from sample/"
    return dd
end

"""
    clean_contour(r, z; tol=1e-6) -> (r, z)

Drop repeated vertices (closer than `tol` [m] to the previous one) and close the contour
exactly, so the result has no duplicates and `first == last`.

REORBIT needs this: an open contour breaks its winding-number loss test, and a zero-length
segment makes `RE_BEQ_VAC` divide by zero when it builds the segment normals (the raw D3D EFIT
limiter has one). Orientation is left alone (the loss test uses `|sum of angles| < π`), and
nothing is smoothed or resampled.
"""
function clean_contour(r::AbstractVector{<:Real}, z::AbstractVector{<:Real}; tol::Real=1e-6)
    length(r) == length(z) || error("contour r and z must have the same length ($(length(r)) vs $(length(z)))")
    rc, zc = Float64[], Float64[]
    for (ri, zi) in zip(r, z)
        if isempty(rc) || hypot(ri - rc[end], zi - zc[end]) > tol
            push!(rc, ri)
            push!(zc, zi)
        end
    end
    # drop trailing points that repeat the start, then close exactly
    while length(rc) > 1 && hypot(rc[end] - rc[1], zc[end] - zc[1]) <= tol
        pop!(rc)
        pop!(zc)
    end
    push!(rc, rc[1])
    push!(zc, zc[1])
    return rc, zc
end

"""
    reorbit_limiter(dd::IMAS.DD) -> (r, z)

Particle-loss contour for REORBIT (`KRE_VAC>0`): the official contiguous first-wall limiter
from `IMAS.first_wall(dd.wall)` (default simplification, which only removes collinear points),
passed through [`clean_contour`](@ref). This is the physical first wall, independent of the
MARS resistive wall chosen by `par.wall_type`.
"""
function reorbit_limiter(dd::IMAS.DD)
    fw = IMAS.first_wall(dd.wall)
    isempty(fw.r) && error(
        "REORBIT with KRE_VAC>0 needs a particle-loss limiter, but dd.wall has no official contiguous " *
        "first-wall limiter contour (dd.wall.description_2d[].limiter with type.index == 0)"
    )
    r, z = clean_contour(fw.r, fw.z)
    length(r) >= 4 || error("REORBIT limiter has only $(length(r) - 1) distinct vertices after cleaning; need at least 3")
    return r, z
end


function write_exp_profiles(dd::IMAS.DD, mars_namelist)
    @info "Generating additional PROF*.IN files from experiment or dd."

    profiles = dd.core_profiles.profiles_1d[]
    s = sqrt.(profiles.grid.psi_norm)  # radial coordinate

    # core_transport has no single "chi_perp"/"chi_par" node; both are read off the
    # :combined transport model (sum of all transport models) as the closest DD proxy:
    #   chi_perp (NPROFTTCE) <- ion channel   (total_ion_energy.d, summed over ion species)
    #   chi_par  (NPROFTTCA) <- electron channel (electrons.energy.d), since parallel
    #                           thermal conduction is electron-dominated
    # Evaluated lazily (only if the corresponding flag is actually set to 4 below), so
    # this does not require a :combined model to exist in dd when these profiles are
    # left at their MARS-internal default.
    combined_1d() = dd.core_transport.model[:combined].profiles_1d[]

    from_dd = Symbol[]
    from_mars_default = Symbol[]

    for (flag, outputs, msg) in (
        (
            :NPROFR,
            [("PROFROT.IN", p -> p.ion[1].rotation_frequency_tor)],
            nothing
        ),

        (
            :NPROFN,
            [
                ("PROFDEN.IN", p -> p.ion[1].density),
                ("PROFNE.IN", p -> p.electrons.density)
            ],
            nothing
        ),

        (
            :NPROFWE,
            [("PROFWE.IN", p -> p.rotation_frequency_tor_sonic)],
            nothing
        ),

        (
            :NPROFTTCA,
            [("PROFTTCPARA.IN", _ -> combined_1d().electrons.energy.d)],
            "χ_parallel (thermal) has no dedicated dd node. Using electron energy diffusivity " *
            "from the combined transport model (core_transport.model[:combined].profiles_1d[].electrons.energy.d) " *
            "as a stand-in — not a lookup, an interpretation."
        ),

        (
            :NPROFTTCE,
            [("PROFTTCPERP.IN", _ -> combined_1d().total_ion_energy.d)],
            "χ_perpendicular has no dedicated dd node. Using combined-model total ion energy diffusivity " *
            "(core_transport.model[:combined].profiles_1d[].total_ion_energy.d) as a stand-in — not a lookup, an interpretation."
        ),

        (
            :NPROFIE,
            [
                ("PROFTI.IN", p -> p.ion[1].temperature),
                ("PROFTE.IN", p -> p.electrons.temperature)
            ],
            nothing
        )

    )

        if getfield(mars_namelist.BASIC, flag) == 4
            push!(from_dd, flag)

            msg !== nothing && @info msg

            for (file, getter) in outputs
                profile = getter(profiles) ./ maximum(getter(profiles))
                MARS.write_profile_IN(file, s, profile)
            end
        else
            push!(from_mars_default, flag)
        end
    end

    @info "Profiles written from dd: $from_dd"
    if !isempty(from_mars_default)
        @warn "Profiles NOT written from dd — MARS will use its own internal analytic profile for: $from_mars_default"
    end
end


"""
  Writes a EXPEQ file for CHEASE given dd and mode number
    This function will create the necessary input file for the CHEASE equilibrium solver.
"""
function write_EXPEQ_file(dd::IMAS.DD, par; plt=nothing)

    offset = par.offset  # offset for first wall (RW) in meters
    n_points = par.n_points  # number of points for first wall (RW)

    # initialize eqt from pulse_schedule and core_profiles
    time_slice = dd.equilibrium.time_slice[]
    eqt1d = time_slice.profiles_1d
    
    # populate the input file lines
    minor_radius = time_slice.boundary.minor_radius
    Ip = time_slice.global_quantities.ip
    r_bound = time_slice.boundary.outline.r
    z_bound = time_slice.boundary.outline.z
    z_geo = time_slice.boundary.geometric_axis.z

    # choose B0 & R0 for CHEASE normalization (shared with the restart path)
    B0, R0 = chease_normalization(dd)

    # inverse aspect ratio for CHEASE input
    ϵ = minor_radius / R0

    # get the normalized psi and convert d/dPsi to d/ds coordinate for CHEASE input
    psi_norm = eqt1d.psi_norm
    s = sqrt.(psi_norm)
    pressure = eqt1d.pressure
    pressure_sep = pressure[end]
    pprime = eqt1d.dpressure_dpsi


    if minimum(r_bound) - offset < 0
        error("Offset too large: boundary crosses R < 0 (min R = $(minimum(r_bound)))")
    end

    ## GS current density specification and de-dimensionalization for CHEASE input
    if par.GS_rhs == :FFpr
        NSTTP = 1
        FFpr = 2 * pi * eqt1d.f_df_dpsi
        GS_RHS = FFpr / B0
    elseif par.GS_rhs == :Jtor
        NSTTP = 2
        Jtor = abs.(eqt1d.j_tor)
        GS_RHS = Jtor / (B0 / R0 * IMAS.mks.μ_0)
    elseif par.GS_rhs == :Jpar
        NSTTP = 3
        Jpar = abs.(eqt1d.j_parallel) # NOT right!
        GS_RHS = Jpar / (B0 / R0 * IMAS.mks.μ_0)
    end

    if par.wall_resistivity_type == :Constant
        NDATA = 2
        # set wall resistivity model to constant
    elseif par.wall_resistivity_type == :Variable
        NDATA = 3
        # set wall resistivity model to variable
    else
        NDATA = 1   
    end

    # Remove/smooth the X-point along the boundary
    ab = sqrt((maximum(r_bound) - minimum(r_bound))^2 + (maximum(z_bound) - minimum(z_bound))^2) / 2.0
    pr, pz = limit_curvature(r_bound, z_bound, ab / 20.0)
    rb_new, zb_new = IMAS.resample_2d_path(pr, pz; n_points=n_points, method=:linear)
    
    chease_struct = CHEASE.MartianCHEASE(
        ϵ,
        z_geo/R0,
        pressure_sep,
        B0,
        R0,
        Ip,
        rb_new,
        zb_new,
        NSTTP,
        s,
        GS_RHS,
        pprime,
        NDATA,
        Vector{Float64}[],
        Vector{Float64}[],
    )

    # Overlay onto subplot 1 (the R,Z flux-contour panel) of the "before CHEASE" figure
    # created in _step, using the handle passed in — not a separate figure, and not
    # Plots.jl's implicit current-plot state. _step display()s the finished figure once.
    plt !== nothing && plot!(plt, rb_new, zb_new; subplot=1, linewidth=3., aspect_ratio=:equal, label="Plasma Boundary")

    @assert length(rb_new) == length(zb_new) "R,Z boundary arrays must have the same shape"

    # if there is another surface, calculate its coordinates given an offset and save to file
    if par.num_surfaces > 1 ## WHAT TO DO if > 2
        if par.wall_type == :conformal
            @info "Creating a conformal first wall offset from plasma boundary by $(par.offset)."
            r_lim, z_lim = offset_boundary(rb_new, zb_new, offset)
        elseif par.wall_type == :resistive_wall
            @info "Using wall data .Json for CHEASE equilibrium generation."
            machine = dd.dataset_description.data_entry.machine
            res_wall = get_wall_data(machine)
            r_lim, z_lim = res_wall.r, res_wall.z
        else
            error("write_EXPEQ_file: num_surfaces = $(par.num_surfaces) needs a wall contour, but wall_type = $(par.wall_type) provides none")
        end



        r_lim, z_lim = IMAS.resample_2d_path(r_lim, z_lim; n_points=n_points, method=:linear)

        push!(chease_struct.r_surfaces, r_lim)
        push!(chease_struct.z_surfaces, z_lim)

        plt !== nothing && plot!(plt, r_lim, z_lim; subplot=1, linewidth=1.5, aspect_ratio=:equal, label="MARS resistive wall")
    end

    # Coil surface: one more bounding surface for CHEASE, through the coils. MARS never treats it as a
    # wall (NWALL/IWALL count walls only, see configure_wall!); it only carries the coils (IFEED).
    if par.feedback != :none
        coils = coil_endpoints(dd, par)
        r_coil, z_coil, x = MARS.fit_coil_surface(rb_new, zb_new, coils)
        @info "Coil surface: shift (ΔR, ΔZ) = $(round.(x[1:2]; digits=4)) m, stretch (R, Z) = $(round.(x[3:4]; digits=4))"
        push!(chease_struct.r_surfaces, r_coil)
        push!(chease_struct.z_surfaces, z_coil)
        if plt !== nothing
            plot!(plt, r_coil, z_coil; subplot=1, linewidth=1.5, linestyle=:dash, aspect_ratio=:equal, label="coil surface")
            for c in eachrow(coils)
                plot!(plt, c[[1, 3]], c[[2, 4]]; subplot=1, linewidth=3, color=:black, label="")
            end
        end
    end

    # write to EXPEQ file (CHEASE.write_EXPEQ_file sorts the surfaces innermost-first itself)
    CHEASE.write_EXPEQ_file(chease_struct)   
    
    return B0, R0, NSTTP
end


"""
    coil_endpoints(dd, par) -> Matrix (ncoil × 4)

Poloidal coil rows `[R1 Z1 R2 Z2]` [m] for MARS. From the `dd.coils_non_axisymmetric` coils whose name
starts with `par.coil_set`: each conductor's
element start points projected onto (R,Z), keeping the two most distant; toroidally repeated coils of the
same row (same projection within 1 mm) are kept once. Falls back to `par.coils_RZ`.
"""
function coil_endpoints(dd::IMAS.DD, par)
    if isempty(dd.coils_non_axisymmetric.coil)
        c = par.coils_RZ
        (isempty(c) || length(c) % 4 != 0) &&
            error("feedback=:$(par.feedback) fits a coil surface, but dd.coils_non_axisymmetric has no coils " *
                  "and coils_RZ has $(length(c)) values (need [R1, Z1, R2, Z2] per coil row). A dd loaded " *
                  "from a file saved before sample/*_machine.json existed has no coils: " *
                  "FUSE.with_machine_coils!(dd) merges them in.")
        return permutedims(reshape(collect(float.(c)), 4, :))
    end
    rows = Vector{Vector{Float64}}()
    for coil in dd.coils_non_axisymmetric.coil, cond in coil.conductor
        startswith(coil.name, par.coil_set) || continue
        pts = cond.elements.start_points
        ismissing(pts, :r) && continue
        r, z = pts.r, pts.z
        d, i, j = -1.0, 1, 1
        for a in eachindex(r), b in a+1:lastindex(r)
            dab = hypot(r[a] - r[b], z[a] - z[b])
            dab > d && ((d, i, j) = (dab, a, b))
        end
        row = z[i] >= z[j] ? [r[i], z[i], r[j], z[j]] : [r[j], z[j], r[i], z[i]]
        any(maximum(abs.(row .- q)) < 1e-3 for q in rows) || push!(rows, row)
    end
    isempty(rows) && error("no dd.coils_non_axisymmetric coil named \"$(par.coil_set)*\" has conductor start_points (r, z)")
    return permutedims(reduce(hcat, rows))
end

"""
    coil_tor_geometry(dd, par) -> Vector of (; phi_centres, dphi, turns)

For each coil row of `par.coil_set`, for [`MARS.calculate_MARS_coil_current`](@ref): the toroidal
centre of every coil in the row [rad], the toroidal extent of one coil [rad], and its number of
turns. Rows are matched to [`coil_endpoints`](@ref) by the same (R,Z) projection.

Angles are unwrapped about each coil's circular mean before taking its extent: a coil straddling
φ = ±π (DIII-D's C199 does) otherwise reports an extent of ~2π from `maximum - minimum`.

Empty when `dd.coils_non_axisymmetric` holds no coils, i.e. when the geometry came from
`par.coils_RZ`; the caller then falls back to the plain FEEDI normalization.
"""
function coil_tor_geometry(dd::IMAS.DD, par)
    isempty(dd.coils_non_axisymmetric.coil) && return NamedTuple[]
    rows = Vector{Vector{Float64}}()                 # (R,Z) projection, as in coil_endpoints
    phis = Vector{Vector{Float64}}()                 # toroidal centre of each coil in the row
    exts = Vector{Vector{Float64}}()                 # toroidal extent of each coil in the row
    turns = Float64[]
    for coil in dd.coils_non_axisymmetric.coil, cond in coil.conductor
        startswith(coil.name, par.coil_set) || continue
        pts = cond.elements.start_points
        (ismissing(pts, :r) || ismissing(pts, :phi)) && continue
        r, z, φ = pts.r, pts.z, pts.phi
        d, i, j = -1.0, 1, 1
        for a in eachindex(r), b in a+1:lastindex(r)
            dab = hypot(r[a] - r[b], z[a] - z[b])
            dab > d && ((d, i, j) = (dab, a, b))
        end
        row = z[i] >= z[j] ? [r[i], z[i], r[j], z[j]] : [r[j], z[j], r[i], z[i]]

        # circular mean, then angles relative to it: immune to the ±π branch cut
        μ = angle(sum(cis, φ))
        rel = [angle(cis(f - μ)) for f in φ]
        centre, extent = μ + (maximum(rel) + minimum(rel)) / 2, maximum(rel) - minimum(rel)

        k = findfirst(q -> maximum(abs.(row .- q)) < 1e-3, rows)
        if k === nothing
            push!(rows, row)
            push!(phis, [centre])
            push!(exts, [extent])
            push!(turns, coil.turns)
        else
            push!(phis[k], centre)
            push!(exts[k], extent)
        end
    end
    return [(; phi_centres=phis[k], dphi=sum(exts[k]) / length(exts[k]), turns=turns[k])
            for k in eachindex(rows)]
end


function offset_boundary(xs, ys, d)
    ds = sqrt.(diff(xs).^2 .+ diff(ys).^2)
    t  = cumsum(vcat(0.0, ds))
    s  = t ./ maximum(t)

    itp_raw = linear_interpolation(s, xs)

    # resample onto uniform grid
    s_uniform = range(0.0, 1.0; length=length(s))
    r_uniform = itp_raw.(s_uniform)

    # now cubic spline
    itp_x = CubicSplineInterpolation(s_uniform, r_uniform)

    itp_raw = linear_interpolation(s, ys)

    # resample onto uniform grid
    s_uniform = range(0.0, 1.0; length=length(s))
    z_uniform = itp_raw.(s_uniform)

    # now cubic spline
    itp_y = CubicSplineInterpolation(s_uniform, z_uniform)

    npts = 200
    ss   = range(0,1,length=npts)

    X = Float64[]
    Y = Float64[]

    # Evaluate curve
    xv = itp_x.(ss)
    yv = itp_y.(ss)

    # Gradients (extract scalar from SVector{1})
    dxds = getindex.(Interpolations.gradient.(Ref(itp_x), ss), 1)
    dyds = getindex.(Interpolations.gradient.(Ref(itp_y), ss), 1)

    # Tangents
    normT = sqrt.(dxds.^2 .+ dyds.^2)
    Tx = dxds ./ normT
    Ty = dyds ./ normT

    # Normals
    Nx = -Ty
    Ny =  Tx

    # Offset curve
    X = xv .+ d .* Nx
    Y = yv .+ d .* Ny


    return X, Y
end


#= ======== =#
#  plotting  #
"""
    ef_at_surface(dd; s_target=nothing, ifeed=nothing, n_tor=nothing, mode_index=1)

Perturbed radial field `b¹(m)` at ONE radial surface of a MARS run, read back out of
`dd.mhd_linear` — the error field for an external-coil (INCFEED=4) run.

`store_mode_structure!` already puts BPLASMA.OUT's full plasma+vacuum field into
`mode.plasma`/`mode.vacuum`, so no file is re-read here, and the surface is chosen after the
run (the `IBOUT`/`B123U.OUT` route would have to be chosen before it, and uses an absolute
radial index while `IFEED`/`IWALL` are vacuum-relative).

Pick the surface exactly one way:
  - `s_target` : nearest row in `s = sqrt(ψ_norm)`, plasma (`s<1`) or vacuum
  - `ifeed`    : MARS FEEDBACK `IFEED`, i.e. an OUTVMAR row (row 1 = the plasma boundary at
                 s=1, so `IFEED` as returned by `configure_coils!` lands on the coil surface)

With `n_tor` given, `q` is interpolated from `dd.equilibrium` at that `s` and the resonant
harmonic `m = n·q` is reported along with the nearest stored harmonic's amplitude.

Returns a NamedTuple `(; m, b1, bn, s, region, angle, q, m_resonant, b1_resonant, bn_resonant, m_nearest)`;
`q` and the resonant entries are `nothing` when `n_tor` is not given.

`b1` is MARS's Jacobian-weighted radial field `b¹ = J b·∇s = R √g_χχ b_n` (MARS manual; lengths
normalized by R0EXP, field in T since `run_MARS` scales BPLASMA by B0EXP). With `angle=nothing` it is returned as stored, in the angle MARS ran in (`mode.*.grid_type`:
equal-arc for CHEASE NER=1/NEGP=-1, geometric for `mars_coord=:transfer`), and `bn` is `nothing`.

`angle` re-expands on another poloidal angle θ, using the MARS surface geometry in
`run_dir/RMZM_F.OUT` (`run_dir` = the actor's `save_dir`):
  - `:Geom` : θ = atan2(Z-Z_axis, R-R_axis), the cylindrical angle (the locking model's)
  - `:EA`   : equal arc length
  - `:SFL`  : PEST straight-field-line angle, J ∝ R² — plasma surfaces only, since CHEASE's
              vacuum surfaces are not flux surfaces
EA and SFL are zeroed at the outboard midplane (geometric θ = 0). Then `b1` is b¹ in the new
coordinates (b¹ carries J, so b¹_θ = b¹_χ dχ/dθ), and `bn` is the PHYSICAL normal field
b_n = b¹/(R √g_χχ) [T], both as harmonics `exp(i m θ)`.
"""
function ef_at_surface(dd::IMAS.DD; s_target=nothing, ifeed=nothing, n_tor=nothing, mode_index::Int=1,
                       angle=nothing, run_dir=nothing)
    count(!isnothing, (s_target, ifeed)) == 1 ||
        error("give exactly one of s_target= or ifeed=")

    isempty(dd.mhd_linear.time_slice) && error("dd.mhd_linear is empty — run ActorMars with run_MHD=true first")
    mode = dd.mhd_linear.time_slice[].toroidal_mode[mode_index]

    function harmonics(blk)
        b = blk.b_field_perturbed.coordinate1
        (isempty(b.real) || isempty(blk.grid.dim1)) && return nothing
        return (s=blk.grid.dim1, m=blk.grid.dim2, b=complex.(b.real, b.imaginary))
    end
    pl, vac = harmonics(mode.plasma), harmonics(mode.vacuum)

    if ifeed !== nothing
        vac === nothing && error(
            "vacuum perturbed field is not in dd: either MARS wrote no BPLASMA.OUT vacuum rows, " *
            "or MARS NV != CHEASE NV so store_mode_structure! skipped them (see its @warn). " *
            "Use s_target in the plasma, or rerun with MARS NV == CHEASE NV.")
        # IFEED counts OUTVMAR rows, whose row 1 is the plasma boundary (s=1, = RMZM row Ns1);
        # dd's vacuum block starts one row further out, so IFEED k is vacuum row k-1.
        2 <= ifeed <= length(vac.s) + 1 ||
            error("ifeed=$ifeed outside the stored vacuum grid (2..$(length(vac.s) + 1); " *
                  "1 is the plasma boundary, which lives in mode.plasma)")
        blk, row, region = vac, ifeed - 1, "vacuum, IFEED=$ifeed"
    else
        use_vac = vac !== nothing && (pl === nothing || s_target > maximum(pl.s))
        blk = use_vac ? vac : pl
        blk === nothing && error("no perturbed field stored in dd.mhd_linear")
        row = argmin(abs.(blk.s .- s_target))
        region = use_vac ? "vacuum cell $row" : "plasma"
    end

    s = blk.s[row]
    b1 = blk.b[row, :]
    bn = nothing
    if angle !== nothing
        angle in (:SFL, :EA, :Geom) || error("angle must be :SFL, :EA or :Geom, got $(repr(angle))")
        run_dir === nothing && error("angle=$(repr(angle)) needs run_dir= (the MARS run directory holding RMZM_F.OUT)")
        _, _, RM, ZM, _, s_full, _ = MARS.read_MARS_geometry(joinpath(run_dir, "RMZM_F.OUT"))
        i = argmin(abs.(s_full .- s))
        abs(s_full[i] - s) < 1e-6 || error("s=$s is not a RMZM_F.OUT surface (nearest $(s_full[i])): MARS NV != CHEASE NV?")
        angle == :SFL && s_full[i] > 1 + 1e-9 &&
            error("angle=:SFL is undefined at s=$s: CHEASE's vacuum surfaces are not flux surfaces")

        # surfaces on MARS's own uniform χ grid (normalized by R0EXP); same χ as the b harmonics
        nχ = 1024
        χ = 2π .* (0:nχ-1) ./ nχ
        W = [(k == 0 ? 1.0 : 2.0) * cis(k * c) for c in χ, k in 0:size(RM, 2)-1]
        surf(j) = (real.(W * RM[j, :]), real.(W * ZM[j, :]))
        ∂χ(f) = (circshift(f, -1) .- circshift(f, 1)) .* (nχ / 4π)
        R, Z = surf(i)
        Rχ, Zχ = ∂χ(R), ∂χ(Z)

        # geometric angle about the axis, unwrapped; it also fixes orientation and the origin
        R00, Z00 = real(RM[1, 1]), real(ZM[1, 1])
        θg = atan.(Z .- Z00, R .- R00)
        for k in 2:nχ
            θg[k] -= 2π * round((θg[k] - θg[k-1]) / 2π)
        end
        if angle == :Geom
            θ = θg
            θχ = ((R .- R00) .* Zχ .- (Z .- Z00) .* Rχ) ./ ((R .- R00) .^ 2 .+ (Z .- Z00) .^ 2)
        else
            θχ = if angle == :EA
                hypot.(Rχ, Zχ)
            else   # PEST: dθ/dχ ∝ J_χ/R² = |X_s × X_χ|/R
                j1, j2 = s_full[i+1] > 1 + 1e-9 ? (i - 1, i) : (i - 1, i + 1)
                (R1, Z1), (R2, Z2) = surf(j1), surf(j2)
                ds = s_full[j2] - s_full[j1]
                abs.((R2 .- R1) ./ ds .* Zχ .- (Z2 .- Z1) ./ ds .* Rχ) ./ R
            end
            σ = sign(θg[end] - θg[1])                                      # same sense as geometric θ
            θχ .*= σ * nχ / sum(θχ)                                        # ∮θχ dχ = σ 2π
            θ = cumsum([0.0; (θχ[1:end-1] .+ θχ[2:end]) ./ 2 .* (2π / nχ)])
            # origin at the outboard midplane: θ = 0 where the geometric angle is a multiple of 2π
            t0 = σ * 2π * ceil(σ * θg[1] / 2π)
            θ .-= IMAS.interp1d(σ .* [θg; θg[1] + σ * 2π], [θ; σ * 2π]).(σ * t0)
        end

        b1χ = cis.(χ .* transpose(blk.m)) * b1                             # b¹ on the χ grid
        bnχ = b1χ ./ (R .* hypot.(Rχ, Zχ))                                # b_n [T] (dd's b¹ is already ×B0EXP)
        E = cis.(-transpose(blk.m) .* θ) ./ nχ                            # (1/2π)∮ ⋯ e^{-imθ} dχ
        b1 = vec(sum(b1χ .* E; dims=1))                                   # b¹_θ dθ = b¹_χ dχ
        bn = vec(sum((bnχ .* θχ) .* E; dims=1))
    end
    q = m_res = b_res = bn_res = m_near = nothing
    if n_tor !== nothing
        eqt1d = dd.equilibrium.time_slice[].profiles_1d
        s_eq = sqrt.(IMAS.norm01(eqt1d.psi))                 # s = sqrt(ψ_norm)
        q = IMAS.interp1d(s_eq, eqt1d.q).(min(s, maximum(s_eq)))
        m_res = n_tor * q
        k = argmin(abs.(blk.m .- m_res))
        m_near, b_res = blk.m[k], b1[k]
        bn === nothing || (bn_res = bn[k])
    end
    return (; m=blk.m, b1, bn, s, region, angle, q, m_resonant=m_res, b1_resonant=b_res, bn_resonant=bn_res,
            m_nearest=m_near)
end

#= ======== =#

"""
    _harmonic_profile_series(pl, quantity::Symbol) -> (s, m_pol, Q) or nothing

Pull one eigenmode quantity off `mode.plasma` as complex harmonics `Q[s, m]`, together with
its radial grid and poloidal mode numbers. `nothing` when that quantity was not stored.

- `:xi`      -> perpendicular displacement ξ⊥ [m]
- `:vnormal` -> perturbed velocity, radial (contravariant coordinate1) [m/s]
- `:bnormal` -> perturbed magnetic field, radial (contravariant coordinate1) [T]
"""
function _harmonic_profile_series(pl, quantity::Symbol)
    field, label = if quantity === :xi
        pl.displacement_perpendicular, "|ξ⊥_m|  [m]"
    elseif quantity === :vnormal
        ismissing(pl.velocity_perturbed.coordinate1, :real) && return nothing
        pl.velocity_perturbed.coordinate1, "|v¹_m|  [m/s]"
    elseif quantity === :bnormal
        ismissing(pl.b_field_perturbed.coordinate1, :real) && return nothing
        pl.b_field_perturbed.coordinate1, "|b¹_m|  [T]"
    else
        error("quantity must be :xi, :vnormal or :bnormal, got :$quantity")
    end
    ismissing(field, :real) && return nothing

    Q = field.real .+ im .* field.imaginary
    return pl.grid.dim1, pl.grid.dim2, Q, label
end

"""
    plot(actor::ActorMars; quantity=:xi, m_max=nothing, mode_index=1)

Poloidal-harmonic profiles of a MARS eigenmode: `|Q_m|` versus the radial coordinate
`s = sqrt(ψ_norm)`, one line per poloidal mode number `m`.

This is the spectral counterpart to `plot(dd.mhd_linear)`, which draws the same mode as an
R,Z cross-section instead.

Keyword arguments:
- `quantity`   : `:xi` (displacement ξ⊥), `:vnormal` (v¹), or `:bnormal` (b¹)
- `m_max`      : only harmonics with `m < m_max` are drawn; defaults to `par.m_max_plot`.
                 Follows the Python pipeline's `m_max` convention rather than MATLAB's
                 fixed `m=1:5` list, so it adapts to runs with differing harmonic content.
- `mode_index` : which `toroidal_mode` to plot (default 1)
- `normalize`  : divide by the peak `|Q_m|` over the plotted harmonics, as RZplot does (default false)
- `edge_freeze`: for `:xi`/`:vnormal`, overwrite rows with `s ≥ 0.999` by the last row inside, as
                 RZplot/MacReadVPLASMA.m does to hide the LCFS-point noise (default false)
"""
@recipe function plot_ActorMars(actor::ActorMars; quantity=:xi, m_max=nothing, mode_index=1, normalize=false, edge_freeze=false)
    par = actor.par
    dd = actor.dd

    @assert !isempty(dd.mhd_linear.time_slice) "No MARS results in dd.mhd_linear — was run_MHD=true?"
    mode = dd.mhd_linear.time_slice[].toroidal_mode[mode_index]
    pl = mode.plasma

    got = _harmonic_profile_series(pl, quantity)
    @assert got !== nothing ":$quantity is not stored in dd.mhd_linear for this run " *
                            "(bnormal needs BPLASMA.OUT, vnormal needs VPLASMA.OUT)"
    s, m_pol, Q, ylab = got

    mmax = m_max === nothing ? par.m_max_plot : m_max
    keep = findall(m -> m < mmax, m_pol)
    @assert !isempty(keep) "No harmonics with m < $mmax (available m: $(extrema(m_pol)))"

    A = abs.(Q[:, keep])
    if edge_freeze && quantity !== :bnormal
        I = findlast(<(0.999), s)
        A[I+1:end, :] .= A[I:I, :]
    end
    if normalize
        A ./= maximum(A)
        ylab = "$ylab / max"
    end

    xguide --> "s = √ψ_norm"
    yguide --> ylab
    title --> "$(quantity) harmonics (m < $mmax), n=$(mode.n_tor)"
    legend --> :outerright
    grid --> true

    for (j, k) in enumerate(keep)
        @series begin
            label := "m=$(Int(m_pol[k]))"
            s, A[:, j]
        end
    end
end
