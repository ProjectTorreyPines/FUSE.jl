import NLsolve
using LinearAlgebra
import TJLF: InputTJLF
import GACODE
import ForwardDiff
import NeoclassicalTransport
import TurbulentTransport

import NonlinearSolve, FixedPointAcceleration

#= ================ =#
#  ActorFluxMatcher  #
#= ================ =#
@actor_parameters_struct ActorFluxMatcher{T} begin
    rho_transport::Entry{AbstractVector{T}} = Entry{AbstractVector{T}}("-", "ρ transport grid"; default=0.25:0.1:0.85)
    evolve_Ti::Switch{Symbol} = Switch{Symbol}([:flux_match, :fixed, :replay], "-", "Ion temperature `:flux_match`, keep `:fixed`, or `:replay` from replay_dd"; default=:flux_match)
    evolve_Te::Switch{Symbol} = Switch{Symbol}([:flux_match, :fixed, :replay], "-", "Electron temperature `:flux_match`, keep `:fixed`, or `:replay` from replay_dd"; default=:flux_match)
    evolve_densities::Entry{Union{AbstractDict,Symbol}} =
        Entry{Union{AbstractDict,Symbol}}(
            "-",
            """
            * `:fixed`: no density evolution
            * `:flux_match:` electron flux-match and ions match ne scale while keeping quasi-neutrality, giving a flat zeff
            * `:zeff:` electron flux-match and ions scaled to keep zeff constant while keeping quasi-neutrality
            * `:replay:` replay densities from replay_dd
            * Dict to specify which species are `:flux_match`, kept `:fixed`, used to enforce `:quasi_neutrality`, scaled to `:match_ne_scale`, or `:replay`""";
            default=:flux_match
        )
    evolve_rotation::Switch{Symbol} = Switch{Symbol}([:flux_match, :fixed, :replay], "-", "Rotation `:flux_match`, keep `:fixed`, or `:replay` from replay_dd"; default=:fixed)
    rotation_reference::Switch{Symbol} = Switch{Symbol}(
        [:exb, :main_ion],
        "-",
        """
        Rotation profile that is flux-matched (`evolve_rotation=:flux_match`) or held (`evolve_rotation=:fixed`):
        * `:exb`: the ExB rotation `rotation_frequency_tor_sonic`; the ion rotations follow from it
        * `:main_ion`: the toroidal rotation of the main ion (the momentum carrier); the ExB rotation and the rotation of the other
          ions are recomputed by radial force balance whenever the profiles change, so that pressure gradients feed back on the ExB shear.
          The main ion rotation is taken from its stored data, or else derived from the ExB rotation at the start.
          Not used with `evolve_rotation=:replay`""";
        default=:exb
    )
    poloidal_flow::Switch{Symbol} = Switch{Symbol}(
        [:none, :analytic],
        "-",
        "Poloidal flow model of the radial force balance used with `rotation_reference=:main_ion` (see `IMAS.rotation_frequency_offset`)";
        default=:none
    )
    evolve_pedestal::Entry{Bool} = Entry{Bool}("-", "Evolve the pedestal at each iteration"; default=false)
    evolve_plasma_sources::Entry{Bool} = Entry{Bool}("-", "Update the plasma sources at each iteration"; default=true)
    consistent_fast_pressure::Entry{Bool} = Entry{Bool}("-", "Refresh the total pressure after the sources (and with them the fast-ion pressure) are updated within each evaluation of the flux-matching residual. When false the transport model sees the fast-ion pressure of the previous evaluation, so the residual depends on the order in which it is evaluated"; default=false)
    find_widths::Entry{Bool} = Entry{Bool}("-", "Runs turbulent transport actor TJLF finding widths after first iteration"; default=true)
    max_iterations::Entry{Int} = Entry{Int}("-", "Maximum optimizer iterations"; default=0)
    xtol::Entry{T} = Entry{T}("-", "Tolerance on the solution vector"; default=1E-3, check=x -> @assert x > 0.0 "must be: xtol > 0.0")
    algorithm::Switch{Symbol} =
        Switch{Symbol}(
            [:default, :basic_polyalg, :polyalg, :broyden, :anderson, :simple_trust, :simple_dfsane, :trust, :simple, :old_anderson, :newton, :custom, :none, :external],
            "-",
            "Optimizing algorithm used for the flux matching (`:external` delegates to `ActorFluxMatcherGACODE`, e.g. PORTALS, via input.gacode)";
            default=:default
        )
    custom_algorithm::Entry{NonlinearSolve.AbstractNonlinearSolveAlgorithm} =
        Entry{NonlinearSolve.AbstractNonlinearSolveAlgorithm}("-", "User-defined custom solver from NonlinearSolve")
    jacobian_method::Switch{Symbol} =
        Switch{Symbol}(
            [:default, :finite_diff, :forward_ad],
            "-",
            "Method for computing the transport Jacobian: `:default` (`:forward_ad` for `:simple_trust`, `:finite_diff` otherwise) or explicit `:finite_diff` / `:forward_ad`";
            default=:default
        )
    ad_chunksize::Entry{Int} = Entry{Int}(
        "-",
        """
        ForwardDiff chunk size N for `:forward_ad` Jacobians (0 = let ForwardDiff pick).
        Pinning it keeps the set of `Dual{Tag,Float64,N}` specializations of the TJLF solve finite
        and precompilable, instead of a function of `channels × length(rho_transport)`.
        The default 8 divides the unknown count evenly (no remainder chunk) for 8-radii grids such
        as `rho_transport = 0.1:0.1:0.8` with 2, 3, or 4 evolved channels.""";
        default=8,
        check=x -> @assert x >= 0 "must be: ad_chunksize >= 0"
    )
    step_size::Entry{T} = Entry{T}(
        "-",
        "Step size for each algorithm iteration (note this has a different meaning for each algorithm)";
        default=1.0,
        check=x -> @assert x > 0.0 "must be: step_size > 0.0"
    )
    step_limit::Entry{T} = Entry{T}(
        "-",
        """
        `:simple` algorithm only: largest change of a normalized gradient in one iteration, as a fraction of its value (`Inf` for no limit).
        The limit of each radius and channel is halved when its residual changes sign and doubled, never above `step_limit`,
        after two iterations in a row without a sign change, so that a radius next to a sharp transport threshold closes in
        on it instead of jumping back and forth across it""";
        default=Inf,
        check=x -> @assert x > 0.0 "must be: step_limit > 0.0"
    )
    restart_file::Entry{String} = Entry{String}(
        "-",
        """
        `:simple` algorithm only: file where the state of the solver (normalized gradients of the next iteration, step limits and
        normalizations) is saved at every iteration. A run that finds the file continues from that state, so a flux match that
        does not fit in one job can be run in several. Started on the `dd` of the first run it follows the iterations of an
        uninterrupted run (exactly with `consistent_fast_pressure=true`)"""
    )
    Δt::Entry{Float64} = Entry{Float64}("s", "Evolve for Δt (Inf for steady state)"; default=Inf)
    relax::Entry{Float64} = Entry{Float64}("-", "Relaxation on the final solution"; default=1.0, check=x -> @assert 0.0 <= x <= 1.0 "must be: 0.0 <= relax <= 1.0")
    scale_turbulence_law::Switch{Symbol} =
        Switch{Symbol}([:h98, :ds03], "-", "Scale turbulent transport to achieve a desired confinement law: NOTE: scale law evaluated with include_radiation=false")
    scale_turbulence_value::Entry{T} = Entry{T}(
        "-",
        "Scale turbulent transport to achieve a desired confinement value for the `scale_turbulence_law`";
        default=1.0,
        check=x -> @assert x > 0.0 "must be: turbulence_scale_value > 0.0"
    )
    z_max::Entry{Union{T,NamedTuple}} = Entry{Union{T,NamedTuple}}(
        "m⁻¹",
        """
        Maximum allowed normalized gradient (inverse scale length). Can be:
        * Single value: applies to all channels and radii (e.g., 10.0)
        * NamedTuple for spatially varying limits:
          (core=20.0, edge=100.0, rho_transition=0.80)
          Values are constant at 'core' for rho <= rho_transition, then linearly increase to 'edge' at rho=1.0
        """;
        default=10.0,
        check=x -> begin
            if x isa Real
                @assert x > 0.0 "z_max must be positive"
            elseif x isa NamedTuple
                @assert haskey(x, :core) && haskey(x, :edge) && haskey(x, :rho_transition) "Spatially varying z_max must have :core, :edge, :rho_transition"
                @assert x.core > 0.0 && x.edge > 0.0 "core and edge z_max must be positive"
                @assert 0.0 <= x.rho_transition <= 1.0 "rho_transition must be between 0 and 1"
            end
        end
    )
    do_plot::Entry{Bool} = act_common_parameters(; do_plot=false)
    verbose::Entry{Bool} = act_common_parameters(; verbose=false)
    show_trace::Entry{Bool} = Entry{Bool}("-", "Show convergence trace of nonlinear solver"; default=false)
end

mutable struct ActorFluxMatcher{D,P} <: CompoundAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}
    act::ParametersAllActors{P}
    actor_ct::ActorFluxCalculator{D,P}
    actor_replay::ActorReplay{D,P}
    actor_ped::ActorPedestal{D,P}
    actor_gacode::ActorFluxMatcherGACODE{D,P}
    norms::Vector{D}
    error::D
    err_history::Vector{Vector{D}}
    soft_failures::Dict{Symbol,Int}   # counts of the soft-fail paths below, so a completed run cannot hide them
    ad_info::Dict{Symbol,Float64}     # diagnostics of the implicit derivative of the solution (only filled for Dual element types)
    z_solution::Vector{Float64}       # scaled unknowns of the last solution
    reuse_solution::Bool              # skip the solver and take `z_solution` as the solution (used to iterate derivative parts at a fixed solution)
end

"""
    ActorFluxMatcher(dd::IMAS.DD, act::ParametersAllActors; kw...)

Performs self-consistent transport evolution by matching turbulent/neoclassical transport fluxes to source fluxes.

This actor solves the core transport equation ∇·Γ = S by iteratively adjusting plasma profile
gradients until transport fluxes balance particle/energy sources. The process:

1. **Profile Evolution**: Adjusts temperature/density/rotation profile gradients based on user configuration
2. **Transport Calculation**: Evaluates turbulent and neoclassical transport fluxes using ActorFluxCalculator
3. **Source Calculation**: Updates plasma heating, particle, and momentum sources
4. **Flux Matching**: Minimizes residual (transport_flux - source_flux) using nonlinear solvers
5. **Pedestal Coupling**: Optionally evolves pedestal conditions during the iteration process

Evolution options per channel:
- `:flux_match`: Evolve profile gradients to match transport and source fluxes
- `:fixed`: Keep profiles fixed
- `:replay`: Use profiles from experimental data

Available nonlinear solver `algorithm` options:
`:default`, `:basic_polyalg`, `:polyalg`, `:broyden`, `:anderson`, `:simple_trust`,
`:simple_dfsane`, `:trust`, `:simple`, `:old_anderson`, `:newton` (Levenberg–Marquardt with the exact Jacobian of the full residual), `:custom`, `:none`,
`:external` (delegates the flux match to `ActorFluxMatcherGACODE`, e.g. PORTALS, via input.gacode).
`:default` is `:simple_dfsane` for every transport model.
On solver exception, the actor automatically falls back to `:simple_dfsane`.

For transport models that are too expensive for a Jacobian and have sharp thresholds, `:simple` takes `step_limit`
(largest relative change of a gradient per iteration, adapted per radius and channel) and `restart_file`
(solver state saved at every iteration, from which a later run continues).

Advanced features include turbulence scaling to target confinement laws (H98, DS03),
time-dependent evolution with ∂/∂t terms, and the `z_max` parameter to cap normalized
gradient (inverse scale lengths) during the iteration — either as a uniform scalar or
as a spatially varying `NamedTuple(core, edge, rho_transition)`.
"""
function ActorFluxMatcher(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorFluxMatcher(dd, act.ActorFluxMatcher, act; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function ActorFluxMatcher(dd::IMAS.DD{D}, par::FUSEparameters__ActorFluxMatcher{P}, act::ParametersAllActors{P}; kw...) where {D<:Real,P<:Real}
    logging_actor_init(ActorFluxMatcher)
    par = OverrideParameters(par; kw...)
    actor_ct = ActorFluxCalculator(dd, act.ActorFluxCalculator, act; par.rho_transport)
    actor_replay = ActorReplay(dd, act.ActorReplay, ActorNoOperation(dd, act.ActorNoOperation))
    actor_ped = ActorPedestal(
        dd,
        act.ActorPedestal,
        act;
        ip_from=:core_profiles,
        βn_from=:core_profiles,
        ne_from=:pulse_schedule,
        zeff_from=:pulse_schedule,
        rho_nml=par.rho_transport[end-1],
        rho_ped=par.rho_transport[end])
    actor_gacode = ActorFluxMatcherGACODE(dd, act.ActorFluxMatcherGACODE)
    actor = ActorFluxMatcher(dd, par, act, actor_ct, actor_replay, actor_ped, actor_gacode, D[], D(Inf), Vector{Vector{D}}(), Dict{Symbol,Int}(), Dict{Symbol,Float64}(), Float64[], false)
    actor.actor_replay = ActorReplay(dd, act.ActorReplay, actor)
    return actor
end

"""
    _step(actor::ActorFluxMatcher)

ActorFluxMatcher step
"""
function _step(actor::ActorFluxMatcher{D,P}) where {D<:Real,P<:Real}
    dd = actor.dd
    par = actor.par
    cp1d = dd.core_profiles.profiles_1d[]

    # `:external` delegates the whole flux match to an external code (e.g. PORTALS) via
    # `ActorFluxMatcherGACODE`, mapping the shared ActorFluxMatcher parameters across.
    if par.algorithm == :external
        return _step_external(actor)
    end

    # Apply replay profiles if any evolve options are set to :replay
    evolve_densities = evolve_densities_dictionary(cp1d, par)
    if par.evolve_Te == :replay || par.evolve_Ti == :replay || par.evolve_rotation == :replay ||
                 (!isempty(evolve_densities) && any(evolve == :replay for (_, evolve) in evolve_densities))
        finalize(step(actor.actor_replay))
    end

    # sanitize primary profiles: a coupled/replayed exchange can leave
    # numerically-negative-zero values (observed -2e-11) that blow up
    # fractional powers in collision_frequencies; floor like IMAS's avgZ clamp
    for (arr, floor_val, what) in (
        (cp1d.electrons.temperature, 1.0, "Te"),
        (cp1d.electrons.density_thermal, 1.0, "ne"),
    )
        n_bad = count(x -> !isfinite(x) || x < floor_val, arr)
        if n_bad > 0
            @warn "ActorFluxMatcher: flooring $n_bad unphysical $what values" maxlog = 10
            @. arr = ifelse(isfinite(arr) & (arr >= floor_val), arr, floor_val)
        end
    end
    for ion in cp1d.ion
        if !ismissing(ion, :temperature)
            n_bad = count(x -> !isfinite(x) || x < 1.0, ion.temperature)
            if n_bad > 0
                @warn "ActorFluxMatcher: flooring $n_bad unphysical Ti values ($(ion.label))" maxlog = 10
                @. ion.temperature = ifelse(isfinite(ion.temperature) & (ion.temperature >= 1.0), ion.temperature, 1.0)
            end
        end
        if !ismissing(ion, :density_thermal)
            n_bad = count(x -> !isfinite(x) || x < 0.0, ion.density_thermal)
            if n_bad > 0
                @warn "ActorFluxMatcher: flooring $n_bad negative ni values ($(ion.label))" maxlog = 10
                @. ion.density_thermal = ifelse(isfinite(ion.density_thermal) & (ion.density_thermal >= 0.0), ion.density_thermal, 0.0)
            end
        end
    end

    # make intrinsic sources consistent to start
    modify_electron_density = evolve_densities[:electrons] == :quasi_neutrality
    try
        IMAS.intrinsic_sources!(dd; modify_electron_density, actor.act.ActorSources.fast_density_knee)
    catch e
        isa(e, InterruptException) && rethrow(e)
        rethrow_if_dual_type_error(D, e)
        # cold/low-power coupled regimes: thermalization_time blows up and the
        # fast-ion bookkeeping can transiently produce density-scale negatives
        # inside fast_particles_profiles! (critical_energy x^y DomainError).
        # Sanitize the fast-ion fields and retry; if it still fails, continue
        # with the previous step's sources rather than killing the run.
        actor.soft_failures[:intrinsic_sources_retry] = get(actor.soft_failures, :intrinsic_sources_retry, 0) + 1
        @warn "ActorFluxMatcher: intrinsic_sources! failed ($(sprint(showerror, e))); sanitizing fast-ion fields and retrying" maxlog = 10
        for ion in cp1d.ion
            for field in (:density_fast, :pressure_fast_parallel, :pressure_fast_perpendicular)
                if !ismissing(ion, field)
                    arr = getproperty(ion, field)
                    @. arr = ifelse(isfinite(arr) & (arr >= 0.0), arr, 0.0)
                end
            end
            if !ismissing(ion, :density_fast) && !ismissing(ion, :density_thermal)
                @. ion.density_fast = min(ion.density_fast, 0.8 * ion.density_thermal)
            end
        end
        if !ismissing(cp1d.electrons, :density_fast)
            arr = cp1d.electrons.density_fast
            @. arr = ifelse(isfinite(arr) & (arr >= 0.0), arr, 0.0)
        end
        try
            IMAS.intrinsic_sources!(dd; modify_electron_density, actor.act.ActorSources.fast_density_knee)
        catch e2
            isa(e2, InterruptException) && rethrow(e2)
            actor.soft_failures[:stale_sources] = get(actor.soft_failures, :stale_sources, 0) + 1
            @warn "ActorFluxMatcher: intrinsic_sources! retry failed ($(sprint(showerror, e2))); continuing with stale sources" maxlog = 10
        end
    end

    # freeze current expressions for speed
    IMAS.refreeze!(cp1d, :j_non_inductive) # sum from sources
    IMAS.refreeze!(cp1d, :j_ohmic)
    IMAS.freeze!(cp1d, :rotation_frequency_tor_sonic)
    init_rotation_reference!(cp1d, par)

    initial_cp1d = cp1d_copy_primary_quantities(cp1d)

    if !isinf(par.Δt)
        # "∂/∂t" is to account to changes in the profiles that
        # have happened between t-1 and tnow outside of the flux matcher.
        # The flux_macher then temporarily adds a "∂/∂t implicit" term to this to
        # account for changes that occur because of transport predictions.
        IMAS.time_derivative_source!(dd; poloidal_flow=rotation_poloidal_flow(par))
    end

    @assert nand(typeof(actor.actor_ct.actor_neoc) <: ActorNoOperation, typeof(actor.actor_ct.actor_turb) <: ActorNoOperation) "Unable to fluxmatch when all transport actors are turned off"

    z_init, profiles_paths, fluxes_paths = pack_z_profiles(cp1d, par)
    if par.algorithm == :simple && !ismissing(par, :restart_file) && isfile(par.restart_file)
        # continue a :simple run from the gradients it was about to evaluate, not from those of the profiles
        @assert !(D <: ForwardDiff.Dual) "restart_file is not supported with a Dual-typed dd"
        z_init = convert(typeof(z_init), flux_match_simple_load(par.restart_file, par, length(z_init)).z)
    end
    z_init_scaled = scale_z_profiles(z_init) # scale z_profiles to get smaller stepping using NLsolve
    N_radii = length(par.rho_transport)
    N_channels = round(Int, length(z_init) / N_radii, RoundDown)

    z_scaled_history = []
    err_history = Vector{Vector{D}}()

    actor.norms = fill(D(NaN), N_channels)

    par.verbose && ProgressMeter.ijulia_behavior(:clear)
    prog = ProgressMeter.ProgressUnknown(; dt=0.1, desc="Calls:", enabled=par.verbose)
    old_logging = actor_logging(dd, false)

    # the nonlinear solver always iterates on plain floats: with a Dual element type the residual is
    # evaluated on the Dual dd and only its value part is handed to the solver, so the iterates are
    # those of a Float64 run. The derivatives of the solution are added afterwards (flux_match_implicit)
    if ismissing(par, :scale_turbulence_law)
        opt_parameters = dual_values(z_init_scaled)
    else
        @assert !(D <: ForwardDiff.Dual) "scale_turbulence_law is not supported with a Dual-typed dd"
        opt_parameters = [1.0; z_init_scaled]
    end

    # Resolve :default jacobian_method based on algorithm
    jacobian_method = par.jacobian_method
    if jacobian_method === :default
        jacobian_method = (par.algorithm === :simple_trust) ? :forward_ad : :finite_diff
    end

    # Validate forward_ad requirements; fall back to finite_diff if not supported
    if jacobian_method === :forward_ad
        turb_ok = actor.actor_ct.actor_turb isa ActorTGLF && actor.actor_ct.actor_turb.par.model in (:TJLF, :TGLFNN, :GKNN, :QLNN)
        scale_ok = ismissing(par, :scale_turbulence_law)
        if !turb_ok || !scale_ok
            @warn "jacobian_method=:forward_ad not supported (turb=$(actor.actor_ct.actor_turb isa ActorTGLF ? actor.actor_ct.actor_turb.par.model : typeof(actor.actor_ct.actor_turb)), scale_turbulence_law=$(ismissing(par, :scale_turbulence_law) ? "unset" : par.scale_turbulence_law)); falling back to :finite_diff"
            jacobian_method = :finite_diff
        end
    end

    # derivative-free method: sufficient for every transport model, and much cheaper than chaining solvers
    algorithm = par.algorithm === :default ? :simple_dfsane : par.algorithm

    autodiff = if jacobian_method === :forward_ad
        if par.ad_chunksize > 0
            NonlinearSolve.ADTypes.AutoForwardDiff(; chunksize=par.ad_chunksize)
        else
            NonlinearSolve.ADTypes.AutoForwardDiff()
        end
    else
        NonlinearSolve.ADTypes.AutoFiniteDiff()
    end

    # Different defaults for gradient-based methods
    if par.max_iterations != 0
        max_iterations = abs(par.max_iterations)
    elseif algorithm in (:trust, :simple_trust, :broyden, :polyalg)
        max_iterations = 50
    else
        max_iterations = 500
    end

    # unknowns of the most recent residual evaluation made by the solver (used with a Dual element type)
    last_evaluated = Ref{Vector{Float64}}(Float64[])

    reuse_solution = actor.reuse_solution && length(actor.z_solution) == length(opt_parameters)

    res = try
        if reuse_solution
            res = (zero=copy(actor.z_solution),)

        elseif algorithm == :none
            res = (zero=opt_parameters,)

        elseif algorithm == :newton
            res = flux_match_newton(actor, Vector{Float64}(opt_parameters), initial_cp1d, z_scaled_history, err_history, max_iterations, par.xtol, prog)

        elseif algorithm == :simple
            ftol = Inf # always use xtol condition as in NonlinearSolve.jl
            res = flux_match_simple(actor, opt_parameters, initial_cp1d, z_scaled_history, err_history, max_iterations, ftol, par.xtol, prog)

        else
            # 1. In-place residual
            function f!(F, u, _)
                try
                    if eltype(u) <: ForwardDiff.Dual && jacobian_method === :forward_ad
                        # a solver differentiating f! itself (the Jacobian is normally `jac!` below) — skip history
                        ad_flux_match_errors!(F, u, actor, initial_cp1d; z_scaled_history=nothing, err_history=nothing, prog)
                    else
                        # Standard path: full pipeline through dd
                        if D <: ForwardDiff.Dual
                            last_evaluated[] = Vector{Float64}(u)
                        end
                        # the solver only uses value parts: implicit derivatives of inner searches are not needed here
                        result = Base.ScopedValues.with(IMAS.IMPLICIT_DERIVATIVES => !(D <: ForwardDiff.Dual)) do
                            flux_match_errors(actor, u, initial_cp1d; z_scaled_history, err_history, prog)
                        end
                        F .= dual_values(result.errors)
                    end
                catch e
                    if isa(e, InterruptException)
                        rethrow(e)
                    end
                    rethrow_if_dual_type_error(D, e)
                    @warn "FluxMatcher f! error ($(eltype(u) <: ForwardDiff.Dual ? "AD" : "primal") path): $(sprint(showerror, e))" maxlog = 3
                    F .= Inf
                end
            end

            # 2. Problem definition
            # (the residual uses `initial_cp1d` from the enclosing scope. With a Dual element type it is not
            #  handed to the solver as its parameter object, which would make the solver promote the unknowns
            #  to the dual numbers it finds inside)
            # With jacobian_method = :forward_ad the Jacobian is handed to the solver as `jac`, so that every
            # residual value the solver sees comes from the primal path of f!. When the solver differentiated f!
            # itself, NonlinearSolve's Jacobian cache stored the value of the forward-mode evaluation as the
            # solver's residual; `ad_flux_match_errors!` freezes the pedestal, so Broyden, TrustRegion and the
            # polyalgorithms could step from a residual that is not the solver's.
            nonlinear_function = if jacobian_method === :forward_ad
                function jac!(J, u, _)
                    if D <: ForwardDiff.Dual
                        # on a dd of dual numbers the Jacobian is taken on its zero-derivative copy
                        J .= flux_match_jacobian(actor, Vector{Float64}(u), initial_cp1d)[1]
                        return J
                    end
                    g! = (F, x) -> ad_flux_match_errors!(F, x, actor, initial_cp1d; prog)
                    chunk = par.ad_chunksize > 0 ? ForwardDiff.Chunk{par.ad_chunksize}() : ForwardDiff.Chunk(u)
                    F = similar(u)
                    ForwardDiff.jacobian!(J, g!, F, u, ForwardDiff.JacobianConfig(g!, F, u, chunk))
                    return J
                end
                NonlinearSolve.NonlinearFunction(f!; jac=jac!)
            else
                f!
            end
            problem = NonlinearSolve.NonlinearProblem(nonlinear_function, opt_parameters, D <: ForwardDiff.Dual ? nothing : initial_cp1d)

            # 3. Algorithm selection
            alg = if algorithm == :old_anderson
                NonlinearSolve.NLsolveJL(; method=:anderson, m=4, beta=-par.step_size * 5)

            elseif algorithm == :anderson
                NonlinearSolve.FixedPointAccelerationJL(;
                    algorithm=:Anderson,
                    m=5, # history length
                    dampening=-par.step_size * 0.5,
                    condition_number_threshold=1e8,
                    replace_invalids=:ReplaceVector
                )

            elseif algorithm == :broyden
                if jacobian_method === :forward_ad
                    NonlinearSolve.Broyden(; autodiff, init_jacobian=Val(:true_jacobian))
                else
                    NonlinearSolve.Broyden(; autodiff)
                end

            elseif algorithm == :trust
                NonlinearSolve.TrustRegion(; autodiff)

            elseif algorithm == :simple_trust
                NonlinearSolve.SimpleTrustRegion(; autodiff)

            elseif algorithm == :simple_dfsane
                NonlinearSolve.SimpleDFSane()

            elseif algorithm === :basic_polyalg
                broyden_alg = if jacobian_method === :forward_ad
                    NonlinearSolve.Broyden(; autodiff, init_jacobian=Val(:true_jacobian))
                else
                    NonlinearSolve.Broyden(; autodiff)
                end
                NonlinearSolve.NonlinearSolvePolyAlgorithm((broyden_alg,
                    NonlinearSolve.SimpleTrustRegion(; autodiff),
                    NonlinearSolve.SimpleDFSane()))

            elseif algorithm == :polyalg
                # Default NonlinearSolve algorithm
                NonlinearSolve.FastShortcutNonlinearPolyalg(; autodiff)

            elseif algorithm == :custom
                ismissing(par.custom_algorithm) && error("custom_algorithm must be set to a NonlinearSolve algorithm for algorithm=:custom")
                par.custom_algorithm

            else
                error("Unsupported algorithm: $(algorithm)")
            end

            # 4. Solve with matching tolerances and iteration limits
            # NonlinearSolve abstol is meant to be on u, but actually gets
            #   passed to ftol in NLsolve which is an error on the residual
            # See https://github.com/SciML/NonlinearSolve.jl/issues/593
            abstol = par.xtol

            try
                NonlinearSolve.solve(
                    problem, alg;
                    abstol,
                    maxiters=max_iterations,
                    show_trace=Val(par.show_trace),
                    store_trace=Val(false),
                    verbose=false
                )
            catch e
                if e isa InterruptException
                    rethrow(e)
                end
                rethrow_if_dual_type_error(D, e)
                @warn "$(typeof(e)) in $(algorithm), falling back to SimpleDFSane"
                NonlinearSolve.solve(
                    problem, NonlinearSolve.SimpleDFSane();
                    abstol,
                    maxiters=max_iterations,
                    verbose=false
                )
            end

            # NonlinearSolve returns the first value if the optimization was not successful
            # but we want it to return the best solution, even if the optimization did not
            # reach the desired tolerance
            if !isempty(err_history) && length(err_history) > 1 && norm(err_history[end]) == norm(err_history[1])
                pop!(err_history)
                pop!(z_scaled_history)
            end

            # Extract the solution vector
            if !isempty(err_history)
                k = argmin(map(norm, err_history))
                res = (zero=z_scaled_history[k],)
            else
                res = (zero=opt_parameters,)
            end
        end

    finally
        actor_logging(dd, old_logging)
    end

    # detect cases where all optimization calls failed (e.g. the transport
    # model throws for ANY z when a broken equilibrium poisons its inputs —
    # observed: TGLFNN "P_PRIME_LOC is Missing" after FRESCO non-convergence).
    # Restore entry profiles and soft-fail instead of killing the coupled run.
    if algorithm != :none && !reuse_solution && isempty(err_history)
        actor.soft_failures[:all_optimizations_failed] = get(actor.soft_failures, :all_optimizations_failed, 0) + 1
        @warn "ActorFluxMatcher: all optimization calls failed — restoring entry profiles for this step" maxlog = 10
        cp1d_copy_primary_quantities!(cp1d, initial_cp1d)
        actor.error = Inf
        actor.err_history = err_history
        @ddtime(dd.transport_solver_numerics.convergence.time_step.time = dd.global_time)
        @ddtime(dd.transport_solver_numerics.convergence.time_step.data = actor.error)
        try
            ProgressMeter.finish!(prog)
        catch
        end
        return actor
    end

    actor.z_solution = Vector{Float64}(dual_values(collect(res.zero)))

    # with a Dual element type, attach to the solution its derivatives with respect to the inputs
    if D <: ForwardDiff.Dual
        res = (zero=flux_match_implicit(actor, Vector{Float64}(dual_values(collect(res.zero))), initial_cp1d; z_last=last_evaluated[]),)
    end

    # evaluate profiles at the best-matching gradients; same soft-fail if the
    # final evaluation throws (it re-runs the full transport pipeline)
    out = try
        flux_match_errors(actor, collect(res.zero), initial_cp1d) # z_profiles for the smallest error iteration
    catch e
        isa(e, InterruptException) && rethrow(e)
        rethrow_if_dual_type_error(D, e)
        actor.soft_failures[:final_evaluation_failed] = get(actor.soft_failures, :final_evaluation_failed, 0) + 1
        @warn "ActorFluxMatcher: final flux_match_errors failed ($(sprint(showerror, e))) — restoring entry profiles for this step" maxlog = 10
        cp1d_copy_primary_quantities!(cp1d, initial_cp1d)
        actor.error = Inf
        actor.err_history = err_history
        @ddtime(dd.transport_solver_numerics.convergence.time_step.time = dd.global_time)
        @ddtime(dd.transport_solver_numerics.convergence.time_step.data = actor.error)
        try
            ProgressMeter.finish!(prog)
        catch
        end
        return actor
    end

    # statistics
    actor.error = norm(out.errors)
    actor.err_history = err_history
    @ddtime(dd.transport_solver_numerics.convergence.time_step.time = dd.global_time)
    @ddtime(dd.transport_solver_numerics.convergence.time_step.data = actor.error)
    dd.transport_solver_numerics.ids_properties.name = "FluxMatcher"
    ProgressMeter.finish!(prog; showvalues=progress_ActorFluxMatcher(dd, norm(out.errors)))

    # plotting of the channels that have been evolved
    if par.do_plot
        if ismissing(par, :scale_turbulence_law)
            specials = String[]
        else
            specials = String["scale_turbulence_law"]
        end
        N_specials = length(specials)

        p = plot()
        normed_errors = vcat(map(norm, err_history)...)
        plot!(
            normed_errors;
            color=:black,
            lw=2.0,
            yscale=:log10,
            ylabel="Convergence errror",
            xlabel="Iterations",
            label=@sprintf("total [error = %.3e]", (minimum(normed_errors)))
        )
        for sp in 1:N_specials
            plot!(vcat(map(x -> errors_by_channel(abs.(x), N_radii, N_channels, N_specials).specials, err_history)...)[:, sp]; label=specials[sp])
        end
        for (ch, profiles_path) in enumerate(profiles_paths)
            label = profiles_title(cp1d, profiles_path)
            plot!(vcat(map(x -> errors_by_channel(x, N_radii, N_channels, N_specials).radii_channels, err_history)...)[:, ch]; label)
        end
        display(p)

        # drop the leading `N_specials` elements (e.g. `turbulence_scale`) so that only the z-profiles remain
        channels_evolution = transpose(hcat(map(z -> collect(unscale_z_profiles(z[N_specials+1:end])), z_scaled_history)...))
        data = reshape(channels_evolution, (length(err_history), N_radii, N_channels))
        p = plot()
        for (ch, profiles_path) in enumerate(profiles_paths)
            label = profiles_title(cp1d, profiles_path)
            for kr in 1:length(par.rho_transport)
                plot!(data[:, kr, ch]; ylabel="Inverse scale length [m⁻¹]", xlabel="Iterations", primary=kr == 1, lw=kr, label)
            end
        end
        display(p)

        p = plot(; layout=(N_channels, 2), size=(1000, 300 * N_channels))
        total_flux1d = IMAS.total_fluxes(dd.core_transport, cp1d, par.rho_transport; time0=dd.global_time)
        total_source1d = IMAS.total_sources(dd.core_sources, cp1d; time0=dd.global_time)
        model_type = IMAS.name_2_index(dd.core_transport.model)
        for (ch, (profiles_path, fluxes_path)) in enumerate(zip(profiles_paths, fluxes_paths))
            plot!(
                IMAS.goto(total_source1d, fluxes_path[1:end-1]),
                Val(fluxes_path[end]);
                flux=true,
                subplot=2 * ch - 1,
                name="total sources",
                color=:blue,
                linewidth=2,
                show_zeros=true
            )
            for model in dd.core_transport.model
                if !ismissing(IMAS.goto(model.profiles_1d[], fluxes_path), :flux)
                    if model.identifier.index == model_type[:anomalous]
                        plot_opts = Dict(:markershape => :diamond, :markerstrokewidth => 0.5, :linewidth => 0, :color => :orange)
                    elseif model.identifier.index == model_type[:neoclassical]
                        plot_opts = Dict(:markershape => :cross, :linewidth => 0, :color => :purple)
                    else
                        continue
                    end
                    plot!(IMAS.goto(model.profiles_1d[], fluxes_path), Val(:flux); subplot=2 * ch - 1, plot_opts...)
                end
            end
            plot!(IMAS.goto(total_flux1d, fluxes_path), Val(:flux); subplot=2 * ch - 1, color=:red, label="total transport", linewidth=2)

            title = profiles_title(cp1d, profiles_path)
            plot!(IMAS.goto(initial_cp1d, profiles_path[1:end-1]), profiles_path[end]; subplot=2 * ch, label="before", linestyle=:dash, color=:black)
            plot!(IMAS.goto(cp1d, profiles_path[1:end-1]), profiles_path[end]; subplot=2 * ch, label="after", title)
            if profiles_path[end] != :momentum_tor
                plot!(; subplot=2 * ch, ylim=[0, Inf])
            end
        end
        display(p)
    end

    IMAS.unfreeze!(cp1d, :j_ohmic)
    IMAS.unfreeze!(cp1d, :j_non_inductive)

    # final relaxation of profiles
    if par.relax < 1.0
        for profiles_path in profiles_paths
            field = profiles_path[end]
            ids1 = IMAS.goto(cp1d, profiles_path[1:end-1])
            ids2 = IMAS.goto(initial_cp1d, profiles_path[1:end-1])
            if !ismissing(ids1, field) && !ismissing(ids2, field)
                value1 = getproperty(ids1, field)
                value2 = getproperty(ids2, field)
                value = par.relax * value1 + (1.0 - par.relax) * value2
                setproperty!(ids1, field, value)
            end
        end

        # transfer t_i_average to individual ions temperature and restore t_i_average as expression
        for ion in cp1d.ion
            ion.temperature = cp1d.t_i_average
        end
        IMAS.unfreeze!(cp1d, :t_i_average)

        # refresh intrinsic sources with relaxed profiles
        IMAS.intrinsic_sources!(dd; modify_electron_density, actor.act.ActorSources.fast_density_knee)

        # Ensure quasi neutrality if densities are evolved
        # NOTE: check_evolve_densities() takes care of doing proper error handling for user inputs
        for (species, evolve) in evolve_densities
            if evolve == :quasi_neutrality
                IMAS.enforce_quasi_neutrality!(cp1d, species)
                break
            end
        end

        # ExB rotation consistent with the relaxed profiles
        rotation_from_reference!(cp1d, par)
    end

    # remove the temporary `∂/∂t implicit` term and update the full `∂/∂t` term
    if !isinf(par.Δt)
        deleteat!(dd.core_sources.source, :time_derivative, "identifier.name" => "∂/∂t implicit")
        IMAS.time_derivative_source!(dd; poloidal_flow=rotation_poloidal_flow(par))
    end

    # free pressure expressions
    IMAS.unfreeze!(cp1d.electrons, :pressure_thermal)
    IMAS.unfreeze!(cp1d.electrons, :pressure)
    for ion in cp1d.ion
        IMAS.unfreeze!(ion, :pressure_thermal)
        IMAS.unfreeze!(ion, :pressure)
    end
    for field in [:pressure_ion_total, :pressure_thermal, :pressure]
        IMAS.unfreeze!(cp1d, field)
    end

    # free rotation expressions (skip if replaying to keep copied data, or if the main ion rotation is the
    # reference, in which case the stored ion rotations are consistent with the ExB rotation and the poloidal flow model)
    if par.evolve_rotation != :replay && !uses_main_ion_rotation(par)
        for ion in cp1d.ion
            IMAS.unfreeze!(ion, :rotation_frequency_tor)
        end
    end

    return actor
end

"""
    _step_external(actor::ActorFluxMatcher)

Delegate the flux match to an external code (e.g. PORTALS) through `ActorFluxMatcherGACODE`.

The shared `ActorFluxMatcher` parameters are mapped onto the external actor:
  - `rho_transport`                       → `rho_transport`
  - `evolve_Te/Ti/densities == :flux_match` → `predicted_channels` (`:te`/`:ti`/`:ne`)
  - `evolve_rotation`                     → `evolve_rotation` (`:flux_match` or `:fixed`; `:replay` falls back to `:fixed`)
  - `max_iterations` (when > 0)           → `max_iterations`
  - `act.ActorTGLF.sat_rule`              → saturation rule for the external TGLF runs

Code-plumbing parameters (`executable`, `save_dir`, file names) come from `act.ActorFluxMatcherGACODE`.
"""
function _step_external(actor::ActorFluxMatcher)
    dd = actor.dd
    par = actor.par
    cp1d = dd.core_profiles.profiles_1d[]

    # Which channels the external code should flux-match
    predicted_channels = Symbol[]
    par.evolve_Te == :flux_match && push!(predicted_channels, :te)
    par.evolve_Ti == :flux_match && push!(predicted_channels, :ti)
    evolve_densities = evolve_densities_dictionary(cp1d, par)
    if !isempty(evolve_densities) && any(evolve == :flux_match for (_, evolve) in evolve_densities)
        push!(predicted_channels, :ne)
    end

    # Map ActorTGLF's saturation rule onto the base set the external code understands
    # (`:sat0quench`→`:sat0`, `:sat1geo`→`:sat1`).
    tglf_sat = actor.act.ActorTGLF.sat_rule
    sat_rule = tglf_sat === :sat0quench ? :sat0 : tglf_sat === :sat1geo ? :sat1 : tglf_sat

    # Only override max_iterations when the user set a positive value; otherwise keep the
    # external actor's own default (ActorFluxMatcher defaults max_iterations to 0).
    overrides = Dict{Symbol,Any}(
        :rho_transport => par.rho_transport,
        :predicted_channels => predicted_channels,
        :sat_rule => sat_rule,
        :evolve_rotation => (par.evolve_rotation == :flux_match ? :flux_match : :fixed)
    )
    if par.max_iterations > 0
        overrides[:max_iterations] = par.max_iterations
    end

    actor.actor_gacode = ActorFluxMatcherGACODE(dd, actor.act.ActorFluxMatcherGACODE; overrides...)
    finalize(step(actor.actor_gacode))

    return actor
end

"""
    flux_match_implicit(actor::ActorFluxMatcher{D,P}, z_scaled::Vector{Float64}, initial_cp1d; z_last::Vector{Float64}=Float64[]) where {D<:ForwardDiff.Dual,P<:Real}

Derivatives of the flux-matched solution with respect to the inputs carried by the Dual element type.

The solver has converged the residual `F(z, θ)` on value parts at `z = z_scaled`. Around that point the
solution responds to the inputs θ as

    dz/dθ = -(∂F/∂z)⁺ ∂F/∂θ

  - `∂F/∂θ` are the partials of the full residual evaluated on the Dual dd at fixed `z`
    (sources, time-derivative terms, pedestal and transport fluxes all included);
  - `∂F/∂z` is the Jacobian of the same residual, obtained by seeding `z` on a copy of the dd whose
    partials are zero, `N` columns per evaluation where `N` is the number of partials of `D`;
  - the pseudo-inverse reduces to the inverse for a regular Jacobian. Unknowns that sit on the
    `z_max` clamp have a zero column: they do not respond to the inputs and are left out.

The residual carries memory of previous evaluations (see `settled_flux_match_errors`). Every derivative
is therefore taken from a settled evaluation, which is the residual of the self-consistent state.
Afterwards the last evaluation of the solver (`z_last`) is repeated, so that the state left in the dd,
and with it the values of everything computed next, is the one a Float64 run has at this point.

When the solver stopped at a finite residual the result is the response of the nearby solution of
`F(z, θ) = F(z_scaled, θ₀)`. The residual norm, the Jacobian condition number and the number of
clamped unknowns are stored in `actor.ad_info`.

Returns the scaled unknowns as Dual numbers.
"""
function flux_match_implicit(
    actor::ActorFluxMatcher{D,P},
    z_scaled::Vector{Float64},
    initial_cp1d::IMAS.core_profiles__profiles_1d;
    z_last::Vector{Float64}=Float64[]) where {D<:ForwardDiff.Dual,P<:Real}

    n = length(z_scaled)
    N = IMAS.npartials(actor.dd)

    # ∂F/∂θ at fixed unknowns
    F = settled_flux_match_errors(actor, D.(z_scaled), initial_cp1d)
    Fθ = partials_matrix(F)
    Fval = dual_values(F)
    actor.ad_info[:residual_norm] = norm(Fval)
    if !all(isfinite, Fθ)
        error("ActorFluxMatcher: non-finite derivatives of the flux-matching residual with respect to the inputs ($(count(!isfinite, Fθ)) of $(length(Fθ)) entries)")
    end

    # ∂F/∂z on a copy of the dd that carries no input derivatives
    J, FJ = flux_match_jacobian(actor, z_scaled, initial_cp1d; Fref=Fval, full_copy=get(actor.ad_info, :jacobian_full_copy, 0.0) == 1.0)
    mismatch = residual_copy_mismatch(FJ, Fval)
    actor.ad_info[:jacobian_copy_mismatch] = mismatch
    if mismatch > RESIDUAL_COPY_TOLERANCE
        error("ActorFluxMatcher: the residual on the zero-derivative copy of the dd differs from the residual on the dd (difference $mismatch)")
    end

    # unknowns on the z_max clamp do not move
    active = [col for col in 1:n if any(!iszero, @view J[:, col])]
    actor.ad_info[:clamped_unknowns] = n - length(active)
    dz = zeros(n, N)
    if !isempty(active)
        Ja = J[:, active]
        sv = LinearAlgebra.svdvals(Ja)
        actor.ad_info[:jacobian_cond] = sv[1] / max(sv[end], floatmin())
        dz[active, :] .= -(LinearAlgebra.pinv(Ja; rtol=1E-10) * Fθ)
    end

    # leave the dd in the state that follows the last evaluation of the solver
    if length(z_last) == n
        flux_match_errors(actor, with_partials(D, z_last, dz), initial_cp1d)
    end

    return with_partials(D, z_scaled, dz)
end

"""
    settled_flux_match_errors(actor::ActorFluxMatcher, z::Vector{<:Real}, initial_cp1d; max_evaluations::Int=8, rtol::Float64=1E-10)

Flux-matching residual of the self-consistent state at the unknowns `z`.

`flux_match_errors` carries memory of previous evaluations: the total pressure seen by the transport
model includes the fast-ion pressure of the previous evaluation (fast ions are refreshed with the sources
after the profiles are updated), and a pedestal evolved inside the residual reads quantities that the
previous evaluation left in the dd. Repeating the evaluation at the same unknowns converges to the state
that is consistent with them; this function repeats it until neither the values nor the derivative parts
of the residual change.
"""
function settled_flux_match_errors(
    actor::ActorFluxMatcher,
    z::Vector{<:Real},
    initial_cp1d::IMAS.core_profiles__profiles_1d;
    max_evaluations::Int=8,
    rtol::Float64=1E-10)

    F = flux_match_errors(actor, copy(z), initial_cp1d).errors
    last_change = Inf
    evaluations = 1
    for evaluation in 2:max_evaluations
        evaluations = evaluation
        Fnew = flux_match_errors(actor, copy(z), initial_cp1d).errors
        change = maximum(abs, dual_values(Fnew) .- dual_values(F))
        scale = max(maximum(abs, dual_values(Fnew)), floatmin())
        if eltype(Fnew) <: ForwardDiff.Dual
            dF = partials_matrix(Fnew)
            change = max(change / scale, maximum(abs, dF .- partials_matrix(F)) / max(maximum(abs, dF), floatmin()))
        else
            change = change / scale
        end
        F = Fnew
        last_change = change
        if change <= rtol
            break
        end
    end
    # worst case over the calls made for this actor: a residual that does not settle has no well-defined derivative
    actor.ad_info[:settle_evaluations] = max(get(actor.ad_info, :settle_evaluations, 0.0), evaluations)
    actor.ad_info[:settle_change] = max(get(actor.ad_info, :settle_change, 0.0), last_change)
    return F
end

"""
    residual_copy_mismatch(F_copy, F)

Difference between the flux-matching residual on a copy of the dd and on the dd itself. The residual is
normalized (of order one away from a solution), so the difference is absolute below one and relative above:
at a solution the residual vanishes and is no scale to measure against.
"""
residual_copy_mismatch(F_copy::AbstractVector{<:Real}, F::AbstractVector{<:Real}) = maximum(abs, F_copy .- F) / max(maximum(abs, F), 1.0)

# Two evaluations of the residual agree to the tolerance of the iterative solves inside the transport models
# (each starts from its own caches), not to rounding: the copy is equivalent to the dd below this difference.
const RESIDUAL_COPY_TOLERANCE = 1E-6

"""
    flux_match_jacobian(actor::ActorFluxMatcher{D,P}, z_scaled::Vector{Float64}, initial_cp1d) where {D<:Real,P<:Real}

Jacobian `∂F/∂z` of the flux-matching residual `flux_match_errors` by forward-mode differentiation of
the complete residual (sources, time-derivative terms, pedestal, transport fluxes).

The residual is evaluated on a Dual-typed copy of the dd with the unknowns seeded, `N` columns per
evaluation: `N` is the number of partials of `D` when the dd is already Dual-typed (the copy then has
its input derivatives set to zero), and `par.ad_chunksize` for a Float64 dd.
Each column block is taken from a settled evaluation (see `settled_flux_match_errors`).

Returns the Jacobian and the residual values of the copy.
"""
function flux_match_jacobian(
    actor::ActorFluxMatcher{D,P},
    z_scaled::Vector{Float64},
    initial_cp1d::IMAS.core_profiles__profiles_1d;
    Fref::Union{Nothing,Vector{Float64}}=nothing,
    full_copy::Bool=false) where {D<:Real,P<:Real}

    par = actor.par
    n = length(z_scaled)
    DJ = D <: ForwardDiff.Dual ? D : IMAS.InputsDual{par.ad_chunksize > 0 ? par.ad_chunksize : 12}
    N = IMAS._npartials(DJ)

    # Copy of the dd without input derivatives. A dd with many time slices is expensive to copy, and the
    # residual only reads the current one: the copy holds the current time slice (and the whole pulse
    # schedule). `Fref`, the residual on the dd itself, is the check that this copy is equivalent; if it
    # is not, the whole dd is copied instead.
    if !full_copy
        dd_slice = try
            IMAS.get_timeslice(actor.dd, actor.dd.global_time)
        catch e
            isa(e, InterruptException) && rethrow(e)
            nothing # e.g. some time-dependent data does not cover the current time
        end
        if dd_slice === nothing
            full_copy = true
            actor.ad_info[:jacobian_full_copy] = 1.0
        else
            getfield(dd_slice, :_aux)[:fuse_actor_logging] = false
            dd_J = IMAS.retype(DJ, IMAS.value_dd(dd_slice))
        end
    end
    if full_copy
        dd_J = IMAS.retype(DJ, IMAS.value_dd(actor.dd))
    end
    overrides = Dict{Symbol,Any}(field => getproperty(par, field) for field in getfield(par, :_overwritten))
    actor_J = ActorFluxMatcher(dd_J, getfield(par, :_original), actor.act; overrides...)
    actor_J.norms = DJ.(dual_values(actor.norms))
    # the neoclassical actor keeps the equilibrium geometry of the time slice it first saw: the copy
    # must evaluate the same residual as the actor, so it gets the same geometry
    neoc = actor.actor_ct.actor_neoc
    if neoc isa ActorNeoclassical && !ismissing(neoc.equilibrium_geometry)
        actor_J.actor_ct.actor_neoc.equilibrium_geometry = retype_struct(DJ, neoc.equilibrium_geometry)
    end
    initial_cp1d_J = IMAS.retype(DJ, IMAS.value_dd(initial_cp1d))
    old_logging = actor_logging(dd_J, false)

    J = Matrix{Float64}(undef, n, n)
    FJ = Vector{Float64}(undef, n)
    for cols in Iterators.partition(1:n, N)
        seeds = zeros(n, N)
        for (slot, col) in enumerate(cols)
            seeds[col, slot] = 1.0
        end
        Fc = settled_flux_match_errors(actor_J, with_partials(DJ, z_scaled, seeds), initial_cp1d_J)
        FJ .= dual_values(Fc)
        if !full_copy && Fref !== nothing && residual_copy_mismatch(FJ, Fref) > RESIDUAL_COPY_TOLERANCE
            actor.ad_info[:jacobian_full_copy] = 1.0
            return flux_match_jacobian(actor, z_scaled, initial_cp1d; Fref, full_copy=true)
        end
        Jc = partials_matrix(Fc)
        for (slot, col) in enumerate(cols)
            J[:, col] .= @view Jc[:, slot]
        end
    end
    actor_logging(dd_J, old_logging)

    if !all(isfinite, J)
        error("ActorFluxMatcher: non-finite entries in the Jacobian of the flux-matching residual")
    end
    return J, FJ
end

"""
    flux_match_newton(actor::ActorFluxMatcher{D,P}, opt_parameters::Vector{Float64}, initial_cp1d, z_scaled_history, err_history, max_iterations::Int, xtol::Float64, prog) where {D<:Real,P<:Real}

Levenberg–Marquardt iteration on the flux-matching residual with the exact Jacobian of `flux_match_jacobian`.

Converges to a root when there is one, and otherwise to the point where the residual norm is stationary,
which makes the result reproducible to rounding also when some radius cannot be flux matched exactly.
"""
function flux_match_newton(
    actor::ActorFluxMatcher{D,P},
    opt_parameters::Vector{Float64},
    initial_cp1d::IMAS.core_profiles__profiles_1d,
    z_scaled_history::Vector,
    err_history::Vector{Vector{D}},
    max_iterations::Int,
    xtol::Float64,
    prog::Any) where {D<:Real,P<:Real}

    residual(z) = Vector{Float64}(dual_values(flux_match_errors(actor, D.(z), initial_cp1d; z_scaled_history, err_history, prog).errors))

    z = copy(opt_parameters)
    F = residual(z)
    λ = 1E-3
    for iteration in 1:max_iterations
        J, _ = flux_match_jacobian(actor, z, initial_cp1d)
        JtJ = J' * J
        g = J' * F
        scale = LinearAlgebra.Diagonal(max.(LinearAlgebra.diag(JtJ), 1E-12 * maximum(LinearAlgebra.diag(JtJ))))
        accepted = false
        dz = zero(z)
        while λ < 1E10
            dz = -((JtJ + λ * scale) \ g)
            # a trial step may land where a transport model has no solution: it is rejected like an uphill step
            Fnew = try
                residual(z .+ dz)
            catch e
                isa(e, InterruptException) && rethrow(e)
                rethrow_if_dual_type_error(D, e)
                fill(Inf, length(F))
            end
            if all(isfinite, Fnew) && norm(Fnew) < norm(F)
                z .+= dz
                F = Fnew
                λ = max(λ / 10.0, 1E-12)
                accepted = true
                break
            else
                λ *= 10.0
            end
        end
        if !accepted || norm(dz) <= xtol * (norm(z) + xtol)
            break
        end
    end
    # leave the dd at the accepted unknowns
    residual(z)
    return (zero=z,)
end

function profiles_title(cp1d, profiles_path)
    if profiles_path[1] == :electrons
        if profiles_path[2] == :temperature
            return "Electron temperature"
        else
            return "Electron density"
        end
    elseif profiles_path[1] == :rotation_frequency_tor_sonic
        return "Rotation"
    elseif profiles_path[1] == :t_i_average
        return "Ions temperature"
    elseif profiles_path[1] == :ion
        ion = cp1d.ion[profiles_path[2]]
        if profiles_path[end] == :rotation_frequency_tor
            return "$(ion.label) rotation"
        end
        return "$(ion.label) density"
    else
        error("$(profiles_path) is not a recognized core_profiles.profiles_1d path")
    end
end

function errors_by_channel(errors::Vector{T}, N_radii::Int, N_channels::Int, N_specials::Int) where {T<:Real}
    return (specials=errors[1:N_specials], radii_channels=mapslices(norm, reshape(errors[1+N_specials:end], (N_radii, N_channels)); dims=1))
end

"""
    scale_z_profiles(z_profiles)

scale z_profiles to get smaller stepping in nlsolve
"""
function scale_z_profiles(z_profiles)
    return z_profiles .* 100
end

function unscale_z_profiles(z_profiles_scaled)
    return z_profiles_scaled ./ 100
end

"""
    flux_match_errors(
        actor::ActorFluxMatcher{D,P},
        opt_parameters::Vector{<:Real},
        initial_cp1d::IMAS.core_profiles__profiles_1d;
        z_scaled_history::Vector=[],
        err_history::Vector{Vector{D}}=Vector{Vector{D}}(),
        prog::Any=nothing) where {D<:Real,P<:Real}

Update the profiles, evaluates neoclassical and turbulent fluxes, sources (ie target fluxes), and returns named tuple with (targets, fluxes, errors)

NOTE: flux matching is done in physical units
"""
function flux_match_errors(
    actor::ActorFluxMatcher{D,P},
    opt_parameters::Vector{<:Real},
    initial_cp1d::IMAS.core_profiles__profiles_1d;
    z_scaled_history::Vector=[],
    err_history::Vector{Vector{D}}=Vector{Vector{D}}(),
    prog::Any=nothing) where {D<:Real,P<:Real}

    dd = actor.dd
    par = actor.par
    cp1d = dd.core_profiles.profiles_1d[]

    if ismissing(par, :scale_turbulence_law)
        z_profiles_scaled = deepcopy(opt_parameters)
    else
        turbulence_scale = opt_parameters[1]
        z_profiles_scaled = deepcopy(opt_parameters[2:end])
    end

    # unscale z_profiles
    z_profiles = unscale_z_profiles(z_profiles_scaled)

    # restore profiles at initial conditions
    cp1d_copy_primary_quantities!(cp1d, initial_cp1d)

    # evolve pedestal
    if par.evolve_pedestal
        # modify cp1d with new z_profiles
        unpack_z_profiles(cp1d, par, z_profiles)
        # run pedestal
        actor.actor_ped.par.βn_from = :core_profiles
        finalize(step(actor.actor_ped))
    end

    # modify cp1d with new z_profiles
    unpack_z_profiles(cp1d, par, z_profiles)

    # evaluate intrinsic sources (i.e., target fluxes)
    evolve_densities = evolve_densities_dictionary(cp1d, par)
    modify_electron_density = evolve_densities[:electrons] == :quasi_neutrality
    par.evolve_plasma_sources && IMAS.intrinsic_sources!(dd; bootstrap=false, modify_electron_density, actor.act.ActorSources.fast_density_knee)
    if par.consistent_fast_pressure
        refreeze_pressures!(cp1d)
    end
    # the sources update the fast-ion densities, and with them the thermal densities that enter the radial force balance
    par.evolve_plasma_sources && rotation_from_reference!(cp1d, par)

    if par.Δt < Inf
        IMAS.time_derivative_source!(dd, initial_cp1d, par.Δt; name="∂/∂t implicit", poloidal_flow=rotation_poloidal_flow(par))
    end

    # handle fixed widths in TJLF: found at the first evaluation of this flux-matching solve, then held
    if actor.actor_ct.par.turbulence_model == :TGLF && actor.actor_ct.actor_turb.par.model == :TJLF && !par.find_widths
        input_tglfs = actor.actor_ct.actor_turb.input_tglfs
        for k in eachindex(input_tglfs)
            if isassigned(input_tglfs, k)
                input_tglfs[k].FIND_WIDTH = isempty(err_history)
            end
        end
    end

    # evaluate neoclassical + turbulent fluxes
    finalize(step(actor.actor_ct))

    # scale turbulent fluxes, if par.scale_turbulence_law is set
    if !ismissing(par, :scale_turbulence_law)
        m1d = dd.core_transport.model[:anomalous].profiles_1d[]
        for leaf in AbstractTrees.Leaves(m1d)
            if leaf.field == :flux
                getproperty(leaf.ids, leaf.field) .*= turbulence_scale
            end
        end
    end

    # get transport fluxes and sources
    fluxes = flux_match_fluxes(dd, par)
    targets = flux_match_targets(dd, par)

    cp_gridpoints = [argmin_abs(cp1d.grid.rho_tor_norm, rho_x) for rho_x in par.rho_transport]
    surface0 = cp1d.grid.surface[cp_gridpoints] ./ cp1d.grid.surface[end]

    # Evaluate the flux_matching errors
    nrho = length(par.rho_transport)
    errors = similar(fluxes)
    for (inorm, norm0) in enumerate(actor.norms)
        index = (inorm-1)*nrho+1:inorm*nrho
        if isnan(norm0)
            # this sets the norm to be the based on the average of the fluxes and targets
            # actor.norm is only used if the targets are zero
            # the norm is a fixed scaling of the residual, not a function of the inputs
            actor.norms[inorm] = norm0 = strip_partials((norm(fluxes[index] .* surface0) + norm(targets[index] .* surface0)) / 2.0)
        end
        errors[index] .= @views (targets[index] .- fluxes[index]) ./ norm0 .* surface0
    end

    # update progress meter
    if prog !== nothing
        ProgressMeter.next!(prog; showvalues=progress_ActorFluxMatcher(dd, norm(errors)))
    end

    # add error toward achieving desired scaling law value
    if !ismissing(par, :scale_turbulence_law)
        tau_th = IMAS.tau_e_thermal(dd; include_radiation=false)
        if par.scale_turbulence_law == :h98
            tauH = IMAS.tau_e_h98(dd; include_radiation=false)
        elseif par.scale_turbulence_law == :ds03
            tauH = IMAS.tau_e_ds03(dd; include_radiation=false)
        else
            error("act.ActorFluxMatcher.scale_turbulence_law=$(par.scale_turbulence_law) not recognized: valid options are :h98 or :ds03")
        end
        H_value = tau_th / tauH
        H_target = par.scale_turbulence_value
        errors = [(H_value - H_target) / H_target * nrho; errors]
    end

    # update history
    if ismissing(par, :scale_turbulence_law)
        push!(z_scaled_history, z_profiles_scaled)
    else
        push!(z_scaled_history, [turbulence_scale; z_profiles_scaled])
    end
    push!(err_history, errors)

    return (targets=targets, fluxes=fluxes, errors=errors)
end

function norm_transformation(norm_source::Vector{T}, norm_transp::Vector{T}) where {T<:Real}
    return (sum(abs.(norm_source)) .+ sum(abs.(norm_transp))) / length(norm_source) / 2.0
end

"""
    flux_match_targets(dd::IMAS.DD, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {P<:Real}

Evaluates the flux_matching targets for the :flux_match species and channels

NOTE: flux matching is done in physical units
"""
function flux_match_targets(dd::IMAS.DD{D}, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {D<:Real,P<:Real}
    cp1d = dd.core_profiles.profiles_1d[]

    total_source = resize!(dd.core_sources.source, :total; wipe=false)
    total_source1d = resize!(total_source.profiles_1d; wipe=false)
    IMAS.total_sources!(total_source1d, dd.core_sources, cp1d; time0=dd.global_time, fields=[:total_ion_power_inside, :power_inside, :particles_inside, :torque_tor_inside])
    cs_gridpoints = [argmin_abs(total_source1d.grid.rho_tor_norm, rho_x) for rho_x in par.rho_transport]

    targets = D[]

    if par.evolve_Te == :flux_match
        target = total_source1d.electrons.power_inside[cs_gridpoints] ./ total_source1d.grid.surface[cs_gridpoints]
        append!(targets, target)
    end

    if par.evolve_Ti == :flux_match
        target = total_source1d.total_ion_power_inside[cs_gridpoints] ./ total_source1d.grid.surface[cs_gridpoints]
        append!(targets, target)
    end

    if par.evolve_rotation == :flux_match
        target = total_source1d.torque_tor_inside[cs_gridpoints] ./ total_source1d.grid.surface[cs_gridpoints]
        append!(targets, target)
    end

    evolve_densities = evolve_densities_dictionary(cp1d, par)
    if !isempty(evolve_densities)
        if evolve_densities[:electrons] == :flux_match
            target = total_source1d.electrons.particles_inside[cs_gridpoints] ./ total_source1d.grid.surface[cs_gridpoints]
            append!(targets, target)
        end
        for (k, ion) in enumerate(cp1d.ion)
            if evolve_densities[Symbol(ion.label)] == :flux_match
                target = total_source1d.ion[k].particles_inside[cs_gridpoints] ./ total_source1d.grid.surface[cs_gridpoints]
                append!(targets, target)
            end
        end
    end

    return targets
end

"""
    flux_match_fluxes(dd::IMAS.DD{D}, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {D<:Real, P<:Real}

Evaluates the flux_matching fluxes for the :flux_match species and channels

NOTE: flux matching is done in physical units
"""
function flux_match_fluxes(dd::IMAS.DD{D}, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {D<:Real,P<:Real}
    cp1d = dd.core_profiles.profiles_1d[]

    total_flux = resize!(dd.core_transport.model, :combined; wipe=false)
    total_flux1d = resize!(total_flux.profiles_1d; wipe=false)
    IMAS.total_fluxes!(total_flux1d, dd.core_transport, cp1d, par.rho_transport; time0=dd.global_time)

    fluxes = D[]

    if par.evolve_Te == :flux_match
        flux = total_flux1d.electrons.energy.flux
        check_output_fluxes(flux, "electrons.energy")
        append!(fluxes, flux)
    end

    if par.evolve_Ti == :flux_match
        flux = total_flux1d.total_ion_energy.flux
        check_output_fluxes(flux, "total_ion_energy")
        append!(fluxes, flux)
    end

    if par.evolve_rotation == :flux_match
        flux = total_flux1d.momentum_tor.flux
        check_output_fluxes(flux, "momentum_tor")
        append!(fluxes, flux)
    end

    evolve_densities = evolve_densities_dictionary(cp1d, par)
    if !isempty(evolve_densities)
        if evolve_densities[:electrons] == :flux_match
            flux = total_flux1d.electrons.particles.flux
            check_output_fluxes(flux, "electrons.particles")
            append!(fluxes, flux)
        end
        for (k, ion) in enumerate(cp1d.ion)
            if evolve_densities[Symbol(ion.label)] == :flux_match
                flux = total_flux1d.ion[k].particles.flux
                check_output_fluxes(flux, "ion[$k].particles")
                append!(fluxes, flux)
            end
        end
    end

    return fluxes
end

"""
    flux_match_simple(
        actor::ActorFluxMatcher{D,P},
        opt_parameters::Vector{<:Real},
        initial_cp1d::IMAS.core_profiles__profiles_1d,
        z_scaled_history::Vector,
        err_history::Vector{Vector{D}},
        max_iterations::Int,
        ftol::Float64,
        xtol::Float64,
        prog::Any) where {D<:Real,P<:Real}

Updates zprofiles based on TGYRO simple algorithm
"""
function flux_match_simple(
    actor::ActorFluxMatcher{D,P},
    opt_parameters::Vector{<:Real},
    initial_cp1d::IMAS.core_profiles__profiles_1d,
    z_scaled_history::Vector,
    err_history::Vector{Vector{D}},
    max_iterations::Int,
    ftol::Float64,
    xtol::Float64,
    prog::Any) where {D<:Real,P<:Real}

    par = actor.par

    i = 0

    if ismissing(par, :scale_turbulence_law)
        z_init_scaled = opt_parameters
    else
        turbulence_scale = opt_parameters[1]
        @assert turbulence_scale == 1.0
        z_init_scaled = @views opt_parameters[2:end]
    end

    zprofiles_old = unscale_z_profiles(z_init_scaled)

    N_radii = length(par.rho_transport)
    N_channels = length(zprofiles_old) ÷ N_radii
    N_z = length(zprofiles_old)
    zweight = similar(zprofiles_old)

    for ch in 1:N_channels
        block = (ch-1)*N_radii+1:ch*N_radii
        channel_mean = sum(abs, @view zprofiles_old[block]) / N_radii
        floor_val = channel_mean > 0 ? channel_mean : one(eltype(zweight))
        zweight[block] .= max.(abs.(@view zprofiles_old[block]), floor_val)
    end

    # state of the solver: what a restarted run needs to follow the iterations of an uninterrupted one
    limited = isfinite(par.step_limit)
    save_state = !ismissing(par, :restart_file)
    if save_state && isfile(par.restart_file)
        state = flux_match_simple_load(par.restart_file, par, N_z)
        zweight .= state.weight
        actor.norms .= state.norms
        state.limit .= min.(state.limit, Float64(par.step_limit))
    else
        state = FluxMatchSimpleState(Float64.(dual_values(zprofiles_old)), Float64.(dual_values(zweight)), Float64[],
            fill(Float64(par.step_limit), N_z), zeros(Int, N_z), zeros(Int, N_z))
    end

    targets, fluxes, errors = flux_match_errors(actor, opt_parameters, initial_cp1d; z_scaled_history, err_history, prog)
    ferror = norm(errors)
    xerror = Inf
    step_size = par.step_size
    while (ferror > ftol) || (xerror .> xtol)
        i += 1

        # Additive step on z, weighted by the fixed per-element scale (see zweight above).
        dz = step_size * 0.1 .* zweight .* (targets .- fluxes) ./ sqrt.(1.0 .+ fluxes .^ 2 .+ targets .^ 2)
        if limited
            # no step larger than a fraction of the local gradient; the fraction is halved where the residual changes
            # sign and recovers (doubles, up to step_limit) after two iterations in a row without a sign change
            sgn = Int.(sign.(dual_values(targets .- fluxes)))
            for k in 1:N_z
                if sgn[k] * state.last_sign[k] < 0
                    state.limit[k] /= 2.0
                    state.same[k] = 0
                elseif sgn[k] != 0 && sgn[k] == state.last_sign[k]
                    state.same[k] += 1
                    if state.same[k] >= 2
                        state.limit[k] = min(2.0 * state.limit[k], Float64(par.step_limit))
                        state.same[k] = 0
                    end
                end
            end
            state.last_sign .= sgn
            for ch in 1:N_channels
                block = (ch-1)*N_radii+1:ch*N_radii
                channel_mean = sum(abs, @view zprofiles_old[block]) / N_radii
                for k in block
                    cap = state.limit[k] * max(abs(zprofiles_old[k]), 0.1 * channel_mean)
                    dz[k] = clamp(dz[k], -cap, cap)
                end
            end
        end
        zprofiles = zprofiles_old .- dz
        if save_state
            # saved before the evaluation: a run stopped inside it, or at max_iterations, continues with this step
            state.z = Float64.(dual_values(zprofiles))
            state.norms = Float64.(dual_values(actor.norms))
            flux_match_simple_save(par.restart_file, state, par)
        end
        if (i > max_iterations)
            break
        end

        if ismissing(par, :scale_turbulence_law)
            targets, fluxes, errors = flux_match_errors(actor, scale_z_profiles(zprofiles), initial_cp1d; z_scaled_history, err_history, prog)
        else
            turbulence_scale += errors[1] * step_size
            targets, fluxes, errors =
                flux_match_errors(actor, [turbulence_scale; scale_z_profiles(zprofiles)], initial_cp1d; z_scaled_history, err_history, prog)
        end
        xerror = maximum(abs.(zprofiles .- zprofiles_old)) / step_size
        ferror = norm(errors)
        zprofiles_old = zprofiles
    end

    # `z_scaled_history` already stores the full scaled vector (including the leading
    # `turbulence_scale` element when `scale_turbulence_law` is set)
    return (zero=z_scaled_history[argmin(map(norm, err_history))],)
end

"""
    FluxMatchSimpleState

State of the `:simple` flux-matching algorithm between two iterations: the normalized gradients `z` of the next evaluation,
the fixed step `weight` and flux `norms` of the run, and per radius and channel the step `limit`, the sign of the last
residual and the number of iterations in a row without a sign change (see `step_limit` and `restart_file`)
"""
mutable struct FluxMatchSimpleState
    z::Vector{Float64}
    weight::Vector{Float64}
    norms::Vector{Float64}
    limit::Vector{Float64}
    last_sign::Vector{Int}
    same::Vector{Int}
end

function flux_match_simple_save(filename::AbstractString, state::FluxMatchSimpleState, par)
    data = Dict{String,Any}(
        "rho_transport" => collect(Float64, par.rho_transport),
        "z" => state.z,
        "weight" => state.weight,
        "norms" => state.norms,
        "limit" => [isfinite(x) ? x : nothing for x in state.limit],
        "last_sign" => state.last_sign,
        "same" => state.same)
    tmp = filename * ".tmp"
    open(io -> JSON.print(io, data), tmp, "w")
    mv(tmp, filename; force=true) # a job killed while writing leaves the previous state in place
    return filename
end

function flux_match_simple_load(filename::AbstractString, par, N_z::Int)
    data = JSON.parsefile(filename)
    @assert length(data["rho_transport"]) == length(par.rho_transport) && Float64.(data["rho_transport"]) ≈ collect(Float64, par.rho_transport) "restart_file $(filename) was written for rho_transport = $(data["rho_transport"])"
    @assert length(data["z"]) == N_z "restart_file $(filename) holds $(length(data["z"])) gradients, this run evolves $(N_z)"
    limit = Float64[x === nothing ? Inf : x for x in data["limit"]]
    return FluxMatchSimpleState(Float64.(data["z"]), Float64.(data["weight"]), Float64.(data["norms"]), limit, Int.(data["last_sign"]), Int.(data["same"]))
end

function progress_ActorFluxMatcher(dd::IMAS.DD, error::Real)
    cp1d = dd.core_profiles.profiles_1d[]
    out = Tuple{String,Float64}[]
    push!(out, ("         error", IMAS.force_float64(error)))
    pfus = IMAS.fusion_power(cp1d)
    if pfus > 1E3
        push!(out, ("  Pfusion [MW]", IMAS.force_float64(pfus / 1E6)))
    end
    push!(out, ("     Ti0 [keV]", IMAS.force_float64(cp1d.t_i_average[1] / 1E3)))
    push!(out, ("     Te0 [keV]", IMAS.force_float64(cp1d.electrons.temperature[1] / 1E3)))
    push!(out, ("ne0 [10²⁰ m⁻³]", IMAS.force_float64(cp1d.electrons.density_thermal[1] / 1E20)))
    return out
end

function evolve_densities_dictionary(cp1d::IMAS.core_profiles__profiles_1d, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {P<:Real}
    if par.evolve_densities == :fixed
        return setup_density_evolution_fixed(cp1d)
    elseif par.evolve_densities == :flux_match
        return setup_density_evolution_electron_flux_match_rest_ne_scale(cp1d)
    elseif par.evolve_densities == :zeff
        return setup_density_evolution_electron_flux_match_fixed_zeff(cp1d)
    elseif par.evolve_densities == :replay
        return setup_density_evolution_replay(cp1d)
    elseif typeof(par.evolve_densities) <: AbstractDict{Symbol,Symbol}
        for (k, v) in par.evolve_densities
            @assert v in (:quasi_neutrality, :match_ne_scale, :fixed, :zeff, :flux_match, :replay) "evolve_density `:$(k) => :$(v)` is not allowed. Choose one of [:quasi_neutrality, :match_ne_scale, :fixed, :zeff, :flux_match, :replay]"
        end
        return par.evolve_densities
    else
        error(
            "act.ActorFluxMatcher.evolve_densities cannot be `$(repr(par.evolve_densities))`. Use `:fixed`, `:flux_match`, `:replay` or a dictionary specifiying [:quasi_neutrality, :match_ne_scale, :fixed, :zeff, :flux_match, :replay] for each specie"
        )
    end
end

"""
    uses_main_ion_rotation(par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {P<:Real}

Whether the main ion rotation is the rotation reference (see `rotation_reference`)
"""
function uses_main_ion_rotation(par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {P<:Real}
    return par.rotation_reference == :main_ion && par.evolve_rotation != :replay
end

"""
    rotation_profile_path(cp1d::IMAS.core_profiles__profiles_1d, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {P<:Real}

Path in `cp1d` of the rotation profile that is flux-matched or held fixed
"""
function rotation_profile_path(cp1d::IMAS.core_profiles__profiles_1d, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {P<:Real}
    if uses_main_ion_rotation(par)
        return (:ion, IMAS.main_ion_index(cp1d), :rotation_frequency_tor)
    else
        return (:rotation_frequency_tor_sonic,)
    end
end

rotation_profile(cp1d::IMAS.core_profiles__profiles_1d, path::Tuple) = getproperty(IMAS.goto(cp1d, path[1:end-1]), path[end])

set_rotation_profile!(cp1d::IMAS.core_profiles__profiles_1d, path::Tuple, value::AbstractVector) = setproperty!(IMAS.goto(cp1d, path[1:end-1]), path[end], value)

"""
    init_rotation_reference!(cp1d::IMAS.core_profiles__profiles_1d, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {P<:Real}

With `rotation_reference=:main_ion`, store the main ion rotation as data (its stored data if any and not identically zero, or else the
rotation implied by the current ExB rotation with the selected poloidal flow model) and make the ExB and other ion rotations consistent with it.
With `rotation_reference=:exb`, turn the ion rotations back into expressions of the ExB rotation.
"""
function init_rotation_reference!(cp1d::IMAS.core_profiles__profiles_1d, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {P<:Real}
    par.evolve_rotation == :replay && return cp1d
    if !uses_main_ion_rotation(par)
        # the ion rotations follow the ExB rotation (as they do after the flux matcher), so that transport
        # models using the species rotation (e.g. ActorTGLF.parallel_flow=:species) do not see stale data
        for ion in cp1d.ion
            IMAS.unfreeze!(ion, :rotation_frequency_tor)
        end
        return cp1d
    end
    main_ion = cp1d.ion[IMAS.main_ion_index(cp1d)]
    # an identically-zero stored rotation (e.g. an unmeasured main ion in an input.gacode) is treated as missing
    if !IMAS.hasdata(main_ion, :rotation_frequency_tor) || all(iszero, main_ion.rotation_frequency_tor)
        IMAS.unfreeze!(main_ion, :rotation_frequency_tor)
        main_ion.rotation_frequency_tor = IMAS.sonic2ωtor(cp1d, main_ion; par.poloidal_flow, eqt=rotation_eqt(cp1d, par))
    end
    return rotation_from_reference!(cp1d, par)
end

"""
    rotation_from_reference!(cp1d::IMAS.core_profiles__profiles_1d, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {P<:Real}

With `rotation_reference=:main_ion`, set the ExB rotation and the rotation of the other ions from the main ion rotation by radial force
balance (`IMAS.ωtor2sonic` and `IMAS.sonic2ωtor` with the selected `poloidal_flow` model). Does nothing otherwise.
"""
function rotation_from_reference!(cp1d::IMAS.core_profiles__profiles_1d, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {P<:Real}
    uses_main_ion_rotation(par) || return cp1d
    im = IMAS.main_ion_index(cp1d)
    eqt = rotation_eqt(cp1d, par)
    cp1d.rotation_frequency_tor_sonic = IMAS.ωtor2sonic(cp1d; ind=im, par.poloidal_flow, eqt)
    for (k, ion) in enumerate(cp1d.ion)
        k == im && continue
        ion.rotation_frequency_tor = IMAS.sonic2ωtor(cp1d, ion; par.poloidal_flow, eqt)
    end
    return cp1d
end

"""
    rotation_poloidal_flow(par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {P<:Real}

Poloidal flow model of the ion rotations: the selected `poloidal_flow` when the main ion rotation is the rotation reference,
`:none` otherwise (the ion rotations are then the expressions of the ExB rotation)
"""
function rotation_poloidal_flow(par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {P<:Real}
    return uses_main_ion_rotation(par) ? par.poloidal_flow : :none
end

function rotation_eqt(cp1d::IMAS.core_profiles__profiles_1d, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {P<:Real}
    par.poloidal_flow == :none && return nothing
    return IMAS.top_dd(cp1d).equilibrium.time_slice[]
end

"""
    pack_z_profiles(cp1d::IMAS.core_profiles__profiles_1d{D}, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {D<:Real, P<:Real}

Packs the z_profiles based on evolution parameters

NOTE: the order for packing and unpacking is always: [Te, Ti, Rotation, ne, nis...]
"""
function pack_z_profiles(cp1d::IMAS.core_profiles__profiles_1d{D}, par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}}) where {D<:Real,P<:Real}
    cp_gridpoints = [argmin_abs(cp1d.grid.rho_tor_norm, rho_x) for rho_x in par.rho_transport]

    z_profiles = D[]
    profiles_paths = []
    fluxes_paths = []

    if par.evolve_Te == :flux_match
        z_Te = IMAS.calc_z(cp1d.grid.rho_tor_norm, cp1d.electrons.temperature, :backward)[cp_gridpoints]
        append!(z_profiles, z_Te)
        push!(profiles_paths, (:electrons, :temperature))
        push!(fluxes_paths, (:electrons, :energy))
    end

    if par.evolve_Ti == :flux_match
        z_Ti = IMAS.calc_z(cp1d.grid.rho_tor_norm, cp1d.t_i_average, :backward)[cp_gridpoints]
        append!(z_profiles, z_Ti)
        push!(profiles_paths, (:t_i_average,))
        push!(fluxes_paths, (:total_ion_energy,))
    end

    if par.evolve_rotation == :flux_match
        rot_path = rotation_profile_path(cp1d, par)
        ω = rotation_profile(cp1d, rot_path)
        max_rho_idx = IMAS.argmin_abs(cp1d.grid.rho_tor_norm, maximum(par.rho_transport))
        rot_check = ω[1:max_rho_idx]
        if (all(x -> x >= 0, rot_check) || all(x -> x <= 0, rot_check)) && any(x -> x != 0, rot_check)
            # sign-definite, non-zero profile: evolve the inverse scale length of |ω| (ω'/ω is sign invariant) and restore the sign on unpack;
            # mixed-sign or identically zero profiles use the rotation-shear path below
            z_rot = IMAS.calc_z(cp1d.grid.rho_tor_norm, ω, :backward)[cp_gridpoints]
            append!(z_profiles, z_rot)
        else
            # Use TGYRO approach: evolve normalized rotation shear f_rot = (dω/dr) / w0_norm
            w0_norm = calculate_w0_norm(cp1d.electrons.temperature[1])

            # Calculate rotation shear dω/dr
            dw_dr = IMAS.gradient(cp1d.grid.rho_tor_norm, ω)[cp_gridpoints]

            # Convert to normalized rotation shear f_rot
            f_rot = dw_dr ./ w0_norm

            append!(z_profiles, f_rot)
        end
        push!(profiles_paths, rot_path)
        push!(fluxes_paths, (:momentum_tor,))
    end

    evolve_densities = evolve_densities_dictionary(cp1d, par)
    if !isempty(evolve_densities)
        check_evolve_densities(cp1d, evolve_densities)
        if evolve_densities[:electrons] == :flux_match
            z_ne = IMAS.calc_z(cp1d.grid.rho_tor_norm, cp1d.electrons.density_thermal, :backward)[cp_gridpoints]
            append!(z_profiles, z_ne)
            push!(profiles_paths, (:electrons, :density_thermal))
            push!(fluxes_paths, (:electrons, :particles))
        end
        for (k, ion) in enumerate(cp1d.ion)
            if evolve_densities[Symbol(ion.label)] == :flux_match
                z_ni = IMAS.calc_z(cp1d.grid.rho_tor_norm, ion.density_thermal, :backward)[cp_gridpoints]
                append!(z_profiles, z_ni)
                push!(profiles_paths, (:ion, k, :density_thermal))
                push!(fluxes_paths, [:ion, k, :particles])
            end
        end
    end

    # note: we update the local actor.par.evolve_densities
    #       to make it easier to show what's going on
    par.evolve_densities = evolve_densities

    return (z_profiles=z_profiles, profiles_paths=profiles_paths, fluxes_paths=fluxes_paths)
end

"""
    unpack_z_profiles(
        cp1d::IMAS.core_profiles__profiles_1d,
        par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}},
        z_profiles::AbstractVector{<:Real}) where {P<:Real}

Unpacks z_profiles based on evolution parameters

NOTE: The order for packing and unpacking is always: [Ti, Te, Rotation, ne, nis...]
"""
function unpack_z_profiles(
    cp1d::IMAS.core_profiles__profiles_1d,
    par::OverrideParameters{P,FUSEparameters__ActorFluxMatcher{P}},
    z_profiles::AbstractVector{<:Real}) where {P<:Real}

    cp_gridpoints = [argmin_abs(cp1d.grid.rho_tor_norm, rho_x) for rho_x in par.rho_transport]
    cp_rho_transport = cp1d.grid.rho_tor_norm[cp_gridpoints]

    N = length(par.rho_transport)

    # Build spatially varying z_max profile and apply clamping
    # Avoid allocations by clamping directly with modulo indexing
    if par.z_max isa Real
        # Uniform limit - simple scalar clamping
        z_max_val = par.z_max
        @inbounds for i in eachindex(z_profiles)
            z_profiles[i] = clamp(z_profiles[i], -z_max_val, z_max_val)
        end
    elseif par.z_max isa NamedTuple
        # Spatially varying limit - compute slope once outside loop
        core_limit = par.z_max.core
        edge_limit = par.z_max.edge
        rho_trans = par.z_max.rho_transition
        slope = (edge_limit - core_limit) / (1.0 - rho_trans)

        # Clamp each z_profile element using spatially varying limit
        @inbounds for i in eachindex(z_profiles)
            rho_idx = mod1(i, N)  # Map to radial position
            rho = cp_rho_transport[rho_idx]

            # Compute z_max for this radial location
            z_max_val = if rho <= rho_trans
                core_limit
            else
                core_limit + slope * (rho - rho_trans)
            end

            # Apply clamping in-place
            z_profiles[i] = clamp(z_profiles[i], -z_max_val, z_max_val)
        end
    else
        # Default fallback
        z_max_val = 100.0
        @inbounds for i in eachindex(z_profiles)
            z_profiles[i] = clamp(z_profiles[i], -z_max_val, z_max_val)
        end
    end

    counter = 0

    evolve_densities = evolve_densities_dictionary(cp1d, par)
    if any(evolve_densities[Symbol(ion.label)] == :zeff for ion in cp1d.ion)
        old_zeff = cp1d.zeff
    end

    if par.evolve_Te == :flux_match
        cp1d.electrons.temperature = IMAS.profile_from_z_transport(cp1d.electrons.temperature, cp1d.grid.rho_tor_norm, cp_rho_transport, z_profiles[counter+1:counter+N])
        counter += N
    end

    if par.evolve_Ti == :flux_match
        Ti_new = IMAS.profile_from_z_transport(cp1d.t_i_average, cp1d.grid.rho_tor_norm, cp_rho_transport, z_profiles[counter+1:counter+N])
        counter += N
        for ion in cp1d.ion
            ion.temperature = Ti_new
        end
    end

    if par.evolve_rotation == :flux_match
        rot_path = rotation_profile_path(cp1d, par)
        ω = rotation_profile(cp1d, rot_path)
        max_rho_idx = IMAS.argmin_abs(cp1d.grid.rho_tor_norm, maximum(par.rho_transport))
        rot_check = ω[1:max_rho_idx]
        if (all(x -> x >= 0, rot_check) || all(x -> x <= 0, rot_check)) && any(x -> x != 0, rot_check)
            # sign-definite, non-zero profile: evolve the inverse scale length of |ω| (ω'/ω is sign invariant) and restore the sign on unpack;
            # mixed-sign or identically zero profiles use the rotation-shear path below
            # the 1 rad/s offset guards log(0) when the edge rotation is exactly zero and is removed again so that it does not accumulate across iterations
            rot_sign = all(x -> x <= 0, rot_check) ? -1.0 : 1.0
            ω_new = rot_sign .* (IMAS.profile_from_z_transport(rot_sign .* ω .+ 1, cp1d.grid.rho_tor_norm, cp_rho_transport, z_profiles[counter+1:counter+N]) .- 1)
        else
            # Use TGYRO approach: convert normalized rotation shear back to rotation frequency
            w0_norm = calculate_w0_norm(cp1d.electrons.temperature[1])

            # Get normalized rotation shear f_rot from z_profiles
            f_rot_evolved = z_profiles[counter+1:counter+N]

            # Convert to rotation shear: dω/dr = f_rot * w0_norm
            dw_dr_evolved = f_rot_evolved .* w0_norm

            # Use the new profile_from_rotation_shear_transport function
            ω_new = IMAS.profile_from_rotation_shear_transport(ω, cp1d.grid.rho_tor_norm, cp_rho_transport, dw_dr_evolved)
        end
        set_rotation_profile!(cp1d, rot_path, ω_new)
        counter += N
    end

    if !isempty(evolve_densities)
        if evolve_densities[:electrons] == :flux_match
            z_ne = z_profiles[counter+1:counter+N]
            cp1d.electrons.density_thermal = IMAS.profile_from_z_transport(cp1d.electrons.density_thermal, cp1d.grid.rho_tor_norm, cp_rho_transport, z_ne)
            IMAS.unfreeze!(cp1d.electrons, :density)
            counter += N
        else
            z_ne = IMAS.calc_z(cp1d.grid.rho_tor_norm, cp1d.electrons.density_thermal, :backward)[cp_gridpoints]
        end
        for ion in cp1d.ion
            if evolve_densities[Symbol(ion.label)] == :zeff
                IMAS.scale_ion_densities_to_target_zeff!(cp1d, old_zeff)
                break
            elseif evolve_densities[Symbol(ion.label)] == :flux_match
                ion.density_thermal = IMAS.profile_from_z_transport(ion.density_thermal, cp1d.grid.rho_tor_norm, cp_rho_transport, z_profiles[counter+1:counter+N])
                IMAS.unfreeze!(ion, :density)
                counter += N
            elseif evolve_densities[Symbol(ion.label)] == :match_ne_scale
                ion.density_thermal = IMAS.profile_from_z_transport(ion.density_thermal, cp1d.grid.rho_tor_norm, cp_rho_transport, z_ne)
                IMAS.unfreeze!(ion, :density)
            end
        end
    end

    # Ensure quasi neutrality if densities are evolved
    # NOTE: check_evolve_densities() takes care of doing proper error handling for user inputs
    for (species, evolve) in evolve_densities
        if evolve == :quasi_neutrality
            IMAS.enforce_quasi_neutrality!(cp1d, species)
            break
        end
    end

    # re-freeze pressures expressions
    refreeze_pressures!(cp1d)

    # ExB rotation and other ion rotations from the main ion rotation by radial force balance
    rotation_from_reference!(cp1d, par)

    return cp1d
end

function refreeze_pressures!(cp1d::IMAS.core_profiles__profiles_1d)
    zero_value = zero(cp1d.grid.rho_tor_norm)
    IMAS.refreeze!(cp1d.electrons, :pressure_thermal, zero_value)
    IMAS.refreeze!(cp1d.electrons, :pressure, zero_value)
    for ion in cp1d.ion
        IMAS.refreeze!(ion, :pressure_thermal, zero_value)
        IMAS.refreeze!(ion, :pressure, zero_value)
    end
    for field in [:pressure_ion_total, :pressure_thermal, :pressure]
        IMAS.refreeze!(cp1d, field, zero_value)
    end
    return cp1d
end

"""
    check_evolve_densities(cp1d::IMAS.core_profiles__profiles_1d, evolve_densities::Dict)

Checks if the evolve_densities dictionary makes sense and return sensible errors if this is not the case
"""
function check_evolve_densities(cp1d::IMAS.core_profiles__profiles_1d, evolve_densities::AbstractDict)
    dd_species =
        Symbol[specie.name for specie in IMAS.species(cp1d; only_electrons_ions=:all, only_thermal_fast=:all, return_zero_densities=true)]

    # If fast species appeared in cp1d after evolve_densities was built (e.g. added by a beam/RF actor),
    # auto-register them as :fixed rather than crashing. Log an info so the user is aware.
    for specie in dd_species
        if !haskey(evolve_densities, specie)
            specie_str = string(specie)
            thermal_specie = Symbol(replace(specie_str, "_fast" => ""))
            if endswith(specie_str, "_fast") && haskey(evolve_densities, thermal_specie)
                @info "Fast species $specie found in dd but not in evolve_densities dict — defaulting to :fixed" maxlog = 1
                evolve_densities[specie] = :fixed
            end
        end
    end

    # Check there are no stale species in evolve_densities that no longer exist in dd
    @assert sort!([specie for (specie, evolve) in evolve_densities]) == sort!(dd_species) "Mismatch: dd species $(sort!(dd_species)) VS evolve_densities species : $(sort!(collect(keys(evolve_densities))))"

    # Check that either all species are fixed, or there is 1 quasi_neutrality specie when evolving densities
    if any(evolve == :zeff for (specie, evolve) in evolve_densities if specie != :electrons)
        # :zeff rescales the thermal ion densities and leaves every fast species as it is: a fast species
        # (fast electrons, or one registered as :fixed above) does not have to be :zeff
        thermal_ions = Symbol[specie.name for specie in IMAS.species(cp1d; only_electrons_ions=:ions, only_thermal_fast=:thermal, return_zero_densities=true)]
        txt = "When flux_matching densities, either none or all thermal ion species must be :zeff (fast species can be :zeff or :fixed)"
        @assert all(evolve_densities[specie] == :zeff for specie in thermal_ions) txt
        @assert all(evolve in (:zeff, :fixed) for (specie, evolve) in evolve_densities if specie != :electrons && specie ∉ thermal_ions) txt
    elseif all(evolve in (:fixed, :replay) for (specie, evolve) in evolve_densities if evolve != :quasi_neutrality)
        txt = "When using fixed/replay densities, no more than one species can be set to :quasi_neutrality"
        @assert length([specie for (specie, evolve) in evolve_densities if evolve == :quasi_neutrality]) <= 1 txt
    elseif any(evolve == :flux_match for (specie, evolve) in evolve_densities)
        txt = "When flux_matching densities, one an only one species must be set to :quasi_neutrality"
        @assert length([specie for (specie, evolve) in evolve_densities if evolve == :quasi_neutrality]) == 1 txt
    else
        error("Invalid evolve_densities = $(evolve_densities)")
    end
end

"""
    evolve_densities_dict_creation(flux_match_species::Vector, fixed_species::Vector, match_ne_scale_species::Vector, replay_species::Vector; quasi_neutrality_specie::Union{Symbol,Bool}=false)

Create the density_evolution dict based on input vectors: flux_match_species, fixed_species, match_ne_scale_species, replay_species, quasi_neutrality_specie
"""
function evolve_densities_dict_creation(
    flux_match_species::Vector;
    fixed_species::Vector{Symbol}=Symbol[],
    match_ne_scale_species::Vector{Symbol}=Symbol[],
    replay_species::Vector{Symbol}=Symbol[],
    quasi_neutrality_specie::Union{Symbol,Bool}=false)

    parse_list = vcat(
        [[sym, :flux_match] for sym in flux_match_species],
        [[sym, :match_ne_scale] for sym in match_ne_scale_species],
        [[sym, :fixed] for sym in fixed_species],
        [[sym, :replay] for sym in replay_species]
    )
    if typeof(quasi_neutrality_specie) <: Symbol
        parse_list = vcat(parse_list, [[quasi_neutrality_specie, :quasi_neutrality]])
    end

    return Dict(sym => evolve for (sym, evolve) in parse_list)
end


"""
    setup_density_evolution_electron_flux_match_rest_ne_scale(cp1d::IMAS.core_profiles__profiles_1d)

Sets up the evolve_density dict to evolve only ne and keep the rest matching the ne_scale lengths
"""
function setup_density_evolution_electron_flux_match_rest_ne_scale(cp1d::IMAS.core_profiles__profiles_1d)
    dd_thermal = Symbol[specie.name for specie in IMAS.species(cp1d; only_electrons_ions=:ions, only_thermal_fast=:thermal, return_zero_densities=true)]
    dd_fast = Symbol[specie.name for specie in IMAS.species(cp1d; only_electrons_ions=:all, only_thermal_fast=:fast, return_zero_densities=true)]
    quasi_neutrality_specie = :D
    if :DT ∈ dd_thermal
        quasi_neutrality_specie = :DT
    end

    return evolve_densities_dict_creation([:electrons]; fixed_species=dd_fast, match_ne_scale_species=dd_thermal, quasi_neutrality_specie)
end

"""
    setup_density_evolution_electron_flux_match_impurities_fixed(cp1d::IMAS.core_profiles__profiles_1d)

Sets up the evolve_density dict to evolve only ne, quasi_neutrality on main ion (:D or :DT) and fix the rest
"""
function setup_density_evolution_electron_flux_match_impurities_fixed(cp1d::IMAS.core_profiles__profiles_1d)
    dd_thermal = Symbol[specie.name for specie in IMAS.species(cp1d; only_electrons_ions=:ions, only_thermal_fast=:thermal, return_zero_densities=true)]
    dd_fast = Symbol[specie.name for specie in IMAS.species(cp1d; only_electrons_ions=:all, only_thermal_fast=:fast, return_zero_densities=true)]
    if :DT ∈ dd_thermal
        quasi_neutrality_specie = :DT
    else
        quasi_neutrality_specie = :D
    end
    return evolve_densities_dict_creation([:electrons]; fixed_species=[dd_thermal..., dd_fast...], quasi_neutrality_specie)
end

"""
    setup_density_evolution_fixed(cp1d::IMAS.core_profiles__profiles_1d)

Sets up the evolve_density dict to keep all species fixed
"""
function setup_density_evolution_fixed(cp1d::IMAS.core_profiles__profiles_1d)
    all_species = [specie.name for specie in IMAS.species(cp1d; return_zero_densities=true)]
    return evolve_densities_dict_creation(Symbol[]; fixed_species=all_species, quasi_neutrality_specie=false)
end

"""
    setup_density_evolution_electron_flux_match_fixed_zeff(cp1d::IMAS.core_profiles__profiles_1d)

Sets up the evolve_density dict to evolve only ne, and scale ion species in such a way to keep Zeff fixed
"""
function setup_density_evolution_electron_flux_match_fixed_zeff(cp1d::IMAS.core_profiles__profiles_1d)
    evolve_density = Dict{Symbol,Symbol}()
    evolve_density[:electrons] = :flux_match
    for ion_name in IMAS.species(cp1d; only_electrons_ions=:ions, return_zero_densities=true)
        evolve_density[ion_name.name] = :zeff
    end
    return evolve_density
end

"""
    setup_density_evolution_replay(cp1d::IMAS.core_profiles__profiles_1d)

Sets up the evolve_density dict to replay all species from replay_dd
"""
function setup_density_evolution_replay(cp1d::IMAS.core_profiles__profiles_1d)
    all_species = [specie.name for specie in IMAS.species(cp1d; return_zero_densities=true)]
    return evolve_densities_dict_creation(Symbol[]; replay_species=all_species, quasi_neutrality_specie=false)
end

"""
    check_output_fluxes(output::Vector{<:Real}, what::String)

Checks if there are any NaNs in the output
"""
function check_output_fluxes(output::Vector{<:Real}, what::String)
    @assert !any(isnan, output) "The transport flux is NaN check your transport model fluxes in dd.core_transport ($(what)): $(output)"
end

function cp1d_copy_primary_quantities(cp1d::IMAS.core_profiles__profiles_1d{T}) where {T<:Real}
    to_cp1d = IMAS.core_profiles__profiles_1d{T}()
    to_cp1d.grid.rho_tor_norm = deepcopy(cp1d.grid.rho_tor_norm)
    to_cp1d.electrons.density_thermal = deepcopy(cp1d.electrons.density_thermal)
    to_cp1d.electrons.temperature = deepcopy(cp1d.electrons.temperature)
    if !ismissing(cp1d.electrons, :density_fast)
        to_cp1d.electrons.density_fast = deepcopy(cp1d.electrons.density_fast)
    end
    IMAS.unfreeze!(to_cp1d.electrons, :density)
    resize!(to_cp1d.ion, length(cp1d.ion))
    for (initial_ion, ion) in zip(to_cp1d.ion, cp1d.ion)
        initial_ion.element = ion.element
        initial_ion.density_thermal = deepcopy(ion.density_thermal)
        if !ismissing(ion, :density_fast)
            initial_ion.density_fast = deepcopy(ion.density_fast)
        end
        IMAS.unfreeze!(initial_ion, :density)
        initial_ion.temperature = deepcopy(ion.temperature)
        if IMAS.hasdata(ion, :rotation_frequency_tor)
            initial_ion.rotation_frequency_tor = deepcopy(ion.rotation_frequency_tor)
        end
    end
    to_cp1d.rotation_frequency_tor_sonic = deepcopy(cp1d.rotation_frequency_tor_sonic)
    return to_cp1d
end

function cp1d_copy_primary_quantities!(to_cp1d::T, cp1d::T) where {T<:IMAS.core_profiles__profiles_1d{<:Real}}
    @assert length(to_cp1d.ion) == length(cp1d.ion)
    to_cp1d.grid.rho_tor_norm .= cp1d.grid.rho_tor_norm
    to_cp1d.electrons.density_thermal = copy(cp1d.electrons.density_thermal) # Must be copied in case density_thermal is function
    to_cp1d.electrons.temperature .= cp1d.electrons.temperature
    if !ismissing(cp1d.electrons, :density_fast)
        to_cp1d.electrons.density_fast .= cp1d.electrons.density_fast
    end
    IMAS.unfreeze!(to_cp1d.electrons, :density)
    for (initial_ion, ion) in zip(to_cp1d.ion, cp1d.ion)
        initial_ion.density_thermal = copy(ion.density_thermal) # Must be copied in case density_thermal is function
        initial_ion.temperature .= ion.temperature
        if !ismissing(ion, :density_fast)
            initial_ion.density_fast .= ion.density_fast
        end
        IMAS.unfreeze!(initial_ion, :density)
        if IMAS.hasdata(ion, :rotation_frequency_tor)
            initial_ion.rotation_frequency_tor = copy(ion.rotation_frequency_tor)
        end
    end
    to_cp1d.rotation_frequency_tor_sonic .= cp1d.rotation_frequency_tor_sonic
    return to_cp1d
end

"""
    calculate_w0_norm(cp1d::IMAS.core_profiles__profiles_1d)

Calculate TGYRO normalization frequency w0_norm = cs/R₀ where:

    cs = sound speed at axis = √(kB*Te(0)/md)
"""
function calculate_w0_norm(Te_axis)
    cs_axis = sqrt(IMAS.mks.k_B * Te_axis / IMAS.mks.m_d)  # sound speed at axis
    R0 = 1.0 # 1 [m]
    return cs_axis / R0
end

"""
    _step(replay_actor::ActorReplay, actor::ActorFluxMatcher, replay_dd::IMAS.DD)

Replay profiles from replay_dd to current dd for channels set to :replay
"""
function _step(replay_actor::ActorReplay, actor::ActorFluxMatcher, replay_dd::IMAS.DD)
    dd = actor.dd
    par = actor.par

    time0 = dd.global_time
    cp1d = dd.core_profiles.profiles_1d[time0]
    replay_cp1d = replay_dd.core_profiles.profiles_1d[time0]
    rho = cp1d.grid.rho_tor_norm

    # Get the transport grid boundary for blending
    rho_nml = par.rho_transport[end]
    rho_ped = par.rho_transport[end]

    # Replay electron temperature if set to :replay
    if par.evolve_Te == :replay
        cp1d.electrons.temperature = IMAS.blend_core_edge(replay_cp1d.electrons.temperature, cp1d.electrons.temperature, rho, rho_nml, rho_ped)
    end

    # Replay ion temperature if set to :replay
    if par.evolve_Ti == :replay
        Ti_replay = IMAS.blend_core_edge(replay_cp1d.t_i_average, cp1d.t_i_average, rho, rho_nml, rho_ped)
        for ion in cp1d.ion
            ion.temperature = Ti_replay
        end
    end

    # Replay rotation if set to :replay
    # Core from replay, edge from simulation (pedestal model)
    # NOTE: We must also copy ion.rotation_frequency_tor, not just sonic rotation,
    # because ion rotation is the measured quantity. If we only copy sonic rotation,
    # ion rotation gets recomputed via expression using simulated pressure gradients.
    if par.evolve_rotation == :replay
        i_nml = IMAS.argmin_abs(rho, rho_nml)

        # Sonic rotation: core from replay, edge from simulation, shift to match
        ω_core = deepcopy(replay_cp1d.rotation_frequency_tor_sonic)
        ω_edge = IMAS.freeze!(cp1d, :rotation_frequency_tor_sonic)
        ω_core[i_nml+1:end] = ω_edge[i_nml+1:end]
        ω_core[1:i_nml] = ω_core[1:i_nml] .- ω_core[i_nml] .+ ω_edge[i_nml]
        cp1d.rotation_frequency_tor_sonic = ω_core

        # Ion rotation: same blending (core from replay, edge from simulation)
        for (ion, replay_ion) in zip(cp1d.ion, replay_cp1d.ion)
            if IMAS.hasdata(replay_ion, :rotation_frequency_tor)
                ω_ion_core = deepcopy(replay_ion.rotation_frequency_tor)
                ω_ion_edge = IMAS.freeze!(ion, :rotation_frequency_tor)
                ω_ion_core[i_nml+1:end] = ω_ion_edge[i_nml+1:end]
                ω_ion_core[1:i_nml] = ω_ion_core[1:i_nml] .- ω_ion_core[i_nml] .+ ω_ion_edge[i_nml]
                ion.rotation_frequency_tor = ω_ion_core
            end
        end
    end

    # Handle density replays
    evolve_densities = evolve_densities_dictionary(cp1d, par)
    if !isempty(evolve_densities)
        # Replay electron density if set to :replay
        if evolve_densities[:electrons] == :replay
            cp1d.electrons.density_thermal = IMAS.blend_core_edge(replay_cp1d.electrons.density_thermal, cp1d.electrons.density_thermal, rho, rho_nml, rho_ped; method=:scale)
            IMAS.unfreeze!(cp1d.electrons, :density)
        end

        # Replay ion densities if set to :replay
        for (ion, replay_ion) in zip(cp1d.ion, replay_cp1d.ion)
            ion_symbol = Symbol(ion.label)
            if haskey(evolve_densities, ion_symbol) && evolve_densities[ion_symbol] == :replay
                if !ismissing(ion, :density)
                    ion.density = IMAS.blend_core_edge(replay_ion.density, ion.density, rho, rho_nml, rho_ped; method=:scale)
                    IMAS.unfreeze!(ion, :density_thermal)
                end
            end
        end

        # Ensure quasi neutrality if needed
        for (species, evolve) in evolve_densities
            if evolve == :quasi_neutrality
                IMAS.enforce_quasi_neutrality!(cp1d, species)
                break
            end
        end
    end

    return replay_actor
end

#= ========================================= =#
#  Forward AD Jacobian for flux matching      #
#= ========================================= =#

"""
    copy_ids_data!(dst::IMAS.IDS{T}, src::IMAS.IDS) where {T<:Real}

Recursively copy all filled data from `src` IDS to `dst` IDS, promoting Real values to type `T`.
Sub-IDSs are recursed into; IDSvectors are resized and elements copied; arrays and scalars are promoted.
Uses `setfield!` directly to avoid `setproperty!` coordinate-ordering requirements.
"""
function copy_ids_data!(dst::IMAS.IDS{T}, src::IMAS.IDS) where {T<:Real}
    S = eltype(src)
    filled_src = getfield(src, :_filled)
    filled_dst = getfield(dst, :_filled)
    for field in fieldnames(typeof(filled_src))
        getfield(filled_src, field) || continue
        val = getfield(src, field)
        if val isa IMAS.IDS
            copy_ids_data!(getfield(dst, field), val)
            setfield!(filled_dst, field, true)
        elseif val isa IMAS.IDSvector
            dst_vec = getfield(dst, field)
            resize!(dst_vec, length(val))
            for (d, s) in zip(dst_vec, val)
                copy_ids_data!(d, s)
            end
            setfield!(filled_dst, field, true)
        elseif val isa AbstractMatrix{<:AbstractFloat}
            ft = fieldtype(typeof(dst), field)
            promoted = T.(val)
            setfield!(dst, field, typeof(promoted) <: ft ? promoted : deepcopy(val))
            setfield!(filled_dst, field, true)
        elseif val isa AbstractVector{<:AbstractFloat}
            ft = fieldtype(typeof(dst), field)
            promoted = T.(val)
            setfield!(dst, field, typeof(promoted) <: ft ? promoted : deepcopy(val))
            setfield!(filled_dst, field, true)
        elseif val isa AbstractFloat
            ft = fieldtype(typeof(dst), field)
            setfield!(dst, field, T <: ft ? T(val) : val)
            setfield!(filled_dst, field, true)
        else
            # Non-numeric or integer types (String, Symbol, Int, Bool, Vector{Int}, etc.)
            setfield!(dst, field, deepcopy(val))
            setfield!(filled_dst, field, true)
        end
    end
end

"""
    prepare_dd_for_ad(dd_float::IMAS.DD{D}, initial_cp1d::IMAS.core_profiles__profiles_1d, ::Type{T}) where {D<:Real, T<:Real}

Create a lightweight `dd{T}` populated with only the data needed for flux matching:
- `equilibrium.time_slice[1]` — full geometry (promoted to T with zero partials)
- `core_profiles.profiles_1d[1]` — restored from `initial_cp1d` (promoted to T)
- `core_sources` — the sources at the current time (promoted to T); the intrinsic ones are recomputed by the pipeline
- `core_transport` — left empty (filled by the pipeline)

This avoids copying the entire dd while providing all data needed by
`intrinsic_sources!`, `InputTGLF`, `flux_gacode_to_imas`, `total_fluxes!`, and `total_sources!`.
"""
function prepare_dd_for_ad(dd_float::IMAS.DD{D}, initial_cp1d::IMAS.core_profiles__profiles_1d, ::Type{T}) where {D<:Real,T<:Real}
    dd_ad = IMAS.dd{T}()
    dd_ad.global_time = dd_float.global_time

    # Set parent-level time arrays (needed by @ddtime, time_slice[time0] lookups, total_sources!, etc.)
    dd_ad.equilibrium.time = [dd_float.global_time]
    dd_ad.core_profiles.time = [dd_float.global_time]

    # Copy equilibrium time_slice (frozen geometry, promoted to T)
    eqt_float = dd_float.equilibrium.time_slice[]
    resize!(dd_ad.equilibrium.time_slice, 1)
    eqt_ad = dd_ad.equilibrium.time_slice[1]
    copy_ids_data!(eqt_ad, eqt_float)
    # Ensure time_slice.time matches equilibrium.time for expression lookups (e.g. vacuum_toroidal_field.b0)
    eqt_ad.time = dd_float.global_time

    # Copy equilibrium.vacuum_toroidal_field (needed by InputTGLF etc.)
    copy_ids_data!(dd_ad.equilibrium.vacuum_toroidal_field, dd_float.equilibrium.vacuum_toroidal_field)

    # Copy core_profiles from initial_cp1d (promoted to T)
    cp1d_float = dd_float.core_profiles.profiles_1d[]
    resize!(dd_ad.core_profiles.profiles_1d, 1)
    cp1d_ad = dd_ad.core_profiles.profiles_1d[1]
    copy_ids_data!(cp1d_ad, cp1d_float)
    # Ensure profiles_1d.time matches core_profiles.time
    cp1d_ad.time = dd_float.global_time

    # Copy the sources at the current time (promoted to T): the external sources are part of the
    # flux-matching targets and of the fast-ion densities, the intrinsic ones are recomputed by the pipeline
    dd_ad.core_sources.time = [dd_float.global_time]
    resize!(dd_ad.core_sources.source, length(dd_float.core_sources.source))
    for (source_ad, source) in zip(dd_ad.core_sources.source, dd_float.core_sources.source)
        copy_ids_data!(source_ad.identifier, source.identifier)
        isempty(source.profiles_1d) && continue
        resize!(source_ad.profiles_1d, 1)
        copy_ids_data!(source_ad.profiles_1d[1], source.profiles_1d[])
        source_ad.profiles_1d[1].time = dd_float.global_time
    end

    return dd_ad
end

"""
    ad_flux_match_errors!(
        F::AbstractVector,
        opt_parameters::AbstractVector,
        actor::ActorFluxMatcher,
        initial_cp1d::IMAS.core_profiles__profiles_1d)

AD-compatible flux matching residual evaluation using the full pipeline through `dd{Dual}`.

Creates a lightweight `dd{Dual}` with only the data needed for flux matching,
then runs the same pipeline as `flux_match_errors`: profile reconstruction,
intrinsic sources, turbulent transport (TJLF), neoclassical transport (Hirshman-Sigmar),
flux aggregation, and error computation — all with ForwardDiff.Dual types.

This captures derivatives through: profile gradients (RLTS/RLNS), gyrobohm normalization
factors (ne, Te), intrinsic sources (radiation, collisional exchange, fusion, ohmic),
neoclassical transport (thermodynamic driving forces), and secondary TJLF inputs
(BETAE, XNUE, TAUS, AS).

Frozen at primal: equilibrium geometry, pedestal evolution.

The external sources and the `∂/∂t` source of the changes made outside of the flux matcher are copied from
the primal dd: they do not depend on the unknowns, but they are part of the targets and the fast-ion
densities rebuilt from them enter the transport model. When the pedestal is not evolved, the value and the
Jacobian of this residual are those of `flux_match_errors`.
"""
function ad_flux_match_errors!(
    F::AbstractVector,
    opt_parameters::AbstractVector,
    actor::ActorFluxMatcher{D,P},
    initial_cp1d::IMAS.core_profiles__profiles_1d;
    z_scaled_history=nothing,
    err_history=nothing,
    prog=nothing) where {D<:Real,P<:Real}

    T = eltype(opt_parameters)
    dd_float = actor.dd
    par = actor.par

    # Create dd{Dual} with equilibrium + core_profiles from last primal state
    dd_ad = prepare_dd_for_ad(dd_float, initial_cp1d, T)
    cp1d_ad = dd_ad.core_profiles.profiles_1d[]

    # Restore initial profiles (promoted to Dual)
    # NOTE: prepare_dd_for_ad already copied from dd_float.core_profiles;
    # now restore primary quantities from initial_cp1d to match flux_match_errors behavior
    cp1d_copy_primary_quantities_promote!(cp1d_ad, initial_cp1d, T)

    # Unscale z-profiles
    z_profiles = unscale_z_profiles(opt_parameters)

    # Unpack z-profiles into cp1d (writes Dual profiles)
    unpack_z_profiles(cp1d_ad, par, z_profiles)

    # Evaluate intrinsic sources (reads Dual cp1d + equilibrium, writes to dd_ad.core_sources)
    # match the primal flux_match_errors source treatment so the AD Jacobian stays consistent
    if par.evolve_plasma_sources
        evolve_densities = evolve_densities_dictionary(cp1d_ad, par)
        modify_electron_density = evolve_densities[:electrons] == :quasi_neutrality
        IMAS.intrinsic_sources!(dd_ad; bootstrap=false, modify_electron_density, actor.act.ActorSources.fast_density_knee)
        # the sources update the fast-ion densities, and with them the thermal densities that enter the radial force balance
        rotation_from_reference!(cp1d_ad, par)
    end

    # Source from the change the flux matcher makes to the profiles over Δt, as in flux_match_errors:
    # its derivative grows as 1/Δt and dominates the Jacobian for short time steps
    if par.Δt < Inf
        IMAS.time_derivative_source!(dd_ad, initial_cp1d, par.Δt; name="∂/∂t implicit", poloidal_flow=rotation_poloidal_flow(par))
    end

    # Build InputTGLF from dd_ad (Dual-typed)
    eqt_ad = dd_ad.equilibrium.time_slice[]
    turb_par = actor.actor_ct.actor_turb.par
    cp_gridpoints = [argmin_abs(cp1d_ad.grid.rho_tor_norm, rho_x) for rho_x in par.rho_transport]
    # the inputs ActorTGLF builds in the primal residual (tglf_actor.jl), with the wall of the simulation (MXH_modes > 1)
    input_tglfs_dual = TurbulentTransport.InputTGLF(eqt_ad, cp1d_ad, cp_gridpoints, turb_par.sat_rule, turb_par.electromagnetic, turb_par.lump_ions;
        MXH_modes=turb_par.MXH_modes, wall=actor.dd.wall, turb_par.parallel_flow)

    if turb_par.model === :TJLF
        # Convert to InputTJLF and run TJLF
        input_tjlfs_ad = Vector{InputTJLF{T}}(undef, length(par.rho_transport))
        for k in eachindex(par.rho_transport)
            input_tjlfs_ad[k] = InputTJLF{T}(input_tglfs_dual[k])
            # Always copy widths from primal evaluation in the AD path.
            # Width-finding (tjlf_max.jl) is a nonlinear scan that is not AD-compatible,
            # so we must use the already-found per-ky WIDTH_SPECTRUM regardless of find_widths.
            if isassigned(actor.actor_ct.actor_turb.input_tglfs, k)
                existing = actor.actor_ct.actor_turb.input_tglfs[k]
                input_tjlfs_ad[k].FIND_WIDTH = false
                input_tjlfs_ad[k].WIDTH = T.(existing.WIDTH)
                input_tjlfs_ad[k].WIDTH_SPECTRUM .= T.(existing.WIDTH_SPECTRUM)
            end
        end
        QL_fluxes_out = TJLF.run_tjlf(input_tjlfs_ad)
        flux_solutions = [GACODE.FluxSolution{T}(TJLF.Qe(ql), TJLF.Qi(ql), TJLF.Γe(ql), TJLF.Γi(ql), TJLF.Πi(ql)) for ql in QL_fluxes_out]

    elseif turb_par.model in (:TGLFNN, :GKNN)
        # Run TGLFNN/GKNN neural network directly (Dual-compatible via AdaptiveArrayPools)
        # Unwrap InputTGLFs wrapper to Vector{InputTGLF{T}} expected by run_tglfnn
        flux_solutions = TurbulentTransport.run_tglfnn(input_tglfs_dual.tglfs; warn_nn_train_bounds=turb_par.warn_nn_train_bounds, model_filename=model_filename(turb_par), fidelity=turb_par.model)

    elseif turb_par.model === :QLNN
        # QLNN: NN regressors + TJLF saturation rule. Both halves preserve the
        # `Dual` eltype (the regressors are plain Flux.Chains; TJLF.sum_ky_spectrum
        # is parameterized on T<:Real), so we can route Dual-typed InputTJLFs
        # straight through `run_qlnn` to get a Dual-typed FluxSolution.
        # No FIND_WIDTH / WIDTH_SPECTRUM transfer is needed because QLNN never
        # iterates the spectral width — it consumes the NN-predicted γ directly.
        input_tjlfs_ad = Vector{InputTJLF{T}}(undef, length(par.rho_transport))
        for k in eachindex(par.rho_transport)
            input_tjlfs_ad[k] = InputTJLF{T}(input_tglfs_dual[k])
        end
        flux_solutions = TurbulentTransport.run_qlnn(input_tjlfs_ad;
            bundle_name=model_filename(turb_par),
            warn_nn_train_bounds=turb_par.warn_nn_train_bounds)

    else
        error("jacobian_method=:forward_ad does not support turbulence model :$(turb_par.model)")
    end

    # Write turbulent transport to dd_ad.core_transport
    turb_model = resize!(dd_ad.core_transport.model, :anomalous; wipe=false)
    turb_model.identifier.name = string(turb_par.model)
    turb_m1d = resize!(turb_model.profiles_1d)
    turb_m1d.time = dd_ad.global_time
    turb_m1d.grid_flux.rho_tor_norm = T.(par.rho_transport)
    GACODE.flux_gacode_to_imas((:electron_energy_flux, :ion_energy_flux, :electron_particle_flux, :ion_particle_flux, :momentum_flux), flux_solutions, turb_m1d, eqt_ad, cp1d_ad; momentum_convention=:tglf)

    # Neoclassical transport
    actor_neoc = actor.actor_ct.actor_neoc
    if !(actor_neoc isa ActorNoOperation)
        neoc_par = actor_neoc.par
        if neoc_par.model == :hirshmansigmar
            # Reuse cached equilibrium_geometry from primal (pure geometry, no profile dependence)
            eq_geom = actor_neoc.equilibrium_geometry
            plasma_profiles = NeoclassicalTransport.get_plasma_profiles(eqt_ad, cp1d_ad)
            rho_s = GACODE.rho_s(cp1d_ad, eqt_ad)
            rmin = GACODE.r_min_core_profiles(eqt_ad.profiles_1d, cp1d_ad.grid.rho_tor_norm)
            neoc_flux_solutions = map(ir -> NeoclassicalTransport.hirshmansigmar(ir, eqt_ad, cp1d_ad, plasma_profiles, eq_geom; rho_s, rmin), cp_gridpoints)
        elseif neoc_par.model == :changhinton
            neoc_flux_solutions = [NeoclassicalTransport.changhinton(eqt_ad, cp1d_ad, rho, 1) for rho in par.rho_transport]
        elseif neoc_par.model == :yancc
            # Reuse the flux surfaces (no profile dependence) and the caches of the primal actor: a cache holds
            # the primal solution at its surface and the derivative solves of earlier chunks at the same profiles
            geometry = actor_neoc.yancc_geometry
            if ismissing(geometry) || geometry.gridpoints != cp_gridpoints
                error("jacobian_method=:forward_ad with neoclassical model :yancc needs a primal evaluation first")
            end
            rho_s = GACODE.rho_s(cp1d_ad, eqt_ad)
            rmin = GACODE.r_min_core_profiles(eqt_ad.profiles_1d, cp1d_ad.grid.rho_tor_norm)
            neoc_flux_solutions = Vector{GACODE.FluxSolution{T}}(undef, length(cp_gridpoints))
            Threads.@threads for k in eachindex(cp_gridpoints)
                neoc_flux_solutions[k] = NeoclassicalTransport.yancc(cp_gridpoints[k], eqt_ad, cp1d_ad, geometry.fields[k];
                    geometry.a, nx=neoc_par.yancc_nx, nalpha=neoc_par.yancc_nalpha, rtol=neoc_par.yancc_rtol,
                    cache=actor_neoc.yancc_caches[k], rho_s, rmin)
            end
        elseif neoc_par.model == :yanccnn
            neoc_flux_solutions = yanccnn_flux_solutions([NeoclassicalTransport.InputNEO(eqt_ad, cp1d_ad, i) for i in cp_gridpoints], cp1d_ad, cp_gridpoints;
                model=neoc_par.yanccnn_model, neoc_par.warn_nn_train_bounds)
        else
            error("jacobian_method=:forward_ad does not support neoclassical model :$(neoc_par.model)")
        end

        # Write neoclassical transport to dd_ad.core_transport
        neoc_model = resize!(dd_ad.core_transport.model, :neoclassical; wipe=false)
        neoc_model.identifier.name = string(neoc_par.model)
        neoc_m1d = resize!(neoc_model.profiles_1d)
        neoc_m1d.time = dd_ad.global_time
        neoc_m1d.grid_flux.rho_tor_norm = T.(par.rho_transport)
        if neoc_par.model == :changhinton
            GACODE.flux_gacode_to_imas((:ion_energy_flux,), neoc_flux_solutions, neoc_m1d, eqt_ad, cp1d_ad)
        elseif neoc_par.model == :yanccnn
            GACODE.flux_gacode_to_imas((:electron_energy_flux, :ion_energy_flux, :electron_particle_flux, :ion_particle_flux, :momentum_flux), neoc_flux_solutions, neoc_m1d, eqt_ad, cp1d_ad; momentum_convention=:neo)
        else
            GACODE.flux_gacode_to_imas((:electron_energy_flux, :ion_energy_flux, :electron_particle_flux, :ion_particle_flux), neoc_flux_solutions, neoc_m1d, eqt_ad, cp1d_ad)
        end
    end

    # Get transport fluxes and sources (same functions as primal path)
    fluxes = flux_match_fluxes(dd_ad, par)
    targets = flux_match_targets(dd_ad, par)

    # Compute errors (same logic as flux_match_errors)
    surface0 = cp1d_ad.grid.surface[cp_gridpoints] ./ cp1d_ad.grid.surface[end]
    nrho = length(par.rho_transport)
    for (inorm, norm0) in enumerate(actor.norms)
        index = (inorm - 1) * nrho + 1:inorm * nrho
        if isnan(norm0)
            # Norms should be set from the primal evaluation, but handle gracefully
            norm0 = (norm(fluxes[index] .* surface0) + norm(targets[index] .* surface0)) / 2.0
        end
        F[index] .= (targets[index] .- fluxes[index]) ./ norm0 .* surface0
    end

    # Log primal values for history/plotting (extract Float64 from Dual)
    if z_scaled_history !== nothing
        push!(z_scaled_history, ForwardDiff.value.(opt_parameters))
    end
    if err_history !== nothing
        push!(err_history, ForwardDiff.value.(F))
    end
    if prog !== nothing
        ProgressMeter.next!(prog)
    end

    return nothing
end

"""
    cp1d_copy_primary_quantities_promote!(to_cp1d::IMAS.core_profiles__profiles_1d{T}, from_cp1d::IMAS.core_profiles__profiles_1d, ::Type{T}) where {T<:Real}

Like `cp1d_copy_primary_quantities!` but promotes source values from any Real type to `T`.
Used to restore initial conditions into a `dd{Dual}` core_profiles from a `Float64` snapshot.
"""
function cp1d_copy_primary_quantities_promote!(to_cp1d::IMAS.core_profiles__profiles_1d{T}, from_cp1d::IMAS.core_profiles__profiles_1d, ::Type{T}) where {T<:Real}
    @assert length(to_cp1d.ion) == length(from_cp1d.ion)
    to_cp1d.electrons.density_thermal = T.(from_cp1d.electrons.density_thermal)
    to_cp1d.electrons.temperature = T.(from_cp1d.electrons.temperature)
    if !ismissing(from_cp1d.electrons, :density_fast)
        to_cp1d.electrons.density_fast = T.(from_cp1d.electrons.density_fast)
    end
    IMAS.unfreeze!(to_cp1d.electrons, :density)
    for (to_ion, from_ion) in zip(to_cp1d.ion, from_cp1d.ion)
        to_ion.density_thermal = T.(from_ion.density_thermal)
        to_ion.temperature = T.(from_ion.temperature)
        if !ismissing(from_ion, :density_fast)
            to_ion.density_fast = T.(from_ion.density_fast)
        end
        IMAS.unfreeze!(to_ion, :density)
        if IMAS.hasdata(from_ion, :rotation_frequency_tor)
            to_ion.rotation_frequency_tor = T.(from_ion.rotation_frequency_tor)
        end
    end
    to_cp1d.rotation_frequency_tor_sonic = T.(from_cp1d.rotation_frequency_tor_sonic)
    return to_cp1d
end
