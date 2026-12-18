#= ========= =#
#  ActorGPEC  #
#= ========= =#
@actor_parameters_struct ActorGPEC{T} begin
    nn_low::Entry{Int} = Entry{Int}("-", "Lowest toroidal mode number n"; default=1, check=x -> @assert x >= 1 "must be: nn_low >= 1")
    nn_high::Entry{Int} = Entry{Int}("-", "Highest toroidal mode number n; all n in nn_low:nn_high are solved together, which changes the edge truncation and so δW of each n (see the actor docstring)"; default=1)
    psilow::Entry{T} = Entry{T}("-", "Inner boundary of the radial domain in normalized poloidal flux"; default=1e-4)
    psihigh::Entry{T} = Entry{T}("-", "Outer boundary of the radial domain in normalized poloidal flux"; default=0.994)
    dW_edge_scan_start::Entry{T} =
        Entry{T}("-", "Start of the edge δW(ψ) scan over [dW_edge_scan_start, psihigh]; set ≥ psihigh to disable the scan"; default=0.99)
    truncate_at_dW_peak::Entry{Bool} = Entry{Bool}("-", "Take the peak of the edge δW(ψ) scan as the plasma edge"; default=false)
    qlow::Entry{T} = Entry{T}("-", "Integration starts at the outermost crossing of q = qlow (no effect if q ≥ qlow everywhere)"; default=0.0)
    mpsi::Entry{Int} = Entry{Int}("-", "Number of radial grid intervals (0 selects GPEC's automatic grid)"; default=0)
    mtheta::Entry{Int} = Entry{Int}("-", "Number of poloidal grid points"; default=512)
    delta_mlow::Entry{Int} = Entry{Int}(
        "-",
        "Extra poloidal harmonics below GPEC's base range mlow = min(nlow·qmin, 0) - 4";
        default=4,
        check=x -> @assert x >= 0 "must be: delta_mlow >= 0")
    delta_mhigh::Entry{Int} = Entry{Int}(
        "-",
        "Extends GPEC's base range mhigh = nhigh·qmax by 2·delta_mhigh harmonics; the base range leaves out the harmonic resonant just outside the edge, which drives the external kink";
        default=4,
        check=x -> @assert x >= 0 "must be: delta_mhigh >= 0")
    jac_type::Switch{Symbol} = Switch{Symbol}([:hamada, :pest, :equal_arc, :boozer, :park], "-", "Flux coordinate Jacobian"; default=:hamada)
    integrator::Switch{Symbol} = Switch{Symbol}(
        [:forward, :riccati],
        "-",
        "Euler-Lagrange integrator: `:forward` (runtime ~n³) or `:riccati`, which also builds the tearing Δ′ matrix (runtime ~n⁶) when a single n is solved (nn_low = nn_high)";
        default=:forward)
    wall::Switch{Symbol} = Switch{Symbol}([:nowall, :conformal], "-", "Ideal conducting wall"; default=:nowall)
    wall_standoff_fraction::Entry{T} =
        Entry{T}("-", "Conformal wall distance from the plasma in units of the minor radius 0.5(max R - min R); used only by `wall = :conformal`")
    local_stability_flag::Entry{Bool} =
        Entry{Bool}("-", "Also evaluate the local Mercier and ballooning stability of each flux surface (kept in `actor.local_stability`)"; default=false)
    verbose::Entry{Bool} = act_common_parameters(; verbose=false)
end

mutable struct ActorGPEC{D,P} <: SingleAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorGPEC{P}}
    ffs::Any # GPEC ForceFreeStatesResult of the last run
    δW::Vector{Pair{Int,Float64}} # least-stable total energy for each toroidal mode number n
    local_stability::Any # GPEC Mercier/ballooning result when `local_stability_flag` is set
end

function ActorGPEC(dd::IMAS.DD{D}, par::FUSEparameters__ActorGPEC{P}; kw...) where {D<:Real,P<:Real}
    logging_actor_init(ActorGPEC)
    par = OverrideParameters(par; kw...)
    return ActorGPEC{D,P}(dd, par, nothing, Pair{Int,Float64}[], nothing)
end

"""
    ActorGPEC(dd::IMAS.DD, act::ParametersAllActors; kw...)

Evaluates the ideal MHD stability of the equilibrium in `dd.equilibrium.time_slice[]` with
[GPEC](https://github.com/OpenFUSIONToolkit/GPEC): the free-boundary total energy δW of the least-stable
mode for each toroidal mode number n = `nn_low:nn_high`. δW < 0 means the plasma is ideal-MHD unstable to that n.
With `local_stability_flag`, it also evaluates the local Mercier and ballooning stability of each flux surface.

All n in `nn_low:nn_high` are solved together, and GPEC treats a single n and several n differently:

  - with a single n the plasma edge is truncated just outside the last rational surface of that n
    (GPEC's `truncate_at_rational_offset`); with several n the domain extends to `psihigh` instead.
    δW of an external mode is sensitive to this, so the δW of a given n differs between the two;
  - `integrator = :riccati` builds the tearing Δ′ matrix (`actor.ffs.delta_prime`) only with a single n.

To get per-n values that do not depend on the range, run the actor once per n with `nn_low = nn_high`.

GPEC is an optional dependency: load it with `using GeneralizedPerturbedEquilibrium` before running this actor.

!!! note

    Stores data in `dd.mhd_linear.time_slice[].toroidal_mode[].energy_perturbed`, in entries named `"GPEC no-wall"`
    or `"GPEC conformal wall"` depending on `act.ActorGPEC.wall`
"""
function ActorGPEC(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorGPEC(dd, act.ActorGPEC; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function _step(actor::ActorGPEC)
    par = actor.par

    @assert par.nn_high >= par.nn_low "ActorGPEC: nn_high=$(par.nn_high) must be ≥ nn_low=$(par.nn_low)"

    ext = Base.get_extension(@__MODULE__, :GeneralizedPerturbedEquilibriumExt)
    if ext === nothing
        throw(MissingExtensionError("ActorGPEC", "GeneralizedPerturbedEquilibrium"))
    end
    actor.ffs = ext.gpec_solve(actor)
    actor.δW = ext.least_stable_energies(actor.ffs)
    actor.local_stability = par.local_stability_flag ? ext.gpec_local_stability(actor) : nothing

    return actor
end

function _finalize(actor::ActorGPEC)
    dd = actor.dd
    par = actor.par

    name = par.wall == :nowall ? "GPEC no-wall" : "GPEC conformal wall"
    mhd = resize!(dd.mhd_linear.time_slice; wipe=false)
    for (n, δW) in actor.δW
        mode = resize!(mhd.toroidal_mode, "perturbation_type.name" => name, "n_tor" => n)
        mode.perturbation_type.description = "GPEC least-stable ideal MHD total energy δW (δW < 0 is unstable)"
        mode.energy_perturbed = δW
    end

    return actor
end
