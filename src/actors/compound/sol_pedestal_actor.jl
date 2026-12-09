#= ================ =#
#  ActorSOLPedestal  #
#= ================ =#
@actor_parameters_struct ActorSOLPedestal{T} begin
    couple_ti::Entry{Bool} = Entry{Bool}(
        "-",
        "Also use the SOL separatrix Ti as ActorPedestal `Ti_sep` (only the separatrix point: the pedestal Ti height still follows `T_ratio_pedestal`)";
        default=false)
    relaxation::Entry{T} = Entry{T}(
        "-",
        "Under-relaxation of Te_sep (and Ti_sep) toward the SOL values: Te_sep ← Te_sep + α (Te_sep_SOL - Te_sep). With `step(actor; first_update=true)` the first update takes the SOL Te_sep (α=1). A Ti_sep that was not set starts from Te_sep * Ti/Te and is always under-relaxed";
        default=1.0,
        check=x -> @assert 0.0 < x <= 1.0 "relaxation must be in (0, 1]")
    max_iterations::Entry{Int} = Entry{Int}(
        "-",
        "Max number of SOL → pedestal iterations per step (core profiles held fixed, exchange source updated): 1 = a single SOL/pedestal update";
        default=1,
        check=x -> @assert x >= 1 "max_iterations must be >= 1")
    convergence_error::Entry{T} = Entry{T}(
        "-",
        "The SOL → pedestal iterations stop when the relative gap |T_sep_SOL - T_sep| / T_sep of Te_sep (and Ti_sep) is below this value";
        default=1E-2,
        check=x -> @assert x > 0.0 "convergence_error must be > 0")
end

mutable struct ActorSOLPedestal{D,P} <: CompoundAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorSOLPedestal{P}}
    act::ParametersAllActors{P}
    actor_sol::ActorSOL{D,P}
    actor_ped::ActorPedestal{D,P}
    Te_sep_before::P # Te_sep before the last step
    Ti_sep_before::Union{Missing,P} # Ti_sep before the last step
    residual::Float64 # relative gap to the SOL separatrix temperatures at the last SOL evaluation
    iterations::Int # SOL → pedestal iterations done in the last step
end

"""
    ActorSOLPedestal(dd::IMAS.DD, act::ParametersAllActors; kw...)

Couples a scrape-off layer model (ActorSOL) to the pedestal (ActorPedestal) through the separatrix temperatures.

The SOL model is run with the current core profiles and sources, and its separatrix Te (`dd.edge_profiles`
at `rho_pol_norm=1`) is used as the ActorPedestal `Te_sep`, under-relaxed by `relaxation`. With `couple_ti=true`
the SOL separatrix Ti is also passed as `Ti_sep` (separatrix point only), starting from `Te_sep * Ti/Te`
and under-relaxed by `relaxation`.

With `max_iterations > 1` the SOL and pedestal actors are iterated (with the core profiles fixed and the
ion-electron exchange source updated in between) until the separatrix temperatures agree with the SOL
model within `convergence_error`. The pedestal is always applied to the core profiles from before the
step, so repeated pedestal updates do not drift the profiles.

Only pedestal models that use `Te_sep` (`:EPED`, `:WPED`, `:analytic`, `:dynamic`) are affected.

Used by ActorStationaryPlasma (`couple_sol=true`) in place of ActorPedestal. Calling `step(actor; first_update=true)`
makes the first Te_sep update take the SOL value without relaxation (e.g. on the first pass of an iterative loop).

!!! note

    Sets `Te_sep` (and `Ti_sep`) of the ActorPedestal, `dd.edge_profiles` (from ActorSOL) and the pedestal
    in `dd.core_profiles`
"""
function ActorSOLPedestal(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorSOLPedestal(dd, act.ActorSOLPedestal, act; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function ActorSOLPedestal(dd::IMAS.DD, par::FUSEparameters__ActorSOLPedestal, act::ParametersAllActors; kw...)
    actor_ped = ActorPedestal(dd, act.ActorPedestal, act)
    return ActorSOLPedestal(dd, par, act, actor_ped; kw...)
end

"""
    ActorSOLPedestal(dd::IMAS.DD, par::FUSEparameters__ActorSOLPedestal, act::ParametersAllActors, actor_ped::ActorPedestal; kw...)

Couples an existing ActorPedestal (e.g. one set up by a compound actor) to a new ActorSOL built from `act.ActorSOL`
"""
function ActorSOLPedestal(dd::IMAS.DD, par::FUSEparameters__ActorSOLPedestal, act::ParametersAllActors, actor_ped::ActorPedestal; kw...)
    logging_actor_init(ActorSOLPedestal)
    par = OverrideParameters(par; kw...)

    @assert act.ActorSOL.model ∉ (:none, :solps_nn) "ActorSOLPedestal requires an ActorSOL model that sets the separatrix Te in dd.edge_profiles.profiles_1d (e.g. :solwidth or :box), not :$(act.ActorSOL.model)"
    if actor_ped.par.model ∈ (:replay, :none)
        @warn "ActorSOLPedestal: the SOL coupling has no effect with ActorPedestal.model=:$(actor_ped.par.model), which does not use Te_sep"
    end
    actor_sol = ActorSOL(dd, act.ActorSOL, act)

    return ActorSOLPedestal(dd, par, act, actor_sol, actor_ped, actor_ped.par.Te_sep, getproperty(actor_ped.par, :Ti_sep, missing), NaN, 0)
end

"""
    _step(actor::ActorSOLPedestal; first_update::Bool=false)

Iterates SOL → separatrix coupling → pedestal (at most `max_iterations` times) with the core profiles fixed.

Between iterations the ion-electron exchange source is recomputed on the profiles left by the pedestal:
this is what lets the SOL model see how the separatrix Ti/Te changes the electron/ion split of the power
crossing the separatrix. The iterations stop when the separatrix temperatures agree with the SOL model
within `convergence_error`, in which case the pedestal was last run with the current separatrix values.

With `first_update=true` the first Te_sep update takes the SOL value (α=1); all other updates are under-relaxed by `relaxation`.
"""
function _step(actor::ActorSOLPedestal; first_update::Bool=false)
    dd = actor.dd
    par = actor.par
    actor_ped = actor.actor_ped

    actor.Te_sep_before = actor_ped.par.Te_sep
    actor.Ti_sep_before = getproperty(actor_ped.par, :Ti_sep, missing)

    # the pedestal is blended onto the profiles it is given, so applying it repeatedly drifts the profiles:
    # every iteration applies it to the profiles from before the iterations
    cp1d_base = par.max_iterations > 1 ? deepcopy(dd.core_profiles.profiles_1d[]) : nothing

    residual = Inf
    iterations = 0
    for k in 1:par.max_iterations
        iterations = k
        if k > 1
            # the pedestal changed the edge temperatures: update the exchange source used for the SOL power split
            IMAS.collisional_exchange_source!(dd)
        end
        finalize(step(actor.actor_sol))
        residual = separatrix_residual(actor_ped, dd; par.couple_ti)
        if k > 1 && residual < par.convergence_error
            break
        end
        α = (first_update && k == 1) ? 1.0 : par.relaxation
        couple_separatrix!(actor_ped, dd; relaxation=α, relaxation_ti=par.relaxation, par.couple_ti)
        if k > 1
            cp1d = dd.core_profiles.profiles_1d[]
            empty!(cp1d)
            IMAS.fill!(cp1d, cp1d_base)
        end
        finalize(step(actor_ped))
    end
    actor.residual = IMAS.force_float64(residual)
    actor.iterations = iterations

    if par.max_iterations > 1 && residual >= par.convergence_error
        @warn "ActorSOLPedestal: SOL → pedestal iterations did not converge in $(par.max_iterations) iterations (relative gap to the SOL separatrix temperatures = $(round(residual; sigdigits=3)), threshold = $(par.convergence_error))"
    end

    return actor
end

"""
    separatrix_change(actor::ActorSOLPedestal)

Squared measure of how far the separatrix temperatures are from converged after the last step:
the larger of the squared relative change of Te_sep (plus Ti_sep, if coupled) over the step and the squared
gap to the SOL values left when the iterations stopped (with under-relaxation the change of a single
update underestimates that gap)
"""
function separatrix_change(actor::ActorSOLPedestal)
    par_ped = actor.actor_ped.par
    error = ((par_ped.Te_sep - actor.Te_sep_before) / actor.Te_sep_before)^2
    if actor.par.couple_ti && !ismissing(actor.Ti_sep_before)
        error += ((par_ped.Ti_sep - actor.Ti_sep_before) / actor.Ti_sep_before)^2
    end
    return max(error, actor.residual^2)
end

"""
    separatrix_residual(actor_ped::ActorPedestal, dd::IMAS.DD; couple_ti::Bool=false)

Relative gap between the separatrix temperatures of the SOL model (`dd.edge_profiles`) and those of `actor_ped`:
max of |Te_sep_SOL - Te_sep| / Te_sep and (if `couple_ti` and `Ti_sep` is set) |Ti_sep_SOL - Ti_sep| / Ti_sep
"""
function separatrix_residual(actor_ped::ActorPedestal, dd::IMAS.DD; couple_ti::Bool=false)
    ep1d = dd.edge_profiles.profiles_1d[]
    par = actor_ped.par
    residual = abs(ep1d.electrons.temperature[1] - par.Te_sep) / par.Te_sep
    Ti_sep = getproperty(par, :Ti_sep, missing)
    if couple_ti && !ismissing(Ti_sep) && !ismissing(ep1d, :t_i_average)
        residual = max(residual, abs(ep1d.t_i_average[1] - Ti_sep) / Ti_sep)
    end
    return residual
end

"""
    couple_separatrix!(actor_ped::ActorPedestal, dd::IMAS.DD; relaxation::Real=1.0, relaxation_ti::Real=relaxation, couple_ti::Bool=false)

Sets `Te_sep` (and `Ti_sep` if `couple_ti`) of `actor_ped` from the separatrix point (`rho_pol_norm=1.0`)
of `dd.edge_profiles.profiles_1d[]`, under-relaxed as `X ← X + relaxation * (X_SOL - X)`
(`relaxation_ti` for `Ti_sep`).

A `Ti_sep` that was not set before starts from the value the pedestal would otherwise use,
`Te_sep * Ti/Te` (new `Te_sep`, ratio from `T_ratio_pedestal`), and is relaxed from there toward the SOL value.
This avoids imposing a large SOL Ti/Te at the separatrix in one step, which can drive a strong ion-electron
exchange in the edge (and a negative net ion power at the LCFS).

Returns `(Te_sep=..., Ti_sep=...)` with the new values (`Ti_sep` is `missing` if not set).
"""
function couple_separatrix!(actor_ped::ActorPedestal, dd::IMAS.DD; relaxation::Real=1.0, relaxation_ti::Real=relaxation, couple_ti::Bool=false)
    @assert 0.0 < relaxation <= 1.0 "relaxation must be in (0, 1]"
    @assert 0.0 < relaxation_ti <= 1.0 "relaxation_ti must be in (0, 1]"
    ep1d = dd.edge_profiles.profiles_1d[]
    @assert !ismissing(ep1d.grid, :rho_pol_norm) && ep1d.grid.rho_pol_norm[1] == 1.0 "SOL model did not populate the separatrix in dd.edge_profiles"
    par = actor_ped.par

    Te_sep_sol = ep1d.electrons.temperature[1]
    @assert isfinite(Te_sep_sol) && Te_sep_sol > 0.0 "SOL model returned invalid Te_sep = $Te_sep_sol"
    par.Te_sep = par.Te_sep + relaxation * (Te_sep_sol - par.Te_sep)

    if couple_ti
        @assert !ismissing(ep1d, :t_i_average) "couple_ti=true but the SOL model did not set the separatrix Ti in dd.edge_profiles (use e.g. ActorSOL.model=:solwidth)"
        Ti_sep_sol = ep1d.t_i_average[1]
        @assert isfinite(Ti_sep_sol) && Ti_sep_sol > 0.0 "SOL model returned invalid Ti_sep = $Ti_sep_sol"
        Ti_sep_old = getproperty(par, :Ti_sep, missing)
        if ismissing(Ti_sep_old)
            Ti_over_Te = ti_te_ratio(dd.core_profiles.profiles_1d[], par.T_ratio_pedestal, par.rho_nml, par.rho_ped)
            Ti_sep_old = par.Te_sep * Ti_over_Te
        end
        par.Ti_sep = Ti_sep_old + relaxation_ti * (Ti_sep_sol - Ti_sep_old)
    end

    return (Te_sep=par.Te_sep, Ti_sep=getproperty(par, :Ti_sep, missing))
end
