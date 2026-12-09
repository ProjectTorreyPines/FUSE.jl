#= ============= =#
#  ActorSOLWidth  #
#= ============= =#
@actor_parameters_struct ActorSOLWidth{T} begin
    model::Switch{Symbol} = Switch{Symbol}([:HD, :HD2T, :SSF, :SSF2T, :SSF2TFLUX], "-", "solwidth model (HD2T, SSF2T, SSF2TFLUX solve for Ti_sep; HD and SSF assume Ti=2Te)"; default=:SSF2T)
    solwidth_path::Entry{String} = Entry{String}("-", "Directory holding the `solwidth` package (e.g. CTCModeling/modules/sol-width-model), added to Python's sys.path. Leave empty if solwidth is pip-installed"; default="")
    Psol::Entry{T} = Entry{T}("W", "Power across the separatrix (defaults to IMAS.power_sol when not set)")
    ne_sep::Entry{T} = Entry{T}("m^-3", "Separatrix electron density given to the model (defaults to core_profiles ne at rho=1 when not set)")
    topology::Switch{Symbol} = Switch{Symbol}([:auto, :LSN, :USN, :DN], "-", "Magnetic topology (:auto derives it from the x-points lying on the LCFS)"; default=:auto)
    min_power_fraction::Entry{T} = Entry{T}(
        "-",
        "Minimum fraction of Psol given to each of electrons and ions (Pfrac is clamped to [f, 1-f]). Keeps the two-temperature models solvable when collisional exchange makes the net ion (or electron) power across the separatrix ≤ 0";
        default=0.05,
        check=x -> @assert 0.0 < x < 0.5 "min_power_fraction must be in (0, 0.5)")
    error_on_failure::Entry{Bool} = Entry{Bool}("-", "Throw an error (instead of a warning) when the solwidth solver does not converge"; default=false)
    verbose::Entry{Bool} = act_common_parameters(; verbose=false)
end

mutable struct ActorSOLWidth{D,P} <: SingleAbstractActor{D,P}
    dd::IMAS.dd{D}
    par::OverrideParameters{P,FUSEparameters__ActorSOLWidth{P}}
    inputs::Dict{String,Any}
    result::Dict{String,Any}
end

"""
    ActorSOLWidth(dd::IMAS.dd, act::ParametersAllActors; kw...)

Couples to the `solwidth` reduced SOL-width models (CTCModeling/modules/sol-width-model:
HD, HD2T, SSF, SSF2T, SSF2TFLUX) through PythonCall.

Global plasma parameters (Rmaj, Rmin, κ, δ, Ip, Btor, Psol and its electron fraction, Zeff, Aeff,
topology) and the separatrix density are taken from `dd` and solved by `solwidth.solve_one`.
The model returns the upstream (separatrix) and target temperatures and the SOL widths (λq, λn, ...).

Note that `ne_sep` is an *input* of the solwidth models: they predict `Te_sep`, `Ti_sep` at that density.

The electron fraction of Psol (`Pfrac`) is the net electron power across the separatrix over the electron + ion one.
It is clamped to `[min_power_fraction, 1 - min_power_fraction]` (with a warning), since ion-electron exchange in the
edge can make the net ion (or electron) power ≤ 0, for which the two-temperature models have no solution.

Requires `using PythonCall` (which loads the FUSE `PythonCallExt` extension) with a Python that has numpy and scipy, e.g.:

    ENV["JULIA_CONDAPKG_BACKEND"] = "Null"
    ENV["JULIA_PYTHONCALL_EXE"] = "/path/to/python"
    using PythonCall

!!! note

    Stores `Te_sep`, `Ti_sep` and `ne_sep` in `dd.edge_profiles.profiles_1d[].electrons/t_i_average` at
    `rho_pol_norm=1.0`. The full solwidth result is kept in `actor.result`.
    To feed it back self-consistently to the pedestal, set `act.ActorSOL.model = :solwidth` and
    `act.ActorStationaryPlasma.couple_sol = true`: at each iteration `Te_sep` is then passed to
    ActorPedestal as the separatrix boundary condition by ActorSOLPedestal (under-relaxed by `act.ActorSOLPedestal.relaxation`,
    and iterated within each pass up to `act.ActorSOLPedestal.max_iterations` times).

    By default only `Te_sep` is fed back, and the pedestal sets `Ti_sep = Te_sep * Ti/Te` from
    `act.ActorPedestal.T_ratio_pedestal`. Set `act.ActorSOLPedestal.couple_ti = true` to also use the
    solwidth `Ti_sep` as the pedestal separatrix Ti (with the default `act.ActorPedestal.Ti_ped_model=:ratio`
    this is the separatrix point only, the pedestal Ti height still follows `T_ratio_pedestal`). Note that HD and SSF assume Ti=2Te; HD2T, SSF2T and SSF2TFLUX solve for `Ti_sep`.
    To also let the pedestal-top Ti differ from Te, set `act.ActorPedestal.Ti_ped_model` to `:increment`,
    `:heat_flux` or `:fingerprint` (see ActorPedestal).
"""
function ActorSOLWidth(dd::IMAS.dd, act::ParametersAllActors; kw...)
    actor = ActorSOLWidth(dd, act.ActorSOLWidth; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function ActorSOLWidth(dd::IMAS.dd{D}, par::FUSEparameters__ActorSOLWidth{P}; kw...) where {D<:Real,P<:Real}
    logging_actor_init(ActorSOLWidth)
    par = OverrideParameters(par; kw...)
    return ActorSOLWidth(dd, par, Dict{String,Any}(), Dict{String,Any}())
end

"""
    _solwidth_solve(model::AbstractString, pars::AbstractDict, solwidth_path::AbstractString)

Solve one solwidth parameter set and return the ModelResult as a Dict. Implemented in the PythonCallExt extension.
"""
function _solwidth_solve end

"""
    solwidth_power_fraction(power_electrons::Real, power_ions::Real, min_fraction::Real)

Electron fraction `Pfrac` of the power across the separatrix given to solwidth (the ions get `1 - Pfrac`).

The net electron and ion powers crossing the separatrix can be ≤ 0 (e.g. strong ion-electron exchange in the edge
when Ti > Te), for which the two-temperature solwidth models have no solution: negative powers are taken as zero
and `Pfrac` is clamped to `[min_fraction, 1 - min_fraction]`.

Returns `(Pfrac, Pfrac_raw)`, with `Pfrac_raw = Pe / (Pe + Pi)` before the clamping (`NaN` if `Pe + Pi ≤ 0`).
"""
function solwidth_power_fraction(power_electrons::Real, power_ions::Real, min_fraction::Real)
    total = power_electrons + power_ions
    Pfrac_raw = total > 0.0 ? power_electrons / total : NaN
    Pe = max(power_electrons, 0.0)
    Pi = max(power_ions, 0.0)
    Pfrac = Pe + Pi > 0.0 ? Pe / (Pe + Pi) : 0.5
    return (clamp(Pfrac, min_fraction, 1.0 - min_fraction), Pfrac_raw)
end

"""
    _solwidth_topology(eqt::IMAS.equilibrium__time_slice; tol::Float64=0.01)

Topology string for solwidth from the x-points that lie on the LCFS (within `tol` [m])
"""
function _solwidth_topology(eqt::IMAS.equilibrium__time_slice; tol::Float64=0.01)
    pr = eqt.boundary.outline.r
    pz = eqt.boundary.outline.z
    on_lcfs = [xp.z for xp in eqt.boundary.x_point if minimum(hypot.(pr .- xp.r, pz .- xp.z)) < tol]
    lower = any(z -> z < 0.0, on_lcfs)
    upper = any(z -> z > 0.0, on_lcfs)
    if lower && upper
        return "DN"
    elseif upper
        return "USN"
    else
        return "LSN"
    end
end

function _step(actor::ActorSOLWidth)
    dd = actor.dd
    par = actor.par

    if Base.get_extension(@__MODULE__, :PythonCallExt) === nothing
        error("ActorSOLWidth requires PythonCall: run `using PythonCall` (with a Python that has numpy and scipy) before using this actor")
    end

    eqt = dd.equilibrium.time_slice[]
    cp1d = dd.core_profiles.profiles_1d[]

    Psol_par = getproperty(par, :Psol, missing)
    Psol = ismissing(Psol_par) ? IMAS.power_sol(dd.core_sources, cp1d) : Float64(Psol_par)

    total_source = IMAS.total_sources(dd.core_sources, cp1d; time0=dd.global_time, fields=[:power_inside, :total_ion_power_inside])
    power_electrons = total_source.electrons.power_inside[end]
    power_ions = total_source.total_ion_power_inside[end]
    Pfrac, Pfrac_raw = solwidth_power_fraction(power_electrons, power_ions, par.min_power_fraction)
    if Pfrac != Pfrac_raw
        @warn @sprintf("ActorSOLWidth: electron fraction of the power across the separatrix Pe/(Pe+Pi) = %.3f (Pe = %.3f MW, Pi = %.3f MW) clamped to %.3f (min_power_fraction = %.3f)",
            Pfrac_raw, power_electrons / 1e6, power_ions / 1e6, Pfrac, par.min_power_fraction) maxlog = 10
    end

    ne_sep_par = getproperty(par, :ne_sep, missing)
    ne_sep = ismissing(ne_sep_par) ? cp1d.electrons.density_thermal[end] : Float64(ne_sep_par)

    r_out = eqt.profiles_1d.r_outboard[end]
    r_in = eqt.profiles_1d.r_inboard[end]

    topology = par.topology == :auto ? _solwidth_topology(eqt) : string(par.topology)

    actor.inputs = Dict{String,Any}(
        "name" => "FUSE t=$(dd.global_time)",
        "Rmaj" => (r_out + r_in) / 2.0,
        "Rmin" => (r_out - r_in) / 2.0,
        "kappa" => eqt.boundary.elongation,
        "delta" => eqt.boundary.triangularity,
        "Ip" => abs(eqt.global_quantities.ip),
        "Btor" => abs(IMAS.B0_geo(eqt)),
        "Psol" => Psol,
        "Pfrac" => Pfrac,
        "nsep" => ne_sep,
        "Zeff" => cp1d.zeff[end],
        "Aeff" => IMAS.A_effective(cp1d),
        "magnetic_topology" => topology
    )

    actor.result = _solwidth_solve(string(par.model), actor.inputs, par.solwidth_path)

    if !actor.result["success"]
        msg = "ActorSOLWidth: solwidth $(par.model) did not converge [$(strip(actor.result["message"]))], residual norm = $(actor.result["residual_norm"])"
        par.error_on_failure ? error(msg) : @warn msg
    end

    if par.verbose
        @info "ActorSOLWidth inputs: $(actor.inputs)"
        @info @sprintf("ActorSOLWidth %s: Te_sep=%.1f eV  Ti_sep=%.1f eV  Te_targ=%.1f eV  λq=%.2f mm  residual=%.2e",
            par.model, actor.result["Te_sep"], actor.result["Ti_sep"], actor.result["Te_targ"], actor.result["lambda_q"] * 1e3, actor.result["residual_norm"])
    end

    return actor
end

function _finalize(actor::ActorSOLWidth)
    dd = actor.dd
    result = actor.result
    ne_sep = actor.inputs["nsep"]

    ep1d = resize!(dd.edge_profiles.profiles_1d)
    if ismissing(ep1d.grid, :rho_pol_norm) || length(ep1d.grid.rho_pol_norm) == 1
        ep1d.grid.rho_pol_norm = [1.0]
        ep1d.electrons.density = [ne_sep]
        ep1d.electrons.temperature = [result["Te_sep"]]
        ep1d.t_i_average = [result["Ti_sep"]]
    else
        @assert ep1d.grid.rho_pol_norm[1] == 1.0 "ep1d.grid.rho_pol_norm = $(ep1d.grid.rho_pol_norm)"
        ep1d.electrons.density[1] = ne_sep
        ep1d.electrons.temperature[1] = result["Te_sep"]
        ep1d.t_i_average[1] = result["Ti_sep"]
    end

    return actor
end
