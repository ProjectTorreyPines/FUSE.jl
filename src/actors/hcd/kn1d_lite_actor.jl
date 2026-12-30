#= ============= =#
#  KN1D_lite gas  #
#= ============= =#
@actor_parameters_struct ActorKN1DLiteFueling{T} begin
    normalization::Switch{Symbol} = Switch{Symbol}([:incident_n0, :particle_balance], "-", "How the size of the source is set: `incident_n0` as given, or rescaled so the total ionization equals ∫n_H dV/τp (as in ActorNeutralFueling)"; default=:incident_n0)
    incident_n0::Entry{Float64} = Entry{Float64}("m^-3", "Density of the incident (inward-going) neutral population at the separatrix; sets the size of the source (initial guess with normalization=:particle_balance)"; default=1e15)
    τp_over_τe::Entry{Float64} = Entry{Float64}("-", "Particle confinement time as fraction of energy confinement time (normalization=:particle_balance)"; default=0.5)
    balance_rtol::Entry{Float64} = Entry{Float64}("-", "Relative tolerance on the particle-balance total (normalization=:particle_balance)"; default=1e-3)
    neutral_energy_eV::Entry{Float64} = Entry{Float64}("eV", "Mean kinetic energy of the incident half-Maxwellian neutrals at the separatrix (3 eV ≈ Franck-Condon); temperature = 2/3 of this energy"; default=3.0)
    mu::Entry{Int} = Entry{Int}("-", "Neutral isotope mass number: 1=H, 2=D"; default=2)
    mesh_size::Entry{Int} = Entry{Int}("-", "KN1D atomic velocity mesh size (kinetic_h mesh_size); 20 is converged to a few percent, 10 is not"; default=20)
    truncate::Entry{Float64} = Entry{Float64}("-", "Charge-exchange generation truncation threshold"; default=1e-4)
    max_gen::Entry{Int} = Entry{Int}("-", "Maximum charge-exchange generations"; default=100)
    full_domain::Entry{Bool} = Entry{Bool}("-", "Make the KN1D mesh span the whole supplied x domain (separatrix to axis)"; default=true)
    grid_fctr::Entry{Float64} = Entry{Float64}("-", "KN1D spatial mesh factor (kinetic_h grid_fctr; smaller = finer, slower). 0.3 is fine for DIII-D-sized devices; reduce it (e.g. 0.05 for ITER) for larger, hotter machines"; default=0.3)
    config_path::Entry{String} = Entry{String}("-", "KN1DJl JSON config to start from (empty: KN1DJl default); mesh_size and grid_fctr override its kinetic_h values"; default="")
    debrief::Entry{Bool} = Entry{Bool}("-", "Print KN1D progress messages and input/source summaries"; default=false)
end

mutable struct ActorKN1DLiteFueling{D,P} <: SingleAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorKN1DLiteFueling{P}}
    function ActorKN1DLiteFueling(dd::IMAS.DD{D}, par::FUSEparameters__ActorKN1DLiteFueling{P}; kw...) where {D<:Real,P<:Real}
        logging_actor_init(ActorKN1DLiteFueling)
        par = OverrideParameters(par; kw...)
        return new{D,P}(dd, par)
    end
end

"""
    ActorKN1DLiteFueling(dd::IMAS.DD, act::ParametersAllActors; kw...)

Calculates the neutral gas fueling source with KN1D_lite, the atoms-only
kinetic neutral solver from KN1DJl (a Julia port of LaBombard's KN1D).

FUSE has no scrape-off-layer profiles, so the neutrals are launched at the
separatrix: a half-Maxwellian of inward-going atoms with density
`incident_n0` and mean kinetic energy `neutral_energy_eV` (temperature
`2 * neutral_energy_eV / 3`). KN1D_lite then follows them
kinetically into the core (ionization, charge exchange and elastic
collisions; no molecules) on the core-profile plasma. This is the same
separatrix boundary condition used when KN1D_lite is coupled to the
Saarelma-Connor pedestal model. With `normalization = :incident_n0` the size of the source is set by
`incident_n0`, left for the user to tune (e.g. to a measured separatrix
neutral density). With `normalization = :particle_balance` the size is set as
in `ActorNeutralFueling` (NEUCG): the total ionization equals
`∫n_H dV / τp` with `τp = min(10 s, τp_over_τe * τe)`, where `n_H` is the
thermal density summed over the hydrogenic ions. `incident_n0` is then only the first guess: it is
rescaled and KN1D_lite re-solved until the total matches to `balance_rtol`
(the source is nearly, but not exactly, linear in `incident_n0` because of
atom-atom elastic collisions), and the small remaining mismatch is removed by
a final linear rescaling.

!!! note

    The default `grid_fctr = 0.3` suits DIII-D-sized devices. On larger, hotter
    machines (e.g. ITER, Ti ≳ 10 keV over most of the radius) KN1D's H-P
    elastic momentum-transfer frequency becomes very large where the
    neutral-ion drift is near zero, and KN1D rejects the default spatial mesh
    ("x mesh spacing is too large"). Reduce `grid_fctr`: with the default
    `mesh_size = 20`, 0.05 runs the ITER case to the axis (about 9,000 mesh
    points, ~40 s per solve; 0.02 changes the result by ~1e-5). Keep
    `mesh_size = 20` there: at 10 the deep-core atom density goes negative.

The radial coordinate is `x = rho_tor_norm * rho_tor[end]`, measured inward
from the separatrix. The atom density and ionization source are mapped back
onto `rho_tor_norm` (zero outside the KN1D mesh).

!!! note

    Reads data from `dd.equilibrium`, `dd.core_profiles` and stores results in
    `dd.core_profiles.profiles_1d.neutral` and `dd.core_sources` (gas_puff)
"""
function ActorKN1DLiteFueling(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorKN1DLiteFueling(dd, act.ActorKN1DLiteFueling; kw...)
    step(actor)
    finalize(actor)
    return actor
end

"""
    kn1d_x_grid(eqt, cp1d)

KN1D radial coordinate (m) on the core-profile grid: `rho_tor_norm * rho_tor[end]`.
"""
function kn1d_x_grid(eqt::IMAS.equilibrium__time_slice, cp1d::IMAS.core_profiles__profiles_1d)
    x = Float64.(cp1d.grid.rho_tor_norm) .* Float64(eqt.profiles_1d.rho_tor[end])
    all(isfinite, x) || throw(ArgumentError("KN1D_lite x grid contains non-finite values"))
    all(diff(x) .> 0.0) || throw(ArgumentError("KN1D_lite x grid must be strictly increasing"))
    return x
end

# KN1DJl config with the requested atomic velocity mesh size (and, if given, spatial
# mesh factor), written to a temporary file
function kn1d_config_with_mesh_size(config_path::AbstractString, mesh_size::Integer; grid_fctr::Union{Nothing,Real}=nothing)
    base = isempty(config_path) ? KN1DJl.DEFAULT_CONFIG_PATH : config_path
    cfg = KN1DJl.get_json(base)
    cfg["kinetic_h"]["mesh_size"] = Int(mesh_size)
    grid_fctr === nothing || (cfg["kinetic_h"]["grid_fctr"] = Float64(grid_fctr))
    path = tempname() * "_kn1d_config.json"
    open(io -> KN1DJl.JSON.print(io, cfg), path, "w")
    return path
end

# Run KN1D_lite on the (reversed) core-profile grid and map nH and Sion back onto rho_tor_norm
function kn1d_lite_on_cp_grid(x_kn1d, Ti_kn1d, Te_kn1d, ne_kn1d, ni_kn1d, vxi_kn1d, n0::Real, par, config::AbstractString)
    res = try
        KN1DJl.kn1d_lite(
            x_kn1d,
            par.mu,
            Ti_kn1d,
            Te_kn1d,
            ne_kn1d,
            vxi_kn1d,
            n0;
            ni=ni_kn1d,
            boundary_temperature_eV=2 * par.neutral_energy_eV / 3,
            truncate=par.truncate,
            max_gen=par.max_gen,
            full_domain=par.full_domain,
            config_path=config,
            debrief=par.debrief
        )
    catch e
        if e isa ErrorException && occursin("x mesh spacing is too large", e.msg)
            error("ActorKN1DLiteFueling: KN1D_lite could not resolve the spatial mesh at grid_fctr = $(par.grid_fctr) " *
                  "(max Ti = $(round(maximum(Ti_kn1d) / 1e3; digits=1)) keV, minor radius ≈ $(round(maximum(x_kn1d); digits=2)) m). " *
                  "On larger, hotter machines KN1D's H-P elastic collision frequency needs a finer mesh: reduce `grid_fctr` " *
                  "(e.g. 0.05 for ITER; slower), or use ActorNeutralFueling (neutral_model = :NEUCG). ($(e.msg))")
        end
        rethrow()
    end
    # Keep the source on the KN1D mesh: extrapolating deep-core tails can give
    # negative or oscillating values after remapping.
    nH = reverse(max.(0.0, KN1DJl.interp_1d(res.xH, res.nH, x_kn1d; fill_value=0.0)))
    Sion = reverse(max.(0.0, KN1DJl.interp_1d(res.xH, res.Sion, x_kn1d; fill_value=0.0)))
    length(nH) == length(x_kn1d) || throw(DimensionMismatch("KN1D nH output length must match core profile grid"))
    length(Sion) == length(x_kn1d) || throw(DimensionMismatch("KN1D Sion output length must match core profile grid"))
    return nH, Sion
end

function _step(actor::ActorKN1DLiteFueling)
    dd = actor.dd
    par = actor.par

    eqt = dd.equilibrium.time_slice[]
    cp1d = dd.core_profiles.profiles_1d[]

    rho = cp1d.grid.rho_tor_norm
    Te = cp1d.electrons.temperature
    ne = cp1d.electrons.density
    Ti = !ismissing(cp1d, :t_i_average) ? cp1d.t_i_average : cp1d.ion[1].temperature
    if ismissing(cp1d.ion[1].velocity, :radial)
        vxi = zeros(Float64, length(rho))
    else
        vxi = Float64.(cp1d.ion[1].velocity.radial)
        length(vxi) == length(rho) ||
            throw(DimensionMismatch("cp1d.ion[1].velocity.radial must match rho grid length"))
    end

    # KN1D runs from the separatrix (x = 0) inward; positive velocity points inward
    x_fuse = kn1d_x_grid(eqt, cp1d)
    x_kn1d = maximum(x_fuse) .- reverse(x_fuse)
    Ti_kn1d = reverse(Float64.(Ti))
    Te_kn1d = reverse(Float64.(Te))
    ne_kn1d = reverse(Float64.(ne))
    ni = zeros(Float64, length(rho))
    for ion in cp1d.ion
        if IMAS.is_hydrogenic(ion) && !ismissing(ion, :density_thermal)
            ni .+= ion.density_thermal
        end
    end
    ni_kn1d = reverse(ni)
    vxi_kn1d = -reverse(vxi)

    volume = Float64.(cp1d.grid.volume)
    config = kn1d_config_with_mesh_size(par.config_path, par.mesh_size; grid_fctr=par.grid_fctr)
    n0 = par.incident_n0
    nH_cp, Sion_cp = try
        solve(n0) = kn1d_lite_on_cp_grid(x_kn1d, Ti_kn1d, Te_kn1d, ne_kn1d, ni_kn1d, vxi_kn1d, n0, par, config)
        nH, Sion = solve(n0)
        if par.normalization == :particle_balance
            τp = min(10.0, par.τp_over_τe * IMAS.force_float64(IMAS.tau_e_thermal(dd; include_radiation=true, include_time_derivative=false)))
            target = IMAS.trapz(volume, ni) / τp  # same hydrogenic inventory as ActorNeutralFueling
            total = IMAS.trapz(volume, Sion)
            total > 0.0 || throw(ErrorException("KN1D_lite gave no ionization: cannot normalize to particle balance"))
            for _ in 1:5
                abs(total / target - 1.0) <= par.balance_rtol && break
                n0 *= target / total
                nH, Sion = solve(n0)
                total = IMAS.trapz(volume, Sion)
            end
            scale = target / total
            nH, Sion = nH .* scale, Sion .* scale
            n0 *= scale
        end
        nH, Sion
    finally
        rm(config; force=true)
    end

    if par.debrief
        peak_cp = argmax(Sion_cp)
        @info "KN1D_lite" (
            ne_sep=ne_kn1d[1], Te_sep_eV=Te_kn1d[1], Ti_sep_eV=Ti_kn1d[1],
            normalization=par.normalization, incident_n0=n0, neutral_energy_eV=par.neutral_energy_eV, mesh_size=par.mesh_size,
            peak_rho=rho[peak_cp], peak_Sion=Sion_cp[peak_cp], total_Sion=IMAS.trapz(volume, Sion_cp)
        )
    end

    neut = resize!(cp1d.neutral, "ion_index" => 1)
    neut.density = nH_cp
    source = resize!(dd.core_sources.source, :gas_puff, "identifier.name" => "gas"; wipe=false)
    IMAS.new_source(
        source,
        source.identifier.index,
        "gas",
        cp1d.grid.rho_tor_norm,
        cp1d.grid.volume,
        cp1d.grid.area;
        electrons_particles=Sion_cp
    )

    # split the electron source evenly over the thermal hydrogenic ions
    hydrogenic_ion_list = [ion for ion in cp1d.ion if IMAS.is_hydrogenic(ion) && !ismissing(ion, :density_thermal) && sum(ion.density_thermal) > 0.0]
    isempty(hydrogenic_ion_list) && return actor
    cs1d = source.profiles_1d[]
    resize!(cs1d.ion, length(hydrogenic_ion_list))
    for (cs1d_ion, ion) in zip(cs1d.ion, hydrogenic_ion_list)
        cs1d_ion.label = ion.label
        fill!(cs1d_ion.element, ion.element)
        cs1d_ion.particles = cs1d.electrons.particles ./ length(hydrogenic_ion_list)
        cs1d_ion.particles_inside = cs1d.electrons.particles_inside ./ length(hydrogenic_ion_list)
    end
    return actor
end
