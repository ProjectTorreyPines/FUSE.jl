import NeoclassicalTransport
import GACODE

#= ================= =#
#  ActorNeoclassical  #
#= ================= =#
@actor_parameters_struct ActorNeoclassical{T} begin
    model::Switch{Symbol} = Switch{Symbol}([:changhinton, :neo, :hirshmansigmar, :yancc, :yanccnn], "-", "Neoclassical model to run"; default=:hirshmansigmar)
    rho_transport::Entry{AbstractVector{T}} = Entry{AbstractVector{T}}("-", "rho_tor_norm values to compute neoclassical fluxes on"; default=0.25:0.1:0.85)
    yancc_nx::Entry{Int} = Entry{Int}("-", "Number of speed grid points of the :yancc model"; default=6)
    yancc_nalpha::Entry{Int} = Entry{Int}("-", "Number of pitch angle grid points of the :yancc model"; default=65)
    yancc_ntheta::Entry{Int} = Entry{Int}("-", "Number of poloidal grid points of the :yancc model"; default=41)
    yancc_rtol::Entry{Float64} = Entry{Float64}("-", "Tolerance of the iterative solve of the :yancc model"; default=1e-8)
    yanccnn_model::Entry{String} = Entry{String}("-", "Name of the flux surrogate of the :yanccnn model (see NeoclassicalTransport.yanccnn_models())"; default="yanccnn_mastu+nstx_flux")
    warn_nn_train_bounds::Entry{Bool} = Entry{Bool}("-", "Warn when the inputs of the :yanccnn model are outside the range of its training set"; default=false)
end

mutable struct ActorNeoclassical{D,P} <: SingleAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorNeoclassical{P}}
    input_neos::Vector{<:NeoclassicalTransport.InputNEO}
    flux_solutions::Vector{GACODE.FluxSolution{D}}
    equilibrium_geometry::Union{NeoclassicalTransport.EquilibriumGeometry,Missing}
    yancc_geometry::Union{NeoclassicalTransport.YanccGeometry,Missing}
    yancc_caches::Vector{NeoclassicalTransport.YanccCache}
end

"""
    ActorNeoclassical(dd::IMAS.DD, act::ParametersAllActors; kw...)

Evaluates neoclassical (collisional) transport fluxes using established theoretical models.

Supported neoclassical models:
- `:changhinton`: Chang-Hinton model for ion heat transport in the banana/plateau regime
- `:neo`: Full drift-kinetic NEO code for comprehensive neoclassical transport including 
  bootstrap current, providing electron/ion energy, particle, and momentum fluxes
- `:hirshmansigmar`: Hirshman-Sigmar analytical model for comprehensive neoclassical transport
  in various collisionality regimes
- `:yancc`: Drift-kinetic equation with the linearized Fokker-Planck collision operator solved by
  Yancc.jl, the Julia port of yancc (R. Conlin and M. Landreman, Plasma Phys. Control. Fusion 68
  (2026) 115001), providing electron/ion energy and particle fluxes
- `:yanccnn`: Neural-network surrogate of the drift-kinetic solution, providing electron/ion energy,
  particle, and momentum fluxes within the range of its training set

The models account for collisional effects, magnetic geometry, and trapped particle physics
to calculate transport coefficients. Results are stored in `dd.core_transport.model[:neoclassical]`
and include contributions to bootstrap current, thermal transport, and particle transport.
"""
function ActorNeoclassical(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorNeoclassical(dd, act.ActorNeoclassical; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function ActorNeoclassical(dd::IMAS.DD{D}, par::FUSEparameters__ActorNeoclassical{P}; kw...) where {D<:Real,P<:Real}
    logging_actor_init(ActorNeoclassical)
    par = OverrideParameters(par; kw...)
    return ActorNeoclassical(dd, par, NeoclassicalTransport.InputNEO[], GACODE.FluxSolution{D}[], missing, missing, NeoclassicalTransport.YanccCache[])
end

"""
    _step(actor::ActorNeoclassical)

Runs the selected neoclassical transport model to evaluate collisional fluxes on radial grid points.

For Chang-Hinton: Calculates ion heat transport using local parameters.
For NEO: Creates InputNEO structures and runs the NEO code in parallel for each grid point.
For Hirshman-Sigmar: Uses cached equilibrium geometry and evaluates the analytical model
with local plasma parameters, providing comprehensive neoclassical transport coefficients.
For Yancc: Uses cached Miller flux surfaces and solves the drift-kinetic equation at each grid point,
starting from the solution and the preconditioner of the previous step.
For Yancc-NN: Creates InputNEO structures and evaluates the surrogate at each grid point.
"""
function _step(actor::ActorNeoclassical)
    par = actor.par
    dd = actor.dd

    eqt = dd.equilibrium.time_slice[]
    cp1d = dd.core_profiles.profiles_1d[]
    rho_cp = cp1d.grid.rho_tor_norm

    if par.model == :changhinton
        actor.flux_solutions = [NeoclassicalTransport.changhinton(eqt, cp1d, rho, 1) for rho in par.rho_transport]

    elseif par.model == :neo
        gridpoint_cps = [argmin_abs(rho_cp, rho) for rho in par.rho_transport]
        actor.input_neos = [NeoclassicalTransport.InputNEO(eqt, cp1d, i) for (idx, i) in enumerate(gridpoint_cps)]
        actor.flux_solutions = asyncmap(input_neo -> NeoclassicalTransport.run_neo(input_neo), actor.input_neos)

    elseif par.model == :hirshmansigmar
        gridpoint_cps = [argmin_abs(rho_cp, rho) for rho in par.rho_transport]
        if ismissing(actor.equilibrium_geometry) || actor.equilibrium_geometry.time != eqt.time
            actor.equilibrium_geometry = NeoclassicalTransport.get_equilibrium_geometry(eqt, cp1d)#, gridpoint_cps)
        end
        parameter_matrices = NeoclassicalTransport.get_plasma_profiles(eqt, cp1d)
        rho_s = GACODE.rho_s(cp1d, eqt)
        rmin = GACODE.r_min_core_profiles(eqt.profiles_1d, cp1d.grid.rho_tor_norm)
        actor.flux_solutions = map(gridpoint_cp -> NeoclassicalTransport.hirshmansigmar(gridpoint_cp, eqt, cp1d, parameter_matrices, actor.equilibrium_geometry; rho_s, rmin), gridpoint_cps)

    elseif par.model == :yancc
        gridpoint_cps = [argmin_abs(rho_cp, rho) for rho in par.rho_transport]
        geometry = actor.yancc_geometry
        if ismissing(geometry) || geometry.time != eqt.time || geometry.gridpoints != gridpoint_cps || geometry.fields[1].ntheta != par.yancc_ntheta
            geometry = actor.yancc_geometry = NeoclassicalTransport.get_yancc_geometry(eqt, cp1d, gridpoint_cps; ntheta=par.yancc_ntheta)
            actor.yancc_caches = [NeoclassicalTransport.YanccCache() for _ in gridpoint_cps]
        end
        rho_s = GACODE.rho_s(cp1d, eqt)
        rmin = GACODE.r_min_core_profiles(eqt.profiles_1d, cp1d.grid.rho_tor_norm)
        flux_solutions = Vector{eltype(actor.flux_solutions)}(undef, length(gridpoint_cps))
        Threads.@threads for k in eachindex(gridpoint_cps)
            flux_solutions[k] = NeoclassicalTransport.yancc(gridpoint_cps[k], eqt, cp1d, geometry.fields[k];
                geometry.a, nx=par.yancc_nx, nalpha=par.yancc_nalpha, rtol=par.yancc_rtol, cache=actor.yancc_caches[k], rho_s, rmin)
        end
        actor.flux_solutions = flux_solutions

    elseif par.model == :yanccnn
        gridpoint_cps = [argmin_abs(rho_cp, rho) for rho in par.rho_transport]
        actor.input_neos = [NeoclassicalTransport.InputNEO(eqt, cp1d, i) for i in gridpoint_cps]
        actor.flux_solutions = yanccnn_flux_solutions(actor.input_neos, cp1d, gridpoint_cps; model=par.yanccnn_model, par.warn_nn_train_bounds)
    end

    return actor
end

"""
    yanccnn_flux_solutions(input_neos::AbstractVector{<:NeoclassicalTransport.InputNEO}, cp1d::IMAS.core_profiles__profiles_1d, gridpoint_cps::AbstractVector{Int}; model::String, warn_nn_train_bounds::Bool)

Yancc-NN fluxes at every radius (one batched evaluation of the surrogate) with one particle flux for each ion
of `cp1d`. The electron density and temperature of `cp1d` at each radius are inputs of the surrogate, next to
the dimensionless ones of the `InputNEO` (models with a name ending in `_unitless` use the latter alone). The surrogate has a bulk ion and one lumped impurity: the bulk flux is shared among the hydrogenic
ions and the impurity flux among the impurities, both in proportion to the thermal densities (which keeps the
charge flux of the lumped species).
"""
function yanccnn_flux_solutions(input_neos::AbstractVector{<:NeoclassicalTransport.InputNEO}, cp1d::IMAS.core_profiles__profiles_1d, gridpoint_cps::AbstractVector{Int}; model::String, warn_nn_train_bounds::Bool)
    ne = cp1d.electrons.density[gridpoint_cps]
    Te = cp1d.electrons.temperature[gridpoint_cps]
    sols = NeoclassicalTransport.run_yanccnn(input_neos; ne, Te, model, warn_nn_train_bounds)
    hydrogenic = [ion.element[1].z_n == 1.0 for ion in cp1d.ion]
    return map(sols, gridpoint_cps) do sol, gridpoint_cp
        dens = [ion.density_thermal[gridpoint_cp] for ion in cp1d.ion]
        n_bulk = sum(dens[hydrogenic])
        n_imp = sum(dens[.!hydrogenic])
        ion_particle_flux = [hydrogenic[k] ? sol.PARTICLE_FLUX_i[1] * dens[k] / n_bulk : sol.PARTICLE_FLUX_i[2] * dens[k] / n_imp for k in eachindex(dens)]
        GACODE.FluxSolution(sol.ENERGY_FLUX_e, sol.ENERGY_FLUX_i, sol.PARTICLE_FLUX_e, ion_particle_flux, sol.STRESS_TOR_i)
    end
end

"""
    _finalize(actor::ActorNeoclassical)

Writes neoclassical transport fluxes to `dd.core_transport.model[:neoclassical]`.

Sets the model identifier based on the selected model (Chang-Hinton, NEO, Hirshman-Sigmar, Yancc or Yancc-NN)
and converts flux results from GACODE format to IMAS format. The number and type of fluxes 
written depend on the model: Chang-Hinton provides only ion energy flux, NEO and Yancc-NN provide
electron/ion energy, particle, and momentum fluxes, Hirshman-Sigmar and Yancc provide
electron/ion energy and particle fluxes.
"""
function _finalize(actor::ActorNeoclassical)
    par = actor.par
    dd = actor.dd

    cp1d = dd.core_profiles.profiles_1d[]
    eqt = dd.equilibrium.time_slice[]

    model = resize!(dd.core_transport.model, :neoclassical; wipe=false)
    m1d = resize!(model.profiles_1d)
    m1d.grid_flux.rho_tor_norm = par.rho_transport

    if par.model == :changhinton
        model.identifier.name = "Chang-Hinton"
        GACODE.flux_gacode_to_imas((:ion_energy_flux,), actor.flux_solutions, m1d, eqt, cp1d)

    elseif par.model == :neo
        model.identifier.name = "NEO"
        # NEO momentum flux is along the GACODE (clockwise) toroidal angle
        GACODE.flux_gacode_to_imas((:electron_energy_flux, :ion_energy_flux, :electron_particle_flux, :ion_particle_flux, :momentum_flux), actor.flux_solutions, m1d, eqt, cp1d; momentum_convention=:neo)

    elseif par.model == :hirshmansigmar
        model.identifier.name = "Hirshman-Sigmar"
        GACODE.flux_gacode_to_imas((:electron_energy_flux, :ion_energy_flux, :electron_particle_flux, :ion_particle_flux), actor.flux_solutions, m1d, eqt, cp1d)

    elseif par.model == :yancc
        model.identifier.name = "Yancc"
        GACODE.flux_gacode_to_imas((:electron_energy_flux, :ion_energy_flux, :electron_particle_flux, :ion_particle_flux), actor.flux_solutions, m1d, eqt, cp1d)

    elseif par.model == :yanccnn
        model.identifier.name = "Yancc-NN"
        # Yancc-NN follows NEO: momentum flux along the GACODE (clockwise) toroidal angle
        GACODE.flux_gacode_to_imas((:electron_energy_flux, :ion_energy_flux, :electron_particle_flux, :ion_particle_flux, :momentum_flux), actor.flux_solutions, m1d, eqt, cp1d; momentum_convention=:neo)
    end

    return actor
end
