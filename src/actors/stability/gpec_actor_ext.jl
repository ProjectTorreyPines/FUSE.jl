#= ========= =#
#  ActorGPEC  #
#= ========= =#
import GeneralizedPerturbedEquilibrium as GPEC
import FUSE: Logging, LoggingExtras

"""
    gpec_solve(actor::ActorGPEC)

Runs GPEC's force-free-states stage on `dd.equilibrium.time_slice[]` and returns its `ForceFreeStatesResult`
"""
function gpec_solve(actor::ActorGPEC)
    dd = actor.dd
    par = actor.par

    # GPEC reports its progress with @info: show it only when verbose
    logger = par.verbose ? Logging.current_logger() : LoggingExtras.MinLevelLogger(Logging.current_logger(), Logging.Warn)
    return Logging.with_logger(logger) do
        equil = GPEC.PlasmaEquilibrium(dd; jac_type=string(par.jac_type), par.psilow, par.psihigh, par.mpsi, par.mtheta)

        wall = par.wall == :nowall ? nothing : GPEC.Vacuum.ConformalWall(; standoff_fraction=par.wall_standoff_fraction)
        problem = GPEC.ForceBalanceProblem(equil; nn=par.nn_low:par.nn_high, wall, vac_flag=true, par.qlow,
            par.delta_mlow, par.delta_mhigh, par.dW_edge_scan_start, par.truncate_at_dW_peak)

        integrator = par.integrator == :forward ? GPEC.Forward() : GPEC.Riccati()
        return GPEC.solve(problem, integrator; par.verbose)
    end
end

"""
    gpec_local_stability(actor::ActorGPEC)

Local Mercier and ballooning stability of each flux surface of the equilibrium of the last GPEC run
"""
function gpec_local_stability(actor::ActorGPEC)
    par = actor.par
    logger = par.verbose ? Logging.current_logger() : LoggingExtras.MinLevelLogger(Logging.current_logger(), Logging.Warn)
    return Logging.with_logger(logger) do
        return GPEC.solve(GPEC.LocalStabilityProblem(actor.ffs.equil; alpha_boundary_scan=false), GPEC.Ballooning(); par.verbose)
    end
end

"""
    least_stable_energies(ffs)

`n => δW` of the least-stable (minimum real part) free-boundary total energy for each toroidal mode number n
"""
function least_stable_energies(ffs)
    fb = ffs.free_boundary
    return [ffs.nlow + j => minimum(real, fb.et[fb.n_tor_idx.==j]) for j in 0:ffs.npert-1]
end
