#= ========= =#
#  ActorGPEC  #
#= ========= =#
import GeneralizedPerturbedEquilibrium as GPEC
import FUSE: Logging, LoggingExtras

"""
    gpec_solve(actor::ActorGPEC)

Runs GPEC's force-free-states stage on `dd.equilibrium.time_slice[]` once for each toroidal mode number n,
sharing one GPEC equilibrium, and returns the `ForceFreeStatesResult` of each n
"""
function gpec_solve(actor::ActorGPEC)
    dd = actor.dd
    par = actor.par

    # GPEC reports its progress with @info: show it only when verbose
    logger = par.verbose ? Logging.current_logger() : LoggingExtras.MinLevelLogger(Logging.current_logger(), Logging.Warn)
    return Logging.with_logger(logger) do
        equil = GPEC.PlasmaEquilibrium(dd; jac_type=string(par.jac_type), par.psilow, par.psihigh, par.mpsi, par.mtheta)

        wall = par.wall == :nowall ? nothing : GPEC.Vacuum.ConformalWall(; standoff_fraction=par.wall_standoff_fraction)
        integrator = par.integrator == :forward ? GPEC.Forward() : GPEC.Riccati()

        # one solve per n: GPEC applies its edge truncation (just outside the last rational surface of n)
        # and builds the Δ′ matrix only for a single n, and an axisymmetric equilibrium does not couple n
        return map(par.nn_low:par.nn_high) do n
            problem = GPEC.ForceBalanceProblem(equil; nn=n, wall, vac_flag=true, par.qlow,
                par.delta_mlow, par.delta_mhigh, par.dW_edge_scan_start, par.truncate_at_dW_peak)
            return GPEC.solve(problem, integrator; par.verbose)
        end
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
        return GPEC.solve(GPEC.LocalStabilityProblem(first(actor.ffs).equil; alpha_boundary_scan=false), GPEC.Ballooning(); par.verbose)
    end
end

"""
    least_stable_energies(ffs)

`n => δW` of the least-stable (minimum real part) free-boundary total energy, for the single-n result of each n
"""
function least_stable_energies(ffs)
    return [f.nlow => minimum(real, f.free_boundary.et) for f in ffs]
end
