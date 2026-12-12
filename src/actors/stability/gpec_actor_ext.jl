#= ========= =#
#  ActorGPEC  #
#= ========= =#
import GeneralizedPerturbedEquilibrium as GPEC

function gpec_step!(actor::ActorGPEC)
    dd = actor.dd
    par = actor.par

    equil = GPEC.PlasmaEquilibrium(dd; jac_type=par.jac_type, psilow=par.psilow, psihigh=par.psihigh,
        mpsi=par.mpsi, mtheta=par.mtheta, imas_cocos=par.imas_cocos)

    wall = par.wall_shape == "nowall" ? nothing : GPEC.Vacuum.ConformalWall(; standoff_fraction=par.wall_a)
    actor.ffs = GPEC.solve(equil, GPEC.Riccati(); nn=par.nn_low:par.nn_high, wall, vac_flag=par.vac_flag,
        dW_edge_scan_start=par.psiedge, qlow=par.qlow, verbose=par.verbose)

    if par.local_stability_flag
        actor.local_stability = GPEC.solve(GPEC.LocalStabilityProblem(actor.ffs.equil; alpha_boundary_scan=false), GPEC.Ballooning(); verbose=par.verbose)
    end

    GPEC.write_imas(dd, (; ffs=actor.ffs))

    return actor
end
