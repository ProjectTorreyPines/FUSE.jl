import TEQUILA

#= =========== =#
#  ActorTEQUILA  #
#= =========== =#
@actor_parameters_struct ActorTEQUILA{T} begin
    #== actor parameters ==#
    free_boundary::Entry{Bool} = Entry{Bool}("-", "Convert fixed boundary equilibrium to free boundary one"; default=true)
    solver::Switch{Symbol} = Switch{Symbol}([:picard, :veq], "-", "Fixed-boundary solver: Picard iteration or VEQ direct solve"; default=:veq)
    number_of_radial_grid_points::Entry{Int} = Entry{Int}("-", "Number of TEQUILA radial grid points"; default=31)
    number_of_fourier_modes::Entry{Int} = Entry{Int}("-", "Number of modes for Fourier decomposition"; default=8)
    number_of_MXH_harmonics::Entry{Int} = Entry{Int}("-", "Number of Fourier harmonics in MXH representation of flux surfaces"; default=4)
    number_of_iterations::Entry{Int} = Entry{Int}("-", "Number of TEQUILA iterations"; default=1000)
    relax::Entry{Float64} = Entry{Float64}("-", "Relaxation on the Picard iterations"; default=0.25, check=x -> @assert 0.0 <= x <= 1.0 "must be: 0.0 <= relax <= 1.0")
    tolerance::Entry{Float64} = Entry{Float64}("-", "Tolerance for terminating iterations"; default=1e-4)
    fixed_grid::Switch{Symbol} = Switch{Symbol}([:poloidal, :toroidal], "-", "Fix P and Jt on this rho grid"; default=:toroidal)
    R::Entry{Vector{Float64}} = Entry{Vector{Float64}}("m", "Psi R axis")
    Z::Entry{Vector{Float64}} = Entry{Vector{Float64}}("m", "Psi Z axis")
    nψ_grid::Entry{Int} = Entry{Int}("m", "Number of psi grid points"; default=129)
    #== display and debugging parameters ==#
    do_plot::Entry{Bool} = act_common_parameters(; do_plot=false)
    debug::Entry{Bool} = Entry{Bool}("-", "Print debug information withing TEQUILA solve"; default=false)
end

mutable struct ActorTEQUILA{D,P} <: CompoundAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorTEQUILA{P}}
    act::ParametersAllActors{P}
    shot::Union{Nothing,TEQUILA.Shot}
    ψbound::Union{Nothing,D}
    ψbound_time::Float64
    old_boundary_outline_r::Vector{D}
    old_boundary_outline_z::Vector{D}
end

"""
    ActorTEQUILA(dd::IMAS.DD, act::ParametersAllActors; kw...)

Solves tokamak MHD equilibria using the TEQUILA fixed-boundary equilibrium solver with MXH flux surface representation.

TEQUILA is a fixed-boundary equilibrium solver that uses cubic-Hermite finite elements in the radial direction,
Fourier modes in the poloidal angle, and a Miller extended harmonic (MXH) flux-surface parametrization [Arbon 2021].
MXH provides an efficient representation of flux surfaces.

Key features:
- **MXH flux surface parametrization**: Spectral representation using R₀(ρ), Z₀(ρ), ε(ρ), κ(ρ) and Fourier harmonics
- **Free-boundary conversion**: Solves with external coil currents and control constraints via VacuumFields.jl
- **Adaptive grid refinement**: Efficient spectral convergence with configurable Fourier mode resolution
- **Control integration**: Supports X-point, strike-point, and magnetic axis control with poloidal field coils
- **Profile flexibility**: Accepts pressure and current profiles on either poloidal or toroidal flux coordinates

Solver workflow:
1. **Fixed-boundary solve**: Initial equilibrium with specified plasma boundary using TEQUILA core
2. **Free-boundary conversion**: Couples plasma equilibrium with external coil system via Green's functions
3. **Control optimization**: Adjusts coil currents to satisfy geometric and flux control targets
4. **Grid mapping**: Converts spectral solution to rectangular R-Z grids for analysis

Solver options:
- **:veq** (default): VEQ direct solve (arXiv:2606.11821); the only solver that propagates derivatives of a Dual-typed `dd`
- **:picard**: TEQUILA's Picard iteration on the Ψ finite-element/Fourier representation

Grid options:
- **Profile grids**: :poloidal (√ψ_norm) or :toroidal (ρ_tor_norm) flux coordinate systems
- **Spatial resolution**: Configurable radial points (31 default) and Fourier modes (8 default)  
- **Rectangular grid**: Automatic sizing based on plasma geometry plus divertor margins

!!! note

    Reads pressure/current profiles from `dd.equilibrium.profiles_1d`, boundary shape from 
    `dd.pulse_schedule.position_control`, and PF coil setup from `dd.pf_active`. 
    Updates `dd.equilibrium` with solved equilibrium and coil currents.
"""
function ActorTEQUILA(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorTEQUILA(dd, act.ActorTEQUILA, act; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function ActorTEQUILA(dd::IMAS.DD{D}, par::FUSEparameters__ActorTEQUILA{P}, act::ParametersAllActors{P}; kw...) where {D<:Real,P<:Real}
    logging_actor_init(ActorTEQUILA)
    par = OverrideParameters(par; kw...)
    if D <: ForwardDiff.Dual && par.solver !== :veq
        throw(ArgumentError("ActorTEQUILA with a Dual-typed dd requires ActorTEQUILA.solver = :veq (the Picard solver does not propagate derivatives)"))
    end
    return ActorTEQUILA(dd, par, act, nothing, nothing, NaN, D[], D[])
end

"""
    assert_tequila_shot_valid(shot::TEQUILA.Shot)

Fail fast on an invalid TEQUILA solution: an unconverged solve can return
without throwing (e.g. with TEQUILA versions whose VEQ inner Newton only warns
when its residual stalls, as long as the surfaces remain nested) yet carry an
invalid ψ.
Such an equilibrium only blows up much later — flux-surface tracing of the bad
ψ map yields degenerate surfaces that fail in unrelated downstream physics
(e.g. Sauter bootstrap) — so validate here, where the failure can still be
attributed to the solve and handled.

The nodal ψ being monotonic is not sufficient. When the VEQ Newton stalls it
leaves the solution vector partially converged: the nodal ψ values can look
fine (and TEQUILA's own nested-writeback check pass) while the
Hermite-derivative DOFs make the interpolant overshoot between radial nodes
and the poloidal-harmonic DOFs make ψ vary along a surface. Flux-surface
tracing then finds no midplane crossing for near-axis ψ levels
(`r_outboard == r_inboard`) and non-monotonic crossings at mid radius — the
KDEMO CI failure — so the check samples the interpolated ψ map itself, the
same field tracing sees.
"""
function assert_tequila_shot_valid(shot::TEQUILA.Shot)
    # the checks only look at values (dual point evaluations are much more expensive)
    eltype(shot.surfaces) <: ForwardDiff.Dual && return assert_tequila_shot_valid(TEQUILA.value_shot(shot))
    ψnodal = @views shot.C[2:2:end, 1] # nodal ψ on the shot radial grid (as read by _finalize)
    all(isfinite, ψnodal) || error("TEQUILA solve returned non-finite ψ")
    ψa, ψb = ψnodal[1], ψnodal[end]
    span = abs(ψb - ψa)
    span > 0.0 || error("TEQUILA solve returned zero ψ span: the equilibrium solve did not converge")
    sgn = sign(ψb - ψa)
    all(x -> sign(x) == sgn, diff(ψnodal)) || error("TEQUILA solve returned non-monotonic ψ(ρ): the equilibrium solve did not converge")

    a = @views shot.surfaces[1, :] .* shot.surfaces[3, :] # minor radius R0 * ϵ of each surface
    all(>(0.0), diff(a)) || error("TEQUILA solve returned non-nested flux surfaces: the equilibrium solve did not converge")

    # ψ map consistency along rays from the axis to the boundary: unconverged
    # Hermite-derivative DOFs make the interpolant overshoot between radial nodes,
    # so ψ dips below/above the nodal axis value or reverses at mid radius, and
    # the affected ψ contour levels trace with no or multiple midplane crossings
    RA, ZA = shot.R0fe(0.0), shot.Z0fe(0.0)
    ψax = shot(RA, ZA; extrapolate=true)
    abs(ψax - ψa) <= 0.01 * span || error("TEQUILA ψ map disagrees with nodal ψ at the axis (Δψ = $(abs(ψax - ψa)) vs span = $span): the equilibrium solve did not converge")
    bnd = IMAS.MXH(shot.surfaces[:, end])
    for θ in (0.0, 0.5π, π, 1.5π)
        Rb, Zb = bnd(θ)
        ψprev = ψax
        ψray = ψax
        for t in range(0.0, 1.0, 65)[2:end]
            ψray = shot(RA + t * (Rb - RA), ZA + t * (Zb - ZA); extrapolate=true)
            # tolerance well below the ~1% ψ contour spacing that tracing resolves,
            # but robust to roundoff in the ψ'≈0 region near the axis
            sgn * (ψray - ψprev) >= -1e-4 * span ||
                error("TEQUILA ψ map is non-monotonic along the ray θ=$θ: the equilibrium solve did not converge")
            ψprev = ψray
        end
        abs(ψray - ψb) <= 0.01 * span ||
            error("TEQUILA ψ map disagrees with the boundary ψ at θ=$θ (Δψ = $(abs(ψray - ψb)) vs span = $span): the equilibrium solve did not converge")
    end

    # ψ must be (approximately) constant on each flux surface: unconverged
    # poloidal-harmonic DOFs make ψ vary along a surface, so the surface
    # parametrization no longer agrees with the ψ contours that tracing follows;
    # sin components vanish on every compass ray above, so rays cannot see this
    N = size(shot.surfaces, 2)
    for k in unique(round.(Int, range(2, N, 8)))
        mxh = IMAS.MXH(@views shot.surfaces[:, k])
        ψmin = ψmax = shot(mxh(0.0)...; extrapolate=true)
        for θ in range(0.0, 2π, 17)[2:end-1]
            ψs = shot(mxh(θ)...; extrapolate=true)
            ψmin = min(ψmin, ψs)
            ψmax = max(ψmax, ψs)
        end
        ψmax - ψmin <= 0.02 * span ||
            error("TEQUILA ψ varies by $(ψmax - ψmin) (vs span = $span) on flux surface $k/$N: the equilibrium solve did not converge")
    end
    return nothing
end

"""
    _tequila_fe(rho, y)

TEQUILA finite-element profile of `y` sampled at `rho`. With duals the element
grid is the value of `rho` and the motion of the sample points is folded into
the partials of the samples, y(ρᵥ) = y − y′·(ρ − ρᵥ) to first order, so the
profile seen by TEQUILA is the same function of ρ.
"""
_tequila_fe(rho::AbstractVector{<:Real}, y::AbstractVector{<:Real}) = TEQUILA.FE(rho, y)
function _tequila_fe(rho::AbstractVector{<:ForwardDiff.Dual}, y::AbstractVector{<:Real})
    ρv = dual_values(rho)
    fe = TEQUILA.FE(ρv, y)
    dy = [TEQUILA.D(fe, x) for x in ρv]
    return TEQUILA.FE(ρv, y .- dy .* (rho .- ρv))
end

"""
    _step(actor::ActorTEQUILA)

Runs TEQUILA on the r_z boundary, equilibrium pressure and equilibrium j_tor
"""
function _step(actor::ActorTEQUILA)
    dd = actor.dd
    D = eltype(dd)
    par = actor.par
    eqt = dd.equilibrium.time_slice[]
    eqt1d = eqt.profiles_1d

    # The flux of the boundary starts at zero (the initial eqt1d.psi profile from prepare() can be nonsense) and is
    # advanced in time by ActorEquilibrium with the loop voltage (advance_ψbound!), which relates it to the flux
    # swing of the OH coils
    if actor.ψbound === nothing
        actor.ψbound = D(0.0)
        actor.ψbound_time = dd.global_time
    end

    Ip_target = eqt.global_quantities.ip
    if par.fixed_grid === :poloidal
        rho = IMAS.sqrt0.(eqt1d.psi_norm)
        rho[1] = D(0.0)
    elseif par.fixed_grid === :toroidal
        rho = eqt1d.rho_tor_norm
    end
    # don't allow current to change sign
    jt = D[sign(j) == sign(Ip_target) ? j : D(0.0) for j in eqt1d.j_tor]
    P = (_tequila_fe(rho, eqt1d.pressure), par.fixed_grid)
    Jt = (_tequila_fe(rho, jt), par.fixed_grid)
    Pbnd = eqt1d.pressure[end]

    Fbnd = eqt.global_quantities.vacuum_toroidal_field.b0 * eqt.global_quantities.vacuum_toroidal_field.r0

    # see if boundary has not changed
    same_boundary = false
    if actor.shot !== nothing
        if length(actor.old_boundary_outline_r) == length(eqt.boundary.outline.r)
            if (sum(abs.(actor.old_boundary_outline_r .- eqt.boundary.outline.r)) + sum(abs.(actor.old_boundary_outline_z .- eqt.boundary.outline.z))) /
               length(eqt.boundary.outline.r) < 1E-3
                same_boundary = true
            end
        end
    end

    # TEQUILA shot
    function fresh_boundary_shot()
        # the MXH fit is a Float64 least-squares fit: the boundary shape carries no derivatives
        if D <: ForwardDiff.Dual && any(x -> !iszero(ForwardDiff.partials(x)), [eqt.boundary.outline.r; eqt.boundary.outline.z])
            @warn "ActorTEQUILA: the plasma boundary carries derivatives, which TEQUILA drops (fixed boundary shape)" maxlog = 1
        end
        pr = dual_values(eqt.boundary.outline.r)
        pz = dual_values(eqt.boundary.outline.z)
        ab = sqrt((maximum(pr) - minimum(pr))^2 + (maximum(pz) - minimum(pz))^2) / 2.0
        pr, pz = limit_curvature(pr, pz, ab / 20.0)
        pr, pz = IMAS.resample_2d_path(pr, pz; n_points=2 * length(pr), method=:linear)
        mxh = IMAS.MXH(pr, pz, par.number_of_MXH_harmonics; spline=true)
        actor.old_boundary_outline_r = eqt.boundary.outline.r
        actor.old_boundary_outline_z = eqt.boundary.outline.z
        return TEQUILA.Shot(par.number_of_radial_grid_points, par.number_of_fourier_modes, mxh; P, Jt, Pbnd, Fbnd, Ip_target)
    end

    if actor.shot === nothing || !same_boundary
        actor.shot = fresh_boundary_shot()
        solve_function = TEQUILA.solve
        concentric_first = true
    else
        # reuse flux surface information if boundary has not changed
        actor.shot = TEQUILA.Shot(actor.shot; P, Jt, Pbnd, Fbnd, Ip_target)
        solve_function = TEQUILA.solve!
        concentric_first = false
    end

    # solve
    try
        if par.solver === :veq
            # VEQ direct solve: one small root-find instead of Picard iterations
            L = par.number_of_MXH_harmonics
            harmonic_counts = [m <= 4 ? (4, 4, 3, 3)[m] : 3 for m in 1:L]
            # radial collocation must oversample the largest Chebyshev count:
            # Nr ≲ psin_count gives an ill-conditioned projection (inner Newton
            # stalls at |r| ~ 1e-2 and the solution is invalid)
            psin_count = 13
            Nr = max(24, 2 * psin_count)
            veq_solve_valid = shot -> begin
                shot = TEQUILA.veq_solve!(shot;
                    h_count=5, v_count=5, kappa_count=8, c0_count=5, psin_count,
                    c_counts=harmonic_counts, s_counts=harmonic_counts,
                    Nr, Nt=32, outer_tol=par.tolerance, par.debug)
                assert_tequila_shot_valid(shot)
                shot
            end
            warm_start = !concentric_first # the shot reuses the previous solution
            veq_error = nothing
            try
                actor.shot = veq_solve_valid(actor.shot)
            catch e
                isa(e, InterruptException) && rethrow(e)
                # from a fresh shot the next fallback is Picard, which cannot carry derivatives
                warm_start || rethrow_if_dual(D, e)
                veq_error = e
            end
            if veq_error !== nothing && warm_start
                # The VEQ Newton occasionally stalls on marginal inputs (a warm-started
                # shot whose profiles moved a lot between iterations), while the same
                # solve from a fresh boundary shot converges. Retry VEQ cold first: unlike
                # the Picard fallback it also carries derivatives of a Dual-typed dd.
                @warn "ActorTEQUILA :veq solve from the previous shot failed; retrying :veq from a fresh boundary shot" veq_error
                try
                    actor.shot = veq_solve_valid(fresh_boundary_shot())
                    veq_error = nothing
                catch e
                    isa(e, InterruptException) && rethrow(e)
                    # the Picard fallback cannot carry derivatives
                    rethrow_if_dual(D, e)
                    veq_error = e
                end
            end
            if veq_error !== nothing
                # fall back to the Picard solver from a fresh boundary shot rather than failing the run
                @warn "ActorTEQUILA :veq solve failed; retrying with the :picard solver from a fresh boundary shot" veq_error
                actor.shot = fresh_boundary_shot()
                actor.shot = TEQUILA.solve(actor.shot, par.number_of_iterations; tol=par.tolerance, par.debug, par.relax, concentric_first=true)
                assert_tequila_shot_valid(actor.shot)
            end
        else
            actor.shot = solve_function(actor.shot, par.number_of_iterations; tol=par.tolerance, par.debug, par.relax, concentric_first)
            assert_tequila_shot_valid(actor.shot)
        end
    catch e
        if !(D <: ForwardDiff.Dual) # diagnostics plots are not meant for dual numbers
            plot(eqt.boundary.outline.r, eqt.boundary.outline.z; marker=:circle, aspect_ratio=:equal)
            display(plot!(IMAS.MXH(actor.shot.surfaces[:, end])))
            display(plot(rho, eqt1d.pressure; marker=:circle, xlabel="ρ", title="Pressure [Pa]"))
            display(plot(rho, eqt1d.j_tor; marker=:circle, xlabel="ρ", title="Jtor [A]"))
        end
        rethrow(e)
    end

    return actor
end

# finalize by converting TEQUILA shot to dd.equilibrium
function _finalize(actor::ActorTEQUILA{D,P}) where {D<:Real,P<:Real}
    shot = actor.shot
    dd = actor.dd
    par = actor.par
    act = actor.act
    ψbound = actor.ψbound

    eq = dd.equilibrium
    eqt = eq.time_slice[]
    eqt1d = eqt.profiles_1d

    R0 = shot.R0fe(1.0)
    Z0 = shot.Z0fe(1.0)
    eq.vacuum_toroidal_field.r0 = R0
    @ddtime(eq.vacuum_toroidal_field.b0 = shot.Fbnd / R0)
    eqt.boundary.geometric_axis.r = R0
    eqt.boundary.geometric_axis.z = Z0

    RA = shot.R0fe(0.0)
    ZA = shot.Z0fe(0.0)
    eqt.global_quantities.magnetic_axis.r = RA
    eqt.global_quantities.magnetic_axis.z = ZA

    R0 = shot.surfaces[1, end]
    Z0 = shot.surfaces[2, end]
    ϵ = shot.surfaces[3, end]
    κ = shot.surfaces[4, end]
    a = R0 * ϵ

    nψ_grid = par.nψ_grid

    psit = shot.C[2:2:end, 1]
    psia = psit[1]
    psib = psit[end]
    eqt1d.psi = range(psia, psib, nψ_grid)
    rhoi = TEQUILA.ρ.(Ref(shot), eqt1d.psi)
    eqt1d.pressure = MXHEquilibrium.pressure.(Ref(shot), eqt1d.psi)
    eqt1d.dpressure_dpsi = MXHEquilibrium.pressure_gradient.(Ref(shot), eqt1d.psi)
    eqt1d.f = shot.F.(rhoi)
    eqt1d.f_df_dpsi = TEQUILA.Fpol_dFpol_dψ.(Ref(shot), rhoi; shot.invR, shot.invR2)

    resize!(eqt.profiles_2d, 2)

    # MXH flux surface parametrization
    eq2d = eqt.profiles_2d[1]
    eq2d.grid.dim1 = shot.ρ
    MXH_modes = (size(shot.surfaces, 1) - 5) ÷ 2
    eq2d.grid.dim2 = vcat(@SVector[0.0, 0.0, 0.0, 0.0, 0.0], range(1, MXH_modes), .-range(1, MXH_modes))
    eq2d.grid_type.index = 57 # inverse_rhotor_mxh : Flux surface type with radial label sqrt[Phi/pi/B0] (dim1), Phi being toroidal flux, and MXH coefficients R0, Z0, ϵ, κ, c0, c[...], s[...] (dim2)
    eq2d.psi = collect(shot.surfaces')

    # maximum expected size of divertor regions based on ActorCXbuild settings
    divertor_size = max(act.ActorCXbuild.divertor_hfs_size_fraction, act.ActorCXbuild.divertor_lfs_size_fraction)

    # RZ
    if ismissing(par, :Z)
        Zdim = κ * (1.1 + divertor_size) * a
        nz_grid = nψ_grid
        Zgrid = range(Z0 - Zdim, Z0 + Zdim, nz_grid)
    else
        Zgrid = par.Z
        Zdim = abs(-(extrema(Zgrid)...)) / 2
        nz_grid = length(Zgrid)
    end

    if ismissing(par, :R)
        Rdim = (1.1 + divertor_size) * a # divertor_size% bigger than the plasma, but a no bigger than R0
        nr_grid = round(Int, nz_grid * Rdim / Zdim, RoundUp)
        Rgrid = range(R0 - min(Rdim, R0), R0 + Rdim, nr_grid)
    else
        Rgrid = par.R
        Rdim = abs(-(extrema(Rgrid)...)) / 2
        nr_grid = length(Rgrid)
    end

    eq2d = eqt.profiles_2d[2]
    eq2d.grid.dim1 = Rgrid
    eq2d.grid.dim2 = Zgrid
    eq2d.grid_type.index = 1
    eq2d.psi = fill(Inf, (length(eq2d.grid.dim1), length(eq2d.grid.dim2)))

    eqt.global_quantities.free_boundary = Int(par.free_boundary)
    if par.free_boundary
        # Boundary control points
        iso_cps = VacuumFields.boundary_iso_control_points(shot, 0.999; weight=act.ActorPFactive.boundary_weight)

        # Flux control points
        mag = VacuumFields.FluxControlPoint{D}(eqt.global_quantities.magnetic_axis.r, eqt.global_quantities.magnetic_axis.z, psia - psib + ψbound, 1.0)
        flux_cps = VacuumFields.FluxControlPoint{D}[mag]
        strike_weight = act.ActorPFactive.strike_points_weight / length(eqt.boundary.strike_point)
        strike_cps = [VacuumFields.FluxControlPoint{D}(strike_point.r, strike_point.z, ψbound, strike_weight) for strike_point in eqt.boundary.strike_point]
        append!(flux_cps, strike_cps)

        # Saddle control points
        saddle_weight = act.ActorPFactive.x_points_weight / length(eqt.boundary.x_point)
        saddle_cps = [VacuumFields.SaddleControlPoint{D}(x_point.r, x_point.z, saddle_weight) for x_point in eqt.boundary.x_point]
        push!(saddle_cps, VacuumFields.SaddleControlPoint{D}(eqt.global_quantities.magnetic_axis.r, eqt.global_quantities.magnetic_axis.z, act.ActorPFactive.x_points_weight))

        # Coils locations
        coils = VacuumFields.MultiCoils(dd.pf_active; active_only=true)
        # ohmic coils that are not fitted keep the current ActorEquilibrium advanced with the boundary flux
        fixed_coils = eltype(coils)[]
        if act.ActorEquilibrium.ψbound_ohmic
            fixed_coils = [VacuumFields.MultiCoil(coil) for coil in dd.pf_active.coil if IMAS.is_ohmic_coil(coil) && !VacuumFields.is_active(coil)]
        end

        # from fixed boundary to free boundary via VacuumFields
        # NOTE: VacuumFields' own `ψbound` is a constant added to the map that no current produces (it cancels in
        #       the coil fit when the flux targets carry it too). Here the coils supply the flux of the boundary:
        #       the targets are at ψbound and the map is the flux of the plasma and coil currents alone.
        psi_free_rz = VacuumFields.fixed2free(shot, coils, Rgrid, Zgrid; iso_cps, flux_cps, saddle_cps, ψbound=0.0, fixed_coils, λ_regularize=-1.0)
        if !isempty(fixed_coils)
            # fixed2free takes the fixed coils into account in the fit but leaves their flux out of the map
            for (i, r) in enumerate(Rgrid), (j, z) in enumerate(Zgrid)
                psi_free_rz[j, i] += sum(VacuumFields.ψ(coil, r, z) for coil in fixed_coils)
            end
        end
        eq2d.psi .= psi_free_rz'

        VacuumFields.update_currents!(dd.pf_active.coil, coils; active_only=true)

        # coil current limits are engineering data with no dependence on the differentiated inputs;
        # the material models are Float64-only, so a Dual dd skips them (as the FRESCO path does)
        D <: ForwardDiff.Dual || pf_current_limits(dd.pf_active, dd.build)
    else
        # to work with a closed boundary equilibrium for now we need
        # ψ outside of the CLFS to grow out until it touches the computation domain
        Threads.@threads for (i, r) in collect(enumerate(Rgrid))
            for (j, z) in enumerate(Zgrid)
                eq2d.psi[i, j] = shot(r, z; extrapolate=true) + ψbound
            end
        end
        eqt1d.psi .+= ψbound
    end

    return actor
end
