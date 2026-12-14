using FUSE
using Test

#include("test_zmq_actor.jl")  # requires GSLite connection — disabled until GSLite integration is merged

@testset "fluxmatcher" begin
    ini, act = FUSE.case_parameters(:ITER; init_from=:scalars)
    dd = IMAS.dd()
    FUSE.init(dd, ini, act)
    act.ActorFluxMatcher.max_iterations = 2
    act.ActorFluxMatcher.evolve_pedestal = true

    act.ActorFluxMatcher.algorithm = :simple
    act.ActorTGLF.model = :TJLF
    FUSE.ActorFluxMatcher(dd, act)
    act.ActorFluxMatcher.algorithm = :anderson
    act.ActorTGLF.model = :TGLFNN
    FUSE.ActorFluxMatcher(dd, act)
    act.ActorFluxMatcher.algorithm = :default
    FUSE.ActorFluxMatcher(dd, act)
end

@testset "fluxmatcher main ion rotation reference" begin
    ini, act = FUSE.case_parameters(:ITER; init_from=:scalars)
    dd = IMAS.dd()
    FUSE.init(dd, ini, act)
    act.ActorFluxMatcher.max_iterations = 2
    act.ActorFluxMatcher.evolve_densities = :fixed
    act.ActorTGLF.model = :TGLFNN
    act.ActorFluxMatcher.rotation_reference = :main_ion
    cp1d = dd.core_profiles.profiles_1d[]
    eqt = dd.equilibrium.time_slice[]
    im = IMAS.main_ion_index(cp1d)

    # :fixed holds the main ion rotation; the ExB rotation follows the evolved pressure by radial force balance
    Ω_main = IMAS.sonic2ωtor(cp1d, cp1d.ion[im])
    act.ActorFluxMatcher.evolve_rotation = :fixed
    FUSE.ActorFluxMatcher(dd, act)
    @test IMAS.hasdata(cp1d.ion[im], :rotation_frequency_tor)
    @test cp1d.ion[im].rotation_frequency_tor ≈ Ω_main
    @test cp1d.rotation_frequency_tor_sonic ≈ IMAS.ωtor2sonic(cp1d; ind=im)

    # :flux_match evolves the main ion rotation, with species parallel flows and analytic poloidal flow
    act.ActorFluxMatcher.evolve_rotation = :flux_match
    act.ActorFluxMatcher.poloidal_flow = :analytic
    act.ActorTGLF.parallel_flow = :species
    FUSE.ActorFluxMatcher(dd, act)
    @test cp1d.rotation_frequency_tor_sonic ≈ IMAS.ωtor2sonic(cp1d; ind=im, poloidal_flow=:analytic, eqt)
    for ion in cp1d.ion
        @test ion.rotation_frequency_tor ≈ IMAS.sonic2ωtor(cp1d, ion; poloidal_flow=:analytic, eqt)
    end

    # time-dependent step: the ∂/∂t momentum term uses the same poloidal flow model as the ion rotations
    act.ActorFluxMatcher.Δt = 0.01
    FUSE.ActorFluxMatcher(dd, act)
    @test cp1d.rotation_frequency_tor_sonic ≈ IMAS.ωtor2sonic(cp1d; ind=im, poloidal_flow=:analytic, eqt)
end

@testset "fluxmatcher simple: step limit and restart file" begin
    ini, act = FUSE.case_parameters(:ITER; init_from=:scalars)
    dd0 = IMAS.dd()
    FUSE.init(dd0, ini, act)
    act.ActorTGLF.model = :TGLFNN
    act.ActorFluxMatcher.algorithm = :simple
    act.ActorFluxMatcher.evolve_pedestal = false
    act.ActorFluxMatcher.step_limit = 0.3
    act.ActorFluxMatcher.consistent_fast_pressure = true # the residual does not depend on the evaluations made before it
    mktempdir() do dir
        # 6 iterations in one run
        act.ActorFluxMatcher.restart_file = joinpath(dir, "one.json")
        act.ActorFluxMatcher.max_iterations = 6
        one = FUSE.ActorFluxMatcher(deepcopy(dd0), act)
        @test isfile(act.ActorFluxMatcher.restart_file)
        # the same iterations in two runs: the second continues from the file of the first, on the dd the first started from
        act.ActorFluxMatcher.restart_file = joinpath(dir, "two.json")
        act.ActorFluxMatcher.max_iterations = 3
        first = FUSE.ActorFluxMatcher(deepcopy(dd0), act)
        second = FUSE.ActorFluxMatcher(deepcopy(dd0), act)
        both = vcat(first.err_history, second.err_history)
        @test length(one.err_history) == 7
        @test length(both) == 8
        for k in eachindex(one.err_history)
            @test both[k] ≈ one.err_history[k] rtol = 1e-8
        end
        # no gradient moves by more than the limit in one iteration
        state = FUSE.flux_match_simple_load(act.ActorFluxMatcher.restart_file, second.par, length(second.z_solution))
        @test all(x -> 0.0 < x <= 0.3, state.limit)
        # a file written for other radii is refused
        act.ActorFluxMatcher.rho_transport = collect(act.ActorFluxMatcher.rho_transport)[1:end-1]
        @test_throws AssertionError FUSE.ActorFluxMatcher(deepcopy(dd0), act)
    end
end

@testset "neoclassical yanccnn" begin
    ini, act = FUSE.case_parameters(:ITER; init_from=:scalars)
    dd = IMAS.dd()
    FUSE.init(dd, ini, act)

    act.ActorNeoclassical.model = :yanccnn
    actor = FUSE.ActorNeoclassical(dd, act)
    model = dd.core_transport.model[:neoclassical]
    @test model.identifier.name == "Yancc-NN"
    m1d = model.profiles_1d[]
    nrho = length(actor.par.rho_transport)
    @test length(m1d.electrons.energy.flux) == nrho
    @test all(isfinite, m1d.electrons.energy.flux)
    @test all(isfinite, m1d.total_ion_energy.flux)
    @test all(isfinite, m1d.electrons.particles.flux)
    @test all(isfinite, m1d.momentum_tor.flux)
    # one particle flux per ion
    cp1d = dd.core_profiles.profiles_1d[]
    @test length(m1d.ion) == length(cp1d.ion)
    @test all(length(sol.PARTICLE_FLUX_i) == length(cp1d.ion) for sol in actor.flux_solutions)
    # the model of the dimensionless inputs alone gives other fluxes
    act.ActorNeoclassical.yanccnn_model = "yanccnn_mastu+nstx_flux_unitless"
    actor_unitless = FUSE.ActorNeoclassical(deepcopy(dd), act)
    @test all(isfinite(sol.ENERGY_FLUX_i) for sol in actor_unitless.flux_solutions)
    @test actor_unitless.flux_solutions[1].ENERGY_FLUX_i != actor.flux_solutions[1].ENERGY_FLUX_i
    act.ActorNeoclassical.yanccnn_model = "yanccnn_mastu+nstx_flux"

    # flux matching with both Jacobian methods
    act.ActorTGLF.model = :TGLFNN
    act.ActorFluxMatcher.max_iterations = 2
    act.ActorFluxMatcher.evolve_pedestal = false
    for (algorithm, jacobian_method) in ((:simple_dfsane, :finite_diff), (:simple_trust, :forward_ad))
        dd1 = deepcopy(dd)
        act.ActorFluxMatcher.algorithm = algorithm
        act.ActorFluxMatcher.jacobian_method = jacobian_method
        FUSE.ActorFluxMatcher(dd1, act)
        @test dd1.core_transport.model[:neoclassical].identifier.name == "Yancc-NN"
    end
end

@testset "Mars Actor CHEASE run" begin
    ini, act = FUSE.case_parameters(:D3D, :default)
    dd = IMAS.dd()
    FUSE.init(dd, ini, act)

    # control execution of CHEASE & MARS for testing purposes
    act.ActorMars.run_equilibrium = true
    act.ActorMars.run_MHD = false
    act.ActorMars.wall_type = :no_wall # Begin with NO wall
    #act.ActorMars.chease_exec = "/path/to/MarsQ_package/CheaseMerge/chease.x"
    #act.ActorMars.mars_exec = "/path/to/MarsQ_package/MarsQ/marsq.x"

    # Configure CHEASE parameters for testing
    chease_overrides = (NPSI=64, NVEXP=2, NCSCAL=4)

    # configure MARS parameters for testing
    mars_overrides = FUSE.MarsOverrides()
    mars_overrides.BASIC[:M1] = -10
    mars_overrides.BASIC[:NV] = 120 # moves the IW in from the original CHEASE location

    if !isfile(act.ActorMars.chease_exec)
        @test_skip "CHEASE executable not found at $(act.ActorMars.chease_exec). Skipping CHEASE & MARS test."
    else
        # The actor creates and manages its own run directory; keep it across the
        # chained runs below (restart / MHD-only depend on each other's files).
        act.ActorMars.clear_workdir = false

        @info "Test 1: Clean CHEASE equilibrium run"
        actor = FUSE.ActorMars(dd, act; chease_overrides)
        run_dir = actor.par.save_dir
        @testset "CHEASE output files" begin
            @test isfile(joinpath(run_dir, "EXPEQ"))
            @test isfile(joinpath(run_dir, "datain"))
        end

        @info "Test 2: CHEASE with resistive wall & higher beta"
        act.ActorMars.number_surfaces = 2
        act.ActorMars.wall_type = :limiter
        FUSE.ActorMars(dd, act; chease_overrides=(CFBAL=1.1,), save_dir=run_dir)

        @info "Test 3: CHEASE restart from existing equilibrium"
        act.ActorMars.restart_equilibrium = true
        FUSE.ActorMars(dd, act; chease_overrides=(NCSCAL=2,), save_dir=run_dir) # keep Ip fixed

        @info "Test 4: MARS MHD stability run"
        act.ActorMars.run_equilibrium = false # do NOT rerun CHEASE, just run MARS on the existing equilibrium
        act.ActorMars.run_MHD = true
        FUSE.ActorMars(dd, act; mars_overrides, save_dir=run_dir)

        @testset "MARS output files" begin
            @test isfile(joinpath(run_dir, "log_mars"))
            @test isfile(joinpath(run_dir, "RESULT.OUT"))
        end

        @testset "MARS outputs in dd.mhd_linear" begin
            mode = dd.mhd_linear.time_slice[].toroidal_mode[1]

            # growth rate & frequency (converted to SI in _finalize)
            @test mode.n_tor == -1
            @test isfinite(mode.growthrate)
            @test isfinite(mode.frequency)

            # displacement eigenfunction on the (s, m) grid
            ns = length(mode.plasma.grid.dim1)
            nm = length(mode.plasma.grid.dim2)
            @test size(mode.plasma.displacement_perpendicular.real) == (ns, nm)
            @test size(mode.plasma.displacement_perpendicular.imaginary) == (ns, nm)

            # Alfvén-time profile on the radial grid
            @test length(mode.plasma.tau_alfven) == ns
            @test all(mode.plasma.tau_alfven .> 0)

            # real-space R,Z geometry on the (s, χ) grid
            cs = mode.plasma.coordinate_system
            @test size(cs.r) == size(cs.z)
            @test size(cs.r, 1) == length(cs.grid.dim1)
            @test size(cs.r, 2) == length(cs.grid.dim2)

            # plot recipe for the mode structure works
            @test (FUSE.plot(dd.mhd_linear); true)
        end
    end
end
        

@testset "ActorTJLFEP" begin
    # End-to-end TGLF-EP -> ALPHA EP transport on an ITER dd:
    #   TJLFEP.runTHD finds the critical EP density/pressure gradients (the scan's last
    #   point is the separatrix ir=NR (rho~1), where a singular TGLF Hermite matrix now
    #   degrades gracefully to "stable" instead of erroring), ALPHA.run_alpha integrates
    #   them into the EP profiles/flux, and _finalize writes the fast-ion population to
    #   core_profiles and the EP flux to core_transport.
    # Kept small (ngrid=51, SCAN_N=2, N_BASIS=2, :marginal solver) for a fast, robust
    # integration test. The TGLF-EP eigenvalue solve itself is also covered by TJLFEP's
    # own nb6 regression.
    ini, act = FUSE.case_parameters(:ITER; init_from=:ods)
    ini.core_profiles.ngrid = 51
    dd = IMAS.dd()
    FUSE.init(dd, ini, act)

    is_ep = 3
    act.ActorTJLFEP.is_ep = is_ep
    act.ActorTJLFEP.rho_scan = [0.41, 0.61]   # SCAN_N=2; INPUT_PROFILE_METHOD=2 makes the last point ir=NR (separatrix)
    act.ActorTJLFEP.n_basis = 2
    act.ActorTJLFEP.solver = :grid            # fast Fortran-equivalent path for this smoke test (actor default is now :ad)
    act.ActorTJLFEP.alpha_solver = :marginal

    actor = FUSE.ActorTJLFEP(dd, act)         # full pipeline: runTHD -> run_alpha -> finalize

    @testset "TGLF-EP stability metrics" begin
        @test length(actor.SFmin) == length(act.ActorTJLFEP.rho_scan)
        @test all(isfinite, actor.SFmin)
        @test all(actor.SFmin .> 0)
        @test actor.alpha !== nothing
        @test length(actor.rho_grid) == length(dd.core_profiles.profiles_1d[].grid.rho_tor_norm)
    end

    @testset "EP profiles in dd.core_profiles" begin
        cp1d = dd.core_profiles.profiles_1d[]
        ep_ion = cp1d.ion[is_ep]
        nfast = ep_ion.density_fast
        @test length(nfast) == length(cp1d.grid.rho_tor_norm)
        @test all(isfinite, nfast)
        @test all(nfast .>= 0.0)
        @test maximum(nfast) > 0.0
        pfast = ep_ion.pressure_fast_parallel .+ 2.0 .* ep_ion.pressure_fast_perpendicular
        @test all(isfinite, pfast)
        @test all(pfast .>= 0.0)
        @test maximum(pfast) > 0.0
    end

    @testset "EP flux in dd.core_transport" begin
        model = dd.core_transport.model[:anomalous]
        m1d = model.profiles_1d[]
        @test occursin("TJLFEP-ALPHA", model.identifier.name)
        @test length(m1d.ion) >= 1
        @test all(isfinite, m1d.ion[1].particles.flux)
        @test all(isfinite, m1d.ion[1].energy.flux)
    end
end

@testset "ActorEquilibrium vacuum slices" begin
    ini, act = FUSE.case_parameters(:D3D, :default)
    dd = IMAS.dd()
    FUSE.init(dd, ini, act)
    act.ActorEquilibrium.ip_from = :pulse_schedule
    act.ActorFRESCO.nR = 65
    act.ActorFRESCO.nZ = 65
    eq = dd.equilibrium
    nslices = length(eq.time_slice)

    # below the Ip threshold a vacuum-only slice is appended at dd.global_time
    dd.global_time += 0.1
    FUSE.ActorEquilibrium(dd, act; vacuum_ip_threshold=Inf)
    eqt = eq.time_slice[]
    @test length(eq.time_slice) == nslices + 1
    @test eqt.time == dd.global_time
    @test eqt.global_quantities.ip == 0.0
    @test size(eqt.profiles_2d[1].psi) == (65, 65)
    @test all(isfinite, eqt.profiles_2d[1].psi)
    @test length(eq.vacuum_toroidal_field.b0) == length(eq.time)
    @test eqt.global_quantities.vacuum_toroidal_field.b0 == IMAS.@ddtime(eq.vacuum_toroidal_field.b0)
    @test eqt.global_quantities.vacuum_toroidal_field.r0 == dd.pulse_schedule.tf.r0

    # above the threshold the regular solve runs on top of the previous vacuum-only slice
    dd.global_time += 0.1
    FUSE.ActorEquilibrium(dd, act; vacuum_ip_threshold=1.0)
    eqt = eq.time_slice[]
    @test length(eq.time_slice) == nslices + 2
    @test !ismissing(eqt.profiles_1d, :psi)
    @test length(eq.vacuum_toroidal_field.b0) == length(eq.time)

    # a vacuum slice has ip=0, so ip_from=:equilibrium would never leave vacuum mode
    act.ActorEquilibrium.ip_from = :equilibrium
    @test_throws AssertionError FUSE.ActorEquilibrium(dd, act; vacuum_ip_threshold=1e6)
end

@testset "ActorFRESCO holds the flux level across calls" begin
    ini, act = FUSE.case_parameters(:D3D, :default)
    dd = IMAS.dd()
    FUSE.init(dd, ini, act)
    act.ActorEquilibrium.model = :FRESCO
    act.ActorFRESCO.nR = 65
    act.ActorFRESCO.nZ = 65
    actor = FUSE.ActorEquilibrium(dd, act.ActorEquilibrium, act; ip_from=:core_profiles)

    # the first call takes the level from the psi_boundary it is handed (after ActorEquilibrium's prepare)
    FUSE.finalize(FUSE.step(actor))
    held = actor.eq_actor.ψbound
    @test held !== nothing && isfinite(held)

    # the coil fit leaves psi_boundary off its target, and the grids hand that level to the next call
    # (ActorStationaryPlasma and ActorDynamicPlasma refresh them between equilibrium calls)
    psib_out = dd.equilibrium.time_slice[].global_quantities.psi_boundary
    @test !isapprox(psib_out, held; rtol=1e-6)
    FUSE.latest_equilibrium_grids!(dd)
    @test dd.core_profiles.profiles_1d[].grid.psi[end] ≈ psib_out

    # the next call of the same actor still targets the held level, not the one the previous call left
    FUSE.finalize(FUSE.step(actor))
    @test actor.eq_actor.ψbound == held
    targets = [cp.target for cp in actor.eq_actor.canvas.flux_cps]
    @test !isempty(targets) && all(==(held), targets)
end

@testset "ActorEquilibrium advances the flux of the plasma boundary by the loop voltage" begin
    ohmic(dd) = [coil for coil in dd.pf_active.coil if IMAS.is_ohmic_coil(coil) && !FUSE.VacuumFields.is_active(coil)]
    function ohmic_flux(dd, pr, pz)
        coils = [FUSE.VacuumFields.MultiCoil(coil) for coil in ohmic(dd)]
        return sum(sum(FUSE.VacuumFields.ψ(coil, r, z) for coil in coils) for (r, z) in zip(pr, pz)) / length(pr)
    end
    for model in (:FRESCO, :TEQUILA)
        ini, act = FUSE.case_parameters(:D3D, :default)
        dd = IMAS.dd()
        FUSE.init(dd, ini, act)
        act.ActorEquilibrium.model = model
        act.ActorFRESCO.nR = 65
        act.ActorFRESCO.nZ = 65
        act.ActorEquilibrium.ψbound_from = :vloop_edge
        actor = FUSE.ActorEquilibrium(dd, act.ActorEquilibrium, act; ip_from=:core_profiles)

        # at one time the level is held
        FUSE.finalize(FUSE.step(actor))
        held = actor.eq_actor.ψbound
        FUSE.latest_equilibrium_grids!(dd)
        FUSE.finalize(FUSE.step(actor))
        @test actor.eq_actor.ψbound == held
        psib = dd.equilibrium.time_slice[].global_quantities.psi_boundary

        # a time step later it has moved by the loop voltage times the time step, and the ohmic coils supply that flux
        eqt = dd.equilibrium.time_slice[]
        Δψ = IMAS.vloop(dd.core_profiles.profiles_1d[], eqt; method=:edge) * 0.1
        pr, pz = copy(eqt.boundary.outline.r), copy(eqt.boundary.outline.z)
        ψohmic = ohmic_flux(dd, pr, pz)
        FUSE.latest_equilibrium_grids!(dd)
        dd.global_time += 0.1
        actor.par.ψbound_ohmic = true
        FUSE.finalize(FUSE.step(actor))
        @test !isempty(ohmic(dd))
        @test actor.eq_actor.ψbound ≈ held + Δψ rtol = 1e-12
        @test ohmic_flux(dd, pr, pz) - ψohmic ≈ Δψ rtol = 1e-10
        # the boundary of the free-boundary solution follows (to the coil fit's offset from its target)
        @test dd.equilibrium.time_slice[].global_quantities.psi_boundary - psib ≈ Δψ rtol = 1e-2
        if model == :FRESCO
            @test all(cp.target == actor.eq_actor.ψbound for cp in actor.eq_actor.canvas.flux_cps)
        end
    end
end

@testset "ActorCoreRadHeatFlux" begin
    ini, act = FUSE.case_parameters(:ITER; init_from=:scalars)
    dd = IMAS.dd()
    FUSE.init(dd, ini, act)

    with_wall = FUSE.ActorCoreRadHeatFlux(dd, act; N=20000).wall_heat_flux
    @test all(isfinite, with_wall.q_core_rad) && maximum(with_wall.q_core_rad) > 0.0

    # without the wall in the mesh: the same heat flux, at the points where the SOL field lines end
    sol_only = FUSE.ActorCoreRadHeatFlux(dd, act; N=20000, merge_wall=false).wall_heat_flux
    @test length(sol_only.r) < length(with_wall.r)
    @test length(sol_only.q_core_rad) == length(sol_only.r) == length(sol_only.s)
    index = [findfirst(k -> with_wall.r[k] == r && with_wall.z[k] == z, eachindex(with_wall.r)) for (r, z) in zip(sol_only.r, sol_only.z)]
    @test all(!isnothing, index)
    @test sol_only.q_core_rad == with_wall.q_core_rad[index]
end
