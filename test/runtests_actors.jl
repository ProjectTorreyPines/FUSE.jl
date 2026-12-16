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
    chease_overrides = (NPSI=64, NVEXP=2)
    act.ActorMars.current_scaling = :none   # NCSCAL is owned by current_scaling, not chease_overrides

    # configure MARS parameters for testing
    mars_overrides = FUSE.MarsOverrides()
    mars_overrides.BASIC[:M1] = -10
    mars_overrides.BASIC[:NV] = 120 # moves the IW in from the original CHEASE location

    if !isfile(act.ActorMars.chease_exec)
        @test_skip "CHEASE executable not found at $(act.ActorMars.chease_exec). Skipping CHEASE & MARS test."
    else
        # The actor creates and manages its own run directory; keep it across the
        # chained runs below (restart / MHD-only depend on each other's files).
        # (This is also the default now, but stated explicitly since the chaining needs it.)
        act.ActorMars.clear_workdir = false

        @info "Test 1: Clean CHEASE equilibrium run"
        actor = FUSE.ActorMars(dd, act; chease_overrides)
        run_dir = actor.par.save_dir
        @testset "CHEASE output files" begin
            @test isfile(joinpath(run_dir, "EXPEQ"))
            @test isfile(joinpath(run_dir, "datain"))
            # CHEASE writes NGA unconditionally; _finalize reads pressure/q back from it
            @test isfile(joinpath(run_dir, "NGA"))
        end

        @testset "dd.equilibrium updated from CHEASE (NGA)" begin
            eqt1d = dd.equilibrium.time_slice[].profiles_1d
            @test all(isfinite, eqt1d.pressure)
            @test all(isfinite, eqt1d.q)
            @test length(eqt1d.pressure) == length(eqt1d.psi_norm)
            @test length(eqt1d.q) == length(eqt1d.psi_norm)
        end

        @testset "chease_overrides guards" begin
            # CFBAL is owned by par.beta_fac, NCSCAL/CURRT by par.current_scaling, RELAX by
            # par.chease_relax; setting any of them via chease_overrides must be rejected rather
            # than silently competing.
            @test_throws ErrorException FUSE.ActorMars(dd, act; chease_overrides=(CFBAL=1.1,), save_dir=run_dir)
            @test_throws ErrorException FUSE.ActorMars(dd, act; chease_overrides=(NCSCAL=2,), save_dir=run_dir)
            @test_throws ErrorException FUSE.ActorMars(dd, act; chease_overrides=(CURRT=0.5,), save_dir=run_dir)
            @test_throws ErrorException FUSE.ActorMars(dd, act; chease_overrides=(RELAX=0.3,), save_dir=run_dir)
        end

        @info "Test 2: CHEASE with resistive wall & higher beta"
        act.ActorMars.num_surfaces = 2
        act.ActorMars.wall_type = :resistive_wall
        FUSE.ActorMars(dd, act; beta_fac=1.1, save_dir=run_dir)

        @info "Test 3: CHEASE restart from existing equilibrium"
        act.ActorMars.restart_equilibrium = true
        act.ActorMars.current_scaling = :fixed_ip # keep Ip fixed (NCSCAL=2 + CURRT derived from dd)
        FUSE.ActorMars(dd, act; save_dir=run_dir)

        @info "Test 4: MARS MHD stability run"
        act.ActorMars.run_equilibrium = false # do NOT rerun CHEASE, just run MARS on the existing equilibrium
        act.ActorMars.run_MHD = true
        FUSE.ActorMars(dd, act; mars_overrides, save_dir=run_dir)

        @testset "MARS output files" begin
            @test isfile(joinpath(run_dir, "log_mars"))
            @test isfile(joinpath(run_dir, "RESULT.OUT"))
        end

        @testset "MARS per-component convergence counters" begin
            # MARS reports NUMBER OF NON CONVERGED X / Y COMPONENTS after the inverse vector
            # iteration. Only X is escalated: MARS's own flag is `NONCON = NXDEV` (pams.f),
            # with the X+Y sum commented out, so a large Y is routine even in runs that
            # reproduce published results.
            nx, ny = FUSE.MARS.check_MARS_convergence(joinpath(run_dir, "log_mars"))
            @test nx isa Integer && nx >= 0
            @test ny isa Integer && ny >= 0
            # missing log must warn and return nothing, not throw
            @test FUSE.MARS.check_MARS_convergence(joinpath(run_dir, "no_such_log")) === nothing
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

            # Test 4 ran with run_equilibrium=false, i.e. MARS replayed an OUT*MAR this actor
            # did not produce, so CHEASE's poloidal angle (NER/NEGP) is unknowable. With the
            # default mars_coord=:normal (NCONVCS=0) MARS keeps that angle, so the grid_type is
            # left unset. (Under mars_coord=:transfer MARS re-meshes on its own geometric polar
            # angle and it would be 26 -- covered by the mars_grid_type unit tests below.)
            @test ismissing(mode.plasma.grid_type, :index)
        end

        @testset "grid_type follows CHEASE NER/NEGP (manual §2.3)" begin
            # J = C(psi)*R^NER*|grad psi|^NEGP fixes the poloidal angle: (2,0) is PEST/SFL,
            # (1,-1) is equal-arc and explicitly NOT a SFL system. Only the poloidal-angle half
            # of the DD identifier changes (radial label is sqrt(psi_norm) either way).
            nl = FUSE.CHEASE.CHEASEnamelist()                       # defaults: NER=1, NEGP=-1
            @test (nl.NER, nl.NEGP) == (1, -1)
            @test FUSE.mars_grid_type(nl, true) == (25, "inverse_rhopolnorm_equal_arc_fourier")

            nl_sfl = FUSE.CHEASE.CHEASEnamelist()
            nl_sfl.NER = 2
            nl_sfl.NEGP = 0
            @test FUSE.mars_grid_type(nl_sfl, true) == (24, "inverse_rhopolnorm_straight_field_line_fourier")

            nl_odd = FUSE.CHEASE.CHEASEnamelist()
            nl_odd.NER = 0
            nl_odd.NEGP = 0
            @test FUSE.mars_grid_type(nl_odd, true) === nothing     # no DD counterpart
            @test FUSE.mars_grid_type(nl, false) === nothing        # supplied OUT*MAR
        end

        @testset "mars_coord owns NCONVCS" begin
            # :transfer (NCONVCS=1) re-meshes on MARS's geometric angle (GEOMCS_PLASMA), so the
            # harmonics are polar-angle Fourier modes regardless of CHEASE NER/NEGP, and even
            # for a supplied OUT*MAR.
            @test FUSE.mars_nconvcs(:normal) == 0
            @test FUSE.mars_nconvcs(:transfer) == 1
            @test_throws ErrorException FUSE.mars_nconvcs(:bogus)
            nl = FUSE.CHEASE.CHEASEnamelist()
            @test FUSE.mars_grid_type(nl, true; mars_coord=:transfer) == (26, "inverse_rhopolnorm_polar_fourier")
            @test FUSE.mars_grid_type(nl, false; mars_coord=:transfer) == (26, "inverse_rhopolnorm_polar_fourier")
            @test FUSE.mars_grid_type(nl, true; mars_coord=:normal) == (25, "inverse_rhopolnorm_equal_arc_fourier")

            # NCONVCS must go through par.mars_coord, in whichever block it is put
            for block in (:NUMERIC, :BASIC)
                mo = FUSE.MarsOverrides()
                getfield(mo, block)[:NCONVCS] = 1
                @test_throws ErrorException FUSE.ActorMars(dd, act.ActorMars; mars_overrides=mo)   # constructor only, no run
            end
        end

        @testset "wall / NV configuration recipes (manual §5.1)" begin
            # The four supported ideal-/resistive-wall configurations. NV indexes CHEASE's
            # vacuum radial mesh; NWALL/IWALL/TAUW describe a RESISTIVE wall, which is a
            # separate thing. Row 4 is the only one where the wall sits at an interior index
            # while the computational boundary stays at NV -- that cannot be expressed with NV
            # alone, which is why the extra surface (num_surfaces=2) is required there.
            NW = get(FUSE.MARS.julia_grep(["NW"], joinpath(run_dir, "log_chease"); extract_values=true), "NW", nothing)
            @test NW !== nothing   # the last CHEASE run had a wall, so NW must be reported

            p = act.ActorMars
            saved = (p.num_surfaces, p.wall_type)
            try
                for (name, nsurf, wall, nv, want_nwall) in (
                    ("no-wall",                          1, :no_wall, 160, 0),
                    ("ideal wall at physical wall",      1, :no_wall, NW - 1, 0),
                    ("ideal wall on plasma surface",     1, :no_wall, 1, 0),
                    ("resistive wall at physical wall",  2, :resistive_wall, 160, 1),
                )
                    p.num_surfaces = nsurf
                    p.wall_type = wall
                    @test FUSE.validate_wall_configuration(p) === nothing

                    nl = FUSE.MARSnamelist()
                    nl.BASIC.NV = nv
                    cd(run_dir) do          # configure_wall! reads NW from ./log_chease
                        FUSE.configure_wall!(nl, p)
                    end
                    @test nl.BASIC.NV == nv
                    @test nl.BASIC.NWALL == want_nwall
                    if want_nwall == 0
                        # no resistive wall: IWALL/TAUW must be empty, not stale leftovers
                        @test isempty(nl.BASIC.IWALL)
                        @test isempty(nl.BASIC.TAUW)
                    else
                        @test nl.BASIC.IWALL == [NW]       # wall index from CHEASE, not NV
                        @test length(nl.BASIC.TAUW) == 1
                        @test all(nl.BASIC.TAUW .> 0)      # finite wall time
                    end
                end
            finally
                p.num_surfaces, p.wall_type = saved
            end
        end

        @testset "NV vs CHEASE vacuum mesh guard (manual §5.1)" begin
            # MARS NV indexes CHEASE's vacuum mesh and must not exceed the CHEASE NV; MARS
            # itself only bounds-checks IWALL, not NV, so an over-large NV would silently
            # index past the mesh.
            nl_ok = FUSE.MARSnamelist()
            nl_ok.BASIC.NV = 160
            cnl = FUSE.CHEASE.CHEASEnamelist()      # NV = 160
            p = act.ActorMars
            saved = (p.run_equilibrium, p.run_MHD)
            try
                p.run_equilibrium = true
                p.run_MHD = true
                @test FUSE.validate_vacuum_mesh(p, nl_ok, cnl) === nothing

                nl_big = FUSE.MARSnamelist()
                nl_big.BASIC.NV = cnl.NV + 1
                @test_throws ErrorException FUSE.validate_vacuum_mesh(p, nl_big, cnl)

                nl_zero = FUSE.MARSnamelist()
                nl_zero.BASIC.NV = 0
                @test_throws ErrorException FUSE.validate_vacuum_mesh(p, nl_zero, cnl)

                # not enforced when the equilibrium came from outside this actor
                p.run_equilibrium = false
                @test FUSE.validate_vacuum_mesh(p, nl_big, cnl) === nothing
            finally
                p.run_equilibrium, p.run_MHD = saved
            end
        end
    end
end
        

@testset "REORBIT limiter contour" begin
    # open square with a repeated vertex (zero-length segment)
    r = [1.0, 2.0, 2.0, 2.0, 1.0]
    z = [0.0, 0.0, 0.0, 1.0, 1.0]
    rc, zc = FUSE.clean_contour(r, z)
    @test (rc[1], zc[1]) == (rc[end], zc[end])              # closed exactly
    @test length(rc) == 5                                   # 4 distinct vertices + closing one
    @test all(hypot.(diff(rc), diff(zc)) .> 0)              # no zero-length segment

    # EFIT-style: already closed, with the closing vertex repeated -> same result
    @test FUSE.clean_contour([r; r[1]; r[1]], [z; z[1]; z[1]]) == (rc, zc)
    # idempotent
    @test FUSE.clean_contour(rc, zc) == (rc, zc)

    # orientation is left alone
    signed_area(r, z) = sum(r[i] * z[i+1] - r[i+1] * z[i] for i in 1:length(r)-1)
    rr, zr = FUSE.clean_contour(reverse(r), reverse(z))
    @test sign(signed_area(rc, zc)) == -sign(signed_area(rr, zr))

    @test_throws ErrorException FUSE.clean_contour([1.0, 2.0], [1.0])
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

@testset "ActorSOLWidth power fraction" begin
    # both channels positive and within bounds: unchanged
    @test FUSE.solwidth_power_fraction(3.0e6, 1.0e6, 0.05) == (0.75, 0.75)
    # net ion power < 0 (exchange to the electrons): ions keep the minimum fraction
    Pfrac, Pfrac_raw = FUSE.solwidth_power_fraction(2.23e6, -0.25e6, 0.05)
    @test Pfrac ≈ 0.95
    @test Pfrac_raw ≈ 2.23 / 1.98
    # net electron power < 0
    @test FUSE.solwidth_power_fraction(-0.1e6, 1.0e6, 0.05)[1] ≈ 0.05
    # small but positive ion power is floored too
    @test FUSE.solwidth_power_fraction(0.99e6, 0.01e6, 0.05)[1] ≈ 0.95
    # no net power across the separatrix
    Pfrac, Pfrac_raw = FUSE.solwidth_power_fraction(-1.0e6, -1.0e6, 0.05)
    @test Pfrac ≈ 0.5
    @test isnan(Pfrac_raw)
end

@testset "SOL-pedestal separatrix coupling" begin
    ini, act = FUSE.case_parameters(:D3D, :default)
    dd = FUSE.init(ini, act)
    rho_nml, rho_ped = act.ActorFluxMatcher.rho_transport[end-1:end]
    actor_ped = FUSE.ActorPedestal(dd, act.ActorPedestal, act; ip_from=:core_profiles, βn_from=:core_profiles, ne_from=:pulse_schedule, zeff_from=:pulse_schedule, rho_nml, rho_ped)

    # SOL model output: separatrix point of edge_profiles
    ep1d = resize!(dd.edge_profiles.profiles_1d)
    ep1d.grid.rho_pol_norm = [1.0]
    ep1d.electrons.density = [1e19]
    ep1d.electrons.temperature = [120.0]
    ep1d.t_i_average = [200.0]

    # full update, then under-relaxed update
    actor_ped.par.Te_sep = 80.0
    sep = FUSE.couple_separatrix!(actor_ped, dd)
    @test sep.Te_sep ≈ 120.0
    @test ismissing(sep.Ti_sep) # Ti_sep is not coupled by default
    ep1d.electrons.temperature[1] = 100.0
    @test FUSE.couple_separatrix!(actor_ped, dd; relaxation=0.5).Te_sep ≈ 110.0
    @test actor_ped.par.Te_sep ≈ 110.0
    # Ti_sep: first coupling starts from Te_sep * Ti/Te, then it is under-relaxed (SOL Te held at the current Te_sep)
    ep1d.electrons.temperature[1] = 110.0
    par = actor_ped.par
    Ti_sep0 = 110.0 * FUSE.ti_te_ratio(dd.core_profiles.profiles_1d[], par.T_ratio_pedestal, par.rho_nml, par.rho_ped)
    sep = FUSE.couple_separatrix!(actor_ped, dd; relaxation=1.0, relaxation_ti=0.5, couple_ti=true)
    @test sep.Ti_sep ≈ Ti_sep0 + 0.5 * (200.0 - Ti_sep0)
    @test sep.Te_sep ≈ 110.0
    ep1d.t_i_average[1] = 160.0
    Ti_sep1 = sep.Ti_sep + 0.5 * (160.0 - sep.Ti_sep)
    @test FUSE.couple_separatrix!(actor_ped, dd; relaxation=0.5, couple_ti=true).Ti_sep ≈ Ti_sep1
    @test_throws AssertionError FUSE.couple_separatrix!(actor_ped, dd; relaxation=0.0)
    @test_throws AssertionError FUSE.couple_separatrix!(actor_ped, dd; relaxation_ti=0.0, couple_ti=true)
    # with relaxation_ti=1 a Ti_sep that was not set takes the SOL value
    actor_ped.par.Ti_sep = missing
    @test FUSE.couple_separatrix!(actor_ped, dd; couple_ti=true).Ti_sep ≈ 160.0
    actor_ped.par.Ti_sep = Ti_sep1

    # relative gap to the SOL separatrix temperatures (SOL Te=110, Ti=160)
    @test FUSE.separatrix_residual(actor_ped, dd) ≈ 0.0
    @test FUSE.separatrix_residual(actor_ped, dd; couple_ti=true) ≈ abs(160.0 - Ti_sep1) / Ti_sep1
    ep1d.electrons.temperature[1] = 121.0
    @test FUSE.separatrix_residual(actor_ped, dd) ≈ 0.1
    ep1d.electrons.temperature[1] = 110.0

    # Te_sep changed after construction must reach the sub-pedestal actors at the next step
    FUSE.sync_separatrix!(actor_ped)
    for sub_actor in (actor_ped.eped_actor, actor_ped.wped_actor, actor_ped.analytic_actor)
        @test sub_actor.par.Te_sep ≈ 110.0
        @test sub_actor.par.Ti_sep ≈ Ti_sep1
    end
    FUSE.finalize(FUSE.step(actor_ped))
    cp1d = dd.core_profiles.profiles_1d[]
    @test cp1d.electrons.temperature[end] ≈ 110.0 rtol = 0.2
    @test cp1d.t_i_average[end] ≈ Ti_sep1 rtol = 0.2
    @test FUSE.separatrix_ti(actor_ped.par, 1.0) ≈ Ti_sep1
    actor_ped.par.Ti_sep = missing
    @test FUSE.separatrix_ti(actor_ped.par, 1.5) ≈ 1.5 * 110.0

    # ActorSOLPedestal: first update takes the SOL Te_sep, then the iterations stop once the gap is closed
    act.ActorSOL.model = :box
    actor_solped = FUSE.ActorSOLPedestal(dd, act.ActorSOLPedestal, act, actor_ped; max_iterations=10, relaxation=0.5)
    @test actor_solped.actor_ped === actor_ped
    actor_ped.par.Te_sep = 80.0
    FUSE.finalize(FUSE.step(actor_solped; first_update=true))
    Te_sep_sol = dd.edge_profiles.profiles_1d[].electrons.temperature[1]
    @test actor_ped.par.Te_sep ≈ Te_sep_sol rtol = FUSE.SOL_PEDESTAL_CONVERGENCE
    @test actor_solped.residual < FUSE.SOL_PEDESTAL_CONVERGENCE
    @test !FUSE.solves_separatrix_ti(actor_solped.actor_sol.SOL_actor) # the box model does not set Ti
    @test FUSE.separatrix_change(actor_solped) ≈ ((actor_ped.par.Te_sep - 80.0) / 80.0)^2
    FUSE.finalize(FUSE.step(actor_solped))
    @test FUSE.separatrix_change(actor_solped) < FUSE.SOL_PEDESTAL_CONVERGENCE^2

    # SOL models that do not populate the separatrix are rejected
    act.ActorSOL.model = :none
    @test_throws AssertionError FUSE.ActorSOLPedestal(dd, act.ActorSOLPedestal, act, actor_ped)
    act.ActorStationaryPlasma.couple_sol = true
    @test_throws AssertionError FUSE.ActorStationaryPlasma(dd, act.ActorStationaryPlasma, act)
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

@testset "pedestal Te/Ti split" begin
    # pure closure functions
    ne, ni, ae, ai = 4e19, 3.5e19, 300.0, 100.0
    Pstar = 4e19 * 500.0
    for (chi_i_neo, f) in ((0.0, 1.0), (0.2, 1.0), (0.2, 0.1))
        χe = FUSE.pedestal_chi_e(Pstar, ne, ni, ae, ai, chi_i_neo, f)
        @test χe > 0.0
        @test ne * ae / χe + ni * ai / (chi_i_neo + f * χe) ≈ Pstar
    end
    @test isnan(FUSE.pedestal_chi_e(-1.0, ne, ni, ae, ai, 0.2, 1.0))

    split0 = (model=:ratio, Te_sep=80.0, Ti_sep=200.0, Ti_over_Te=1.2, rho_top=0.93, f=NaN, chi_i_neo=0.0, ae, ai, Qe=NaN, Qi=NaN, De=NaN, De_over_chi_e_expected=NaN)
    p_ped = 1.5e4 # Pa
    for (model, f, chi_i_neo) in ((:ratio, NaN, 0.0), (:increment, NaN, 0.0), (:fingerprint, 0.1, 0.0), (:fingerprint, 0.1, 0.2))
        split = merge(split0, (; model, f, chi_i_neo))
        T = FUSE.pedestal_temperatures(split, p_ped, ne, ni)
        @test FUSE.IMAS.mks.e * (ne * T.Te_ped + ni * T.Ti_ped) ≈ p_ped
        if model == :ratio
            @test T.Ti_ped / T.Te_ped ≈ 1.2
        elseif model == :increment
            @test (T.Ti_ped - 200.0) / (T.Te_ped - 80.0) ≈ 1.2
        elseif model == :fingerprint && chi_i_neo == 0.0
            @test (T.Ti_ped - 200.0) / (T.Te_ped - 80.0) ≈ (ai / ae) / f
        end
        # closure on Te_ped (WPED) is consistent with closure on pressure (EPED)
        @test FUSE.pedestal_ti(split, T.Te_ped).Ti_ped ≈ T.Ti_ped
    end
    # bracketed bisection
    sol = FUSE.solve_pedestal_ti(T -> 500.0 - 0.5 * T - T, 100.0, 1000.0)
    @test sol.converged
    @test sol.T ≈ 500.0 / 1.5 atol = 0.5
    @test !FUSE.solve_pedestal_ti(T -> 1.0, 100.0, 1000.0).converged

    # pressure below separatrix temperatures at pedestal density: separatrix Ti/Te is kept
    T = FUSE.pedestal_temperatures(merge(split0, (model=:increment,)), 100.0, ne, ni)
    @test T.Ti_ped / T.Te_ped ≈ 200.0 / 80.0

    # through ActorPedestal
    ini, act = FUSE.case_parameters(:D3D, :default)
    dd0 = FUSE.init(ini, act)
    rho_nml, rho_ped = act.ActorFluxMatcher.rho_transport[end-1:end]
    kw = (ip_from=:core_profiles, βn_from=:core_profiles, ne_from=:pulse_schedule, zeff_from=:pulse_schedule, rho_nml, rho_ped, Te_sep=80.0, Ti_sep=200.0)
    ratio = Dict{Tuple{Symbol,Symbol},Float64}()
    for model in (:EPED, :WPED), (Ti_ped_model, fingerprint_mode) in ((:ratio, :MHD), (:increment, :MHD), (:fingerprint, :MHD), (:fingerprint, :MTM))
        dd = deepcopy(dd0)
        actor = FUSE.ActorPedestal(dd, act.ActorPedestal, act; model, Ti_ped_model, fingerprint_mode, kw...)
        FUSE.finalize(FUSE.step(actor))
        s = actor.ped_actor.ti_split
        @test s.model == Ti_ped_model
        @test s.Te_ped > 80.0 && s.Ti_ped > 0.0
        @test all(isfinite, dd.core_profiles.profiles_1d[].t_i_average)
        if Ti_ped_model == :ratio
            @test s.Ti_ped ≈ s.Te_ped
        elseif Ti_ped_model == :fingerprint
            @test s.chi_e > 0.0 && s.chi_i_neo > 0.0
            ratio[(model, fingerprint_mode)] = s.Ti_ped / s.Te_ped
            if model == :EPED
                # Ti_ped consistent with collisional exchange and χi_neo recomputed on the resulting profiles
                @test length(s.Ti_ped_history) > 2
                @test s.Ti_ped ≈ s.Ti_ped_history[end] atol = 5.0
                @test dd.core_profiles.profiles_1d[].t_i_average[end] ≈ 200.0 rtol = 0.2
            end
        end
    end
    # ions closer to neoclassical (MTM) hold a higher Ti_ped than MHD-like transport, for the same pedestal pressure
    @test ratio[(:EPED, :MTM)] > ratio[(:EPED, :MHD)]
    @test ratio[(:WPED, :MTM)] > ratio[(:WPED, :MHD)]
end
