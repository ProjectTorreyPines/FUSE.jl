#  ActorMars feedback / coil-path tests.
#
#     julia --project=@mars test/test_mars_feedback.jl
#
#  or, to poke at the pieces by hand, `include` it and the helpers below are left defined.
#
#  Tier 1 and 2 need no CHEASE/MARS binaries: Tier 2 fakes the two CHEASE outputs the coil
#  code reads (OUTVMAR/OUTRMAR). Tier 3 runs the real thing and is skipped when the
#  executables are missing.

using Test
using FUSE
using MARS
const IMAS = FUSE.IMAS

# ---------------------------------------------------------------------------------------
#  dd with machine coils
#
#  coils_non_axisymmetric is static machine hardware: nothing in it depends on the shot or
#  the time slice. Saved .h5 shots written before sample/D3D_machine.json existed simply
#  have none, so the fix is to merge the machine ODS in — never to re-run the case.
#
#    - for a real run:  FUSE.case_parameters(:D3D, "shot.h5") already does this. It comma-
#      chains D3D_machine.json ahead of the shot file (src/cases/D3D.jl), load_ods merges
#      both into one dd, and FUSE.init copies coils_non_axisymmetric across
#      (src/ddinit/init.jl).
#    - here only the equilibrium normalization and the coils are needed, so splice the
#      machine ODS in directly and skip the init pipeline entirely.
# ---------------------------------------------------------------------------------------

const with_machine_coils! = FUSE.with_machine_coils!

"""
Smallest dd that `configure_feedback!` accepts: coils, plus the two fields
`chease_normalization` reads.
"""
function coil_only_dd(; B0::Float64=2.0, R0::Float64=1.6955, machine::AbstractString="D3D")
    dd = IMAS.dd()
    dd.global_time = 0.0
    resize!(dd.equilibrium.time_slice, 1)
    dd.equilibrium.time_slice[1].time = 0.0
    dd.equilibrium.time_slice[1].global_quantities.vacuum_toroidal_field.b0 = B0
    dd.equilibrium.vacuum_toroidal_field.r0 = R0
    # These really are DIII-D coils, so declare the machine: configure_coil_current! warns when it
    # falls back to the DIII-D toroidal waveform on a machine it cannot confirm is DIII-D.
    dd.dataset_description.data_entry.machine = machine
    return FUSE.with_machine_coils!(dd; machine)
end

mars_par() = FUSE.ParametersActors().ActorMars

# ---------------------------------------------------------------------------------------
#  Synthetic CHEASE vacuum mesh
#
#  configure_coils! reads only OUTVMAR (s, R, Z per surface) and the first 6 lines of
#  OUTRMAR (R0EXP and the origin). Real files are 23 MB / 48 MB, far too large to check
#  in, but the formats are sparse — read_OUTVMAR takes s from the record's first line, R
#  from l+6 and Z from l+7 on a stride of 16 — so a usable mesh is cheap to fabricate.
#
#  Surfaces are circles of normalized radius s[J]*a about (R00, Z00), which is what CHEASE
#  produces in the far field anyway: homothetic scalings of one contour. Because they are
#  exact circles, a coil placed on surface k lands on it to machine precision, so IFEED is
#  known by construction rather than by whatever the nearest surface happens to be.
# ---------------------------------------------------------------------------------------

function write_synthetic_chease_output(dir::AbstractString;
    nveq1::Int=40, nchi::Int=64, R0EXP::Float64=1.6955,
    R00::Float64=1.0, Z00::Float64=0.0, a::Float64=0.2, smax::Float64=6.0)

    s = collect(range(1.0, smax; length=nveq1))
    θ = collect(range(0, 2π; length=nchi + 1)[1:nchi])

    open(joinpath(dir, "OUTVMAR"), "w") do io
        println(io, "$nveq1 $nchi 3")
        for J in 1:nveq1
            println(io, s[J])                                            # l+0
            for _ in 1:5                                                 # l+1 .. l+5
                println(io, 0.0)
            end
            println(io, join(R00 .+ s[J] * a .* cos.(θ), " "))           # l+6
            println(io, join(Z00 .+ s[J] * a .* sin.(θ), " "))           # l+7
            if J < nveq1
                for _ in 1:8                                             # l+8 .. l+15
                    println(io, 0.0)
                end
            end
        end
    end

    open(joinpath(dir, "OUTRMAR"), "w") do io
        println(io, "synthetic OUTRMAR")
        println(io, "0.0 $R0EXP")       # line 2, field 2 => R0EXP
        println(io, "0.0")
        println(io, "0.0")
        println(io, "$R00 $R00")        # line 5 => mean is R00
        println(io, "$Z00 $Z00")        # line 6 => mean is Z00
    end

    return (; s, θ, R0EXP, R00, Z00, a, nveq1, nchi)
end

"""Physical (R,Z) of a point at poloidal angle θ on synthetic surface `J`."""
surface_point(m, J::Int, θ::Real) =
    (m.R0EXP * (m.R00 + m.s[J] * m.a * cos(θ)), m.R0EXP * (m.Z00 + m.s[J] * m.a * sin(θ)))

# =======================================================================================
@testset "ActorMars feedback" begin

    # -----------------------------------------------------------------------------------
    @testset "Tier 1: machine coils reach dd" begin
        dd = IMAS.dd()
        @test isempty(dd.coils_non_axisymmetric.coil)       # a pre-machine-ODS shot
        # machine is unset on a bare dd, so it has to be named
        @test_throws ErrorException FUSE.with_machine_coils!(dd)
        @test_throws ErrorException FUSE.with_machine_coils!(dd; machine="NSTX")  # no mapping
        with_machine_coils!(dd; machine="DIII-D")           # the spelling saved shots carry
        @test length(dd.coils_non_axisymmetric.coil) == 18
        names = [c.name for c in dd.coils_non_axisymmetric.coil]
        @test count(startswith("I"), names) == 12           # IU/IL x 6
        @test count(startswith("C"), names) == 6
        # idempotent: a dd that already has coils is left alone
        n = length(dd.coils_non_axisymmetric.coil)
        with_machine_coils!(dd; machine="D3D")
        @test length(dd.coils_non_axisymmetric.coil) == n
    end

    # -----------------------------------------------------------------------------------
    @testset "Tier 1: coil_endpoints -> NCOIL" begin
        dd, par = coil_only_dd(), mars_par()

        # NCOIL is the number of *poloidal* coil rows, not the number of coils: the six
        # toroidal copies of one row collapse to one (R,Z) projection.
        par.coil_set = "I"
        Ic = FUSE.coil_endpoints(dd, par)
        @test size(Ic) == (2, 4)
        @test Ic[1, :] ≈ [2.164, 1.012, 2.374, 0.503] atol = 1e-3     # upper row
        @test Ic[2, :] ≈ [2.374, -0.503, 2.164, -1.012] atol = 1e-3   # lower row

        par.coil_set = "C"
        Cc = FUSE.coil_endpoints(dd, par)
        @test size(Cc) == (1, 4)
        @test Cc[1, :] ≈ [3.2299, 0.8, 3.23, -0.8] atol = 1e-3

        # NCOIL=2 is also the MARS struct default, so a broken derivation still looks
        # plausible for the I-coils. The C-coils are the honest smoke test.
        par.coil_set = "nosuchcoil"
        @test_throws ErrorException FUSE.coil_endpoints(dd, par)
    end

    # -----------------------------------------------------------------------------------
    @testset "Tier 1: coil_tor_geometry" begin
        dd, par = coil_only_dd(), mars_par()

        par.coil_set = "I"
        gI = FUSE.coil_tor_geometry(dd, par)
        @test length(gI) == 2                                  # one entry per coil row
        for g in gI
            @test length(g.phi_centres) == 6
            @test rad2deg(g.dphi) ≈ 51.721 atol = 1e-2
            @test g.turns == 1.0
        end

        par.coil_set = "C"
        gC = FUSE.coil_tor_geometry(dd, par)
        @test length(gC) == 1
        @test length(gC[1].phi_centres) == 6
        @test rad2deg(gC[1].dphi) ≈ 58.0 atol = 1e-2
        @test gC[1].turns == 4.0

        # C199 straddles phi = +-180. Taking the extent as max-min of the raw element
        # angles gives 359.28 deg; unwrapping about the circular mean gives 58.00 and puts
        # the centre at 161 deg. This is the test that catches a regression there.
        φC = sort(rad2deg.(gC[1].phi_centres))
        @test maximum(φC) ≈ 161.0 atol = 0.5
        @test all(-180 .< φC .<= 180)
        @test all(isapprox.(diff(φC), 60.0; atol=1e-3))        # six coils, evenly spaced

        # The I-coils are *not* evenly spaced: 65.4 / 54.6 deg alternating. That asymmetry
        # is real geometry and it feeds straight into the n-content of the pattern sum, so
        # pin it here rather than assume uniform spacing anywhere downstream.
        φI = sort(rad2deg.(gI[1].phi_centres))
        @test sort(unique(round.(diff(φI); digits=1))) ≈ [54.6, 65.4] atol = 0.05

        # no coils in dd -> empty, which is the par.coils_RZ fallback route
        @test isempty(FUSE.coil_tor_geometry(IMAS.dd(), par))
    end

    # -----------------------------------------------------------------------------------
    @testset "Tier 1: calculate_MARS_coil_current" begin
        dd, par = coil_only_dd(), mars_par()
        par.coil_set = "I"
        g = FUSE.coil_tor_geometry(dd, par)[1]
        kw = (; n=1.0, g.phi_centres, g.dphi, pattern=nothing)

        I0, R0, B0 = 1000.0, 1.6955, 2.0
        f(I, R, B; turns=g.turns) = MARS.calculate_MARS_coil_current(I, R, B; kw..., turns)

        # Regression baseline, measured 2026-12-02 (not an external reference value).
        # For scale: the shipped IcoilTest RUN.IN carries FEEDI = 3.146509e-04.
        @test f(I0, R0, B0) ≈ 2.0557991590407665e-4 rtol = 1e-10

        # FEEDI = I*turns / |fA| / (R0*B0/mu0), so it is linear in the current and in the
        # turns count, and inverse in R0 and in B0. Each of these would survive a sign or
        # factor error in the toroidal normalization, which is why all four are checked.
        @test f(2 * I0, R0, B0) ≈ 2 * f(I0, R0, B0)
        @test f(I0, R0, B0; turns=2 * g.turns) ≈ 2 * f(I0, R0, B0)
        @test f(I0, 2 * R0, B0) ≈ f(I0, R0, B0) / 2
        @test f(I0, R0, 2 * B0) ≈ f(I0, R0, B0) / 2
        @test f(I0, R0, -B0) ≈ f(I0, R0, B0)                   # abs(B0)

        # Without toroidal geometry it degrades to the bare normalization, which is the
        # coils_RZ path: no pattern, no sin(n dphi/2) factor.
        μ0 = 4e-7 * π
        @test MARS.calculate_MARS_coil_current(I0, R0, B0; n=1.0) ≈ I0 / (R0 * B0 / μ0)

        # A pattern with no n-content, and a pattern of the wrong length, must both fail
        # rather than silently produce Inf/NaN FEEDI. The no-content case needs evenly
        # spaced coils to be exactly degenerate, which the real I-coils are not.
        φ6 = collect(range(0, 2π; length=7)[1:6])              # six coils, 60 deg apart
        @test_throws ErrorException MARS.calculate_MARS_coil_current(I0, R0, B0;
            n=1.0, phi_centres=φ6, dphi=deg2rad(50.0), pattern=ones(6))
        @test_throws ErrorException MARS.calculate_MARS_coil_current(I0, R0, B0;
            n=1.0, g.phi_centres, g.dphi, pattern=ones(5))
    end

    # -----------------------------------------------------------------------------------
    @testset "Tier 1: coil_toroidal_pattern" begin
        @test MARS.coil_toroidal_pattern(1, 6) == [1.0, 1.0, 1.0, -1.0, -1.0, -1.0]
        @test MARS.coil_toroidal_pattern(2, 6) == [1.0, -0.5, -0.5, 1.0, -0.5, -0.5]
        @test MARS.coil_toroidal_pattern(3, 6) == [1.0, -1.0, 1.0, -1.0, 1.0, -1.0]
        @test_throws ErrorException MARS.coil_toroidal_pattern(4, 6)   # not tabulated
        @test_throws ErrorException MARS.coil_toroidal_pattern(1, 8)   # only N=6 tabulated
    end

    # -----------------------------------------------------------------------------------
    #  The constructor guards. ActorMars(dd, par) only constructs — ActorMars(dd, act)
    #  is the one that also steps — so these run with no executables present.
    # -----------------------------------------------------------------------------------
    @testset "Tier 1: constructor guards" begin
        dd = coil_only_dd()
        act = FUSE.ParametersActors()
        act.ActorMars.run_equilibrium = false
        act.ActorMars.run_MHD = false

        # par-owned namelist entries, rejected from every block so that a key filed into
        # the wrong block's `extras` cannot slip through
        for (k, block) in ((:NCONVCS, :NUMERIC), (:TALPHA1, :BASIC), (:INCFEED, :FEEDBACK))
            ov = FUSE.MarsOverrides()
            getfield(ov, block)[k] = 1
            @test_throws ErrorException FUSE.ActorMars(dd, act.ActorMars; mars_overrides=ov)
            # ... and in a block it does not belong to
            ov2 = FUSE.MarsOverrides()
            ov2.KINETIC[k] = 1
            @test_throws ErrorException FUSE.ActorMars(dd, act.ActorMars; mars_overrides=ov2)
        end

        # FEEDBACK geometry is derived from the fitted coil surface, so overriding it is
        # an error — but only when feedback is actually on.
        act.ActorMars.feedback = :vacuum_field
        for k in (:NCOIL, :IFEED, :ISENS, :FCCHI, :FWCHI)
            ov = FUSE.MarsOverrides()
            ov.FEEDBACK[k] = 3
            @test_throws ErrorException FUSE.ActorMars(dd, act.ActorMars; mars_overrides=ov)
        end

        # FEEDI and coil_current are two ways to say the same thing
        act.ActorMars.coil_current = 1000.0
        ov = FUSE.MarsOverrides()
        ov.FEEDBACK[:FEEDI] = 1e-4
        @test_throws ErrorException FUSE.ActorMars(dd, act.ActorMars; mars_overrides=ov)

        # with feedback off, none of the FEEDBACK guards apply: par.feedback gates it all,
        # so a stray coil_current is not an error, it is simply unused. Values must match
        # each field's type here, since nothing short-circuits apply_overrides! now.
        act.ActorMars.feedback = :none
        for (k, v) in (:NCOIL => 3, :IFEED => 3, :ISENS => 3,
            :FCCHI => [0.1], :FWCHI => [0.2], :FEEDI => ComplexF64[1e-4])
            ov = FUSE.MarsOverrides()
            ov.FEEDBACK[k] = v
            @test FUSE.ActorMars(dd, act.ActorMars; mars_overrides=ov) isa FUSE.ActorMars
        end
    end

    # -----------------------------------------------------------------------------------
    @testset "Tier 2: coil_feed_params on a synthetic mesh" begin
        mktempdir() do dir
            m = write_synthetic_chease_output(dir)
            s, R, Z = MARS.read_OUTVMAR(joinpath(dir, "OUTVMAR"))
            R0EXP, R00, Z00 = MARS.read_OUTRMAR_header(joinpath(dir, "OUTRMAR"))

            # the fixture round-trips through the real readers
            @test length(s) == m.nveq1
            @test size(R) == (m.nveq1, m.nchi)
            @test s ≈ m.s
            @test (R0EXP, R00, Z00) == (m.R0EXP, m.R00, m.Z00)

            # One coil row, both ends on surface k. The ends go on mesh *vertices*: the
            # surfaces are 64-gons, not circles, so a point on the circumscribed circle
            # sits a sagitta (~1 mm here) off the chord and both dist and FWCHI pick it up.
            k, j1, j2 = 17, 9, 13
            θ1, θ2 = m.θ[j1], m.θ[j2]
            r1, z1 = surface_point(m, k, θ1)
            r2, z2 = surface_point(m, k, θ2)
            coils = [r1 z1 r2 z2]

            IFEED, FCCHI, FWCHI, dist = MARS.coil_feed_params(R, Z, R0EXP, coils;
                nconvcs=1, origin=(R00, Z00), surfaces=2:m.nveq1)

            @test IFEED == k                                   # exact by construction
            @test maximum(dist) < 1e-8                         # coils lie *on* the surface
            # chi is the geometric angle over pi, so centre and width are analytic
            @test FCCHI[1] ≈ (θ1 + θ2) / 2 / π atol = 1e-6
            @test FWCHI[1] ≈ (θ2 - θ1) / π atol = 1e-6

            # a coil on a different surface moves IFEED, and only IFEED
            for k2 in (3, 9, 31)
                r1, z1 = surface_point(m, k2, θ1)
                r2, z2 = surface_point(m, k2, θ2)
                I2, C2, W2, _ = MARS.coil_feed_params(R, Z, R0EXP, [r1 z1 r2 z2];
                    nconvcs=1, origin=(R00, Z00), surfaces=2:m.nveq1)
                @test I2 == k2
                @test C2[1] ≈ FCCHI[1] atol = 1e-6
                @test W2[1] ≈ FWCHI[1] atol = 1e-6
            end

            # surface 1 is the plasma boundary and is never a candidate
            r1, z1 = surface_point(m, 1, θ1)
            r2, z2 = surface_point(m, 1, θ2)
            I1, _, _, _ = MARS.coil_feed_params(R, Z, R0EXP, [r1 z1 r2 z2];
                nconvcs=1, origin=(R00, Z00), surfaces=2:m.nveq1)
            @test I1 == 2
        end
    end

    # -----------------------------------------------------------------------------------
    #  The whole FEEDBACK block, assembled the way run_MARS assembles it, against the
    #  synthetic mesh. This is the wiring test: INCFEED mapping, ISENS tracking IFEED,
    #  NCOIL from dd, FEEDI from coil_current, and the three checks around them.
    # -----------------------------------------------------------------------------------
    @testset "Tier 2: configure_feedback!" begin
        dd = coil_only_dd()

        @testset "feedback=:none" begin
            par = mars_par()
            par.feedback = :none
            nl = MARS.MARSnamelist()
            @test FUSE.configure_feedback!(nl, dd, par) === nothing
            @test nl.FEEDBACK.INCFEED == 0
        end

        mktempdir() do dir
            cd(dir) do
                # a is chosen so the I-coils fall near the middle of the mesh, not next to
                # either end: an IFEED pinned at 2 or at NV would otherwise pass anyway.
                m = write_synthetic_chease_output(dir; a=0.16)

                for (mode, incfeed) in ((:vacuum_field, 4), (:plasma_response, 8))
                    par = mars_par()
                    par.feedback = mode
                    par.coil_set = "I"
                    par.coil_current = 1000.0
                    par.mars_coord = :transfer                  # NCONVCS=1, the geometric angle
                    nl = MARS.MARSnamelist()
                    nl.BASIC.NV = m.nveq1 - 1
                    nl.BASIC.RNTOR = -1.0

                    ifeed = FUSE.configure_feedback!(nl, dd, par)
                    fb = nl.FEEDBACK

                    @test fb.INCFEED == incfeed                 # par owns INCFEED
                    @test fb.NCOIL == 2                         # two I-coil rows, from dd
                    @test 1 <= ifeed < nl.BASIC.NV              # feedback.f:147
                    @test 5 <= ifeed <= m.nveq1 - 5             # derived, not pinned to an end
                    @test fb.IFEED == ifeed
                    # MARS defaults ISENS(0)=IFEED (feedback.f:76) but MARSnamelist always
                    # writes ISENS, so the actor must set it or feedback.f:151 STOPs.
                    @test fb.ISENS == ifeed
                    @test length(fb.FCCHI) == 2
                    @test length(fb.FWCHI) == 2
                    @test length(fb.FEEDI) == fb.NCOIL
                    @test !any(iszero, fb.FEEDI)
                end

                # coil_phase rotates FEEDI in the complex plane without changing |FEEDI|
                par = mars_par()
                par.feedback, par.coil_set, par.coil_current = :vacuum_field, "I", 1000.0
                nl = MARS.MARSnamelist()
                nl.BASIC.NV = m.nveq1 - 1
                nl.BASIC.RNTOR = -1.0
                FUSE.configure_feedback!(nl, dd, par)
                a0 = abs.(nl.FEEDBACK.FEEDI)

                par.coil_phase = [90.0]
                nl2 = MARS.MARSnamelist()
                nl2.BASIC.NV = m.nveq1 - 1
                nl2.BASIC.RNTOR = -1.0
                FUSE.configure_feedback!(nl2, dd, par)
                @test abs.(nl2.FEEDBACK.FEEDI) ≈ a0
                @test all(angle.(nl2.FEEDBACK.FEEDI) .≈ π / 2)

                # one phase per row, or one for all, or none — anything else is an error
                par.coil_phase = [0.0, 90.0, 180.0]
                nl3 = MARS.MARSnamelist()
                nl3.BASIC.NV = m.nveq1 - 1
                nl3.BASIC.RNTOR = -1.0
                @test_throws ErrorException FUSE.configure_feedback!(nl3, dd, par)

                # IFEED outside the vacuum mesh MARS accepts (feedback.f:147 STOP 'IFEED')
                par4 = mars_par()
                par4.feedback, par4.coil_set, par4.coil_current = :vacuum_field, "I", 1000.0
                nl4 = MARS.MARSnamelist()
                nl4.BASIC.NV = 3                                # mesh truncated inside the coils
                nl4.BASIC.RNTOR = -1.0
                @test_throws ErrorException FUSE.configure_feedback!(nl4, dd, par4)

                # all-zero FEEDI segfaults MARS, so it has to be caught here
                par5 = mars_par()
                par5.feedback, par5.coil_set, par5.coil_current = :vacuum_field, "I", 1000.0
                nl5 = MARS.MARSnamelist()
                nl5.BASIC.NV = m.nveq1 - 1
                nl5.BASIC.RNTOR = -1.0
                FUSE.configure_feedback!(nl5, dd, par5)         # populate everything first
                par5.coil_current = 0.0                         # ... then leave FEEDI alone
                nl5.FEEDBACK.FEEDI = zeros(ComplexF64, 2)
                @test_throws ErrorException FUSE.configure_feedback!(nl5, dd, par5)
            end
        end
    end

    # -----------------------------------------------------------------------------------
    #  configure_wall! must never hand MARS the coil surface as a resistive wall, and must
    #  refuse rather than silently fall back when it cannot tell them apart.
    # -----------------------------------------------------------------------------------
    @testset "Tier 2: configure_wall! excludes the coil surface" begin
        mktempdir() do dir
            cd(dir) do
                m = write_synthetic_chease_output(dir; a=0.4)
                # log_chease as CHEASE writes it: plasma boundary, the intermediate
                # surfaces, then REXT. CHEASE has no notion of which is the coil surface.
                i_wall, i_coil = 12, 20
                open("log_chease", "w") do io
                    println(io, " J=           1  RW(J)=   1.0000000000000000")
                    println(io, " J=           2  RW(J)=   $(m.s[i_wall])")
                    println(io, " J=           3  RW(J)=   $(m.s[i_coil])")
                    println(io, " J=           4  RW(J)=   $(m.s[end])")
                end

                par = mars_par()
                par.wall_type = :resistive_wall
                par.num_surfaces = 2
                par.wall_time_constants = [1.0e4]
                nl = MARS.MARSnamelist()
                nl.BASIC.NV = m.nveq1 - 1

                FUSE.configure_wall!(nl, par; ifeed=i_coil)
                @test nl.BASIC.NWALL == 1
                @test nl.BASIC.IWALL == [i_wall]        # the coil surface was dropped
                @test nl.BASIC.TAUW == [1.0e4]

                # ITER-like ordering: the wall inside the coil surface. Same answer, since
                # the filter keeps every intermediate RW(J) and only REXT is special.
                nl2 = MARS.MARSnamelist()
                nl2.BASIC.NV = m.nveq1 - 1
                FUSE.configure_wall!(nl2, par; ifeed=i_wall)
                @test nl2.BASIC.IWALL == [i_coil]

                # the guard: if the coil surface and the wall collapse onto one mesh
                # surface there is nothing left to be the wall, and MARS does not check
                # IWALL against IFEED, so this must error rather than fall back
                open("log_chease", "w") do io
                    println(io, " J=           1  RW(J)=   1.0000000000000000")
                    println(io, " J=           2  RW(J)=   $(m.s[i_coil])")
                    println(io, " J=           3  RW(J)=   $(m.s[end])")
                end
                nl3 = MARS.MARSnamelist()
                nl3.BASIC.NV = m.nveq1 - 1
                @test_throws ErrorException FUSE.configure_wall!(nl3, par; ifeed=i_coil)
            end
        end
    end

    # -----------------------------------------------------------------------------------
    #  Tier 3: the real chain. Set the two exec paths to your local builds.
    # -----------------------------------------------------------------------------------
    @testset "Tier 3: CHEASE + MARS with feedback" begin
        par0 = mars_par()
        chease_exec = get(ENV, "CHEASE_EXEC", par0.chease_exec)
        mars_exec = get(ENV, "MARS_EXEC", par0.mars_exec)

        if !isfile(chease_exec) || !isfile(mars_exec)
            @test_skip "set CHEASE_EXEC / MARS_EXEC to run the end-to-end feedback test " *
                       "(tried $chease_exec and $mars_exec)"
        else
            ini, act = FUSE.case_parameters(:D3D, :default)
            dd = IMAS.dd()
            FUSE.init(dd, ini, act)
            @test !isempty(dd.coils_non_axisymmetric.coil)   # came via D3D_machine.json

            act.ActorMars.chease_exec = chease_exec
            act.ActorMars.mars_exec = mars_exec
            act.ActorMars.run_equilibrium = true
            act.ActorMars.run_MHD = false
            act.ActorMars.current_scaling = :none
            act.ActorMars.clear_workdir = false
            # C-coils: NCOIL=1, which differs from the MARS struct default of 2, so a
            # derivation that never ran cannot pass unnoticed.
            act.ActorMars.coil_set = "C"
            act.ActorMars.coil_current = 1000.0
            act.ActorMars.feedback = :vacuum_field
            act.ActorMars.wall_type = :no_wall
            act.ActorMars.num_surfaces = 1

            actor = FUSE.ActorMars(dd, act; chease_overrides=(NPSI=64, NVEXP=2))
            run_dir = actor.par.save_dir
            fb = actor.mars_namelist.FEEDBACK

            @test isfile(joinpath(run_dir, "EXPEQ"))
            @test isfile(joinpath(run_dir, "OUTVMAR"))
            @test fb.INCFEED == 4
            @test fb.NCOIL == 1
            @test fb.ISENS == fb.IFEED
            @test !any(iszero, fb.FEEDI)

            # EXPEQ must carry the extra coil surface: NWBPS = 1 + n_surfaces
            nwbps = parse(Int, split(readlines(joinpath(run_dir, "EXPEQ"))[4])[2])
            @test nwbps == 2
        end
    end
end
