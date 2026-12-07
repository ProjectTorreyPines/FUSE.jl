using FUSE
using Test

@testset "IDA-lite" begin
    # Phi_N from q: q = 1 gives Phi_N = psi_N
    ψ = collect(range(0.0, 1.1, 56))
    @test FUSE.ida_lite_phi_n(ψ, ones(length(ψ)))[1:51] ≈ ψ[1:51]
    @test FUSE.ida_lite_phi_n(ψ[2:end], ones(length(ψ) - 1)) === nothing

    # Zeff/ni route ladder
    @test FUSE.ida_lite_routes(:all, true, true, 6.0) == (true, true, "VB+CER")
    @test FUSE.ida_lite_routes(:all, false, false, 6.0) == (true, false, "VB (ne-fraction sigma)")
    @test FUSE.ida_lite_routes(:CER, true, false, 6.0) == (false, false, "none")

    # a synthetic direct-layout file
    nr, nt = 56, 7
    path = joinpath(mktempdir(), "IDA_123456_.cdf")
    FUSE.HDF5.h5open(path, "w") do f
        f["time"] = collect(range(1000.0, 2200.0, nt))
        f["psi_n"] = ψ
        f["n_e"] = [5e19 * (1 - 0.8x) for x in ψ, _ in 1:nt]
        f["T_e"] = [3e3 * (1 - 0.9x) + 10 for x in ψ, _ in 1:nt]
        f["T_12C6"] = [2.5e3 * (1 - 0.9x) + 10 for x in ψ, _ in 1:nt]
        f["Zeff"] = fill(2.0, nr, nt)
        f["Zeff_err"] = fill(0.2, nr, nt)
        f["q"] = [1.0 + 2x^2 for x in ψ, _ in 1:nt]
    end
    @test FUSE.ida_lite_file(dirname(path), 123456) == path
    @test FUSE.ida_lite_time(path) ≈ collect(range(1.0, 2.2, nt))
    @test FUSE.ida_lite_rho_grid(path) == count(<=(1.0), ψ)
    ida = FUSE.read_ida_lite(path; need_rotation=false)
    @test ida.layout === :direct && size(ida.n_e) == (nr, nt) && all(ida.vb_live) && !any(ida.cer_live)
    ni, tier = FUSE.ida_lite_ni(ida; ni_source=:all, impurity_Z=6.0)
    @test ni ≈ ida.n_e .* (6 - 2) / 5 && all(==("VB"), tier)
end

@testset "postdiction with external profiles" begin
    eq = collect(1.0:0.05:3.0)
    src = collect(1.2:0.02:2.8)
    sim = FUSE.postdictive_instants(1.05, 40 * 0.04, 40)
    @test sim[1] == 1.05 && sim[end] ≈ 1.05 + 40 * 0.04 && length(sim) == 81

    base = FUSE.core_profiles_time_base(eq, src, sim)
    @test issorted(base) && allunique(base)
    @test first(base) >= first(eq) && last(base) <= last(eq)
    # the zero-order hold at each instant lands on the tick made for it
    for t in sim
        t - 1e-9 >= first(eq) && @test base[searchsortedlast(base, t)] == t - 1e-9
    end

    a = FUSE.assign_profile_slices(base, src)
    # nearest slice; distances within 1 μs are a tie
    @test all(abs(base[i] - src[a.k[i]]) <= 0.01 + 1e-6 for i in eachindex(base) if src[1] <= base[i] <= src[end])
    # an exact tie goes to the slice not yet used
    b = FUSE.assign_profile_slices([1.01, 1.03], [1.0, 1.02, 1.04])
    @test b.k == [1, 2] && b.n_deadheat == 2

    k_of = Dict(zip(base, a.k))
    replaced = [t for t in base if src[1] <= t <= src[end]]
    p = FUSE.replay_pairing(base, sim[1:2:end], k_of, src, replaced; t_lo=src[1], t_hi=src[end])
    @test all(r.outcome === :source for r in p if src[1] + 1e-6 <= r.t_sim <= src[end])
    @test all(abs(r.source_time - r.t_sim) <= 0.011 for r in p if r.outcome === :source)

    # profiles that cannot be refitted (ZIPFIT fallback) go onto the base by linear interpolation in time
    dd = IMAS.dd()
    for (t, te) in ((1.0, 1.0), (2.0, 3.0))
        cp1d = resize!(dd.core_profiles.profiles_1d, t)
        cp1d.grid.rho_tor_norm = [0.0, 0.5, 1.0]
        cp1d.electrons.temperature = te .* [2.0, 1.0, 0.5]
        resize!(cp1d.ion, 1)
        cp1d.ion[1].temperature = 2te .* [2.0, 1.0, 0.5]
    end
    FUSE.interpolate_core_profiles_time!(dd.core_profiles, [0.5, 1.25, 2.0, 2.5])
    cp = dd.core_profiles
    @test cp.time == [0.5, 1.25, 2.0, 2.5] == [cp1d.time for cp1d in cp.profiles_1d]
    @test [cp1d.electrons.temperature[1] for cp1d in cp.profiles_1d] ≈ [2.0, 3.0, 6.0, 6.0]
    @test cp.profiles_1d[2].ion[1].temperature ≈ [6.0, 3.0, 1.5]
    @test cp.profiles_1d[2].grid.rho_tor_norm == [0.0, 0.5, 1.0]
end

@testset "apply_ida_lite_profiles!" begin
    # a direct-layout file at 20 ms cadence with a hole in its time basis (1.40 to 1.90 s),
    # one NaN Zeff value (1.20 s) and one Zeff above Z (1.30 s)
    ψ = collect(range(0.0, 1.1, 56))
    t_ms = [collect(1000.0:20.0:1400.0); collect(1900.0:20.0:2200.0)]
    nr, nt = length(ψ), length(t_ms)
    zeff = fill(2.0, nr, nt)
    zeff[10, findfirst(==(1200.0), t_ms)] = NaN
    zeff[40, findfirst(==(1300.0), t_ms)] = 6.0000001
    path = joinpath(mktempdir(), "IDA_123456_.cdf")
    FUSE.HDF5.h5open(path, "w") do f
        f["time"] = t_ms
        f["psi_n"] = ψ
        f["n_e"] = [5e19 * (1 - 0.8x) for x in ψ, _ in 1:nt]
        f["T_e"] = [3e3 * (1 - 0.9x) + 10 for x in ψ, _ in 1:nt]
        f["T_12C6"] = [2.5e3 * (1 - 0.9x) + 10 for x in ψ, _ in 1:nt]
        f["Zeff"] = zeff
        f["Zeff_err"] = fill(0.2, nr, nt)
        f["q"] = [1.0 + 2x^2 for x in ψ, _ in 1:nt]
    end

    # core_profiles as a fit would leave them: flat 111 eV, D and C
    cp_times = [0.9 + 0.02 * i for i in 0:70]
    function fitted_dd()
        dd = IMAS.dd()
        ρ = collect(range(0.0, 1.0, 21))
        for t in cp_times
            cp1d = resize!(dd.core_profiles.profiles_1d, t)
            cp1d.grid.rho_tor_norm = ρ
            cp1d.electrons.density_thermal = fill(1e19, 21)
            cp1d.electrons.temperature = fill(111.0, 21)
            resize!(cp1d.ion, 2)
            IMAS.ion_element!(cp1d.ion[1], :D)
            IMAS.ion_element!(cp1d.ion[2], :C)
            for (ion, n) in zip(cp1d.ion, (0.94e19, 0.01e19))
                ion.density_thermal = fill(n, 21)
                ion.temperature = fill(111.0, 21)
            end
        end
        return dd
    end
    Te0(dd, t) = dd.core_profiles.profiles_1d[argmin(abs.(cp_times .- t))].electrons.temperature[1]
    is_fit(dd, t) = Te0(dd, t) == 111.0

    dd = fitted_dd()
    r = @test_logs (:warn, r"dropped 1 unusable") (:warn, r"kept the fit on") (:warn, r"leaves no main ions") match_mode = :any FUSE.apply_ida_lite_profiles!(
        dd, path; rotation=false, bad_times=[1.04, 1.06, 1.08])

    # the slice with a NaN Zeff is not used, and nothing non-finite reaches core_profiles
    @test r.unusable_times ≈ [1.2]
    for cp1d in dd.core_profiles.profiles_1d
        @test all(isfinite, cp1d.electrons.density_thermal) && all(isfinite, cp1d.electrons.temperature)
        @test all(ion -> all(isfinite, ion.density_thermal) && all(isfinite, ion.temperature), cp1d.ion)
    end
    # its neighbours bridge it (a single dropped slice), with main ions as Zeff = 2 gives them
    @test !is_fit(dd, 1.2)
    cp1d = dd.core_profiles.profiles_1d[argmin(abs.(cp_times .- 1.2))]
    @test cp1d.ion[1].density_thermal[1] ≈ 0.8 * cp1d.electrons.density_thermal[1] rtol = 1e-6
    @test r.zeff_clamped == (; below_1=0, at_or_above_Z=1)

    # no slice is replaced from further away than the limit (here the file's 20 ms step)
    @test r.max_time_distance ≈ 0.02
    @test maximum(abs, r.m.dt_used) <= 0.02 + 1e-6
    # the fit is kept in the hole of the file, in the hole the bad times leave, and outside the coverage
    @test is_fit(dd, 1.6) && is_fit(dd, 1.06) && is_fit(dd, 0.9) && is_fit(dd, 2.3)
    @test !is_fit(dd, 1.0) && !is_fit(dd, 1.4) && !is_fit(dd, 1.9) && !is_fit(dd, 2.2)
    @test all(t -> 1.42 < t < 1.88 || 1.04 < t < 1.08, r.m.too_far) && length(r.m.too_far) == 23

    # the replay reports those steps as a gap, not as a pairing failure, also with strict pairing
    dd = fitted_dd()
    sim = collect(1.0:0.1:2.2)
    r = FUSE.apply_ida_lite_profiles!(dd, path; rotation=false, sim_times=sim, strict_pairing=true)
    outcome = Dict(round(p.t_sim; digits=1) => p.outcome for p in r.pairing)
    @test outcome[1.6] === :fit_in_gap && outcome[1.3] === :source && outcome[2.0] === :source
    prov = FUSE.ida_lite_provenance(r)
    @test prov["n_kept_too_far"] == length(r.m.too_far) == 22
    @test prov["max_abs_dt_used"] <= 0.02 + 1e-6 && prov["max_time_distance"] ≈ 0.02
    @test prov["n_zeff_below_1"] == 0 && prov["n_zeff_at_or_above_Z"] == 1

    # no limit: the hole is filled from its edges, as far away as it takes
    dd = fitted_dd()
    r = FUSE.apply_ida_lite_profiles!(dd, path; rotation=false, max_time_distance=Inf)
    @test isempty(r.m.too_far) && !is_fit(dd, 1.6) && maximum(abs, r.m.dt_used) > 0.2
end
