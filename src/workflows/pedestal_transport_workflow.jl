"""
    workflow_pedestal_transport(
        ini::ParametersAllInits,
        act::ParametersAllActors,
        w_ped::Real,
        Te_ped::Real;
        nrhos::Int=5,
        mars_n_tors::AbstractVector{<:Integer}=Int[],
        mars_dir::AbstractString="",
        mars_kw...)

Initializes a plasma with a given pedestal width `w_ped` and pedestal electron temperature
`Te_ped`, converges equilibrium and current, and evaluates the turbulent fluxes on `nrhos`
radial locations placed across the pedestal (from `1-0.75*w_ped` to `1-0.25*w_ped`).

With a non-empty `mars_n_tors`, it then looks for the most unstable ideal-MHD mode of each
toroidal mode number with [`ActorMars`](@ref) (`eigenvalue_search=:most_unstable`, see
[`pedestal_mars_stability`](@ref), which `mars_kw` are passed to), in `mars_dir/n<n>`
(temporary directories if `mars_dir` is empty). MARS runs on copies of `dd`, so the returned
`dd` is the one the fluxes were computed on. A MARS failure for one `n` is reported as
`status = "error"` instead of failing the point.

Returns `(dd, Qe, stability)` where `Qe` is the electron energy flux profile on the transport
grid and `stability` the vector of per-`n` results of [`pedestal_mars_stability`](@ref)
(empty without `mars_n_tors`).
"""
function workflow_pedestal_transport(
    ini::ParametersAllInits,
    act::ParametersAllActors,
    w_ped::Real,
    Te_ped::Real;
    nrhos::Int=5,
    mars_n_tors::AbstractVector{<:Integer}=Int[],
    mars_dir::AbstractString="",
    mars_kw...)

    ini = deepcopy(ini)
    act = deepcopy(act)

    ini.core_profiles.w_ped = w_ped
    ini.core_profiles.Te_ped = Te_ped

    rhos = 1.0 .- range(0.75 * w_ped, 0.25 * w_ped; length=nrhos)
    act.ActorFluxCalculator.rho_transport = rhos
    act.ActorTGLF.rho_transport = rhos

    dd = init(ini, act)

    act.ActorCurrent.ip_from = :core_profiles
    act.ActorCurrent.vloop_from = :core_profiles

    ActorEquilibrium(dd, act; ip_from=:core_profiles)
    latest_equilibrium_grids!(dd)
    ActorCurrent(dd, act)

    ActorEquilibrium(dd, act; ip_from=:core_profiles)
    latest_equilibrium_grids!(dd)

    ActorFluxCalculator(dd, act)

    Qe = dd.core_transport.model[1].profiles_1d[1].electrons.energy.flux

    stability = map(mars_n_tors) do n
        run_dir = isempty(mars_dir) ? "" : joinpath(mars_dir, "n$n")
        try
            return pedestal_mars_stability(dd, act, n; save_dir=run_dir, mars_kw...)
        catch e
            @warn "MARS n=$n failed$(isempty(run_dir) ? "" : " in $run_dir"): $(sprint(showerror, e))"
            return _mars_failed_result(n)
        end
    end

    return dd, Qe, stability
end

"""
    workflow_pedestal_transport_scan(
        ini::ParametersAllInits,
        act::ParametersAllActors;
        Tepeds::AbstractVector{<:Real},
        w_peds::AbstractVector{<:Real},
        nrhos::Int=5,
        ntasks::Int=Base.Threads.nthreads(),
        mars_n_tors::AbstractVector{<:Integer}=Int[],
        save_dir::AbstractString="",
        results_file::AbstractString="",
        mars_kw...)

Scans [`workflow_pedestal_transport`](@ref) over the `w_peds` × `Tepeds` grid.

Returns a named tuple `(dds, Qes, w_peds, Tepeds, failures, n_tors, gammas, statuses, stability)` where:

  - `dds[iw, it]` is the `dd` of each successful run (`#undef` where the run failed or was
    read back from `results_file`)
  - `Qes[:, iw, it]` is the electron energy flux profile (zeros where the run failed)
  - `failures` lists the `(iw, it, exception)` of the runs that errored out
  - `gammas[k, iw, it]` is the MARS growth rate `γτ_A` of the most unstable mode with
    `n = n_tors[k]` (NaN if none was found), `statuses[k, iw, it]` how it was classified
    (see [`search_most_unstable!`](@ref)) and `stability[k, iw, it]` the full result

With `save_dir`, the MARS runs of each point go to `save_dir/w<w_ped>_Te<Te_ped>/n<n>`.
With `results_file`, each finished point appends one CSV row per `n` (or one row with
`n = 0` without MARS) as soon as it is done, and points already in the file are not rerun,
so a scan that was interrupted can be restarted where it stopped.

Runs are dispatched concurrently with `asyncmap`, which overlaps the runs while they are
blocked on external codes (TGLF, CHEASE, MARS); set `ntasks=1` to run serially. Memory, not
cores, usually limits `ntasks` when MARS is on: one MARS run needs ~15 GB at n=5 and
~40-60 GB at n=10.
"""
function workflow_pedestal_transport_scan(
    ini::ParametersAllInits,
    act::ParametersAllActors;
    Tepeds::AbstractVector{<:Real},
    w_peds::AbstractVector{<:Real},
    nrhos::Int=5,
    ntasks::Int=Base.Threads.nthreads(),
    mars_n_tors::AbstractVector{<:Integer}=Int[],
    save_dir::AbstractString="",
    results_file::AbstractString="",
    mars_kw...)

    nn = length(mars_n_tors)
    dds = Matrix{IMAS.dd}(undef, length(w_peds), length(Tepeds))
    Qes = zeros(nrhos, length(w_peds), length(Tepeds))
    gammas = fill(NaN, nn, length(w_peds), length(Tepeds))
    statuses = fill("", nn, length(w_peds), length(Tepeds))
    stability = Array{Any}(nothing, nn, length(w_peds), length(Tepeds))
    failures = Tuple{Int,Int,Any}[]

    done = isempty(results_file) ? Dict{Tuple{Float64,Float64},Vector{Dict{String,String}}}() : _read_scan_results(results_file)
    params = [(iw, it, w_ped, Te_ped) for (iw, w_ped) in enumerate(w_peds), (it, Te_ped) in enumerate(Tepeds)]
    todo = filter(p -> !haskey(done, (Float64(p[3]), Float64(p[4]))), vec(params))
    for (iw, it, w_ped, Te_ped) in params
        rows = get(done, (Float64(w_ped), Float64(Te_ped)), nothing)
        rows === nothing && continue
        Qe = parse.(Float64, split(rows[1]["Qe"], ";"))
        length(Qe) == nrhos && (Qes[:, iw, it] = Qe)
        for row in rows, (k, n) in enumerate(mars_n_tors)
            parse(Int, row["n"]) == n || continue
            gammas[k, iw, it] = parse(Float64, row["gamma"])
            statuses[k, iw, it] = row["status"]
        end
    end
    length(todo) < length(params) && @info "$(length(params) - length(todo)) of $(length(params)) points read back from $results_file"

    results = asyncmap(todo; ntasks) do (iw, it, w_ped, Te_ped)
        try
            @info "Running iw=$iw/$(length(w_peds)) it=$it/$(length(Tepeds))"
            t0 = time()
            mars_dir = isempty(save_dir) ? "" : joinpath(save_dir, "w$(w_ped)_Te$(Te_ped)")
            dd, Qe, stab = workflow_pedestal_transport(ini, act, w_ped, Te_ped; nrhos, mars_n_tors, mars_dir, mars_kw...)
            isempty(results_file) || _append_scan_results(results_file, w_ped, Te_ped, Qe, stab, (time() - t0) / 60)
            return (iw, it, dd, Qe, stab, nothing)
        catch e
            @warn "Failed for iw=$iw it=$it: $(sprint(showerror, e))"
            return (iw, it, nothing, nothing, nothing, e)
        end
    end

    for (iw, it, dd, Qe, stab, err) in results
        if err === nothing
            dds[iw, it] = dd
            Qes[:, iw, it] = Qe
            for (k, s) in enumerate(stab)
                gammas[k, iw, it] = s.gamma
                statuses[k, iw, it] = s.status
                stability[k, iw, it] = s
            end
        else
            push!(failures, (iw, it, err))
        end
    end

    return (dds=dds, Qes=Qes, w_peds=collect(w_peds), Tepeds=collect(Tepeds), failures=failures,
        n_tors=collect(mars_n_tors), gammas=gammas, statuses=statuses, stability=stability)
end

# ---------------------------------------------------------------- MARS stability of one point

"""
    pedestal_mars_stability(dd::IMAS.dd, act::ParametersAllActors, n_tor::Integer;
        save_dir="", chease_overrides=(;), mars_overrides=MarsOverrides(), save_plots=true, kw...)

Most unstable ideal-MHD mode of toroidal mode number `n_tor` for a pedestal equilibrium: one
[`ActorMars`](@ref) with `eigenvalue_search=:most_unstable` on a copy of `dd`, in `save_dir`,
with the settings of the MARS pedestal scans (everything else from `act.ActorMars`):

  - CHEASE: radial mesh packed at the `q = m/n` surfaces (`NMESHA=5, NTOR=n`), `NPSI=300`,
    vacuum mesh `NV=100, REXT=1.5, NVEXP=3`, `NCHI ≥ 400` and `≥ 4·(M2+2)` (`chease_nchi_per_m=4`)
  - MARS: ideal MHD (`IVISC=0, PVISC=0`), harmonics `M1=-10 … M2=⌈n·q_max⌉+10`
    (`m_max_margin=10`), `NV=100`, `NVACJ=1`, `NITMAX=40`, first shift 0.1

`chease_overrides`/`mars_overrides` go on top of these, and `kw` are ActorMars parameters
(e.g. `search_shift_weak`, `growth_rate_guess`, `m_max_margin`). With `save_plots`, the mode
plots `mode_RZ.png` and `harmonics_xi.png` are written to `save_dir`.

Returns `actor.search` (see [`search_most_unstable!`](@ref)) with `n`, `nchi`, `m2`, `inv_err`
(MARS "CHECK OF INVERSION") and the `q0`, `q95`, `qedge` of the CHEASE equilibrium added.
"""
function pedestal_mars_stability(
    dd::IMAS.dd,
    act::ParametersAllActors,
    n_tor::Integer;
    save_dir::AbstractString="",
    chease_overrides::NamedTuple=(;),
    mars_overrides::MarsOverrides=MarsOverrides(),
    save_plots::Bool=true,
    kw...)

    chease_kw = merge((NMESHA=5, NTOR=n_tor, NPSI=300, NCHI=400, REXT=1.5, NVEXP=3, NV=100), chease_overrides)
    mo = MarsOverrides()
    merge!(mo.BASIC, Dict{Symbol,Any}(:RNTOR => -float(n_tor), :M1 => -10, :NV => 100, :IVISC => 0, :PVISC => 0.0, :NITMAX => 40))
    mo.NUMERIC[:NVACJ] = 1
    for block in fieldnames(MarsOverrides)
        merge!(getfield(mo, block), getfield(mars_overrides, block))
    end
    run_dir = isempty(save_dir) ? "" : abspath(save_dir)
    isempty(run_dir) || mkpath(run_dir)
    par_kw = merge((save_dir=run_dir, clear_workdir=false, do_plot=false, run_equilibrium=true, run_MHD=true,
        eigenvalue_search=:most_unstable, m_max_margin=10, chease_nchi_per_m=4, growth_rate_guess=[0.1, 0.0]), NamedTuple(kw))

    actor = ActorMars(deepcopy(dd), act; chease_overrides=chease_kw, mars_overrides=mo, par_kw...)

    s = actor.search
    save_plots && !isnan(s.gamma) && _mars_save_mode_plots(actor)
    eq1d = actor.dd.equilibrium.time_slice[].profiles_1d
    return merge((n=Int(n_tor),), s, (nchi=actor.chease_inputs.NCHI, m2=actor.mars_inputs.BASIC.M2,
        inv_err=actor.mars_outputs.inversion_error, q0=eq1d.q[1], q95=IMAS.interp1d(eq1d.psi_norm, eq1d.q).(0.95), qedge=eq1d.q[end]))
end

function _mars_save_mode_plots(actor::ActorMars)
    try
        Plots.savefig(Plots.plot(actor.dd.mhd_linear), joinpath(actor.par.save_dir, "mode_RZ.png"))
        Plots.savefig(Plots.plot(actor; quantity=:xi), joinpath(actor.par.save_dir, "harmonics_xi.png"))
    catch e
        @info "MARS mode plots failed: $(sprint(showerror, e))"
    end
end

# ---------------------------------------------------------------- scan checkpoint file

const _SCAN_RESULT_COLUMNS = ["w_ped", "Te_ped", "n", "status", "gamma", "omega", "sigma", "iters",
    "gamma_certified_below", "gamma_upper", "edge_fraction", "psin_peak", "core", "n_mars_runs",
    "nchi", "m2", "inv_err", "q0", "q95", "qedge", "minutes", "Qe"]

const _SCAN_RESULTS_LOCK = ReentrantLock()

_mars_failed_result(n; status="error") = (n=Int(n), status=status, gamma=NaN, omega=NaN, sigma=NaN, iters=0,
    gamma_certified_below=NaN, gamma_upper=NaN, edge_fraction=NaN, psin_peak=NaN, core=false, n_mars_runs=0,
    nchi=0, m2=0, inv_err=NaN, q0=NaN, q95=NaN, qedge=NaN)

function _append_scan_results(file::AbstractString, w_ped, Te_ped, Qe, stability, minutes)
    rows = isempty(stability) ? [_mars_failed_result(0; status="")] : stability
    lock(_SCAN_RESULTS_LOCK) do
        new = !isfile(file) || filesize(file) == 0
        mkpath(dirname(abspath(file)))
        open(file, "a") do io
            new && println(io, join(_SCAN_RESULT_COLUMNS, ","))
            for s in rows
                vals = Any[w_ped, Te_ped, s.n, s.status, s.gamma, s.omega, s.sigma, s.iters, s.gamma_certified_below,
                    s.gamma_upper, s.edge_fraction, s.psin_peak, s.core, s.n_mars_runs, s.nchi, s.m2, s.inv_err,
                    s.q0, s.q95, s.qedge, round(minutes; digits=1), join(Qe, ";")]
                println(io, join(vals, ","))
            end
        end
    end
end

"Rows of a scan checkpoint file grouped by `(w_ped, Te_ped)`."
function _read_scan_results(file::AbstractString)
    done = Dict{Tuple{Float64,Float64},Vector{Dict{String,String}}}()
    isfile(file) || return done
    L = readlines(file)
    isempty(L) && return done
    hdr = split(L[1], ",")
    for l in L[2:end]
        isempty(strip(l)) && continue
        row = Dict(String(h) => String(v) for (h, v) in zip(hdr, split(l, ",")))
        push!(get!(done, (parse(Float64, row["w_ped"]), parse(Float64, row["Te_ped"])), Dict{String,String}[]), row)
    end
    return done
end
