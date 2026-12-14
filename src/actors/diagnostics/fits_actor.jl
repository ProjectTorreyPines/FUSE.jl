#= ================ =#
#  ActorFitProfiles  #
#= ================ =#
@actor_parameters_struct ActorFitProfiles{T} begin
    #== actor parameters ==#
    time_averaging::Entry{Float64} = Entry{Float64}("s", "Time averaging window")
    rho_averaging::Entry{Float64} = Entry{Float64}("-", "rho averaging window")
    rho_grid::Entry{Int} = Entry{Int}("-", "Number of points in rho"; default=101)
    time_basis_ids::Switch{Symbol} = Switch{Symbol}([:equilibrium, :core_profiles], "-", "Time basis to use"; default=:core_profiles)
    use_interferometer::Entry{Bool} = Entry{Bool}("-", "Scale thomson scattering density based on interferometer measurements"; default=true)
    #== display and debugging parameters ==#
end

mutable struct ActorFitProfiles{D,P} <: CompoundAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorFitProfiles{P}}
    act::ParametersAllActors{P}
    bad_time_slices::Union{Nothing,BadTimeSlices}
    function ActorFitProfiles(dd::IMAS.DD{D}, par::FUSEparameters__ActorFitProfiles{P}, act::ParametersAllActors{P};
        bad_time_slices::Union{Nothing,BadTimeSlices}=nothing, kw...) where {D<:Real,P<:Real}
        logging_actor_init(ActorFitProfiles)
        par = OverrideParameters(par; kw...)
        return new{D,P}(dd, par, act, bad_time_slices)
    end
end

"""
    ActorFitProfiles(dd::IMAS.DD, act::ParametersAllActors; kw...)

Fits experimental diagnostic data from Thomson scattering and charge exchange recombination spectroscopy to create smooth plasma profiles.

This actor performs several key operations:

  - Identifies and removes outliers from raw diagnostic data using adaptive algorithms
  - Time-averages diagnostic measurements within specified windows
  - Fits electron temperature (Te), electron density (ne), ion temperature (Ti), and ion density profiles
  - Optionally scales Thomson scattering density based on interferometer measurements
  - Enforces quasi-neutrality and provides smooth, consistent profiles on a common radial grid

The resulting fitted profiles are stored in `dd.core_profiles.profiles_1d[]` and provide the foundation for physics modeling.

With `bad_time_slices` ([`BadTimeSlices`](@ref)), a calibration time the interferometer chords cannot be traced
through is left out of the Thomson-interferometer calibration and recorded, instead of failing the fit.
"""
function ActorFitProfiles(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorFitProfiles(dd, act.ActorFitProfiles, act; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function _step(actor::ActorFitProfiles{D,P}) where {D<:Real,P<:Real}
    dd = actor.dd
    par = actor.par

    # parameters and switches
    time_basis = getproperty(dd, par.time_basis_ids).time
    rho_tor_norm = range(0.0, 1.0, par.rho_grid)
    rho_tor_norm12 = 0.1:(rho_tor_norm[2]-rho_tor_norm[1]):1.2
    smooth1 = 0.1
    smooth2 = par.rho_averaging

    # set aside original raw data, since we'll be overwriting it internally
    dd1 = IMAS.dd{D}()
    for field in (:thomson_scattering, :charge_exchange)
        setproperty!(dd1, field, deepcopy(getproperty(dd, field)))
    end

    # identify outliers on raw data
    for experimental_ids in (dd.thomson_scattering, dd.charge_exchange)
        tg = IMAS.time_groups(experimental_ids; min_channels=0)
        IMAS.adaptive_outlier_removal!(tg; min_channels=5, threshold=3.0, adaptivity=:variance_gradient)
    end

    # disregard divertor thomson (D3D specific! need to generalize)
    for (k, ch) in reverse!(collect(enumerate(dd.thomson_scattering.channel)))
        if contains(lowercase(ch.name), "divertor")
            popat!(dd.thomson_scattering.channel, k)
        end
    end

    # empty core_profiles
    empty!(dd.core_profiles)
    for time0 in time_basis
        cp1d = resize!(dd.core_profiles.profiles_1d, time0)
        cp1d.grid.rho_tor_norm = rho_tor_norm
        bulk_ion, imp_ion = resize!(cp1d.ion, 2)
        IMAS.ion_element!(bulk_ion, :D)
        IMAS.ion_element!(imp_ion, :C)
    end
    dd.core_profiles.time = time_basis

    # time average TS data
    time_basis_average!(dd.thomson_scattering, time_basis, par.time_averaging)

    # fit Te in log space to guarantee positivity
    itp_te = IMAS.fit2d(Val(:t_e), dd; transform=x -> log(abs(x)))
    # one Triangle() per interpolant: it caches per-triangle coefficients and, when reused, only checks
    # the triangle count, so one shared between interpolants reads another triangulation's cache
    m_te = IMAS.NaturalNeighbours.Triangle()
    for (kt, time0) in enumerate(time_basis)
        cp1d = dd.core_profiles.profiles_1d[kt]
        data = itp_te(rho_tor_norm12, range(time0, time0, length(rho_tor_norm12)); method=m_te)
        cp1d.electrons.temperature = exp.(IMAS.fit1d(rho_tor_norm12, data, rho_tor_norm; smooth1, smooth2).fit)
    end

    # scale thomson scattering density based on interferometer measurements
    if par.use_interferometer && !isempty(dd.interferometer.channel)
        n_points = 101
        interferometer_calibration_times = time_basis[1:2:end]

        # identify thomson scattering subsystems
        ts_subsystems_mapper = Dict{String,Vector{Int}}()
        for (kch, ch) in enumerate(dd.thomson_scattering.channel)
            subsystem_name = IMAS.extract_subsystem_from_channel_name(ch.name)
            if subsystem_name ∉ keys(ts_subsystems_mapper)
                ts_subsystems_mapper[subsystem_name] = Int[]
            end
            push!(ts_subsystems_mapper[subsystem_name], kch)
        end

        # interpolate experimental measurements at calibration times
        experiments =
            [IMAS.linear_interp1d(ch_data.n_e_line_average.time, ch_data.n_e_line_average.data).(interferometer_calibration_times) for ch_data in dd.interferometer.channel]

        # evaluate rho,ne at the calibration times for each thomson scattering channel
        itp_ne = IMAS.fit2d(Val(:n_e), dd; transform=abs)
        nes = Vector{D}[]
        chρs = Vector{D}[]
        chr = D[ch.position.r for ch in dd.thomson_scattering.channel]
        chz = D[ch.position.z for ch in dd.thomson_scattering.channel]
        for time0 in interferometer_calibration_times
            i = IMAS.nearest_causal_time(dd.equilibrium.time, time0; bounds_error=false).index
            eqt = dd.equilibrium.time_slice[i]
            r, z, RHO_interpolant = IMAS.ρ_interpolant(eqt)
            ρ = RHO_interpolant.(chr, chz)
            data = itp_ne(ρ, range(time0, time0, length(ρ)))
            push!(chρs, ρ)
            push!(nes, data)
        end
        # the times the calibration uses get names of their own: reassigning the arrays above would box them in `cost`
        usable = fill(true, length(interferometer_calibration_times))
        if actor.bad_time_slices !== nothing
            map!(usable, eachindex(interferometer_calibration_times)) do kt
                eqt = dd.equilibrium.time_slice[interferometer_calibration_times[kt]]
                index = sortperm(chρs[kt])
                try
                    foreach(ch -> IMAS.line_average(eqt, nes[kt][index], chρs[kt][index], ch.line_of_sight; n_points), dd.interferometer.channel)
                    return true
                catch e
                    slice_failure(e) || rethrow()
                    log_slice_failure("interferometer calibration failed at $(interferometer_calibration_times[kt]) s", e, catch_backtrace())
                    record!(actor.bad_time_slices, interferometer_calibration_times[kt], "interferometer calibration", e, "not used for the calibration")
                    return false
                end
            end
        end
        calibration_times, calibration_nes, calibration_chρs = interferometer_calibration_times[usable], nes[usable], chρs[usable]
        calibration_experiments = [experiment[usable] for experiment in experiments]

        # optimization scales density for groups of thomson scattering channels
        function cost(scales0)
            scales = 1.0 .+ scales0
            data = deepcopy(calibration_nes)
            c_simulated = Float64[]
            c_continuity = Float64[]
            for (kt, time0) in enumerate(calibration_times)
                for (kch, subsystem) in enumerate(keys(ts_subsystems_mapper))
                    data[kt][ts_subsystems_mapper[subsystem]] .*= scales[kch]
                end
                eqt = dd.equilibrium.time_slice[time0]
                index = sortperm(calibration_chρs[kt])

                # synthetic line average density from Thomson should match measured one from interferometer
                for (kch, ch) in enumerate(dd.interferometer.channel)
                    density_thermal = IMAS.line_average(eqt, data[kt][index], calibration_chρs[kt][index], ch.line_of_sight; n_points)
                    simulation = density_thermal.line_average
                    push!(c_simulated, norm((calibration_experiments[kch][kt] .- simulation) ./ calibration_experiments[kch][kt]))
                end

                # profiles continuity: we want to minimize jumps in the profile
                tmp = sum(abs.(diff(data[kt][index]))) / sum(data[kt])
                push!(c_continuity, tmp)
            end
            return sqrt(norm(c_simulated)^2 + norm(c_continuity)^2)
        end
        n_subsystems = length(ts_subsystems_mapper)
        res = Optim.optimize(cost, fill(-0.05, n_subsystems), fill(0.05, n_subsystems), fill(0.0, n_subsystems), Optim.Fminbox(Optim.NelderMead()))
        if !Optim.converged(res)
            @warn "Thomson-interferometer calibration optimization did not converge; using unit scales"
        end

        # scale raw data in thomson_scattering IDS
        scales = Optim.converged(res) ? 1.0 .+ res.minimizer : ones(n_subsystems)
        scales_string = join(["$subsystem_name=$(@sprintf("%3.3f",scale))" for (subsystem_name, scale) in zip(keys(ts_subsystems_mapper), scales)], ", ")
        @info "Thomson subsystems scaled to match interferometer measurements: $scales_string"
        for (kch, subsystem) in enumerate(keys(ts_subsystems_mapper))
            for chnum in ts_subsystems_mapper[subsystem]
                dd.thomson_scattering.channel[chnum].n_e.data .*= scales[kch]
                dd1.thomson_scattering.channel[chnum].n_e.data .*= scales[kch]
            end
        end
    end

    # fit ne in log space to guarantee positivity
    itp_ne = IMAS.fit2d(Val(:n_e), dd; transform=x -> log(abs(x)))
    m_ne = IMAS.NaturalNeighbours.Triangle()
    for (k, time0) in enumerate(time_basis)
        cp1d = dd.core_profiles.profiles_1d[k]
        data = itp_ne(rho_tor_norm12, range(time0, time0, length(rho_tor_norm12)); method=m_ne)
        cp1d.electrons.density_thermal = exp.(IMAS.fit1d(rho_tor_norm12, data, rho_tor_norm; smooth1, smooth2).fit)
        IMAS.unfreeze!(cp1d.electrons, :density)
    end

    # time average CER data
    time_basis_average!(dd.charge_exchange, time_basis, par.time_averaging)

    # # fit Zeff
    # itp_zeff = IMAS.fit2d(Val(:zeff), dd; transform=x -> abs(max(x, 1.0) - 1.0))
    # for (k, time0) in enumerate(time_basis)
    #     cp1d = dd.core_profiles.profiles_1d[k]
    #     data = itp_zeff(rho_tor_norm12, range(time0, time0, length(rho_tor_norm12)); method) .+ 1.0
    #     cp1d.zeff = IMAS.fit1d(rho_tor_norm12, data, rho_tor_norm; smooth1, smooth2).fit
    # end

    # fit ni in log space to guarantee positivity (mirrors the ne and Ti fits above).
    # With a linear-space fit1d the smoothing spline can undershoot below zero wherever
    # CER coverage is thin -- on shot 208869 it returned a negative carbon density over
    # rho < 0.22, which the quasi-neutrality clip below cannot repair (it only clips from
    # above, to keep n_D >= 0) and which then throws in sivukhin_fraction during ActorSimpleNB.
    itp_nimp = IMAS.fit2d(Val(:n_i_over_n_e), dd; transform=x -> log(max(abs(x), 1e-6)))
    m_nimp = IMAS.NaturalNeighbours.Triangle()
    for (k, time0) in enumerate(time_basis)
        cp1d = dd.core_profiles.profiles_1d[k]
        bulk_ion = cp1d.ion[1]
        imp_ion = cp1d.ion[2]

        # log(n_i/n_e) + log(n_e) = log(n_i): stay in log space all the way through fit1d
        data = itp_nimp(rho_tor_norm12, range(time0, time0, length(rho_tor_norm12)); method=m_nimp)
        data .+= itp_ne(rho_tor_norm12, range(time0, time0, length(rho_tor_norm12)); method=m_ne)
        n_i = exp.(IMAS.fit1d(rho_tor_norm12, data, rho_tor_norm; smooth1, smooth2).fit)

        bulk_ion.density_thermal = zero(rho_tor_norm)
        imp_ion.density_thermal = n_i
        IMAS.unfreeze!(bulk_ion, :density)
        IMAS.unfreeze!(imp_ion, :density)
    end
    
    # fit Ti in log space to guarantee positivity (prevents avgZ DomainError)
    itp_ti = IMAS.fit2d(Val(:t_i), dd; transform=x -> log(abs(x)))
    m_ti = IMAS.NaturalNeighbours.Triangle()
    for (k, time0) in enumerate(time_basis)
        cp1d = dd.core_profiles.profiles_1d[k]
        data = itp_ti(rho_tor_norm12, range(time0, time0, length(rho_tor_norm12)); method=m_ti)
        ti = exp.(IMAS.fit1d(rho_tor_norm12, data, rho_tor_norm; smooth1, smooth2).fit)
        for ion in cp1d.ion
            ion.temperature = ti
        end
    end

    # quasi neutrality
    for (k, time0) in enumerate(time_basis)
        cp1d = dd.core_profiles.profiles_1d[k]
        # CER and Thomson are independent diagnostics and can be inconsistent at the edge.
        # Clip each impurity density against the remaining electron budget after accounting
        # for all other impurities, so that n_D >= 0 after enforce_quasi_neutrality!.
        ne = cp1d.electrons.density_thermal
        for ion in cp1d.ion
            if !IMAS.is_hydrogenic(ion) && !ismissing(ion, :density_thermal)
                # sum charge from all OTHER impurities
                other_charge = zeros(length(ne))
                for other in cp1d.ion
                    if other !== ion && !IMAS.is_hydrogenic(other) && !ismissing(other, :density_thermal)
                        other_charge .+= other.density_thermal .* IMAS.avgZ(other)
                    end
                end
                # electron budget remaining for this impurity
                ne_remaining = ne .- other_charge
                Z_imp = IMAS.avgZ(ion)
                ion.density_thermal = min.(ion.density_thermal, ne_remaining ./ Z_imp .* 0.99)
            end
        end
        IMAS.enforce_quasi_neutrality!(cp1d, :D)
    end

    # fit ωtor
    itp_ωtor = IMAS.fit2d(Val(:ω_tor), dd)
    m_ωtor = IMAS.NaturalNeighbours.Triangle()
    for (k, time0) in enumerate(time_basis)
        cp1d = dd.core_profiles.profiles_1d[k]
        data = itp_ωtor(rho_tor_norm12, range(time0, time0, length(rho_tor_norm12)); method=m_ωtor)
        ωtor = IMAS.fit1d(rho_tor_norm12, data, rho_tor_norm; smooth1, smooth2).fit
        # the charge exchange rotation is that of the measured impurity (the same ion as the impurity density above);
        # the ExB rotation and the rotation of the other ions follow from it by radial force balance
        for ion in cp1d.ion
            IMAS.unfreeze!(ion, :rotation_frequency_tor)
        end
        IMAS.unfreeze!(cp1d, :rotation_frequency_tor_sonic)
        cp1d.ion[2].rotation_frequency_tor = ωtor
    end

    # restore the original raw data [still compensated for interferometer!]
    # (comment this out to see what data the fitting routine saw)
    for field in (:thomson_scattering, :charge_exchange)
        setproperty!(dd, field, getproperty(dd1, field))
    end

    return actor
end

function time_basis_average!(experimental_ids::IMAS.IDS, time_basis::Vector{Float64}, time_averaging::Float64)
    tg = IMAS.time_dependent_leaves(experimental_ids)
    # keyed by identity: IDSs compare by content, so two channels with equal records would share one entry
    # and one of them would keep its old time base
    times_coords = IdDict{IMAS.IDS,IMAS.Coordinate}()
    for group in values(tg)
        for leaf in group
            data = IMAS.smooth_by_convolution(leaf.ids, leaf.field, time_basis; window_size=time_averaging)
            setproperty!(leaf.ids, leaf.field, data)
            time_coord = IMAS.time_coordinate(leaf.ids, leaf.field)
            times_coords[time_coord.ids] = time_coord
        end
    end
    for time_coord in values(times_coords)
        setproperty!(time_coord.ids, time_coord.field, time_basis)
    end
end