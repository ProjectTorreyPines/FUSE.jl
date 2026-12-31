# Check if specific test files are requested via ARGS
if !isempty(ARGS)
    for testfile in ARGS
        @info "Running test file: $testfile"
        include(testfile)
    end
else
    # Default behavior: run all tests

    # Conditionally run extension tests if environment variable is set.
    if get(ENV, "FUSE_WITH_EXTENSIONS", "false") == "true"
        using Pkg
        Pkg.add("ThermalSystemModels")
        using ThermalSystemModels
        Pkg.add(url="https://github.com/OpenFUSIONToolkit/GPEC.git", rev="v2.0.1")
        using GeneralizedPerturbedEquilibrium
    end

    include("runtests_warmup.jl")

    include("runtests_basics.jl")

    include("runtests_d3d_nbi_fraction_avg.jl")
    include("runtests_bad_time_slices.jl")
    include("runtests_d3d_efit_fallback.jl")
    include("runtests_dynamic_plasma_replay_first.jl")
    include("runtests_simplenb_energy_components.jl")
    include("runtests_sawteeth_flatten_bootstrap.jl")
    include("runtests_qed_sawtooth_crash.jl")
    include("runtests_simplenb_axis_regularization.jl")
    include("runtests_simplenb_power_fractions.jl")
    include("runtests_pedestal_lh_power_model.jl")
    include("runtests_pedestal_nn_live_inputs.jl")
    include("runtests_fit_time_average.jl")
    include("runtests_finn_relax.jl")
    include("runtests_neucg.jl")

    include("runtests_cases.jl")

    include("runtests_actors.jl")

    include("runtests_init_expressions.jl")

    # Conditionally run extension tests if environment variable is set.
    if get(ENV, "FUSE_WITH_EXTENSIONS", "false") == "true"
        include("runtests_study.jl")
        include("runtests_gpec.jl")
    end

    include("runtests_study_database.jl")

    # forward-mode AD: whole actors on a dual-typed dd, every derivative against finite differences
    include("runtests_dual_actors.jl")

    # Julia graph of the pedestal predictor network (random weights, synthetic sequences)
    include("runtests_pedestal_nn_graph.jl")
    
    println(FUSE.timer)
end
