using FUSE
using Test

# Inputs of the pedestal predictors from the live records in dd._aux (`source = :zmq`): synthetic records only

@testset "pedestal predictor inputs from live records" begin
    period = 0.05
    record!(aux, key, t, v) = (haskey(aux, key) || (aux[key] = (times=Float64[], values=typeof(v)[])); push!(aux[key].times, t); push!(aux[key].values, v))
    inputs(dd, t) = FUSE._pedestal_nn_common_actuators(dd; source=:zmq, time=t, period)

    @testset "modulated source sampled faster than the tick" begin
        # 2 MW on for 2 of every 5 samples, off at every sample that falls on a tick: the mean over a tick is 0.8 MW
        dd = IMAS.dd()
        aux = getfield(dd, :_aux)
        for k in 1:100
            t = 0.01 * k
            on = mod(k, 5) in (1, 2)
            record!(aux, :zmq_Pnbi, t, on ? 2e6 : 0.0)
            record!(aux, :zmq_Pech, t, on ? 1e6 : 0.0)
            record!(aux, :zmq_gasa_cal, t, on ? 10.0 : 0.0)
            record!(aux, :zmq_tinj_per_beam, t, on ? [1.0, -0.5] : [0.0, 0.0])
        end
        for t in (0.5, 0.75, 1.0)
            v = inputs(dd, t)
            @test v["pinj"] ≈ 0.8
            @test v["ech"] ≈ 0.4
            @test v["gasa_cal"] ≈ 4.0
            @test v["tinj"] ≈ 0.2
        end
    end

    @testset "one sample per tick, and none" begin
        dd = IMAS.dd()
        aux = getfield(dd, :_aux)
        for k in 1:10
            record!(aux, :zmq_Pnbi, period * k, 1e6 * k)
        end
        @test inputs(dd, 0.25)["pinj"] ≈ 5.0             # the sample of that tick
        @test inputs(dd, 0.26)["pinj"] ≈ 5.0             # the tick interval (0.21, 0.26] holds the sample at 0.25
        @test inputs(dd, 0.70)["pinj"] ≈ 10.0            # no sample in the interval: the latest one
        @test !haskey(inputs(dd, 0.25), "ech")           # no record, no channel
    end

    @testset "launched power between two exchanges" begin
        t = collect(0.0:0.01:1.0)
        y = [mod(k, 5) in (1, 2) ? 1e6 : 0.0 for k in 0:100]
        @test FUSE._ec_power_mean(t, y, 0.45, 0.50) ≈ 0.4e6
        @test FUSE._ec_power_mean(t, y, 0.50, 0.50) == 0.0          # first exchange: the value at that time
        @test FUSE._ec_power_mean(t, y, 0.512, 0.518) == 1e6        # no sample in between: the latest value
    end
end
