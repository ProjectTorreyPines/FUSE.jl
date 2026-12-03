using FUSE
using Test
import FUSE.ForwardDiff
import FUSE.ForwardDiff: Dual, value, partials
import FUSE.Random

# Julia graph of the fuse29 pedestal predictor (src/actors/pedestal/nn_predictor_graph.jl). No model bundle and no
# data are needed up to the last testset: the network is built with random weights of a small geometry, driven by
# synthetic actuator sequences, and compared with an independent array-wise transcription of the model definition.

function random_graph(rng; n_act=5, d_model=12, n_layers=3, nheads=4, headdim=6, d_state=5, ngroups=2, d_conv=4, n_out=4)
    d_inner = nheads * headdim
    conv_dim = d_inner + 2 * ngroups * d_state
    w(dims...) = 0.4 .* randn(rng, dims...)
    blocks = [FUSE.Fuse29Block{Float64}(1 .+ w(d_model), w(d_inner + conv_dim + nheads, d_model), w(d_conv, conv_dim), w(conv_dim), w(nheads),
        -exp.(w(nheads)), w(nheads), 1 .+ w(d_inner), w(d_model, d_inner)) for _ in 1:n_layers]
    return FUSE.Fuse29Graph{Float64}(w(n_act), 1 .+ rand(rng, n_act), 3.0, w(n_out - 1), 1 .+ rand(rng, n_out - 1), w(d_model, 2n_act), w(d_model),
        blocks, 1 .+ w(d_model), w(d_model, d_model), w(d_model), w(n_out, d_model), w(n_out), 1e-5, d_inner, nheads, headdim, d_state, ngroups, d_conv)
end

zero_state(g, ::Type{T}=Float64) where {T} = FUSE.PedestalNNState(zeros(T, g.d_conv - 1, length(g.blocks[1].conv_b), 1, length(g.blocks)),
    zeros(T, g.d_state, g.headdim, g.nheads, 1, length(g.blocks)))

# Array-wise transcription of the model definition (one tick), with the state as (channel, tap) and (head, p, n)
# arrays per block: the reference the optimised loops are tested against.
function reference_step(g, u, conv, ssm)
    sigmoid(x) = 1 / (1 + exp(-x))
    silu(x) = x * sigmoid(x)
    rms(x, w) = x ./ sqrt(sum(abs2, x) / length(x) + g.eps) .* w
    z = clamp.((u .- g.act_mean) .* g.act_inv_std, -g.clip, g.clip)
    x = g.input_w * vcat(z, ones(length(z))) .+ g.input_b
    conv_new = similar.(conv)
    ssm_new = similar.(ssm)
    for (i, b) in enumerate(g.blocks)
        zxbcdt = b.in_proj * rms(x, b.norm_w)
        conv_dim = length(b.conv_b)
        zz, xBC, dt = zxbcdt[1:g.d_inner], zxbcdt[g.d_inner+1:g.d_inner+conv_dim], zxbcdt[g.d_inner+conv_dim+1:end]
        window = hcat(conv[i], xBC)                                   # (channel, tap), oldest tick first
        xBC = silu.(vec(sum(window .* permutedims(b.conv_w); dims=2)) .+ b.conv_b)
        conv_new[i] = window[:, 2:end]
        nB = g.ngroups * g.d_state
        xs = permutedims(reshape(xBC[1:g.d_inner], g.headdim, g.nheads))            # (head, p)
        B = permutedims(reshape(xBC[g.d_inner+1:g.d_inner+nB], g.d_state, g.ngroups))   # (group, n)
        C = permutedims(reshape(xBC[g.d_inner+nB+1:end], g.d_state, g.ngroups))
        dt = log1p.(exp.(dt .+ b.dt_bias))
        decay = exp.(b.negA .* dt)
        y = zeros(g.nheads, g.headdim)
        for h in 1:g.nheads
            grp = (h - 1) ÷ (g.nheads ÷ g.ngroups) + 1
            S = decay[h] .* ssm[i][h, :, :] .+ (dt[h] .* xs[h, :]) * B[grp, :]'
            ssm_new[i][h, :, :] = S
            y[h, :] = S * C[grp, :] .+ b.D[h] .* xs[h, :]
        end
        y = vec(permutedims(y)) .* silu.(zz)
        x = x .+ b.out_proj * rms(y, b.gate_norm_w)
    end
    out = g.head2_w * silu.(g.head1_w * rms(x, g.norm_f) .+ g.head1_b) .+ g.head2_b
    return vcat(out[1:end-1] .* g.tgt_std .+ g.tgt_mean, sigmoid(out[end])), conv_new, ssm_new
end

@testset "fuse29 Julia graph" begin
    rng = Random.MersenneTwister(1)
    g = random_graph(rng)
    n_act = length(g.act_mean)
    K = 30
    U = 2 .* randn(rng, K, n_act)      # some values beyond the clip of the z-score

    @testset "step against the model definition" begin
        s = zero_state(g)
        conv = [zeros(length(b.conv_b), g.d_conv - 1) for b in g.blocks]
        ssm = [zeros(g.nheads, g.headdim, g.d_state) for b in g.blocks]
        worst = 0.0
        for k in 1:K
            s_old = (copy(s.conv), copy(s.ssm))
            pred, s_new = FUSE.fuse29_graph_step(g, U[k, :], s)
            @test (s.conv, s.ssm) == s_old                       # the state passed in is not mutated
            s = s_new
            ref, conv, ssm = reference_step(g, U[k, :], conv, ssm)
            worst = max(worst, maximum(abs, pred .- ref))
            for i in eachindex(g.blocks)
                worst = max(worst, maximum(abs, s.conv[:, :, 1, i] .- permutedims(conv[i])))
                worst = max(worst, maximum(abs, s.ssm[:, :, :, 1, i] .- permutedims(ssm[i], (3, 2, 1))))
            end
        end
        @test worst < 1e-12
        @test any(!iszero, s.ssm) && any(!iszero, s.conv)        # the state is in use
    end

    @testset "element types" begin
        g32 = convert(FUSE.Fuse29Graph{Float32}, g)
        out32 = FUSE.fuse29_graph_rollout(g32, Float32.(U))
        @test eltype(out32) == Float32
        @test out32 ≈ FUSE.fuse29_graph_rollout(g, U) rtol = 1e-3
    end

    @testset "dual numbers: values and derivatives through the recurrent state" begin
        D = Dual{Nothing,Float64,n_act}
        # one tick with respect to its actuators, from a state that already has a history
        s = zero_state(g)
        for k in 1:10
            _, s = FUSE.fuse29_graph_step(g, U[k, :], s)
        end
        f(u) = FUSE.fuse29_graph_step(g, u, s)[1]
        u0 = g.act_mean .+ 0.5 .* tanh.(U[11, :]) ./ g.act_inv_std      # every channel inside the clip
        J = ForwardDiff.jacobian(f, u0)
        Jfd = similar(J)
        for j in 1:n_act
            h = 1e-6
            up = copy(u0); up[j] += h
            um = copy(u0); um[j] -= h
            Jfd[:, j] = (f(up) .- f(um)) ./ 2h
        end
        @test maximum(abs, J .- Jfd) < 1e-7 * maximum(abs, J)
        @test all(!iszero, J)

        # a scale factor of each channel over the whole sequence: the derivative is carried by the state
        scaled(sc) = FUSE.fuse29_graph_rollout(g, 0.4 .* U .* sc')
        seeds = [D(1.0, ForwardDiff.Partials(ntuple(k -> k == j ? 1.0 : 0.0, n_act))) for j in 1:n_act]
        out = scaled(seeds)
        @test eltype(out) == D
        @test value.(out) ≈ scaled(ones(n_act)) rtol = 1e-12
        worst = 0.0
        for j in 1:n_act
            h = 1e-6
            sp = ones(n_act); sp[j] += h
            sm = ones(n_act); sm[j] -= h
            fd = (scaled(sp) .- scaled(sm)) ./ 2h
            worst = max(worst, maximum(abs, partials.(out, j) .- fd) / maximum(abs, fd))
        end
        @test worst < 1e-6

        # a clipped actuator carries no derivative
        big = fill(100.0, n_act)
        @test all(iszero, ForwardDiff.jacobian(u -> FUSE.fuse29_graph_step(g, u, zero_state(g))[1], big))
    end

    @testset "H-mode gate acts on the value" begin
        D = Dual{Nothing,Float64,1}
        tr = FUSE.PedestalNNTracker(zero_state(g, Float32), 2, 0.0)
        probs = [0.5, 0.8, 0.5, 0.2, 0.5]                        # enter at 0.7, leave at 0.3, hold in between
        step_at(t, s) = ([Dual{Nothing}(1.0, 2.0), Dual{Nothing}(probs[round(Int, t / 0.05)], 3.0)], s)
        gate = Bool[]
        for k in 1:5
            pred, h, n = FUSE.pedestal_nn_advance!(tr, 0.05, 0.05k, step_at)
            push!(gate, h)
            @test n == 1 && pred[2] isa D && partials(pred[2], 1) == 3.0
        end
        @test gate == [false, true, true, false, false]
    end
end

@testset "ONNX initialisers" begin
    # a minimal ONNX file written by hand: two float tensors (raw and packed), one integer tensor, two nodes
    varint(n) = (b = UInt8[]; while n >= 0x80; push!(b, UInt8(n & 0x7f) | 0x80); n >>= 7; end; push!(b, UInt8(n)); b)
    field(f, payload::Vector{UInt8}) = vcat(varint(f << 3 | 2), varint(length(payload)), payload)
    field(f, n::Integer) = vcat(varint(f << 3 | 0), varint(n))
    bytes(s::String) = Vector{UInt8}(codeunits(s))
    raw(x) = collect(reinterpret(UInt8, htol.(x)))
    A = Float32[1 2 3; 4 5 6]                                    # ONNX dims [2, 3], stored row by row
    tensorA = vcat(field(1, 2), field(1, 3), field(2, 1), field(8, bytes("onnx::MatMul_7")), field(9, raw(vec(permutedims(A)))))
    tensorB = vcat(field(1, varint(2)), field(2, 1), field(4, raw(Float32[7, 8])), field(8, bytes("named.bias")))
    tensorI = vcat(field(1, 1), field(2, 7), field(8, bytes("shape")), field(9, raw(Int64[3])))
    node1 = vcat(field(1, bytes("x")), field(1, bytes("named.bias")), field(2, bytes("y")), field(4, bytes("Add")))
    node2 = vcat(field(1, bytes("y")), field(1, bytes("onnx::MatMul_7")), field(2, bytes("z")), field(4, bytes("MatMul")))
    graph = vcat(field(1, node1), field(1, node2), field(5, tensorA), field(5, tensorB), field(5, tensorI))
    path = joinpath(mktempdir(), "tiny.onnx")
    write(path, vcat(field(1, 8), field(7, graph)))
    tensors, used = FUSE.onnx_float_initializers(path)
    @test sort(collect(keys(tensors))) == ["named.bias", "onnx::MatMul_7"]
    @test tensors["onnx::MatMul_7"] == permutedims(A)            # ONNX dimensions reversed
    @test tensors["named.bias"] == Float32[7, 8]
    @test used == ["named.bias", "onnx::MatMul_7"]               # order of first use by the nodes
end

# ── with the model bundle on disk: the Julia graph against the ONNX graphs ───
onnx_dir = FUSE.resolve_pedestal_nn_dir()
have_bundle = withenv(FUSE.PEDESTAL_NN_AUTOFETCH_ENV => "0") do
    FUSE.pedestal_nn_dir_complete(onnx_dir)
end
if !have_bundle
    @info "fuse29 Julia graph: no model bundle at $onnx_dir, the comparison with the ONNX graphs is skipped"
else
    @testset "fuse29 Julia graph against the ONNX graphs" begin
        nn = FUSE.load_pedestal_nn()
        g = FUSE.fuse29_graph(nn)
        @test FUSE.fuse29_graph(nn) === g
        @test length(g.blocks) == nn.conv_shape[1]
        ch = nn.actuator_ranges["channels"]
        lo = [Float64(ch[n]["pct"]["1"]) for n in nn.actuator_names]
        hi = [Float64(ch[n]["pct"]["99"]) for n in nn.actuator_names]
        rng = Random.MersenneTwister(1)
        K = 60
        U = Matrix{Float32}(undef, K, length(lo))
        u = lo .+ rand(rng, length(lo)) .* (hi .- lo)
        for k in 1:K
            u .= clamp.(u .+ 0.05 .* (hi .- lo) .* randn(rng, length(lo)), lo, hi)
            U[k, :] .= u
        end
        so = FUSE.fuse29_init_state(nn)
        sj = FUSE.fuse29_init_state(nn)
        scale = vcat(Float64.(g.tgt_std), 1.0)
        worst = 0.0
        for k in 1:K
            po, so = FUSE.fuse29_step(nn, U[k, :], so)
            pj, sj = FUSE.fuse29_graph_step(g, U[k, :], sj)
            worst = max(worst, maximum(abs.(pj .- po) ./ scale))
        end
        @test worst < 1e-4                                       # in units of the training spread of each head
        @test maximum(abs, sj.conv .- so.conv) < 1e-3 * maximum(abs, so.conv)
        @test maximum(abs, sj.ssm .- so.ssm) < 1e-3 * maximum(abs, so.ssm)

        # dual actuators go to the Julia graph: same values, derivatives against differences of the ONNX graph
        j = findfirst(==("pinj"), nn.actuator_names)
        Ud = Matrix{Dual{Nothing,Float64,1}}(U)
        Ud[:, j] .= Ud[:, j] .* Dual{Nothing}(1.0, 1.0)
        out = FUSE.fuse29_rollout(nn, Ud)
        ref = FUSE.fuse29_rollout(nn, U)
        @test maximum(abs.(value.(out) .- ref) ./ scale') < 1e-4
        h = 0.02
        Up = Float64.(U); Up[:, j] .*= 1 + h
        Um = Float64.(U); Um[:, j] .*= 1 - h
        fd = (Float64.(FUSE.fuse29_rollout(nn, Up)[end, :]) .- Float64.(FUSE.fuse29_rollout(nn, Um)[end, :])) ./ 2h
        ad = partials.(out[end, :], 1)
        @test maximum(abs, ad .- fd) < 2e-2 * maximum(abs, ad)
    end
end
