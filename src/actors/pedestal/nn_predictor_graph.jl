#= ================================================================== =#
#  fuse29 step graph in Julia, generic in the element type
#= ================================================================== =#
#
# The same network as `fuse29_step.onnx`, written out in Julia so that it accepts any real element type, in
# particular ForwardDiff dual numbers (ONNX Runtime evaluates Float32 only). The weights are read from the
# initialisers of `fuse29_step.onnx` in the bundle that is already on disk, so the two paths cannot drift apart.
#
# Network (one 50 ms tick, batch 1):
#   1. z-score of the 29 actuators with the constants of the graph, clipped at +-clip
#   2. [z; ones(29)] -> linear 58 -> d_model
#   3. n_layers residual blocks  x <- x + mixer(rmsnorm(x)),  each mixer a Mamba-2 step:
#        in_proj -> (z, xBC, dt);  causal depthwise convolution of xBC over the last d_conv ticks -> SiLU -> (x, B, C)
#        dt <- softplus(dt + dt_bias);  S[h] <- exp(-exp(A_log[h]) dt[h]) S[h] + (dt[h] x[h]) ⊗ B[g(h)]
#        y[h] = S[h] C[g(h)] + D[h] x[h];  y <- rmsnorm(y .* silu(z));  out_proj
#   4. rmsnorm -> linear -> SiLU -> linear (9 outputs)
#   5. the 8 regression heads back to physical units, sigmoid on the H-mode head
#
# State layout: that of `PedestalNNState` (ONNX dimensions reversed): `conv[tap, channel, 1, layer]` with tap 1
# the oldest tick, `ssm[n, p, head, 1, layer]` with `n` the state index and `p` the index inside the head.

struct Fuse29Block{F<:AbstractFloat}
    norm_w::Vector{F}        # (d_model)
    in_proj::Matrix{F}       # (2 d_inner + 2 ngroups d_state + nheads, d_model)
    conv_w::Matrix{F}        # (d_conv, conv_dim), tap 1 the oldest
    conv_b::Vector{F}        # (conv_dim)
    dt_bias::Vector{F}       # (nheads)
    negA::Vector{F}          # (nheads)  -exp(A_log)
    D::Vector{F}             # (nheads)
    gate_norm_w::Vector{F}   # (d_inner)
    out_proj::Matrix{F}      # (d_model, d_inner)
end

struct Fuse29Graph{F<:AbstractFloat}
    act_mean::Vector{F}
    act_inv_std::Vector{F}
    clip::F
    tgt_mean::Vector{F}
    tgt_std::Vector{F}
    input_w::Matrix{F}       # (d_model, 2 n_actuators)
    input_b::Vector{F}
    blocks::Vector{Fuse29Block{F}}
    norm_f::Vector{F}
    head1_w::Matrix{F}
    head1_b::Vector{F}
    head2_w::Matrix{F}
    head2_b::Vector{F}
    eps::F                   # of every rmsnorm
    d_inner::Int
    nheads::Int
    headdim::Int
    d_state::Int
    ngroups::Int
    d_conv::Int
end

function Base.show(io::IO, g::Fuse29Graph{F}) where {F}
    return print(io, "Fuse29Graph{$F}($(length(g.blocks)) blocks, d_model=$(length(g.norm_f)), d_inner=$(g.d_inner), heads=$(g.nheads)x$(g.headdim), d_state=$(g.d_state))")
end

_convert_block(::Type{F}, b::Fuse29Block) where {F} = Fuse29Block{F}((convert(Array{F}, getfield(b, k)) for k in fieldnames(Fuse29Block))...)

function Base.convert(::Type{Fuse29Graph{F}}, g::Fuse29Graph) where {F<:AbstractFloat}
    return Fuse29Graph{F}(F.(g.act_mean), F.(g.act_inv_std), F(g.clip), F.(g.tgt_mean), F.(g.tgt_std), F.(g.input_w), F.(g.input_b),
        [_convert_block(F, b) for b in g.blocks], F.(g.norm_f), F.(g.head1_w), F.(g.head1_b), F.(g.head2_w), F.(g.head2_b), F(g.eps),
        g.d_inner, g.nheads, g.headdim, g.d_state, g.ngroups, g.d_conv)
end

# ── Initialisers of an ONNX file ────────────────────────────────────────────
# Only what is needed of the protobuf wire format: ModelProto.graph (7); GraphProto.node (1) and .initializer (5);
# NodeProto.input (1); TensorProto.dims (1), .data_type (2), .float_data (4), .name (8), .raw_data (9).

function _pb_varint(b::Vector{UInt8}, i::Int)
    r = UInt64(0)
    s = 0
    while true
        c = b[i]
        i += 1
        r |= UInt64(c & 0x7f) << s
        s += 7
        c < 0x80 && return r, i
    end
end

# calls f(field, wire_type, value) for every field of the message in b[lo:hi]; a length-delimited value is its index range
function _pb_fields(f, b::Vector{UInt8}, lo::Int, hi::Int)
    i = lo
    while i <= hi
        key, i = _pb_varint(b, i)
        field, wire = Int(key >> 3), Int(key & 0x07)
        if wire == 0
            v, i = _pb_varint(b, i)
            f(field, wire, v)
        elseif wire == 2
            len, i = _pb_varint(b, i)
            f(field, wire, i:(i+Int(len)-1))
            i += Int(len)
        elseif wire == 5
            f(field, wire, i:(i+3))
            i += 4
        elseif wire == 1
            f(field, wire, i:(i+7))
            i += 8
        else
            error("unsupported protobuf wire type $wire")
        end
    end
    return nothing
end

"""
    onnx_float_initializers(path) -> (tensors::Dict{String,Array{Float32}}, used::Vector{String})

The Float32 initialisers of an ONNX file, each as a Julia array with the ONNX dimensions **reversed** (the
row-major buffer as it is stored), and the names of the initialisers in the order in which the nodes of the graph
first use them.
"""
function onnx_float_initializers(path::AbstractString)
    b = read(path)
    graph = 1:0
    _pb_fields(b, 1, length(b)) do field, wire, v
        field == 7 && wire == 2 && (graph = v)
    end
    isempty(graph) && error("no graph in $path")
    tensors = Dict{String,Array{Float32}}()
    node_inputs = String[]
    _pb_fields(b, first(graph), last(graph)) do field, wire, v
        if field == 5 && wire == 2
            dims = Int[]
            name = ""
            data_type = 0
            raw = 1:0
            floats = Float32[]
            _pb_fields(b, first(v), last(v)) do f2, w2, v2
                if f2 == 1 && w2 == 0
                    push!(dims, Int(v2))
                elseif f2 == 1 && w2 == 2
                    j = first(v2)
                    while j <= last(v2)
                        d, j = _pb_varint(b, j)
                        push!(dims, Int(d))
                    end
                elseif f2 == 2
                    data_type = Int(v2)
                elseif f2 == 8
                    name = String(b[v2])
                elseif f2 == 9
                    raw = v2
                elseif f2 == 4 && w2 == 2
                    append!(floats, ltoh.(reinterpret(Float32, b[v2])))
                elseif f2 == 4 && w2 == 5
                    push!(floats, ltoh(reinterpret(Float32, b[v2])[1]))
                end
            end
            if data_type == 1
                data = isempty(raw) ? floats : collect(ltoh.(reinterpret(Float32, b[raw])))
                length(data) == prod(dims) || error("initialiser $name of $path: $(length(data)) values for dimensions $dims")
                tensors[name] = reshape(data, reverse(dims)...)
            end
        elseif field == 1 && wire == 2
            _pb_fields(b, first(v), last(v)) do f2, w2, v2
                f2 == 1 && w2 == 2 && push!(node_inputs, String(b[v2]))
            end
        end
    end
    used = unique(filter(n -> haskey(tensors, n), node_inputs))
    return tensors, used
end

"""
    Fuse29Graph(bundle_dir) -> Fuse29Graph{Float32}

The fuse29 network with the weights of `fuse29_step.onnx` in `bundle_dir`. The exporter keeps the names of the
weights it does not transform; the four it renames in each block (the two projections transposed, the convolution
kernel, the skip weights) are taken in the order the graph uses them and identified by their shapes.
"""
function Fuse29Graph(bundle_dir::AbstractString)
    tensors, used = onnx_float_initializers(joinpath(bundle_dir, "fuse29_step.onnx"))
    norms = JSON.parsefile(joinpath(bundle_dir, "norms.json"); dicttype=Dict{String,Any})
    clip = Float32(norms["clip_sigma"])
    named(key) = (haskey(tensors, key) || error("fuse29: no initialiser `$key` in $bundle_dir/fuse29_step.onnx"); tensors[key])
    prefix = "stepper.model."
    input_w = permutedims(named(prefix * "input_proj.weight"))
    d_model = size(input_w, 1)
    size(input_w, 2) == 2 * FUSE29_N_ACTUATORS || error("fuse29: input projection takes $(size(input_w, 2)) values, expected $(2 * FUSE29_N_ACTUATORS)")
    anonymous = [tensors[n] for n in used if startswith(n, "onnx::")]
    n_layers = count(k -> occursin(r"^stepper\.model\.blocks\.\d+\.norm\.weight$", k), keys(tensors))
    length(anonymous) == 4 * n_layers || error("fuse29: $(length(anonymous)) unnamed initialisers for $n_layers blocks (expected 4 per block)")
    blocks = Fuse29Block{Float32}[]
    d_inner = nheads = d_conv = 0
    for i in 1:n_layers
        p = prefix * "blocks.$(i-1)."
        in_proj, conv_w, D, out_proj = anonymous[4i-3], anonymous[4i-2], vec(anonymous[4i-1]), anonymous[4i]
        conv_b = named(p * "mixer.conv1d.bias")
        dt_bias = named(p * "mixer.dt_bias")
        gate_norm_w = named(p * "mixer.norm_weight")
        d_inner, nheads, d_conv = length(gate_norm_w), length(dt_bias), size(conv_w, 1)
        size(in_proj, 2) == d_model && size(out_proj) == (d_model, d_inner) && size(conv_w, 2) == length(conv_b) && length(D) == nheads &&
            size(in_proj, 1) == d_inner + length(conv_b) + nheads ||
            error("fuse29: unexpected weight shapes in block $i: in_proj $(size(in_proj)), conv $(size(conv_w)), D $(size(D)), out_proj $(size(out_proj))")
        push!(blocks, Fuse29Block{Float32}(named(p * "norm.weight"), in_proj, conv_w, conv_b, dt_bias, -exp.(named(p * "mixer.A_log")), D, gate_norm_w, out_proj))
    end
    headdim = d_inner ÷ nheads
    conv_dim = length(blocks[1].conv_b)
    ngroups = 2
    d_state = (conv_dim - d_inner) ÷ (2 * ngroups)
    return Fuse29Graph{Float32}(named("act_mean"), named("act_inv_std"), clip, named("tgt_mean"), named("tgt_std"),
        input_w, named(prefix * "input_proj.bias"), blocks, named(prefix * "norm_f.weight"),
        permutedims(named(prefix * "head.0.weight")), named(prefix * "head.0.bias"),
        permutedims(named(prefix * "head.3.weight")), named(prefix * "head.3.bias"),
        1.0f-5, d_inner, nheads, headdim, d_state, ngroups, d_conv)
end

const _FUSE29_GRAPH_CACHE = Dict{Tuple{String,DataType},Fuse29Graph}()

"""
    fuse29_graph(nn::Fuse29NN, ::Type{F}=Float32) -> Fuse29Graph{F}

The Julia graph of a loaded fuse29 bundle with weights of float type `F` (read once per bundle and type).
"""
function fuse29_graph(nn::Fuse29NN, ::Type{F}=Float32) where {F<:AbstractFloat}
    return get!(_FUSE29_GRAPH_CACHE, (nn.bundle_dir, F)) do
        F === Float32 ? Fuse29Graph(nn.bundle_dir) : convert(Fuse29Graph{F}, fuse29_graph(nn, Float32))
    end::Fuse29Graph{F}
end

# ── Forward pass ────────────────────────────────────────────────────────────

_nn_sigmoid(x) = x >= 0 ? inv(one(x) + exp(-x)) : (e = exp(x); e / (one(x) + e))
_nn_silu(x) = x * _nn_sigmoid(x)
_nn_softplus(x) = x > 0 ? x + log1p(exp(-x)) : log1p(exp(x))

# W * x. For duals the value and each partial are one BLAS product with the float weights.
_nn_matvec(W::Matrix{F}, x::Vector{F}) where {F<:AbstractFloat} = W * x
function _nn_matvec(W::Matrix{F}, x::Vector{D}) where {F<:AbstractFloat,Tg,N,D<:ForwardDiff.Dual{Tg,F,N}}
    X = reshape(reinterpret(F, x), N + 1, length(x))
    Y = Matrix{F}(undef, N + 1, size(W, 1))
    LinearAlgebra.mul!(Y, Matrix(X), transpose(W))
    return collect(reinterpret(D, vec(Y)))
end
_nn_matvec(W::AbstractMatrix, x::AbstractVector) = W * x

function _nn_rmsnorm(x::AbstractVector, w::AbstractVector, eps)
    r = inv(sqrt(sum(abs2, x) / length(x) + eps))
    return x .* r .* w
end

# One Mamba-2 step of a block: returns the block output and fills the new state of the block
function _fuse29_mixer_step!(conv_new::AbstractMatrix{T}, ssm_new::AbstractArray{T,3}, g::Fuse29Graph, blk::Fuse29Block,
    u::Vector{T}, conv::AbstractMatrix{T}, ssm::AbstractArray{T,3}) where {T<:Real}
    d_inner, nheads, headdim, d_state, d_conv = g.d_inner, g.nheads, g.headdim, g.d_state, g.d_conv
    conv_dim = length(blk.conv_b)
    zxbcdt = _nn_matvec(blk.in_proj, u)

    # causal depthwise convolution over the stored ticks and the new one
    xBC = Vector{T}(undef, conv_dim)
    @inbounds for c in 1:conv_dim
        new = zxbcdt[d_inner+c]
        acc = zero(T)
        for k in 1:(d_conv-1)
            acc += conv[k, c] * blk.conv_w[k, c]
            k > 1 && (conv_new[k-1, c] = conv[k, c])
        end
        acc += new * blk.conv_w[d_conv, c]
        conv_new[d_conv-1, c] = new
        xBC[c] = _nn_silu(acc + blk.conv_b[c])
    end

    reps = nheads ÷ g.ngroups
    y = Vector{T}(undef, d_inner)
    @inbounds for h in 1:nheads
        dt = _nn_softplus(zxbcdt[d_inner+conv_dim+h] + blk.dt_bias[h])
        decay = exp(blk.negA[h] * dt)
        group = (h - 1) ÷ reps
        oB = d_inner + group * d_state
        oC = oB + g.ngroups * d_state
        for p in 1:headdim
            x = xBC[(h-1)*headdim+p]
            dx = dt * x
            acc = zero(T)
            @simd for n in 1:d_state
                s = decay * ssm[n, p, h] + dx * xBC[oB+n]
                ssm_new[n, p, h] = s
                acc += s * xBC[oC+n]
            end
            y[(h-1)*headdim+p] = acc + x * blk.D[h]
        end
    end

    @inbounds for i in 1:d_inner
        y[i] *= _nn_silu(zxbcdt[i])
    end
    return _nn_matvec(blk.out_proj, _nn_rmsnorm(y, blk.gate_norm_w, g.eps))
end

"""
    fuse29_graph_step(g::Fuse29Graph, u::AbstractVector{<:Real}, s::PedestalNNState) -> (pred::Vector, s_new::PedestalNNState)

One 50 ms tick of the Julia graph: the same contract as [`fuse29_step`](@ref) (29 actuators in raw physical units,
9 heads in physical units, the state is not mutated), for any real element type. The element type of the result is
that of `u` and of the state promoted with the float type of the weights.
"""
function fuse29_graph_step(g::Fuse29Graph{F}, u::AbstractVector{<:Real}, s::PedestalNNState) where {F}
    length(u) == length(g.act_mean) || error("fuse29_graph_step: expected $(length(g.act_mean)) actuators, got $(length(u))")
    T = promote_type(F, eltype(u), eltype(s.conv), eltype(s.ssm))
    conv_old = convert(Array{T,4}, s.conv)
    ssm_old = convert(Array{T,5}, s.ssm)
    conv = similar(conv_old)
    ssm = similar(ssm_old)
    n = length(u)
    v = Vector{T}(undef, 2n)
    @inbounds for i in 1:n
        v[i] = clamp((u[i] - g.act_mean[i]) * g.act_inv_std[i], -g.clip, g.clip)
        v[n+i] = one(T)
    end
    x = _nn_matvec(g.input_w, v) .+ g.input_b
    for (i, blk) in enumerate(g.blocks)
        delta = _fuse29_mixer_step!(view(conv, :, :, 1, i), view(ssm, :, :, :, 1, i), g, blk, _nn_rmsnorm(x, blk.norm_w, g.eps),
            view(conv_old, :, :, 1, i), view(ssm_old, :, :, :, 1, i))
        x = x .+ delta
    end
    hidden = _nn_silu.(_nn_matvec(g.head1_w, _nn_rmsnorm(x, g.norm_f, g.eps)) .+ g.head1_b)
    out = _nn_matvec(g.head2_w, hidden) .+ g.head2_b
    pred = Vector{T}(undef, length(out))
    nreg = length(g.tgt_mean)
    @inbounds for i in 1:nreg
        pred[i] = out[i] * g.tgt_std[i] + g.tgt_mean[i]
    end
    pred[end] = _nn_sigmoid(out[end])
    return pred, PedestalNNState(conv, ssm)
end

"""
    fuse29_graph_rollout(g::Fuse29Graph, U::AbstractMatrix{<:Real}) -> Matrix

The Julia graph over a whole `(K, 29)` actuator sequence from the zero state: `(K, 9)`. This is also what the
sequence graph computes (the network is causal), without its length limit.
"""
function fuse29_graph_rollout(g::Fuse29Graph{F}, U::AbstractMatrix{<:Real}) where {F}
    T = promote_type(F, eltype(U))
    L = length(g.blocks)
    conv_dim = length(g.blocks[1].conv_b)
    s = PedestalNNState(zeros(T, g.d_conv - 1, conv_dim, 1, L), zeros(T, g.d_state, g.headdim, g.nheads, 1, L))
    out = Matrix{T}(undef, size(U, 1), length(g.head2_b))
    for k in axes(U, 1)
        pred, s = fuse29_graph_step(g, U[k, :], s)
        out[k, :] .= pred
    end
    return out
end
