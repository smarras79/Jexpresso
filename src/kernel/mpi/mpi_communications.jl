
mutable struct CyclingReverseDict
    mapping::Dict{Int, Vector{Int}}
    counters::Dict{Int, Int}
    repeated_keys::Vector{Int}
end

function CyclingReverseDict(a::Vector)
    mapping = Dict{Int, Vector{Int}}()
    repeated_keys = Int[]
    for (i, val) in enumerate(a)
        if haskey(mapping, val)
            if length(mapping[val]) == 1
                push!(repeated_keys, val)
            end
            push!(mapping[val], i)
        else
            mapping[val] = [i]
        end
    end
    CyclingReverseDict(mapping, Dict{Int, Int}(), repeated_keys)
end

function get_repeated_keys(crd::CyclingReverseDict)
    return crd.repeated_keys
end

function get_vals(crd::CyclingReverseDict, key::Int; all = false, first = false, order = true)
    indices = crd.mapping[key]
    if all == true
        return indices
    end
    if first == true
        return indices[1]
    end
    if order == true
        # Get current counter for this key (default to 0)
        counter = get(crd.counters, key, 0)
        # Get the index to return
        result = indices[counter % length(indices) + 1]
        # Increment counter
        crd.counters[key] = counter + 1
        return result
    end
end

# for non-periodic only
mutable struct AssemblerCache
    # MPI info (cached to avoid repeated calls in hot path)
    comm::MPI.Comm
    rank_sz::Int

    # Index communication buffers
    recv_idx_buffers::Vector{Vector{Int}}

    # Send-back buffers
    recvback_idx_buffers::Vector{Vector{Int}}

    # auxiliary
    send_i::Vector{Vector{Int}}
    send_data_buffers::Vector{Vector{Float64}}
    recv_data_buffers::Vector{Vector{Float64}}
    send_data_sizes::Vector{Int}
    recv_data_sizes::Vector{Int}

    # Pre-computed active rank lists (avoid per-call zero-size checks)
    active_send_ranks::Vector{Int}
    active_recv_ranks::Vector{Int}

    # Preallocated requests
    requests::MPI.UnsafeMultiRequest       # buffers are cache fields, rooted for the cache lifetime
    requests_back::MPI.UnsafeMultiRequest  # (MultiRequest boxes a Buffer per Isend/Irecv)
end

function setup_assembler(SD, a, index_a, owner_a)

    if SD == NSD_1D() return nothing end
    
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    rank_sz = MPI.Comm_size(comm)

    global_max_index = isempty(index_a) ? 0 : maximum(index_a)   # a rank may hold none of the indices

    m = size(a, 2)


    send_idx = Dict(i => Int[] for i in 0:rank_sz-1)
    send_i = [Int[] for i in 0:rank_sz-1]
    # send list remote
    for (i, idx) in enumerate(index_a)
        owner = owner_a[i]
        if owner != rank
            buf_idx = get!(send_idx, owner, Int[])
            push!(buf_idx, idx)
            push!(send_i[owner+1], i)
        end
    end
    # send list local (for periodic)
    a_g2l_idx      = CyclingReverseDict(index_a)
    a_g2l_repeated = get_repeated_keys(a_g2l_idx)
    for idx in a_g2l_repeated
        local_idx = get_vals(a_g2l_idx, idx; all = true)[2:end]
        for i in local_idx
            owner = owner_a[i]
            if owner == rank
                buf_idx = get!(send_idx, owner, Int[])
                push!(buf_idx, idx)
                push!(send_i[owner+1], i)
            end
        end
    end


    send_idx_sizes = [length(send_idx[i]) for i in 0:rank_sz-1]
    recv_idx_sizes = MPI.Alltoall(MPI.UBuffer(send_idx_sizes, 1), comm)
    MPI.Barrier(comm)

    # Prepare buffers for sending and receiving data
    send_idx_buffers = [send_idx[i] for i in 0:rank_sz-1]
    recv_idx_buffers = [Vector{Int}(undef, recv_idx_sizes[i+1]) for i in 0:rank_sz-1]

    # Communicate data
    requests = MPI.Request[]
    for i in 0:rank_sz-1
        if send_idx_sizes[i+1] > 0
            push!(requests, MPI.Isend(send_idx_buffers[i+1], i, 1, comm))
        end
        if recv_idx_sizes[i+1] > 0
            push!(requests, MPI.Irecv!(recv_idx_buffers[i+1], i, 1, comm))
        end
    end

    # Wait for all communication to complete
    MPI.Waitall(requests)


    # send data back to original ranks
    sendback_idx = Dict(i => Int[] for i in 0:rank_sz-1)
    for i in 0:rank_sz-1
        if recv_idx_sizes[i+1] > 0
            buf_idx = get!(sendback_idx, i, Int[])
            for idx in recv_idx_buffers[i+1]
                push!(buf_idx, idx)
            end
        end
    end
    sendback_idx_sizes = recv_idx_sizes
    recvback_idx_sizes = send_idx_sizes
    MPI.Barrier(comm)



    # Prepare buffers for sending and receiving back data
    sendback_idx_buffers = [sendback_idx[i] for i in 0:rank_sz-1]
    recvback_idx_buffers = [Vector{Int}(undef, length(send_idx[i])) for i in 0:rank_sz-1]


    # Communicate back data
    requests_back = MPI.Request[]
    for i in 0:rank_sz-1
        if sendback_idx_sizes[i+1] > 0
            push!(requests_back, MPI.Isend(sendback_idx_buffers[i+1], i, 3, comm))
        end
        if recvback_idx_sizes[i+1] > 0
            push!(requests_back, MPI.Irecv!(recvback_idx_buffers[i+1], i, 3, comm))
        end
    end


    # Wait for all communication to complete
    MPI.Waitall(requests_back)



    # needed_indices = Set{Int}()
    
    # # 2. Add all indices from recv_idx_buffers
    # for i in 0:rank_sz-1
    #     if recv_idx_sizes[i+1] > 0
    #         for idx in recv_idx_buffers[i+1]
    #             push!(needed_indices, idx)
    #         end
    #     end
    # end
    
    # # 3. Add all indices from recvback_idx_buffers
    # for i in 0:rank_sz-1
    #     if recvback_idx_sizes[i+1] > 0
    #         for idx in recvback_idx_buffers[i+1]
    #             push!(needed_indices, idx)
    #         end
    #     end
    # end


    # change recv_idx_buffers and recvback_idx_buffers to local_idx
    for rk in 1:rank_sz
        recv_idx_buffers_rk     = recv_idx_buffers[rk]
        recvback_idx_buffers_rk = recvback_idx_buffers[rk]
        for (i,idx) in enumerate(recv_idx_buffers_rk)
            recv_idx_buffers_rk[i] = get_vals(a_g2l_idx, idx; first = true)
        end
        if rk-1 == rank
            for (i,idx) in enumerate(recvback_idx_buffers_rk)
                recvback_idx_buffers_rk[i] = send_i[rk][i]
            end
        else
            for (i,idx) in enumerate(recvback_idx_buffers_rk)
                recvback_idx_buffers_rk[i] = get_vals(a_g2l_idx, idx)
            end
        end
    end

    send_data_sizes = [send_idx_sizes[i+1] * m for i in 0:rank_sz-1]
    recv_data_sizes = [recv_idx_sizes[i+1] * m for i in 0:rank_sz-1]

    send_data_buffers = [zeros(Float64, send_idx_sizes[i+1] * m) for i in 0:rank_sz-1]
    recv_data_buffers = [zeros(Float64, recv_idx_sizes[i+1] * m) for i in 0:rank_sz-1]

    # Preallocate requests for assemble function
    n_req = sum(send_data_sizes .> 0) + sum(recv_data_sizes .> 0)
    n_req_back = sum(recv_data_sizes .> 0) + sum(send_data_sizes .> 0)

    active_send_ranks = [i for i in 0:rank_sz-1 if send_data_sizes[i+1] > 0]
    active_recv_ranks = [i for i in 0:rank_sz-1 if recv_data_sizes[i+1] > 0]

    return AssemblerCache(comm, rank_sz,
            recv_idx_buffers, recvback_idx_buffers,
            send_i, send_data_buffers, recv_data_buffers, send_data_sizes, recv_data_sizes,
            active_send_ranks, active_recv_ranks,
            MPI.UnsafeMultiRequest(n_req),
            MPI.UnsafeMultiRequest(n_req_back))
end


# PERF: there used to be a second `assemble_mpi!(a, cache::AssemblerCache)`
# at this location (no kwargs, hardcoded `+` accumulation). Julia treats
# the no-kwarg form and the `; operator = +` form below as the SAME
# method signature (kwargs don't differentiate methods), so the kwarg
# version below was overwriting the no-kwarg version on every package
# load — silent before Julia 1.10, a hard precompile error after:
#
#   WARNING: Method definition assemble_mpi!(Any, Jexpresso.AssemblerCache)
#   in module Jexpresso ... overwritten at .../mpi_communications.jl:321.
#   ERROR: Method overwriting is not permitted during Module precompilation.
#
# All ~7 callers invoke `assemble_mpi!(a, cache)` with no `operator=`
# kwarg (grep src/kernel/infrastructure/element_matrices.jl), so they
# all relied on the kwarg version's `+` default — identical behaviour
# to the deleted no-kwarg version. Dropping the duplicate is a no-op
# for the caller and unblocks precompilation.
#
# (The old code had a stray triple-backtick "efficiency needs to be
# tested" block between the two definitions. In Julia source `` ``` ``
# is the `Cmd` literal syntax, not a Markdown comment — that block
# parsed to a discarded `Cmd("efficiency needs to be tested\n")`
# expression at module top level. Removed along with the dead
# definition.)
# Time spent waiting in the halo exchanges (1: assemble_mpi!, 2: send_and_receive!),
# accumulated always (two time_ns per call); hevi_profile_report! prints and resets it.
# A rank that waits long is a LIGHT rank: busy = step - waits measures the imbalance.
const JE_MPI_WAIT = zeros(2)

function assemble_mpi!(a, cache::AssemblerCache; operator = +)
    comm = cache.comm
    T = eltype(a)

    is1D = ndims(a) == 1
    m = is1D ? 1 : size(a, 2)

    # Pack send buffers (outer j for cache-friendly column access in a)
    @inbounds for owner in cache.active_send_ranks
        buf_data     = cache.send_data_buffers[owner+1]
        send_i_local = cache.send_i[owner+1]
        for j = 1:m
            for (i, idx) in enumerate(send_i_local)
                buf_data[(i-1)*m + j] = a[idx, j]
            end
        end
    end

    # Communicate data (non-owner → owner)
    req_idx = 1
    @inbounds for i in cache.active_send_ranks
        MPI.Isend(cache.send_data_buffers[i+1], comm, cache.requests[req_idx]; dest=i, tag=0)
        req_idx += 1
    end
    @inbounds for i in cache.active_recv_ranks
        MPI.Irecv!(cache.recv_data_buffers[i+1], comm, cache.requests[req_idx]; source=i, tag=0)
        req_idx += 1
    end

    _tw = time_ns()
    MPI.Waitall(cache.requests)
    JE_MPI_WAIT[1] += (time_ns() - _tw) * 1e-9

    # Apply operator to received contributions
    @inbounds for rk in cache.active_recv_ranks
        buffer   = cache.recv_data_buffers[rk+1]
        recv_idx = cache.recv_idx_buffers[rk+1]
        for j = 1:m
            for (i, local_idx) in enumerate(recv_idx)
                a[local_idx, j] = operator(a[local_idx, j], buffer[(i-1)*m+j])
            end
        end
    end

    # Pack sendback buffers (reuse recv_data_buffers)
    sendback_data_buffers = cache.recv_data_buffers
    @inbounds for rk in cache.active_recv_ranks
        buf_data = sendback_data_buffers[rk+1]
        recv_idx = cache.recv_idx_buffers[rk+1]
        for j = 1:m
            for (i, local_idx) in enumerate(recv_idx)
                buf_data[(i-1)*m+j] = a[local_idx, j]
            end
        end
    end

    recvback_data_buffers = cache.send_data_buffers

    # Communicate back (owner → non-owner)
    req_idx = 1
    @inbounds for i in cache.active_recv_ranks
        MPI.Isend(sendback_data_buffers[i+1], comm, cache.requests_back[req_idx]; dest=i, tag=2)
        req_idx += 1
    end
    @inbounds for i in cache.active_send_ranks
        MPI.Irecv!(recvback_data_buffers[i+1], comm, cache.requests_back[req_idx]; source=i, tag=2)
        req_idx += 1
    end

    _tw = time_ns()
    MPI.Waitall(cache.requests_back)
    JE_MPI_WAIT[1] += (time_ns() - _tw) * 1e-9

    # Unpack recvback data
    @inbounds for rk in cache.active_send_ranks
        buffer = recvback_data_buffers[rk+1]
        for j = 1:m
            for (i, local_idx) in enumerate(cache.recvback_idx_buffers[rk+1])
                a[local_idx, j] = buffer[(i-1)*m+j]
            end
        end
    end
end

mutable struct SendReceiveCache{T}
    # MPI info
    comm::MPI.Comm
    size::Int
    rank::Int
    
    # Send-side buffers
    send_counts::Vector{Int}
    send_targets::Vector{Int}
    send_buffers::Vector{Vector{T}}
    send_indices::Vector{Int}
    
    # Receive-side buffers
    recv_sizes::Vector{Int}
    recv_buffers::Vector{Vector{T}}
    
    # Combined output buffers
    combined_recv_data::Vector{T}
    original_senders::Vector{Int}
    
    # MPI request handling (pre-allocated to exact size)
    requests::MPI.UnsafeMultiRequest       # buffers are cache fields, rooted for the cache lifetime

    # Multi-column exchange (send_and_receive_cols!): buffers for m columns, allocated on first use
    cols_m::Int
    cols_send::Vector{Vector{T}}
    cols_recv::Vector{Vector{T}}
    cols_combined::Matrix{T}
    
    function SendReceiveCache{T}(comm::MPI.Comm, data2send::AbstractArray{T}, send_targets::Vector{Int}) where T
        rank_sz = MPI.Comm_size(comm)
        rank    = MPI.Comm_rank(comm)
    
        # Validate inputs
        # length(data2send) == length(send_targets) || 
        #     error("data2send and send_targets must have the same rank_sz")
        if ndims(data2send) == 1
            m = 1
        else
            m = size(data2send, 2)
        end
    
        # Pre-allocate and organize data more efficiently
        send_counts = zeros(Int, rank_sz)
        # Count items per destination in single pass
        @inbounds for target in send_targets
            (0 ≤ target < rank_sz) || error("send_targets contains invalid rank")
                send_counts[target + 1] += 1
        end
    
        # Pre-allocate send buffers with exact sizes
        send_buffers = [Vector{Float64}(undef, send_counts[i]) for i in 1:rank_sz]
        send_indices = ones(Int, rank_sz)  # Track insertion positions
        # data = ones(T, length(send_targets),m)  # Track insertion positions
        
        # Fill send buffers in single pass
        @inbounds for (i, target) in enumerate(send_targets)
                idx = target + 1
                send_buffers[idx][send_indices[idx]] = data2send[i]
                send_indices[idx] += 1
        end
    
        # Communicate sizes
        recv_sizes = MPI.Alltoall(MPI.UBuffer(send_counts, 1), comm)
        
        # Pre-allocate receive buffers
        recv_buffers = [Vector{T}(undef, recv_sizes[i]) for i in 1:rank_sz]
        
        # Pre-calculate total receive rank_sz to avoid dynamic resizing
        total_recv_size = sum(recv_sizes)
        combined_recv_data = zeros(T, total_recv_size)
        original_senders = Vector{Int}(undef, total_recv_size)
    
        # Communicate data with pre-allocated request vector
        req_idx = 0
        requests = MPI.Request[]
        @inbounds for i in 0:rank_sz-1
            if send_counts[i+1] > 0
                req_idx += 1
                push!(requests, MPI.Isend(send_buffers[i+1], i, 4, comm))
            end
            if recv_sizes[i+1] > 0
                req_idx += 1
                push!(requests, MPI.Irecv!(recv_buffers[i+1], i, 4, comm))
            end
        end
    
        # Wait for communication (only for actual requests)
        MPI.Waitall(requests)
    
        # Efficiently combine received data without intermediate allocations
        write_idx = 1
        @inbounds for i in 0:rank_sz-1
            recv_count = recv_sizes[i+1]
            if recv_count > 0
                # Unpack the flat buffer (row-major layout) into 2D array
                copyto!(combined_recv_data, write_idx, recv_buffers[i+1], 1, recv_count)
                fill!(view(original_senders, write_idx:write_idx+recv_count-1), i)
                write_idx += recv_count
            end
        end
        # @show rank, send_buffers,combined_recv_data
        # fill!(combined_recv_data,0.0)
        # for j = 1:m
        #     combined_recv_data[:,j] = send_and_receive(@view(data[:,j]), send_targets, comm)[1]
        #     @show rank, j, combined_recv_data[:,j]
        # end
        new{T}(comm, rank_sz, rank, send_counts, send_targets,
               send_buffers, send_indices,
               recv_sizes, recv_buffers, combined_recv_data, original_senders,
               MPI.UnsafeMultiRequest(req_idx),
               0, Vector{T}[], Vector{T}[], Matrix{T}(undef, 0, 0))
    end
end

# Convenience constructor with type inference
function SendReceiveCache(comm::MPI.Comm, data2send::AbstractArray{T}, send_targets::Vector{Int}) where T
    return SendReceiveCache{T}(comm, data2send, send_targets)
end


function send_and_receive!(cache::SendReceiveCache{T}, data2send::AbstractArray) where T
    

    # Reset send_indices for reuse
    fill!(cache.send_indices, 1)
    # Fill send buffers in single pass
    @inbounds for i in 1:length(cache.send_targets)
        target = cache.send_targets[i]
        idx = target + 1
        cache.send_buffers[idx][cache.send_indices[idx]] = data2send[i]
        cache.send_indices[idx] += 1
    end
    # Communicate data
    req_idx = 0
    @inbounds for i in 0:cache.size-1
        if cache.send_counts[i+1] > 0
            req_idx += 1
            MPI.Isend(cache.send_buffers[i+1], cache.comm, cache.requests[req_idx]; dest=i, tag=3)
        end
        if cache.recv_sizes[i+1] > 0
            req_idx += 1
            MPI.Irecv!(cache.recv_buffers[i+1], cache.comm, cache.requests[req_idx]; source=i, tag=3)
        end
    end
    # Wait for all communication
    _tw = time_ns()
    MPI.Waitall(cache.requests)
    JE_MPI_WAIT[2] += (time_ns() - _tw) * 1e-9

    # Combine received data (original_senders already pre-filled!)
    write_idx = 1
    @inbounds for i in 0:cache.size-1
        recv_count = cache.recv_sizes[i+1]
        if recv_count > 0
            copyto!(cache.combined_recv_data, write_idx, cache.recv_buffers[i+1], 1, recv_count)
            write_idx += recv_count
        end
    end
    
    return nothing
end

"""
    send_and_receive_cols!(cache, X) -> C

All columns of `X` (rows = the entries of `send_targets`) in one message per partner, instead
of one `send_and_receive!` per column. Row k of `C` corresponds to entry k of
`cache.combined_recv_data` of the single-column exchange.
"""
function send_and_receive_cols!(cache::SendReceiveCache{T}, X::AbstractMatrix) where T
    m = size(X, 2)
    if cache.cols_m != m
        cache.cols_send     = [Vector{T}(undef, cache.send_counts[r] * m) for r in 1:cache.size]
        cache.cols_recv     = [Vector{T}(undef, cache.recv_sizes[r] * m) for r in 1:cache.size]
        cache.cols_combined = Matrix{T}(undef, sum(cache.recv_sizes), m)
        cache.cols_m        = m
    end
    fill!(cache.send_indices, 1)
    @inbounds for i in 1:length(cache.send_targets)
        r   = cache.send_targets[i] + 1
        pos = cache.send_indices[r]
        cnt = cache.send_counts[r]
        buf = cache.cols_send[r]
        for j in 1:m
            buf[(j - 1) * cnt + pos] = X[i, j]
        end
        cache.send_indices[r] = pos + 1
    end
    req_idx = 0
    @inbounds for i in 0:cache.size-1
        if cache.send_counts[i+1] > 0
            req_idx += 1
            MPI.Isend(cache.cols_send[i+1], cache.comm, cache.requests[req_idx]; dest=i, tag=5)
        end
        if cache.recv_sizes[i+1] > 0
            req_idx += 1
            MPI.Irecv!(cache.cols_recv[i+1], cache.comm, cache.requests[req_idx]; source=i, tag=5)
        end
    end
    MPI.Waitall(cache.requests)
    C = cache.cols_combined
    w = 0
    @inbounds for i in 0:cache.size-1
        cnt = cache.recv_sizes[i+1]
        cnt > 0 || continue
        buf = cache.cols_recv[i+1]
        for j in 1:m, k in 1:cnt
            C[w + k, j] = buf[(j - 1) * cnt + k]
        end
        w += cnt
    end
    return C
end

function send_and_receive!(combined_recv_data, data2send, send_targets, comm)
    size = MPI.Comm_size(comm)
    rank = MPI.Comm_rank(comm)
    T = eltype(data2send)

    # Validate inputs
    length(data2send) == length(send_targets) || 
        error("data2send and send_targets must have the same size")

    # Pre-allocate and organize data more efficiently
    send_counts = zeros(Int, size)
    
    # Count items per destination in single pass
    @inbounds for target in send_targets
        (0 ≤ target < size) || error("send_targets contains invalid rank")
        send_counts[target + 1] += 1
    end

    # Pre-allocate send buffers with exact sizes
    send_buffers = [Vector{T}(undef, send_counts[i]) for i in 1:size]
    send_indices = ones(Int, size)  # Track insertion positions
    
    # Fill send buffers in single pass
    @inbounds for (data, target) in zip(data2send, send_targets)
        idx = target + 1
        send_buffers[idx][send_indices[idx]] = data
        send_indices[idx] += 1
    end

    # Communicate sizes
    recv_sizes = MPI.Alltoall(MPI.UBuffer(send_counts, 1), comm)
    
    # Pre-allocate receive buffers
    recv_buffers = [Vector{T}(undef, recv_sizes[i]) for i in 1:size]
    
    # Pre-calculate total receive size to avoid dynamic resizing
    total_recv_size = sum(recv_sizes)
    fill!(combined_recv_data, zero(T))
    original_senders = Vector{Int}(undef, total_recv_size)

    # Communicate data with pre-allocated request vector
    max_requests = 2 * count(x -> x > 0, send_counts) + 2 * count(x -> x > 0, recv_sizes)
    requests = Vector{MPI.Request}(undef, max_requests)
    req_idx = 0

    @inbounds for i in 0:size-1
        if send_counts[i+1] > 0
            req_idx += 1
            requests[req_idx] = MPI.Isend(send_buffers[i+1], i, 4, comm)
        end
        if recv_sizes[i+1] > 0
            req_idx += 1
            requests[req_idx] = MPI.Irecv!(recv_buffers[i+1], i, 4, comm)
        end
    end

    # Wait for communication (only for actual requests)
    if req_idx > 0
        resize!(requests, req_idx)
        MPI.Waitall!(requests)
    end

    # Efficiently combine received data without intermediate allocations
    write_idx = 1
    @inbounds for i in 0:size-1
        recv_count = recv_sizes[i+1]
        if recv_count > 0
            # Copy data directly into pre-allocated arrays
            copyto!(combined_recv_data, write_idx, recv_buffers[i+1], 1, recv_count)
            fill!(view(original_senders, write_idx:write_idx+recv_count-1), i)
            write_idx += recv_count
        end
    end

    return combined_recv_data, original_senders
end

function send_and_receive(data2send, send_targets, comm)
    size = MPI.Comm_size(comm)
    rank = MPI.Comm_rank(comm)
    T = eltype(data2send)

    # Validate inputs
    length(data2send) == length(send_targets) || 
        error("data2send and send_targets must have the same size")

    # Pre-allocate and organize data more efficiently
    send_counts = zeros(Int, size)
    
    # Count items per destination in single pass
    @inbounds for target in send_targets
        (0 ≤ target < size) || error("send_targets contains invalid rank")
        send_counts[target + 1] += 1
    end

    # Pre-allocate send buffers with exact sizes
    send_buffers = [Vector{T}(undef, send_counts[i]) for i in 1:size]
    send_indices = ones(Int, size)  # Track insertion positions
    
    # Fill send buffers in single pass
    @inbounds for (data, target) in zip(data2send, send_targets)
        idx = target + 1
        send_buffers[idx][send_indices[idx]] = data
        send_indices[idx] += 1
    end

    # Communicate sizes
    recv_sizes = MPI.Alltoall(MPI.UBuffer(send_counts, 1), comm)
    
    # Pre-allocate receive buffers
    recv_buffers = [Vector{T}(undef, recv_sizes[i]) for i in 1:size]
    
    # Pre-calculate total receive size to avoid dynamic resizing
    total_recv_size = sum(recv_sizes)
    combined_recv_data = Vector{T}(undef, total_recv_size)
    original_senders = Vector{Int}(undef, total_recv_size)

    # Communicate data with pre-allocated request vector
    max_requests = 2 * count(x -> x > 0, send_counts) + 2 * count(x -> x > 0, recv_sizes)
    requests = Vector{MPI.Request}(undef, max_requests)
    req_idx = 0

    @inbounds for i in 0:size-1
        if send_counts[i+1] > 0
            req_idx += 1
            requests[req_idx] = MPI.Isend(send_buffers[i+1], i, 5, comm)
        end
        if recv_sizes[i+1] > 0
            req_idx += 1
            requests[req_idx] = MPI.Irecv!(recv_buffers[i+1], i, 5, comm)
        end
    end

    # Wait for communication (only for actual requests)
    if req_idx > 0
        resize!(requests, req_idx)
        MPI.Waitall!(requests)
    end

    # Efficiently combine received data without intermediate allocations
    write_idx = 1
    @inbounds for i in 0:size-1
        recv_count = recv_sizes[i+1]
        if recv_count > 0
            # Copy data directly into pre-allocated arrays
            copyto!(combined_recv_data, write_idx, recv_buffers[i+1], 1, recv_count)
            fill!(view(original_senders, write_idx:write_idx+recv_count-1), i)
            write_idx += recv_count
        end
    end

    return combined_recv_data, original_senders
end


function get_ghost_ips(gelm_ghost, gfacets_ghost, gfacets_owner, conn, pelm2elm, ip2gip, ngl, ghost_p_or_c, comm, SD::NSD_2D)
    rank = MPI.Comm_rank(comm)
    gelm_recv, original_senders = send_and_receive(gelm_ghost, gfacets_owner, comm)
    gfacets_recv = send_and_receive(gfacets_ghost, gfacets_owner, comm)[1]
    lcells = [pelm2elm[x] for x in gelm_recv]
    lfacets = gfacets_recv
    nlfacets    = size(lfacets,1)
    ips_send    = KernelAbstractions.zeros(CPU(), TInt, nlfacets * ngl)
    ips_targets = KernelAbstractions.zeros(CPU(), TInt, nlfacets * ngl)
    IP          = KernelAbstractions.zeros(CPU(), TInt, ngl)
    cnt = 1
    for (i, (lfacet, lcell)) in enumerate(zip(lfacets, lcells))

        if (lfacet == 1)
            m = ngl
            n = 1:ngl
            if ghost_p_or_c == 1
                IP .= conn[lcell, 1, n]
            elseif ghost_p_or_c == 2
                IP .= conn[lcell, ngl, n]
            end
        elseif (lfacet == 2)
            m = 1
            n = 1:ngl
            if ghost_p_or_c == 1
                IP .= conn[lcell, ngl, n]
            elseif ghost_p_or_c == 2
                IP .= conn[lcell, 1, n]
            end
        elseif (lfacet == 3)
            m = 1:ngl
            n = 1
            if ghost_p_or_c == 1
                IP .= conn[lcell, m, ngl]
            elseif ghost_p_or_c == 2
                IP .= conn[lcell, m, 1]
            end
        elseif (lfacet == 4)
            m = 1:ngl
            n = ngl
            if ghost_p_or_c == 1
                IP .= conn[lcell, m, 1]
            elseif ghost_p_or_c == 2
                IP .= conn[lcell, m, ngl]
            end
        end
        for ip in IP
            ips_send[cnt] = ip2gip[ip]
            ips_targets[cnt] = original_senders[i]
            cnt += 1
        end
    end
    ips_recv, ips_owner  = send_and_receive(ips_send, ips_targets, comm)

    return ips_recv, ips_owner
end


function get_ghost_ips(gelm_ghost, gfacets_ghost, gfacets_owner, conn, pelm2elm, ip2gip, ngl, ghost_p_or_c, comm, SD::NSD_3D)
    rank = MPI.Comm_rank(comm)
    gelm_recv, original_senders = send_and_receive(gelm_ghost, gfacets_owner, comm)
    gfacets_recv = send_and_receive(gfacets_ghost, gfacets_owner, comm)[1]
    lcells = [pelm2elm[x] for x in gelm_recv]
    lfacets = gfacets_recv
    nlfacets    = size(lfacets,1)
    ips_send    = KernelAbstractions.zeros(CPU(), TInt, nlfacets * ngl * ngl)
    ips_targets = KernelAbstractions.zeros(CPU(), TInt, nlfacets * ngl * ngl)
    IP          = KernelAbstractions.zeros(CPU(), TInt, ngl, ngl)
    cnt = 1
    for (i, (lfacet, lcell)) in enumerate(zip(lfacets, lcells))

        if (lfacet == 1) #front
            l = 1:ngl
            m = 1
            n = 1:ngl
            if ghost_p_or_c == 1
                IP .= conn[lcell, l, 1, n]
            elseif ghost_p_or_c == 2
                IP .= conn[lcell, l, ngl, n]
            end
        elseif (lfacet == 2) #back
            l = 1:ngl
            m = ngl
            n = 1:ngl
            if ghost_p_or_c == 1
                IP .= conn[lcell, l, ngl, n]
            elseif ghost_p_or_c == 2
                IP .= conn[lcell, l, 1, n]
            end
        elseif (lfacet == 3) #bottom
            l = 1:ngl
            m = 1:ngl
            n = 1
            if ghost_p_or_c == 1
                IP .= conn[lcell, l, m, 1]
            elseif ghost_p_or_c == 2
                IP .= conn[lcell, l, m, ngl]
            end
        elseif (lfacet == 4) #top
            l = 1:ngl
            m = 1:ngl
            n = ngl
            if ghost_p_or_c == 1
                IP .= conn[lcell, l, m, ngl]
            elseif ghost_p_or_c == 2
                IP .= conn[lcell, l, m, 1]
            end
        elseif (lfacet == 5) #right
            l = ngl
            m = 1:ngl
            n = 1:ngl
            if ghost_p_or_c == 1
                IP .= conn[lcell, ngl, m, n]
            elseif ghost_p_or_c == 2
                IP .= conn[lcell, 1, m, n]
            end
        elseif (lfacet == 6) #left
            l = 1
            m = 1:ngl
            n = 1:ngl
            if ghost_p_or_c == 1
                IP .= conn[lcell, 1, m, n]
            elseif ghost_p_or_c == 2
                IP .= conn[lcell, ngl, m, n]
            end
        end
        for ip in IP
            # @info rank, ip, cnt,i, lfacet, lcell
            ips_send[cnt] = ip2gip[ip]
            ips_targets[cnt] = original_senders[i]
            cnt += 1
        end
    end
    ips_recv, ips_owner  = send_and_receive(ips_send, ips_targets, comm)

    return ips_recv, ips_owner
end
#=
canonical_ghost_gids!(mesh, comm): a child rank's ids for the parent nodes of its nc faces
on another rank (mesh.pgip_ghost) can be PERIODIC-IMAGE ids (restructure_for_periodicity
builds them from the image side). The gathers compare them with ip2gip of the child's own
nodes to skip the nodes a child face shares with its parent (DSS_nc_gather_rhs!, SchurNCMats,
the algebraic preconditioner, the IMEX3D hanging flags); with an image id that test fails, and
a shared corner/edge node is gathered to its parent AND kept by the DSS, i.e. counted twice.
The parent rank maps each id with gip2ip, exactly as the gather does to find its target, and
sends back ip2gip of that point; pgip_ghost is rewritten with those ids. pgip_local (what the
parent looks up) and the child lists are left as they are; gip2ip is completed so the parent's
own id of every local point maps back to it. Collective; returns the number of ids replaced.
=#
function canonical_ghost_gids!(mesh, comm)
    nr = MPI.Comm_size(comm); rank = MPI.Comm_rank(comm)
    gh = mesh.pgip_ghost; ow = mesh.pgip_owner
    for ip = 1:length(mesh.ip2gip)
        g = Int(mesh.ip2gip[ip])
        (1 <= g <= length(mesh.gip2ip) && mesh.gip2ip[g] == 0) && (mesh.gip2ip[g] = ip)
    end
    function a2a(sendv)
        sc = Int[length(v) for v in sendv]
        rc = MPI.Alltoall(MPI.UBuffer(sc, 1), comm)
        recv = [Vector{Int}(undef, rc[r]) for r = 1:nr]
        reqs = MPI.Request[]
        for r = 0:nr - 1
            rc[r + 1] > 0 && push!(reqs, MPI.Irecv!(recv[r + 1], comm; source = r, tag = 77))
            sc[r + 1] > 0 && push!(reqs, MPI.Isend(sendv[r + 1], comm; dest = r, tag = 77))
        end
        MPI.Waitall(reqs)
        return recv
    end
    sendv = [Int[] for _ = 1:nr]
    for k in eachindex(gh); push!(sendv[Int(ow[k]) + 1], Int(gh[k])); end
    recv = a2a(sendv)
    nbad = 0
    function canon(g)
        ip = (1 <= g <= length(mesh.gip2ip)) ? Int(mesh.gip2ip[g]) : 0
        ip > 0 || (nbad += 1; return g)
        return Int(mesh.ip2gip[ip])
    end
    back = a2a([Int[canon(x) for x in recv[r]] for r = 1:nr])
    pos = zeros(Int, nr); nfix = 0
    for k in eachindex(gh)
        t = Int(ow[k]) + 1; pos[t] += 1; c = back[t][pos[t]]
        c != Int(gh[k]) && (nfix += 1; gh[k] = c)
    end
    nall = MPI.Allreduce(nfix, +, comm); nbadall = MPI.Allreduce(nbad, +, comm)
    rank == 0 && (nall > 0 || nbadall > 0) &&
        @info "canonical_ghost_gids!: $nall periodic-image parent ids replaced by the parent ranks' own ids ($nbadall not found on the parent rank)"
    return nall
end
