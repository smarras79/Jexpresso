function check_memory(label)
    # Use the coupling-aware comm: in coupled mode rank 0 of COMM_WORLD
    # is Alya, so any rank-0 print or Allreduce keyed on COMM_WORLD
    # would silently miss / hang on Julia's side. get_mpi_comm() returns
    # Julia's local sub-comm in coupled mode and COMM_WORLD otherwise.
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    free_gb = Sys.free_memory() / 2^30
    
    # Get total system memory
    total_gb = Sys.total_memory() / 2^30
    used_gb = total_gb - free_gb
    used_pct = (used_gb / total_gb) * 100
    
    # Get this process's memory usage
    rss_gb = Sys.maxrss() / 2^20 / 1024  # Convert KB to GB
    
    max_used_gb           = MPI.Allreduce(used_gb, MPI.MAX, comm)
    local_used_gb_has_max = (AlmostEqual(max_used_gb, used_gb)) ? rank : 0
    max_used_gb_rank      = MPI.Allreduce(local_used_gb_has_max, MPI.MAX, comm)
    hostname = ""
    
    # Check cgroup limit
    try
        limit = parse(Int, read("/sys/fs/cgroup/memory/memory.limit_in_bytes", String))
        usage = parse(Int, read("/sys/fs/cgroup/memory/memory.usage_in_bytes", String))
        limit_gb = limit / 2^30
        usage_gb = usage / 2^30
        cgroup_pct = (usage_gb / limit_gb) * 100
        
        # println("")
        # println(" Rank $rank at $label:")
        # println("   System: $(round(used_gb, digits=2))/$(round(total_gb, digits=2))GB used ($(round(used_pct, digits=1))%), $(round(free_gb, digits=2))GB free")
        # println("   CGroup: $(round(usage_gb, digits=2))/$(round(limit_gb, digits=2))GB ($(round(cgroup_pct, digits=1))%)")
        # println("   Process RSS: $(round(rss_gb, digits=2))GB")
        # println("")

        if rank == max_used_gb_rank
            hostname = gethostname()
            println("")
            println(" Rank $rank at $label:")
            println("   System: $(round(used_gb, digits=2))/$(round(total_gb, digits=2))GB used ($(round(used_pct, digits=1))%), $(round(free_gb, digits=2))GB free")
            println("   CGroup: $(round(usage_gb, digits=2))/$(round(limit_gb, digits=2))GB ($(round(cgroup_pct, digits=1))%)")
            println("   Process RSS: $(round(rss_gb, digits=2))GB")
            println("   Max used mem: $(round(max_used_gb, digits=2))/$(max_used_gb_rank) in host $(hostname)")
            println("")
        end
    catch
        # println("")
        # println(" Rank $rank at $label:")
        # println("   System: $(round(used_gb, digits=2))/$(round(total_gb, digits=2))GB used ($(round(used_pct, digits=1))%), $(round(free_gb, digits=2))GB free")
        # println("   Process RSS: $(round(rss_gb, digits=2))GB")
        # println("")

        if rank == max_used_gb_rank
            hostname = gethostname()
            println("")
            println(" Rank $rank at $label:")
            println("   System: $(round(used_gb, digits=2))/$(round(total_gb, digits=2))GB used ($(round(used_pct, digits=1))%), $(round(free_gb, digits=2))GB free")
            println("   Process RSS: $(round(rss_gb, digits=2))GB")
            println("   Max used mem: $(round(max_used_gb, digits=2))/$(max_used_gb_rank) in host $(hostname)")
            println("")
        end
    end
    flush(stdout)
end

function get_memory_usage(position_string::String)

    GC.gc()  # Force garbage collection first for more accurate reading
    stats = Base.gc_num()
    
    bytes = stats.allocd
    mib =  bytes / (1024^2)
    
    println(RED_FG(string(" ----- Total memory allocated so far ($position_string): $mib MB")))
    
    #return mib  # Total allocated memory in bytes
end


function remove_arrays!(matrix::Matrix{Int64}, rows_to_remove::Matrix{Int64})
    """
        Removes specific rows from a matrix (Matrix{Int64}).

        Args:
            matrix: The input matrix (Matrix{Int64}).
            rows_to_remove: A Matrix{Int64} of rows to remove.

        Returns:
            The modified matrix with the specified rows removed (in-place).
        """
    rows_to_keep = trues(size(matrix, 1))

    for i in 1:size(matrix, 1)
        for j in 1:size(rows_to_remove, 1)
            if matrix[i, :] == rows_to_remove[j, :]
                rows_to_keep[i] = false
                break
            end
        end
    end

    # Create a new matrix with the rows to keep
    new_matrix = matrix[rows_to_keep, :]
    
    return new_matrix
end

function replace_shared_values!(A::Matrix{Int}, B::Matrix{Int})
    # Create a set of all values in B for fast lookup.
    b_values = Set{Int}()
    for row in eachrow(B)
        union!(b_values, row)
    end

    # Iterate through A and replace shared values with -1.
    for i in eachindex(A)
        if A[i] in b_values
            A[i] = -1
        end
    end
    return A
end

#
# Node sets of the element skeleton in 3D (element learning / static condensation):
# Γ  = nodes of the boundary faces, in order of first appearance
# ∂O = nodes lying on the surface of an element that are not in Γ, in order of
#      first appearance when sweeping the elements
#
function element_skeleton_node_sets_3d(connijk::AbstractArray{TI,4}, poin_in_bdy_face::AbstractArray{<:Integer,3},
                                       nelem::Int, ngl::Int, npoin::Int) where {TI<:Integer}
    flag = zeros(Int8, npoin)        # 1: in Γ, 2: in ∂O
    Γ    = Vector{TI}()
    ∂O   = Vector{TI}()
    for ip in poin_in_bdy_face
        if ip > 0 && flag[ip] == 0
            flag[ip] = 1
            push!(Γ, ip)
        end
    end
    @inbounds for iel = 1:nelem, k = 1:ngl, j = 1:ngl, i = 1:ngl
        if i == 1 || i == ngl || j == 1 || j == ngl || k == 1 || k == ngl
            ip = connijk[iel, i, j, k]
            if flag[ip] == 0
                flag[ip] = 2
                push!(∂O, ip)
            end
        end
    end
    return Γ, ∂O
end

function unroll_positive_unique(A::Matrix{<:Int})
    # Preallocate a BitSet for tracking seen values, which is efficient for unique checks.
    seen = BitSet()
    # Preallocate a vector with an estimated size. This avoids excessive reallocations.
    result = Vector{eltype(A)}()
    sizehint!(result, length(A)) # Initial guess, can be refined based on expectations.

    for val in A
        if val > 0 && !(val in seen)
            push!(result, val)
            push!(seen, reinterpret(UInt, val)) # Efficiently store and check floats
        end
    end

    return result
end

# Function to print the matrix in the desired symbolic format
function print_symbolic_matrix(matrix::Matrix{Int})
    rows, cols = size(matrix)  # Get the dimensions of the matrix

    for i in 1:rows
        for j in 1:cols
            # Print "A" followed by the row and column indices.
            # Use @printf for formatted output to ensure consistent spacing.
            @printf "A%d,%d " i j
        end
        println() # Move to the next line after each row is printed.
    end
end


function get_array_pointer(arr)
    return pointer(arr)
end

function norm2(X::SMatrix{3, 3, FT}) where {FT}
    abs2(X[1, 1]) +
    abs2(X[2, 1]) +
    abs2(X[3, 1]) +
    abs2(X[1, 2]) +
    abs2(X[2, 2]) +
    abs2(X[3, 2]) +
    abs2(X[1, 3]) +
    abs2(X[2, 3]) +
    abs2(X[3, 3])
end

# ### [Pricipal Invariants](@id tensor-invariants)
# ```math
# \textit{I}_{1} = \mathrm{tr(X)} \\
# \textit{I}_{2} = (\mathrm{tr(X)}^2 - \mathrm{tr(X^2)}) / 2 \\
# \textit{I}_{3} = \mathrm{det(X)} \\
# ```
"""
    principal_invariants(X)

Calculates principal invariants of a tensor `X`. Returns 3 element tuple containing the invariants.
"""
function principal_invariants(X)
    first = tr(X)
    second = (first^2 - tr(X .^ 2)) / 2
    third = det(X)
    return (first, second, third)
end

# ### [Symmetrize](@id symmetric-tensors)
# ```math
# \frac{\mathrm{X} + \mathrm{X}^{T}}{2} \\
# ```
"""
    symmetrize(X)

Given a (3,3) second rank tensor X, compute `(X + X')/2`, returning a
symmetric `SHermitianCompact` object.
"""
function symmetrize(X)
    SVector(
        X[1, 1],
        (X[2, 1] + X[1, 2]) / 2,
        (X[3, 1] + X[1, 3]) / 2,
        X[2, 2],
        (X[3, 2] + X[2, 3]) / 2,
        X[3, 3],
    )
end


# Given a tensor X, return the tensor dot product
# ```math
# \sum_{i,j} S_{ij}^2
# ```
"""
        norm2(X)
    Given a tensor `X`, computes X:X.
    """
function norm2(X)
        abs2(X[1, 1]) +
        abs2(X[2, 1]) +
        abs2(X[3, 1]) +
        abs2(X[1, 2]) +
        abs2(X[2, 2]) +
        abs2(X[3, 2]) +
        abs2(X[1, 3]) +
        abs2(X[2, 3]) +
        abs2(X[3, 3])
end
function norm2(X::SHermitianCompact{3, FT, 6}) where {FT}
        abs2(X[1, 1]) +
        2 * abs2(X[2, 1]) +
        2 * abs2(X[3, 1]) +
        abs2(X[2, 2]) +
        2 * abs2(X[3, 2]) +
        abs2(X[3, 3])
end
