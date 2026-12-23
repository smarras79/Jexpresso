# JeGeom mesh helpers shared by the gmsh reader.

# Partition tag used by the distributed mesh code: the local part index is
# rank + 1.
struct JePartition
    comm::MPI.Comm
    nparts::Int
    part::Int
end

je_partition(comm::MPI.Comm = get_mpi_comm()) =
    JePartition(comm, MPI.Comm_size(comm), MPI.Comm_rank(comm) + 1)
(p::JePartition)(::LinearIndices) = p
_je_part(p::JePartition) = p.part
_je_part(p::Integer) = Int(p)

# Unique physical-group names (ordered by dimension) and physical tag -> name index.
function _jegeom_tag_names(jl, dc, dim_tags)
    nphys = length(jl.tag_to_name)
    phys_dim = fill(-1, nphys)
    for d = 0:dc, t in dim_tags[d + 1]
        t > 0 && (phys_dim[t] = d)
    end
    names = String[]
    phys_to_uidx = zeros(Int, nphys)
    for d = 0:dc+1, phys = 1:nphys
        if d <= dc
            phys_dim[phys] == d || continue
        else
            phys_dim[phys] >= 0 && continue
        end
        nm = jl.tag_to_name[phys]
        isempty(nm) && (nm = "untitled$phys")
        i = findfirst(==(nm), names)
        if i === nothing
            push!(names, nm)
            phys_to_uidx[phys] = length(names)
        else
            phys_to_uidx[phys] = i
        end
    end
    return names, phys_to_uidx
end
