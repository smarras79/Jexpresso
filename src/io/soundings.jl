# parsed sounding files, by path and modification time: an AMR run re-reads them (initial state,
# large-scale tendencies) at every re-adaptation, on every rank
const _SOUNDING_CACHE = Dict{Tuple{String, Float64}, Any}()

function read_sounding(fname)
    key = (abspath(fname), mtime(fname))
    data = get(_SOUNDING_CACHE, key, nothing)
    if data === nothing
        # The sounding / large-scale forcing files have no header line: the first line is data (z = 0).
        # CSV.jl reads line 1 as a header by default, which dropped the surface row of every file, so
        # everything below the second row took the second row's value (GIGALES: p at z < 46.6 m was
        # 1006.68 hPa instead of 1012 -> wall nodes 0.45 K too cold, a surface inversion at t = 0).
        # A first line that is all numbers is data; anything else is still taken as a header.
        firstline = split(strip(readline(fname)))
        numeric = !isempty(firstline) && all(t -> tryparse(Float64, t) !== nothing, firstline)
        data = CSV.read(fname, Tables.matrix; header = numeric ? false : 1)
        _SOUNDING_CACHE[key] = data
    end
    return copy(data)
end

function interpolate_sounding(backend, npoin, z, data)

    n_rows = TInt(size(data,1))
    n_var  = TInt(size(data,2))
    data_out = KernelAbstractions.zeros(backend, TFloat, Int64(npoin),n_var-1)
    if (backend == CPU()) && get(ENV, "JEXPRESSO_SOUNDING_FAST", "1") == "1"
        # typed barrier, column extremes once (they were recomputed -- with two column copies -- at
        # every point: ~1 s per AMR rebuild on 160k points per rank); same selection and arithmetic
        _interp_sounding_cpu!(data_out, z, Matrix{Float64}(data), Int(npoin), Int(n_rows), Int(n_var))
    elseif (backend == CPU())
        for ip=1:npoin
            zz = z[ip]
            z1 = minimum(data[:,1])
            i1 = 1
            i2 = n_rows
            z2 = maximum(data[:,1])
            for i=1:n_rows
                z_d = data[i,1]
                if (z_d <= z[ip] && z_d > z1)
                    z1 = z_d
                    i1 = i
                elseif (z_d >= z[ip] && z_d < z2)
                    z2 = z_d
                    i2 = i
                end
            end
            for v=2:n_var
                if (z1 < z2)
                        data_out[ip,v-1] = data[i1,v] + (zz - z1)/(z2-z1)*(data[i2,v] - data[i1,v])
                else
                        data_out[ip,v-1] = data[i1,v]
                end
            end

        end
    else
        data_1 = KernelAbstractions.allocate(backend, TFloat, Int64(n_rows), Int64(n_var))
        KernelAbstractions.copyto!(backend, data_1, data)
        zmin = TFloat(minimum(data[:,1]))
        zmax = TFloat(maximum(data[:,1]))
        k = interpolate_sounding_gpu!(backend)
        k(data_out,z,data_1,n_rows,n_var,zmin,zmax; ndrange = (Int64(npoin)))
    end
    return data_out
end

function _interp_sounding_cpu!(data_out, z, data::Matrix{Float64}, npoin::Int, n_rows::Int, n_var::Int)
    zmin0 = minimum(@view data[:, 1])
    zmax0 = maximum(@view data[:, 1])
    @inbounds for ip = 1:npoin
        zz = z[ip]
        z1 = zmin0
        i1 = 1
        i2 = n_rows
        z2 = zmax0
        for i = 1:n_rows
            z_d = data[i, 1]
            if (z_d <= zz && z_d > z1)
                z1 = z_d
                i1 = i
            elseif (z_d >= zz && z_d < z2)
                z2 = z_d
                i2 = i
            end
        end
        for v = 2:n_var
            if (z1 < z2)
                data_out[ip, v-1] = data[i1, v] + (zz - z1)/(z2 - z1)*(data[i2, v] - data[i1, v])
            else
                data_out[ip, v-1] = data[i1, v]
            end
        end
    end
    return data_out
end

@kernel function interpolate_sounding_gpu!(data_out,z,data,n_rows,n_var,zmin,zmax)
   ip = @index(Global, Linear)
   z1 = zmin
   z2 = zmax
   T = eltype(data)
   i1 = 1
   i2 = n_rows
   zz = z[ip]
   for i=1:n_rows
        z_d = data[i,1]
        if (z_d <= z[ip] && z_d > z1)
            z1 = z_d
            i1 = i
        elseif (z_d >= z[ip] && z_d < z2)
            z2 = z_d
            i2 = i
        end
    end
    for v=2:n_var
        if (z1 < z2)
            data_out[ip,v-1] = data[i1,v] + T((zz - z1)/(z2-z1))*(data[i2,v] - data[i1,v])
        else
            data_out[ip,v-1] = data[i1,v]
        end
    end
end
