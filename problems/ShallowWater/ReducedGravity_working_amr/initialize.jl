include(joinpath(@__DIR__, "..", "ReducedGravity_working", "initialize.jl"))

# Maximum nodal speed, with hysteresis to avoid repeated mesh changes.
function user_get_adapt_flags!(flags, inputs, levels, q, qe,
                               Tabs, qn, qc, qi, qr, qs, qg, Pr, Ps, Pg,
                               S_micro, qsatt, connijk, nelem, ngl, coords, max_level)
    for e in 1:nelem
        speedmax = 0.0
        for j in 1:ngl, i in 1:ngl
            ip = connijk[e, i, j]
            h = max(q[ip, 1], zero(q[ip, 1]))
            u = _swe_uvel(h, q[ip, 2])
            v = _swe_uvel(h, q[ip, 3])
            speedmax = max(speedmax, hypot(u, v))
        end
        flags[e] = if speedmax > 0.4 && levels[e] < max_level
            refine_flag
        elseif speedmax < 0.2 && levels[e] > 0
            coarsen_flag
        else
            nothing_flag
        end
    end
end
