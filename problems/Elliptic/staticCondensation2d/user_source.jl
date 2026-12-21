function user_source!(S,
                      q,
                      qe,
                      npoin::Int64,
                      ::CL, ::TOTAL;
                      neqs=1,
                      x=1.0, y=1.0,
                      xmax=1.0, xmin=0.0,
                      ymax=1.0, ymin=0.0)

    #
    # f = d π² ∏ sin(π x_i), d = 2, so that u = sin(πx) sin(πy) solves -∇²u = f
    #
    return 2.0*π^2*sin(π*x)*sin(π*y)

end

function user_source_gpu(q, qe, x, y)
    T = eltype(q)
    return T(2.0*π^2*sin(π*x)*sin(π*y))
end
