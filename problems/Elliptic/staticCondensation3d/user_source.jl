function user_source!(S,
                      q,
                      qe,
                      npoin::Int64,
                      ::CL, ::TOTAL;
                      neqs=1,
                      x=1.0, y=1.0, z=1.0,
                      xmax=1.0, xmin=0.0,
                      ymax=1.0, ymin=0.0,
                      zmax=1.0, zmin=0.0)

    #
    # f = d π² ∏ sin(π x_i), d = 3, so that u = sin(πx) sin(πy) sin(πz) solves -∇²u = f
    #
    return 3.0*π^2*sin(π*x)*sin(π*y)*sin(π*z)

end

function user_source_gpu(q, qe, x, y, z)
    T = eltype(q)
    return T(3.0*π^2*sin(π*x)*sin(π*y)*sin(π*z))
end

# Exact solution, used to measure the error of the FFT and Chebyshev solves
# (:sc_spectral), whose grids differ from the mesh.
user_sc_exact(x, y, z) = sin(π*x)*sin(π*y)*sin(π*z)
