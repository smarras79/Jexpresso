
# ── CGL nodes on the reference interval [-1,1]:  ξ_j = cos(jπ/N), j = 0…N ─────
# From Jexpresso's ChebyshevGaussLobattoNodesAndWeights! (basis_structs.jl), which
# orders the nodes from -1 to 1; here they run from 1 to -1.
function cheb_cgl_nodes(N::Int)
    cgl = St_cgl{Float64}(zeros(Float64, N+1), zeros(Float64, N+1))
    ChebyshevGaussLobattoNodesAndWeights!(cgl, N, CPU())
    return reverse(cgl.ξ)
