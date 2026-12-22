#
# Sweep of the static-condensation benchmark over polynomial orders, with a
# side-by-side comparison against the "Q nodal" values of
# docs/ElementLearning/systematic_condensation_report.pdf.
#
#   2d: problems/Elliptic/staticCondensation2d, 16 x 16 quadrilaterals
#   3d: problems/Elliptic/staticCondensation3d, 4 x 4 x 4 hexahedra
#
# Run from the repository root:
#   julia --project=. tools/static_condensation_sweep.jl [solver] [nreps] [orders] [2d|3d]
# e.g. ... amg 3 3,4,5,6,7,8 3d
# Defaults: cholesky, 3 repetitions, orders 4,6,8, 2d. Solvers: cholesky, jacobi, amg.
# The report has p = 2, 4, 6, 8 only.
#
using Jexpresso
using Printf

solver = length(ARGS) >= 1 ? ARGS[1] : "cholesky"
nreps  = length(ARGS) >= 2 ? ARGS[2] : "3"
dim    = length(ARGS) >= 4 ? ARGS[4] : "2d"
dim in ("2d", "3d") || error("the fourth argument must be 2d or 3d")
orders = length(ARGS) >= 3 ? Tuple(parse.(Int, split(ARGS[3], ","))) : (4, 6, 8)
all(>=(3), orders) || error("orders must be 3 or larger")
# value of the report for order p from a tuple given for p = 2, 4, 6, 8 (nothing for other orders)
report_val(t, p) = (iseven(p) && 2 <= p <= 8) ? t[p ÷ 2] : nothing

# Report values, Q nodal: Full/Condensed total-time ratio for p = 2, 4, 6, 8 (page 1),
# CG iterations Full => Condensed (page 4), and at p = 8 the mean totals in seconds
# (page 2), free DOFs and nnz (page 5).
if dim == "2d"
    const CASE         = "staticCondensation2d"
    const TITLE        = "2D Poisson, 16x16 quadrilaterals"
    const REPORT_RATIO = Dict("cholesky" => (0.58, 1.29, 2.65, 4.74),
                              "jacobi"   => (0.46, 0.63, 1.06, 2.21),
                              "amg"      => (0.59, 1.13, 2.84, 8.05))
    const REPORT_P8    = Dict("cholesky" => (full = 0.507, condensed = 0.107),
                              "jacobi"   => (full = 0.106, condensed = 0.0476),
                              "amg"      => (full = 0.696, condensed = 0.0854))
    const REPORT_ITERS = Dict("jacobi" => ((3, 2), (10, 4), (22, 6), (38, 8)),
                              "amg"    => ((16, 15), (37, 24), (58, 31), (81, 36)))
    const REPORT_DOFS  = (16129, 3585)
    const REPORT_NNZ   = (1.555e6, 0.194e6)
else
    const CASE         = "staticCondensation3d"
    const TITLE        = "3D Poisson, 4x4x4 hexahedra"
    const REPORT_RATIO = Dict("cholesky" => (0.70, 1.69, 2.60, 3.01),
                              "jacobi"   => (0.63, 1.19, 1.97, 1.85),
                              "amg"      => (0.72, 1.59, 3.62, 3.87))
    const REPORT_P8    = Dict("cholesky" => (full = 10.0, condensed = 3.33),
                              "jacobi"   => (full = 3.19, condensed = 1.73),
                              "amg"      => (full = 9.26, condensed = 2.38))
    const REPORT_ITERS = Dict("jacobi" => ((4, 3), (20, 10), (42, 21), (68, 28)),
                              "amg"    => ((8, 8), (21, 15), (34, 20), (48, 24)))
    const REPORT_DOFS  = (29791, 7839)
    const REPORT_NNZ   = (23.640e6, 4.207e6)
end

outdir = joinpath("output", "Elliptic", CASE, "output")
stages = ("assembly", "condensation", "preparation", "setup", "solve", "recovery")

function read_case(file)
    lines  = readlines(file)
    header = split(lines[1], ",")
    rows   = [Dict(zip(header, split(l, ","))) for l in lines[2:end]]
    return rows
end
col(rows, mode, name) = [parse(Float64, r[name]) for r in rows if r["mode"] == mode]
mean(v)   = sum(v)/length(v)
median(v) = (s = sort(v); n = length(s); isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1])/2)

results = Dict{Int,Any}()
for p in orders
    ENV["SC_NOP"]    = string(p)
    ENV["SC_SOLVER"] = solver
    ENV["SC_NREPS"]  = nreps
    Jexpresso.run_case("Elliptic", CASE)
    results[p] = read_case(joinpath(outdir, "static_condensation_nop$(p)_$(solver).csv"))
end

println()
println(" ", TITLE, ", nodal LGL basis, solver = ", solver, ", ", nreps, " repetitions")
println()
@printf(" %-3s %9s %9s %11s %11s | %10s %10s %8s %8s | %9s %9s\n",
        "p", "DOFs F", "DOFs C", "nnz F", "nnz C", "total F[s]", "total C[s]", "F/C", "report", "pair L2", "L2 error")
for (k, p) in enumerate(orders)
    r  = results[p]
    tF = col(r, "full", "total"); tC = col(r, "condensed", "total")
    @printf(" %-3d %9d %9d %11d %11d | %10.4f %10.4f %8.2f %8.2f | %9.2e %9.2e\n",
            p, col(r, "full", "ndof")[1], col(r, "condensed", "ndof")[1],
            col(r, "full", "nnz")[1], col(r, "condensed", "nnz")[1],
            mean(tF), mean(tC), median(tF ./ tC),
            (haskey(REPORT_RATIO, solver) && report_val(REPORT_RATIO[solver], p) !== nothing) ? report_val(REPORT_RATIO[solver], p) : NaN,
            col(r, "full", "pair_L2")[1], col(r, "condensed", "L2_error")[1])
end

if solver != "cholesky"
    println()
    println(" CG iterations, Full -> Condensed (report)")
    for (k, p) in enumerate(orders)
        r = results[p]
        @printf(" %-3d %5d -> %-5d", p, col(r, "full", "iterations")[1], col(r, "condensed", "iterations")[1])
        if haskey(REPORT_ITERS, solver) && report_val(REPORT_ITERS[solver], p) !== nothing
            @printf("   (%2d -> %-2d)", report_val(REPORT_ITERS[solver], p)...)
        else
            @printf("   (  n/a   )")
        end
        @printf("   solve residual %.1e / %.1e\n", col(r, "full", "solve_residual")[1], col(r, "condensed", "solve_residual")[1])
    end
end

println()
println(" Mean stage times [s], Full | Condensed")
@printf(" %-3s", "p")
for s in stages; @printf(" %21s", s); end
println()
for p in orders
    r = results[p]
    @printf(" %-3d", p)
    for s in stages
        @printf(" %10.5f|%10.5f", mean(col(r, "full", s)), mean(col(r, "condensed", s)))
    end
    println()
end

println()
println(" Mean times [s] without the assembly stage, Full | Condensed | ratio")
for p in orders
    r  = results[p]
    sF = mean(col(r, "full", "total"))      - mean(col(r, "full", "assembly"))
    sC = mean(col(r, "condensed", "total")) - mean(col(r, "condensed", "assembly"))
    @printf(" %-3d %10.5f | %10.5f | %6.2f\n", p, sF, sC, sF/sC)
end

println()
@printf(" Report at p = 8 (Q nodal): free DOFs %d / %d, nnz %.3e / %.3e", REPORT_DOFS..., REPORT_NNZ...)
if haskey(REPORT_P8, solver)
    @printf(", totals %.3f s / %.3f s", REPORT_P8[solver].full, REPORT_P8[solver].condensed)
end
println()
