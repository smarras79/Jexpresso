#
# Sweep of the parametric parabolic benchmark (problems/Parabolic/heatParametric2d)
# over the polynomial order, with a summary of the timings.
#
# Run from the repository root:
#   julia --project=. tools/parametric_parabolic_sweep.jl [orders] [samples]
# e.g. ... 4,6,8 10
# Defaults: orders 4,6,8 and 10 samples of the parameters. The other settings are the
# PP_* environment variables listed in the user_inputs.jl of the case.
#
# The error runs need the reference solutions (p = 12 on 32 x 32 elements). They are
# computed first if the folder PP_REF_DIR does not exist yet.
#
using Jexpresso
using Printf

const CASE   = "heatParametric2d"
const OUTDIR = joinpath("output", "Parabolic", CASE, "output")
const RESDIR = joinpath("output", "Parabolic", CASE, "results")
const REFDIR = get(ENV, "PP_REF_DIR", joinpath("output", "Parabolic", CASE, "reference"))

orders  = length(ARGS) >= 1 ? parse.(Int, split(ARGS[1], ",")) : [4, 6, 8]
samples = length(ARGS) >= 2 ? ARGS[2] : "10"
all(>=(3), orders) || error("orders must be 3 or larger")

run_with(settings) = withenv(() -> Jexpresso.run_case("Parabolic", CASE), settings...)

if parse(Bool, get(ENV, "PP_ERRORS", "true")) && !isdir(REFDIR)
    run_with(["PP_REFERENCE" => "true", "PP_REF_DIR" => REFDIR, "PP_SAMPLES" => "1",
              "PP_NOP" => "12", "PP_MESH" => "unit_square_32x32.msh"])
end

mkpath(RESDIR)
for p in orders
    run_with(["PP_REFERENCE" => "false", "PP_REF_DIR" => REFDIR, "PP_SAMPLES" => samples, "PP_NOP" => string(p)])
    for kind in ("timings", "errors")
        file = "parametric_parabolic_nop$(p)_$(kind).csv"
        isfile(joinpath(OUTDIR, file)) && cp(joinpath(OUTDIR, file), joinpath(RESDIR, file); force = true)
    end
end

function read_csv(file)
    lines  = readlines(file)
    header = split(lines[1], ",")
    return [Dict(zip(header, split(l, ","))) for l in lines[2:end]]
end
num(r, k)  = parse(Float64, r[k])
median(v)  = (s = sort(v); n = length(s); isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1])/2)

println()
println(" Parametric heat equation, 16x16 quadrilaterals, backward Euler: medians over repetitions and samples")
println(" total = setup + nsteps * step, up to t = 0.1")
println()
@printf(" %-2s %-8s %-7s %-10s %-9s %10s %10s %10s %8s\n", "p", "case", "dt", "method", "solver", "setup [s]", "step [s]", "total [s]", "its")
for p in orders
    rows = read_csv(joinpath(RESDIR, "parametric_parabolic_nop$(p)_timings.csv"))
    for k in unique((r["case"], r["dt"], r["method"], r["solver"]) for r in rows)
        sel = [r for r in rows if (r["case"], r["dt"], r["method"], r["solver"]) == k]
        tot = median([num(r, "setup") + num(r, "nsteps")*num(r, "step") for r in sel])
        @printf(" %-2d %-8s %-7.0e %-10s %-9s %10.5f %10.6f %10.4f %8.1f %s\n", p, k[1], parse(Float64, k[2]), k[3], k[4],
                median(num.(sel, "setup")), median(num.(sel, "step")), tot, median(num.(sel, "iterations")),
                all(r["converged"] == "true" for r in sel) ? "" : "NOT CONVERGED")
    end
end
println()
println(" Results copied to ", RESDIR)
