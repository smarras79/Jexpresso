# Measure the right-moving internal-wave crest on y=1000 m and fit its speed.
using LinearAlgebra
using Printf

include(joinpath(@__DIR__, "vtu_reader.jl"))

const DEFAULT_OUT = joinpath(@__DIR__, "..", "output", "ShallowWater",
                             "TwoLayerBaroclinicWave", "output")
const PAPER_SPEED = 0.1434
const PAPER_TOLERANCE = 1.0e-3

function pvd_snapshots(output_dir)
    pvd = read(joinpath(output_dir, "simulation.pvd"), String)
    [(time=parse(Float64, m.captures[1]),
      path=joinpath(output_dir, m.captures[2]))
     for m in eachmatch(r"<DataSet\s+timestep=\"([^\"]+)\"\s+file=\"([^\"]+)\"", pvd)]
end

function quadratic_peak(x, f, i)
    (i == firstindex(x) || i == lastindex(x)) && return x[i]
    x1, x2, x3 = x[i-1], x[i], x[i+1]
    y1, y2, y3 = f[i-1], f[i], f[i+1]
    # The centerline grid is uniform to roundoff, so use the standard
    # three-point parabolic vertex. Fall back to the nodal peak if flat.
    dx = 0.5*((x2-x1) + (x3-x2))
    den = y1 - 2y2 + y3
    abs(den) <= eps(maximum(abs, (y1, y2, y3))) && return x2
    return x2 + 0.5dx*(y1-y3)/den
end

function crest_position(grid, time)
    haskey(grid.data, "h2") || error("VTK file has no h2 point field")
    ytol = max(1.0e-8, 1.0e-8*(maximum(grid.y)-minimum(grid.y)))
    ids = findall(i -> abs(grid.y[i]-1000.0) <= ytol && grid.x[i] >= 1000.0,
                  eachindex(grid.x))
    isempty(ids) && error("no VTK nodes found on y=1000 m")
    p = sortperm(grid.x[ids])
    xs = grid.x[ids][p]
    hs = grid.data["h2"][ids][p] .- 20.0

    # Track the outward crest in a deliberately broad window around the
    # analytical trajectory. This excludes the inward/central remnant without
    # fixing the measured location to the predicted speed.
    predicted = 1000.0 + PAPER_SPEED*time
    keep = findall(x -> abs(x-predicted) <= 180.0, xs)
    isempty(keep) && error("no centerline nodes in crest search window at t=$time")
    ilocal = keep[argmax(hs[keep])]
    return quadratic_peak(xs, hs, ilocal), hs[ilocal]
end

function main(output_dir=DEFAULT_OUT)
    rows = NamedTuple[]
    for snapshot in pvd_snapshots(output_dir)
        # Skip initial pulse formation and stop before its finite width reaches
        # the wall. These limits match the default 300:300:4200 s series.
        1500.0 <= snapshot.time <= 4200.0 || continue
        grid = read_vtk_grid(snapshot.path)
        xcrest, amplitude = crest_position(grid, snapshot.time)
        push!(rows, (time=snapshot.time, radius=xcrest-1000.0,
                     amplitude=amplitude))
    end
    length(rows) >= 3 || error("need at least three snapshots between 1500 and 4200 s")

    A = hcat(ones(length(rows)), getfield.(rows, :time))
    intercept, speed = A \ getfield.(rows, :radius)
    residual = A*[intercept, speed] - getfield.(rows, :radius)
    rms = norm(residual)/sqrt(length(rows))

    println("time_s,crest_radius_m,dh2_crest_m")
    for row in rows
        @printf("%.1f,%.8f,%.8e\n", row.time, row.radius, row.amplitude)
    end
    @printf("\nmeasured speed : %.8f m/s\n", speed)
    @printf("paper speed    : %.8f m/s\n", PAPER_SPEED)
    @printf("absolute error : %.8e m/s\n", abs(speed-PAPER_SPEED))
    @printf("fit RMS        : %.8f m\n", rms)
    error_abs = abs(speed-PAPER_SPEED)
    if error_abs <= PAPER_TOLERANCE
        @printf("validation     : PASS (tolerance %.1e m/s)\n", PAPER_TOLERANCE)
    else
        error("baroclinic wave-speed error $error_abs exceeds $PAPER_TOLERANCE m/s")
    end
    return speed
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) &&
    main(isempty(ARGS) ? DEFAULT_OUT : abspath(ARGS[1]))
