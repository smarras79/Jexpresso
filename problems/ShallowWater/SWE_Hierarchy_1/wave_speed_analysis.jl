"""Utilities for measuring a SWE_Hierarchy_1 wave on a mesh cross-section."""
module SWE_H1WaveSpeedAnalysis

using MPI

export cross_section_peak, fit_wave_speed

"""
    cross_section_peak(state, params, comm; section_y, x_min, x_max,
                       h_reference=0.0, coordinate_tolerance=1e-6)

Find the maximum-depth mesh point on a horizontal section restricted to the
requested x interval. Returns `(x, height_perturbation)`. MPI reductions make
the calculation work with both a serial mesh and a partitioned mesh.
"""
function cross_section_peak(state, params, comm;
                            section_y::Real, x_min::Real, x_max::Real,
                            h_reference::Real=0.0,
                            coordinate_tolerance::Real=1e-6)
    coords = params.mesh.coords
    local_peak = -Inf
    local_x = Inf

    for ip in 1:params.mesh.npoin
        x = coords[1, ip]
        y = coords[2, ip]
        abs(y - section_y) <= coordinate_tolerance || continue
        x_min - coordinate_tolerance <= x <= x_max + coordinate_tolerance || continue
        depth = state[ip]
        if depth > local_peak || (depth == local_peak && x < local_x)
            local_peak = depth
            local_x = x
        end
    end

    peak_depth = MPI.Allreduce(local_peak, MPI.MAX, comm)
    candidate_x = (isfinite(local_peak) && abs(local_peak - peak_depth) <= 1e-12) ? local_x : Inf
    peak_x = MPI.Allreduce(candidate_x, MPI.MIN, comm)
    isfinite(peak_x) || error("No mesh points found on y = $section_y m in x ∈ [$x_min, $x_max] m")
    return (x=peak_x, height=peak_depth - h_reference)
end

"""
    fit_wave_speed(times, positions)

Fit `position = intercept + slope*time` by ordinary least squares and return
the signed slope, its magnitude (`speed`), intercept, and coefficient of
determination.
"""
function fit_wave_speed(times, positions)
    length(times) == length(positions) || throw(ArgumentError("times and positions must have equal length"))
    length(times) >= 2 || throw(ArgumentError("at least two samples are required"))

    t̄ = sum(times) / length(times)
    x̄ = sum(positions) / length(positions)
    denominator = sum((t - t̄)^2 for t in times)
    denominator > 0 || throw(ArgumentError("sample times must not all be identical"))
    slope = sum((times[i] - t̄) * (positions[i] - x̄) for i in eachindex(times)) / denominator
    intercept = x̄ - slope * t̄
    residual_sum = sum((positions[i] - (intercept + slope * times[i]))^2 for i in eachindex(times))
    total_sum = sum((x - x̄)^2 for x in positions)
    r_squared = iszero(total_sum) ? 1.0 : 1 - residual_sum / total_sum

    return (slope=slope, speed=abs(slope), intercept=intercept, r_squared=r_squared)
end

end # module SWE_H1WaveSpeedAnalysis
