#!/usr/bin/env julia
# Render the circulation diagnostics that can be compared with Figure 7 of
# Thiry et al. (2024) from one NorthAtlanticReducedGravity VTK snapshot.

ENV["GKSwstype"] = "100"

using Printf
using Plots
using Statistics

include(joinpath(@__DIR__, "vtu_reader.jl"))

const H0 = parse(Float64, get(ENV, "NORTH_ATLANTIC_H0", "400"))
const GPRIME = 0.015
const GRAVITY = 9.81

function usage()
    println(stderr, "usage: julia --project=. tools/plot_north_atlantic_spinup.jl " *
                    "SNAPSHOT.pvtu [OUTPUT.png]")
    exit(2)
end

isempty(ARGS) && usage()
snapshot = abspath(ARGS[1])
isfile(snapshot) || error("no such snapshot: $snapshot")
output = length(ARGS) >= 2 ? abspath(ARGS[2]) :
         joinpath(dirname(snapshot), splitext(basename(snapshot))[1] * "_diagnostics.png")

grid = read_vtk_grid(snapshot)
required = ("ip", "lon", "lat", "h", "u", "v", "w", "vorticity")
missing = filter(name -> !haskey(grid.data, name), required)
isempty(missing) || error("missing VTK field(s): " * join(missing, ", "))

# Parallel VTK files repeat points on partition interfaces. The writer records
# the global SEM point number as `ip`, so retain one copy of every physical
# point before plotting.
ids = round.(Int, grid.data["ip"])
keep_by_id = Dict{Int,Int}()
for i in eachindex(ids)
    keep_by_id[ids[i]] = i
end
keep = sort!(collect(values(keep_by_id)); by=i -> ids[i])

lon = grid.data["lon"][keep]
lat = grid.data["lat"][keep]
h = grid.data["h"][keep]
u = grid.data["u"][keep]
v = grid.data["v"][keep]
w = grid.data["w"][keep]
zeta = grid.data["vorticity"][keep]
speed = sqrt.(u.^2 .+ v.^2 .+ w.^2)

# In this one-active-layer reduced-gravity model, g'*(h-H0) is the pressure
# anomaly. Dividing by ordinary gravity gives the equivalent free-surface
# elevation, the closest available analogue of Figure 7b's SSH.
ssh_proxy = (GPRIME / GRAVITY) .* (h .- H0)

common = (markersize=1.6, markerstrokewidth=0, legend=false,
          xlims=(-100, 12), ylims=(0, 66), aspect_ratio=:equal,
          xlabel="longitude (deg)", ylabel="latitude (deg)",
          framestyle=:box, colorbar=true)

zlim = quantile(abs.(zeta), 0.995)
p1 = scatter(lon, lat; common..., marker_z=zeta, color=:balance,
             clims=(-zlim, zlim), colorbar_title="s^-1",
             title="(a) relative vorticity")

slim = quantile(abs.(ssh_proxy), 0.995)
p2 = scatter(lon, lat; common..., marker_z=ssh_proxy, color=:balance,
             clims=(-slim, slim), colorbar_title="m",
             title="(b) reduced-gravity SSH proxy")

p3 = scatter(lon, lat; common..., marker_z=speed, color=:thermal,
             clims=(0, quantile(speed, 0.995)), colorbar_title="m s^-1",
             title="(c) upper-layer current speed")

p4 = scatter(lon, lat; common..., marker_z=h, color=:viridis,
             clims=extrema(h), colorbar_title="m",
             title="(d) active-layer thickness")

index_match = match(r"sphere_(\d+)", basename(snapshot))
age = index_match === nothing ? "" :
      @sprintf(" at model year %.2f", parse(Int, index_match.captures[1]) / 12)
title = "North Atlantic seasonal-wind reduced-gravity spin-up" * age

mkpath(dirname(output))
plot(p1, p2, p3, p4; layout=(2, 2), size=(1600, 1050), dpi=160,
     plot_title=title, plot_titlefontsize=18)
savefig(output)

@printf("Wrote %s\n", output)
@printf("points=%d  h=[%.3f, %.3f] m  max speed=%.4f m/s  zeta=[%.4e, %.4e] s^-1  SSH proxy=[%.4f, %.4f] m\n",
        length(keep), extrema(h)..., maximum(speed), extrema(zeta)...,
        extrema(ssh_proxy)...)
