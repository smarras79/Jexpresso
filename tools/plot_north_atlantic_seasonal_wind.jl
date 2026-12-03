#!/usr/bin/env julia
# Plot the exact Jexpresso interpolation routine on the vertices of the
# North Atlantic 100 km Gmsh grid.  Monthly fields are shown at their centres.

ENV["GKSwstype"] = "100"
using Printf
using Plots

include(joinpath(@__DIR__, "..", "src", "kernel", "operators",
                 "seasonal_wind_stress.jl"))

case_dir = joinpath(@__DIR__, "..", "problems", "ShallowWater",
                    "NorthAtlanticReducedGravity")
data_file = joinpath(case_dir, "data", "raw", "m01.12")
mesh_file = joinpath(case_dir, "..", "NorthAtlanticTsunami",
                     "north_atlantic_100km.msh")
output_file = length(ARGS) == 1 ? abspath(ARGS[1]) :
              joinpath(case_dir, "validation",
                       "hellerman_wind_on_north_atlantic_100km.png")

function gmsh2_nodes(path)
    return open(path, "r") do io
        while !eof(io)
            strip(readline(io)) == "\$Nodes" || continue
            n = parse(Int, strip(readline(io)))
            xyz = Matrix{Float64}(undef, n, 3)
            for i in 1:n
                fields = split(readline(io))
                xyz[i,1] = parse(Float64, fields[2])
                xyz[i,2] = parse(Float64, fields[3])
                xyz[i,3] = parse(Float64, fields[4])
            end
            return xyz
        end
    end
    error("No Gmsh 2 node block found in $path")
end

function arrow_nodes(longitude, latitude)
    selected = Int[]
    for target_lat in 3.0:7.0:66.0, target_lon in -94.0:9.0:-4.0
        distance2 = (longitude .- target_lon).^2 .+
                    ((latitude .- target_lat) .* 1.3).^2
        i = argmin(distance2)
        distance2[i] < 35.0 && push!(selected, i)
    end
    return unique(selected)
end

wind = read_hellerman_rosenstein(data_file)
xyz = gmsh2_nodes(mesh_file)
longitude = rad2deg.(atan.(xyz[:,2], xyz[:,1]))
latitude = rad2deg.(atan.(xyz[:,3], hypot.(xyz[:,1], xyz[:,2])))
months = (1, 4, 7, 10)
names = ("January", "April", "July", "October")
east = Dict{Int,Vector{Float64}}()
north = Dict{Int,Vector{Float64}}()
magnitude = Dict{Int,Vector{Float64}}()
for month in months
    values = interpolate_wind_stress.(Ref(wind), longitude, latitude, month)
    east[month] = first.(values)
    north[month] = last.(values)
    magnitude[month] = hypot.(east[month], north[month])
end
color_max = maximum(maximum(magnitude[m]) for m in months)
arrows = arrow_nodes(longitude, latitude)

panels = map(zip(months, names)) do (month, name)
    p = scatter(longitude, latitude;
                marker_z=magnitude[month], markersize=2.0, markerstrokewidth=0,
                color=:viridis, clims=(0.0, color_max), colorbar=true,
                colorbar_title="|tau| (N/m^2)", title=name,
                xlabel="longitude (deg)", ylabel="latitude (deg)",
                xlims=(-100, 2), ylims=(-2, 68), aspect_ratio=:equal,
                legend=false, framestyle=:box)
    # A 0.1 N/m^2 arrow is 4 plot degrees long.  Components are in the local
    # east/north basis, so this overlay also checks component orientation.
    quiver!(p, longitude[arrows], latitude[arrows];
            quiver=(40 .* east[month][arrows], 40 .* north[month][arrows]),
            color=:black, linewidth=0.7)
    return p
end

mkpath(dirname(output_file))
plot(panels...; layout=(2,2), size=(1500,1000), dpi=160,
     plot_title="Hellerman-Rosenstein (1983) wind stress on North Atlantic 100 km mesh",
     plot_titlefontsize=18)
savefig(output_file)
@printf("Wrote %s\n", output_file)
