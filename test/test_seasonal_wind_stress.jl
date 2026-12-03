# Focused tests for the mesh-independent monthly wind reader/interpolator and
# the time-aware assembled source.  No mesh or MPI launch is required.
# Run: julia --project=. --startup-file=no test/test_seasonal_wind_stress.jl

using Test
using Printf
using LinearAlgebra

include(joinpath(@__DIR__, "..", "src", "kernel", "operators",
                 "seasonal_wind_stress.jl"))

@testset "monthly wind spatial interpolation" begin
    lon = collect(1.0:2.0:359.0)
    lat = collect(-89.0:2.0:89.0)
    east = Array{Float64}(undef, 180, 90, 12)
    north = similar(east)
    for month in 1:12, j in eachindex(lat), i in eachindex(lon)
        # Bilinear in each interpolation cell and continuous at the periodic
        # longitude seam through the sin/cos terms.
        east[i,j,month] = sind(lon[i]) + 0.01*lat[j] + month
        north[i,j,month] = cosd(lon[i]) - 0.02*lat[j] - month
    end
    wind = St_monthly_wind_stress(lon, lat, east, north)

    @test interpolate_wind_stress(wind, 41, 31, 4) ==
          (east[21,61,4], north[21,61,4])
    # Mid-cell value is the average of its four corners.
    actual = interpolate_wind_stress(wind, 42, 32, 4)
    expected = ((east[21,61,4] + east[22,61,4] + east[21,62,4] + east[22,62,4])/4,
                (north[21,61,4] + north[22,61,4] + north[21,62,4] + north[22,62,4])/4)
    @test collect(actual) ≈ collect(expected)
    @test interpolate_wind_stress(wind, -1, 0, 1) ==
          interpolate_wind_stress(wind, 359, 0, 1)
    @test interpolate_wind_stress(wind, 360, 0, 1) ==
          interpolate_wind_stress(wind, 0, 0, 1)
    @test interpolate_wind_stress(wind, 20, -100, 1) ==
          interpolate_wind_stress(wind, 20, -89, 1)
    @test interpolate_wind_stress(wind, 20, 100, 1) ==
          interpolate_wind_stress(wind, 20, 89, 1)
    @test_throws ArgumentError interpolate_wind_stress(wind, 0, 0, 0)
end

@testset "360-day monthly time interpolation" begin
    month = 30*86400.0
    @test seasonal_wind_month_weights(0.0, month) == (12, 1, 0.5)
    @test seasonal_wind_month_weights(15*86400.0, month) == (1, 2, 0.0)
    @test seasonal_wind_month_weights(30*86400.0, month) == (1, 2, 0.5)
    @test seasonal_wind_month_weights(345*86400.0, month) == (12, 1, 0.0)
    @test seasonal_wind_month_weights(360*86400.0, month) == (12, 1, 0.5)
end

@testset "assembled geopotential-momentum source" begin
    tau = zeros(Float64, 2, 3, 12)
    tau[:,:,1] .= [1.0 2.0 3.0; -1.0 -2.0 -3.0]
    tau[:,:,12] .= 3 .* tau[:,:,1]
    wind = St_seasonal_wind(tau, 0.015, 1000.0, 30*86400.0, 0.0, 50.0)
    q = zeros(2,4)
    q[:,1] .= 0.015 .* [400.0, 25.0]
    rhs = zeros(2,4)
    seasonal_wind_apply!(rhs, q, wind, 0.0, 2) # half December + half January
    scale = 0.015/1000
    @test rhs[1,2:4] ≈ scale .* [2.0, 4.0, 6.0]
    @test rhs[2,2:4] ≈ 0.5*scale .* [-2.0, -4.0, -6.0]
    @test all(iszero, rhs[:,1])

    # mk/playground wet/dry interface: smooth wind fade and complementary
    # momentum relaxation. At the floor wind is zero; at the midpoint the
    # smoothstep is exactly one half.
    regularized = St_seasonal_wind(tau, 0.015, 1000.0, 30*86400.0, 0.0,
                                   50.0, 1.0, 2.0e-4)
    q2 = zeros(2,4)
    q2[:,1] .= 0.015 .* [1.0, 25.5]
    q2[:,2] .= [3.0, 4.0]
    rhs2 = zeros(2,4)
    seasonal_wind_apply!(rhs2, q2, regularized, 15*86400.0, 2)
    @test rhs2[1,2] ≈ -2.0e-4*3.0
    @test rhs2[1,3:4] == [0.0, 0.0]
    @test rhs2[2,2] ≈ -0.5*scale + -0.5*2.0e-4*4.0
end

@testset "authoritative Hellerman-Rosenstein archive" begin
    path = joinpath(@__DIR__, "..", "problems", "ShallowWater",
                    "NorthAtlanticReducedGravity", "data", "raw", "m01.12")
    wind = read_hellerman_rosenstein(path)
    @test size(wind.tau_east) == (180,90,12)
    @test size(wind.tau_north) == (180,90,12)
    # The first fixed-width eastward value is 0.1390 dyn cm^-2 in the
    # authoritative file; the reader must expose SI units.
    @test wind.tau_east[1,1,1] ≈ 0.01390
    @test all(isfinite, wind.tau_east)
    @test all(isfinite, wind.tau_north)

    # The spherical builder consumes Jexpresso's 3 x npoin coordinate layout,
    # and its Cartesian stress must be tangent while preserving the sampled
    # local east/north components.
    locations = ((-40.0, 30.0), (-75.0, 45.0), (-10.0, 60.0))
    coords = zeros(3, length(locations))
    for (i, (lambda, phi)) in enumerate(locations)
        coords[:,i] .= (cosd(phi)*cosd(lambda), cosd(phi)*sind(lambda), sind(phi))
    end
    mesh = (coords=coords, npoin=length(locations))
    inputs = Dict{Symbol,Any}(:lseasonal_wind => true,
                              :seasonal_wind_file => path,
                              :seasonal_wind_gprime => 0.015,
                              :seasonal_wind_density => 1000.0,
                              :seasonal_wind_month_days => 30.0)
    sampled = build_seasonal_wind(mesh, inputs; verbose=false)
    for (i, (lambda, phi)) in enumerate(locations), month in (1, 7, 12)
        cart = sampled.tau_cartesian[i,:,month]
        east_basis = [-sind(lambda), cosd(lambda), 0.0]
        north_basis = [-sind(phi)*cosd(lambda), -sind(phi)*sind(lambda), cosd(phi)]
        expected_east, expected_north = interpolate_wind_stress(wind, lambda, phi, month)
        @test dot(cart, coords[:,i]) ≈ 0.0 atol=2e-16
        @test dot(cart, east_basis) ≈ expected_east
        @test dot(cart, north_basis) ≈ expected_north
    end
end
