# Monthly wind-stress climatologies on a spherical grid.
#
# The data reader is deliberately independent of the SEM mesh.  It returns a
# regular longitude/latitude climatology that can be sampled at arbitrary
# points; build_seasonal_wind then performs that sampling once, at setup, for
# the nodes of any spherical Jexpresso mesh.  The ODE right-hand side only
# interpolates between two already sampled monthly fields.

export St_monthly_wind_stress
export St_seasonal_wind
export read_hellerman_rosenstein
export interpolate_wind_stress
export build_seasonal_wind
export seasonal_wind_month_weights
export seasonal_wind_apply!

struct St_monthly_wind_stress{T, A<:AbstractArray{T,3}}
    longitude::Vector{T}
    latitude::Vector{T}
    tau_east::A
    tau_north::A
end

"""
    read_hellerman_rosenstein(path; T=Float64)

Read NCAR GDEX dataset d232000 (`m01.12`).  Each monthly eastward grid is
followed by its northward grid.  The native 180 x 90 grid is 1:2:359 degrees
east and -89:2:89 degrees north.  The archive unit, dyn cm^-2, is converted to
N m^-2 on input (1 dyn cm^-2 = 0.1 N m^-2).
"""
function read_hellerman_rosenstein(path::AbstractString; T::Type{<:AbstractFloat}=Float64)
    nlon, nlat, nmonth = 180, 90, 12
    tau = Array{T}(undef, nlon, nlat, 2, nmonth)
    values = Vector{T}(undef, nlon*nlat)

    open(path, "r") do io
        for month in 1:nmonth, component in 1:2
            eof(io) && error("Unexpected end of Hellerman-Rosenstein file before month $month component $component")
            header = split(readline(io))
            length(header) == 2 || error("Invalid Hellerman-Rosenstein header for month $month component $component")
            file_month = parse(Int, header[1])
            file_component = parse(Int, header[2])
            (file_month == month && file_component == component) ||
                error("Unexpected Hellerman-Rosenstein record ($file_month,$file_component); expected ($month,$component)")

            offset = 0
            for _ in 1:1080
                fields = split(readline(io))
                length(fields) == 15 || error("Invalid Hellerman-Rosenstein data record in month $month component $component")
                @inbounds for field in fields
                    offset += 1
                    values[offset] = parse(T, field) * T(0.1)
                end
            end
            offset == length(values) || error("Incomplete Hellerman-Rosenstein grid")
            @views tau[:,:,component,month] .= reshape(values, nlon, nlat)
        end
        # Whitespace after the final fixed-width record is harmless, but a
        # further non-empty record usually means the wrong source file.
        for line in eachline(io)
            isempty(strip(line)) || error("Unexpected records after month 12 component 2 in $path")
        end
    end

    lon = collect(T, 1:2:359)
    lat = collect(T, -89:2:89)
    return St_monthly_wind_stress(lon, lat, copy(@view(tau[:,:,1,:])),
                                  copy(@view(tau[:,:,2,:])))
end

"""
    interpolate_wind_stress(climatology, longitude, latitude, month)

Bilinearly interpolate one monthly stress vector. Longitude is in degrees and
is periodic; latitude is in degrees and is clamped to the native [-89, 89]
cell-centre range. Returns `(tau_east, tau_north)` in N m^-2.
"""
@inline function interpolate_wind_stress(wind::St_monthly_wind_stress{T},
                                         longitude::Real, latitude::Real,
                                         month::Integer) where {T}
    1 <= month <= 12 || throw(ArgumentError("month must be in 1:12 (got $month)"))
    nlon = length(wind.longitude)
    nlat = length(wind.latitude)
    dlon = wind.longitude[2] - wind.longitude[1]
    dlat = wind.latitude[2] - wind.latitude[1]

    # Periodic longitude: the interval between 359 E and 1 E is an ordinary
    # interpolation cell, not a special extrapolation case.
    xi = mod(T(longitude) - wind.longitude[1], T(360)) / dlon
    ilo0 = floor(Int, xi)
    wx = xi - T(ilo0)
    ilo = mod(ilo0, nlon) + 1
    ihi = mod(ilo, nlon) + 1

    lat = clamp(T(latitude), wind.latitude[1], wind.latitude[end])
    eta = (lat - wind.latitude[1]) / dlat
    # ila0 is a zero-based LOWER index, so its largest legal value is nlat-2.
    # At the northmost native centre eta=nlat-1 and wy=1, selecting row nlat.
    ila0 = min(floor(Int, eta), nlat - 2)
    wy = eta - T(ila0)
    ila = ila0 + 1
    iha = ila + 1

    omt_x = one(T) - wx
    omt_y = one(T) - wy
    @inbounds begin
        east = omt_y*(omt_x*wind.tau_east[ilo,ila,month] + wx*wind.tau_east[ihi,ila,month]) +
               wy*(omt_x*wind.tau_east[ilo,iha,month] + wx*wind.tau_east[ihi,iha,month])
        north = omt_y*(omt_x*wind.tau_north[ilo,ila,month] + wx*wind.tau_north[ihi,ila,month]) +
                wy*(omt_x*wind.tau_north[ilo,iha,month] + wx*wind.tau_north[ihi,iha,month])
    end
    return east, north
end

struct St_seasonal_wind{T, A<:AbstractArray{T,3}}
    tau_cartesian::A          # npoin x 3 x 12, N m^-2
    gprime::T                 # m s^-2; q[:,1] = gprime * h
    density::T                # kg m^-3
    month_seconds::T          # 30 days by default
    time_origin::T            # model time corresponding to 1 January 00:00
    wet_depth::T              # full stress above this depth; <= hmin disables taper
    hmin::T                   # dry-film floor, in metres
    dry_relaxation::T         # momentum relaxation rate at the dry-film floor [s^-1]
end

# Backwards-compatible constructor used by focused tests and downstream decks
# that predate the wet/dry interface regularisation.
St_seasonal_wind(tau, gprime, density, month_seconds, time_origin, wet_depth) =
    St_seasonal_wind(tau, gprime, density, month_seconds, time_origin,
                     wet_depth, zero(gprime), zero(gprime))

"""
    seasonal_wind_month_weights(t, month_seconds, time_origin=0)

Return `(month0, month1, alpha)` for cyclic, piecewise-linear interpolation
between monthly means. Monthly fields are located at the centres of equal
months, so January is exact at day 15 for a 30-day month and 1 January is the
midpoint between December and January.
"""
@inline function seasonal_wind_month_weights(t::Real, month_seconds::Real,
                                             time_origin::Real=zero(t))
    month_seconds > 0 || throw(ArgumentError("month_seconds must be positive"))
    phase = mod((t - time_origin) / month_seconds, 12)
    centred = phase - 0.5
    base = floor(Int, centred)
    alpha = centred - base
    month0 = mod(base, 12) + 1
    month1 = mod(base + 1, 12) + 1
    return month0, month1, alpha
end

@inline seasonal_wind_apply!(RHS, q, ::Nothing, t, npoin::Int) = RHS

function seasonal_wind_apply!(RHS::AbstractMatrix{T}, q,
                              wind::St_seasonal_wind{T}, t,
                              npoin::Int) where {T}
    month0, month1, alpha0 = seasonal_wind_month_weights(t, wind.month_seconds,
                                                         wind.time_origin)
    alpha = T(alpha0)
    beta = one(T) - alpha
    scale = wind.gprime / wind.density
    taper = wind.wet_depth > wind.hmin
    tau = wind.tau_cartesian

    @inbounds for ip in 1:npoin
        _sphere_wind_node!(ip, RHS, q, tau, month0, month1, alpha, beta, scale,
                           wind.gprime, wind.hmin, wind.wet_depth, wind.dry_relaxation, taper)
    end
    return RHS
end

@inline function _sphere_wind_node!(ip, RHS, q, tau, month0, month1, alpha::T, beta, scale,
                                    gprime, hmin, wet_depth, dry_relaxation, taper) where {T}
    @inbounds begin
        h = q[ip,1] / gprime
        if taper
            s = clamp((h - hmin) / (wet_depth - hmin),
                      zero(T), one(T))
            # The smoothstep used by mk/playground: no slope discontinuity at
            # either side of the wet/dry transition.
            wet = s*s*(T(3) - T(2)*s)
        else
            wet = one(T)
        end
        factor = scale * wet
        RHS[ip,2] += factor*(beta*tau[ip,1,month0] + alpha*tau[ip,1,month1])
        RHS[ip,3] += factor*(beta*tau[ip,2,month0] + alpha*tau[ip,2,month1])
        RHS[ip,4] += factor*(beta*tau[ip,3,month0] + alpha*tau[ip,3,month1])
        # Artificial dry-film nodes receive no wind and relax any momentum
        # imported by the continuous operator. This is the spherical analogue
        # of ReducedGravity_entrain's complementary dry relaxation.
        sigma = (one(T) - wet) * dry_relaxation
        RHS[ip,2] -= sigma*q[ip,2]
        RHS[ip,3] -= sigma*q[ip,3]
        RHS[ip,4] -= sigma*q[ip,4]
    end
    return nothing
end

"""
    build_seasonal_wind(mesh, inputs; verbose=true)

Load and bilinearly sample a monthly climatology at every node of a spherical
mesh. Returns `nothing` unless `inputs[:lseasonal_wind] == true`.
"""
function build_seasonal_wind(mesh, inputs; verbose::Bool=true)
    get(inputs, :lseasonal_wind, false) == true || return nothing
    path = String(get(inputs, :seasonal_wind_file, ""))
    isempty(path) && error(":lseasonal_wind => true requires :seasonal_wind_file")
    isfile(path) || error("Seasonal wind-stress file not found: $path")

    TF = eltype(mesh.coords)
    climatology = read_hellerman_rosenstein(path; T=TF)
    npoin = Int(mesh.npoin)
    tau = Array{TF}(undef, npoin, 3, 12)

    @inbounds for ip in 1:npoin
        x = mesh.coords[1,ip]
        y = mesh.coords[2,ip]
        z = mesh.coords[3,ip]
        radius_xy = hypot(x, y)
        longitude = rad2deg(atan(y, x))
        latitude = rad2deg(atan(z, radius_xy))
        lambda = atan(y, x)
        phi = atan(z, radius_xy)
        sinlambda, coslambda = sincos(lambda)
        sinphi, cosphi = sincos(phi)
        for month in 1:12
            east, north = interpolate_wind_stress(climatology, longitude,
                                                   latitude, month)
            # tau = tau_east*e_east + tau_north*e_north.
            tau[ip,1,month] = -east*sinlambda - north*sinphi*coslambda
            tau[ip,2,month] =  east*coslambda - north*sinphi*sinlambda
            tau[ip,3,month] =  north*cosphi
        end
    end

    gprime = TF(get(inputs, :seasonal_wind_gprime,
                    get(inputs, :sphere_gravity, 9.80616)))
    density = TF(get(inputs, :seasonal_wind_density, 1000.0))
    month_days = TF(get(inputs, :seasonal_wind_month_days, 30.0))
    origin = TF(get(inputs, :seasonal_wind_time_origin, 0.0))
    wet_depth = TF(get(inputs, :seasonal_wind_wet_depth, 50.0))
    hmin = TF(get(inputs, :swe_hmin, 0.0))
    dry_relaxation = TF(get(inputs, :seasonal_wind_dry_relaxation, 0.0))
    gprime > 0 || error(":seasonal_wind_gprime must be positive")
    density > 0 || error(":seasonal_wind_density must be positive")
    month_days > 0 || error(":seasonal_wind_month_days must be positive")
    hmin >= 0 || error(":swe_hmin must be nonnegative")
    dry_relaxation >= 0 || error(":seasonal_wind_dry_relaxation must be nonnegative")
    wet_depth <= hmin && dry_relaxation > 0 &&
        error(":seasonal_wind_wet_depth must exceed :swe_hmin when dry relaxation is enabled")

    verbose && @printf(" #   seasonal wind: %s\n #     bilinear 2-degree spatial interpolation; linear 30-day monthly interpolation\n",
                       basename(path))
    return St_seasonal_wind(tau, gprime, density, month_days*TF(86400),
                            origin, wet_depth, hmin, dry_relaxation)
end
