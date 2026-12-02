# SAM perturb_type=0 statistics on the GIGALES SEM nodes.
# SAM: t += 0.02*(6-k)*(1-2*U), k=1:5. In GATE_IDEAL these
# levels span z=[0,250) m with centers 25,75,125,175,225 m.
# Coordinate-keyed SplitMix64 supplies reproducible U in [0,1), independent
# of MPI partition; x/y wrap at the 60 km / 12 km periodic domain boundaries.
# This matches the distribution and amplitude profile, not SAM's realization.
@inline function _sam0_mix(x::UInt64)
    x += 0x9e3779b97f4a7c15
    x = (x ⊻ (x >> 30)) * 0xbf58476d1ce4e5b9
    x = (x ⊻ (x >> 27)) * 0x94d049bb133111eb
    return x ⊻ (x >> 31)
end
@inline function gigales_sam0_noise(x, y, z, seed::UInt64)
    # Use the same millimetre coordinate for layer selection and hashing:
    # e.g. 99.99999999999999 and 100.0 must select the same SAM layer.
    iz_mm = round(Int64, z * 1000.0)
    (0 <= iz_mm < 250_000) || return 0.0
    k = div(iz_mm, 50_000) + 1
    ix = UInt64(mod(round(Int64, x * 1000.0), 60_000_000))
    iy = UInt64(mod(round(Int64, y * 1000.0), 12_000_000))
    iz = UInt64(iz_mm)
    h = _sam0_mix(seed ⊻ _sam0_mix(ix) ⊻ _sam0_mix(iy + 0x243f6a8885a308d3) ⊻ _sam0_mix(iz + 0x13198a2e03707344))
    u = Float64(h >> 11) * 0x1.0p-53
    return 0.02 * (6-k) * (1.0 - 2.0*u)
end
