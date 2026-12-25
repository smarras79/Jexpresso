# Archived unmodified POSGRDF V1 kernel, renamed only; validation oracle.
function _wb_legacy_visc_v1!(t, Cx, Cy, Cz, SD, Up, Q, Tabs, qn, zwall, Δ2e, Fx, Fy, cT, Gm, wJ, DT, P::_ViscPar, vN::Val{N}) where {N}
    @inbounds begin
        n3 = N * N * N
        e = (t - 1) ÷ n3 + 1; r = (t - 1) - (e - 1) * n3
        k = r ÷ (N * N) + 1;  r -= (k - 1) * N * N
        j = r ÷ N + 1;        i = r - (j - 1) * N + 1
        ip = cT[i, j, k, e]
        grx = Fx[e]; gry = Fy[e]
        G1 = Gm[i, j, k, 1, e]; G2 = Gm[i, j, k, 2, e]; G3 = Gm[i, j, k, 3, e]
        G4 = Gm[i, j, k, 4, e]; G5 = Gm[i, j, k, 5, e]; G6 = Gm[i, j, k, 6, e]
        G7 = Gm[i, j, k, 7, e]; G8 = Gm[i, j, k, 8, e]; G9 = Gm[i, j, k, 9, e]
        iw = 1.0 / wJ[i, j, k, e]
        ξx = G1 * iw; ηx = G2 * iw; ζx = G3 * iw
        ξy = G4 * iw; ηy = G5 * iw; ζy = G6 * iw
        ξz = G7 * iw; ηz = G8 * iw; ζz = G9 * iw

        a, b, d = _grad3(Up, 2, i, j, k, e, cT, DT, vN)
        dudx = a * ξx + b * ηx + d * ζx; dudy = a * ξy + b * ηy + d * ζy; dudz = a * ξz + b * ηz + d * ζz
        a, b, d = _grad3(Up, 3, i, j, k, e, cT, DT, vN)
        dvdx = a * ξx + b * ηx + d * ζx; dvdy = a * ξy + b * ηy + d * ζy; dvdz = a * ξz + b * ηz + d * ζz
        a, b, d = _grad3(Up, 4, i, j, k, e, cT, DT, vN)
        dwdx = a * ξx + b * ηx + d * ζx; dwdy = a * ξy + b * ηy + d * ζy; dwdz = a * ξz + b * ηz + d * ζz

        S11 = dudx; S22 = dvdy; S33 = dwdz
        S12 = 0.5 * (dudy + dvdx); S13 = 0.5 * (dudz + dwdx); S23 = 0.5 * (dvdz + dwdy)
        SS = S11 * S11 + S22 * S22 + S33 * S33 + 2.0 * (S12 * S12 + S13 * S13 + S23 * S23)
        Sij2 = 2.0 * SS
        Sij = sqrt(Sij2)

        N2 = 0.0
        if P.lrich
            if !P.moist
                a, b, d = _grad3(Up, 5, i, j, k, e, cT, DT, vN)
                θr = Up[ip, 5]
                dθdz = a * ξz + b * ηz + d * ζz
                N2 = abs(θr) > SGS_THETA_FLOOR ? (P.g / θr) * dθdz : 0.0
            else
                T = Tabs[ip]; pr = Q[ip, P.np] / 100.0
                a, b, d = _grad3v(Tabs, i, j, k, e, cT, DT, vN)
                dTdz = a * ξz + b * ηz + d * ζz
                a, b, d = _grad3v(qn, i, j, k, e, cT, DT, vN)
                dqndz = a * ξz + b * ηz + d * ζz
                β = T >= 273.15 ? 1.0 : T > 233.15 ? (T - 233.15) / 40.0 : 0.0
                qs_w = qsatw(T, pr); qs_i = qsati(T, pr)
                qs_bl = β * qs_w + (1.0 - β) * qs_i
                if qn[ip] > 0.0
                    dqsdT = β * dtqsatw(T, pr) + (1.0 - β) * dtqsati(T, pr)
                    Γw = (P.g / P.cp) * (1.0 + P.Lc * qs_w / (P.Rair * T)) / (1.0 + P.Lc^2 * qs_w / (P.cp * P.Rvap * T^2))
                    Γi = (P.g / P.cp) * (1.0 + P.Ls * qs_i / (P.Rair * T)) / (1.0 + P.Ls^2 * qs_i / (P.cp * P.Rvap * T^2))
                    Γ = β * Γw + (1.0 - β) * Γi
                    if P.n2w
                        # Durran & Klemp (1982): - g/(1+qw) dqw/dz with qw = qs + qn = qt at a saturated point
                        # (dqn/dz alone drops dqs/dz: a saturated moist adiabat came out unstable by g dqs/dz)
                        a, b, d = _grad3(Up, 6, i, j, k, e, cT, DT, vN)
                        dqwdz = a * ξz + b * ηz + d * ζz
                        N2 = (P.g / T) * (dTdz + Γ) * (1.0 + T / (P.ε + qs_bl) * dqsdT) - P.g / (1.0 + Up[ip, 6]) * dqwdz
                    else
                        N2 = (P.g / T) * (dTdz + Γ) * (1.0 + T / (P.ε + qs_bl) * dqsdT) - P.g / (1.0 + qn[ip]) * dqndz
                    end
                else
                    N2 = (P.g / T) * (dTdz + P.g / P.cp)
                    if P.n2v
                        # + the water-vapour (virtual temperature) buoyancy, as SAM's buoy_sgs (epsv T dqv/dz):
                        # N2 = (g/theta_v) dtheta_v/dz. The moist surface layer of the maritime case is
                        # unstable in theta_v while neutral in theta (Bowen ratio ~0.1)
                        a, b, d = _grad3(Up, 6, i, j, k, e, cT, DT, vN)
                        dqvdz = (a * ξz + b * ηz + d * ζz) - dqndz
                        N2 += P.g * 0.608 * dqvdz / (1.0 + 0.608 * (Up[ip, 6] - qn[ip]))
                    end
                end
            end
        end
        fRi = 1.0
        if P.lrich
            Ri = Sij2 > 1e-12 ? N2 / Sij2 : 0.0
            fRi = sgs_stability_function(Ri, P.Pr_t)
        end
        ρ = Up[ip, 1]
        ℓ2 = sgs_mixing_length2(P.C_s2, Δ2e[e], P.lwall ? zwall[ip] : 0.0, P.karman, P.lwall)
        μt = ρ * ℓ2 * Sij * fRi
        if P.diag
            SD[i, j, k, e, 1] = μt; SD[i, j, k, e, 2] = fRi; SD[i, j, k, e, 3] = N2
            SD[i, j, k, e, 4] = S11; SD[i, j, k, e, 5] = S22; SD[i, j, k, e, 6] = S33
            SD[i, j, k, e, 7] = S12; SD[i, j, k, e, 8] = S13; SD[i, j, k, e, 9] = S23
        end

        div_u = dudx + dvdy + dwdz
        # rho u, rho v, rho w: SAM-CEM factors act on physical x/y fluxes only.
        μe = (P.μ_mol + μt) * P.v2
        _vstore!(Cx, Cy, Cz, i, j, k, e, 2, (2.0 * μe * dudx - (2.0 / 3.0) * μe * div_u) * grx, μe * (dudy + dvdx) * gry, μe * (dudz + dwdx),
                 G1, G2, G3, G4, G5, G6, G7, G8, G9)
        μe = (P.μ_mol + μt) * P.v3
        _vstore!(Cx, Cy, Cz, i, j, k, e, 3, μe * (dudy + dvdx) * grx, (2.0 * μe * dvdy - (2.0 / 3.0) * μe * div_u) * gry, μe * (dvdz + dwdy),
                 G1, G2, G3, G4, G5, G6, G7, G8, G9)
        μe = (P.μ_mol + μt) * P.v4
        _vstore!(Cx, Cy, Cz, i, j, k, e, 4, μe * (dudz + dwdx) * grx, μe * (dvdz + dwdy) * gry, 2.0 * μe * dwdz - (2.0 / 3.0) * μe * div_u,
                 G1, G2, G3, G4, G5, G6, G7, G8, G9)
        # scalars: hl with Pr_t (dynamic), the others with Sc_t
        κt = μt / P.Pr_t
        κ = P.ltheta ? κt * P.v5 : (ρ * P.κ_mol + κt) * P.v5
        a, b, d = _grad3(Up, 5, i, j, k, e, cT, DT, vN)
        _vstore!(Cx, Cy, Cz, i, j, k, e, 5, κ * (a * ξx + b * ηx + d * ζx) * grx, κ * (a * ξy + b * ηy + d * ζy) * gry, κ * (a * ξz + b * ηz + d * ζz),
                 G1, G2, G3, G4, G5, G6, G7, G8, G9)
        κs = μt / P.Sc_t
        κ = (ρ * P.κ_mol + κs) * P.v6
        a, b, d = _grad3(Up, 6, i, j, k, e, cT, DT, vN)
        _vstore!(Cx, Cy, Cz, i, j, k, e, 6, κ * (a * ξx + b * ηx + d * ζx) * grx, κ * (a * ξy + b * ηy + d * ζy) * gry, κ * (a * ξz + b * ηz + d * ζz),
                 G1, G2, G3, G4, G5, G6, G7, G8, G9)
        κ = (ρ * P.κ_mol + κs) * P.v7
        a, b, d = _grad3(Up, 7, i, j, k, e, cT, DT, vN)
        _vstore!(Cx, Cy, Cz, i, j, k, e, 7, κ * (a * ξx + b * ηx + d * ζx) * grx, κ * (a * ξy + b * ηy + d * ζy) * gry, κ * (a * ξz + b * ηz + d * ζz),
                 G1, G2, G3, G4, G5, G6, G7, G8, G9)
        κ = (ρ * P.κ_mol + κs) * P.v1
        if κ != 0.0
            a, b, d = _grad3(Up, 1, i, j, k, e, cT, DT, vN)
            _vstore!(Cx, Cy, Cz, i, j, k, e, 1, κ * (a * ξx + b * ηx + d * ζx) * grx, κ * (a * ξy + b * ηy + d * ζy) * gry, κ * (a * ξz + b * ηz + d * ζz),
                     G1, G2, G3, G4, G5, G6, G7, G8, G9)
        else
            Cx[i, j, k, e, 1] = 0.0; Cy[i, j, k, e, 1] = 0.0; Cz[i, j, k, e, 1] = 0.0
        end
    end
    return nothing
end

