# A copy of problems/MHD/orszagTangBormanis2024/user_primitives.jl, not an include: the output hook user_uout!
# is used only when defined by a file of the case being run (src/io/write_output.jl). Keep the two equal.
#---------------------------------------------------------------------------------
# Conserved-form DynSGS (:dsgs_conserved => true in user_inputs.jl), as in
# problems/MHD/rotorDaoNazarov2022: the kernel diffuses the conserved variables
# (ρ, ρu, ρv, ρE, ρw, Bx, By, Bz, ψ) themselves, ∇·(μ∇q) with the same kinematic
# μ on every slot (no τ, no T, no τ·u or ηB·∇B work terms). :dsgs_nazarov_energy
# is false, so no energy split is used.
#---------------------------------------------------------------------------------
function user_primitives!(u, qe, uprimitive, ::TOTAL)
    for ieq = 1:9
        uprimitive[ieq] = u[ieq]
    end
end

function user_primitives(u, qe, uprimitive, ::TOTAL)
    return SVector(u[1], u[2], u[3], u[4], u[5], u[6], u[7], u[8], u[9])
end


function user_primitives!(u, qe, uprimitive, ::PERT)
    error(" problems/MHD/orszagTangBormanis2024: PERT() solution variables are not supported.")
end

#---------------------------------------------------------------------------------
# Output variables: qoutvars = ["ρ", "u", "v", "w", "p", "Bx", "By", "Bz", "ψ", "T"]
#---------------------------------------------------------------------------------
function user_uout!(ip, ET, uout, u, qe; kwargs...)

    ρ = u[1]
    p = pressure_mhd(ρ, u[2], u[3], u[5], u[4], u[6], u[7], u[8], u[9])

    uout[1]  = ρ
    uout[2]  = u[2]/ρ   # u
    uout[3]  = u[3]/ρ   # v
    uout[4]  = u[5]/ρ   # w
    uout[5]  = p
    uout[6]  = u[6]     # Bx
    uout[7]  = u[7]     # By
    uout[8]  = u[8]     # Bz
    uout[9]  = u[9]     # ψ
    uout[10] = p/ρ      # T
end
