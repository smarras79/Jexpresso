using Test, Statistics
case = "/home/hang/gigales_imex_gpu_sampert_20261029/problems/CompEuler/giga_les_MOST_unif60x60_imex"
include(joinpath(case,"sam0_noise.jl"))
seed=UInt64(42)
@testset "SAM0 statistics and SEM consistency" begin
    for k=1:5
        z=25.0+50.0*(k-1); a=0.02*(6-k)
        v=[gigales_sam0_noise(375.0*(i-.5),375.0*(j-.5),z,seed) for i=1:160,j=1:32]
        @test all(abs.(v) .<= a)
        @test abs(mean(v)) < 0.04*a
        @test abs(std(v)/ (a/sqrt(3))-1) < .04
        println("layer=",k," mean=",mean(v)," std=",std(v)," expected=",a/sqrt(3)," range=",extrema(v))
    end
    for z in [0.0,34.5346329292,100.0,165.4653670708,200.0,234.5346329292]
        @test gigales_sam0_noise(-30000.,0.,z,seed)==gigales_sam0_noise(30000.,0.,z,seed)
        @test gigales_sam0_noise(0.,-6000.,z,seed)==gigales_sam0_noise(0.,6000.,z,seed)
        @test gigales_sam0_noise(-4.5e-8,0.,z,seed)==gigales_sam0_noise(4.5e-8,0.,z,seed)
    end
    @test gigales_sam0_noise(0.,0.,250.,seed)==0.0
    @test gigales_sam0_noise(0.,0.,300.,seed)==0.0
    @test gigales_sam0_noise(0.,0.,-1.,seed)==0.0
    @test gigales_sam0_noise(100.,200.,25.,seed)!=gigales_sam0_noise(100.,200.,25.,UInt64(43))
    for z in [0.0, 50.0, 100.0, 150.0, 200.0, 250.0]
        @test gigales_sam0_noise(123.,456.,z-1e-8,seed) == gigales_sam0_noise(123.,456.,z+1e-8,seed)
    end
    ex=Meta.parseall(read(joinpath(case,"initialize.jl"),String))
    bad(ex)=ex isa Expr && (ex.head in (:error,:incomplete) || any(bad,ex.args))
    @test !bad(ex)
end
