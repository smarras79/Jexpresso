# Read-only W2 budgets for fixed, affine Cartesian P4 GIGALES with GPU RHS.
# Rates use actual ARK-stage fluxes/fields. Exact secant accounting separates
# temporal discretization, final RHS projections, and the complete filter pass.
const WB_ENABLED = get(ENV, "DBG_W2_BUDGET", "false") == "true"
const WB_START = parse(Float64, get(ENV, "DBG_W2_START", "3600"))
const WB_END = parse(Float64, get(ENV, "DBG_W2_END", "5400"))
const WB_NAMES = ("advection", "pressure_pert", "density_buoyancy", "mean_hydrostatic", "other_source", "sgs_h", "sgs_z", "other_rhs")
const WB_BANDS = ((0.,200.),(200.,600.),(600.,1200.),(1200.,2876.39275),(14072.5,16472.5),(0.,25000.))
const WB_PLAN = Ref{Any}(nothing)
const WB_STEP = Ref{Any}(nothing)
const WB_WEIGHT = Ref(0.0)
_wb_capturing() = WB_STEP[] !== nothing && WB_WEIGHT[] != 0.0

function _wb_plan(p)
    old = WB_PLAN[]
    old !== nothing && old.conn === p.mesh.connijk && return old
    mesh=p.mesh; N=Int(mesh.ngl); np=Int(mesh.npoin); comm=mesh.parts.comm
    N==5 || error("W2 budget currently requires P4")
    wt=copy(_pos_water_weights(p)); z=mesh.coords[3,:]
    keys=round.(Int64,z .* 1e4); levels=sort(unique(keys[wt .> 0]))
    nz=length(levels)
    MPI.Allreduce(nz,MPI.MIN,comm)==MPI.Allreduce(nz,MPI.MAX,comm) || error("W2 budget requires full vertical columns on each rank")
    MPI.Allreduce(levels,MPI.MIN,comm)==MPI.Allreduce(levels,MPI.MAX,comm) || error("W2 plane levels differ across ranks")
    lookup=Dict(k=>i for (i,k) in enumerate(levels)); iz=[lookup[k] for k in keys]
    lw=zeros(nz); bw=zeros(np,length(WB_BANDS)); az=zeros(Int32,Int(mesh.nelem))
    for ip=1:np;lw[iz[ip]]+=wt[ip];end
    MPI.Allreduce!(lw,MPI.SUM,comm)
    for e=1:Int(mesh.nelem)
        _,_,za,_,_,_= _gstat_axes(mesh,e,N); az[e]=za
        ips=@view mesh.connijk[e,:,:,:]; zl=minimum(z[ips]); zh=maximum(z[ips])
        # Horizontal planes must stay planes in the local tensor grid.
        for k=1:N,j=1:N,i=1:N
            line=za==1 ? (i,1,1) : za==2 ? (1,j,1) : (1,1,k)
            abs(z[mesh.connijk[e,i,j,k]]-z[mesh.connijk[e,line...]])<1e-4 || error("W2 budget needs Cartesian elements")
            ip=mesh.connijk[e,i,j,k]; w=p.ω[i]*p.ω[j]*p.ω[k]*p.metrics.Je[e,i,j,k]
            for (b,(lo,hi)) in enumerate(WB_BANDS)
                zl>=lo-1e-4 && zh<=hi+1e-4 && (bw[ip,b]+=w)
            end
        end
    end
    volume=MPI.Allreduce(vec(sum(bw,dims=1)),MPI.SUM,comm)
    all(volume .> 0) || error("empty W2 budget band")
    plan=(conn=mesh.connijk,wt=wt,iz=iz,nz=nz,lw=lw,bw=bw,volume=volume,az=az,comm=comm,np=np)
    WB_PLAN[]=plan
    if MPI.Comm_rank(comm)==0
        dir=joinpath(p.inputs[:output_dir],"w2_budget");mkpath(dir)
        open(joinpath(dir,"definitions.txt"),"w") do io
            println(io,"Native GLL volume weighting; fluctuations use instantaneous horizontal means at native node heights.")
            println(io,"Rates C_j = 2 <w' (R_mj - w R_rhoj)/rho>, evaluated at actual ARK stages; stage_j columns integrate dt*b_j*C_j (m2/s2).")
            println(io,"exact_j columns distribute the actual pre-projection increment with the exact secant identity (w1'+w0')*(Delta_m_j-w0*Delta_rho_j)/rho1.")
            println(io,"temporal = sum(exact_j-stage_j); combine_remainder records deviations of the ARK combined state from summed physical impulses.")
            println(io,"pressure_pert = -Dz(p-pbar)/rho; density_buoyancy = -g*(rho-rhobar)/rho; mean_hydrostatic = -(Dz(pbar)+g*rhobar)/rho. Their sum is actual pressure+gravity; not a virtual-temperature proxy.")
            println(io,"filter is the complete existing filter pass; pre/post_front are state changes inside the final RHS evaluations. Other_source includes sponge/optional extra moist buoyancy. Other_rhs is measured assembled-RHS remainder, not assigned to buoyancy.")
            println(io,"Only equal explicit/implicit final ARK weights and non-stiffly-accurate tableaux are supported. No finite-difference perturbations, changes to state, or solver substitutions.")
        end
    end
    return plan
end

function _wb_mean(v,plan)
    a=zeros(plan.nz)
    @inbounds for ip=1:plan.np;a[plan.iz[ip]]+=plan.wt[ip]*v[ip];end
    MPI.Allreduce!(a,MPI.SUM,plan.comm);a ./= plan.lw
    return a[plan.iz]
end
function _wb_band(v,plan)
    a=vec(transpose(plan.bw)*v)
    MPI.Allreduce!(a,MPI.SUM,plan.comm);a ./= plan.volume
    return a
end
function _wb_state(u,plan)
    q=reshape(u,plan.np,:);rho=copy(q[:,1]);w=q[:,4]./rho
    all(rho .> 0) || error("nonpositive density in W2 audit")
    wp=w.-_wb_mean(w,plan)
    return (rho=rho,w=w,wp=wp,w2=_wb_band(wp.^2,plan))
end

function _wb_begin!(u,p,t,dt,tab)
    WB_STEP[]=nothing;WB_WEIGHT[]=0.0
    WB_ENABLED && t>=WB_START-1e-8 && t+dt<=WB_END+1e-8 || return false
    tab.bE==tab.bI && tab.bE[1]==0 && !tab.stiffly_accurate || error("unsupported ARK tableau for W2 budget")
    rhs_gpu_on(p) && rhs_gpu_inv_on(p) && rhs_gpu_visc_on(p) && rhs_gpu_front_on(p) || error("W2 budget requires the GPU GIGALES RHS path")
    p.visc_coeff[1]==0 || error("density diffusion is unsupported in this W2 decomposition")
    plan=_wb_plan(p);start=_wb_state(u,plan)
    WB_STEP[]=(plan=plan,start=start,t=Float64(t),dt=Float64(dt),
               impulse=zeros(plan.np,9),scratch=zeros(plan.np,9),stage=zeros(length(WB_BANDS),8),
               endstate=Ref{Any}(nothing),frontstate=Ref{Any}(nothing),filterstate=Ref{Any}(nothing),
               exact=zeros(length(WB_BANDS),8),remainder=zeros(length(WB_BANDS)),
               max_other=Ref(0.0),max_combine=Ref(0.0),ncalls=Ref(0))
    return true
end
function _wb_weight!(v)
    WB_WEIGHT[]=Float64(v)
    _wb_capturing() && fill!(WB_STEP[].scratch,0.0)
end

function _wb_assemble(E,D)
    Rs=[CuArray{Float64}(undef,D.npoin) for _ in E]
    for grp in Iterators.partition(1:length(E),3)
        _gpu_assemble_n!(Tuple(Rs[grp]),Tuple(E[grp]),D)
    end
    host=hcat((Array(v) for v in Rs)...);_free!(Rs...);return host
end

function _wb_inv_kernel!(t,A,Pp,B,H,O,E4,Q,Sr,pbar,rbar,cT,Gm,DT,wJ,g,vN::Val{N}) where {N}
    @inbounds begin
        n3=N*N*N;e=(t-1)÷n3+1;r=t-1-(e-1)*n3;k=r÷(N*N)+1;r-=(k-1)*N*N;j=r÷N+1;i=r-(j-1)*N+1
        ip=cT[i,j,k,e];dp=0.;db=0.
        for m=1:N
            p1=cT[m,j,k,e];p2=cT[i,m,k,e];p3=cT[i,j,m,e]
            dp+=DT[i,m]*Q[p1,8]*Gm[i,j,k,7,e]+DT[j,m]*Q[p2,8]*Gm[i,j,k,8,e]+DT[k,m]*Q[p3,8]*Gm[i,j,k,9,e]
            db+=DT[i,m]*pbar[p1]*Gm[i,j,k,7,e]+DT[j,m]*pbar[p2]*Gm[i,j,k,8,e]+DT[k,m]*pbar[p3]*Gm[i,j,k,9,e]
        end
        w=wJ[i,j,k,e];rho=Q[ip,1]
        A[i,j,k,e]=E4[i,j,k,e]+dp-w*Sr[ip,4]
        Pp[i,j,k,e]=-dp+db
        B[i,j,k,e]=w*g*(rbar[ip]-rho)
        H[i,j,k,e]=-db-w*g*rbar[ip]
        O[i,j,k,e]=w*(Sr[ip,4]+g*rho)
    end
    return nothing
end
function _wb_capture_inviscid!(p,D,E,Fl,Sr,Q,wJ,g)
    b=WB_STEP[];plan=b.plan
    pb=_jarr(_wb_mean(@view(p.uaux[:,8]),plan));rb=_jarr(_wb_mean(@view(p.uaux[:,1]),plan))
    terms=ntuple(_->JACC.zeros(_jb(),Float64,D.ngl,D.ngl,D.ngl,D.nelem),5)
    _jfor(_wb_inv_kernel!,D.ngl^3*D.nelem,terms...,E[4],Q,Sr,pb,rb,D.cT,D.Gm,D.DT,wJ,g,Val(D.ngl))
    b.scratch[:,1:6].=_wb_assemble((E[1],terms...),D)
    _free!(pb,rb,terms...);return nothing
end
function _wb_visc_kernel!(t,H,Z,Cx,Cy,Cz,az,DT,vN::Val{N}) where {N}
    @inbounds begin
        n3=N*N*N;e=(t-1)÷n3+1;r=t-1-(e-1)*n3;k=r÷(N*N)+1;r-=(k-1)*N*N;j=r÷N+1;i=r-(j-1)*N+1
        h=0.;z=0.;za=az[e]
        for m=1:N
            a=DT[m,i]*Cx[m,j,k,e,4];b=DT[m,j]*Cy[i,m,k,e,4];c=DT[m,k]*Cz[i,j,m,e,4]
            z+=za==1 ? a : za==2 ? b : c
            h+=za==1 ? b+c : za==2 ? a+c : a+b
        end
        H[i,j,k,e]=-h;Z[i,j,k,e]=-z
    end
    return nothing
end
function _wb_capture_viscous!(p,D,Cx,Cy,Cz)
    b=WB_STEP[];az=_jarr(b.plan.az)
    terms=ntuple(_->JACC.zeros(_jb(),Float64,D.ngl,D.ngl,D.ngl,D.nelem),2)
    _jfor(_wb_visc_kernel!,D.ngl^3*D.nelem,terms...,Cx,Cy,Cz,az,D.DT,Val(D.ngl))
    b.scratch[:,7:8].=_wb_assemble(terms,D)
    _free!(az,terms...);return nothing
end
function _wb_rhs_done!(du,u,p)
    b=WB_STEP[];plan=b.plan;s=b.scratch;q=reshape(du,plan.np,:)
    # Mass has only resolved advection in this configuration.
    s[:,1].=q[:,1]
    s[:,9].=q[:,4].-vec(sum(@view(s[:,2:8]),dims=2))
    st=_wb_state(u,plan)
    other=MPI.Allreduce(maximum(abs.(s[:,9]./st.rho)),MPI.MAX,plan.comm)
    b.max_other[]=max(b.max_other[],other)
    other<1e-7 || error("unexplained assembled vertical acceleration in W2 budget: $other")
    b.impulse .+= WB_WEIGHT[].*s
    rates=zeros(length(WB_BANDS),8)
    for j=1:8
        acc=(@view(s[:,j+1]))./st.rho
        j==1 && (acc .-= st.w.*s[:,1]./st.rho)
        rates[:,j].=transpose(plan.bw)*(2 .*st.wp.*acc)
    end
    MPI.Allreduce!(rates,MPI.SUM,plan.comm)
    b.stage .+= WB_WEIGHT[].*(rates./plan.volume)
    b.ncalls[]+=1;WB_WEIGHT[]=0.0;return nothing
end

# Exact primitive-velocity secant for each conservative-state increment.
_wb_secant(w0,rho1,dm,drho)=(dm.-w0.*drho)./rho1
function _wb_combined!(u,p)
    b=WB_STEP[];b===nothing && return
    e=_wb_state(u,b.plan);b.endstate[]=e;a=b.start;sumwp=e.wp.+a.wp
    for j=1:8
        dw=_wb_secant(a.w,e.rho,b.impulse[:,j+1],j==1 ? b.impulse[:,1] : 0.0)
        b.exact[:,j].=_wb_band(sumwp.*dw,b.plan)
    end
    dm=e.rho.*e.w.-a.rho.*a.w.-vec(sum(b.impulse[:,2:9],dims=2))
    dr=e.rho.-a.rho.-b.impulse[:,1]
    b.remainder.=_wb_band(sumwp.*_wb_secant(a.w,e.rho,dm,dr),b.plan)
    b.max_combine[]=MPI.Allreduce(maximum(abs.(_wb_secant(a.w,e.rho,dm,dr))),MPI.MAX,b.plan.comm)
    return nothing
end
function _wb_before_filter!(u,p)
    b=WB_STEP[];b===nothing || (b.frontstate[]=_wb_state(u,b.plan));return nothing
end
function _wb_after_filter!(u,p)
    b=WB_STEP[];b===nothing || (b.filterstate[]=_wb_state(u,b.plan));return nothing
end
function _wb_finish!(u,p)
    b=WB_STEP[];b===nothing && return
    a=b.start;e=b.endstate[];front=b.frontstate[];postfilter=b.filterstate[]
    postfilter===nothing && (postfilter=front)
    final=_wb_state(u,b.plan)
    temporal=vec(sum(b.exact.-b.stage,dims=2));pre=front.w2.-e.w2
    filt=postfilter.w2.-front.w2;post=final.w2.-postfilter.w2
    delta=final.w2.-a.w2
    residual=delta.-vec(sum(b.stage,dims=2)).-temporal.-b.remainder.-pre.-filt.-post
    maximum(abs.(residual))<1e-10 || error("W2 step budget does not close: $residual")
    b.ncalls[]>0 || error("W2 budget captured no ARK stages")
    if MPI.Comm_rank(b.plan.comm)==0
        # The integrator's discarded warm-up temporarily replaces output_dir;
        # cached geometry does not imply that the current output directory exists.
        path=joinpath(p.inputs[:output_dir],"w2_budget","steps.dat")
        mkpath(dirname(path));fresh=!isfile(path)
        open(path,"a") do io
            fresh && println(io,"# t_end dt zlo zhi W2_start W2_end delta ",join(("stage_".*collect(WB_NAMES))," ")," ",join(("exact_".*collect(WB_NAMES))," ")," temporal combine_remainder pre_front filter post_front closure_error max_other_acc max_combine_velocity n_rhs")
            for (j,(lo,hi)) in enumerate(WB_BANDS)
                println(io,join((b.t+b.dt,b.dt,lo,hi,a.w2[j],final.w2[j],delta[j],b.stage[j,:]...,b.exact[j,:]...,temporal[j],b.remainder[j],pre[j],filt[j],post[j],residual[j],b.max_other[],b.max_combine[],b.ncalls[])," "))
            end
        end
        if abs((b.t+b.dt)/60-round((b.t+b.dt)/60))<1e-7
            println(" [W2 budget] t=",b.t+b.dt," closure=",maximum(abs.(residual))," other_acc=",b.max_other[]," Csgs_cloud=",sum(b.stage[3,6:7])/b.dt)
        end
    end
    WB_STEP[]=nothing;WB_WEIGHT[]=0.0;return nothing
end

const WB_SPLIT_CHECKED=Ref(false)
function _wb_split_check!(p,D,Cx,Cy,Cz,Up,c,zw,delta,Fx,Fy,wJ,P)
    get(ENV,"DBG_SGS_SPLIT_CHECK","false")=="true" && !WB_SPLIT_CHECKED[] || return
    N=D.ngl;dims=(N,N,N,D.nelem,7);onesd=_jarr(ones(D.nelem))
    old=ntuple(_->JACC.zeros(_jb(),Float64,dims...),3)
    test=ntuple(_->JACC.zeros(_jb(),Float64,dims...),3)
    sd=JACC.zeros(_jb(),Float64,N,N,N,D.nelem,9)
    refs=Dict{Bool,Any}()
    for flag in (false,true)
        _jfor(_wb_legacy_visc_v1!,N^3*D.nelem,old...,sd,Up,c.Q,c.Tabs,c.qn,zw,delta,flag ? Fx : onesd,flag ? Fy : onesd,D.cT,D.Gm,wJ,D.DT,P,Val(N))
        refs[flag]=map(Array,old)
    end
    errors=Float64[]
    for mom in (false,true),scalar in (false,true)
        pp=_ViscPar((getfield(P,i) for i=1:fieldcount(_ViscPar)-2)...,mom,scalar)
        _jfor(_jk_visc_v1!,N^3*D.nelem,test...,sd,Up,c.Q,c.Tabs,c.qn,zw,delta,Fx,Fy,D.cT,D.Gm,wJ,D.DT,pp,Val(N))
        hs=map(Array,test);err=0.
        for dir=1:3,q=1:7
            ref=refs[q in 2:4 ? mom : scalar][dir]
            err=max(err,maximum(abs.(hs[dir][:,:,:,:,q].-ref[:,:,:,:,q])))
        end
        err=MPI.Allreduce(err,MPI.MAX,p.mesh.parts.comm);push!(errors,err)
    end
    maximum(errors)==0 || error("SGS split differs from archived legacy flux kernels: $errors")
    MPI.Comm_rank(p.mesh.parts.comm)==0 && println(" [SGS split check] all four momentum/scalar combinations match archived kernels exactly: ",errors)
    _free!(onesd,old...,test...,sd);WB_SPLIT_CHECKED[]=true;return nothing
end
