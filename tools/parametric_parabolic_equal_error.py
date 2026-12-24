#
# Cost at equal error of the heat benchmark: tables (an.py part) and the
# error-against-cost figure, from the parametric_parabolic_nop*_equal_error.csv files.
#   python tools/parametric_parabolic_equal_error.py 4,6,8 figure.png
# PP_EQ_DIR is the folder of the CSV files (default: the output folder of the case).
#
import csv,sys,math,statistics as st,collections
import os
D=os.environ.get("PP_EQ_DIR","output/Parabolic/heatParametric2d/output/")
if not D.endswith("/"): D+="/"
def load(p,path=None):
    R=collections.defaultdict(list)
    for r in csv.DictReader(open(path or f"{D}parametric_parabolic_nop{p}_equal_error.csv")):
        R[(r["case"],r["method"],int(r["order"]),int(r["sample"]))].append((float(r["dt"]),float(r["rel_l2_error"]),float(r["setup"]),float(r["steps"]),r["converged"]=="true"))
    return R
def cost_at(rows,target):
    rows=sorted(rows,reverse=True)   # largest dt first
    prev=None
    for dt,e,su,stp,ok in rows:
        c=su+stp
        if e<=target:
            if prev is None: return c
            (e0,c0)=prev; w=(math.log(e0)-math.log(target))/(math.log(e0)-math.log(e))
            return math.exp(math.log(c0)+w*(math.log(c)-math.log(c0)))
        prev=(e,c)
    return float("nan")
def med(v):
    v=[x for x in v if not math.isnan(x)]
    return (st.median(v),len(v)) if v else (float("nan"),0)
NAME={("condensed",1):"Condensed SEM, Cholesky, BE",("condensed",2):"Condensed SEM, Cholesky, BDF2",("fft",1):"FFT with CG, BE",("fft",2):"FFT with CG, BDF2",("fft_imex",1):"FFT pseudo-spectral, semi-implicit Euler",("fft_imex",2):"FFT pseudo-spectral, semi-implicit BDF2"}
def tables(ps):
    for p in ps:
        R=load(p); samples=sorted({k[3] for k in R})
        for case in ("smooth","blocks"):
            print(f"\n== p={p} {case}: samples {[s for s in samples if (case,'condensed',1,s) in R]}")
            print("   floor = median error at the smallest dt; cost [s] to reach error (n samples reaching)")
            for (m,o),nm in NAME.items():
                ks=[k for k in R if k[:3]==(case,m,o) and len(R[k])==7]
                if not ks: continue
                fl=st.median(min(r[1] for r in R[k]) for k in ks)
                s=f"   {nm:42s} floor {fl:.1e} |"
                for t in (1e-2,1e-3,1e-4,1e-5):
                    c,n=med([cost_at(R[k],t) for k in ks]); s+=f" {t:.0e}: "+(f"{c:8.4f} ({n})" if n==len(ks) else (f"{c:8.4f} ({n}!)" if n else "    --      "))
                print(s)

def series(ps):
    # medians over the samples at every time step, one line per (p, case, method, order, dt)
    print("SERIES,p,case,method,order,dt,median_error,median_cost,median_setup,samples")
    for p in ps:
        R=load(p)
        for case in ("smooth","blocks"):
            for (m,o) in NAME:
                ks=[k for k in R if k[:3]==(case,m,o)]
                if not ks: continue
                for d in sorted({r[0] for k in ks for r in R[k]},reverse=True):
                    rows=[r for k in ks for r in R[k] if r[0]==d]
                    print(f"SERIES,{p},{case},{m},{o},{d:g},{st.median(r[1] for r in rows):.4e},{st.median(r[2]+r[3] for r in rows):.5e},{st.median(r[2] for r in rows):.5e},{len(rows)}")

def figure(ps,out):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    sty={("condensed",1):("#1f77b4","--","o"),("condensed",2):("#1f77b4","-","o"),("fft",1):("#7f7f7f","--","s"),("fft",2):("#7f7f7f","-","s"),("fft_imex",1):("#d62728","--","^"),("fft_imex",2):("#d62728","-","^")}
    fig,ax=plt.subplots(len(ps),2,figsize=(11,4.2*len(ps)),squeeze=False)
    for i,p in enumerate(ps):
        R=load(p)
        if p==6: 
            R8=load(8)
            for k,v in R8.items():
                if k[1]!="condensed": R[k]=v
        for j,case in enumerate(("smooth","blocks")):
            a=ax[i][j]
            for (m,o),nm in NAME.items():
                ks=[k for k in R if k[:3]==(case,m,o) and len(R[k])==7]
                if not ks: continue
                dts=sorted({r[0] for r in R[ks[0]]},reverse=True)
                e=[st.median(next(r[1] for r in R[k] if r[0]==d) for k in ks) for d in dts]
                c=[st.median(next(r[2]+r[3] for r in R[k] if r[0]==d) for k in ks) for d in dts]
                col,ls,mk=sty[(m,o)]
                a.loglog(c,e,ls=ls,marker=mk,color=col,ms=4,lw=1.4,label=nm)
            a.set_title(f"p = {p}, {case} material"+(" (FFT grid as for p = 8)" if p==6 else ""),fontsize=10)
            a.set_xlabel("time to solution: setup + all steps [s]"); a.set_ylabel("relative L2 error at t = 0.1")
            a.grid(which="major",alpha=.3)
            if i==0 and j==0: a.legend(fontsize=7.5)
    fig.suptitle("Error against cost, median over 5 material samples; each marker is one time step from 1e-2 (left) to 1e-4 (right).",fontsize=9)
    fig.tight_layout(rect=(0,0,1,0.97)); fig.savefig(out,dpi=130)

if __name__=="__main__":
    ps=[int(x) for x in sys.argv[1].split(',')]
    tables(ps)
    series(ps)
    if len(sys.argv)>2: figure(ps,sys.argv[2])
