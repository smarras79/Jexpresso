import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
from timings_data import M,T
col=["#4c78a8","#9ecae9","#f58518","#ffbf79","#54a24b","#88d27a","#b279a2","#e45756","#9d755d"]
fig,ax=plt.subplots(3,3,figsize=(13,10.5),sharey=True)
dts=["$10^{-2}$","$10^{-3}$","$10^{-4}$"]; w=0.095
for i,p in enumerate((4,6,8)):
    for j,mat in enumerate(("uniform","smooth","blocks")):
        a=ax[i,j]; d=np.array(T[p][mat])
        for k in range(9):
            a.bar(np.arange(3)+(k-4)*w,d[k],w*0.92,color=col[k],label=M[k] if i==0 and j==0 else None,edgecolor="k" if k==7 else "none",linewidth=0.8)
        a.set_yscale("log"); a.set_xticks(range(3)); a.set_xticklabels(dts); a.grid(axis="y",which="major",alpha=.3); a.set_axisbelow(True)
        a.set_title(f"p = {p}, {mat} material",fontsize=11)
        if j==0: a.set_ylabel("total time to t = 0.1 [s]")
        if i==2: a.set_xlabel("time step $\\Delta t$")
        for s in ("top","right"): a.spines[s].set_visible(False)
fig.legend(loc="lower center",ncol=5,frameon=False,fontsize=10)
fig.suptitle("Heat equation with variable conductivity: total time of every method (Apple M2, one thread, median of 10 material samples)\nFor the uniform material the FFT and Chebyshev methods are direct solves. The pseudo-spectral FFT is semi-implicit; all others are backward Euler.",fontsize=11)
fig.tight_layout(rect=(0,0.06,1,0.95)); fig.savefig("timings_all.pdf"); fig.savefig("timings_all.png",dpi=110)
