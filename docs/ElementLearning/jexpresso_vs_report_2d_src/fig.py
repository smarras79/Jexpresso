import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
# Jexpresso: run with orders 3..8; report (2D, Q nodal): p = 4, 6, 8
pj=[3,4,5,6,7,8]; pr=[4,6,8]
data={"Sparse Cholesky":([1.92,2.23,2.35,2.37,2.52,2.88],[1.29,2.65,4.74]),
      "Jacobi-CG":([1.45,2.27,2.95,2.66,2.61,3.22],[0.63,1.06,2.21]),
      "AMG-CG":([2.63,2.98,5.40,7.09,7.04,8.93],[1.13,2.84,8.05])}
fig,ax=plt.subplots(1,3,figsize=(9,2.9),sharey=True)
for a,(k,(j,r)) in zip(ax,data.items()):
    a.plot(pj,j,"o-",color="#1f5fa8",label="Jexpresso")
    a.plot(pr,r,"s--",color="#c0392b",label="Report (NGSolve)")
    a.axhline(1,color="0.5",lw=0.8)
    a.set_title(k,fontsize=10); a.set_xticks(pj); a.set_xlabel("order p"); a.set_yscale("log")
    a.set_yticks([0.5,1,2,4,8]); a.set_yticklabels(["0.5","1","2","4","8"]); a.grid(alpha=0.3,which="both")
ax[0].set_ylabel("Full / Condensed total time"); ax[0].legend(fontsize=8,frameon=False)
fig.tight_layout(); fig.savefig("ratios.pdf")

# FFT and fast Chebyshev transform against the spectral-element solves (sparse Cholesky), 2D
p=[3,4,5,6,7,8]
t={"SEM full (Cholesky)":([0.0044,0.0088,0.0192,0.0533,0.1194,0.1399],"o-","#1f5fa8"),
   "SEM condensed (Cholesky)":([0.0024,0.0042,0.0079,0.0214,0.0396,0.0525],"o--","#5b9bd5"),
   "FFT (sine series)":([0.00080,0.00070,0.00353,0.00777,0.00681,0.00343],"s-","#c0392b"),
   "Fast Chebyshev transform":([0.00122,0.00120,0.00528,0.00857,0.00788,0.00525],"^-","#2e8b57")}
e={"SEM full (Cholesky)":[1.45e-8,1.76e-10,4.3e-13,5.7e-14,2.9e-14,1.5e-13],
   "FFT (sine series)":[1.4e-14,1.4e-14,1.7e-14,1.7e-14,1.7e-14,1.7e-14],
   "Fast Chebyshev transform":[3.3e-11,3.3e-11,4.9e-10,4.9e-10,4.9e-10,4.9e-10]}
fig,ax=plt.subplots(1,2,figsize=(9,3.1))
for k,(v,m,c) in t.items():
    ax[0].plot(p,v,m,color=c,label=k)
    if k in e: ax[1].plot(p,e[k],m,color=c,label=k)
for a in ax:
    a.set_yscale("log"); a.set_xticks(p); a.set_xlabel("order p of the spectral-element run"); a.grid(alpha=0.3,which="both")
ax[0].set_ylabel("total time [s]"); ax[0].legend(fontsize=7.5,frameon=False)
ax[1].set_ylabel("maximum nodal error"); ax[1].legend(fontsize=7.5,frameon=False)
fig.tight_layout(); fig.savefig("spectral.pdf")
