#!/usr/bin/env python3
"""TABLES statistics from Jexpresso 3D snapshots (protocol section 4, version 1).

Usage:
    NPROC=6 python3 tools/snap_stats.py <output_dir> <out.npz> iter1 iter2 ...

For a flat, tensor-product spectral-element mesh. Every snapshot is put on the
unique node lattice (nx, ny, nz), and the element's own degree-N Lagrange
polynomial is evaluated, direction by direction, at the TABLES points:
    x = 0 : DX : Lx            (endpoints included, DX = 20 m)
    y = cell-centred, NY = Ly / DX samples (averaged over)
    z = ZLO : DZ : ZHI         (5 : 10 : 2995 m)
That is the same evaluation src/io/les_projection.jl does inside the model.

Statistics follow eq. (5): central moments about the t-y mean at each (x, z).
They are accumulated in one pass as raw moments of SHIFTED fields,
A = a - r_a(z) with r_a the plane mean of the first snapshot, so that no
covariance is the small difference of two large numbers (the total pressure is
~1e5 Pa; <u'p'> ~ 1e-2).

Resolved quantities only: the snapshots carry rho, u, v, w, theta, p, not the
SGS cache, so *_sfs, eps and eps_t are not available here.
"""
import sys, os, glob
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vtu_merge import read_vtu

DX  = float(os.environ.get('DX', '20'))
DZ  = float(os.environ.get('DZ', '10'))
ZLO = float(os.environ.get('ZLO', '5'))
ZHI = float(os.environ.get('ZHI', '2995'))
NOP = int(os.environ.get('NOP', '4'))
YCH = int(os.environ.get('YCHUNK', '32'))

VARS  = ['u', 'v', 'w', 't', 'p']
KEYS  = {'u': 'u', 'v': 'v', 'w': 'w', 't': 'θ', 'p': 'p'}
PAIRS = [('u','u'),('u','v'),('u','w'),('v','v'),('v','w'),('w','w'),
         ('t','t'),('u','t'),('v','t'),('w','t'),('u','p'),('v','p'),('w','p')]
TRIPS = [('u','u','u'),('u','u','v'),('u','u','w'),('v','v','u'),('v','v','v'),('v','v','w'),
         ('w','w','u'),('w','w','v'),('w','w','w'),('u','u','t'),('v','v','t'),('w','w','t')]
NAME2 = {('u','u'):'upup_res',('u','v'):'upvp_res',('u','w'):'upwp_res',('v','v'):'vpvp_res',
         ('v','w'):'vpwp_res',('w','w'):'wpwp_res',('t','t'):'tptp_res',('u','t'):'uptp_res',
         ('v','t'):'vptp_res',('w','t'):'wptp_res',('u','p'):'uppp',('v','p'):'vppp',('w','p'):'wppp'}
NAME3 = {('u','u','u'):'upupup',('u','u','v'):'upupvp',('u','u','w'):'upupwp',('v','v','u'):'vpvpup',
         ('v','v','v'):'vpvpvp',('v','v','w'):'vpvpwp',('w','w','u'):'wpwpup',('w','w','v'):'wpwpvp',
         ('w','w','w'):'wpwpwp',('u','u','t'):'upuptp',('v','v','t'):'vpvptp',('w','w','t'):'wpwptp'}


def lgl_nodes(n):
    """Gauss-Lobatto-Legendre points on [-1,1] for polynomial order n."""
    from numpy.polynomial import legendre
    c = np.zeros(n + 1); c[-1] = 1
    inner = legendre.legroots(legendre.legder(c))
    return np.concatenate([[-1.0], np.sort(inner), [1.0]])


def lagrange(xn, x):
    L = np.ones(len(xn))
    for j in range(len(xn)):
        for k in range(len(xn)):
            if k != j:
                L[j] *= (x - xn[k]) / (xn[j] - xn[k])
    return L


def interp_matrix(c, targets, nop):
    """Element-wise Lagrange evaluation: returns M with M @ nodal = values at targets."""
    xn = lgl_nodes(nop)
    ne = (len(c) - 1) // nop
    assert ne * nop + 1 == len(c), f'{len(c)} nodes is not {nop}*ne+1'
    worst = 0.0
    for k in range(ne):                       # the lattice must be LGL inside every element
        a, b = c[nop*k], c[nop*k + nop]
        worst = max(worst, np.abs(c[nop*k:nop*k+nop+1] - (a + (xn + 1)/2*(b - a))).max())
    assert worst < 1e-3, f'nodes are not LGL within elements (max error {worst:.3g} m)'
    starts = c[::nop]
    M = np.zeros((len(targets), len(c)))
    for i, t in enumerate(targets):
        k = min(max(np.searchsorted(starts, t, side='right') - 1, 0), ne - 1)
        a, b = c[nop*k], c[nop*k + nop]
        M[i, nop*k:nop*k + nop + 1] = lagrange(xn, 2*(t - a)/(b - a) - 1)
    return M


# ---- set up once in the parent; forked workers inherit it ----
G = {}

def setup(outdir, it0):
    pieces = sorted(glob.glob(os.path.join(outdir, f'iter_{it0}', f'iter_{it0}_*.vtu')))
    P = [read_vtu(p)['Points'] for p in pieces]
    allp = np.concatenate(P)
    cx, cy, cz = (np.unique(np.round(allp[:, d], 3)) for d in range(3))
    idx = [(np.searchsorted(cx, np.round(p[:, 0], 3)),
            np.searchsorted(cy, np.round(p[:, 1], 3)),
            np.searchsorted(cz, np.round(p[:, 2], 3))) for p in P]
    Lx, Ly = cx[-1] - cx[0], cy[-1] - cy[0]
    xt = cx[0] + np.arange(0.0, Lx + 1e-6, DX)
    ny = int(round(Ly / DX))
    yt = cy[0] + Ly*(np.arange(ny) + 0.5)/ny
    zt = np.arange(ZLO, ZHI + 1e-6, DZ)
    G.update(outdir=outdir, cx=cx, cy=cy, cz=cz, idx=idx, xt=xt, yt=yt, zt=zt,
             Mx=interp_matrix(cx, xt, NOP), My=interp_matrix(cy, yt, NOP), Mz=interp_matrix(cz, zt, NOP))
    print(f'lattice {len(cx)} x {len(cy)} x {len(cz)} nodes -> target x {len(xt)}, y {ny} (averaged), z {len(zt)}', flush=True)


def load(it):
    pieces = sorted(glob.glob(os.path.join(G['outdir'], f'iter_{it}', f'iter_{it}_*.vtu')))
    shape = (len(G['cx']), len(G['cy']), len(G['cz']))
    F = {v: np.full(shape, np.nan) for v in VARS + ['rho']}
    for p, (ix, iy, iz) in zip(pieces, G['idx']):
        a = read_vtu(p)
        for v in VARS:
            F[v][ix, iy, iz] = a[KEYS[v]]
        F['rho'][ix, iy, iz] = a['ρ']
    for v, A in F.items():
        assert not np.isnan(A).any(), f'iter_{it}: lattice not filled for {v}'
    return F


def to_xz_rows(A):
    """nodal (nx, ny, nz) -> (x_t, ny_nodes, z_t): evaluate along z, then x."""
    B = np.tensordot(A, G['Mz'], axes=([2], [1]))            # (nx, ny, zt)
    return np.tensordot(G['Mx'], B, axes=([1], [0]))         # (xt, ny, zt)


def one(it):
    F = load(it)
    ref = G['ref']
    R = {v: to_xz_rows(F[v]) - ref[v][None, None, :] for v in VARS}
    R['rho'] = to_xz_rows(F['rho'])
    nx, nz = len(G['xt']), len(G['zt'])
    S1 = {v: np.zeros((nx, nz)) for v in VARS + ['rho']}
    S2 = {k: np.zeros((nx, nz)) for k in PAIRS}
    S3 = {k: np.zeros((nx, nz)) for k in TRIPS}
    My = G['My']
    for j0 in range(0, My.shape[0], YCH):
        Myc = My[j0:j0 + YCH]
        V = {v: np.einsum('jy,xyz->xjz', Myc, R[v], optimize=True) for v in R}
        for v in V: S1[v] += V[v].sum(1)
        for (a, b) in PAIRS: S2[(a, b)] += (V[a]*V[b]).sum(1)
        for (a, b, c) in TRIPS: S3[(a, b, c)] += (V[a]*V[b]*V[c]).sum(1)
    print(f'  iter_{it} done', flush=True)
    return S1, S2, S3


def main():
    outdir, outfile, iters = sys.argv[1], sys.argv[2], sys.argv[3:]
    setup(outdir, iters[0])
    F0 = load(iters[0])
    G['ref'] = {v: G['Mz'] @ F0[v].mean(axis=(0, 1)) for v in VARS}    # shift r_a(z)
    del F0
    # fork, so the workers inherit G (macOS defaults to spawn, which would not)
    import multiprocessing as mp
    with mp.get_context('fork').Pool(int(os.environ.get('NPROC', '4'))) as pool:
        res = pool.map(one, iters)
    N = len(res) * len(G['yt'])
    S1 = {v: sum(r[0][v] for r in res)/N for v in res[0][0]}
    S2 = {k: sum(r[1][k] for r in res)/N for k in PAIRS}
    S3 = {k: sum(r[2][k] for r in res)/N for k in TRIPS}
    out = {'x': G['xt'] - G['cx'][0], 'z': G['zt'], 'n_samples': N}
    for v, nm in zip(VARS, ['u_mean', 'v_mean', 'w_mean', 't_mean', 'p_mean']):
        out[nm] = S1[v] + G['ref'][v][None, :]
    out['rho'] = S1['rho']
    C2 = lambda a, b: S2[(a, b)] if (a, b) in S2 else S2[(b, a)]
    cov = lambda a, b: C2(a, b) - S1[a]*S1[b]
    for k in PAIRS:
        out[NAME2[k]] = cov(*k)
    for (a, b, c) in TRIPS:          # E[a'b'c'] from raw moments of the shifted fields
        m3 = S3[(a, b, c)] - S1[a]*C2(b, c) - S1[b]*C2(a, c) - S1[c]*C2(a, b) + 2*S1[a]*S1[b]*S1[c]
        out[NAME3[(a, b, c)]] = m3
    for k in list(out):
        if isinstance(out[k], np.ndarray) and out[k].ndim == 2:
            out[k] = out[k].T                                   # dims (z, x) as in the protocol
    np.savez(outfile, **out)
    print(f'wrote {outfile}: {len(iters)} snapshots x {len(G["yt"])} y-samples = {N} per point')


if __name__ == '__main__':
    main()
