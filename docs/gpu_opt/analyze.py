#!/usr/bin/env python3
"""Summarise a GIGALES bench log: HEVI profile windows, GPU sub-timings, memory."""
import re, sys, statistics

def parse(path):
    txt = open(path, errors="replace").read().splitlines()
    wins, fimp, rhs_t, solves, split, mem, steps, mons = [], [], [], [], [], [], [], []
    i = 0
    n = len(txt)
    while i < n:
        ln = txt[i]
        if "HEVI cost breakdown" in ln:
            w = {"n": int(re.search(r"over (\d+) steps", ln).group(1))}
            j = i + 1
            while j < n and "└" not in txt[j]:
                s = txt[j]
                m = re.search(r"│ (\S.*?)\s+([\d.]+) /step\s+([\d.eE+-]+) s each\s+([\d.eE+-]+) s/step\s+([\d.]+) %", s)
                if m:
                    w[m.group(1).strip()] = (float(m.group(2)), float(m.group(3)), float(m.group(4)), float(m.group(5)))
                m = re.search(r"accounted\s+([\d.]+) s/step", s)
                if m: w["accounted"] = float(m.group(1))
                m = re.search(r"measured step\s+([\d.]+) s/step\s+gap ([\d.]+)", s)
                if m: w["measured"], w["gap"] = float(m.group(1)), float(m.group(2))
                m = re.search(r"wait assemble ([\d.]+) sendrecv ([\d.]+) allreduce ([\d.]+) \| busy ([\d.]+)", s)
                if m: w["waits"] = tuple(float(x) for x in m.groups())
                m = re.search(r"│\s+(filter|f after filter.*?|stage combine axpy|monitor/tail|wb begin|wb stage|wb combine/finish|gc pause)\s+([\d.]+) s/step", s)
                if m: w.setdefault("gap_parts", {})[m.group(1)] = float(m.group(2))
                j += 1
            wins.append(w); i = j
            continue
        m = re.search(r"\[gpu fimp time\] (\d+) calls", ln)
        if m:
            fimp.append({k: float(v) for k, v in re.findall(r"(state up|project|coef up|kernel|assemble|walls\+down|free|total) ([\d.]+)", ln)})
        m = re.search(r"\[gpu rhs time\] (\d+) calls", ln)
        if m:
            rhs_t.append({k: float(v) for k, v in re.findall(r"(proj up|proj|proj down|asm up\+perm|asm|asm down|inv up|inv kernels|visc up|visc kernels|sgs diag|front up|front proj|front bc\+micro|front down|most|total) ([\d.]+)", ln)})
        m = re.search(r"\[schur gpu\] (\d+) solves: ([\d.]+) s each \(upload ([\d.]+)\); per iteration: matvec ([\d.]+) ms, precond ([\d.]+) ms, orth ([\d.]+) ms", ln)
        if m:
            solves.append(dict(n=int(m.group(1)), s=float(m.group(2)), up=float(m.group(3)), mv=float(m.group(4)), pc=float(m.group(5)), orth=float(m.group(6))))
        m = re.search(r"\[schur gpu split\] rank (\d+), ms per matvec:(.*)", ln)
        if m:
            split.append({k: float(v) for k, v in re.findall(r"(\w[\w +]*?) ([\d.]+)", m.group(2).replace("|", " ")) if k.strip() in
                          ("spmv","dss mpi wait","x pack","x sum+minv","pointwise","elem kernels","orth")})
        m = re.search(r"\[schur gpu mem\] (\w+) rank (\d+): CUDA.jl used ([\d.]+) GB, pool ([\d.]+) GB; device free ([\d.]+)", ln)
        if m: mem.append(dict(when=m.group(1), rank=int(m.group(2)), used=float(m.group(3)), pool=float(m.group(4))))
        m = re.search(r"\[imex/schur\] (\d+) solves, ([\d.]+) Krylov iterations", ln)
        if m: mons.append((int(m.group(1)), float(m.group(2))))
        i += 1
    return dict(wins=wins, fimp=fimp, rhs=rhs_t, solves=solves, split=split, mem=mem, mons=mons)

def med(v): return statistics.median(v) if v else float("nan")

if __name__ == "__main__":
    for p in sys.argv[1:]:
        d = parse(p)
        print("=" * 78); print(p)
        print("windows:", len(d["wins"]))
        for w in d["wins"]:
            print(f"  n={w['n']:3d} meas={w.get('measured',0):7.4f} rhs={w.get('rhs!',(0,0,0,0))[2]:6.4f} "
                  f"fimp={w.get('f_imp',(0,0,0,0))[2]:6.4f} solve={w.get('column solve',(0,0,0,0))[2]:6.4f} "
                  f"acc={w.get('accounted',0):6.4f} gap={w.get('gap',0):6.4f}")
            if "gap_parts" in w:
                print("     gap parts:", ", ".join(f"{k}={v:.4f}" for k, v in w["gap_parts"].items()))
        if d["fimp"]:
            last = d["fimp"][-1]
            print("fimp last:", " ".join(f"{k}={v:.2f}" for k, v in last.items()))
        if d["rhs"]:
            last = d["rhs"][-1]
            print("rhs  last:", " ".join(f"{k}={v:.2f}" for k, v in last.items()))
        if d["solves"]:
            tail = d["solves"][-3:]
            print("solves:", [(x["n"], x["s"], x["mv"], x["orth"]) for x in tail])
        if d["split"]:
            last = d["split"][-1]
            print("split last:", last)
        if d["mem"]:
            print("mem last:", d["mem"][-1])
        if d["mons"]:
            print("iters:", d["mons"][-1])
