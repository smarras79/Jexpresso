#!/usr/bin/env python3
"""GPU1 utilisation/memory over a time window from the nvidia-smi sampler CSV.
usage: gpuwin.py CSV START [END]   (HH:MM:SS, local)"""
import sys, statistics

def rows(path):
    out = []
    for ln in open(path, errors="replace"):
        p = [x.strip() for x in ln.split(",")]
        if len(p) < 3 or not p[0][:2].isdigit():
            continue
        t = p[0].split(" ")[1] if " " in p[0] else ""
        try:
            u = float(p[1].replace("%", "").strip())
            m = float(p[2].replace("MiB", "").strip())
        except ValueError:
            continue
        out.append((t, u, m))
    return out

if __name__ == "__main__":
    path, start = sys.argv[1], sys.argv[2]
    end = sys.argv[3] if len(sys.argv) > 3 else "99:99:99"
    r = [x for x in rows(path) if start <= x[0] <= end]
    if not r:
        print("no samples"); sys.exit(0)
    us = [x[1] for x in r]; ms = [x[2] for x in r]
    n = len(r)
    print(f"samples={n} window={r[0][0]}..{r[-1][0]}")
    print(f"util mean={statistics.mean(us):.1f}% median={statistics.median(us):.1f}% "
          f"p90={sorted(us)[int(0.9*n)-1]:.0f}% >=90%: {100*sum(u>=90 for u in us)/n:.1f}% "
          f"<10%: {100*sum(u<10 for u in us)/n:.1f}%")
    print(f"mem  median={statistics.median(ms):.0f} MiB max={max(ms):.0f} MiB "
          f"({max(ms)/1024:.2f} GB)")
