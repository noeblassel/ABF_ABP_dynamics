#!/usr/bin/env python3
# run_list.py (Noe Blassel, December 2026)
# Convergence-rate runs (see Section 3.2): ABF and ABP for each point "exp D rho C alpha" of POINTS with exp in EXPS,

# Usage:  python3 run_scripts/run_list.py, with the variables below set in the environment

import itertools
import math
import os
import subprocess
import sys

import rates

os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))


def env(name, default):   # environment variable, or default if unset or empty
    return type(default)(os.environ.get(name) or default)


POINTS       = env("POINTS", "run_scripts/potential_points.txt")
EXPS         = env("EXPS", "E5").split()           # experiments of POINTS to run (first column)
RES          = env("RES", rates.RES)               # results folder
NX           = env("NX", rates.NX)                 # mesh nodes along x1
NY           = env("NY", rates.NY)                 # mesh nodes along x2
DT           = env("DT", 0.0)                      # fixed time step (0: dt = DTREL/lambda)
DTREL        = env("DTREL", rates.DTREL)           # time step dt = DTREL/lambda
TFAC         = env("TFAC", 30.0)                   # final time T = TFAC/lambda
NTRACE       = env("NTRACE", 3000)                 # trace lines per run
HSTOP        = env("HSTOP", 0.0)                   # stop once H(psi | psi_inf_h) < HSTOP (0: run to T)
CHECK        = env("CHECK", 0)                     # 1: also dt/2 and the twice finer mesh
SEC_PER_UNIT = env("SEC_PER_UNIT", 6e-6)           # wall time per step and mesh node, measured on a workstation
INF_OVERHEAD = env("INF_OVERHEAD", 0.8)            # extra steps for psi_inf_h (fixed_point.idp), per step
SAFETY       = env("SAFETY", 2.0)                  # factor on the estimated wall time
BUCKETS      = [int(h) for h in env("BUCKETS", "1 4 12 24 48").split()]   # wall-time limits (hours)


# finished run: its trace "t L1 H dL1 L1_h H_h" reaches T, or H(psi | psi_inf_h) < HSTOP
def finished(trace, T):
    if not os.path.exists(trace):
        return False
    with open(trace, "rb") as f:
        f.seek(max(0, os.path.getsize(trace) - 1000))   # last lines only
        last = f.read().splitlines()[-1].split()
    t, H = float(last[0]), float(last[5])
    return t >= T * (1 - 1e-9) or (HSTOP > 0 and H < HSTOP)


# points of the experiments EXPS ('#' starts a comment)
points = []
for line in open(POINTS):
    fields = line.split("#")[0].split()
    if fields and fields[0] in EXPS:
        points.append(tuple(float(v) for v in fields[1:]))
if not points:
    sys.exit(f"ERROR: no point with EXPS='{' '.join(EXPS)}' in {POINTS}")

# R_alpha of each (D, alpha), computed by r_alpha.edp if missing
R_alpha = rates.load_R_alpha()
os.makedirs(os.path.dirname(rates.R_ALPHA), exist_ok=True)
for D, alpha in sorted({rates.key(D, alpha) for D, rho, C, alpha in points} - R_alpha.keys()):
    subprocess.run(["FreeFem++", "-nw", "r_alpha.edp", "-D", f"{D:g}", "-alphaTemp", f"{alpha:g}",
                    "-out", rates.R_ALPHA], stdout=subprocess.DEVNULL, check=True)
R_alpha = rates.load_R_alpha()

# runs; at alpha = 0 only ABF, as both methods are the unbiased dynamics
variants = list(itertools.product((1, 2), (1, 2))) if CHECK else [(1, 1)]   # (mesh refinement, dt division)
runs, done = {}, 0
for D, rho, C, alpha in points:
    rate = rates.predicted_rates(D, rho, C, alpha, R_alpha)
    methods = ("abf", "abp") if alpha > 0 else ("abf",)
    for method, (refine, split) in itertools.product(methods, variants):
        nx, ny = refine * NX, refine * NY
        dt = DT / split if DT else DTREL / split / rate[method]
        dt, T = float(f"{dt:.6g}"), float(f"{TFAC / rate[method]:.6g}")   # 6 digits, as passed to FreeFEM
        steps = round(T / dt)
        outdir = rates.resdir(RES, nx, ny, DTREL / split, DT / split)
        name = rates.run_name(method, D, rho, C, alpha)
        if finished(f"{outdir}/{name}_trace.txt", T):
            done += 1
            continue
        hours = steps * nx * ny * (1 + INF_OVERHEAD) * SEC_PER_UNIT * SAFETY / 3600
        limit = next((h for h in BUCKETS if h >= hours), math.ceil(hours))
        args = (f"{method}.edp -D {D:g} -rho {rho:g} -C {C:g} -alphaTemp {alpha:g} -v 0 -outdir {outdir} "
                f"-nx {nx} -ny {ny} -dt {dt:g} -T {T:g} -stride 0 -tstride {max(1, steps // NTRACE)}")
        if HSTOP > 0:
            args += f" -Hstop {HSTOP:g}"
        log = f"{outdir}/log_{name}.out"
        runs[log] = (hours, f"{limit} {log} {args}")

step = f"{DT:g}" if DT else f"{DTREL:g}/lambda"
print(f"{len(runs)} runs ({done} finished) | nx={NX} ny={NY} dt={step} T={TFAC:g}/lambda", file=sys.stderr)
over = sum(hours > BUCKETS[-1] for hours, line in runs.values())
if over:
    print(f"WARNING: {over} runs exceed the largest bucket ({BUCKETS[-1]} h)", file=sys.stderr)
for hours, line in sorted(runs.values(), key=lambda run: -run[0]):
    print(line)
