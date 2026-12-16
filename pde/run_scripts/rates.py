# rates.py (Noe Blassel, December 2026)
# Predicted rates and file names, shared by run_list.py and the plot scripts (see Section 3.2)

import os
import numpy as np

RES = "rates_results"                       # results folder
R_ALPHA = os.path.join(RES, "R_alpha.txt")  # "D alpha R" lines written by r_alpha.edp
NX, NY, DTREL = 512, 48, 0.003              # mesh nodes along x1 and x2, time step dt = DTREL/lambda


# point key (D, rho, C, alpha) or (D, alpha), rounded so that keys read from different files match
def key(*values):
    return tuple(np.round(values, 10))


# trace file prefix, as in abf.edp / abp.edp
def run_name(method, D, rho, C, alpha):
    return f"{method}_alpha{alpha:g}_D{D:g}_rho{rho:g}_C{C:g}"


# results folder of a sweep: dt = DTREL/lambda ("rel"), or a fixed dt ("dt")
def resdir(res, nx, ny, dtrel=DTREL, dt=0):
    return f"{res}/channel_nx{nx}_ny{ny}_" + (f"dt{dt:g}" if dt else f"rel{dtrel:g}")


# {(D, alpha): R_alpha}
def load_R_alpha(path=R_ALPHA):
    if not os.path.exists(path):
        return {}
    return {key(*row[:2]): row[2] for row in np.loadtxt(path, ndmin=2)}


# largest eigenvalue of the symmetric matrix [[a, b], [b, d]]
def lambda_max(a, b, d):
    return (a + d) / 2 + np.hypot((a - d) / 2, b)


# rates of Theorems 2.5 (ABP) and 2.11 (ABF): 1/lambda_max of the matrices (110) and (111), with M = rho C
def predicted_rates(D, rho, C, alpha, R_alpha):
    R, M = R_alpha[key(D, alpha)], rho * C
    corner = 1 / (2 * rho) + M**2 / (2 * (1 + alpha) * R * rho**2)
    abp = 1 / lambda_max(1 / (2 * (1 + alpha) * R), M / (2 * (1 + alpha) * R * rho), corner)
    abf = 1 / lambda_max(1 / (2 * R), M / (2 * np.sqrt(1 + alpha) * R * rho), corner)
    return dict(R=R, M=M, abp=abp, abf=abf)
