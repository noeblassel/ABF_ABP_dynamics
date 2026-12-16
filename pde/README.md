# Finite-element simulations (Section 3.2)

FreeFEM code for the ABF and ABP Fokker–Planck equations in dimension 2, and the scripts to produce
Figures 2 and 3. The methods are described in Sections 3.1–3.2 of the paper.

| | |
|---|---|
| `potential.idp` | the potential (120) and its parameters $D$, $\rho$, $C$ |
| `solver.idp` | meshes, finite-element spaces, marginalization operator $\Pi^1$, $\psi_\infty$, shared initial condition|
| `abf.edp`, `abp.edp` | the two schemes, each one writing `<abf\|abp>_alpha<α>_D<D>_rho<ρ>_C<C>_trace.txt` |
| `fixed_point.idp` | compute the discrete stationary state $\psi^\infty_{\rm num}$ against which the relative entropy is measured |
| `write_frames.idp` | output utility functions |
| `r_alpha.edp` | compute $R_\alpha$, the spectral gap of the biased marginal $\propto\exp\left(−A/(1+\alpha)\right)$ |
| `run_scripts/` | `run_list.py` lists the runs of a parameter grid; `run_rates.sh` runs them locally, `submit_rates.sh` as SLURM array jobs |
| `plot_scripts/` | `plot_rates.py` (Figure 3), `plot_regimes.py` (Figure 2), `plot_potentials.py` (shared plotting utilities) |

Requirements: FreeFEM++, and Python 3 with numpy, matplotlib, seaborn and a LaTeX installation.
See file headers for usage description.

## Points files

A parameter grid runs every parameter described in a file whose first column is contained in an environemnt variable `EXPS`. Lines read
`exp D rho C alpha`, and `#` starts a comment. For example, if `EXPS="LARGE_RHO LARGE_M LARGE_R LARGE_M_RHO"`, the simulations performed in Figure 2 are:

```
# regime_points.txt: exp D rho C alpha
LARGE_RHO   3    3600  0.025  1.8
LARGE_M     3    25    20     1
LARGE_R     0.5  1     0.5    1
LARGE_M_RHO 3    3600  1   1.8
```

## Reproducing the figures

Run these commands from the `pde` folder. Numerical results are written to a folder `rates_results/`, and figures to `plots/`. **Warning**: we advise running the simulations for Figure 3 on a cluster or dedicated workstation, as running the full parameter grid takes on the order of 1000 CPU hours.

```bash
# Figure 2
POINTS=run_scripts/regime_points.txt EXPS="LARGE_RHO LARGE_R LARGE_M_RHO" RES=rates_results/regimes run_scripts/run_rates.sh
POINTS=run_scripts/regime_points.txt EXPS="LARGE_M" RES=rates_results/regimes NX=1024 NY=96 run_scripts/run_rates.sh
python3 plot_scripts/plot_regimes.py

# Figure 3
run_scripts/run_rates.sh
python3 plot_scripts/plot_rates.py --points run_scripts/potential_points.txt
```

On a SLURM cluster, use `run_scripts/submit_rates.sh` with the same variables (`SUBMIT=0` for a dry
run). Finished runs are skipped automatically, so re-running the submission script resumes a parameter grid.