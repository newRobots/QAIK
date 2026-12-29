# Simulation Datasets

This directory contains the aggregated numerical simulation datasets supporting **Figures 3–6** and **Table 2** of:

> **A quasi-analytical inverse kinematics method for 6-DOF robots with non-spherical wrists**  
> Sirui Li, Wuduan Zhao, Mingchuan Zhou, Yuhan Chen, and Changsheng Dai  
> *ASME Journal of Mechanisms and Robotics* (submitted / under review)

All benchmark samples are synthetically generated from the Modified DH kinematic model using deterministic random seeds (`std::mt19937`).

## File Inventory & Manuscript Mapping

| File | Manuscript Reference | Description | Protocol Summary |
| :--- | :--- | :--- | :--- |
| `fig3_pose_convergence.csv` | **Fig. 3** (Sec. 4.2) | Iteration-by-iteration pose residual across 6 solvers | $N = 100{,}000$, $\sigma = \pi/4\text{ rad}$, 20 fixed iterations (stopping disabled), nominal $a_5 = 5\text{ mm}$ |
| `fig4_perturbation_scan.csv` | **Fig. 4(a–c)** (Sec. 4.3) | Perturbation robustness sweep ($\sigma \in [0.1, 1.0]\text{ rad}$, step $0.1\text{ rad}$) | $N = 100{,}000$ per $\sigma$ level, $i_{\max} = 20$, nominal $a_5 = 5\text{ mm}$ |
| `table2_singularity.csv` | **Table 2** (Sec. 4.4) | Singularity handling across 10 exact $\operatorname{rank}(\mathbf{J}) = 5$ groups (`1`–`10`) and overall summary (`ALL_1_10`) | $10{,}000$ samples/group ($N = 100{,}000$ total), $\sigma = 0.1\text{ rad}$, $i_{\max} = 20$ |
| `fig5_a5_sweep_sigma1.csv` | **Fig. 5(a–c)** (Sec. 4.5) | Wrist-offset sweep across 8 levels $a_5/d_4 \in [0.02, 0.50]$ ($a_5 \in [5.14, 128.5]\text{ mm}$) | $N = 100{,}000$ per level, $\sigma = 1.0\text{ rad}$, $i_{\max} \in \{20, 100\}$ (Fig. 5 plots $i_{\max} = 100$) |
| `fig6_spectral_theory.csv` | **Fig. 6(a–b)** (Sec. 4.5) | Exact local spectral radius $\rho(\mathbf{M}(\mathbf{\Theta}^*))$, empirical QAIK contraction decay, and QAIK single-branch non-convergence rate | $N = 100{,}000$ per $a_5/d_4$ level, $\sigma = 0.1\text{ rad}$, $i_{\max} = 100$ |
| `fig6_spectral_single_branch.csv` | **Fig. 6(b)** (Sec. 4.5) | Single-branch QAIK vs. QAIK-AA non-convergence rate under identical local perturbations | $N = 100{,}000$ per $a_5/d_4$ level, $\sigma = 0.1\text{ rad}$, $i_{\max} = 100$ |

## Compared Solvers (`method` Column)

- `QAIK-AA`: Proposed 2D Anderson-accelerated quasi-analytical IK on $(\theta_4, \theta_5)$.
- `QAIK`: Proposed unaccelerated quasi-analytical fixed-point IK.
- `QUIK`: Third-order Halley-type numerical IK (QuIK, default step-size limits and stagnation detection).
- `ASBC`: Analytic solution-based compensation.
- `NR`: Space-frame Newton–Raphson with complete orthogonal decomposition pseudoinverse.
- `LM`: Error-adaptive Levenberg–Marquardt ($\lambda_k^2 = w_n (\|\Delta\mathbf{p}_k\|_2^2 + \|\Delta\boldsymbol{\phi}_k\|_2^2) + \lambda_{\min}^2$, $w_n = 10^{-2}$, $\lambda_{\min}^2 = 10^{-20}$).

## Singularity Groups in `table2_singularity.csv`

- `1`: Elbow $+$ ($\theta_3 = 90^\circ$)
- `2`: Elbow $-$ ($\theta_3 = -90^\circ$)
- `3`–`10`: Compound axis alignments — all 8 combinations of $\theta_2 + \theta_3 \in \{0^\circ, 180^\circ\}$, $\theta_4 \in \{0^\circ, 180^\circ\}$, and $\theta_5 \in \{0^\circ, 180^\circ\}$
- `ALL_1_10`: Aggregated statistics over all $100{,}000$ samples across Groups `1`–`10`

## Common Experimental Protocol & Environment

- **Kinematic model**: Sony 6-DOF microsurgery robot Modified DH parameters ($a_2 = 0.241\text{ m}$, $d_4 = 0.257\text{ m}$, nominal $a_5 = 0.005\text{ m}$).
- **Unified external FK verification**: A trial is counted as converged if and only if both $\|\Delta\mathbf{p}\|_2 \le 10^{-12}\text{ m}$ and $\|\Delta\boldsymbol{\phi}\|_2 \le 10^{-12}\text{ rad}$, evaluated outside the solver timer.
- **Composite pose residual (Fig. 3)**: $\|\mathbf{e}_{\mathrm{pose}}\|_2 = \sqrt{\|\Delta\mathbf{p}\|_2^2 + \|\Delta\boldsymbol{\phi}\|_2^2}$ in SI units (meters and radians).
- **Hardware & build**: Single-threaded C++17 (MSVC x64 Release, `/O2 /GL /LTCG`), Windows 11 64-bit, Intel Core i7-14700 CPU @ 5.40 GHz, 32 GB RAM.
- **PRNG seeds (`std::mt19937`)**: `20250101` (random targets), `20250102` (initial joint perturbations), `20250103` (singular targets).

## Key Column Definitions

| Column | Unit | Meaning |
| :--- | :---: | :--- |
| `sigma_rad` | rad | Mean absolute unwrapped initial joint perturbation $\sigma$ |
| `a5_mm`, `a5_over_d4` | mm, – | Wrist offset $a_5$ and dimensionless ratio $a_5 / d_4$ |
| `samples` | count | Number of evaluated target poses $N$ |
| `median_pose_l2`, `mean_pose_l2` | – | Median / mean 6D pose residual $\|\mathbf{e}_{\mathrm{pose}}\|_2$ (SI: m, rad) |
| `median_position_m`, `median_rotation_rad` | m, rad | Median position error $\|\Delta\mathbf{p}\|_2$ and rotation error $\|\Delta\boldsymbol{\phi}\|_2$ |
| `pose_success_pct`, `nonconvergence_pct` | % | Converged / non-converged percentage under unified external FK verification |
| `mean_iter_all`, `mean_iter_success` | iterations | Mean iteration count over all trials / converged trials only |
| `mean_us_all`, `mean_us_success` | $\mu\text{s}$ | Mean single-threaded solve time over all trials / converged trials only |
| `rho_median`, `rho_q25`, `rho_q75` | – | Median and quartiles of exact spectral radius $\rho(\mathbf{M}(\mathbf{\Theta}^*))$ |
| `frac_rho_ge_1_pct` | % | Empirical percentage of targets with $\rho(\mathbf{M}(\mathbf{\Theta}^*)) \ge 1$ |
| `empirical_decay_median` | – | Median empirical per-iteration contraction ratio of QAIK |
| `truth_branch_nonconv_iter100_pct`, `truth_qaikaa_nonconv_pct` | % | Single-branch non-convergence rate at $\sigma = 0.1\text{ rad}$, $i_{\max} = 100$ |

## Reproducing the Manuscript Figures

To regenerate **Figures 3–6** (600 DPI PNGs) directly from these CSV files using Python and `matplotlib`, run from the repository root:

```bash
python scripts/plot_figures.py
```

By default, figures are written to `figures/`. Custom directories can be passed via `--data-dir` and `--out-dir`.
