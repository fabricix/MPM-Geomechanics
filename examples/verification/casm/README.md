# CASM Constitutive Verification (Yu, 1998)

Single-material-point verification suite for **CASM (Clay And Sand Model)** following H. S. Yu (*Int. J. Numer. Anal. Meth. Geomech.*, 22, 621–653, 1998).

## Verification Cases

1. **Comparison against Cam-Clay (`MCC` & `OCC`)** — shared parameters ($\nu = 0.30$, $\lambda = 0.15$, $\kappa = 0.03$, $M = 1.20$, $\nu_0 = 2.00$, $p_0 = 100\,\text{kPa}$, $\Lambda = 0.80$):
   - `fig1_isotropic_compression.{pdf,png}`: NCL/URL/reloading (`100 → 400 → 100 → 600 kPa`).
   - `fig2_drained_triaxial.{pdf,png}`: Drained NC (`OCR=1`) & OC (`OCR=5`) triaxial compression with `CASM` ($r = 3.0$, $n = 2.0$) vs. `MCC` and `OCC`.
   - `fig3_undrained_triaxial.{pdf,png}`: Undrained NC & OC triaxial compression, including exact analytical critical-state markers $p'_{\text{cs}} = p_0 r^{-\Lambda}$ and exact `CASM` → `OCC` recovery ($r = e$, $n = 1.0$).
2. **Yu (1998) paper benchmarks** (`fig4_yu1998_benchmarks.{pdf,png}`):
   - **London clay** (Figs. 8–9): $\lambda = 0.161$, $\kappa = 0.062$, $\nu = 0.30$, $M = 0.888$, $r = 3.0$, $n = 2.0$ across `OCR = 1, 2, 4, 16`.
   - **Very loose Ottawa sand** (Fig. 20): $\lambda = 0.0168$, $\kappa = 0.005$, $\nu = 0.30$, $M = 1.19$, $\nu_0 = 1.793$, $\Gamma = 1.864$, $p' = 475\,\text{kPa}$, $\xi_R = \xi_0$, $n = 3.0$ demonstrating undrained static liquefaction, overlaid with the digitized Sasitharan et al. (1994) measured points (`results/yu1998_fig20_measured_*.csv`) and the exact analytical critical-state marker $p'_{\text{cs}} = p_0 r^{-\Lambda}$.
   - **Remoulded Weald clay** (Figs. 13–16, Bishop & Henkel 1957): $\lambda = 0.093$, $\kappa = 0.025$, $\nu = 0.30$, $M = 0.90$, $\xi_R = 0.0679$ ($r = 2.714$), $n = 4.5$ comparing `CASM (MPM)`, `OCC (MPM)`, and digitized measured data (`results/yu1998_fig13–16_*.csv`) across drained and undrained NC (`OCR = 1`, $\nu_0 = 1.632$, $p'_0 = 207\,\text{kPa}$) and heavily OC (`OCR = 24`, $\nu_0 = 1.617$, $p'_0 = 34.5\,\text{kPa}$) tests (`fig5_weald_clay_drained.{pdf,png}`, `fig6_weald_clay_undrained.{pdf,png}`).

## Files

- `casm_driver.cpp` — Runs all paths directly through `CASM::updateStress()` and writes CSV files into `results/`.
- `plot_verification.py` — Publication-style plotting script (auto-uses LaTeX when usable, STIX serif fallback) exporting PDF and 300 dpi PNG figures.
- `results/*.csv` — Pre-generated verification curves.
