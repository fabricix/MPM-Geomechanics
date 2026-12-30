# Cam-Clay Constitutive Verification (MCC & OCC)

Single-material-point stress-path and volumetric verification suite comparing the **Modified Cam-Clay (`CamClay`)** and **Original Cam-Clay (`OriginalCamClay`)** implementations against exact analytical critical-state solutions.

## Soil Parameters

| Parameter | Symbol | Value |
| :--- | :---: | :---: |
| Solid grain density | $\rho$ | `2650 kg/m³` |
| Poisson's ratio | $\nu$ | `0.30` |
| Compression index | $\lambda$ | `0.15` |
| Swelling index | $\kappa$ | `0.03` |
| Critical-state slope | $M_c = M_e = M$ | `1.20` |
| Initial specific volume | $\nu_0$ | `2.00` |
| Initial preconsolidation pressure | $p_0$ | `100.0 kPa` |

With $\Lambda = (\lambda - \kappa)/\lambda = 0.80$, the exact undrained normally consolidated critical-state mean effective stresses are:
- **Modified Cam-Clay (MCC):** $p'_{\text{cs}} = p_0 \, 2^{-\Lambda} = 57.43\,\text{kPa}$, $q_{\text{cs}} = M p'_{\text{cs}} = 68.92\,\text{kPa}$
- **Original Cam-Clay (OCC):** $p'_{\text{cs}} = p_0 \, e^{-\Lambda} = 44.93\,\text{kPa}$, $q_{\text{cs}} = M p'_{\text{cs}} = 53.92\,\text{kPa}$

## Verification Cases

1. **Isotropic compression, unloading, and reloading** (`fig1_isotropic_compression.{pdf,png}`):
   - Normal consolidation from `100 kPa → 400 kPa` (NCL, slope $\lambda$)
   - Elastic swelling from `400 kPa → 100 kPa` (URL, slope $\kappa$)
   - Reloading `100 kPa → 400 kPa → 600 kPa` (URL → NCL transition)
2. **Drained triaxial compression** (`fig2_drained_triaxial.{pdf,png}`):
   - Constant radial stress ($\sigma'_r = \text{const}$, stress path slope $3:1$ in $p'$–$q$)
   - Normally consolidated (`OCR = 1`, wet side: hardening, contraction) and overconsolidated (`OCR = 5`, dry side: peak above CSL, softening, dilation)
3. **Undrained triaxial compression** (`fig3_undrained_triaxial.{pdf,png}`):
   - Constant volume ($\Delta \varepsilon_v = 0$)
   - Normally consolidated (`OCR = 1`, $\Delta u > 0$) converging to the exact analytical critical state $p'_{\text{cs}}$, and overconsolidated (`OCR = 5`, $\Delta u < 0$ suction on dry side)

## Files

- `cam_clay_driver.cpp` — Runs all paths directly through `CamClay::updateStress()` and `OriginalCamClay::updateStress()`, exporting CSVs to `results/`.
- `plot_verification.py` — Publication-style script (auto-uses LaTeX when available, STIX serif fallback) generating PDF and 300 dpi PNG figures.
- `results/*.csv` — Pre-generated verification curves.
