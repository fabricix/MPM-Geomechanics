# GIMP Contact Stress Oscillations — Verification & Fix

Two stacked deformable blocks (`100 × 4 × 8 mm` each, interface at `z = 8 mm`) compressed under a nominal vertical stress of `−200 kPa` with master–slave contact (`μ = 0.3`, `normal_type = "collinear"`).

## Root Cause

With GIMP, particle shape support extends to `L + l_p` (`5 mm` for `h = 4 mm`, `2.5 mm` for `h = 2 mm`), slightly beyond one background cell. Under compression, the bottom particle layer of the upper body lightly overlaps an interior node plane inside the lower body (`z = 4 mm` or `z = 6 mm`) with a tiny shape weight (`S ∝ ε²`, `∇S ∝ ε`). Flagging any `weight > 0` splits that interior plane into separate master/slave fields, creating a near-zero nodal mass whose acceleration `F / m ∝ 1 / ε` diverges — driving the adjacent layer toward `σ_zz ≈ 0 kPa` and doubling the load (`≈ −396 kPa`) on the layer above it.

## Fix: `"material_contact.min_contact_weight"`

Setting the opt-in keyword `"min_contact_weight": 0.005` inside `"material_contact"` (default `0.0` for legacy compatibility; see `@ref sec_material_contact_min_weight` in `manual/userguide.md`) prevents tiny GIMP tail contributions from creating spurious interior split contact nodes:

```json
"material_contact": {
  "active": true,
  "min_contact_weight": 0.005,
  "pairs": [
    {
      "id": 1,
      "master_body_id": 1,
      "slave_body_id": 2,
      "friction": 0.3,
      "normal_type": "collinear"
    }
  ]
}
```

## Before vs. After (`CFL = 0.5`, `t ≈ 20 ms`, nominal `σ_zz = −200 kPa`)

![GIMP contact oscillation fix verification](verification/centerline-min-contact-weight-fix.png)

| Mesh | `z0` [mm] | Legacy (`min_contact_weight = 0.0`) | Kinetic + `0.005` | Local `α = 0.1` + `0.005` |
| :---: | :---: | :---: | :---: | :---: |
| `h = 4 mm` | `9.0` | `−0.00 kPa` | `−202.38 kPa` | `−199.01 kPa` |
| `h = 4 mm` | `11.0` | `−395.84 kPa` | `−200.63 kPa` | `−199.69 kPa` |
| `h = 2 mm` | `8.5` | `−164.83 kPa` | `−200.90 kPa` | — |
| `h = 2 mm` | `9.5` | `−305.07 kPa` | `−199.30 kPa` | — |

## Files

- `verification/two-body-model.png` — Problem geometry and boundary conditions.
- `verification/centerline-stress-4mm-2mm.png` — Original before-fix stress profiles (`kinetic` damping).
- `verification/centerline-local-alpha07.png` — Original before-fix stress profiles (`local`, `α = 0.7`).
- `verification/centerline-min-contact-weight-fix.png` — Before vs. after comparison showing oscillation removal with `min_contact_weight = 0.005`.
- `verification/centerline-*-min-weight-0005.csv` — Centerline particle data for the verified fixed runs.

> **Notes:**
> - The top particle layer (`≈ −148 kPa`) reflects `load_distributed_box` loading the top row of particles directly rather than applying a surface traction at `z = 16 mm`.
> - High local damping (`α = 0.5–0.7`) is affected by a separate pre-existing issue in `Node::resetValues()` / `Node::updateDampingForce()` unrelated to `min_contact_weight`.
