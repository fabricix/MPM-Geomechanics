# 3D Initial Pore Pressure from Phreatic Surfaces

This example demonstrates how to initialize a hydrostatic 3D pore pressure field inside a tailings dam using the `phreatic_surface` option inside `initial_pressure_material`:

$$p(x, y, z) = \max\!\left(0,\; \rho_f \, g \, \left(z_w(x, y) - z\right)\right)$$

All three cases share the same 3D extruded dam geometry ($44\,\mathrm{m} \times 20\,\mathrm{m} \times 16\,\mathrm{m}$) and run for a short duration (`time = 0.01 s`) so you can quickly inspect and compare the initial pore pressure fields:

| Folder | Input File | Surface Type | Definition |
| :--- | :--- | :--- | :--- |
| `01_plane/` | `dam_plane.json` | `"plane"` | Inclined 3D plane defined by 3 control points |
| `02_quadratic/` | `dam_quadratic.json` | `"quadratic"` (`"parabolic"`) | Least-squares 3D quadratic surface fitted from 9 points |
| `03_rbf_tps/` | `dam_rbf.json` | `"rbf"` (`"tps"` / `"thin_plate_spline"`) | Smooth 3D Thin-Plate Spline interpolating 12 scattered points |

## Running the Cases

Run each case from its own folder so outputs (`particles/`, `time-energy.csv`, `mpm.log`) stay separated:

### Linux / MSYS2 (CMake build)

```bash
cd examples/applications/initial-pore-pressure-3d

for case in 01_plane/dam_plane.json 02_quadratic/dam_quadratic.json 03_rbf_tps/dam_rbf.json; do
    (cd "$(dirname "$case")" && ../../../../build/CMake/MPM-Geomechanics "$(basename "$case")")
done
```

### Windows PowerShell (MSBuild)

```powershell
$exe = (Resolve-Path "build\msbuild\x64\Release\MPM-Geomechanics.exe").Path
foreach ($case in @("01_plane\dam_plane.json", "02_quadratic\dam_quadratic.json", "03_rbf_tps\dam_rbf.json")) {
    $full = Resolve-Path "examples\applications\initial-pore-pressure-3d\$case"
    Push-Location (Split-Path $full)
    & $exe $full
    Pop-Location
}
```

## Alternative `phreatic_surface` Definitions

- **Horizontal hydrostatic plane** (e.g., water table at $z_w = 12\,\mathrm{m}$):
  ```json
  "phreatic_surface": {
    "type": "plane",
    "point": [0.0, 0.0, 12.0],
    "slope_x": 0.0,
    "slope_y": 0.0
  }
  ```
- **Quadratic surface with direct coefficients** $[c_0, c_x, c_y, c_{xx}, c_{xy}, c_{yy}]$:
  ```json
  "phreatic_surface": {
    "type": "quadratic",
    "coefficients": [14.0, -0.05, -0.02, -0.006, 0.0, 0.0]
  }
  ```
- **Optional density / gravity overrides**: Add `"fluid_density"` and/or `"gravity"` alongside `"material_id"` to override the material and model defaults.
- **Legacy uniform pore pressure**: Omit `"phreatic_surface"` and provide `"pressure": <value>` as before.

## Visualizing the Results

- **ParaView**: Open `particles/particleTimeSerie.pvd` (or the initial frame `particles/particles_1.vtu`) from any case folder and color by `Pressure`. Particles above the phreatic surface have `Pressure = 0`, while particles below follow the hydrostatic gradient $\rho_f g (z_w(x,y) - z)$.
- **Matplotlib comparison plot**: After running all three cases, generate a cross-section comparison (`y ≈ 10 m`) with:
  ```bash
  python examples/applications/initial-pore-pressure-3d/plot_pore_pressure.py
  ```

## Extending to a 3D Dam Break Simulation

To run a full tailings dam break simulation starting from these initial conditions:
1. Replace the elastic material with a strength model (e.g., `"mohr-coulomb"`).
2. Refine `cells_dimension` and `discretization_length`.
3. Increase `"time"` and adjust `"results.print"` as needed.
