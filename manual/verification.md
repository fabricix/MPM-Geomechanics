# Verification problems {#verification}

This section documents a series of verification problems. The objective is to validate specific features of **MPM-Geomechanics** against analytical and reference solutions.

* @ref material_contact_test
* @ref base_acceleration_test
* @ref poroelastic_column_test
* @ref initial_pore_pressure_3d_test

---

## Material contact {#material_contact_test}

### Block sliding on an inclined plane

**Setup**

A cuboid block (\f$10 \times 10 \times 10\text{ m}\f$) slides down a \f$45^\circ\f$ inclined plane simulated by tilting gravity to \f$ (7.07, 0.0, -7.07)\text{ m/s}^2 \f$. The material parameters are \f$E = 100\text{ MPa} \f$, \f$\rho = 2500\text{ kg/m}^3\f$, \f$\nu = 0.3\f$, cell size \f$1\text{ m}\f$, and friction coefficients \f$\mu \in \{0.0, 0.1, 0.3, 0.5\}\f$.

@image html model-stl-contact-verification.png "STL contact model" width=350px

@image html model-material-contact-verification.png "Material contact model" width=350px

**Analytical Solution**

The analytical solution for tangential displacement is:

\f[ u(t) = \frac{1}{2} \left( g \sin\theta - \mu g \cos\theta \right) t^2 \f]

**Results**

@image html results-contact-verification.png "Material contact verification" width=350px

### Multi block sliding

**Setup**
  
Two blocks (\f$5 \times 10 \times 5\text{ m}\f$) slide simultaneously on the same \f$45^\circ\f$ inclined plane with different friction coefficients (\f$\mu = 0.2\f$ for Body 2 and \f$\mu = 0.0\f$ for Body 3).

**Results** 

@image html results-multi-material-contact-verification.png "Multi contact verification" width=350px

### Contact detection and distance correction

**Setup**
 
Two blocks positioned \f$6\text{ m}\f$ and \f$2\text{ m}\f$ above a fixed base fall without gravity at constant initial velocities of \f$4\text{ m/s}\f$ and \f$2\text{ m/s}\f$, yielding exact analytical impact times of \f$t = 1.5\text{ s}\f$ and \f$t = 1.0\text{ s}\f$.

**Results**

Omitting the real-distance correction triggers premature contact when the gap equals the grid cell size (\f$1\text{ m}\f$). Activating `"real_distance_correction_coefficient": 0.5` accurately captures the exact impact times and velocity reversals.

@image html results-real-distance-correction-verification.png "Displacement comparison for interpenetration using real distance correction." width=350px

---

## Base acceleration verification {#base_acceleration_test}

### Problem Description
This verification test evaluates the implementation of dynamic seismic boundary conditions in **MPM-Geomechanics** by subjecting a 1D/3D elastic soil column to a prescribed base acceleration time history.

### Governing Equations
Under a basal horizontal acceleration \f$ \ddot{u}_g(t) \f$, the dynamic response of an elastic layer of height \f$H\f$, shear modulus \f$G\f$, and density \f$ \rho\f$ is governed by the 1D shear wave propagation equation:

\f[
    \rho \frac{\partial^2 u}{\partial t^2} = G \frac{\partial^2 u}{\partial z^2} - \rho \ddot{u}_g(t)
\f]

with shear wave velocity \f$v_s = \sqrt{G / \rho}\f$.

@image html seismic-base-acceleration-verification.png "Seismic base acceleration verification" width=640px

---

## 1D Poroelastic consolidation column {#poroelastic_column_test}

### Problem Description and Analytical Solution

This benchmark validates the two-phase hydro-mechanical coupling (\f$v_S\text{--}v_F\f$) and compares the `full_explicit` and `semi_implicit` time-integration schemes against the analytical Terzaghi--Verruijt solution for one-dimensional poroelastic consolidation (see @ref sec_hydro_mechanical_coupling).

A fully saturated soil column of height \f$H = 10.0\text{ m}\f$ and unit cross-section (\f$1.0\text{ m} \times 1.0\text{ m}\f$) is subjected to a sudden uniform compressive surface load \f$q_0 = 1.0\text{ kPa}\f$ at the top boundary (\f$z = H\f$) under zero gravity. Lateral boundaries and the impervious base (\f$z = 0\f$) are constrained with frictionless roller conditions (\f$v_n^S = v_n^F = 0\f$), while free drainage is permitted at the top surface (\f$p_w(H,t) = 0\f$ for \f$t > 0\f$).

Accounting for pore-fluid compressibility \f$K_f\f$, the analytical evolution of excess pore pressure \f$p_w(z,t)\f$ and top-surface settlement \f$u_z(H,t)\f$ is given by:

\f[
    \frac{p_w(z,t)}{p_0} = \sum_{m=0}^{\infty} \frac{4}{(2m+1)\pi} \sin\!\left( \frac{(2m+1)\pi (H - z)}{2H} \right) \exp\!\left( -\frac{(2m+1)^2 \pi^2}{4} T_v \right)
\f]

\f[
    u_z(H,t) = \frac{q_0 H}{E_c} \left[ 1 - \sum_{m=0}^{\infty} \frac{8}{(2m+1)^2 \pi^2} \exp\!\left( -\frac{(2m+1)^2 \pi^2}{4} T_v \right) \right]
\f]

where \f$p_0 = q_0\f$, \f$T_v = c_v t / H^2\f$ is the dimensionless time factor, \f$E_c = E(1-\nu)/[(1+\nu)(1-2\nu)]\f$ is the oedometric constrained modulus, and \f$c_v\f$ is the generalized consolidation coefficient:

\f[
    c_v = \frac{k^F}{\rho_f g} \left( \frac{1}{E_c} + \frac{n}{K_f} \right)^{-1}
\f]

### Setup

The domain is discretized using regular cubic cells of size \f$h = 0.25\text{ m}\f$ (\f$4 \times 4 \times 50\f$ cells) with \f$2 \times 2 \times 2\f$ material points per occupied cell (\f$5{,}120\f$ particles), `cpGIMP` shape functions, `MUSL` stress update, and time step \f$\Delta t = 1.0 \times 10^{-4}\text{ s}\f$. The material parameters are:

* Drained Young's modulus \f$E = 50.0\text{ MPa}\f$, Poisson's ratio \f$\nu = 0.30\f$ (\f$E_c = 67.31\text{ MPa}\f$)
* Solid grain density \f$\rho_s = 2600\text{ kg/m}^3\f$, fluid density \f$\rho_f = 1000\text{ kg/m}^3\f$
* Fluid bulk modulus \f$K_f = 500.0\text{ MPa}\f$, initial porosity \f$n = 0.30\f$
* Pressure projection factor \f$\theta = 1.0\f$

Two hydraulic regimes are evaluated:
1. **High-permeability consolidation (\f$k^F = 5.0 \times 10^{-3}\text{ m/s}\f$, \f$t_{\max} = 3.5\text{ s}\f$):** Both `full_explicit` and `semi_implicit` schemes satisfy the diffusive drag stability limit.
2. **Low-permeability stability test (\f$k^F = 1.0 \times 10^{-8}\text{ m/s}\f$, \f$t_{\max} = 0.5\text{ s}\f$):** The chosen time step violates the explicit Darcy drag stability threshold (\f$\Delta t_{\text{drag}} \sim \mathcal{O}(10^{-9}\text{ s})\f$), testing unconditional stability in the nearly undrained limit.

### Results

In the high-permeability regime, both `full_explicit` and `semi_implicit` formulations reproduce the analytical Terzaghi--Verruijt pore-pressure isochrones and top-surface settlement evolution with virtually identical accuracy.

@image html consolidation_isochrones.png "Normalized excess pore-pressure isochrones at t = 0.2, 0.5, 1.0, 2.0, and 3.5 s" width=560px

@image html consolidation_settlement.png "Top-surface settlement evolution during 1D poroelastic consolidation" width=560px

In the low-permeability regime (\f$k^F = 10^{-8}\text{ m/s}\f$), the `full_explicit` scheme suffers immediate oscillatory divergence in kinetic energy within the first few steps, whereas the `semi_implicit` scheme remains unconditionally stable and converges smoothly to the undrained equilibrium state (\f$p_w / p_0 \approx 1.0\f$).

@image html stability_kinetic_energy.png "Total kinetic energy evolution in the low-permeability stability test (k = 1e-8 m/s)" width=560px

---

## 3D initial pore pressure from phreatic surfaces {#initial_pore_pressure_3d_test}

### Problem Description and Formulation

This verification and application example demonstrates how to initialize a hydrostatic 3D pore pressure field inside a tailings dam using the `phreatic_surface` option inside `initial_pressure_material`. Following the simulator's compression-positive pore pressure convention, each material point \f$(x, y, z)\f$ belonging to the target `material_id` is assigned:

\f[
    p(x, y, z) = \max\!\left(0,\; \rho_f \, g \, \left(z_w(x, y) - z\right)\right)
\f]

where \f$\rho_f\f$ is the pore-fluid density, \f$g\f$ is the gravity magnitude, and \f$z_w(x, y)\f$ is the phreatic water-table elevation. Three 3D surface approximations are supported:

1. **Plane (`"plane"`):** \f$z_w(x, y) = z_0 + a(x - x_0) + b(y - y_0)\f$, defined either by a reference `point` (or `z0`) with slopes `slope_x` and `slope_y`, or by 3 non-collinear 3D `points`.
2. **Quadratic / Parabolic (`"quadratic"` or `"parabolic"`):** \f$z_w(x, y) = c_0 + c_x x + c_y y + c_{xx} x^2 + c_{xy} x y + c_{yy} y^2\f$, defined either by 6 direct `coefficients` or least-squares fitted from at least 6 control `points` (with horizontal centering/scaling for numerical conditioning at UTM-scale coordinates).
3. **Thin-Plate Spline RBF (`"rbf"`, `"tps"`, or `"thin_plate_spline"`):** \f$z_w(x, y) = \sum_{i=1}^{N} w_i r_i^2 \ln r_i + a_0 + a_1 x + a_2 y\f$, fitted to at least 3 scattered 3D control `points` with optional non-negative `smoothing` regularization.

### Setup

The example cases are located in `examples/applications/initial-pore-pressure-3d/` and share the same 3D extruded tailings dam geometry (\f$44\text{ m} \times 20\text{ m} \times 16\text{ m}\f$, \f$77{,}920\f$ material points, regular \f$2\text{ m}\f$ grid cells with `cpGIMP` shape functions, `USL` stress update, and `semi_implicit` hydro-mechanical coupling). Each case runs for a short duration (\f$t = 0.01\text{ s}\f$, \f$\Delta t = 1.0 \times 10^{-3}\text{ s}\f$) so the initial pore pressure field can be inspected rapidly:

| Folder | Input File | Surface Type | Definition |
| :--- | :--- | :--- | :--- |
| `01_plane/` | `dam_plane.json` | `"plane"` | Inclined 3D plane defined by 3 control points |
| `02_quadratic/` | `dam_quadratic.json` | `"quadratic"` (`"parabolic"`) | Least-squares 3D quadratic surface fitted from 9 points |
| `03_rbf_tps/` | `dam_rbf.json` | `"rbf"` (`"tps"` / `"thin_plate_spline"`) | Smooth 3D Thin-Plate Spline interpolating 12 scattered points |

### Running the Cases

Run each case from its own folder so outputs (`particles/`, `time-energy.csv`, `mpm.log`) stay separated.

**Linux / MSYS2 (CMake build):**

```bash
cd examples/applications/initial-pore-pressure-3d

for case in 01_plane/dam_plane.json 02_quadratic/dam_quadratic.json 03_rbf_tps/dam_rbf.json; do
    (cd "$(dirname "$case")" && ../../../../build/CMake/MPM-Geomechanics "$(basename "$case")")
done
```

**Windows PowerShell (MSBuild):**

```powershell
$exe = (Resolve-Path "build\msbuild\x64\Release\MPM-Geomechanics.exe").Path
foreach ($case in @("01_plane\dam_plane.json", "02_quadratic\dam_quadratic.json", "03_rbf_tps\dam_rbf.json")) {
    $full = Resolve-Path "examples\applications\initial-pore-pressure-3d\$case"
    Push-Location (Split-Path $full)
    & $exe $full
    Pop-Location
}
```

### Alternative `phreatic_surface` Definitions

* **Horizontal hydrostatic plane** (e.g., water table at \f$z_w = 12\text{ m}\f$):
  ```json
  "phreatic_surface": {
    "type": "plane",
    "point": [0.0, 0.0, 12.0],
    "slope_x": 0.0,
    "slope_y": 0.0
  }
  ```
* **Quadratic surface with direct coefficients** \f$[c_0, c_x, c_y, c_{xx}, c_{xy}, c_{yy}]\f$:
  ```json
  "phreatic_surface": {
    "type": "quadratic",
    "coefficients": [14.0, -0.05, -0.02, -0.006, 0.0, 0.0]
  }
  ```
* **Optional density / gravity overrides:** Add `"fluid_density"` and/or `"gravity"` alongside `"material_id"` to override the material and model defaults.
* **Legacy uniform pore pressure:** Omit `"phreatic_surface"` and provide `"pressure": <value>` to apply a constant pore pressure to the material.

### Results and Visualization

All three surface definitions accurately reproduce the expected zero-pressure phreatic boundary and linear hydrostatic gradient \f$\rho_f g (z_w(x,y) - z)\f$ below it, clamping pore pressure to zero above the surface. Automated verification in `qa/test_initial_pore_pressure.cpp` confirms exact evaluation across all three surface models, UTM-scale quadratic conditioning, JSON parsing and legacy compatibility, and **3D hydrostatic equilibrium** (\f$\mathbf{f}^{\text{int},f}_I + \mathbf{f}^{\text{ext},f}_I = \mathbf{0}\f$) at all interior nodes of a saturated \f$3 \times 3 \times 3\f$ column.

| Case | Pressure Range (\f$t = 0\f$) | Saturated Particles |
| :--- | :--- | :--- |
| `01_plane` | \f$0.0\text{ to }134.0\text{ kPa}\f$ | \f$50{,}257 / 77{,}920\f$ |
| `02_quadratic` | \f$0.0\text{ to }136.3\text{ kPa}\f$ | \f$63{,}128 / 77{,}920\f$ |
| `03_rbf_tps` | \f$0.0\text{ to }134.7\text{ kPa}\f$ | \f$63{,}474 / 77{,}920\f$ |

@image html phreatic_comparison.png "Initial hydrostatic pore pressure field (y ≈ 10 m cross-section) comparing plane, quadratic, and Thin-Plate Spline (RBF) phreatic surfaces" width=720px

* **ParaView:** Open `particles/particleTimeSerie.pvd` (or the initial frame `particles/particles_1.vtu`) from any case folder and color by `Pressure`.
* **Matplotlib comparison plot:** Run the post-processing script after executing all three cases:
  ```bash
  python examples/applications/initial-pore-pressure-3d/plot_pore_pressure.py
  ```

### Extending to a 3D Dam Break Simulation

To continue from these initial conditions into a full tailings dam break simulation:
1. Replace the elastic material with a strength model (e.g., `"mohr-coulomb"`).
2. Refine `cells_dimension` and `discretization_length`.
3. Increase `"time"` and adjust `"results.print"` as needed.