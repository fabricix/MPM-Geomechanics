# User guide {#user_guide}

This section provides practical instructions for setting up, building, and testing MPM-Geomechanics, covering the following topics:

* @ref sec_project_data_structure
* @ref sec_required_programs
* @ref sec_code_documentation
* @ref sec_build_commands
* @ref sec_thread_configuration
* @ref sec_initial_pore_pressure
* @ref sec_terrain_contact_fixed
* @ref sec_material_contact_min_weight
* @ref sec_seismic_input
* @ref sec_unit_testing

## Data structure {#sec_project_data_structure}

The repository directories are organized as follows:

* `src/`, `inc/`: C++ source and header files.
* `build/`: Compilation scripts directory.
* `qa/`: Quality assurance for unit tests and benchmarking suite.
* `manual/`: Documentation files.
*  `docs/`: Doxygen-generated HTML documentation.
* `examples/`: Application examples, verification and features tests.
  
---

## Required programs {#sec_required_programs}

To build and run the simulator, the following tools are required: Git, CMake, a build generator (Make or Ninja), a C++17 compiler with OpenMP support (GCC / G++), and Python 3 (for post-processing scripts). Doxygen and Graphviz are optionally required to build the HTML/PDF documentation.

### Windows (via Winget & MSYS2)

1. Install Git and MSYS2 using Winget:
   ```powershell
   winget install --id Git.Git -e --source winget
   winget install --id MSYS2.MSYS2 -e --source winget
   ```
2. Install the requiered toolchain inside the MSYS2 MINGW64 terminal:
   ```bash
   pacman -S --needed mingw-w64-x86_64-gcc mingw-w64-x86_64-cmake make mingw-w64-x86_64-python
   ```

### Linux (Debian/Ubuntu via `apt`)

```bash
sudo apt update
sudo sudo apt install -y git cmake build-essential python3
```

### Documentation Tools

To build the HTML and PDF documentation locally, install Doxygen and Graphviz:

* Windows (via Winget)
  ```powershell
  winget install --id DimitriVanHeesch.Doxygen -e --source winget
  winget install --id Graphviz.Graphviz -e --source winget
  ```
* Linux (Debian/Ubuntu via apt):
  ```bash
   sudo apt update
   sudo apt install -y doxygen graphviz
  ```

---

## Documentation {#sec_code_documentation}

The documentation is generated using Doxygen. To build the HTML documentation locally from the repository root:

```bash
doxygen Doxyfile
```

The generated HTML site is placed in the `docs/` directory (`docs/index.html`).

---

## Build commands {#sec_build_commands}

### CMake (Linux & Windows MSYS2) {#build_linux}

The project uses CMake as its primary cross-platform build system. On Linux or Windows (inside the MSYS2 MINGW64 terminal), you can compile both the simulator (`MPM-Geomechanics`) and the unit test suite (`MPM-Geomechanics-Tests`) using the provided build script:

```bash
cd build/CMake
./cmake_build.bash
```

### Visual Studio (Windows) {#build_visualstudio}

A preconfigured Visual Studio solution is provided under `build/msbuild/`.

#### Using the Visual Studio IDE
1. Open `build/msbuild/MPM-Geomechanics.sln` in Visual Studio, with the Desktop development with C++ workload installed.
2. In the top toolbar, set the solution configuration to Release and the platform to x64.
3. Build the solution by pressing `Ctrl + Shift + B` or selecting `Build > Build Solution`.

#### Using the Developer Command Prompt {sec_build_MSBuild}
From the repository root in the Developer Command Prompt for VS, or Developer PowerShell, run:

```powershell
cd build/msbuild/
.\build_msbuild.ps1
```

The compiled executable (MPM-Geomechanics.exe) is generated in `build/msbuild/x64/Release/`.

## Program execution {#sec_program_execution}

Simulations are configured via a `.json` input file. To run a simulation from the repository root:

```bash
./build/CMake/MPM-Geomechanics path/to/input_model.json
```

To print the command-line usage and thread precedence summary:

```bash
./build/CMake/MPM-Geomechanics --help
```

### Configuring the number of threads {#sec_thread_configuration}

For compatibility with HPC clusters (such as Santos Dumont/Slurm) as well as legacy `.json` input files, the simulator resolves the number of OpenMP threads using the following precedence order (highest to lowest):

| Priority | Source | Description |
| :--- | :--- | :--- |
| 1 | CLI flag | `--threads <N>`, `--threads=<N>`, or `-t <N>` passed on the terminal |
| 2 | `OMP_NUM_THREADS` | Standard OpenMP environment variable (overrides legacy JSON `"n_threads"`) |
| 3 | Input JSON `"n_threads"` | Legacy parameter inside the `.json` input file |
| 4 | `SLURM_CPUS_PER_TASK` | Automatic Slurm allocation fallback when none of the above are set |
| 5 | OpenMP default | `omp_get_max_threads()` (or `1` if compiled without OpenMP) |

At startup, the simulator prints both the active thread count and the source used:

```text
[Model info]
    OpenMP : Number of active threads: 16
    OpenMP : Thread source: OMP_NUM_THREADS
```

If the requested thread count exceeds the processors reported by `omp_get_num_procs()`, it is clamped to the available count and a warning is emitted.

#### Command-line override (Linux & Windows)

The thread flag can be placed before or after the input file path:

```bash
./build/CMake/MPM-Geomechanics path/to/input_model.json --threads 16
./build/CMake/MPM-Geomechanics --threads=16 path/to/input_model.json
./build/CMake/MPM-Geomechanics -t 16 path/to/input_model.json
```

#### Environment variable (`OMP_NUM_THREADS`)

On Linux/macOS:

```bash
OMP_NUM_THREADS=16 ./build/CMake/MPM-Geomechanics path/to/input_model.json
```

Or export it once in the session/job script:

```bash
export OMP_NUM_THREADS=16
./build/CMake/MPM-Geomechanics path/to/input_model.json
```

Comma-separated OpenMP nested lists (for example `OMP_NUM_THREADS=16,2`) are also supported; the leading positive integer is used.

On Windows PowerShell:

```powershell
$env:OMP_NUM_THREADS = 16
.\build\msbuild\x64\Release\MPM-Geomechanics.exe path\to\input_model.json
```

#### Slurm / Santos Dumont HPC example

When submitting jobs on Slurm-managed clusters, you can reuse legacy input files without modifying `"n_threads"`:

```bash
#!/bin/bash
#SBATCH --job-name=mpm_sim
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --time=02:00:00

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

./build/CMake/MPM-Geomechanics path/to/input_model.json
```

If `OMP_NUM_THREADS` is not exported and the `.json` file omits `"n_threads"`, the simulator automatically falls back to `SLURM_CPUS_PER_TASK`.

#### Legacy JSON configuration

Existing input files that define `"n_threads"` continue to work unchanged when neither `--threads`/`-t` nor `OMP_NUM_THREADS` is set:

```json
{
  "time": 1.0,
  "n_threads": 8
}
```

Setting `n_threads` to `0` or omitting it delegates selection to `SLURM_CPUS_PER_TASK` or the OpenMP runtime default.

---

## Initial pore pressure configuration {#sec_initial_pore_pressure}

For two-phase (`"semi_implicit"` / `"full_explicit"`) and one-way hydro-mechanical simulations, initial hydrostatic pore pressure inside a body or tailings dam can be defined using `"phreatic_surface"` inside `"initial_pressure_material"`:

\f[
    p(x, y, z) = \max\!\left(0,\; \rho_f \, g \, \left(z_w(x, y) - z\right)\right)
\f]

Three 3D phreatic surface approximations are supported:

| `"type"` | Aliases | Definition |
| :--- | :--- | :--- |
| `"plane"` | — | `z0` or `point` + `slope_x`/`slope_y`, or 3 non-collinear 3D `points` |
| `"quadratic"` | `"parabolic"` | 6 direct `coefficients` `[c0, cx, cy, cxx, cxy, cyy]` or ≥ 6 3D `points` (least-squares fit) |
| `"rbf"` | `"tps"`, `"thin_plate_spline"` | ≥ 3 scattered 3D `points` (optional `"smoothing"` ≥ 0) |

Optional `"fluid_density"` and `"gravity"` keys override the material and model defaults. Legacy entries omitting `"phreatic_surface"` and specifying `"pressure"` continue to assign a uniform pressure.

**Required for two-phase runs:** Ensure `"hydro_mechanical_coupling"` (`"enabled": true`, `"type": "semi_implicit"` or `"full_explicit"`), `"boundary_conditions_fluid"` in `"mesh"`, and material fluid properties (`density_fluid`, `porosity`, `bulk_fluid`, `hydraulic_conductivity`) are defined.

**Saturation and tensile pore pressure cutoff:** When `"phreatic_surface"` is used, particles above (or on) the phreatic surface are automatically assigned `saturation = 0.0` and `pressure = 0.0` so they do not participate in the fluid phase or carry fluid gravity weight. To prevent negative (tensile) pore pressures from transient dilation below the water table, enable the optional cavitation cutoff inside `"hydro_mechanical_coupling"`:

```json
"hydro_mechanical_coupling": {
  "enabled": true,
  "type": "semi_implicit",
  "clamp_negative_pressure": true
}
```

`"clamp_negative_pressure"` defaults to `false` for backward compatibility.

**Density definition (single-phase vs. two-phase):**

| Analysis mode | Preferred key (legacy alias) | Physical meaning | Solid / particle mass | Fluid mass |
| :--- | :--- | :--- | :--- | :--- |
| Two-phase (`semi_implicit`, `full_explicit`) | `"solid_density"` (`"density"`) | Intrinsic **solid grain density** \f$\rho_s\f$ (e.g., `2600–3500 kg/m³`) | \f$m_s = (1 - n)\,\rho_s\,V_p\f$ | \f$m_f = n\,\rho_f\,V_p\f$ |
| Single-phase (uncoupled) | `"bulk_density"` (`"density"`) | **Bulk density** (\f$\rho_d\f$, \f$\rho_{\text{sat}}\f$, or buoyant \f$\rho'\f$; `porosity` is ignored) | \f$m = \rho\,V_p\f$ | — |

In two-phase models, dry particles above the phreatic surface (\f$S = 0\f$) automatically carry \f$(1 - n)\rho_s g\f$, while saturated particles below (\f$S = 1\f$) carry \f$(1 - n)\rho_s g + n\rho_f g\f$. For each material, the simulator writes its density summary (`rho_s`, `rho_f`, `n`, `rho_dry`, and `rho_sat` for two-phase; `rho_bulk` for single-phase) to `mpm.log` so grain-vs-bulk input mistakes can be verified without cluttering terminal output.

> **Multi-stage pitfall:** Reusing the solid grain density \f$\rho_s\f$ inside a single-phase Stage 1 run overestimates overburden stress by \f$1/(1 - n)\f$ (e.g., ~67% too heavy for \f$n = 0.4\f$). Use bulk density (\f$\rho_d\f$ or \f$\rho_{\text{sat}}\f$) in single-phase Stage 1, or run Stage 1 directly in two-phase mode with `"solid_density"`.

**Multi-stage restart (`save_state` / `load_state`):** In coupled runs, `save_state` persists `stress`, `pressure`, and `saturation` in the state JSON file. When Stage 2 loads that file (`"load_state": true`), the saved pore pressure and saturation are restored automatically — you do **not** need to redefine `"initial_pressure_material"` / `"phreatic_surface"` (if left in Stage 2, a warning is logged and the saved state is preserved). Legacy state files containing only `stress` remain supported.

> **Stage 1 gravity-initialization tip:** When initializing effective stresses from zero in a low-permeability (`k` small) two-phase model, turning on gravity with a stiff `"bulk_fluid"` transfers most of the buoyant weight into **excess pore pressure** instead of effective stress. Set `"bulk_fluid": 0.0` in **Stage 1 only** so pore pressure remains locked at the initial hydrostatic field while the solid skeleton reaches effective-stress equilibrium (also speeding up Stage 1); restore the physical `"bulk_fluid"` in Stages 2 and 3.

**Unified VTU output:** Particle `.vtu` files now export a single `"Pressure"` array (triggered by either `"pressure"` or `"pore_pressure"` in `material_point_results`, including `"all"`). It contains fluid pore pressure (`getPressureFluid()`) for two-phase runs and `getPorePressure()` for `one_way` runs.

See @ref initial_pore_pressure_3d_test and `examples/applications/initial-pore-pressure-3d/` for complete examples and verification results.

---

## Terrain contact fixed condition {#sec_terrain_contact_fixed}

During initial stress (gravity settlement / dynamic relaxation) stages on an STL terrain surface, basal particles may slide or lift off unless an artificially high friction coefficient is prescribed. The optional boolean `"fixed"` flag inside `"terrain_contact"` enforces a **no-slip, no-separation** boundary condition directly on terrain-contact particles:

```json
"terrain_contact": {
  "active": true,
  "stl_mesh": "topo-local.stl",
  "friction": 0.15,
  "distance_threshold_factor": 1.0,
  "penalty_contact_active": false,
  "penalty_stiffness": 0.0,
  "fixed": true
}
```

### Detection distance factor

* **`"distance_threshold_factor"`** (dimensionless multiplier, default `2.0`): Defines the physical contact detection distance relative to the mean background cell dimension:
  \f[
      d_{\text{threshold}} = \text{distance_threshold_factor} \times \frac{\Delta x + \Delta y + \Delta z}{3}
  \f]
  For example, on a \f$15 \times 15 \times 15\text{ m}\f$ grid, `"distance_threshold_factor": 1.0` corresponds to a \f$15\text{ m}\f$ detection band around the STL surface.
* **Legacy compatibility:** The older keyword `"distance_threshold"` is still accepted with the exact same meaning when `"distance_threshold_factor"` is omitted. If both are defined, `"distance_threshold_factor"` takes precedence and a warning is logged.

### Fixed condition behavior and workflow

* **Default (`"fixed": false` or omitted):** Standard Coulomb frictional terrain contact (full backward compatibility).
* **Enabled (`"fixed": true`):** Every particle within `distance_threshold_factor * h_mean` of the STL terrain has its full relative velocity arrested (`0`, or `v_surface` during seismic loading), bypassing both the Coulomb friction limit and the `vn >= 0` rebound guard (and skipping penalty bouncing). Exact normal and tangential reaction forces (`fn`, `ft`) are still recorded on each particle.
* **Impermeable fluid boundary in two-phase simulations:** For saturated particles (`saturation > 0`) in contact with the STL terrain, the terrain is treated as impermeable so pore fluid cannot leak through the bedrock and collapse basal pore pressure:
  * With `"fixed": true`, full relative fluid velocity is arrested (`0`, or `v_surface` during seismic loading), preserving hydrostatic equilibrium during initial stress calculation.
  * With `"fixed": false`, penetrating normal fluid velocity (`v_f · n < 0`) is canceled while tangential seepage along the terrain surface remains free (applied independently of the solid approach/rebound state).
* **Two-stage workflow (initial stress → runout):**
  1. Run the initial stress / gravity initialization stage with `"fixed": true` (keeping your physical `"friction"` value) and save the particle state (`"save_state": true`).
  2. Run the failure / dam-break stage loading the saved state with `"fixed": false` (or omitting `"fixed"`) so normal frictional sliding governs runout.

Automated unit tests for this option are located in `qa/test_terrain_contact_fixed.cpp`.

---

## Material contact tail-weight filter {#sec_material_contact_min_weight}

In multi-body GIMP simulations, a particle's shape support extends to `L + l_p`, slightly beyond one background cell. When two stacked bodies compress, a particle layer adjacent to the interface can lightly overlap an interior node plane inside the opposite body with a very small weight (`S ∝ ε²`, `∇S ∝ ε`). Splitting that interior node into separate master/slave fields creates a near-zero nodal mass whose acceleration `F / m ∝ 1 / ε` diverges and drives spurious `0 / −2p` stress oscillations adjacent to the interface.

Use the optional `"min_contact_weight"` keyword inside `"material_contact"` to filter out tiny tail contributions when flagging split contact nodes:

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

* **Default (`0.0` or omitted):** Legacy behavior (`weight > 0.0`), preserving full backward compatibility with existing models.
* **Recommended starting value for GIMP contact:** `0.005`–`0.01` (suppresses interior GIMP tail nodes where `S ≪ 1` while preserving true interface nodes).
* **Validation:** Must be a number `>= 0`. Negative or non-numeric values log an error and fall back to `0.0`.

> **Note:** `"real_distance_lambda"` only disables contact *impulse* computation (`hasContact = false`) after a node has already been split into master/slave fields; it does not prevent the `F / m` tail singularity on interior GIMP planes. Use `"min_contact_weight"` to avoid creating those split tail nodes in the first place.

Automated unit tests for this option are located in `qa/test_contact_min_weight.cpp`.

---

## Seismic input data configuration {#sec_seismic_input}

The `"earthquake"` block supports automatic detection and parsing of multiple accelerogram formats, unit conversion to \f$\mathrm{m/s^2}\f$, direction projection for 1D records, and scaling factors.

### Supported formats

* **`"csv"` / `"time_3d"` (legacy):** 4+ column `(t, ax, ay, az)` comma-, tab-, semicolon-, or space-delimited files (e.g., `base_acceleration.csv`). Defaults to \f$\mathrm{m/s^2}\f$ under `"units": "auto"`.
* **`"txt"` / `"time_1d"`:** 2-column `(t, a)` records with optional `#`, `!`, `%`, or `//` comment headers (e.g., `NL_Virgini1_PGA_0p150g.txt`).
* **`"acc"` / `"flac_acc"`:** Multi-column Itasca/FLAC `.acc` records with metadata line `<N> <dt> <ncols> <units>` (e.g., `8192  0.005  8  G` in `NL_Virgini1_PGA_0p150g.acc`). Time is generated automatically as \f$t_i = i\,\Delta t\f$.
* **`"single_column"`:** Single-series acceleration values without a time column (requires `"dt"`).

### Optional JSON keys

| Key | Default | Description |
| :--- | :--- | :--- |
| `"active"` | `false` | Enables seismic base loading |
| `"file"` | — | Path to the accelerogram file |
| `"format"` | `"auto"` | `"auto"`, `"csv"`/`"time_3d"`, `"txt"`/`"time_1d"`, `"acc"`/`"flac_acc"`, or `"single_column"` |
| `"header"` | `true` | Skips a single non-comment header line for text/CSV records |
| `"skip_lines"` | `0` | Explicit number of header lines to skip (`> 0` overrides automatic skipping) |
| `"dt"` | `0.0` | Sampling interval override in seconds (required for `"single_column"`, optional for `.acc`) |
| `"units"` | `"auto"` | `"auto"` (detects `[g]`/`(g)`/`UNITS: G` or `[cm/s2]`/`gal`), `"m/s2"`, `"g"` (`× 9.81`), or `"cm/s2"` (`× 0.01`) |
| `"direction"` | `[1, 0, 0]` | Non-zero 3D vector (normalized automatically) onto which scalar 1D records are projected |
| `"scale_factor"` | `1.0` | Optional multiplier applied to acceleration (e.g., PGA scaling or sign inversion) |

### Examples

```json
"earthquake": {
  "active": true,
  "file": "NL_Virgini1_PGA_0p150g.acc",
  "direction": [1.0, 0.0, 0.0],
  "scale_factor": 1.0
}
```

```json
"earthquake": {
  "active": true,
  "file": "NL_Virgini1_PGA_0p150g.txt",
  "units": "auto",
  "direction": [1.0, 0.0, 0.0]
}
```

```json
"earthquake": {
  "active": true,
  "file": "base_acceleration.csv",
  "header": true
}
```

### Direction projection and 3D workflows

For scalar 1D records (`"txt"`/`"time_1d"`, `"acc"`/`"flac_acc"`, and `"single_column"`), the acceleration vector is projected along the normalized `"direction"` vector:

\f[
    \mathbf{a}(t) = \left(a(t) \cdot s_{\mathrm{unit}} \cdot s_{\mathrm{scale}}\right)\frac{\mathbf{d}}{\|\mathbf{d}\|}
\f]

* Along X, Y, or Z: `[1, 0, 0]` (default), `[0, 1, 0]`, or `[0, 0, 1]`.
* Arbitrary azimuth \f$\theta\f$ from \f$+X\f$: `[cos(theta), sin(theta), 0]` (for example, `[1, 1, 0]` is normalized to `[0.7071, 0.7071, 0]`).
* For 4-column `"csv"` / `"time_3d"` records (`t, ax, ay, az`), `"direction"` is ignored because all three components are already specified.
* **3D triaxial loading (`H1 + H2 + V`):** Combine the rotated horizontal and vertical records into a single 4-column `(t, ax, ay, az)` CSV file and load it with `"format": "csv"` (with `"units": "g"` or `"m/s2"`).
* **Common 3D workflow:** Typically, initialize stresses under gravity first (e.g., with `"terrain_contact.fixed": true` and `"save_state": true`), then restart with `"fixed": false` and apply shaking either uniaxially along the critical slope/crest-normal direction (testing both `"scale_factor": 1.0` and `-1.0`) or as a full triaxial CSV. Use baseline-corrected records so residual velocity near the end of shaking remains close to zero.

### Velocity integration (trapezoidal rule)

After the initial half-step startup (`loopCounter == 1`), `Seismic::updateSeismicVectors()` integrates the base velocity using the second-order trapezoidal rule:

\f[
    \mathbf{v}_g^{n+1} = \mathbf{v}_g^n + \frac{1}{2}\left(\mathbf{a}_g^n + \mathbf{a}_g^{n+1}\right)\Delta t
\f]

reducing numerical drift over long earthquake records compared to forward Euler integration.

Sample files are provided in `examples/verification/read-earthquake/` and automated unit tests are located in `qa/test_seismic_reader.cpp`.

---

## Critical-state constitutive models: Cam-Clay {#sec_cam_clay}

Two critical-state soil models are available in MPM-Geomechanics:

| `"type"` (aliases) | Class | Yield surface (compression-positive \f$p = \sigma_{kk}/3\f$, \f$q = \sqrt{3 J_2}\f$) | Critical state ratio |
| :--- | :--- | :--- | :--- |
| `"cam-clay"` (`"modified-cam-clay"`, `"mcc"`) | `CamClay` | \f$q^2 / M(\alpha)^2 + p(p - p_0) = 0\f$ | \f$p_{\text{cs}} = p_0 / 2\f$ |
| `"original-cam-clay"` (`"occ"`) | `OriginalCamClay` | \f$q / M(\alpha) + p \ln(p / p_0) = 0\f$ | \f$p_{\text{cs}} = p_0 / e\f$ |

Both models use nonlinear hypoelasticity (\f$K = \frac{\nu_0}{\kappa} p\f$, constant Poisson's ratio \f$\nu\f$), associated flow, isotropic hardening \f$\dot{p}_0 = \frac{\nu_0}{\lambda - \kappa} p_0 \dot{\varepsilon}_v^p\f$, exact closed-form isotropic plastic loading, recursive strain-increment bisection, and optional Lode-angle interpolation between \f$M_c\f$ (triaxial compression) and \f$M_e\f$ (triaxial extension). Preconsolidation pressure \f$p_0\f$ is stored as a particle internal variable and persisted automatically in `save_state` / `load_state` JSON files (`"internal_variables"`).

### Example JSON definition

```json
"material": {
  "clay_mcc": {
    "type": "cam-clay",
    "id": 1,
    "density": 2650.0,
    "poisson": 0.30,
    "lambda": 0.15,
    "kappa": 0.03,
    "Mc": 1.20,
    "Me": 0.90,
    "nu0": 2.00,
    "p0": 150000.0
  },
  "clay_occ": {
    "type": "original-cam-clay",
    "id": 2,
    "density": 2650.0,
    "poisson": 0.30,
    "lambda": 0.15,
    "kappa": 0.03,
    "M": 1.20,
    "e0": 1.00,
    "preconsolidation_pressure": 150000.0
  }
}
```

Accepted aliases: `"Mc"`/`"mc"`/`"M"`, `"Me"`/`"me"` (defaults to `Mc`), `"nu0"`/`"specific_volume"` (or `"e0"`, converted as \f$\nu_0 = 1 + e_0\f$), `"p0"`/`"initial_p0"`/`"preconsolidation_pressure"`, and `"solid_density"`/`"bulk_density"`/`"density"`.

> **Important:** Because elastic stiffness scales linearly with mean effective stress \f$p\f$, particles must start under a strictly compressive effective stress state (\f$p > 0\f$ in geomechanics convention, i.e., negative trace in MPM-Geomechanics) inside or on the initial yield surface.

### CASM (Clay And Sand Model, Yu 1998) {#sec_casm}

CASM (`"type": "casm"`) is a unified critical-state, state-parameter model for both clay and sand (H. S. Yu, *Int. J. Numer. Anal. Meth. Geomech.*, 22, 621–653, 1998; see @ref sec_casm_theory for governing equations). Compared with Cam-Clay, it adds only two shape constants — the spacing ratio \f$r\f$ and the stress–state coefficient \f$n\f$ — and uses a non-associated Rowe stress–dilatancy flow rule.

| Parameter | Aliases | Type / Units | Valid Range | Typical Values (Yu, 1998) | Description |
| :--- | :--- | :--- | :---: | :--- | :--- |
| `"id"` | — | int | `>= 0` | — | Material identifier |
| `"density"` | `"solid_density"`, `"bulk_density"` | float (`kg/m³`) | `> 0` | `2600–2750` (grains) | Solid grain density (two-phase) or bulk density (single-phase) |
| `"poisson"` | `"mu"` | float (–) | `[0, 0.5)` | `0.15–0.35` | Constant Poisson's ratio |
| `"lambda"` | — | float (–) | `> kappa` | Clay: `0.1–0.2`; Sand: `0.01–0.05` | Slope of NCL/CSL in \f$\nu\text{--}\ln p'\f$ space |
| `"kappa"` | — | float (–) | `> 0` | Clay: `0.01–0.06`; Sand: `0.005` | Slope of elastic swelling line (URL) in \f$\nu\text{--}\ln p'\f$ space |
| `"Mc"` | `"mc"`, `"M"` | float (–) | `> 0` | Clay: `0.8–1.0`; Sand: `1.1–1.4` | Critical-state stress ratio \f$q/p'\f$ in triaxial compression |
| `"Me"` | `"me"` | float (–) | `> 0` | Defaults to `Mc` | Critical-state stress ratio in triaxial extension (Lode-angle interpolation) |
| `"nu0"` | `"specific_volume"`, `"e0"` | float (–) | `> 1` (`e0 > 0`) | `1.5–2.5` | Initial specific volume \f$\nu_0 = 1 + e_0\f$ |
| `"r"` | `"spacing_ratio"`, `"xi_R"`, `"xiR"` | float (–) | `r > 1` (`xi_R > 0`) | Clay: `1.5–3.0`; Sand: `> 10` | Spacing ratio controlling \f$\xi_R = (\lambda - \kappa)\ln r\f$ (`r = e` & `n = 1` recovers OCC) |
| `"n"` | `"stress_state_exponent"`, `"stress_state_coefficient"` | float (–) | `> 0` | `1.0–5.0` | Stress–state exponent shaping the yield locus |
| `"p0"` | `"initial_p0"`, `"preconsolidation_pressure"` | float (`Pa`) | `> 0` | — | Initial isotropic preconsolidation pressure (or derived from `"xi0"` + `"p_init"`) |

If `"p0"` is omitted, CASM computes it from the initial state parameter via \f$p_0 = p_{\text{init}}\exp\!\big((1 - \xi_0 / \xi_R)\ln r\big)\f$ using `"xi0"` and `"p_init"`. Note that the state parameter itself is defined as \f$\xi_0 = \nu_0 + \lambda\ln(p' / p_{\text{ref}}) - \Gamma\f$ with \f$p_{\text{ref}} = 1\,\text{kPa}\f$ (as in Yu, 1998 Fig. 1). Similarly, if `"r"` is omitted, it is computed from `"xi_R"` via \f$r = \exp\!\big(\xi_R / (\lambda - \kappa)\big)\f$.

#### Example JSON definitions (clay and sand)

```json
"material": {
  "london_clay": {
    "type": "casm",
    "id": 1,
    "density": 2650.0,
    "poisson": 0.30,
    "lambda": 0.161,
    "kappa": 0.062,
    "M": 0.888,
    "nu0": 2.00,
    "p0": 100000.0,
    "r": 3.0,
    "n": 2.0
  },
  "ottawa_sand_loose": {
    "type": "casm",
    "id": 2,
    "density": 2650.0,
    "mu": 0.30,
    "lambda": 0.0168,
    "kappa": 0.005,
    "M": 1.19,
    "nu0": 1.793,
    "xi_R": 0.0325,
    "n": 3.0,
    "xi0": 0.0325,
    "p_init": 475000.0
  }
}
```

Preconsolidation pressure \f$p_0\f$ is stored as a particle internal variable and persisted automatically in `save_state` / `load_state` JSON files (`"internal_variables"`).

---

## Non-uniform Eulerian mesh (multilevel refinement) {#sec_mesh_refinement}

MPM-Geomechanics supports fixed multilevel mesh refinement with hanging-node constraints and constrained GIMP interpolation (see @ref sec-non-uniform-eulerian-mesh for the mathematical formulation).

### Input configuration (`mesh.refinement`)

Add a `"refinement"` object inside `"mesh"` to subdivide level-0 cells intersected by an extruded open polyline:

```json
"shape_function": "GIMP",
"mesh": {
    "origin": [0.0, 0.0, 0.0],
    "cells_dimension": [0.25, 0.25, 0.25],
    "cells_number": [4, 4, 4],
    "refinement": {
        "level": 1,
        "same_level_layers": 0,
        "preview_only": false,
        "surface": {
            "points": [[0.5, 0.0, 0.0], [0.5, 0.0, 1.0]],
            "extrude_direction": "y",
            "extrude_displacement": 1.0
        }
    }
}
```

| Key | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `level` | integer (`1..30`) | required | Refinement depth \f$L\f$; finest cell dimension is \f$h^{(0)} / 2^L\f$. |
| `same_level_layers` | integer (\f$\ge 0\f$) | required | Number of finest-scale neighbor layers added around the intersected region before 2:1 transition balancing. |
| `preview_only` | boolean | `false` | When `true`, writes the refined grid and initial particles to `refined-mesh-preview/` and exits without running time integration. |
| `surface.points` | array of `[x, y, z]` | required | Open polyline with at least two distinct consecutive points lying in the plane perpendicular to `extrude_direction`. |
| `surface.extrude_direction` | `"x"`, `"y"`, or `"z"` | required | Extrusion axis of the refinement surface. |
| `surface.extrude_displacement` | number (\f$\ne 0\f$) | required | Extrusion length along `extrude_direction`. |

### Distributed surface loads on refined meshes

Because particles in refined regions have smaller tributary face areas than particles in coarse regions, every `"load_distributed_box"` entry on a refined mesh must specify `"surface_normal"` (`"+x"`, `"-x"`, `"+y"`, `"-y"`, `"+z"`, or `"-z"`). The solver identifies the outer planar particle layer along that normal and distributes the total load proportionally to each particle's surface area:

```json
"load_distributed_box": [
    {
        "point_p1": [0.0, 0.0, 0.9],
        "point_p2": [1.0, 1.0, 1.0],
        "load": [0.0, 0.0, -1000.0],
        "surface_normal": "+z"
    }
]
```

### Current requirements

* Refined simulations require `"shape_function": "GIMP"`.
* Supported body types are `"polygon_2d"` (without a positive `"discretization_length"`), `"cuboid"`, `"sphere"` (note: refined multi-body real-distance contact assumes 2 particles per cell direction), and explicit `"particles"` bodies.
* Automatic CFL time-step sizing uses the finest cell edge \f$h_{\min}\f$; when setting a manual `"time_step"`, size it for the finest refinement level.

---

## Compiled binaries

1. Go to the [Actions page](https://github.com/fabricix/MPM-Geomechanics/actions).
2. Select the latest run of the `MSBuild` or `CMake-Windows` workflow for Window, or `CMake-Linux` for Linux.
3. At the bottom, you will find the available artifacts under the `Artifacts` section.
4. Download the `compiled-binaries` artifact to get the compiled code.

---
## Unit testing framework {#sec_unit_testing}

MPM-Geomechanics includes a lightweight C++17 unit testing framework located in `qa/TestRunner.h`. It is designed to validate mathematical operators, shape functions, and interpolation routines without external library dependencies.

### Writing a unit test

1. Create a `.cpp` file inside the `qa/` directory.
2. Include `TestRunner.h` along with the simulator headers to be tested.
3. Define tests using the `TEST_CASE(SuiteName, TestName)` macro and verify results with the built-in assertions:
   * `EXPECT_TRUE(condition)`: Checks that a boolean expression is true.
   * `EXPECT_EQ(a, b)`: Checks exact equality (`a == b`).
   * `EXPECT_NEAR(actual, expected, tol)`: Checks floating-point proximity \f$|a - b| \le \text{tol}\f$.

### Minimal example

```cpp
#include "TestRunner.h"
#include "Interpolation.h"

TEST_CASE(InterpolationTest, LinearTimeVectorInterpolation) {
    std::vector<double> times = {0.0, 2.0};
    std::vector<Eigen::Vector3d> values = {
        Eigen::Vector3d(0.0, 0.0, 0.0),
        Eigen::Vector3d(2.0, 4.0, 6.0)
    };

    Eigen::Vector3d v = Interpolation::interpolateVector(times, values, 1.0);
    EXPECT_NEAR(v.x(), 1.0, 1e-12);
    EXPECT_NEAR(v.y(), 2.0, 1e-12);
    EXPECT_NEAR(v.z(), 3.0, 1e-12);
}
```

### Building and running tests
From the `build/CMake/` directory, compile the test binary (MPM-Geomechanics-Tests) and execute it directly or via ctest:

```bash
./cmake_build.bash
./MPM-Geomechanics-Tests
```

If all assertions succeed, MPM-Geomechanics-Tests exits with status 0; if any test fails, it prints the file, line number, and numerical discrepancy and exits with status 1.

### Running via CTest

Because `enable_testing()` is configured in `build/CMake/CMakeLists.txt`, you can also execute the test suite through CMake's built-in CTest runner from the internal `build/CMake/build/` directory:

```bash
cd build
ctest --output-on-failure
```

To inspect the full console output ([Test Suite] and [Summary]) through CTest, run with the verbose flag:

```bash
ctest -V
```