# Multilevel Grid Verification Benchmarks

This directory contains mechanical verification benchmarks for the fixed multilevel Eulerian grid (`mesh.refinement`) and constrained GIMP interpolation implementation.

| Benchmark | Directory | Mechanical Regime & Features Verified |
| :--- | :--- | :--- |
| **Static self-weight column** | `static/` | 1D geostatic equilibrium (`USL`), 2-level 4:1 transitions, zero spurious shear, mass conservation |
| **Dynamic elastic P-wave** | `dynamic/` | 1D elastic wave propagation (`USL`), pulse accuracy in refined zones, transition reflections |
| **Surface surcharge & hanging-node point load** | `surcharge-musl/` | `MUSL` stress update, area-weighted `load_distributed_box` (`surface_normal: "+z"`) across mixed coarse/fine top faces, virtual-work hanging-node `nodal_point_load` |
| **Large-deformation interface crossing** | `sliding-crossing/` | Particle migration across coarse → fine → coarse transitions: free rigid-body translation and frictional STL `terrain_contact` ($\mu = 0.20$) |
| **1D Terzaghi consolidation** | `consolidation/` | Two-phase `semi_implicit` hydromechanical coupling (`NodeMixture`, Darcy drag, pore pressure dissipation) with refined drainage boundary |
| **2D elastoplastic strip footing** | `footing-mohr-coulomb/` | 2D multi-axial shear ($\tau_{xz}$), Mohr-Coulomb plastic localization across refined shear zone, `prescribed_velocity` nodal reactions |

---

## Verification Results

### 1. Static Self-Weight Column (`static/`)
1D elastic column under gravity (`USL`, 2 refinement levels, 4:1 transition) compared against `uniform-coarse`, `uniform-fine`, and analytical geostatic stress $\sigma_{zz}(z) = -\rho g(H-z)$.

![Static column model](static/verification/static-column-model.png)
![Static vertical stress](static/verification/static-vertical-stress.png)

---

### 2. Dynamic Elastic P-Wave (`dynamic/`)
1D elastic pulse propagation through `multilevel-base` and `multilevel-middle` columns (`USL`, 2 refinement levels) compared against `uniform-coarse`, `uniform-fine`, and analytical direct pulse.

![Wave column models](dynamic/verification/wave-column-model.png)
![Wave profiles](dynamic/verification/wave-profiles.png)
![Wave refined region](dynamic/verification/wave-refined-region.png)
![Wave reflection](dynamic/verification/wave-reflection.png)
![Wave characteristics](dynamic/verification/wave-characteristics.png)

---

### 3. Uniform Surface Surcharge & Hanging-Node Point Load (`surcharge-musl/`)
Mixed coarse/fine top surface loaded with `surface_normal: "+z"` (`MUSL`, kinetic damping), plus virtual-work equilibrium check for a `nodal_point_load` applied directly on an edge hanging node (`0.059%` force integral error).

![Surcharge vertical stress and settlement](surcharge-musl/verification/surcharge-stress-displacement.png)

---

### 4. Large-Deformation Interface Crossing & STL `TerrainContact` (`sliding-crossing/`)
Block translating 1.5–1.6 m completely across coarse → fine → coarse cell transitions: free rigid-body motion (`0.00` displacement error, $\max|\sigma| = 2.16\times 10^{-9}\text{ Pa}$) and frictional STL `terrain_contact` ($\mu = 0.20$, `0.0016%` displacement error).

![Large-deformation sliding crossing trajectories](sliding-crossing/verification/sliding-crossing-trajectories.png)

---

### 5. 1D Terzaghi Consolidation (`consolidation/`)
Two-phase `semi_implicit` hydromechanical consolidation (`MUSL`) with local refinement at the top drainage boundary ($z \in [1.5, 2.0]\text{ m}$), compared against `uniform-coarse`, `uniform-fine`, and Terzaghi's analytical solution.

![Terzaghi consolidation pore pressure and effective stress](consolidation/verification/consolidation-pore-pressure.png)

---

### 6. 2D Elastoplastic Strip Footing (`footing-mohr-coulomb/`)
2D plane-strain Mohr-Coulomb ($\phi = 0$) strip footing pushed via `prescribed_velocity` (`MUSL`) with a refined plastic shear zone: `multilevel` matches `uniform-fine` load-settlement reaction within `0.98%` using 3× fewer particles.

![2D strip footing bearing capacity and plastic shear zone](footing-mohr-coulomb/verification/footing-bearing-capacity.png)

---

## Running a Benchmark

Each script runs its `multilevel`, `uniform-coarse`, and `uniform-fine` cases with an existing solver binary, validates quantitative tolerances, and refreshes the figures in its `verification/` folder while keeping solver outputs outside the repository:

```bash
python examples/verification/multi-level-grid/static/verify_static.py --executable <path/to/MPM-Geomechanics> --output <fresh-output-dir>
python examples/verification/multi-level-grid/dynamic/verify_wave.py --executable <path/to/MPM-Geomechanics>
python examples/verification/multi-level-grid/surcharge-musl/verify_surcharge.py --executable <path/to/MPM-Geomechanics> --output <fresh-output-dir>
python examples/verification/multi-level-grid/sliding-crossing/verify_sliding.py --executable <path/to/MPM-Geomechanics> --output <fresh-output-dir>
python examples/verification/multi-level-grid/consolidation/verify_consolidation.py --executable <path/to/MPM-Geomechanics> --output <fresh-output-dir>
python examples/verification/multi-level-grid/footing-mohr-coulomb/verify_footing.py --executable <path/to/MPM-Geomechanics> --output <fresh-output-dir>
```
