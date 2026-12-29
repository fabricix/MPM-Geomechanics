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

## Running a Benchmark

Each script runs the `multilevel`, `uniform-coarse`, and `uniform-fine` models with an existing solver binary, verifies quantitative tolerances, and refreshes the figures in its `verification/` folder while keeping solver outputs outside the repository:

```bash
python tests/multi-level-grid/static/verify_static.py --executable <path/to/MPM-Geomechanics> --output <fresh-output-dir>
python tests/multi-level-grid/surcharge-musl/verify_surcharge.py --executable <path/to/MPM-Geomechanics> --output <fresh-output-dir>
python tests/multi-level-grid/sliding-crossing/verify_sliding.py --executable <path/to/MPM-Geomechanics> --output <fresh-output-dir>
python tests/multi-level-grid/consolidation/verify_consolidation.py --executable <path/to/MPM-Geomechanics> --output <fresh-output-dir>
python tests/multi-level-grid/footing-mohr-coulomb/verify_footing.py --executable <path/to/MPM-Geomechanics> --output <fresh-output-dir>
```
