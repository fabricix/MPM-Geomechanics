# MPM-Geomechanics {#mainpage}

An open-source implementation of the material point method designed to simulate large deformations and dynamics in soils and rock mechanics.

---

## Code main features
* Three-dimensional explicit dynamic formulation.
* Shared-memory parallelization using OpenMP.
* Body-based modeling with pre-defined bodies and particle lists.
* Constitutive models for soil and rock materials with softening/hardening behavior.
* Frictional contact algorithm using STL surfaces and the Slave-Master scheme.
* Seismic boundary conditions.
* Prescribed velocity in bodies.
* Hydro-mechanical formulation using mixture approach.
 
## Manual contents
* @subpage theory
* @subpage user_guide
* @subpage verification

## Authors and contributors {#authors}

* **Fabricio Fernández** ([@fabricix](https://github.com/fabricix))
* **Matheus Peres** ([@Matheuslp](https://github.com/Matheuslp))
* **Ignacio Molina Villablanca** [@MolodyGs](https://github.com/MolodyGs)

## Citation

If you use MPM-Geomechanics in your research or engineering projects, please cite it using the following BibTeX entry:

```bibtex
@software{Fernandez_MPM-Geomechanics_2026,
  author       = {Fernández, Fabricio and Peres, Matheus and Molina Villablanca, Ignacio},
  title        = {{MPM-Geomechanics}},
  note         = {Open-source 3D Material Point Method Simulator for Geomechanics},
  version      = {1.4.1},
  year         = {2026},
  month        = dec,
  url          = {https://github.com/fabricix/MPM-Geomechanics}
}
```