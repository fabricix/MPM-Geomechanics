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