# MPM-Geomechanics {#mainpage}

An open-source implementation of the material point method designed to simulate large deformations and dynamics in soils and rock mechanics.

---

## Features
* Three-dimensional explicit dynamic formulation.
* Shared-memory parallelization using OpenMP.
* Body-based modeling with pre-defined bodies and particle lists.
* Constitutive models for soil and rock materials with softening/hardening behavior.
* Frictional contact algorithm using STL surfaces and the Slave-Master scheme.
* Seismic boundary conditions.
* Coupled hydro-mechanical formulation.
 
## Manual structure
* @subpage theory
* @subpage userguide
* @subpage verification