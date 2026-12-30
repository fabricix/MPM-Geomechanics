# Theory and formulation {#theory}

This section describes the following topics:

* @ref sec_introduction
* @ref sec_formulation
* @ref sec_standard_linear
* @ref sec_generalized_gimp
* @ref sec_central_diff_time_integration
* @ref sec_numerical_damping
* @ref sec_material_contact
* @ref sec_hydro_mechanical_coupling
* @ref sec_prescribed_velocity_condition

---
  
# Introduction to the material point method {#sec_introduction}

The Material Point Method (MPM) is a particle-based, meshfree numerical method well-suited for geomechanics problems involving large deformations, history-dependent materials, and multi-body contact. In MPM, a continuum body is discretized into a set of Lagrangian material points (particles) that carry all physical properties—such as mass, volume, position, velocity, stress, strain, and internal state variables. Simultaneously, a background Eulerian computational grid is used to solve the governing equations of motion. At the end of each time step, the deformed grid is discarded and reset, eliminating the mesh entanglement and distortion issues typical of the Finite Element Method (FEM) under large deformations.

@image html mpm_cycle.png "MPM computational cycle" width=350px

A computational MPM cycle consists in a) interpolate values from particles to nodes, b) solve equations in nodes, d) interpolate solution from nodes to particles, and c) update particle's position.

---

# MPM formulation {#sec_formulation}

The MPM formulation is based on the weak form of motion equations and hybrid Lagrangian-Eulerian interpolation scheme for solving equations.

## Motion Equation and Weak Form

The Material Point Method formulation is based on the 3D continuum mechanics equation of motion:

\f[ \frac{\partial \sigma_{ij}}{\partial x_j} + \rho b_i = \rho a_i \f]

where \f$\sigma_{ij}\f$ is the Cauchy stress tensor, \f$\rho\f$ is the mass density, \f$b_i\f$ is the body force, and \f$a_i\f$ is the acceleration. Multiplying by arbitrary virtual displacements \f$\delta u_i\f$ (\f$\delta u_i|_{\Gamma} = 0\f$) and integrating by parts yields the weak form:

\f[ -\int_{\Omega} \sigma_{ij} \delta u_{i,j} \, dV + \int_{\Gamma} t_i \delta u_i \, dA + \int_{\Omega} \rho b_i \delta u_i \, dV = \int_{\Omega} \rho a_i \delta u_i \, dV \f]

where \f$t_i\f$ represents external tractions acting on boundary \f$\Gamma\f$.

## Linear interpolation formulation {#sec_standard_linear}

In the standard Material Point Method (sMPM), the continuum domain is discretized into a set of Lagrangian material points (particles) carrying mass \f$m_p\f$, volume \f$V_p\f$, velocity \f$\mathbf{v}_p\f$, and Cauchy stress \f$\boldsymbol{\sigma}_p\f$, while the equations of motion are solved on a background Eulerian grid. Unlike GIMP, standard MPM assumes each particle is concentrated at a single point \f$\mathbf{x}_p\f$ using Dirac delta functions \f$\delta(\mathbf{x} - \mathbf{x}_p)\f$:

\f[
\rho(\mathbf{x}) = \sum_p m_p \delta(\mathbf{x} - \mathbf{x}_p), \quad \boldsymbol{\sigma}(\mathbf{x}) = \sum_p \boldsymbol{\sigma}_p V_p \delta(\mathbf{x} - \mathbf{x}_p)
\f]

The nodal weighting functions \f$S_{Ip}\f$ and their gradients \f$\nabla S_{Ip}\f$ reduce directly to the standard piecewise-linear finite element shape functions \f$N_I(\mathbf{x})\f$ evaluated at the particle position \f$\mathbf{x}_p\f$:

\f[
S_{Ip} = N_I(\mathbf{x}_p), \quad \nabla S_{Ip} = \nabla N_I(\mathbf{x}_p)
\f]

In 1D, for a regular grid spacing \f$L\f$ and relative coordinate \f$\xi = x_p - x_I\f$:

\f[
N_I(x_p) = 
\begin{cases} 
1 - \dfrac{|\xi|}{L}, & |\xi| < L \\ 
0, & |\xi| \ge L 
\end{cases}
\f]

In 3D, the shape function is the tensor product \f$N_I(\mathbf{x}_p) = N_I(x_p) N_I(y_p) N_I(z_p)\f$.

## Discrete Nodal Equations of Motion
Substituting the Dirac-delta fields and linear shape functions into the weak form yields the discrete momentum balance at grid node \f$I\f$:

\f[
\dot{p}_{iI} = f_{iI}^{int} + f_{iI}^{ext}
\f]

where:
* Lumped nodal mass: \f$m_I = \sum_p m_p N_I(\mathbf{x}_p)\f$
* Nodal momentum: \f$p_{iI} = \sum_p m_p v_{ip} N_I(\mathbf{x}_p)\f$
* Internal nodal force: \f$f_{iI}^{int} = -\sum_p \sigma_{ijp} N_{I,j}(\mathbf{x}_p) V_p\f$
* External nodal force: \f$f_{iI}^{ext} = \sum_p m_p b_{ip} N_I(\mathbf{x}_p) + \int_{\Gamma} t_i N_I(\mathbf{x}) \, dA\f$

## Grid-to-Particle Kinematics & Strain Rate
Once nodal accelerations \f$a_{iI} = \dot{p}_{iI} / m_I\f$ and updated velocities \f$v_{iI}^{n+1}\f$ are computed on the grid, particle kinematics and strain increments are interpolated back using the same linear functions:

\f[
v_{ip}^{n+1} = v_{ip}^n + \Delta t \sum_I a_{iI}^n N_I(\mathbf{x}_p^n), \quad \mathbf{x}_p^{n+1} = \mathbf{x}_p^n + \Delta t \sum_I \mathbf{v}_I^{n+1} N_I(\mathbf{x}_p^n)
\f]

\f[
\Delta \varepsilon_{ijp} = \frac{\Delta t}{2} \sum_I \left( v_{iI}^{n+1} N_{I,j}(\mathbf{x}_p^n) + v_{jI}^{n+1} N_{I,i}(\mathbf{x}_p^n) \right)
\f]

## Generalized interpolation formulation {#sec_generalized_gimp}

In the GIMP formulation any spatial field \f$f(x_i)\f$ is approximated using the values stored at the particles \f$f_p\f$ and the particle characteristic function \f$\chi_p(x_i)\f$:

\f[ f(x_i) = \sum_p f_p \chi_p(x_i), \quad V_p = \int_{\Omega_p \cap \Omega} \chi_p(x_i) \, dV \f]

Using a Petrov–Galerkin scheme with nodal test functions \f$N_I(x_i)\f$, the discrete equation of motion at grid node \f$I\f$ becomes:

\f[ f_{iI}^{int} + f_{iI}^{ext} = \dot{p}_{iI} \f]

where:
* Nodal momentum: \f$p_{iI} = \sum_p S_{Ip} p_{ip}\f$
* Nodal internal force: \f$f_{iI}^{int} = -\sum_p \sigma_{ijp} S_{Ip,j} V_p\f$
* Nodal external force: \f$f_{iI}^{ext} = \sum_p m_p S_{Ip} b_{ip} + \int_{\Gamma} t_i N_I(x_i) \, dA\f$

The Generalized Interpolation Material Point (GIMP) weighting functions \f$S_{Ip}\f$ and their gradients \f$S_{Ip,j}\f$ are defined as:

\f[ S_{Ip} = \frac{1}{V_p} \int_{\Omega_p \cap \Omega} \chi_p(x_i) N_I(x_i) \, dV, \quad S_{Ip,j} = \frac{1}{V_p} \int_{\Omega_p \cap \Omega} \chi_p(x_i) N_{I,j}(x_i) \, dV \f]

In the contiguous particle cpGIMP approach, \f$\chi_p\f$ is a step function over the particle domain (\f$2l_p\f$) and \f$N_I\f$ is a piecewise linear hat function over cell size \f$L\f$. In 3D, the weighting function is constructed as the tensor product of three 1D functions:

\f[ S_{Ip}(x_{ip}) = S_{Ip}(\xi) S_{Ip}(\eta) S_{Ip}(\zeta) \f]

with relative coordinates \f$\xi = x_p - x_I\f$, \f$\eta = y_p - y_I\f$, and \f$\zeta = z_p - z_I\f$.

## Explicit central difference method for time integracion {#sec_central_diff_time_integration}

To advance the discrete equation of motion from time \f$t^n\f$ to \f$t^{n+1}\f$, the explicit scheme computes the updated state strictly from known quantities at step \f$t^n\f$.

Using central differences, nodal velocity at half-step \f$t^{n+1/2}\f$ and nodal acceleration at \f$t^n\f$ are approximated as:

\f[ \dot{u}^{n+1/2} = \frac{u^{n+1} - u^n}{\Delta t}, \quad \ddot{u}^n = \frac{\dot{u}^{n+1/2} - \dot{u}^{n-1/2}}{\Delta t}\f]

From the equation of motion \f$\ddot{u}^n = f^n / m\f$, the velocity and displacement updates are:

\f[ \dot{u}^{n+1/2} = \dot{u}^{n-1/2} + \frac{f^n}{m} \Delta t \f]

\f[ u^{n+1} = u^n + \dot{u}^{n+1/2} \Delta t\f]

## Stability requirement and CFL condition
Because the central difference scheme is conditionally stable, the time step \f$\Delta t\f$ must satisfy the Courant–Friedrichs–Lewy (CFL) condition so that a mechanical wave does not travel across more than one grid cell in a single step:

\f[ \Delta t_{cr} = \frac{l_{\min}^e}{\max_p \left( c_p + |v_p| \right)}\f]

where \f$l_{\min}^e = \min(\Delta x, \Delta y, \Delta z)\f$ is the minimum grid cell dimension, \f$|v_p|\f$ is the particle velocity magnitude, and \f$c_p\f$ is the elastic compression (P-wave) speed:

\f[ c = \sqrt{\frac{E(1-\nu)}{(1+\nu)(1-2\nu)\rho}}\f]

For saturated two-phase analyses, the critical time step additionally incorporates the undrained mixture acoustic wave speed and, in fully explicit mode, the diffusive Darcy drag limit (see @ref sec_hydro_mechanical_coupling).

## MPM computational cycle {#mpm_explicit_algorithm}
Within each time step \f$\Delta t\f$, the explicit algorithm executes the following sequence (Update Stress Last - USL):

1. Reset Grid: Clear nodal mass, momentum, and force arrays from the previous step.
2. Particle-to-Grid (P2G): Map particle masses and momenta to background grid nodes using GIMP weighting functions \f$S_{Ip}\f$.
3. Nodal Forces: Compute internal forces (\f$f_{iI}^{int}\f$), external forces (\f$f_{iI}^{ext}\f$), and damping forces (\f$f_{iI}^{dnplocal}\f$).
4. Integrate Grid Momentum: Update nodal momenta \f$\dot{p}_{iI}\f$ and apply essential boundary conditions and multi-body contact corrections.
5. Grid-to-Particle (G2P): Interpolate nodal accelerations and velocities back to update particle velocities \f$v_{ip}^{n+1}\f$ and positions \f$x_{ip}^{n+1}\f$.
6. Constitutive Update: Compute strain increments \f$\Delta \varepsilon_{ijp}\f$ at particles and update stresses \f$\sigma_{ijp}^{n+1}\f$ and state variables via the constitutive model.

## Non-uniform Eulerian mesh {#sec-non-uniform-eulerian-mesh}

The Eulerian mesh can be refined locally to increase the spatial resolution in a selected region without using the smallest cells throughout the computational domain. Refinement changes both the mesh resolution and the initial distribution of material points.

The implemented mesh consists of axis-aligned hexahedral cells arranged in refinement levels. The refinement region is defined before the simulation and remains fixed during time integration. The particles can move between cells of different levels, while their state variables remain stored in the particles. The particle-to-mesh and mesh-to-particle transfers use the weights of the non-uniform mesh.

### Refinement levels and transition cells

The original mesh is level \f$0\f$. Refining a cell divides each of its three dimensions by two and replaces the parent cell with eight child cells. For direction \f$i\f$, the cell dimension at level \f$\ell\f$ is
\f[
 h_i^{(\ell)}=\frac{h_i^{(0)}}{2^\ell},\qquad \ell=0,1,\ldots,L,
 \label{eq:nonuniform-cell-dimension}
\f]
where \f$L\f$ is the requested refinement level. Only the final cells, which have not been replaced by children, are used for interpolation and particle creation. A parent cell and its children do not contribute simultaneously.

The refinement surface is obtained by extruding an open polyline along one Cartesian direction. The level-0 cells intersected by this surface are subdivided to level \f$L\f$. A surface on a cell boundary selects the cells on both sides. Additional layers can extend the region at the finest level. The algorithm then refines neighboring cells where necessary so that cells sharing a face or an edge differ by at most one level. This gives a \f$2:1\f$ transition between adjacent cell sizes. The requested surface therefore defines the initial refinement region; the final mesh also includes the cells required for the transition.

At an interface between two levels, a fine-cell corner may lie in the middle of a coarse-cell edge or face. This node is called a hanging node. The implementation treats hanging nodes as dependent nodes, whose values are interpolated from independent nodes. The figure below illustrates this distinction in a two-dimensional section of the three-dimensional mesh.

@image html nonuniform-mesh-transition.png "Transition between coarse and fine cells." width=350px
@image latex nonuniform-mesh-transition.png "Transition between coarse and fine cells." width=14cm

Filled circles identify independent nodes and open circles identify dependent nodes. The illustrated particle is shown at its initial position inside a fine cell of side \f$h/2\f$. Its square interpolation domain has side \f$h/4\f$ and lies entirely within that cell. The edge constraint shown on the right is the two-dimensional counterpart of the edge and face constraints in the three-dimensional mesh.

### Independent and dependent nodes

Let \f$H\f$ denote a dependent node and \f$\mathcal{M}(H)\f$ its independent supporting nodes. A nodal vector field \f$\mathbf{q}\f$ at \f$H\f$ is expressed as
\f[
 \mathbf{q}_H=\sum_{I\in\mathcal{M}(H)} C_{HI}\mathbf{q}_I,
 \qquad \sum_{I\in\mathcal{M}(H)} C_{HI}=1,
 \label{eq:nonuniform-dependent-node}
\f]
where \f$C_{HI}\f$ are the interpolation coefficients of the coarse cell evaluated at \f$H\f$. For an edge midpoint, the two endpoint coefficients are \f$1/2\f$. At the center of a coarse face, the four corner coefficients are \f$1/4\f$. When a supporting node is itself dependent, its relation is expanded until only independent nodes remain.

The coefficients also reproduce the node coordinates:
\f[
 \mathbf{x}_H=\sum_{I\in\mathcal{M}(H)} C_{HI}\mathbf{x}_I.
 \label{eq:nonuniform-coordinate-reproduction}
\f]
Consequently, constant and linear fields can be transferred across the interface without introducing an additional independent degree of freedom at \f$H\f$. For an independent node, its own coefficient is one. The same relations are used for the interpolation weights and their gradients.

Let \f$N_a^c\f$ denote the ordinary trilinear corner function of cell \f$c\f$, and let \f$C_{aI}\f$ express corner \f$a\f$ in terms of independent node \f$I\f$. The interpolation function associated with \f$I\f$ within that cell is
\f[
 \widetilde N_I^c(\mathbf{x})=
 \sum_{a=1}^{8} C_{aI}N_a^c(\mathbf{x}).
 \label{eq:nonuniform-effective-shape}
\f]
The field on the fine side of a transition then conforms to the coarse-cell interpolation on the common interface. The dependent-node relations must be applied to the complete particle contribution, rather than assigning independent mass and momentum to the hanging nodes.

### GIMP interpolation across different cell sizes

The GIMP weights retain the particle-domain definition. The non-uniform implementation evaluates the integral separately in every cell intersected by the particle domain. Let \f$\mathcal{C}_p\f$ be this set of cells. The weight and gradient for independent node \f$I\f$ are
\f{align}{
\widetilde S_{Ip}&=\frac{1}{V_p^\chi}
 \sum_{c\in\mathcal{C}_p}\sum_{a=1}^{8} C_{aI}
 \int_{\Omega_p\cap\Omega_c}N_a^c(\mathbf{x})\,dV,
 \label{eq:nonuniform-gimp-weight}\\
 \widetilde{\nabla S}_{Ip}&=\frac{1}{V_p^\chi}
 \sum_{c\in\mathcal{C}_p}\sum_{a=1}^{8} C_{aI}
 \int_{\Omega_p\cap\Omega_c}\nabla N_a^c(\mathbf{x})\,dV.
 \label{eq:nonuniform-gimp-gradient}
\f}
Here \f$\Omega_c\f$ is the cell domain, \f$\Omega_p\f$ is the rectangular particle domain used for interpolation, and \f$V_p^\chi\f$ is the volume of that interpolation domain. Its dimensions remain fixed in the current implementation, while the physical particle volume \f$V_p\f$ used in the internal force can change with density. A particle is not restricted to the cell containing its center: all cells intersected by its domain contribute, including cells of different levels.

Because both domains are axis-aligned, the cell integrals can be evaluated as products of one-dimensional integrals. Consider direction \f$i\f$, with cell limits \f$x_i^-\f$ and \f$x_i^+\f$, cell length \f$h_i\f$, particle center \f$x_{ip}\f$, and particle domain length \f$s_{ip}\f$. The intersection limits are
\f[
 a_i=\max\left(x_i^-,x_{ip}-\frac{s_{ip}}{2}\right),\qquad
 b_i=\min\left(x_i^+,x_{ip}+\frac{s_{ip}}{2}\right).
 \label{eq:nonuniform-intersection-limits}
\f]
If \f$b_i\leq a_i\f$ in any direction, the cell contribution is zero. Otherwise, define the midpoint coordinate within the cell as
\f[
 \bar\xi_i=\frac{a_i+b_i-2x_i^-}{2h_i}.
 \label{eq:nonuniform-intersection-midpoint}
\f]
The normalized integrals of the lower and upper linear functions are
\f{align}{
 A_i^-&=\frac{b_i-a_i}{s_{ip}}(1-\bar\xi_i),&
 A_i^+&=\frac{b_i-a_i}{s_{ip}}\bar\xi_i,\\
 D_i^-&=-\frac{b_i-a_i}{h_i s_{ip}},&
 D_i^+&=\frac{b_i-a_i}{h_i s_{ip}}.
 \label{eq:nonuniform-one-dimensional-integrals}
\f}
For a corner with signs \f$\alpha_i\in\{-,+\}\f$, its cell contribution is \f$A_1^{\alpha_1}A_2^{\alpha_2}A_3^{\alpha_3}\f$. The derivative in direction \f$i\f$ replaces \f$A_i^{\alpha_i}\f$ by \f$D_i^{\alpha_i}\f$. These contributions are summed using Eqs. \f$\eqref{eq:nonuniform-gimp-weight}\f$ and \f$\eqref{eq:nonuniform-gimp-gradient}\f$.

This procedure evaluates the same GIMP particle-domain average as the uniform Eulerian mesh formulation, while accounting for the local cell sizes and dependent-node relations. For a particle domain fully covered by the Eulerian mesh cells, the resulting weights satisfy
\f[
 \sum_I\widetilde S_{Ip}=1,\qquad
 \sum_I\widetilde{\nabla S}_{Ip}=\mathbf{0}.
 \label{eq:nonuniform-partition-of-unity}
\f]

The particle-to-mesh transfers therefore have the usual form, with the effective weights:
\f[
 m_I=\sum_p m_p\widetilde S_{Ip},\qquad
 p_{iI}=\sum_p m_pv_{ip}\widetilde S_{Ip},\qquad
 f_{iI}^{int}=-\sum_p V_p\sigma_{ijp}
 \widetilde S_{Ip,j}.
 \label{eq:nonuniform-particle-grid-transfer}
\f]
The same weights and gradients are used to update the particle velocity, position, and velocity gradient from the independent nodal fields. The uniform mesh continues to use its existing interpolation implementation.

### Particle discretization and cell search

For a polygonal body extruded in one Cartesian direction, the initial material points are generated from the final Eulerian mesh cells. Each cell contains up to eight particles in a \f$2\times2\times2\f$ arrangement. Only candidate particle centers inside both the body and the physical mesh are retained. The particle domain lengths are half the local cell dimensions:
\f[
 s_{ip}=\frac{h_i^{(\ell)}}{2},\qquad
 V_p^0=\prod_{i=1}^{3}s_{ip}.
 \label{eq:nonuniform-initial-particle-size}
\f]
Thus, smaller particles are created in refined cells while larger particles are retained in coarse cells. At a body boundary this center-based selection approximates the geometry; it does not cut the particle domains to the exact boundary surface.

An explicitly defined particle body can also be used. The present implementation does not split particles automatically when they enter a finer region, and does not merge them when they return to a coarser region. The initial particle distribution and the position of the refined region must therefore be selected for the expected motion of the body. The refinement region does not follow a moving load or contact surface automatically.

Cells are stored by refinement level and integer mesh coordinates. The particle position is mapped to the finest index scale, and the containing cell is located by checking the possible levels. For GIMP interpolation, the search visits the cells intersecting the complete particle domain. The particle domain must remain inside the Eulerian mesh, including the additional cells outside the physical domain.

### Boundary support

Additional cells outside the physical domain provide the extra nodes required for GIMP interpolation. When refinement reaches a physical boundary, the neighboring additional cells are refined to the resolution of the physical cells. This prevents a coarse face outside the physical domain from imposing a dependent-node relation on a fine physical boundary node. The specified fixed, sliding, or free boundary conditions continue to refer to the outer planes of the physical mesh.

### Nodal loads

A nodal point load is associated with the nearest node among the corner and hanging nodes of the cell containing the requested point. The load coordinates should coincide with a mesh node when an exact nodal application point is required. A point outside the physical mesh is rejected. If the selected node is dependent, its force is transferred to the independent nodes using the transpose of Eq. \f$\eqref{eq:nonuniform-dependent-node}\f$:
\f[
 \mathbf{f}_I^{ext}\mathrel{+}=C_{HI}\mathbf{F}_H,
 \qquad I\in\mathcal{M}(H).
 \label{eq:nonuniform-dependent-point-load}
\f]
The coefficient sum preserves the resultant force, and coordinate reproduction preserves its moment about any origin. The transfer also preserves virtual work. This distribution is required at an actual coarse-to-fine interface; it is not applied to an independent node merely because that node belongs to a refined cell.

### Time step

The explicit time step must account for the smallest cells. In the automatic time-step calculation, the characteristic mesh length is
\f[
 h_{\min}=\min_i h_i^{(L)},\qquad
 \Delta t=\alpha\frac{h_{\min}}{c_{\max}},
 \label{eq:nonuniform-time-step}
\f]
where \f$c_{\max}\f$ is the largest material wave speed used by the solver and \f$\alpha\f$ is `critical_time_step_multiplier`. Refinement reduces the time step as well as increasing the spatial resolution. A user-specified `time_step` must also be chosen for the finest cells.

### Input definition and mesh preview

Refinement is activated by the `refinement` object inside `mesh`. The required `level` is an integer from 1 to 30, and `same_level_layers` is a nonnegative integer. Each additional layer expands the finest-level region by neighboring finest-scale positions before the transition cells are generated; it is not a distance expressed in metres. The optional boolean `preview_only` defaults to `false`; setting `"preview_only": true` writes the refined mesh and initial particles to a `refined-mesh-preview` folder and exits without running time integration.

The surface `points` define an open polyline with at least two distinct consecutive points. All points must have the same coordinate in the extrusion direction. The `extrude_direction` is `x`, `y`, or `z`, and `extrude_displacement` is finite and nonzero.

The following input fragment shows only the interpolation, mesh, refinement, and body definitions relevant to this section. Material properties, time-integration settings, loads, and output options are specified elsewhere in the complete input file and are omitted here. The illustrated body is a unit cube represented by an extruded polygon. The cells intersected by the plane \f$x=0.5\f$ m are refined from the level-0 dimensions of \f$0.25\f$ m to the finest dimensions of \f$0.125\f$ m.

```json
{
  "shape_function": "GIMP",
  "mesh": {
    "origin": [0, 0, 0],
    "cells_dimension": [0.25, 0.25, 0.25],
    "cells_number": [4, 4, 4],
    "refinement": {
      "level": 1,
      "same_level_layers": 0,
      "surface": {
        "points": [[0.5, 0, 0], [0.5, 0, 1]],
        "extrude_direction": "y",
        "extrude_displacement": 1
      }
    }
  },
  "body": [
    {"type": "polygon_2d", "id": 1, "material_id": 1,
     "extrude_direction": "y", "extrude_displacement": 1,
     "points": [[0, 0, 0], [1, 0, 0],
                [1, 0, 1], [0, 0, 1]]}
  ]
}
```

The figure below shows the initial Eulerian mesh and particle distribution for this configuration. The physical domain contains 288 cells and 2,304 material points. The smaller cells and particles occupy the band \f$0.25\leq x\leq0.75\f$ m, since the refinement surface intersects the level-0 cells on both sides of \f$x=0.5\f$ m.

@image html nonuniform-example-discretization.png "Initial discretization of the input example." width=350px
@image latex nonuniform-example-discretization.png "Initial discretization of the input example." width=14cm

Left: exterior edges of the physical Eulerian mesh; additional cells outside the physical domain are not displayed. Right: mesh section at y=0.5 m with particle centers projected onto the x-z plane. Coincident projected particle positions are drawn once. The line with triangular markers identifies the refinement surface, which selects cells for refinement.

Omitting the `refinement` object retains the uniform Eulerian mesh. Refined simulations currently require `GIMP` interpolation. Supported body definitions are `polygon_2d` and explicitly specified particles; the polygon definition must not include a positive `discretization_length`, because particle sizes are obtained from the local cells.

---

## Coupled hydro-mechanical formulation {#sec_hydro_mechanical_coupling}

To model saturated porous media under dynamic and consolidation regimes, MPM-Geomechanics implements a two-phase velocity–velocity (\f$v\text{-}w\f$) formulation in which both the solid skeleton (\f$S\f$) and the pore fluid (\f$F\f$) are represented by a single set of mixture material points carrying separate phase velocities, masses, and stresses.

### Governing balance equations

At each mixture material point \f$p\f$ with porosity \f$n_p\f$, the partial mass densities of the solid and fluid phases are defined as:

\f[
\bar{\rho}_p^S = (1 - n_p)\rho_p^S, \quad \bar{\rho}_p^F = n_p \rho_p^F
\f]

where \f$\rho_p^S\f$ and \f$\rho_p^F\f$ denote the intrinsic densities of the solid grains and pore fluid, respectively. In this formulation, the intrinsic solid grain density \f$\rho_p^S\f$ is kept constant (incompressible grains); skeleton volumetric deformation \f$J = \det(\mathbf{F})\f$ is tracked exclusively through porosity evolution \f$n_p = 1 - (1 - n_{p,0})/J\f$, yielding the exact current mixture volume \f$V_p = m_p^S / \big((1 - n_p)\rho_p^S\big) = J V_{p,0}\f$. Neglecting convective acceleration terms, the discrete nodal momentum balance equations at grid node \f$I\f$ for the solid and fluid phases read:

\f[
\dot{p}_{iI}^S = f_{iI}^{S,\text{int}} + f_{iI}^{S,\text{ext}} + f_{iI}^{\text{drag}}
\f]

\f[
\dot{p}_{iI}^F = f_{iI}^{F,\text{int}} + f_{iI}^{F,\text{ext}} - f_{iI}^{\text{drag}}
\f]

where \f$p_{iI}^\alpha = m_I^\alpha v_{iI}^\alpha\f$ (\f$\alpha \in \{S, F\}\f$) is the nodal momentum, \f$f_{iI}^{\alpha,\text{int}}\f$ and \f$f_{iI}^{\alpha,\text{ext}}\f$ are the internal and external nodal forces (incorporating effective stress \f$\sigma'_{ijp}\f$ and pore pressure \f$p_p^F\f$), and \f$f_{iI}^{\text{drag}}\f$ is the interphase Darcy drag force.

### Interphase Darcy drag force

Assuming laminar seepage governed by Darcy's law, the viscous drag force exerted by the fluid on the solid skeleton at particle \f$p\f$ is proportional to the relative velocity between phases:

\f[
f_{ip}^{\text{drag}} = c_{ip} \left( v_{ip}^F - v_{ip}^S \right)
\f]

with the per-direction Darcy drag conductance coefficient \f$c_{ip}\f$ given by:

\f[
c_{ip} = \frac{m_p^F \, g_{\text{ref}} \, n_p}{k_{ip}^F}
\f]

where \f$m_p^F = \bar{\rho}_p^F V_p\f$ is the fluid mass associated with particle \f$p\f$, \f$g_{\text{ref}}\f$ is the reference gravitational acceleration, and \f$k_{ip}^F\f$ is the hydraulic conductivity along Cartesian direction \f$i \in \{x, y, z\}\f$.

### Local semi-implicit time integration

In a fully explicit scheme (`full_explicit`), evaluating \f$f_{iI}^{\text{drag}}\f$ at time \f$t^n\f$ imposes a severe diffusive stability restriction on the critical time step (\f$\Delta t \propto k^F\f$), making low-permeability or nearly undrained simulations computationally prohibitive.

To remove this time-step bottleneck while keeping the mechanical and acoustic wave integration explicit, MPM-Geomechanics provides a local Implicit–Explicit (IMEX) operator-splitting scheme (`semi_implicit`):

1. **P2G Drag conductance mapping:**
   During the Particle-to-Grid phase, active particle drag conductances are projected onto grid nodes using the shape functions \f$S_{Ip}\f$:
   \f[
   C_{iI} = \sum_p S_{Ip} \, c_{ip}
   \f]

2. **Explicit trial momentum step (predictor):**
   Nodal momenta are first advanced over \f$\Delta t\f$ using only non-stiff internal and external forces, excluding Darcy drag:
   \f[
   \hat{p}_{iI}^S = p_{iI}^{S,n-1/2} + \Delta t \, f_{iI}^{S,\text{trial}}, \quad
   \hat{p}_{iI}^F = p_{iI}^{F,n-1/2} + \Delta t \, f_{iI}^{F,\text{trial}}
   \f]
   where \f$f_{iI}^{\alpha,\text{trial}} = f_{iI}^{\alpha,\text{int}} + f_{iI}^{\alpha,\text{ext}}\f$, yielding trial nodal velocities \f$\hat{v}_{iI}^S = \hat{p}_{iI}^S / m_I^S\f$ and \f$\hat{v}_{iI}^F = \hat{p}_{iI}^F / m_I^F\f$.

3. **Local analytical implicit coupling (corrector):**
   At each active mixture node \f$I\f$ and Cartesian direction \f$i\f$, the implicit momentum exchange with dimensionless impulse weight \f$D_{iI} = \Delta t \, C_{iI}\f$ satisfies:
   \f[
   p_{iI}^{S,n+1/2} = \hat{p}_{iI}^S + \Delta I_{iI}, \quad
   p_{iI}^{F,n+1/2} = \hat{p}_{iI}^F - \Delta I_{iI}, \quad
   \Delta I_{iI} = D_{iI} \left( v_{iI}^{F,n+1/2} - v_{iI}^{S,n+1/2} \right)
   \f]
   Solving this local \f$2 \times 2\f$ linear system in closed form yields the exact conservative interphase impulse according to nodal boundary conditions:
   * *Free solid and fluid DOFs:*
     \f[
     \Delta I_{iI} = \frac{D_{iI} \, m_I^S \, m_I^F}{m_I^S m_I^F + D_{iI} \left( m_I^S + m_I^F \right)} \left( \hat{v}_{iI}^F - \hat{v}_{iI}^S \right)
     \f]
   * *Fixed solid DOF (\f$m_I^S \to \infty\f$):* \f$p_{iI}^{S,n+1/2} = 0\f$ and \f$p_{iI}^{F,n+1/2} = \hat{p}_{iI}^F \, \dfrac{m_I^F}{m_I^F + D_{iI}}\f$.
   * *Fixed fluid DOF (\f$m_I^F \to \infty\f$):* \f$p_{iI}^{S,n+1/2} = \hat{p}_{iI}^S \, \dfrac{m_I^S}{m_I^S + D_{iI}}\f$ and \f$p_{iI}^{F,n+1/2} = 0\f$.
   * *Prescribed seismic base (`Boundary::EARTHQUAKE`):* The solid nodal velocity is prescribed by the seismic velocity \f$v_{iI}^{S,n+1/2} = v_i^{\text{seismic}}\f$, while the free pore fluid is implicitly dragged toward the moving base via:
     \f[
     p_{iI}^{F,n+1/2} = \frac{m_I^F \hat{p}_{iI}^F + D_{iI} m_I^F v_i^{\text{seismic}}}{m_I^F + D_{iI}}
     \f]

4. **Effective force propagation for FLIP / MUSL kinematics:**
   To ensure that particle velocity updates in FLIP and momentum remapping in MUSL incorporate the implicit Darcy drag acceleration, the effective nodal drag force is added back to the total nodal force vectors on unconstrained degrees of freedom:
   \f[
   f_{iI}^{S,\text{tot}} = f_{iI}^{S,\text{trial}} + \frac{p_{iI}^{S,n+1/2} - \hat{p}_{iI}^S}{\Delta t}, \quad
   f_{iI}^{F,\text{tot}} = f_{iI}^{F,\text{trial}} + \frac{p_{iI}^{F,n+1/2} - \hat{p}_{iI}^F}{\Delta t}
   \f]
   Particle velocities are then updated consistently via:
   \f[
   v_{ip}^{\alpha,n+1/2} = v_{ip}^{\alpha,n-1/2} + \Delta t \sum_I S_{Ip} \frac{f_{iI}^{\alpha,\text{tot}}}{m_I^\alpha}
   \f]

This formulation is unconditionally stable with respect to hydraulic conductivity \f$k_{ip}^F\f$, preserves total nodal momentum (\f$p_{iI}^{S,n+1/2} + p_{iI}^{F,n+1/2} = \hat{p}_{iI}^S + \hat{p}_{iI}^F\f$), and smoothly recovers the undrained mixture limit (\f$v_{iI}^{S,n+1/2} = v_{iI}^{F,n+1/2}\f$) as \f$k_{ip}^F \to 0\f$.

### Critical time-step requirement in two-phase media

When two-phase hydro-mechanical coupling is active, the critical time step \f$\Delta t_{cr}\f$ is governed by both acoustic wave propagation in the saturated mixture and, in fully explicit integration, the viscous interphase drag stiffness:

1. **Acoustic CFL limit (\f$\Delta t_{\text{CFL}}\f$):**
   In a saturated porous medium with drained constrained modulus \f$M_s = \rho^S c_s^2 = K_s + \frac{4}{3}G\f$, fluid bulk modulus \f$K^F\f$, and mixture density \f$\rho_{\text{mix}} = (1 - n)\rho^S + n\rho^F\f$, pressure waves propagate at the undrained mixture P-wave speed \f$c_u\f$ and the pure pore-fluid acoustic speed \f$c_f\f$:
   \f[
   c_u = \sqrt{\frac{M_s + K^F / n}{\rho_{\text{mix}}}}, \quad
   c_f = \sqrt{\frac{K^F}{\rho^F}}
   \f]
   The acoustic CFL time-step limit is therefore:
   \f[
   \Delta t_{\text{CFL}} = \frac{l_{\min}^e}{\max \left( c_s, \, c_u, \, c_f \right)}
   \f]
   where \f$l_{\min}^e = \min(\Delta x, \Delta y, \Delta z)\f$ is the minimum cell dimension.

2. **Diffusive Darcy drag limit (\f$\Delta t_{\text{drag}}\f$):**
   In `full_explicit` mode, the explicit drag operator has a stiff relative-velocity eigenvalue \f$\lambda_{\text{drag}} = c_p \left( \frac{1}{m_p^S} + \frac{1}{m_p^F} \right)\f$, requiring \f$\Delta t \, \lambda_{\text{drag}} \le 2\f$:
   \f[
   \Delta t_{\text{drag}} = \frac{2 \, k_{\min}^F}{n \, g_{\text{ref}} \left( 1 + \dfrac{n \, \rho^F}{(1 - n)\rho^S} \right)}
   \f]
   where \f$k_{\min}^F = \min(k_x^F, k_y^F, k_z^F)\f$.

3. **Combined stability criterion:**
   \f[
   \Delta t_{cr} =
   \begin{cases}
   \min \left( \Delta t_{\text{CFL}}, \, \Delta t_{\text{drag}} \right), & \text{in } \texttt{full\_explicit} \text{ mode}, \\
   \Delta t_{\text{CFL}}, & \text{in } \texttt{semi\_implicit} \text{ mode}.
   \end{cases}
   \f]
   When `"time_step": 0` is specified in the input file, **MPM-Geomechanics** automatically assigns \f$\Delta t = \alpha_{\text{CFL}} \, \Delta t_{cr}\f$ using the configured critical time-step multiplier \f$\alpha_{\text{CFL}}\f$.

### Pore-pressure projection smoothing

Equal-order low-order interpolations for solid displacement and pore-fluid pressure in weakly compressible two-phase MPM can exhibit sub-cell spatial pressure oscillations (*checkerboard* modes) near the undrained or incompressible limit. To suppress spurious sub-cell pressure modes without solving a global Poisson equation, **MPM-Geomechanics** provides an optional mass-weighted nodal pore-pressure projection controlled by the blending factor \f$\theta \in [0, 1]\f$ (`pressure_projection_factor`):

1. **P2G Fluid mass-weighted pressure mapping:**
   After updating constitutive particle pore pressures \f$p_p^{F,n+1}\f$, nodal pore pressures \f$p_I^{F,n+1}\f$ are computed at grid nodes with positive fluid mass (\f$m_I^F > 0\f$):
   \f[
   p_I^{F,n+1} = \frac{\sum_p S_{Ip} \, m_p^F \, p_p^{F,n+1}}{m_I^F}
   \f]

2. **G2P Filtered pore-pressure update:**
   Each active fluid-bearing particle updates its pore pressure as a convex combination of its constitutive pressure and the smoothed nodal field:
   \f[
   p_p^{F,n+1} \leftarrow (1 - \theta) \, p_p^{F,n+1} + \theta \sum_I S_{Ip} \, p_I^{F,n+1}
   \f]
   Setting \f$\theta = 0\f$ disables pressure projection (recommended when physical numerical diffusion must be strictly avoided), whereas \f$\theta \in (0, 1]\f$ filters sub-cell acoustic checkerboard modes in nearly incompressible undrained problems.
   
---

# Numerical damping {#sec_numerical_damping}

To dissipate non-physical numerical oscillations or achieve static equilibrium in dynamic simulations, **MPM-Geomechanics** incorporates numerical damping mechanisms (such as local non-viscous damping and kinetic damping) applied directly to the nodal equations of motion.

## Local damping {#mpm_quasi_static}

Local damping is used to obtain a quasi-static solution of the dynamic system by applying a viscous nodal force proportional and opposite to the nodal velocity at each time step:

\f[ f_{iI}^{dnplocal} = -\alpha \left| f_{iI}^{unb} \right| \hat{v}_{iI} \f]

where \f$\alpha\f$ is the local damping factor, \f$\hat{v}_{iI}\f$ is the unit nodal velocity vector, and the unbalanced nodal force is:

\f[ f_{iI}^{unb} = f_{iI}^{int} + f_{iI}^{ext} \f]

The discrete equation of motion with local viscous damping is therefore:

\f[ \dot{p}_{iI} = f_{iI}^{int} + f_{iI}^{ext} + f_{iI}^{dnplocal} \f]

## Kinetic damping with dynamic relaxation {#kinetic_damping}

Kinetic damping is an energy-based dissipation technique used in explicit dynamic MPM simulations to obtain quasi-static equilibrium solutions without introducing artificial viscous damping coefficients.

The total kinetic energy \f$E_k^n\f$ of the discrete system at time step \f$t^n\f$ is computed by summing the contributions of all active material points \f$p\f$:

\f[ E_k^n = \frac{1}{2} \sum_{p \in \Omega_{\text{act}}} m_p \left\| \mathbf{v}_p^n \right\|^2 \f]

where \f$m_p\f$ is the particle mass and \f$\mathbf{v}_p^n = (v_{xp}^n, v_{yp}^n, v_{zp}^n)\f$ is the particle velocity vector at step \f$n\f$.

During the dynamic oscillation of an elastic or elastoplastic body toward static equilibrium, the system passes through its minimum potential energy configuration precisely when the total kinetic energy reaches a local maximum. At each time step, the kinetic energy increment is evaluated as:

\f[ \Delta E_k^n = E_k^n - E_k^{n-1} \f]

A local peak in kinetic energy is detected when the increment becomes negative:

\f[ \Delta E_k^n < 0 \f]

When this condition is triggered, all kinetic energy is instantaneously removed from the system by resetting the velocity of every active material point to zero:

\f[ \mathbf{v}_p^{n} = \mathbf{0} \quad \forall \, p \in \Omega_{\text{act}}, \qquad E_k^n \leftarrow 0 \f]

The simulation then continues from the current deformed configuration and stress state, repeating this peak-detection and velocity-reset cycle until residual kinetic energy peaks become negligible and static equilibrium is achieved.

#### Numerical Implementation Algorithm

Within each time step \f$t^n\f$, the `DynamicRelaxation::setStaticSolution` routine executes the following steps:

1. Compute System Kinetic Energy: Evaluate \f$E_k^n\f$ across all active particles and compute the increment \f$\Delta E_k^n = E_k^n - E_k^{n-1}\f$.
2. Peak Detection: Check whether \f$\Delta E_k^n < 0\f$.
3. Velocity Reset: If a peak is detected:
   * Set \f$\mathbf{v}_p = (0, 0, 0)\f$ for all active particles in parallel (`#pragma omp parallel for`).
   * Reset the current kinetic energy tracker \f$E_k^n = 0\f$.
4. State History Update: Store \f$E_k^{n-1} \leftarrow E_k^n\f$ for the next time step evaluation.

---

# Material contact formulation {#sec_material_contact}

In the Slave-Master contact approach implemented in MPM-Geomechanics, two separate nodal velocity fields are maintained at grid node \f$I\f$: one for the master body (\f$v_{iI}^{M}\f$) and one for the slave body (\f$v_{iI}^{S}\f$).

## Contact detection and real distance correction

Contact between two bodies occurs at grid node \f$I\f$ when:
1. Both bodies map momentum to the same grid node \f$I\f$.
2. Normal relative velocity satisfies \f$(v_{iI}^{M} - v_{iI}^{S}) n_{iI}^{M} > 0\f$.
3. The projected real distance between the closest particles to node \f$I\f$ satisfies:
   \f[D^{MS}_I = -X_I^M \cdot n_I^M - X_I^S \cdot n_I^S \leq \lambda \, d_c\f]
   where \f$d_c\f$ is the grid cell size and \f$\lambda = 0.5\f$ by default (accounting for two particles per cell direction) to prevent spurious early contact.

## Contact forces
The unit normal vector is computed from the nodal mass gradient. To ensure momentum conservation (\f$n^{MS}_{iI} = -n^{SM}_{iI}\f$), either an averaged collinear normal or the master body normal (when \f$M\f$ is stiffer or flat/convex) is selected.

Using a predictor–corrector scheme, each body is first integrated independently. If penetration occurs, sticking contact forces are computed and decomposed into normal (\f$f^{M,nor}_{iI}\f$) and tangential components capped by Coulomb friction:
\f[f^{M,tan,k}_{iI,\text{corr}} = \min \Big( \|f^{M,tan,k}_{iI}\|, \mu \, \| f^{M,nor,k}_{iI}\| \Big) \frac{f^{M,tan,k}_{iI}}{ \|f^{M,tan,k}_{iI}\|}\f]

---

# Prescribed velocity condition {#sec_prescribed_velocity_condition}

## Constant prescribed velocity

The single-phase USL and MUSL solvers support a constant velocity on selected material points. For condition \f$c\f$, the particle set \f$\mathcal{P}_c\f$ is selected once in the reference configuration by a body identifier, an axis-aligned box, or their intersection, including particles on the box boundaries. The selected set of material points remains unchanged throughout the simulation.

Let \f$\mathcal{D}_c\f$ denote the constrained Cartesian components and \f$\bar v_{ci}\f$ their prescribed values. The particle constraint is

\f[
 v_{ip}^{k+1/2}=\bar v_{ci},\qquad
 x_{ip}^{k+1}=x_{ip}^{0}+\bar v_{ci}(t^k+\Delta t),
 \quad p\in\mathcal{P}_c,\ i\in\mathcal{D}_c,
\f]

where \f$x_{ip}^{0}\f$ is the initial position. Components outside \f$\mathcal{D}_c\f$ retain their ordinary dynamic response.

For nodal mass \f$m_I^{b,k}\f$ and momentum \f$p_{iI}^{b,k\pm1/2}\f$, where \f$b\f$ identifies the selected body's nodal field at contact nodes or the shared nodal field elsewhere, the prescribed nodal values are

\f[
 p_{iI}^{b,k\pm1/2}=m_I^{b,k}\bar v_{ci},\qquad
 f_{iI}^{b,\mathrm{tot},k}=0,\quad i\in\mathcal{D}_c.
\f]

Prescribed nodal momenta are imposed after the ordinary momentum boundary conditions, after material-contact correction, and after MUSL remapping. Force components are set to zero after the ordinary force boundary conditions and before nodal momentum integration. Prescribed particle velocities and positions are imposed after the dynamic velocity and position updates. The solver stops with an error if two prescribed-velocity conditions impose different values on the same particle or nodal velocity component, if a condition selects no particles, or if a selected particle moves outside the computational mesh. Time-dependent velocities and two-phase problems are not supported by this implementation.

## Reaction of the prescribed velocity

The exported reaction is the force applied by the velocity restriction to the body. Its opposite is the body's reaction on the external constraint. The reaction combines two discrete corrections. First, the grid contribution balances the total nodal force in each prescribed-velocity direction:

\f[
 r_{iI,c}^{\mathrm{grid},k}=-f_{iI}^{b,\mathrm{tot,pre},k}.
\f]

The superscript "pre" denotes the force after the ordinary force boundary conditions have been applied, but before the prescribed-velocity condition sets its constrained components to zero. Second, let \f$\widetilde v_{ip}^{k+1/2}\f$ denote the particle velocity after the dynamic update and any particle-contact correction, but before the constrained velocity components are set to their prescribed values. The impulse required to enforce those values is

\f[
 \Delta p_{ip,c}^{\mathrm{corr},k+1/2}=m_p(\bar v_{ci}-\widetilde v_{ip}^{k+1/2}).
\f]

To convert this impulse into a force, let \f$\delta t_f^k\f$ denote the interval used by the solver to integrate forces. The staggered initialization uses half a time step for the first integration.

The complementary particle force is then

\f[
 f_{ip,c}^{\mathrm{corr},k}=\frac{\Delta p_{ip,c}^{\mathrm{corr},k+1/2}}{\delta t_f^k}.
\f]

The particle correction forces are distributed to the grid nodes using the GIMP weights \f$S_{Ip}^k\f$ defined in @ref sec_formulation, preserving their total because the weights sum to one for each particle. To avoid double counting when compatible prescribed-velocity conditions overlap, each particle velocity component contributes only to the first applicable condition in input order. The set \f$\mathcal{P}_{ci}^{\mathrm{own}}\f$ contains the particles whose correction in direction \f$i\f$ is counted toward condition \f$c\f$. The exported nodal reaction and its total are then

\f[
 r_{iI,c}^{k}=r_{iI,c}^{\mathrm{grid},k}+
 \sum_{p\in\mathcal{P}_{ci}^{\mathrm{own}}}S_{Ip}^k
 f_{ip,c}^{\mathrm{corr},k},\qquad
 R_{ic}^{k}=\sum_I r_{iI,c}^{k}.
\f]

The reaction contributions are reset at the start of each time step. Imposing prescribed nodal momenta, including after MUSL remapping, adds no separate contribution to the reaction. Forces already canceled by other boundary conditions are excluded.

---

# CASM critical-state constitutive model (Yu, 1998) {#sec_casm_theory}

The **Clay And Sand Model (CASM)** proposed by H. S. Yu (*Int. J. Numer. Anal. Meth. Geomech.*, 22, 621–653, 1998) is a unified critical-state elastoplastic model formulated around the Been–Jefferies state parameter \f$\xi\f$. Internally, compression-positive geomechanics invariants are used: \f$p' = \sigma'_{kk}/3\f$, \f$q = \sqrt{3 J_2}\f$, and stress ratio \f$\eta = q / p'\f$.

### State parameter and yield surface

Measuring the vertical distance between the current state \f$(p', \nu)\f$ and the Critical State Line \f$\nu_{\text{cs}} = \Gamma - \lambda \ln p'\f$ defines the state parameter:
\f[
\xi = \nu + \lambda \ln p' - \Gamma
\f]
Introducing the spacing ratio \f$r > 1\f$ and reference state parameter \f$\xi_R = (\lambda - \kappa)\ln r\f$, along any elastic wall (\f$\nu = \nu_0 - \kappa\ln(p'/p'_0)\f$) the normalized state parameter satisfies \f$\xi/\xi_R = 1 + \ln(p'/p'_0)/\ln r\f$. Substituting into the general stress–state relation \f$(\eta/M)^n = 1 - \xi/\xi_R\f$ yields the CASM yield function:
\f[
f(p', q, p'_0) = \left(\frac{q}{M(\alpha)\,p'}\right)^n + \frac{\ln(p'/p'_0)}{\ln r} = 0
\f]
where \f$M(\alpha)\f$ is interpolated between triaxial compression (\f$M_c\f$) and extension (\f$M_e\f$) via the Lode angle \f$\alpha\f$. Special cases:
* **Critical state:** \f$q = M p'\f$ occurs at \f$p'_{\text{cs}} = p'_0 / r\f$ (\f$\xi = 0\f$).
* **Original Cam-Clay:** Setting \f$n = 1\f$ and \f$r = e \approx 2.7183\f$ recovers the exact Original Cam-Clay yield surface.

### Nonlinear hypoelasticity

\f[
K = \frac{\nu_0}{\kappa}\,p', \qquad G = \frac{3(1 - 2\nu)}{2(1 + \nu)}\,K
\f]
where \f$\nu\f$ is a constant Poisson's ratio.

### Non-associated flow rule (Rowe stress–dilatancy)

CASM adopts a non-associated plastic potential derived by integrating Rowe's stress–dilatancy relation:
\f[
d = \frac{\dot{\varepsilon}_p^p}{\dot{\varepsilon}_q^p} = \frac{9(M - \eta)}{9 + 3M - 2M\eta}
\f]
Because \f$d = 0\f$ at \f$\eta = M\f$, plastic dilation vanishes at the critical state, while allowing realistic peak undrained strength and static liquefaction on the wet side (non-associated softening) as well as peak strength and dilation on the dry side.

### Isotropic volumetric hardening

\f[
\dot{p}'_0 = \frac{\nu_0}{\lambda - \kappa}\,p'_0\,\dot{\varepsilon}_p^p
\f]
The isotropic preconsolidation pressure \f$p'_0\f$ is the sole internal hardening variable and is integrated via exact closed-form isotropic loading for \f$q = 0\f$, a dimensionless \f$3 \times 3\f$ Newton–Raphson return mapping for \f$M_c = M_e\f$ (or \f$8 \times 8\f$ for \f$M_c \ne M_e\f$), and recursive strain-increment bisection when required.