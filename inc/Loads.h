// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#ifndef LOADS_H_
#define LOADS_H_

#include "Body/Body.h"

#include <vector>
#include <array>
#include <map>
using std::vector;

#include "Eigen/Core"
using Eigen::Vector3d;

/// \namespace Loads
/// \brief Operations to manage loads in the MPM model.
namespace Loads {

    /// \struct PrescribedVelocity
    /// \brief Defines a constant prescribed velocity constraint on selected material points.
    ///
    /// The constraint is applied to the components indicated by `constrained`.
    /// Components that are not constrained retain their ordinary dynamic response.
    struct PrescribedVelocity {
        vector<Particle*> particles; //!< Material points on which the constraint is applied.
        Vector3d velocity = Vector3d::Zero(); //!< Prescribed velocity vector (m/s).
        bool constrained[3] = {false, false, false}; //!< Components constrained in the x, y, and z directions, respectively.
        std::map<int, Vector3d> nodalReactionForces; //!< Reaction force of this prescribed velocity condition at each node (N).
    };

    /// \brief Configures prescribed velocity constraints on particles selected from the reference geometry.
    /// \param[in] bodies A list containing pointers to the bodies whose particles are evaluated.
    void setPrescribedVelocity(vector<Body*>& bodies);
   
    /// \brief Gets the configured prescribed velocity constraints.
    /// \return A reference to the list of prescribed velocity constraints.
    /// \note The returned reference remains valid while the internal list is not modified or destroyed.
    vector<PrescribedVelocity>& getPrescribedVelocities();

    /// \brief Resets the nodal reaction forces accumulated for all prescribed velocity constraints.
    /// \note This should be called before accumulating reactions for a new load or time step.
    void resetPrescribedVelocityReactions();

    /// \struct LoadDistributedBox
    /// \brief Structure to define a distributed load in 
    /// particles inside the cuboid defined by point p1 and p2
    struct LoadDistributedBox
    {
        Vector3d pointP1; //!< left lower point of the box
        Vector3d pointP2; //!< right upper point of the box
        Vector3d load; //!< load to be distributed in particles inside the box
        int surfaceAxis = -1; //!< Coordinate axis of the loaded surface, or -1 for the legacy distribution.
        int surfaceSide = 0; //!< Outward direction along surfaceAxis (-1 or +1).
    };

    /// \struct NodalPointLoad
    /// \brief Define a structure to store point loads
    struct NodalPointLoadData
    {
        std::vector<Vector3d> points; //!< Coordinates [px, py, pz]
        std::vector <Vector3d> loads; //!< Load [lx, ly, lz]
        std::vector<int> nodal_ids; //!< nodal id
    };

    /// \struct PressureBox
    /// \brief Structure to represent a box with a pressure.
    /// Pressure in applied to particles inside the cuboid defined by point p1 and p2.
    struct PressureBox
    {
        Vector3d pointP1; //!< left lower point of the box
        Vector3d pointP2; //!< right upper point of the box
        double pressure = 0.0; //!< pressure in particles inside the box
    };

    /// \struct PressureBoundaryForceBox
    /// \brief Structure to represent a boundary force in fluid due the action of the pressure
    struct PressureBoundaryForceBox
    {
        Vector3d pointP1; //!< left lower point of the box
        Vector3d pointP2; //!< right upper point of the box
        Vector3d pressureForce; //!< force due the pressure applied at the boundary
    };

    /// \enum PhreaticSurfaceType
    /// \brief Supported 3D phreatic surface approximations for hydrostatic initial pore pressure.
    enum class PhreaticSurfaceType {
        NONE,      //!< Uniform pressure (legacy behavior)
        PLANE,     //!< 3D plane: z_w(x,y) = z0 + a*(x-x0) + b*(y-y0) (or defined by 3 points)
        QUADRATIC, //!< 3D quadratic/parabolic surface: c0 + cx*x + cy*y + cxx*x^2 + cxy*x*y + cyy*y^2
        RBF        //!< 3D Thin-Plate Spline (RBF) interpolation over scattered control points
    };

    /// \struct PhreaticSurface
    /// \brief Stores parameters and fitted weights for a 3D phreatic surface z_w(x, y).
    struct PhreaticSurface
    {
        PhreaticSurfaceType type = PhreaticSurfaceType::NONE; //!< Surface approximation type
        Vector3d referencePoint = Vector3d::Zero(); //!< Reference point / centering origin (x0, y0, z0)
        double coordScale = 1.0; //!< Horizontal coordinate scale factor for numerical conditioning
        double slopeX = 0.0; //!< Plane slope dz/dx
        double slopeY = 0.0; //!< Plane slope dz/dy
        std::array<double, 6> quadraticCoeffs = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}; //!< [c0, cx, cy, cxx, cxy, cyy]
        std::vector<Vector3d> controlPoints; //!< 3D control points (x, y, z_w) used for fitting
        std::vector<double> rbfWeights; //!< Fitted Thin-Plate Spline kernel weights
        std::array<double, 3> rbfPoly = {0.0, 0.0, 0.0}; //!< Affine tail [a0, ax, ay] for TPS
        double smoothing = 0.0; //!< Optional diagonal regularization (>= 0) for TPS fitting
        bool fitted = false; //!< True once surface coefficients/weights are ready to evaluate
    };

    /// \struct PressureMaterial
    /// \brief Structure to represent initial pore pressure applied to a material id.
    /// Supports both legacy uniform pressure and hydrostatic pressure from a 3D phreatic surface.
    struct PressureMaterial
    {
        int materialId = 0; //!< material id
        double pressure = 0.0; //!< uniform pressure (legacy mode)
        bool usePhreaticSurface = false; //!< true to compute hydrostatic pressure from phreaticSurface
        double fluidDensity = -1.0; //!< Optional fluid density override (kg/m^3); < 0 uses material density
        double gravity = -1.0; //!< Optional gravity magnitude override (m/s^2); < 0 uses model gravity
        PhreaticSurface phreaticSurface; //!< 3D phreatic surface definition
    };

    /// \brief Fits/validates the parameters of a 3D phreatic surface definition.
    /// \param[in,out] surface Phreatic surface configuration to validate and fit.
    /// \return True if the surface was successfully prepared for evaluation.
    bool fitPhreaticSurface(PhreaticSurface& surface);

    /// \brief Evaluates the phreatic surface elevation z_w(x, y).
    /// \param[in] surface Fitted phreatic surface.
    /// \param[in] x X-coordinate.
    /// \param[in] y Y-coordinate.
    /// \return Phreatic water table elevation z_w(x, y).
    double evaluatePhreaticElevation(const PhreaticSurface& surface, double x, double y);

    /// \brief Computes hydrostatic pore pressure (compression positive, clamped >= 0 above water table).
    /// \param[in] surface Fitted phreatic surface.
    /// \param[in] position 3D particle position (x, y, z).
    /// \param[in] fluidDensity Fluid density rho_f (kg/m^3).
    /// \param[in] gravityMagnitude Gravity magnitude g (m/s^2).
    /// \return Hydrostatic pore pressure p = max(0, rho_f * g * (z_w(x,y) - z)).
    double computeHydrostaticPressure(const PhreaticSurface& surface,
                                      const Vector3d& position,
                                      double fluidDensity,
                                      double gravityMagnitude);

    /// \struct PrescribedPorePressure
    /// \brief Structure to represent a particle with a pressure.
    /// Pressure is applied to particles with the specified index.
    struct PrescribedPorePressure{

        int bodyIndex = 0; //!< body index in body vector
        int particleIndex = 0; //!< particle index in particle vector
        double pressure = 0.0; //!< pressure to be applied to the particle

        /// \fn PrescribedPorePressure
        /// \brief Structure constructor
        /// \param[in] body_index Body index
        /// \param[in] particle_index Particle index
        /// \param[in] pressure_value Pressure value
        PrescribedPorePressure(int body_index, int particle_index, double pressure_value) {
            
            bodyIndex=body_index;
            particleIndex=particle_index;
            pressure=pressure_value;
        }
    };

    /// \brief Configures the gravity load in particles
	/// \param[in] bodies A list containing Body pointers 
	void setGravity(vector<Body*>& bodies);
    
    /// \brief Configures distributed loads on particles inside specified boxes.
    /// \param[in] bodies Bodies whose particles are evaluated.
    /// \param[in] loads Distributed loads and their associated box regions.
    /// \param[in] refinedMesh Whether the mesh is refined.
    void setLoadDistributedBox(vector<Body*>& bodies, vector<Loads::LoadDistributedBox> loads, bool refinedMesh);

    /// \brief Configure prescribed pore pressure in particles inside of a box
    /// \param[in] bodies A list containing Body pointers 
    /// \param[in] pressures A list containing pressures to be applied
    void setPrescribedPorePressureBox(vector<Body*>& bodies, vector<Loads::PressureBox> pressures);

    /// \brief Configure initial pore pressure in particles inside of a box
    /// \param[in] bodies A list containing Body pointers 
    /// \param[in] pressures A list containing pressures to be applied
    void setInitialPorePressureBox(vector<Body*>& bodies, vector<Loads::PressureBox> pressures);

    /// \brief Configure initial pore pressure in particles by material id
    /// \param[in] bodies A list containing Body pointers 
    /// \param[in] pressures A list containing material id to be applied the pressure
    void setInitialPorePressureMaterial(vector<Body*>& bodies, vector<Loads::PressureMaterial> pressures);

    /// \brief Set prescribed pore pressure in particles
    /// \param[in] bodies A list containing Body pointers 
    void updatePrescribedPorePressure(vector<Body*>* bodies);
    
    /// \brief Set external boundary force in fluid phase due the prescribed pore pressure in particles
    ///
    /// \f$ f_{i}^{w,ext,\Gamma} = \int t(x_i)^\Gamma \Delta A \f$
    /// \param[in] bodies A list containing Body pointers
    /// \param[in] loads A list of pressure force boxes
    void setPrescribedPorePressureBoundaryForceBox(vector<Body*>& bodies, vector<Loads::PressureBoundaryForceBox> loads);

    /// \brief Set initial velocity in bodies
    /// \param[in] bodies A list containing Body pointers
    void setInitialVelocity(vector<Body*>& bodies);

    /// \brief configure nodeid-point-load data for nodal force application
    /// \param [in] mesh mesh pointer
    void configureNodalPointLoads(Mesh* mesh);

    /// \brief Get (node-id load) vector for set nodal point load. 
    NodalPointLoadData& getNodalPointList();
};

#endif /* LOADS_H_ */
