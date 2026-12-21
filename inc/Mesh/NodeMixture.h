// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#ifndef INC_MESH_NODEMIXTURE_H_
#define INC_MESH_NODEMIXTURE_H_

#include <Mesh/Node.h>
#include "Eigen/Core"

/// \class NodeMixture
/// \brief Represents a mesh node for calculations using the mixture theory
class NodeMixture: public Node {

public:

    /// \brief Default constructor
	NodeMixture();

    /// \brief Default destructor
	virtual ~NodeMixture();

    /// \brief Delete all values stored in node
    virtual void resetValues();

    /// \brief Add fluid mass increment to the nodal mass
    /// \param[in] fluid_mass_increment Nodal mass increment 
    virtual inline void addMassFluid(double fluid_mass_increment) { this->massFluid+=fluid_mass_increment; }

    /// \brief Add fluid momentum increment to the nodal momentum of fluid
    /// \param[in] fluid_momentum_increment Vector containing the nodal momentum increment of fluid
    virtual inline void addMomentumFluid(const Vector3d& fluid_momentum_increment) { this->momentumFluid+=fluid_momentum_increment; }

    /// \brief Add a internal force increment of fluid to the nodal internal force
    /// \param[in] internal_force_fluid_increment Vector containing nodal internal force increment of fluid
    virtual inline void addInternalForceFluid(const Vector3d& internal_force_fluid_increment) { this->internalForceFluid+=internal_force_fluid_increment; }

    /// \brief Add a external force of fluid increment to the nodal external force
    /// \param[in] external_force_fluid_increment Vector containing nodal external force increment 
    virtual inline void addExternalForceFluid(const Vector3d& external_force_fluid_increment) { this->externalForceFluid+=external_force_fluid_increment; }

    /// \brief Configure the nodal momentum of fluid phase
    /// \param[in] nodal_momentum_fluid Vector containing the nodal momentum of fluid phase
    virtual inline void setMomentumFluid(const Vector3d& nodal_momentum_fluid) { this->momentumFluid=nodal_momentum_fluid; }

    /// \brief Return the nodal momentum of fluid phase
    /// \return Vector containing the nodal momentum of fluid phase
    virtual inline const Vector3d* getMomentumFluid() const { return &(this->momentumFluid); }

    /// \brief Calculate the total nodal force
    virtual void updateTotalForce();

    /// \brief Calculate the damping nodal force
    virtual void updateDampingForce();

    /// \brief Configure the total nodal force in fluid phase
    /// \param[in] total_nodal_force_fluid Vector containing the total
    /// nodal force in fluid phase
    virtual inline void setTotalForceFluid(const Vector3d& total_nodal_force_fluid) { this->totalForceFluid=total_nodal_force_fluid; }

    /// \brief Return the nodal total force of fluid phase
    /// \return Vector containing the nodal total force of fluid phase
    virtual inline const Vector3d* getTotalForceFluid() const { return &(this->totalForceFluid); }

    /// \brief Return the nodal mass of fluid phase
    /// \return Nodal mass of fluid phase
    virtual inline double getMassFluid() const { return massFluid; }

    /// \brief Update nodal velocity of mixture
    ///
    virtual void updateVelocity() override;

    /// \brief Return the nodal velocity of fluid phase
    /// \return Vector containing the nodal velocity of fluid phase
    virtual inline const Vector3d* getVelocityFluid() const { return &(this->velocityFluid); }
    
    /// \brief Accumulates particle drag conductance onto a grid node component during P2G mapping.
    /// \param[in] axis Cartesian component index to accumulate the drag conductance into.
    /// \param[in] value Weighted particle drag conductance component \f$S_{Ip}c_{ip}\f$.
    void addDragCoefficient(int axis, double value) {
        #ifdef _OPENMP
        #pragma omp atomic
        #endif
        this->dragCoefficient[axis] += value;
    }
    
    /// \brief Returns the accumulated nodal drag conductance vector.
    /// \return Nodal drag conductance \f$\mathbf{C}_I\f$ in \f$[\mathrm{kg/s}]\f$.
    const Vector3d& getDragCoefficient() const { return this->dragCoefficient; }
    
    /// \brief Integrates nodal momenta of solid and fluid phases according to the active coupling scheme.
    /// \param[in] dt Time-step increment \f$\Delta t\f$ (or \f$\Delta t / 2\f$ on the first step).
    void integrateMomentum(double dt) override;

    /// \brief Advances solid and fluid momenta using a local analytical implicit Darcy drag scheme.
    /// First integrates trial momenta explicitly without drag forces, then solves the local
    /// \f$2 \times 2\f$ implicit momentum exchange per Cartesian direction \f$i \in \{x,y,z\}\f$:
    /// \f[ \Delta I_{iI} = \frac{D_{iI} m_I^S m_I^F}{m_I^S m_I^F + D_{iI}(m_I^S + m_I^F)} \left(\hat{v}_{iI}^F - \hat{v}_{iI}^S\right), \quad D_{iI} = \Delta t \, C_{iI} \f] 
    /// removing the explicit time-step stability limit associated with low hydraulic conductivity.
    /// \param[in] dt Time-step increment \f$\Delta t\f$ (or \f$\Delta t / 2\f$ on the first step).
    void integrateMomentumSemiImplicit(double dt);

    /// \brief Accumulates a mass-weighted fluid pressure contribution onto the node.
    /// \param[in] val Pressure contribution weighted by the corresponding nodal fluid mass.
    inline void addWeightedPressureFluid(double val) {
#ifdef _OPENMP
        #pragma omp atomic update
#endif
        weightedPressureFluid += val;
    }

    /// \brief Return the mass-weighted nodal pressure of the fluid phase.
    /// \return Fluid pressure at the node, or 0.0 when the fluid mass is zero.
    inline double getPressureFluid() const {
        return (massFluid > 0.0) ? (weightedPressureFluid / massFluid) : 0.0;
    }
    
    /// \brief Resets all fluid-phase boundary conditions on the node to FREE.
    void resetFluidBoundaryConditions();

    /// \brief Registers a fluid-phase boundary condition along a Cartesian axis.
    /// \param[in] axis Cartesian axis index (0 = x, 1 = y, 2 = z).
    /// \param[in] type Boundary condition type for the fluid phase.
    void setFluidBoundaryCondition(int axis, Boundary::BoundaryType type);

    /// \brief Checks if the fluid degree of freedom is kinematically constrained along an axis.
    /// \param[in] axis Cartesian axis index (0 = x, 1 = y, 2 = z).
    inline bool isFixedFluid(int axis) const { return this->fixedFluidDof[axis]; }

    /// \brief Return a reference to the accumulated mass-weighted fluid pressure.
    /// \return Reference to the weighted fluid-pressure accumulator.
    double& getWeightedPressureFluidRef() { return this->weightedPressureFluid; }
    
    /// \brief Returns the active fluid boundary type along a Cartesian axis.
    /// \param[in] axis Cartesian axis index (0 = x, 1 = y, 2 = z).
    inline Boundary::BoundaryType getFluidBoundaryType(int axis) const { return this->fluidBoundaryType[axis]; }

    /// \brief Return a reference to the x-component of the nodal drag conductance.
    /// \return Reference to \f$C_{xI}\f$ in \f$[\mathrm{kg/s}]\f$.
    double& getDragCoefficientXRef() { return this->dragCoefficient.x(); }

    /// \brief Return a reference to the y-component of the nodal drag conductance.
    /// \return Reference to \f$C_{yI}\f$ in \f$[\mathrm{kg/s}]\f$.
    double& getDragCoefficientYRef() { return this->dragCoefficient.y(); }

    /// \brief Return a reference to the z-component of the nodal drag conductance.
    /// \return Reference to \f$C_{zI}\f$ in \f$[\mathrm{kg/s}]\f$.
    double& getDragCoefficientZRef() { return this->dragCoefficient.z(); }

private:
    /// \brief Per-axis fluid boundary type
    std::array<Boundary::BoundaryType, 3> fluidBoundaryType = { Boundary::FREE, Boundary::FREE, Boundary::FREE };
    /// \brief Per-axis fluid kinematic constraint flag
    std::array<bool, 3> fixedFluidDof = { false, false, false };
    /// \brief Nodal mass of fluid: \f$m_I^{f}\f$.
    double massFluid{0.0};
    /// \brief Nodal momentum of fluid: \f$p_{iI}^{f}\f$.
    Vector3d momentumFluid{Vector3d::Zero()};
    /// \brief Nodal velocity of fluid: \f$v_{iI}^{f}\f$.
    Vector3d velocityFluid{Vector3d::Zero()};
    /// \brief Nodal external force of fluid: \f$f_{iI}^{ext,f}\f$.
    Vector3d externalForceFluid{Vector3d::Zero()};
    /// \brief Nodal internal force of fluid: \f$f_{iI}^{int,f}\f$.
    Vector3d internalForceFluid{Vector3d::Zero()};
    /// \brief Nodal damping force of fluid: \f$f_{iI}^{dmp,f}\f$.
    Vector3d dampingForceFluid{Vector3d::Zero()};
    /// \brief Nodal total force of fluid: \f$f_{iI}^{f}\f$.
    Vector3d totalForceFluid{Vector3d::Zero()};
    /// \brief Nodal Darcy drag conductance: \f$C_{iI} = \sum_p S_{Ip} c_{ip}\f$ in \f$[\mathrm{kg/s}]\f$.
    Vector3d dragCoefficient{Vector3d::Zero()};
    /// \brief Accumulated weighted fluid pressure at the node.
    double weightedPressureFluid = 0.0;
};

inline NodeMixture::NodeMixture() = default;

inline void NodeMixture::resetValues()
{
    Node::resetValues();
    this->massFluid = 0.0;
    this->momentumFluid.setZero();
    this->velocityFluid.setZero();
    this->externalForceFluid.setZero();
    this->internalForceFluid.setZero();
    this->dampingForceFluid.setZero();
    this->totalForceFluid.setZero();
    this->dragCoefficient.setZero();
    this->weightedPressureFluid = 0.0;
}

#endif /* INC_MESH_NODEMIXTURE_H_ */