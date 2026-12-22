// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#ifndef NODE_H_
#define NODE_H_

#include <array>
#include "Boundary.h"

#include "Eigen/Core"
using Eigen::Vector3d;

/// \class Node
/// \brief Represents a mesh node
class Node {

public:
	
	/// \brief Default destructor
	///
	virtual ~Node();
	
	/// \brief Default constructor
	///
	Node();

	/// \brief Configure node identification
	/// \param[in] node_id Node identification
	inline void setId(int node_id) { this->id=node_id; }
	
	/// \brief Configure the active state on the node
	/// \param[in] node_activate Node active value
	inline void setActive(bool node_activate) { this->active=node_activate; }
	
	/// \brief Configure the nodal coordinates
	/// \param[in] nodal_coordinates Vector containing the nodal coordinates
	inline void setCoordinates(const Vector3d& nodal_coordinates) { this->coordinates=nodal_coordinates; }
	
	/// \brief Configure the nodal velocity
	/// \param[in] nodal_velocity Vector containing the nodal velocity
	inline void setVelocity(const Vector3d& nodal_velocity) { this->velocity=nodal_velocity; }
	
	/// \brief Configure the nodal momentum
	/// \param[in] nodal_momentum Vector containing the nodal momentum
	inline void setMomentum(const Vector3d& nodal_momentum) { this->momentum=nodal_momentum; }
	
	/// \brief Configure the nodal momentum of fluid phase
	/// \param[in] nodal_momentum_fluid Vector containing the nodal momentum of fluid phase
	virtual inline void setMomentumFluid(const Vector3d& nodal_momentum_fluid) 
	{ 
		(void)nodal_momentum_fluid;
		return;
	}

	/// \brief Configure the total nodal force
	/// \param[in] total_nodal_force Vector containing the total
	/// nodal force
	inline void setTotalForce(const Vector3d& total_nodal_force) { this->totalForce=total_nodal_force; }

	/// \brief Configure the total nodal force in fluid phase
	/// \param[in] total_nodal_force_fluid Vector containing the total
	/// nodal force in fluid phase
	virtual inline void setTotalForceFluid(const Vector3d& total_nodal_force_fluid) 
	{ 
		(void)total_nodal_force_fluid;
		return;
	}

	/// \brief Return the nodal identification
	/// \return Nodal identification 
	inline int getId() const { return this->id; }
	
	/// \brief Return the activate state of the node
	/// \return Nodal activate state
	inline bool getActive() const { return this->active; }
	
	/// \brief Return the nodal mass
	/// \return Nodal mass
	inline double getMass() const { return this->mass; }
	
	/// \brief Return the nodal mass of fluid phase
	/// \return Nodal mass of fluid phase
	virtual inline double getMassFluid() const { return 0.0; }

	/// \brief Return the nodal coordinates
	/// \return Vector containing the nodal
	/// coordinates
	inline const Vector3d& getCoordinates() const { return this->coordinates; }
	
	/// \brief Return the nodal momentum
	/// \return Vector containing the nodal momentum
	inline const Vector3d& getMomentum() const { return this->momentum; }
	
	/// \brief Return a reference of momentum for atomic calculation
	inline Vector3d& getMomentumRef() { return this->momentum; }

	/// \brief Return the nodal momentum of fluid phase
	/// \return Vector containing the nodal momentum of fluid phase
	virtual inline const Vector3d* getMomentumFluid() const { return NULL; }
	
	/// \brief Return the nodal internal force
	/// \return Vector containing the nodal internal force
	inline const Vector3d& getInternalForce() const { return this->internalForce; }
	
	/// \brief Return a reference of internal force for atomic calculation
	inline Vector3d& getInternalForceRef() { return this->internalForce; }
		
	/// \brief Return the nodal external force
	/// \return Vector containing the nodal external force
	inline const Vector3d& getExternalForce() const { return this->externalForce; }
	
	/// \brief Return a reference of external force for atomic calculation
	inline Vector3d& getExternalForceRef() { return this->externalForce; }

	/// \brief Return the nodal total force
	/// \return Vector containing the nodal total force
	inline const Vector3d& getTotalForce() const { return this->totalForce; }
		
	/// \brief Return the nodal total force of fluid phase
	/// \return Vector containing the nodal total force of fluid phase
	virtual inline const Vector3d* getTotalForceFluid() const { return NULL; }

	/// \brief Return the nodal velocity
	/// \return Vector containing the nodal velocity
	inline const Vector3d& getVelocity() const { return this->velocity; }

	/// \brief Return the nodal velocity of fluid phase
	/// \return Vector containing the nodal velocity of fluid phase
	virtual inline const Vector3d* getVelocityFluid() const { return NULL; }

	/// \brief Add a mass increment to the nodal mass
	/// \param[in] mass_increment Nodal mass increment 
	inline void addMass(double mass_increment) { this->mass+=mass_increment; }

	/// \brief Get a reference of the mass
	inline double& getMassRef() { return this->mass; }

	/// \brief Add a density increment to the nodal density level set
	/// \param[in] density_increment Nodal density increment
	inline void addDensityLevelSet(double density_increment) { this->densityLevelSet+=density_increment; }

	/// \brief Get a reference of the density level set
	/// \return Reference of the density level set
	inline double& getDensityLevelSetRef(){ return this->densityLevelSet; }

	/// \brief Add fluid mass increment to the nodal mass
	/// \param[in] fluid_mass_increment Nodal mass increment 
	virtual inline void addMassFluid(double fluid_mass_increment)
	{ 
		(void)fluid_mass_increment;
		return;
	}
	/// \brief Add a momentum increment to the nodal momentum
	/// \param[in] momentum_increment Vector containing the nodal momentum increment 
	inline void addMomentum(const Vector3d& momentum_increment) { this->momentum+=momentum_increment; }

	/// \brief Add fluid momentum increment to the nodal momentum of fluid
	/// \param[in] fluid_momentum_increment Vector containing the nodal momentum increment of fluid
	virtual inline void addMomentumFluid(const Vector3d& fluid_momentum_increment) 
	{ 
		(void)fluid_momentum_increment;
		return;
	}
		
	/// \brief Add a internal force increment to the nodal internal force
	/// \param[in] internal_force_increment Vector containing nodal internal force increment 
	inline void addInternalForce(const Vector3d& internal_force_increment) { this->internalForce+=internal_force_increment; }
	
	/// \brief Add a internal force increment of fluid to the nodal internal force
	/// \param[in] internal_force_fluid_increment Vector containing nodal internal force increment of fluid
	virtual inline void addInternalForceFluid(const Vector3d& internal_force_fluid_increment) { 
		(void)internal_force_fluid_increment;
		return;
	}
		
	/// \brief Add a external force increment to the nodal external force
	/// \param[in] external_force_increment Vector containing nodal external force increment 
	inline void addExternalForce(const Vector3d& external_force_increment) { this->externalForce+=external_force_increment; }

	/// \brief Add a external force of fluid increment to the nodal external force
	/// \param[in] external_force_fluid_increment Vector containing nodal external force increment 
	virtual inline void addExternalForceFluid(const Vector3d& external_force_fluid_increment) {
		(void)external_force_fluid_increment;
		return; 
	}
	
	/// \brief Delete all values stored in node
	///
	virtual void resetValues();

	/// \brief Calculate the total nodal force
	///
	virtual inline void updateTotalForce() { this->totalForce = this->internalForce + this->externalForce + this->dampingForce; }

	/// \brief Calculate the damping nodal force
	///
	virtual void updateDampingForce();

	/// \brief Update nodal velocity
	///
	virtual inline void updateVelocity(){ this->velocity = this->momentum / this->mass; }

	/// brief Integrate momentum
	/// \param[in] dt Time step
	virtual inline void integrateMomentum(double dt) { this->momentum +=  this->totalForce*dt; }

	/// \brief Set the distance level set function value of the node
	/// \param[in] distance Distance level set function value of the node
	void setDistanceLevelSet(double distance) { this->distanceLevelSet = distance; }

	/// \brief Get the distance level set function value of the node
	double getDistanceLevelSet() { return this->distanceLevelSet; }

	/// \brief Get the density level set function value of the node
	///
	double getDensityLevelSet() { return this->densityLevelSet; }

	/// \brief Set the nodal volume
	/// \param[in] volume Nodal volume
	void setVolume(double volume) { this->volume = volume; }

	/// \brief Get the nodal volume
	double getVolume() { return this->volume; }

	/// \brief Resets all mechanical boundary conditions on the node to FREE.
    void resetBoundaryConditions();

    /// \brief Registers a mechanical boundary condition along a Cartesian axis.
    /// \param[in] axis Cartesian axis index (0 = x, 1 = y, 2 = z).
    /// \param[in] type Boundary condition type to apply.
    void setBoundaryCondition(int axis, Boundary::BoundaryType type);

    /// \brief Checks if the solid degree of freedom is kinematically fixed (FIXED or SLIDING) along an axis.
    /// \param[in] axis Cartesian axis index (0 = x, 1 = y, 2 = z).
    /// \return True if displacement/velocity is constrained along \p axis.
    inline bool isFixed(int axis) const { return this->fixedDof[axis]; }

    /// \brief Checks if an absorbing boundary condition is active along an axis.
    /// \param[in] axis Cartesian axis index (0 = x, 1 = y, 2 = z).
    inline bool isAbsorbing(int axis) const { return this->boundaryType[axis] == Boundary::ABSORBING; }

    /// \brief Checks if a seismic (earthquake) boundary condition is active along an axis.
    /// \param[in] axis Cartesian axis index (0 = x, 1 = y, 2 = z).
    inline bool isEarthquake(int axis) const { return this->boundaryType[axis] == Boundary::EARTHQUAKE; }

    /// \brief Returns the active mechanical boundary type along a Cartesian axis.
    /// \param[in] axis Cartesian axis index (0 = x, 1 = y, 2 = z).
    inline Boundary::BoundaryType getBoundaryType(int axis) const { return this->boundaryType[axis]; }

    /// \brief Returns true if at least one Cartesian axis has a non-FREE boundary condition.
    inline bool hasBoundaryCondition() const {
        return boundaryType[0] != Boundary::FREE ||
               boundaryType[1] != Boundary::FREE ||
               boundaryType[2] != Boundary::FREE;
    }


	/// \brief Create a data structure for contact nodes
	struct ContactNodeData
	{
		int contactId = -1; //!< contact node identification
		int nodeId = -1; //!< mesh node identification

		int bodyMasterId = -1; 	//!< master body id
		int bodySlaveId = -1; //!< slave body id

		bool hasContact = true; //!< does the contact node have contact?

		double massMaster = 0.0; //!< nodal mass of master body: \f$m_{I}^M\f$
		double massSlave = 0.0; //!< nodal mass of slave body: \f$m_{I}^S\f$

		double closestParticleDistanceMaster = 999.0; //!< closest master body particle distance to the contact node \f$X_I ^ M \cdot n_I ^ M\f$
		double closestParticleDistanceSlave = 999.0;  //!< closest slave body particle distance to the contact node\f$X_I ^ S \cdot n_I ^ S\f$

		double closestParticleSizeMaster = 0.0; //!< Size projected onto the contact normal
		double closestParticleSizeSlave = 0.0; //!< Size projected onto the contact normal

		Vector3d momentumMaster = Vector3d::Zero(); //!< nodal momentum of master body: \f$p_{iI}^M\f$
		Vector3d momentumSlave = Vector3d::Zero(); //!< nodal momentum of slave body: \f$p_{iI}^S\f$

		Vector3d velocityMaster = Vector3d::Zero(); //!< nodal velocity of master body: \f$v_{iI}^M\f$
		Vector3d velocitySlave = Vector3d::Zero(); //!< nodal velocity of slave body: \f$v_{iI}^S\f$

		Vector3d internalForceMaster = Vector3d::Zero(); //!< internal force of master body: \f$f_{iI}^{int,M}\f$
		Vector3d internalForceSlave = Vector3d::Zero(); //!< internal force of slave body: \f$f_{iI}^{int,S}\f$

		Vector3d externalForceMaster = Vector3d::Zero(); //!< external force of master body: \f$f_{iI}^{ext,M}\f$
		Vector3d externalForceSlave = Vector3d::Zero(); //!< external force of slave body: \f$f_{iI}^{ext,S}\f$

		Vector3d dampingForceMaster = Vector3d::Zero(); //!< damping force of master body: \f$f_{iI}^{dmp,M}\f$
		Vector3d dampingForceSlave = Vector3d::Zero(); //!< damping force of slave body: \f$f_{iI}^{dmp,S}\f$

		Vector3d totalForceMaster = Vector3d::Zero(); //!< total force of master body: \f$f_{iI}^{M}\f$
		Vector3d totalForceSlave = Vector3d::Zero(); //!< total force of slave body: \f$f_{iI}^{S}\f$

		Vector3d contactForce = Vector3d::Zero(); //!< contact force at the contact node: \f$f_{iI}^{c}\f$
		Vector3d normalContactForce = Vector3d::Zero(); //!< normal contact force at the contact node: \f$f_{iI}^{c,n}\f$
		Vector3d tangentialContactForce = Vector3d::Zero(); //!< tangential contact force at the contact node: \f$f_{iI}^{c,t}\f$

		Vector3d normalMaster = Vector3d::Zero(); //!< normal vector at the contact node of the master body: \f$n_{iI}^M\f$
		Vector3d normalSlave = Vector3d::Zero(); //!< normal vector at the contact node of the slave body: \f$n_{iI}^S\f$

		Vector3d normal = Vector3d::Zero(); //!< contact normal vector at the contact node: \f$n_{iI}\f$

		ContactNodeData() = default;
	};

	protected:

	bool active; //!< is active node

	int id; //!< nodal identification

	double mass; //!< nodal mass: \f$m_{I}\f$, or solid mass in two-phase calculations: \f$m_{I}^{s}\f$
	double volume; //!< nodal volume: \f$V_{I}\f$ 
	double distanceLevelSet; //!< distance level set function value of the node: \f$ d_{I}=(X_I-X_i)e_n \f$
	double densityLevelSet; //!< density level set function value of the node: \f$ \rho_{I} = \sum_p V_p N_{Ip} / V_I \f$

	Vector3d coordinates; //!< nodal coordinates: \f$x_{iI}\f$
	Vector3d momentum; //!< nodal momentum: \f$p_{iI}\f$, or momentum in solid in two-phase calculations: \f$p_{iI}^{s}\f$
	Vector3d velocity; //!< nodal velocity: \f$v_{iI}\f$, or velocity in solid in two-phase calculations: \f$v_{iI}^{s}\f$
	Vector3d externalForce; //!< nodal external force: \f$f_{iI}^{ext}\f$, or external force in solid in two-phase calculations: \f$f_{iI}^{ext,s}\f$
	Vector3d internalForce; //!< nodal internal force: \f$f_{iI}^{int}\f$, or internal force in solid in two-phase calculations: \f$f_{iI}^{int,s}\f$
	Vector3d dampingForce; //!< nodal damping force: \f$f_{iI}^{dmp}\f$, or damping force in solid in two-phase calculations: \f$f_{iI}^{dmp,s}\f$
	Vector3d totalForce; //!< nodal total force: \f$f_{iI}\f$, or total force in solid in two-phase calculations: \f$f_{iI}^{s}\f$
	
	std::array<Boundary::BoundaryType, 3> boundaryType = { Boundary::FREE, Boundary::FREE, Boundary::FREE }; //!< Per-axis mechanical boundary type
	std::array<bool, 3> fixedDof = { false, false, false }; //!< Per-axis kinematic constraint flag
};

inline Node::Node() {

    active=false;
    id=0;
    mass=0.0;
	volume=0.0;
	distanceLevelSet=0.0;
	densityLevelSet=0.0;
    coordinates.setZero();
    momentum.setZero();
    velocity.setZero();
    externalForce.setZero();
    internalForce.setZero();
    totalForce.setZero();
    dampingForce.setZero();
}

inline void Node::resetValues()
{
    active=false;
    mass=0.0;
    momentum.setZero();
    externalForce.setZero();
    internalForce.setZero();
	densityLevelSet=0.0;
}

inline Node::~Node() { }

#endif /* NODE_H_ */
