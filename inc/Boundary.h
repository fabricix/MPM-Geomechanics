// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#ifndef BOUNDARY_H_
#define BOUNDARY_H_

#include <vector>
using std::vector;

/**
 * \class Boundary
 * \brief Mesh boundary planes and nodal restriction definitions.
 *
 * Stores the node indices lying on each of the six bounding planes of the
 * background grid (X0–Xn, Y0–Yn, Z0–Zn) along with the mechanical (solid) and
 * hydraulic (fluid) boundary restriction types assigned to each plane.
 * sliding boundary condition is chosen, by default, for all planes.
 */
class Boundary {

public:

	/// \enum BoundaryType
	/// \brief Determines the type of restrictions to be imposed to the mesh.
	enum BoundaryType{FREE, ABSORBING, SLIDING, EARTHQUAKE, FIXED};

	/// \enum BoundaryPlane
	/// \brief Planes at the mesh boundary
	enum BoundaryPlane{ X0, Y0, Z0, Xn, Yn, Zn };

	/// \struct planeBoundary
	/// \brief Represents the nodes and the type of restrictions
	struct planeBoundary
	{
		BoundaryType restriction; //!< type of restrictions to be applied to the solid phase
		BoundaryType restrictionFluid; //!< type of restrictions to be applied to the fluid phase
		vector<int> nodes; //!< nodes in plane
		
		planeBoundary() : restriction(BoundaryType::FIXED), restrictionFluid(BoundaryType::FIXED) {}
	};

	/// \brief Default constructor
	///
	Boundary();

	/// \brief Default destructor
	///
	virtual ~Boundary();

	// -------------------------------------------------------------------------
	// Legacy plane struct getters (kept for backward compatibility)
	// -------------------------------------------------------------------------

	inline const planeBoundary* getPlaneX0() const { return &(this->planeX0); }
	inline const planeBoundary* getPlaneY0() const { return &(this->planeY0); }
	inline const planeBoundary* getPlaneZ0() const { return &(this->planeZ0); }
	inline const planeBoundary* getPlaneXn() const { return &(this->planeXn); }
	inline const planeBoundary* getPlaneYn() const { return &(this->planeYn); }
	inline const planeBoundary* getPlaneZn() const { return &(this->planeZn); }
	
	// -------------------------------------------------------------------------
	// Direct node ID vector getters (used by Mesh nodal boundary registry)
	// -------------------------------------------------------------------------

	/// \brief Returns the node IDs at boundary plane X0.
	inline const vector<int>& getNodesPlaneX0() const { return this->planeX0.nodes; }

	/// \brief Returns the node IDs at boundary plane Y0.
	inline const vector<int>& getNodesPlaneY0() const { return this->planeY0.nodes; }

	/// \brief Returns the node IDs at boundary plane Z0.
	inline const vector<int>& getNodesPlaneZ0() const { return this->planeZ0.nodes; }

	/// \brief Returns the node IDs at boundary plane Xn.
	inline const vector<int>& getNodesPlaneXn() const { return this->planeXn.nodes; }

	/// \brief Returns the node IDs at boundary plane Yn.
	inline const vector<int>& getNodesPlaneYn() const { return this->planeYn.nodes; }

	/// \brief Returns the node IDs at boundary plane Zn.
	inline const vector<int>& getNodesPlaneZn() const { return this->planeZn.nodes; }

	
	// -------------------------------------------------------------------------
	// Plane node setters
	// -------------------------------------------------------------------------

	inline void setNodesPlaneX0(const vector<int>& nodes_id) { this->planeX0.nodes = nodes_id; }
	inline void setNodesPlaneY0(const vector<int>& nodes_id) { this->planeY0.nodes = nodes_id; }
	inline void setNodesPlaneZ0(const vector<int>& nodes_id) { this->planeZ0.nodes = nodes_id; }
	inline void setNodesPlaneXn(const vector<int>& nodes_id) { this->planeXn.nodes = nodes_id; }
	inline void setNodesPlaneYn(const vector<int>& nodes_id) { this->planeYn.nodes = nodes_id; }
	inline void setNodesPlaneZn(const vector<int>& nodes_id) { this->planeZn.nodes = nodes_id; }
	
	
	// -------------------------------------------------------------------------
	// Restriction getters & setters
	// -------------------------------------------------------------------------

	/// \brief Returns the solid-phase boundary restriction assigned to \p plane.
	inline BoundaryType getRestriction(BoundaryPlane plane) const;

	/// \brief Returns the fluid-phase boundary restriction assigned to \p plane.
	inline BoundaryType getRestrictionFluid(BoundaryPlane plane) const;

	/// \brief Configures the solid-phase restriction for all boundary planes.
	inline void setRestrictions(Boundary::BoundaryType restriction);

	/// \brief Configures the fluid-phase restriction for all boundary planes.
	inline void setRestrictionsFluid(Boundary::BoundaryType restriction);

	/// \brief Configures the solid-phase restriction for a specific boundary plane.
	inline void setRestrictions(Boundary::BoundaryPlane plane, Boundary::BoundaryType restriction);

	/// \brief Configures the fluid-phase restriction for a specific boundary plane.
	inline void setRestrictionsFluid(Boundary::BoundaryPlane plane, Boundary::BoundaryType restriction);

private:

	Boundary::planeBoundary planeX0; //!< Boundary nodes and restrictions at plane X0
	Boundary::planeBoundary planeY0; //!< Boundary nodes and restrictions at plane Y0
	Boundary::planeBoundary planeZ0; //!< Boundary nodes and restrictions at plane Z0
	Boundary::planeBoundary planeXn; //!< Boundary nodes and restrictions at plane Xn
	Boundary::planeBoundary planeYn; //!< Boundary nodes and restrictions at plane Yn
	Boundary::planeBoundary planeZn; //!< Boundary nodes and restrictions at plane Zn
};

inline Boundary::Boundary(){
	setRestrictions(Boundary::BoundaryType::SLIDING);
	setRestrictionsFluid(Boundary::BoundaryType::SLIDING);
}

inline Boundary::~Boundary() {}

inline Boundary::BoundaryType Boundary::getRestriction(BoundaryPlane plane) const {
	switch (plane) {
		case BoundaryPlane::X0: return planeX0.restriction;
		case BoundaryPlane::Y0: return planeY0.restriction;
		case BoundaryPlane::Z0: return planeZ0.restriction;
		case BoundaryPlane::Xn: return planeXn.restriction;
		case BoundaryPlane::Yn: return planeYn.restriction;
		case BoundaryPlane::Zn: return planeZn.restriction;
	}
	return BoundaryType::FREE;
}

inline Boundary::BoundaryType Boundary::getRestrictionFluid(BoundaryPlane plane) const {
	switch (plane) {
		case BoundaryPlane::X0: return planeX0.restrictionFluid;
		case BoundaryPlane::Y0: return planeY0.restrictionFluid;
		case BoundaryPlane::Z0: return planeZ0.restrictionFluid;
		case BoundaryPlane::Xn: return planeXn.restrictionFluid;
		case BoundaryPlane::Yn: return planeYn.restrictionFluid;
		case BoundaryPlane::Zn: return planeZn.restrictionFluid;
	}
	return BoundaryType::FREE;
}

inline void Boundary::setRestrictions(Boundary::BoundaryType restriction) {
	planeX0.restriction=restriction;
	planeY0.restriction=restriction;
	planeZ0.restriction=restriction;
	planeXn.restriction=restriction;
	planeYn.restriction=restriction;
	planeZn.restriction=restriction;
}

inline void Boundary::setRestrictionsFluid(Boundary::BoundaryType restriction) {
	planeX0.restrictionFluid=restriction;
	planeY0.restrictionFluid=restriction;
	planeZ0.restrictionFluid=restriction;
	planeXn.restrictionFluid=restriction;
	planeYn.restrictionFluid=restriction;
	planeZn.restrictionFluid=restriction;
}

inline void Boundary::setRestrictions(Boundary::BoundaryPlane plane, Boundary::BoundaryType restriction) {
	switch (plane) {
		case BoundaryPlane::X0: planeX0.restriction = restriction; break;
		case BoundaryPlane::Y0: planeY0.restriction = restriction; break;
		case BoundaryPlane::Z0: planeZ0.restriction = restriction; break;
		case BoundaryPlane::Xn: planeXn.restriction = restriction; break;
		case BoundaryPlane::Yn: planeYn.restriction = restriction; break;
		case BoundaryPlane::Zn: planeZn.restriction = restriction; break;
	}
}

inline void Boundary::setRestrictionsFluid(Boundary::BoundaryPlane plane, Boundary::BoundaryType restriction) {
	switch (plane) {
		case BoundaryPlane::X0: planeX0.restrictionFluid = restriction; break;
		case BoundaryPlane::Y0: planeY0.restrictionFluid = restriction; break;
		case BoundaryPlane::Z0: planeZ0.restrictionFluid = restriction; break;
		case BoundaryPlane::Xn: planeXn.restrictionFluid = restriction; break;
		case BoundaryPlane::Yn: planeYn.restrictionFluid = restriction; break;
		case BoundaryPlane::Zn: planeZn.restrictionFluid = restriction; break;
	}
}

#endif /* BOUNDARY_H_ */
