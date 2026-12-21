// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Model.h"
#include "Mesh/Node.h"

#include "Eigen/Core"
using Eigen::Vector3d;

namespace {
    int boundaryPriority(Boundary::BoundaryType type) {
        switch (type) {
            case Boundary::FREE:       return 0;
            case Boundary::ABSORBING:  return 1;
            case Boundary::SLIDING:    return 2;
            case Boundary::EARTHQUAKE: return 3;
            case Boundary::FIXED:      return 4;
            default:                   return 0;
        }
    }
}

void Node::resetBoundaryConditions() {
    this->boundaryType = { Boundary::FREE, Boundary::FREE, Boundary::FREE };
    this->fixedDof     = { false, false, false };
}

void Node::setBoundaryCondition(int axis, Boundary::BoundaryType type) {
    if (axis < 0 || axis > 2) return;

    // Preserve stronger constraint when a node belongs to multiple intersecting planes (edges/corners)
    if (boundaryPriority(type) >= boundaryPriority(this->boundaryType[axis])) {
        this->boundaryType[axis] = type;
    }

    if (type == Boundary::FIXED || type == Boundary::SLIDING) {
        this->fixedDof[axis] = true;
    }
}

void Node::updateDampingForce() { 

	switch(ModelSetup::getDampingType())
	{
		// local damping force
		case ModelSetup::DampingType::LOCAL:
		{
			double alpha = ModelSetup::getDampingLocal();
            
            Vector3d unbalancedForce = this->internalForce+this->externalForce;

            Vector3d velDirection(0,0,0);

            if(this->velocity.norm()!=0){
            	
            	velDirection = (this->velocity)/((this->velocity).norm());

            	this->dampingForce = - alpha*unbalancedForce.norm()*velDirection;
            }
		}
		break;

		// undamped system
		case ModelSetup::DampingType::UNDAMPED:

		// default case
		default:
			(this->dampingForce).setZero();		
	}
}
