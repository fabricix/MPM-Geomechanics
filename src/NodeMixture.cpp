// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Mesh/NodeMixture.h"
#include "Model.h"

NodeMixture::~NodeMixture() {
	// TODO Auto-generated destructor stub
}

void NodeMixture::updateTotalForce(){

    // total force of fluid in mixture
    this->totalForceFluid = this->internalForceFluid + this->externalForceFluid + this->dampingForceFluid;

    // total force of solid in mixture
    Node::totalForce = Node::internalForce + Node::externalForce + Node::dampingForce - this->totalForceFluid;
}

void NodeMixture::updateDampingForce() { 

    // update damping force of solid phase
    Node::updateDampingForce();

    // update damping force of fluid phase
    switch(ModelSetup::getDampingType())
    {
    	// local damping force
        case ModelSetup::DampingType::LOCAL:
        {
            double alpha = ModelSetup::getDampingLocal();
            
            Vector3d unbalancedForce = this->internalForceFluid+this->externalForceFluid;

            Vector3d velDirection(0,0,0);

            if(this->velocityFluid.norm()!=0){
                
                velDirection = (this->velocityFluid)/((this->velocityFluid).norm());

                this->dampingForceFluid = - alpha*unbalancedForce.norm()*velDirection;
            }
        }
        break;

        // undamped system
        case ModelSetup::DampingType::UNDAMPED:

        // default case
        default:
            (this->dampingForceFluid).setZero();     
    }
}

void NodeMixture::integrateMomentum(double dt) { 

    // SEMI_IMPLICIT
    if (ModelSetup::getHydroMechanicalCouplingType() == ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT) {
        this->integrateMomentumSemiImplicit(dt);
        return;
    }

    // Standard FULL_EXPLICIT / ONE_WAY integration
    // intetrate momentum of solid phase
    Node::integrateMomentum(dt);
    this->momentumFluid += this->totalForceFluid*dt;
}

void NodeMixture::updateVelocity(){ 

    // update node velocity of solid
    Node::updateVelocity();

    // update node velocity of fluid
    if (this->massFluid>0.0)
    {
        this->velocityFluid = this->momentumFluid / this->massFluid; 
    }
}

void NodeMixture::integrateMomentumSemiImplicit(double dt) {

    // 1. Explicit trial momentum integration (excluding Darcy drag force)
    Node::integrateMomentum(dt);
    this->momentumFluid += this->totalForceFluid * dt;

    // 2. Local analytical implicit Darcy drag coupling at node I
    const double mS = Node::mass;
    const double mF = this->massFluid;

    if (mS > 0.0 && mF > 0.0) {
        const Vector3d vS_trial = Node::momentum / mS;
        const Vector3d vF_trial = this->momentumFluid / mF;

        for (int i = 0; i < 3; ++i) {
            const double D = dt * this->dragCoefficient[i];
            if (D <= 0.0) {
                continue;
            }

            // Respect zero-velocity boundary conditions applied prior to momentum integration
            const bool solidFixed = (Node::momentum[i] == 0.0 && Node::totalForce[i] == 0.0);
            const bool fluidFixed = (this->momentumFluid[i] == 0.0 && this->totalForceFluid[i] == 0.0);

            if (solidFixed && fluidFixed) {
                continue;
            }
            else if (solidFixed) {
                this->momentumFluid[i] *= (mF / (mF + D));
            }
            else if (fluidFixed) {
                Node::momentum[i] *= (mS / (mS + D));
            }
            else {
                const double denom = mS * mF + D * (mS + mF);
                const double impulse = (D * mS * mF / denom) * (vF_trial[i] - vS_trial[i]);

                Node::momentum[i] += impulse;
                this->momentumFluid[i] -= impulse;
            }
        }
    }
}