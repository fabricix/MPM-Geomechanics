// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Mesh/NodeMixture.h"
#include "Model.h"
#include "Seismic.h"

NodeMixture::~NodeMixture() {
	// TODO Auto-generated destructor stub
}

namespace {
    int fluidBoundaryPriority(Boundary::BoundaryType type) {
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

void NodeMixture::resetFluidBoundaryConditions() {
    this->fluidBoundaryType = { Boundary::FREE, Boundary::FREE, Boundary::FREE };
    this->fixedFluidDof     = { false, false, false };
}

void NodeMixture::setFluidBoundaryCondition(int axis, Boundary::BoundaryType type) {
    if (axis < 0 || axis > 2) return;

    // Preserve stronger constraint on shared edge/corner nodes (e.g., FIXED > SLIDING)
    if (fluidBoundaryPriority(type) >= fluidBoundaryPriority(this->fluidBoundaryType[axis])) {
        this->fluidBoundaryType[axis] = type;
    }

    if (type == Boundary::FIXED || type == Boundary::SLIDING) {
        this->fixedFluidDof[axis] = true;
    }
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
    // Explicit integration without Darcy effect (trial)
    Node::integrateMomentum(dt);
    this->momentumFluid += this->totalForceFluid * dt;

    const double mS = Node::mass;
    const double mF = this->massFluid;
    if (mS <= 0.0 || mF <= 0.0 || dt <= 0.0) return;

    const bool seismicActive = ModelSetup::getSeismicAnalysisActive();
    const bool isMUSL = (ModelSetup::getUpdateStressScheme() == ModelSetup::StressUpdateScheme::MUSL);
    const Vector3d seismicVel = (seismicActive && isMUSL) ? Seismic::getAccumulatedVelocity() : Vector3d::Zero();

    for (int i = 0; i < 3; ++i) {
        const double D = dt * this->dragCoefficient[i];
        if (D <= 0.0) continue;

        const bool fixedS = this->isFixed(i);
        const bool fixedF = this->isFixedFluid(i);
        const bool earthquakeS = seismicActive && (this->boundaryType[i] == Boundary::EARTHQUAKE);

        const double pS_trial = Node::momentum[i];
        const double pF_trial = this->momentumFluid[i];

        if (fixedS && fixedF) {
            Node::momentum[i] = 0.0;
            this->momentumFluid[i] = 0.0;
        }
        else if (fixedS) {
            // Sólido fijo (mS -> inf): solo se amortigua el fluido
            Node::momentum[i] = 0.0;
            this->momentumFluid[i] = pF_trial * (mF / (mF + D));
            this->totalForceFluid[i] += (this->momentumFluid[i] - pF_trial) / dt;
        }
        else if (earthquakeS) {
            // Base sísmica: velocidad del sólido impuesta; el fluido se acopla a ella
            const double vS_seismic = isMUSL ? seismicVel[i] : (pS_trial / mS);
            if (isMUSL) {
                Node::momentum[i] = mS * vS_seismic;
            }
            if (!fixedF) {
                this->momentumFluid[i] = (mF * pF_trial + D * mF * vS_seismic) / (mF + D);
                this->totalForceFluid[i] += (this->momentumFluid[i] - pF_trial) / dt;
            } else {
                this->momentumFluid[i] = 0.0;
            }
        }
        else if (fixedF) {
            // Fluido impermeable/fijo (mF -> inf): solo se amortigua el sólido
            Node::momentum[i] = pS_trial * (mS / (mS + D));
            this->momentumFluid[i] = 0.0;
            Node::totalForce[i] += (Node::momentum[i] - pS_trial) / dt;
        }
        else {
            // Ambas fases libres: intercambio analítico exacto
            const double vS_trial = pS_trial / mS;
            const double vF_trial = pF_trial / mF;
            const double denom = mS * mF + D * (mS + mF);
            const double impulse = (D * mS * mF / denom) * (vF_trial - vS_trial);

            Node::momentum[i] = pS_trial + impulse;
            this->momentumFluid[i] = pF_trial - impulse;

            Node::totalForce[i] += impulse / dt;
            this->totalForceFluid[i] -= impulse / dt;
        }
    }
}