// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <Particle/ParticleMixture.h>
#include "Model.h"
#include <Eigen/Dense>

ParticleMixture::ParticleMixture(const Vector3d& position, Material* material, const Vector3d& size):
Particle(position, material, size)
{
    // local variables
    
    double porosity = material!=0?material->getPorosity():0.0;

    // configure members

    this->densityFluid = material!=0?material->getDensityFluid():0.0;

    this->massFluid = this->densityFluid*porosity*(size.x()*size.y()*size.z());
    
    this->pressureFluid=0.0;

    this->porosityMixture = porosity;

    this->initialPorosityMixture = porosity;

    this->saturation = 1.0;
    
    this->velocityFluid.setZero();
    
    this->externalForceFluid.setZero();

    this->strainIncrementFluid.setZero();
}

void ParticleMixture::setMaterial(Material* material) { 

    // update quantities in solid particle
    Particle::setMaterial(material);

    // update attributes of the mixture
    double porosity = material!=0?material->getPorosity():0.0;
    this->porosityMixture = porosity;
    this->densityFluid = material!=0?material->getDensityFluid():0.0;
    this->massFluid = this->densityFluid*porosity*(size.x()*size.y()*size.z());
}

ParticleMixture::~ParticleMixture() { }

Vector3d ParticleMixture::getDragForceFluid() const {
    const Vector3d dragCoeff = this->getDragCoefficient();
    return -dragCoeff.cwiseProduct(this->velocityFluid - Particle::velocity);
}

void ParticleMixture::updateDensity() {
    // Intrinsic solid grain density remains constant in two-phase mixture theory;
    // skeleton volumetric deformation is captured by updatePorosity().
    return;
}

void ParticleMixture::updatePorosity() {

    // Update porosity for all mixture particles (saturated and dry) so
    // getCurrentVolume() = m_s / ((1 - n) * rho_s) tracks J * V_0 everywhere;
    // pore-pressure updates still skip dry particles (saturation <= 0.0).
    // compute the Jacobian of the motion: J = V^{n+1}/V^0 = det(F)
    double J = this->deformationGradient.determinant();
    
    // update porosity only for valid positive Jacobians
    if (J > 0.0) {
        this->porosityMixture = 1.0 - (1.0 - this->getInitialPorosity()) / J;
    }

    // keep porosity strictly within physical bounds (0, 1)
    this->porosityMixture = std::clamp(this->porosityMixture, 1.0e-6, 1.0 - 1.0e-6);
}

void ParticleMixture::updatePressure(double dt) {

    // only saturated particle can be update
    if (this->getSaturation()<=0.0) { return; }

    // volumetric modulus of fluid
    double kw = material->getBulkModulusFluid();

    // porosity of mixture
    double n = this->porosityMixture;

    // volumetric strain rate of solid
    double grad_vs = Particle::getStrainIncrement().trace()/dt;

    // volumetric strain rate of fluid
    double grad_vf = (*(this->getStrainIncrementFluid())).trace()/dt;

    // pressure increment
    double dp = -dt*kw/n*((1-n)*grad_vs+n*grad_vf);

    // update pressure
    this->pressureFluid+=dp;

    // optional cavitation / zero-tension cutoff
    if (ModelSetup::getClampNegativePressure() && this->pressureFluid < 0.0) {
        this->pressureFluid = 0.0;
    }
}

double ParticleMixture::getCurrentVolume() const {

    // Solid mass m_s = (1 - n_0) * rho_s * V_0 is conserved in the Lagrangian
    // solid skeleton, so V = m_s / ((1 - n) * rho_s) tracks J * V_0 exactly.
    const double solidMass = Particle::getMass();
    const double solidFraction = 1.0 - ParticleMixture::getPorosity();
    const double solidDensity = Particle::getDensity();
    const double denom = solidFraction * solidDensity;
    if (denom > 0.0) {
        return solidMass / denom;
    }
    return Particle::getInitialVolume();
}

Vector3d ParticleMixture::getDragCoefficient() const {

    const double g_ref = this->material->getReferenceGravity();
    const Vector3d k = this->material->getHydraulicConductivity();
    const double numerator = this->massFluid * g_ref * this->porosityMixture;

    Vector3d dragCoeff = Vector3d::Zero();
    for (int i = 0; i < 3; ++i) {
        // Guard against division by zero in strictly undrained limits;
        // the nodal analytical solver smoothly converges to the undrained mixture velocity.
        dragCoeff[i] = (k[i] > 1.0e-30) ? (numerator / k[i]) : 1.0e30;
    }

    return dragCoeff;
}