// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <cmath>
#include <vector>

#include "TestRunner.h"
#include "Model.h"
#include "Materials/Elastic.h"
#include "Particle/ParticleMixture.h"
#include "Mesh/NodeMixture.h"
#include "Mesh/Mesh.h"
#include "Body/BodyParticle.h"
#include "Interpolation.h"
#include "Shape/ShapeLinear.h"

namespace {

/// \brief Helper to configure a saturated elastic material for two-phase tests.
Elastic makeSaturatedMaterial(double rho_s, double rho_f, double n0,
                              double Kf, const Vector3d& k_hyd,
                              double g_ref = 9.81) {
    Elastic mat(/*id=*/1, rho_s, /*young=*/1.0e7, /*poisson=*/0.3);
    mat.setDensityFluid(rho_f);
    mat.setPorosity(n0);
    mat.setBulkModulusFluid(Kf);
    mat.setHydraulicConductivity(k_hyd);
    mat.setReferenceGravity(g_ref);
    return mat;
}

/// \brief Restores global ModelSetup flags modified during unit tests.
struct ScopedCouplingState {
    ModelSetup::HydroMechanicalCouplingType prevCoupling;
    bool prevTwoPhase;
    bool prevGravityActive;
    Vector3d prevGravity;
    ModelSetup::InterpolationFunctionType prevShape;
    double prevDt;

    ScopedCouplingState()
        : prevCoupling(ModelSetup::getHydroMechanicalCouplingType()),
          prevTwoPhase(ModelSetup::getTwoPhaseActive()),
          prevGravityActive(ModelSetup::getGravityActive()),
          prevGravity(ModelSetup::getGravity()),
          prevShape(ModelSetup::getInterpolationFunction()),
          prevDt(ModelSetup::getTimeStep()) {}

    ~ScopedCouplingState() {
        ModelSetup::setHydroMechanicalCouplingType(prevCoupling);
        ModelSetup::setTwoPhaseActive(prevTwoPhase);
        ModelSetup::setGravityActive(prevGravityActive);
        ModelSetup::setGravity(prevGravity);
        ModelSetup::setInterpolationFunction(prevShape);
        ModelSetup::setTimeStep(prevDt);
    }
};

} // namespace

// -----------------------------------------------------------------------------
// 1. Particle Drag Conductance Evaluation
// -----------------------------------------------------------------------------
TEST_CASE(SemiImplicitCoupling, ParticleDragConductanceCoefficients) {
    const double rho_s = 2650.0;
    const double rho_f = 1000.0;
    const double n0    = 0.4;
    const double g_ref = 9.81;
    const Vector3d k_hyd(1.0e-4, 2.5e-5, 5.0e-7);

    Elastic mat = makeSaturatedMaterial(rho_s, rho_f, n0, 2.0e9, k_hyd, g_ref);

    const Vector3d pos(0.5, 0.5, 0.5);
    const Vector3d size(0.2, 0.2, 0.2);
    ParticleMixture pm(pos, &mat, size);

    const double Vp  = size.x() * size.y() * size.z();
    const double m_f = rho_f * n0 * Vp;
    EXPECT_NEAR(pm.getMassFluid(), m_f, 1e-12);

    const Vector3d c_p = pm.getDragCoefficient();
    for (int axis = 0; axis < 3; ++axis) {
        const double expected_c = (m_f * g_ref * n0) / k_hyd[axis];
        EXPECT_NEAR(c_p[axis], expected_c, 1e-12 * std::abs(expected_c));
    }
}

// -----------------------------------------------------------------------------
// 2. Exact Analytical 2x2 Nodal Exchange & Discrete Momentum Conservation
// -----------------------------------------------------------------------------
TEST_CASE(SemiImplicitCoupling, NodalAnalyticalExchangeAndMomentumConservation) {
    ScopedCouplingState guard;
    ModelSetup::setTwoPhaseActive(true);
    ModelSetup::setHydroMechanicalCouplingType(
        ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);

    NodeMixture node;
    node.resetValues();
    node.resetBoundaryConditions();
    node.resetFluidBoundaryConditions();
    node.setId(0);
    node.setActive(true);

    const double mS = 150.0;
    const double mF = 40.0;
    const Vector3d pS0(30.0, -15.0, 0.0);
    const Vector3d pF0(-8.0, 20.0, 12.0);
    const Vector3d fMix(100.0, 0.0, -50.0);
    const Vector3d fF(-20.0, 40.0, -10.0);
    const Vector3d C(500.0, 2500.0, 1.0e5);
    const double dt = 0.01;

    node.addMass(mS);
    node.addMassFluid(mF);
    node.setMomentum(pS0);
    node.setMomentumFluid(pF0);
    node.addInternalForce(fMix);
    node.addInternalForceFluid(fF);
    for (int i = 0; i < 3; ++i) {
        node.addDragCoefficient(i, C[i]);
    }

    node.updateTotalForce();
    node.integrateMomentum(dt);
    node.updateVelocity();

    // NodeMixture::updateTotalForce() sets fS_tot = fMix - fF_tot
    const Vector3d fS_net = fMix - fF;
    const Vector3d pS_hat = pS0 + dt * fS_net;
    const Vector3d pF_hat = pF0 + dt * fF;
    const Vector3d vS_hat = pS_hat / mS;
    const Vector3d vF_hat = pF_hat / mF;

    const Vector3d pS_new = node.getMomentum();
    const Vector3d pF_new = *node.getMomentumFluid();
    const Vector3d vS_new = node.getVelocity();
    const Vector3d vF_new = *node.getVelocityFluid();

    for (int i = 0; i < 3; ++i) {
        const double D = dt * C[i];
        const double dI = (D * mS * mF) / (mS * mF + D * (mS + mF)) *
                          (vF_hat[i] - vS_hat[i]);

        const double expected_pS = pS_hat[i] + dI;
        const double expected_pF = pF_hat[i] - dI;

        EXPECT_NEAR(pS_new[i], expected_pS, 1e-12);
        EXPECT_NEAR(pF_new[i], expected_pF, 1e-12);
        EXPECT_NEAR(vS_new[i], expected_pS / mS, 1e-12);
        EXPECT_NEAR(vF_new[i], expected_pF / mF, 1e-12);

        // Exact discrete conservation of total mixture momentum
        EXPECT_NEAR(pS_new[i] + pF_new[i], pS_hat[i] + pF_hat[i], 1e-12);
    }
}

// -----------------------------------------------------------------------------
// 3. Stiff Undrained Limit (k -> 0): Unconditional Stability & Velocity Locking
// -----------------------------------------------------------------------------
TEST_CASE(SemiImplicitCoupling, StiffUndrainedLimitStability) {
    ScopedCouplingState guard;
    ModelSetup::setTwoPhaseActive(true);
    ModelSetup::setHydroMechanicalCouplingType(
        ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);

    const double k_undrained = 1.0e-14;
    Elastic mat = makeSaturatedMaterial(
        2600.0, 1000.0, 0.3, 2.0e9, Vector3d::Constant(k_undrained), 9.81);

    ParticleMixture pm(Vector3d(0.5, 0.5, 0.5), &mat, Vector3d(0.5, 0.5, 0.5));
    const Vector3d c_p = pm.getDragCoefficient();

    NodeMixture node;
    node.resetValues();
    node.resetBoundaryConditions();
    node.resetFluidBoundaryConditions();
    node.setActive(true);

    const double mS = pm.getMass();
    const double mF = pm.getMassFluid();
    const Vector3d pS0(10.0, 0.0, -5.0);
    const Vector3d pF0(-2.0, 4.0, 1.0);
    const Vector3d fMix(0.0, 0.0, -(mS + mF) * 9.81);
    const Vector3d fF(0.0, 0.0, -mF * 9.81);

    const double dt = 0.05;

    node.addMass(mS);
    node.addMassFluid(mF);
    node.setMomentum(pS0);
    node.setMomentumFluid(pF0);
    node.addExternalForce(fMix);
    node.addExternalForceFluid(fF);
    for (int i = 0; i < 3; ++i) {
        node.addDragCoefficient(i, c_p[i]);
    }

    node.updateTotalForce();
    node.integrateMomentumSemiImplicit(dt);
    node.updateVelocity();

    const Vector3d pS_hat = pS0 + dt * (fMix - fF);
    const Vector3d pF_hat = pF0 + dt * fF;
    const Vector3d v_mixture = (pS_hat + pF_hat) / (mS + mF);

    const Vector3d vS = node.getVelocity();
    const Vector3d vF = *node.getVelocityFluid();

    for (int i = 0; i < 3; ++i) {
        EXPECT_TRUE(!std::isnan(vS[i]) && !std::isnan(vF[i]));
        EXPECT_NEAR(vS[i], v_mixture[i], 1e-9);
        EXPECT_NEAR(vF[i], v_mixture[i], 1e-9);
        EXPECT_NEAR(vS[i], vF[i], 1e-9);
    }
}

// -----------------------------------------------------------------------------
// 4. High-Permeability Free-Draining Limit (D -> 0): Decoupled Trial Motion
// -----------------------------------------------------------------------------
TEST_CASE(SemiImplicitCoupling, HighPermeabilityFreeDrainingLimit) {
    ScopedCouplingState guard;
    ModelSetup::setTwoPhaseActive(true);
    ModelSetup::setHydroMechanicalCouplingType(
        ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);

    NodeMixture node;
    node.resetValues();
    node.resetBoundaryConditions();
    node.resetFluidBoundaryConditions();
    node.setActive(true);

    const double mS = 100.0;
    const double mF = 25.0;
    const Vector3d pS0(20.0, 0.0, 0.0);
    const Vector3d pF0(0.0, 10.0, 0.0);
    const Vector3d fMix(50.0, -25.0, 0.0);
    const Vector3d fF(0.0, -25.0, 0.0);
    const double dt = 0.01;

    node.addMass(mS);
    node.addMassFluid(mF);
    node.setMomentum(pS0);
    node.setMomentumFluid(pF0);
    node.addInternalForce(fMix);
    node.addInternalForceFluid(fF);

    node.updateTotalForce();
    node.integrateMomentum(dt);
    node.updateVelocity();

    const Vector3d expected_vS = (pS0 + dt * (fMix - fF)) / mS;
    const Vector3d expected_vF = (pF0 + dt * fF) / mF;

    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(node.getVelocity()[i], expected_vS[i], 1e-12);
        EXPECT_NEAR((*node.getVelocityFluid())[i], expected_vF[i], 1e-12);
    }
}

// -----------------------------------------------------------------------------
// 5. End-to-End P2G Drag Mapping & Semi-Implicit Grid Update on a 3D Mesh
// -----------------------------------------------------------------------------
TEST_CASE(SemiImplicitCoupling, MeshP2GDragAssemblyAndMomentumStep) {
    ScopedCouplingState guard;
    ModelSetup::setTwoPhaseActive(true);
    ModelSetup::setHydroMechanicalCouplingType(
        ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);
    ModelSetup::setInterpolationFunction(ModelSetup::LINEAR);
    ModelSetup::setGravityActive(true);
    ModelSetup::setGravity(Vector3d(0.0, 0.0, -9.81));

    const double dt = 1.0e-3;
    ModelSetup::setTimeStep(dt);

    Mesh mesh;
    mesh.setOrigin(0.0, 0.0, 0.0);
    mesh.setCellDimension(1.0, 1.0, 1.0);
    mesh.setNumCells(1, 1, 1);
    mesh.setNumGhosts(2);
    mesh.createGrid(/*is_two_phase_simulation=*/true);
    mesh.setBoundaryRestrictions({
        Boundary::FREE, Boundary::FREE, Boundary::FREE,
        Boundary::FREE, Boundary::FREE, Boundary::FREE
    });
    mesh.setBoundaryRestrictionsFluid({
        Boundary::FREE, Boundary::FREE, Boundary::FREE,
        Boundary::FREE, Boundary::FREE, Boundary::FREE
    });

    Elastic mat = makeSaturatedMaterial(
        2600.0, 1000.0, 0.35, 1.0e9, Vector3d::Constant(1.0e-9), 9.81);

    auto* pm = new ParticleMixture(Vector3d(0.5, 0.5, 0.5), &mat,
                                   Vector3d(0.5, 0.5, 0.5));
    pm->setId(1);
    pm->setBodyId(1);
    pm->setActive(true);
    pm->setVelocity(Vector3d(0.0, 0.0, 0.0));
    pm->setVelocityFluid(Vector3d(0.0, 0.0, -0.1));
    pm->setShape(new ShapeLinear());
    pm->updateContributionNodes(&mesh);

    BodyParticle body;
    body.setId(1);
    body.setMaterialId(1);
    body.setParticles({pm});

    std::vector<Body*> bodies = {&body};
    std::vector<Particle*>* particles = body.getParticles();

    // P2G mapping
    Interpolation::nodalMass(&mesh, particles);
    Interpolation::nodalMassFluid(&mesh, &bodies);
    Interpolation::nodalMomentum(&mesh, particles);
    Interpolation::nodalMomentumFluid(&mesh, &bodies);
    Interpolation::nodalInternalForce(&mesh, particles);
    Interpolation::nodalInternalForceFluid(&mesh, particles);
    Interpolation::nodalExternalForce(&mesh, particles);
    Interpolation::nodalExternalForceFluid(&mesh, &bodies);
    Interpolation::nodalDragCoefficientFluid(&mesh, bodies);

    const double expected_c = pm->getDragCoefficient().z();
    double total_nodal_drag_z = 0.0;

    for (Node* base_node : *mesh.getNodes()) {
        auto* n_mix = dynamic_cast<NodeMixture*>(base_node);
        EXPECT_TRUE(n_mix != nullptr);
        if (!n_mix->getActive()) continue;

        total_nodal_drag_z += n_mix->getDragCoefficient().z();

        n_mix->updateTotalForce();
        n_mix->integrateMomentum(dt);
        n_mix->updateVelocity();

        const double slip_z = std::abs((*n_mix->getVelocityFluid()).z() -
                                       n_mix->getVelocity().z());
        EXPECT_TRUE(slip_z < 1.0e-6);
    }

    EXPECT_NEAR(total_nodal_drag_z, expected_c, 1e-10 * expected_c);
}