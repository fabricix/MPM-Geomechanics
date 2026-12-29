// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "TestRunner.h"
#include "Model.h"
#include "States.h"
#include "Materials/Elastic.h"
#include "Particle/ParticleMixture.h"

namespace {

struct ScopedStateTestGuard {
    ModelSetup::HydroMechanicalCouplingType prevCoupling;
    bool prevTwoPhase;

    ScopedStateTestGuard()
        : prevCoupling(ModelSetup::getHydroMechanicalCouplingType()),
          prevTwoPhase(ModelSetup::getTwoPhaseActive()) {
        States::resetLoadedFluidState();
    }

    ~ScopedStateTestGuard() {
        ModelSetup::setHydroMechanicalCouplingType(prevCoupling);
        ModelSetup::setTwoPhaseActive(prevTwoPhase);
        States::resetLoadedFluidState();
    }
};

struct TempStateFile {
    std::filesystem::path path;

    explicit TempStateFile(const std::string& filename)
        : path(std::filesystem::temp_directory_path() / filename) {}

    ~TempStateFile() {
        std::error_code ec;
        std::filesystem::remove(path, ec);
    }
};

} // namespace

TEST_CASE(StatesPersistence, RoundTripTwoPhaseStressPressureAndSaturation) {
    ScopedStateTestGuard guard;
    ModelSetup::setHydroMechanicalCouplingType(
        ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);

    Elastic mat(1, 2650.0, 1.0e7, 0.3);
    mat.setDensityFluid(1000.0);
    mat.setPorosity(0.35);

    auto* pSat = new ParticleMixture(Vector3d(0.0, 0.0, 2.0), &mat, Vector3d::Constant(0.5));
    auto* pDry = new ParticleMixture(Vector3d(0.0, 0.0, 8.0), &mat, Vector3d::Constant(0.5));

    Matrix3d s1;
    s1 << -5.0e4, 1.0e3, 0.0,
           1.0e3, -4.5e4, 0.0,
           0.0,   0.0,   -1.2e5;
    Matrix3d s2 = Matrix3d::Identity() * (-2.0e4);

    pSat->setStress(s1);
    pSat->setPressureFluid(35000.0);
    pSat->setSaturation(1.0);

    pDry->setStress(s2);
    pDry->setPressureFluid(0.0);
    pDry->setSaturation(0.0);

    TempStateFile tmp("mpm_state_roundtrip.json");
    std::vector<Particle*> particles = {pSat, pDry};
    States::saveParticleStress(tmp.path.string(), particles);

    // Scramble particle values before loading back
    pSat->setStress(Matrix3d::Zero());
    pSat->setPressureFluid(-999.0);
    pSat->setSaturation(0.0);

    pDry->setStress(Matrix3d::Zero());
    pDry->setPressureFluid(777.0);
    pDry->setSaturation(1.0);

    States::loadParticleStress(tmp.path.string(), particles);

    EXPECT_TRUE(States::hasLoadedFluidState());
    EXPECT_NEAR((pSat->getStress() - s1).norm(), 0.0, 1e-6);
    EXPECT_NEAR(pSat->getPressureFluid(), 35000.0, 1e-6);
    EXPECT_NEAR(pSat->getSaturation(), 1.0, 1e-12);

    EXPECT_NEAR((pDry->getStress() - s2).norm(), 0.0, 1e-6);
    EXPECT_NEAR(pDry->getPressureFluid(), 0.0, 1e-12);
    EXPECT_NEAR(pDry->getSaturation(), 0.0, 1e-12);

    delete pSat;
    delete pDry;
}

TEST_CASE(StatesPersistence, LegacyStressOnlyStateFileBackwardCompatible) {
    ScopedStateTestGuard guard;
    ModelSetup::setHydroMechanicalCouplingType(
        ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);

    TempStateFile tmp("mpm_state_legacy.json");
    {
        std::ofstream out(tmp.path, std::ios::out | std::ios::trunc);
        out << R"([{"index": 0, "stress": [[-10000, 0, 0], [0, -10000, 0], [0, 0, -25000]]}])";
    }

    Elastic mat(1, 2650.0, 1.0e7, 0.3);
    mat.setDensityFluid(1000.0);
    mat.setPorosity(0.35);

    auto* p = new ParticleMixture(Vector3d(0.0, 0.0, 2.0), &mat, Vector3d::Constant(0.5));
    p->setPressureFluid(12345.0);
    p->setSaturation(1.0);

    std::vector<Particle*> particles = {p};
    States::loadParticleStress(tmp.path.string(), particles);

    EXPECT_TRUE(!States::hasLoadedFluidState());
    EXPECT_NEAR(p->getStress()(2, 2), -25000.0, 1e-6);
    // Unspecified legacy fluid state leaves current particle values untouched
    EXPECT_NEAR(p->getPressureFluid(), 12345.0, 1e-6);
    EXPECT_NEAR(p->getSaturation(), 1.0, 1e-12);

    delete p;
}
