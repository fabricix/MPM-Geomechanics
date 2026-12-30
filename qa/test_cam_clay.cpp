// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "TestRunner.h"
#include "Input.h"
#include "Materials/CamClay.h"
#include "Materials/OriginalCamClay.h"
#include "Model.h"
#include "Particle/Particle.h"
#include "States.h"

namespace {

constexpr double kSqrt3 = 1.73205080756887729352;

struct Invariants {
    double p;
    double q;
};

Invariants compressiveInvariants(const Matrix3d& mpmStress) {
    // MPM uses tension-positive; convert to compression-positive
    const Matrix3d sGeo = -mpmStress;
    const double p = sGeo.trace() / 3.0;
    const Matrix3d dev = sGeo - p * Matrix3d::Identity();
    const double J = std::sqrt(0.5 * dev.squaredNorm());
    return {p, kSqrt3 * J};
}

double mccYield(double p, double q, double M, double p0) {
    return (q * q) / (M * M) + p * (p - p0);
}

double occYield(double p, double q, double M, double p0) {
    return q / M + p * std::log(p / p0);
}

struct TempFile {
    std::filesystem::path path;
    explicit TempFile(const std::string& name)
        : path(std::filesystem::temp_directory_path() / name) {}
    ~TempFile() {
        std::error_code ec;
        std::filesystem::remove(path, ec);
    }
};

} // namespace

TEST_CASE(CamClay, MccElasticIsotropicCompressionAndSwelling) {
    const double nu = 0.25;
    const double lambda = 0.15;
    const double kappa = 0.03;
    const double M = 1.2;
    const double nu0 = 2.0;
    const double p0Init = 200.0e3;

    CamClay mat(1, 2000.0, nu, lambda, kappa, M, M, nu0, p0Init);
    Particle p(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    // Start inside yield surface at p = 100 kPa (negative in MPM tension-positive)
    const double pInit = 100.0e3;
    p.setStress(-pInit * Matrix3d::Identity());
    mat.initializeParticle(&p);

    // Elastic volumetric compression increment (negative in MPM convention)
    const double dEv = 0.005;
    p.setStrainIncrement(-(dEv / 3.0) * Matrix3d::Identity());
    mat.updateStress(&p);

    const Invariants inv1 = compressiveInvariants(p.getStress());
    const double pExpected = pInit * std::exp((nu0 / kappa) * dEv);
    EXPECT_NEAR(inv1.p, pExpected, 1e-6 * pExpected);
    EXPECT_NEAR(inv1.q, 0.0, 1e-6 * pExpected);
    EXPECT_NEAR(mat.getParticleP0(&p), p0Init, 1e-6);

    // Swell back by -dEv -> recovers exact initial stress
    p.setStrainIncrement((dEv / 3.0) * Matrix3d::Identity());
    mat.updateStress(&p);
    const Invariants inv2 = compressiveInvariants(p.getStress());
    EXPECT_NEAR(inv2.p, pInit, 1e-6 * pInit);
    EXPECT_NEAR(mat.getParticleP0(&p), p0Init, 1e-6);
}

TEST_CASE(CamClay, MccIsotropicNormalConsolidationAnalytical) {
    const double nu = 0.25;
    const double lambda = 0.15;
    const double kappa = 0.03;
    const double M = 1.2;
    const double nu0 = 2.0;
    const double p0Init = 100.0e3;

    CamClay mat(1, 2000.0, nu, lambda, kappa, M, M, nu0, p0Init);
    Particle p(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    p.setStress(-p0Init * Matrix3d::Identity());
    mat.initializeParticle(&p);

    const double dEv = 0.05;
    p.setStrainIncrement(-(dEv / 3.0) * Matrix3d::Identity());
    mat.updateStress(&p);

    // Exact NCL: p = p0 = p0_init * exp((nu0 / lambda) * dEv)
    const double pExpected = p0Init * std::exp((nu0 / lambda) * dEv);
    const Invariants inv = compressiveInvariants(p.getStress());
    EXPECT_NEAR(inv.p, pExpected, 1e-9 * pExpected);
    EXPECT_NEAR(inv.q, 0.0, 1e-9 * pExpected);
    EXPECT_NEAR(mat.getParticleP0(&p), pExpected, 1e-9 * pExpected);
}

TEST_CASE(CamClay, MccYieldSurfaceAndHardeningTriaxialCompression) {
    const double nu = 0.3;
    const double lambda = 0.15;
    const double kappa = 0.03;
    const double M = 1.2;
    const double nu0 = 2.0;
    const double p0Init = 100.0e3;

    CamClay mat(1, 2000.0, nu, lambda, kappa, M, M, nu0, p0Init);
    Particle p(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    p.setStress(-p0Init * Matrix3d::Identity());
    mat.initializeParticle(&p);

    // Undrained triaxial compression (isochoric): d_e1 = 0.002, d_e2 = d_e3 = -0.001 (geo)
    Matrix3d deGeo = Matrix3d::Zero();
    deGeo(0, 0) = 0.002;
    deGeo(1, 1) = -0.001;
    deGeo(2, 2) = -0.001;

    for (int step = 0; step < 15; ++step) {
        p.setStrainIncrement(-deGeo);
        mat.updateStress(&p);
    }

    const Invariants inv = compressiveInvariants(p.getStress());
    const double p0Now = mat.getParticleP0(&p);
    const double fRes = mccYield(inv.p, inv.q, M, p0Now);
    EXPECT_TRUE(p0Now > p0Init);
    EXPECT_TRUE(inv.q > 0.0);
    EXPECT_NEAR(fRes / (p0Now * p0Now), 0.0, 1e-8);
}

TEST_CASE(CamClay, MccLodeAngleExtensionVsCompression) {
    const double nu = 0.3;
    const double lambda = 0.15;
    const double kappa = 0.03;
    const double Mc = 1.2;
    const double Me = 0.8;
    const double nu0 = 2.0;
    const double p0Init = 100.0e3;

    CamClay mat(1, 2000.0, nu, lambda, kappa, Mc, Me, nu0, p0Init);
    Particle pComp(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    Particle pExt(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pComp.setStress(-p0Init * Matrix3d::Identity());
    pExt.setStress(-p0Init * Matrix3d::Identity());
    mat.initializeParticle(&pComp);
    mat.initializeParticle(&pExt);

    Matrix3d deComp = Matrix3d::Zero();
    deComp(0, 0) = 0.002;
    deComp(1, 1) = -0.001;
    deComp(2, 2) = -0.001;
    Matrix3d deExt = -deComp;

    for (int step = 0; step < 20; ++step) {
        pComp.setStrainIncrement(-deComp);
        pExt.setStrainIncrement(-deExt);
        mat.updateStress(&pComp);
        mat.updateStress(&pExt);
    }

    const Invariants ic = compressiveInvariants(pComp.getStress());
    const Invariants ie = compressiveInvariants(pExt.getStress());
    const double p0c = mat.getParticleP0(&pComp);
    const double p0e = mat.getParticleP0(&pExt);

    EXPECT_NEAR(mccYield(ic.p, ic.q, Mc, p0c) / (p0c * p0c), 0.0, 1e-7);
    EXPECT_NEAR(mccYield(ie.p, ie.q, Me, p0e) / (p0e * p0e), 0.0, 1e-7);
    EXPECT_TRUE((ic.q / ic.p) > (ie.q / ie.p));
}

TEST_CASE(CamClay, OccIsotropicNormalConsolidationAndCriticalStateRatio) {
    const double nu = 0.25;
    const double lambda = 0.15;
    const double kappa = 0.03;
    const double M = 1.2;
    const double nu0 = 2.0;
    const double p0Init = 100.0e3;

    OriginalCamClay mat(1, 2000.0, nu, lambda, kappa, M, M, nu0, p0Init);
    Particle p(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    p.setStress(-p0Init * Matrix3d::Identity());
    mat.initializeParticle(&p);

    const double dEv = 0.05;
    p.setStrainIncrement(-(dEv / 3.0) * Matrix3d::Identity());
    mat.updateStress(&p);

    const double pExpected = p0Init * std::exp((nu0 / lambda) * dEv);
    const Invariants inv = compressiveInvariants(p.getStress());
    EXPECT_NEAR(inv.p, pExpected, 1e-9 * pExpected);
    EXPECT_NEAR(inv.q, 0.0, 1e-9 * pExpected);
    EXPECT_NEAR(mat.getParticleP0(&p), pExpected, 1e-9 * pExpected);

    // Verify exact OCC critical state peak lies at p_cs = p0 / e (whereas MCC is p0 / 2)
    const double pCsOcc = p0Init / std::exp(1.0);
    EXPECT_NEAR(occYield(pCsOcc, M * pCsOcc, M, p0Init) / p0Init, 0.0, 1e-12);
    EXPECT_NEAR(mccYield(p0Init / 2.0, M * p0Init / 2.0, M, p0Init) / (p0Init * p0Init), 0.0, 1e-12);
}

TEST_CASE(CamClay, OccWetHardeningAndDrySoftening) {
    const double nu = 0.3;
    const double lambda = 0.15;
    const double kappa = 0.03;
    const double M = 1.2;
    const double nu0 = 2.0;
    const double p0Init = 100.0e3;

    OriginalCamClay mat(1, 2000.0, nu, lambda, kappa, M, M, nu0, p0Init);

    // 1) Wet side (normally consolidated, p = p0 > p0/e): hardening (p0 increases)
    Particle pWet(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pWet.setStress(-p0Init * Matrix3d::Identity());
    mat.initializeParticle(&pWet);

    Matrix3d deIsochoric = Matrix3d::Zero();
    deIsochoric(0, 0) = 0.002;
    deIsochoric(1, 1) = -0.001;
    deIsochoric(2, 2) = -0.001;

    for (int step = 0; step < 15; ++step) {
        pWet.setStrainIncrement(-deIsochoric);
        mat.updateStress(&pWet);
    }

    const Invariants iw = compressiveInvariants(pWet.getStress());
    const double p0Wet = mat.getParticleP0(&pWet);
    EXPECT_TRUE(p0Wet > p0Init);
    EXPECT_NEAR(occYield(iw.p, iw.q, M, p0Wet) / p0Wet, 0.0, 1e-8);

    // 2) Dry side (heavily overconsolidated, p = 20 kPa < p0/e = 36.8 kPa): softening (p0 decreases)
    Particle pDry(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pDry.setStress(-20.0e3 * Matrix3d::Identity());
    mat.initializeParticle(&pDry);

    for (int step = 0; step < 15; ++step) {
        pDry.setStrainIncrement(-deIsochoric);
        mat.updateStress(&pDry);
    }

    const Invariants id = compressiveInvariants(pDry.getStress());
    const double p0Dry = mat.getParticleP0(&pDry);
    EXPECT_TRUE(p0Dry < p0Init);
    EXPECT_NEAR(occYield(id.p, id.q, M, p0Dry) / p0Dry, 0.0, 1e-8);
}

TEST_CASE(CamClay, OccLodeAngleExtensionVsCompression) {
    const double nu = 0.3;
    const double lambda = 0.15;
    const double kappa = 0.03;
    const double Mc = 1.2;
    const double Me = 0.8;
    const double nu0 = 2.0;
    const double p0Init = 100.0e3;

    OriginalCamClay mat(1, 2000.0, nu, lambda, kappa, Mc, Me, nu0, p0Init);
    Particle pComp(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    Particle pExt(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pComp.setStress(-p0Init * Matrix3d::Identity());
    pExt.setStress(-p0Init * Matrix3d::Identity());
    mat.initializeParticle(&pComp);
    mat.initializeParticle(&pExt);

    Matrix3d deComp = Matrix3d::Zero();
    deComp(0, 0) = 0.002;
    deComp(1, 1) = -0.001;
    deComp(2, 2) = -0.001;
    Matrix3d deExt = -deComp;

    for (int step = 0; step < 10; ++step) {
        pComp.setStrainIncrement(-deComp);
        pExt.setStrainIncrement(-deExt);
        mat.updateStress(&pComp);
        mat.updateStress(&pExt);
    }

    const Invariants ic = compressiveInvariants(pComp.getStress());
    const Invariants ie = compressiveInvariants(pExt.getStress());
    const double p0c = mat.getParticleP0(&pComp);
    const double p0e = mat.getParticleP0(&pExt);

    EXPECT_NEAR(occYield(ic.p, ic.q, Mc, p0c) / p0c, 0.0, 1e-7);
    EXPECT_NEAR(occYield(ie.p, ie.q, Me, p0e) / p0e, 0.0, 1e-7);
    EXPECT_TRUE((ic.q / ic.p) > (ie.q / ie.p));
}

TEST_CASE(CamClay, InputParsingAndStatePersistenceRoundTrip) {
    const auto prevCoupling = ModelSetup::getHydroMechanicalCouplingType();
    const bool prevTwoPhase = ModelSetup::getTwoPhaseActive();
    ModelSetup::setHydroMechanicalCouplingType(ModelSetup::HydroMechanicalCouplingType::NONE);
    ModelSetup::setTwoPhaseActive(false);

    TempFile jsonFile("mpm_test_camclay_input.json");
    {
        std::ofstream out(jsonFile.path, std::ios::out | std::ios::trunc);
        out << R"({
            "materials": [
                {
                    "id": 1, "type": "cam-clay", "density": 1900.0,
                    "poisson": 0.3, "lambda": 0.15, "kappa": 0.03,
                    "Mc": 1.2, "Me": 0.9, "nu0": 2.0, "p0": 150000.0
                },
                {
                    "id": 2, "type": "occ", "density": 1850.0,
                    "poisson": 0.25, "lambda": 0.12, "kappa": 0.025,
                    "M": 1.1, "e0": 0.95, "preconsolidation_pressure": 120000.0
                }
            ]
        })";
    }

    Input::readInputFile(jsonFile.path.string());
    std::vector<Material*> mats = Input::getMaterialList();
    EXPECT_TRUE(mats.size() == 2);
    if (mats.size() == 2) {
        EXPECT_TRUE(mats[0]->getType() == Material::MaterialType::CAMCLAY);
        EXPECT_TRUE(mats[1]->getType() == Material::MaterialType::ORIGINALCAMCLAY);

        auto* mcc = static_cast<CamClay*>(mats[0]);
        auto* occ = static_cast<OriginalCamClay*>(mats[1]);
        EXPECT_NEAR(mcc->getMc(), 1.2, 1e-12);
        EXPECT_NEAR(mcc->getMe(), 0.9, 1e-12);
        EXPECT_NEAR(mcc->getInitialP0(), 150000.0, 1e-6);
        EXPECT_NEAR(occ->getMc(), 1.1, 1e-12);
        EXPECT_NEAR(occ->getMe(), 1.1, 1e-12);
        EXPECT_NEAR(occ->getNu0(), 1.95, 1e-12);
        EXPECT_NEAR(occ->getInitialP0(), 120000.0, 1e-6);

        // Verify state persistence preserves internal variable p0
        Particle pt(Vector3d::Zero(), mcc, Vector3d::Constant(0.5));
        pt.setStress(-150000.0 * Matrix3d::Identity());
        mcc->initializeParticle(&pt);
        pt.setInternalVariable(0, 212345.0);

        TempFile stateFile("mpm_test_camclay_state.json");
        std::vector<Particle*> pts = {&pt};
        States::saveParticleStress(stateFile.path.string(), pts);

        pt.setInternalVariable(0, 100.0);
        States::loadParticleStress(stateFile.path.string(), pts);
        EXPECT_NEAR(mcc->getParticleP0(&pt), 212345.0, 1e-6);

        for (Material* m : mats) delete m;
    }

    ModelSetup::setHydroMechanicalCouplingType(prevCoupling);
    ModelSetup::setTwoPhaseActive(prevTwoPhase);
}
