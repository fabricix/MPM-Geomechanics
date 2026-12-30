// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "TestRunner.h"
#include "Input.h"
#include "Materials/CASM.h"
#include "Materials/OriginalCamClay.h"
#include "Model.h"
#include "Particle/Particle.h"
#include "States.h"

namespace {

constexpr double kSqrt3 = 1.73205080756887729352;

struct PQ {
    double p;
    double q;
};

PQ compressivePQ(const Matrix3d& mpmStress) {
    const Matrix3d sGeo = -mpmStress;
    const double p = sGeo.trace() / 3.0;
    const Matrix3d dev = sGeo - p * Matrix3d::Identity();
    const double J = std::sqrt(0.5 * dev.squaredNorm());
    return {p, kSqrt3 * J};
}

double casmYield(double p, double q, double M, double p0, double r, double n) {
    return std::pow(q / (M * p), n) + std::log(p / p0) / std::log(r);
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

TEST_CASE(CASM, ElasticIsotropicCompressionAndSwelling) {
    CASM mat(1, 2650.0, 0.3, 0.161, 0.062, 0.888, 0.888, 2.0, 200.0e3, 3.0, 2.0);
    Particle pt(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    const double pInit = 100.0e3;
    pt.setStress(-pInit * Matrix3d::Identity());
    mat.initializeParticle(&pt);

    const double dEv = 0.005;
    pt.setStrainIncrement(-(dEv / 3.0) * Matrix3d::Identity());
    mat.updateStress(&pt);

    const PQ pq1 = compressivePQ(pt.getStress());
    const double pExp = pInit * std::exp((2.0 / 0.062) * dEv);
    EXPECT_NEAR(pq1.p, pExp, 1e-6 * pExp);
    EXPECT_NEAR(pq1.q, 0.0, 1e-6 * pExp);
    EXPECT_NEAR(mat.getParticleP0(&pt), 200.0e3, 1e-6);

    pt.setStrainIncrement((dEv / 3.0) * Matrix3d::Identity());
    mat.updateStress(&pt);
    const PQ pq2 = compressivePQ(pt.getStress());
    EXPECT_NEAR(pq2.p, pInit, 1e-6 * pInit);
    EXPECT_NEAR(mat.getParticleP0(&pt), 200.0e3, 1e-6);
}

TEST_CASE(CASM, IsotropicNormalConsolidationAnalytical) {
    const double lambda = 0.161;
    const double kappa = 0.062;
    const double nu0 = 2.0;
    const double p0Init = 100.0e3;

    CASM mat(1, 2650.0, 0.3, lambda, kappa, 0.888, 0.888, nu0, p0Init, 3.0, 2.0);
    Particle pt(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pt.setStress(-p0Init * Matrix3d::Identity());
    mat.initializeParticle(&pt);

    const double dEv = 0.05;
    pt.setStrainIncrement(-(dEv / 3.0) * Matrix3d::Identity());
    mat.updateStress(&pt);

    const double pExp = p0Init * std::exp((nu0 / lambda) * dEv);
    const PQ pq = compressivePQ(pt.getStress());
    EXPECT_NEAR(pq.p, pExp, 1e-9 * pExp);
    EXPECT_NEAR(pq.q, 0.0, 1e-9 * pExp);
    EXPECT_NEAR(mat.getParticleP0(&pt), pExp, 1e-9 * pExp);
}

TEST_CASE(CASM, LondonClayUndrainedNonAssociatedPeakAndCriticalState) {
    // Yu (1998) London clay parameters (Figs. 8-9)
    const double lambda = 0.161;
    const double kappa = 0.062;
    const double nu = 0.3;
    const double M = 0.888;
    const double r = 3.0;
    const double n = 2.0;
    const double nu0 = 2.0;
    const double p0Init = 100.0e3;

    CASM mat(1, 2650.0, nu, lambda, kappa, M, M, nu0, p0Init, r, n);
    Particle pt(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pt.setStress(-p0Init * Matrix3d::Identity());
    mat.initializeParticle(&pt);

    Matrix3d deGeo = Matrix3d::Zero();
    deGeo(0, 0) = 0.001;
    deGeo(1, 1) = -0.0005;
    deGeo(2, 2) = -0.0005;

    double qPeak = 0.0;
    for (int step = 0; step < 300; ++step) {
        pt.setStrainIncrement(-deGeo);
        mat.updateStress(&pt);
        const PQ pq = compressivePQ(pt.getStress());
        if (pq.q > qPeak) qPeak = pq.q;
    }

    const PQ pqEnd = compressivePQ(pt.getStress());
    const double p0End = mat.getParticleP0(&pt);
    const double bigLambda = (lambda - kappa) / lambda;
    const double pCsExact = p0Init * std::pow(r, -bigLambda);

    // Yield surface satisfied
    EXPECT_NEAR(casmYield(pqEnd.p, pqEnd.q, M, p0End, r, n), 0.0, 1e-8);
    // Converges toward exact analytical critical state p'_cs = p0 * r^(-Lambda)
    EXPECT_NEAR(pqEnd.p, pCsExact, 2e-2 * pCsExact);
    EXPECT_NEAR(pqEnd.q / pqEnd.p, M, 2e-2);
    // Non-associated Rowe flow rule predicts peak strength above final critical state
    EXPECT_TRUE(qPeak > pqEnd.q);
}

TEST_CASE(CASM, RecoversOriginalCamClayForNEquals1AndREqualsE) {
    const double lambda = 0.15;
    const double kappa = 0.03;
    const double nu = 0.30;
    const double M = 1.20;
    const double nu0 = 2.00;
    const double p0Init = 100.0e3;
    const double r = std::exp(1.0);
    const double n = 1.0;

    CASM casm(1, 2650.0, nu, lambda, kappa, M, M, nu0, p0Init, r, n);
    OriginalCamClay occ(2, 2650.0, nu, lambda, kappa, M, M, nu0, p0Init);

    // Check critical-state p_cs = p0 / e identically
    const double pCs = p0Init / std::exp(1.0);
    EXPECT_NEAR(casmYield(pCs, M * pCs, M, p0Init, r, n), 0.0, 1e-12);

    // Verify exact OCC yield locus match across stress ratios
    for (double etaRatio : {0.0, 0.25, 0.5, 0.75, 1.0, 1.25}) {
        const double eta = etaRatio * M;
        const double p = p0Init * std::exp(-eta / M);
        const double q = eta * p;
        const double fCasm = casmYield(p, q, M, p0Init, r, n);
        const double fOcc = q / (M * p) + std::log(p / p0Init);
        EXPECT_NEAR(fCasm, 0.0, 1e-12);
        EXPECT_NEAR(fCasm, fOcc, 1e-12);
    }

    // Same isotropic normal consolidation path
    Particle pCasm(Vector3d::Zero(), &casm, Vector3d::Constant(0.5));
    Particle pOcc(Vector3d::Zero(), &occ, Vector3d::Constant(0.5));
    pCasm.setStress(-p0Init * Matrix3d::Identity());
    pOcc.setStress(-p0Init * Matrix3d::Identity());
    casm.initializeParticle(&pCasm);
    occ.initializeParticle(&pOcc);

    pCasm.setStrainIncrement(-(0.04 / 3.0) * Matrix3d::Identity());
    pOcc.setStrainIncrement(-(0.04 / 3.0) * Matrix3d::Identity());
    casm.updateStress(&pCasm);
    occ.updateStress(&pOcc);
    EXPECT_NEAR(compressivePQ(pCasm.getStress()).p, compressivePQ(pOcc.getStress()).p, 1e-6);
}

TEST_CASE(CASM, OttawaSandUndrainedStaticLiquefaction) {
    // Yu (1998) very loose Ottawa sand (Fig. 20): nu0 = 1.793, p = 475 kPa, Gamma = 1.864
    const double lambda = 0.0168;
    const double kappa = 0.005;
    const double nu = 0.3;
    const double M = 1.19;
    const double nu0 = 1.793;
    const double Gamma = 1.864;
    const double pInit = 475.0e3;
    const double n = 3.0;

    // Reference p = 1 kPa in Yu (1998) Eq. 5
    const double xi0 = nu0 + lambda * std::log(pInit * 1e-3) - Gamma;
    // Yu (1998) p. 648: for very loose sand undrained tests, take xi_R = xi_0 (so p0 = pInit)
    const double xiR = xi0;
    const double r = std::exp(xiR / (lambda - kappa));
    const double p0Init = CASM::preconsolidationFromStateParameter(pInit, xi0, lambda, kappa, r);
    EXPECT_NEAR(p0Init, pInit, 1e-6);

    CASM mat(1, 2650.0, nu, lambda, kappa, M, M, nu0, p0Init, r, n);
    Particle pt(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pt.setStress(-pInit * Matrix3d::Identity());
    mat.initializeParticle(&pt);

    Matrix3d deGeo = Matrix3d::Zero();
    deGeo(0, 0) = 0.00025;
    deGeo(1, 1) = -0.000125;
    deGeo(2, 2) = -0.000125;

    double qPeak = 0.0;
    double epsPeak = 0.0;
    for (int step = 1; step <= 200; ++step) {
        pt.setStrainIncrement(-deGeo);
        mat.updateStress(&pt);
        const PQ pq = compressivePQ(pt.getStress());
        if (pq.q > qPeak) {
            qPeak = pq.q;
            epsPeak = step * 0.00025;
        }
    }

    const PQ pqEnd = compressivePQ(pt.getStress());
    // Very loose sand hits a sharp early peak (< 1.5% axial strain) then strongly strain-softens
    EXPECT_TRUE(qPeak > 180.0e3 && qPeak < 280.0e3);
    EXPECT_TRUE(epsPeak < 0.015);
    EXPECT_TRUE(pqEnd.q < 0.7 * qPeak);
    EXPECT_NEAR(pqEnd.q / pqEnd.p, M, 0.05);
}

TEST_CASE(CASM, LodeAngleExtensionVsCompression) {
    const double Mc = 1.2;
    const double Me = 0.8;
    const double r = 3.0;
    const double n = 2.0;
    const double p0Init = 100.0e3;

    CASM mat(1, 2650.0, 0.3, 0.15, 0.03, Mc, Me, 2.0, p0Init, r, n);
    Particle pComp(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    Particle pExt(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pComp.setStress(-p0Init * Matrix3d::Identity());
    pExt.setStress(-p0Init * Matrix3d::Identity());
    mat.initializeParticle(&pComp);
    mat.initializeParticle(&pExt);

    Matrix3d deComp = Matrix3d::Zero();
    deComp(0, 0) = 0.001;
    deComp(1, 1) = -0.0005;
    deComp(2, 2) = -0.0005;
    Matrix3d deExt = -deComp;

    for (int step = 0; step < 40; ++step) {
        pComp.setStrainIncrement(-deComp);
        pExt.setStrainIncrement(-deExt);
        mat.updateStress(&pComp);
        mat.updateStress(&pExt);
    }

    const PQ ic = compressivePQ(pComp.getStress());
    const PQ ie = compressivePQ(pExt.getStress());
    const double p0c = mat.getParticleP0(&pComp);
    const double p0e = mat.getParticleP0(&pExt);

    EXPECT_NEAR(casmYield(ic.p, ic.q, Mc, p0c, r, n), 0.0, 1e-7);
    EXPECT_NEAR(casmYield(ie.p, ie.q, Me, p0e, r, n), 0.0, 1e-7);
    EXPECT_TRUE((ic.q / ic.p) > (ie.q / ie.p));
}

TEST_CASE(CASM, InputParsingAndStatePersistenceRoundTrip) {
    const auto prevCoupling = ModelSetup::getHydroMechanicalCouplingType();
    const bool prevTwoPhase = ModelSetup::getTwoPhaseActive();
    ModelSetup::setHydroMechanicalCouplingType(ModelSetup::HydroMechanicalCouplingType::NONE);
    ModelSetup::setTwoPhaseActive(false);

    TempFile jsonFile("mpm_test_casm_input.json");
    {
        std::ofstream out(jsonFile.path, std::ios::out | std::ios::trunc);
        out << R"({
            "materials": [
                {
                    "id": 1, "type": "casm", "density": 2000.0,
                    "poisson": 0.3, "lambda": 0.161, "kappa": 0.062,
                    "Mc": 0.888, "Me": 0.70, "nu0": 2.0, "p0": 150000.0,
                    "r": 3.0, "n": 2.0
                },
                {
                    "id": 2, "type": "casm", "bulk_density": 1900.0,
                    "mu": 0.3, "lambda": 0.024, "kappa": 0.008,
                    "M": 1.29, "e0": 0.80, "xi_R": 0.075, "n": 2.0,
                    "xi0": 0.025, "p_init": 200000.0
                }
            ]
        })";
    }

    Input::readInputFile(jsonFile.path.string());
    std::vector<Material*> mats = Input::getMaterialList();
    EXPECT_TRUE(mats.size() == 2);
    if (mats.size() == 2) {
        EXPECT_TRUE(mats[0]->getType() == Material::MaterialType::CASM);
        EXPECT_TRUE(mats[1]->getType() == Material::MaterialType::CASM);

        auto* clay = static_cast<CASM*>(mats[0]);
        auto* sand = static_cast<CASM*>(mats[1]);
        EXPECT_NEAR(clay->getSpacingRatio(), 3.0, 1e-12);
        EXPECT_NEAR(clay->getStressStateExponent(), 2.0, 1e-12);
        EXPECT_NEAR(clay->getInitialP0(), 150000.0, 1e-6);

        EXPECT_NEAR(sand->getNu0(), 1.80, 1e-12);
        EXPECT_NEAR(sand->getMe(), 1.29, 1e-12);
        EXPECT_NEAR(sand->getReferenceStateParameter(), 0.075, 1e-12);
        const double expectedP0 = CASM::preconsolidationFromStateParameter(200000.0, 0.025, 0.024, 0.008, sand->getSpacingRatio());
        EXPECT_NEAR(sand->getInitialP0(), expectedP0, 1e-6);

        Particle pt(Vector3d::Zero(), clay, Vector3d::Constant(0.5));
        pt.setStress(-150000.0 * Matrix3d::Identity());
        clay->initializeParticle(&pt);
        pt.setInternalVariable(0, 187654.0);

        TempFile stateFile("mpm_test_casm_state.json");
        std::vector<Particle*> pts = {&pt};
        States::saveParticleStress(stateFile.path.string(), pts);

        pt.setInternalVariable(0, 100.0);
        States::loadParticleStress(stateFile.path.string(), pts);
        EXPECT_NEAR(clay->getParticleP0(&pt), 187654.0, 1e-6);

        for (Material* m : mats) delete m;
    }

    ModelSetup::setHydroMechanicalCouplingType(prevCoupling);
    ModelSetup::setTwoPhaseActive(prevTwoPhase);
}
