// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <string>
#include <vector>

#include "TestRunner.h"
#include "Body/Body.h"
#include "Body/BodyGmsh.h"
#include "Input.h"
#include "Loads.h"
#include "Materials/Elastic.h"
#include "Mesh/Mesh.h"
#include "Model.h"
#include "Particle/Particle.h"
#include "Particle/ParticleMixture.h"

namespace {

struct ScopedDensityTestGuard {
    ModelSetup::HydroMechanicalCouplingType prevCoupling;
    bool prevTwoPhase;
    bool prevGravityActive;
    Vector3d prevGravity;

    ScopedDensityTestGuard()
        : prevCoupling(ModelSetup::getHydroMechanicalCouplingType()),
          prevTwoPhase(ModelSetup::getTwoPhaseActive()),
          prevGravityActive(ModelSetup::getGravityActive()),
          prevGravity(ModelSetup::getGravity()) {}

    ~ScopedDensityTestGuard() {
        ModelSetup::setHydroMechanicalCouplingType(prevCoupling);
        ModelSetup::setTwoPhaseActive(prevTwoPhase);
        ModelSetup::setGravityActive(prevGravityActive);
        ModelSetup::setGravity(prevGravity);
        BodyGmsh::resetSharedMesh();
    }
};

struct TempFile {
    std::filesystem::path path;

    explicit TempFile(const std::string& filename)
        : path(std::filesystem::temp_directory_path() / filename) {}

    ~TempFile() {
        std::error_code ec;
        std::filesystem::remove(path, ec);
    }
};

class MockBody : public Body {
public:
    explicit MockBody(std::vector<Particle*> pts) {
        particles = std::move(pts);
    }
    void create(Mesh&, Material*) override {}
    void setMaterialId(int material_id) override { matId = material_id; }
    int getMaterialId() const override { return matId; }
private:
    int matId = 0;
};

void writeSingleTetGmshV41(const std::filesystem::path& path) {
    // Unit right-corner tetrahedron: vertices (0,0,0), (1,0,0), (0,1,0), (0,0,1) => V = 1/6
    std::ofstream out(path, std::ios::out | std::ios::trunc);
    out << "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n";
    out << "$PhysicalNames\n1\n3 1 \"Dam\"\n$EndPhysicalNames\n";
    out << "$Entities\n0 0 0 1\n1 0 0 0 1 1 1 1 1 0\n$EndEntities\n";
    out << "$Nodes\n1 4\n3 1 0 4\n1\n2\n3\n4\n"
        << "0 0 0\n1 0 0\n0 1 0\n0 0 1\n$EndNodes\n";
    out << "$Elements\n1 1\n3 1 4 1\n1 1 2 3 4\n$EndElements\n";
}

} // namespace

TEST_CASE(DensityTwoPhase, SolidMassFluidMassAndDrySaturatedGravity) {
    ScopedDensityTestGuard guard;
    ModelSetup::setHydroMechanicalCouplingType(
        ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);
    ModelSetup::setGravity(Vector3d(0.0, 0.0, -9.81));

    const double rhoS = 2650.0;
    const double rhoF = 1000.0;
    const double n = 0.4;
    const double side = 0.5;
    const double V0 = side * side * side;

    Elastic mat(1, rhoS, 1.0e7, 0.3);
    mat.setDensityFluid(rhoF);
    mat.setPorosity(n);

    auto* pSat = new ParticleMixture(Vector3d(0.0, 0.0, 1.0), &mat, Vector3d::Constant(side));
    auto* pDry = new ParticleMixture(Vector3d(0.0, 0.0, 2.0), &mat, Vector3d::Constant(side));
    pSat->setSaturation(1.0);
    pDry->setSaturation(0.0);

    const double expectedMs = (1.0 - n) * rhoS * V0;
    const double expectedMf = n * rhoF * V0;

    EXPECT_NEAR(pSat->getMass(), expectedMs, 1e-12);
    EXPECT_NEAR(pSat->getMassFluid(), expectedMf, 1e-12);
    EXPECT_NEAR(pSat->getCurrentVolume(), V0, 1e-12);

    MockBody body({pSat, pDry});
    std::vector<Body*> bodies = {&body};
    Loads::setGravity(bodies);

    const double g = -9.81;
    EXPECT_NEAR(pDry->getExternalForce().z(), expectedMs * g, 1e-9);
    EXPECT_NEAR(pDry->getExternalForceFluid()->z(), 0.0, 1e-12);

    EXPECT_NEAR(pSat->getExternalForce().z(), (expectedMs + expectedMf) * g, 1e-9);
    EXPECT_NEAR(pSat->getExternalForceFluid()->z(), expectedMf * g, 1e-9);
}

TEST_CASE(DensityTwoPhase, GrainDensityInvariantAndExactVolumeTracking) {
    ScopedDensityTestGuard guard;
    ModelSetup::setHydroMechanicalCouplingType(
        ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);

    const double rhoS = 2650.0;
    const double rhoF = 1000.0;
    const double n0 = 0.4;
    const double side = 0.5;
    const double V0 = side * side * side;

    Elastic mat(1, rhoS, 1.0e7, 0.3);
    mat.setDensityFluid(rhoF);
    mat.setPorosity(n0);

    // Two-phase: incompressible grain density, exact V = m_s / ((1 - n) * rho_s) == J * V0
    auto* pMix = new ParticleMixture(Vector3d::Zero(), &mat, Vector3d::Constant(side));

    // Compaction: J = 0.8
    const double jComp = 0.8;
    const double fComp = std::cbrt(jComp);
    pMix->setDeformationGradient(Matrix3d::Identity() * fComp);
    pMix->setStrainIncrement(Matrix3d::Identity() * (-0.05));
    pMix->updateDensity();
    pMix->updatePorosity();

    EXPECT_NEAR(pMix->getDensity(), rhoS, 1e-12);
    EXPECT_NEAR(pMix->getPorosity(), 1.0 - (1.0 - n0) / jComp, 1e-12);
    EXPECT_NEAR(pMix->getCurrentVolume(), jComp * V0, 1e-12);

    // Dilation: J = 1.25
    const double jDil = 1.25;
    const double fDil = std::cbrt(jDil);
    pMix->setDeformationGradient(Matrix3d::Identity() * fDil);
    pMix->setStrainIncrement(Matrix3d::Identity() * 0.05);
    pMix->updateDensity();
    pMix->updatePorosity();

    EXPECT_NEAR(pMix->getDensity(), rhoS, 1e-12);
    EXPECT_NEAR(pMix->getPorosity(), 1.0 - (1.0 - n0) / jDil, 1e-12);
    EXPECT_NEAR(pMix->getCurrentVolume(), jDil * V0, 1e-12);

    // Dry mixture particle (above phreatic surface, S = 0): grain density stays
    // constant while porosity and current volume still track J * V0
    auto* pDry = new ParticleMixture(Vector3d::Zero(), &mat, Vector3d::Constant(side));
    pDry->setSaturation(0.0);
    pDry->setDeformationGradient(Matrix3d::Identity() * fComp);
    pDry->setStrainIncrement(Matrix3d::Identity() * (-0.05));
    pDry->updateDensity();
    pDry->updatePorosity();
    pDry->updatePressure(1.0e-3);
    EXPECT_NEAR(pDry->getDensity(), rhoS, 1e-12);
    EXPECT_NEAR(pDry->getPorosity(), 1.0 - (1.0 - n0) / jComp, 1e-12);
    EXPECT_NEAR(pDry->getCurrentVolume(), jComp * V0, 1e-12);
    EXPECT_NEAR(pDry->getPressureFluid(), 0.0, 1e-12);

    // Single-phase: updateDensity() continues scaling bulk density as before
    Elastic matSingle(2, 1900.0, 1.0e7, 0.3);
    auto* pSingle = new Particle(Vector3d::Zero(), &matSingle, Vector3d::Constant(side));
    pSingle->setStrainIncrement(Matrix3d::Identity() * 0.02); // volStrainInc = 0.06
    pSingle->updateDensity();
    EXPECT_NEAR(pSingle->getDensity(), 1900.0 / 1.06, 1e-9);

    delete pMix;
    delete pDry;
    delete pSingle;
}

TEST_CASE(DensityTwoPhase, BodyGmshTwoPhaseMassAndFluidVolume) {
    ScopedDensityTestGuard guard;
    ModelSetup::setHydroMechanicalCouplingType(
        ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);

    TempFile meshFile("mpm_test_single_tet.msh");
    writeSingleTetGmshV41(meshFile.path);

    const double rhoS = 2700.0;
    const double rhoF = 1000.0;
    const double n = 0.35;
    const double tetVol = 1.0 / 6.0;

    Elastic mat(1, rhoS, 1.0e7, 0.3);
    mat.setDensityFluid(rhoF);
    mat.setPorosity(n);

    // Deliberately choose a large background cell (2x2x2 = 8.0) to verify BodyGmsh
    // uses the integration-point volume Vp rather than the background cell volume.
    Mesh bgMesh;
    bgMesh.setCellDimension(Vector3d(2.0, 2.0, 2.0));

    std::map<std::string, int> physMap = {{"Dam", 1}};

    // Barycentric: 1 particle with Vp = 1/6
    BodyGmsh bodyBary(meshFile.path.string(), physMap, "barycentric");
    bodyBary.create(bgMesh, &mat);
    EXPECT_TRUE(bodyBary.getParticles()->size() == 1);
    if (bodyBary.getParticles()->size() == 1) {
        Particle* pb = bodyBary.getParticles()->at(0);
        EXPECT_NEAR(pb->getInitialVolume(), tetVol, 1e-12);
        EXPECT_NEAR(pb->getMass(), (1.0 - n) * rhoS * tetVol, 1e-12);
        EXPECT_NEAR(pb->getMassFluid(), n * rhoF * tetVol, 1e-12);
    }

    BodyGmsh::resetSharedMesh();

    // Gauss: 4 particles each with Vp = 1/24
    BodyGmsh bodyGauss(meshFile.path.string(), physMap, "gauss");
    bodyGauss.create(bgMesh, &mat);
    EXPECT_TRUE(bodyGauss.getParticles()->size() == 4);
    const double vpGauss = tetVol / 4.0;
    for (Particle* pg : *bodyGauss.getParticles()) {
        EXPECT_NEAR(pg->getInitialVolume(), vpGauss, 1e-12);
        EXPECT_NEAR(pg->getMass(), (1.0 - n) * rhoS * vpGauss, 1e-12);
        EXPECT_NEAR(pg->getMassFluid(), n * rhoF * vpGauss, 1e-12);
    }
}

TEST_CASE(DensityTwoPhase, InputDensityAliasesAndSingleVsTwoPhase) {
    ScopedDensityTestGuard guard;

    // 1) Two-phase: legacy "density", preferred "solid_density", and conflicting pair
    {
        ModelSetup::setHydroMechanicalCouplingType(
            ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);

        TempFile inputJson("mpm_test_density_twophase.json");
        {
            std::ofstream out(inputJson.path, std::ios::out | std::ios::trunc);
            out << R"({
                "materials": [
                    {
                        "id": 1, "type": "elastic", "young": 1e7, "poisson": 0.3,
                        "density": 2650.0, "density_fluid": 1000.0, "porosity": 0.35
                    },
                    {
                        "id": 2, "type": "elastic", "young": 1e7, "poisson": 0.3,
                        "solid_density": 2700.0, "density_fluid": 1000.0, "porosity": 0.40
                    },
                    {
                        "id": 3, "type": "elastic", "young": 1e7, "poisson": 0.3,
                        "density": 1800.0, "solid_density": 2750.0,
                        "density_fluid": 1000.0, "porosity": 0.30
                    }
                ]
            })";
        }

        Input::readInputFile(inputJson.path.string());
        std::vector<Material*> mats = Input::getMaterialList();
        EXPECT_TRUE(mats.size() == 3);
        if (mats.size() == 3) {
            EXPECT_NEAR(mats[0]->getDensity(), 2650.0, 1e-12);
            EXPECT_NEAR(mats[1]->getDensity(), 2700.0, 1e-12);
            EXPECT_NEAR(mats[2]->getDensity(), 2750.0, 1e-12);
        }
        for (Material* m : mats) delete m;
    }

    // 2) Single-phase: legacy "density" and preferred "bulk_density" (porosity stays 0)
    {
        ModelSetup::setHydroMechanicalCouplingType(
            ModelSetup::HydroMechanicalCouplingType::NONE);
        ModelSetup::setTwoPhaseActive(false);

        TempFile inputJson("mpm_test_density_singlephase.json");
        {
            std::ofstream out(inputJson.path, std::ios::out | std::ios::trunc);
            out << R"({
                "materials": [
                    {
                        "id": 1, "type": "elastic", "young": 1e7, "poisson": 0.3,
                        "density": 1900.0, "porosity": 0.4
                    },
                    {
                        "id": 2, "type": "elastic", "young": 1e7, "poisson": 0.3,
                        "bulk_density": 1850.0, "density": 2650.0
                    }
                ]
            })";
        }

        Input::readInputFile(inputJson.path.string());
        std::vector<Material*> mats = Input::getMaterialList();
        EXPECT_TRUE(mats.size() == 2);
        if (mats.size() == 2) {
            EXPECT_NEAR(mats[0]->getDensity(), 1900.0, 1e-12);
            EXPECT_NEAR(mats[0]->getPorosity(), 0.0, 1e-12);
            EXPECT_NEAR(mats[1]->getDensity(), 1850.0, 1e-12);
            EXPECT_NEAR(mats[1]->getPorosity(), 0.0, 1e-12);
        }
        for (Material* m : mats) delete m;
    }
}
