// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "TestRunner.h"
#include "Input.h"
#include "Model.h"
#include "TerrainContact.h"
#include "Materials/Elastic.h"
#include "Mesh/Mesh.h"
#include "Mesh/STLReader.h"
#include "Particle/Particle.h"
#include "Particle/ParticleMixture.h"
#include "Shape/ShapeLinear.h"

namespace {

struct TempFile {
    std::filesystem::path path;

    TempFile(const std::string& filename, const std::string& content)
        : path(std::filesystem::temp_directory_path() / filename) {
        std::ofstream out(path, std::ios::out | std::ios::trunc);
        out << content;
    }

    ~TempFile() {
        std::error_code ec;
        std::filesystem::remove(path, ec);
    }
};

struct ScopedCerrCapture {
    std::ostringstream buffer;
    std::streambuf* prevBuf;

    ScopedCerrCapture() : prevBuf(std::cerr.rdbuf(buffer.rdbuf())) {}
    ~ScopedCerrCapture() { std::cerr.rdbuf(prevBuf); }
    std::string str() const { return buffer.str(); }
};

struct ScopedSeismicFlag {
    bool prev;
    bool prevTwoPhase;
    ModelSetup::HydroMechanicalCouplingType prevCoupling;
    ScopedSeismicFlag()
        : prev(ModelSetup::getSeismicAnalysisActive()),
          prevTwoPhase(ModelSetup::getTwoPhaseActive()),
          prevCoupling(ModelSetup::getHydroMechanicalCouplingType()) {
        ModelSetup::setSeismicAnalysisActive(false);
        ModelSetup::setHydroMechanicalCouplingType(ModelSetup::HydroMechanicalCouplingType::NONE);
        ModelSetup::setTwoPhaseActive(false);
    }
    ~ScopedSeismicFlag() {
        ModelSetup::setSeismicAnalysisActive(prev);
        ModelSetup::setHydroMechanicalCouplingType(prevCoupling);
        ModelSetup::setTwoPhaseActive(prevTwoPhase);
    }
};

void buildSimpleTerrainSetup(const std::string& stlPath,
                             STLReader& stl,
                             Mesh& mesh) {
    EXPECT_TRUE(stl.read(stlPath));
    stl.recalculateNormals();

    mesh.setOrigin(0.0, 0.0, 0.0);
    mesh.setCellDimension(1.0, 1.0, 1.0);
    mesh.setNumCells(4, 4, 4);
    mesh.setNumGhosts(2);
    mesh.createGrid(/*is_two_phase_simulation=*/false);
    mesh.computeNodeVolumes();
}

const char* kFlatPlaneStl = R"(solid flat_terrain
  facet normal 0 0 1
    outer loop
      vertex 0 0 1
      vertex 4 0 1
      vertex 4 4 1
    endloop
  endfacet
  facet normal 0 0 1
    outer loop
      vertex 0 0 1
      vertex 4 4 1
      vertex 0 4 1
    endloop
  endfacet
endsolid flat_terrain
)";

} // namespace

TEST_CASE(TerrainContactFixed, InputParsingDefaultTrueFalse) {
    {
        TempFile json("mpm_tc_default.json", R"({
            "terrain_contact": { "active": true, "stl_mesh": "topo.stl", "friction": 0.2 }
        })");
        Input::readInputFile(json.path.string());
        EXPECT_TRUE(!Input::getTerrainContactFixed());
    }
    {
        TempFile json("mpm_tc_true.json", R"({
            "terrain_contact": { "active": true, "stl_mesh": "topo.stl", "friction": 0.2, "fixed": true }
        })");
        Input::readInputFile(json.path.string());
        EXPECT_TRUE(Input::getTerrainContactFixed());
    }
    {
        TempFile json("mpm_tc_false.json", R"({
            "terrain_contact": { "active": true, "stl_mesh": "topo.stl", "friction": 0.2, "fixed": false }
        })");
        Input::readInputFile(json.path.string());
        EXPECT_TRUE(!Input::getTerrainContactFixed());
    }
}

TEST_CASE(TerrainContactFixed, ArrestsApproachingAndReboundingParticlesWithZeroFriction) {
    ScopedSeismicFlag guard;
    TempFile stlFile("mpm_tc_fixed_plane.stl", kFlatPlaneStl);

    STLReader stl;
    Mesh mesh;
    buildSimpleTerrainSetup(stlFile.path.string(), stl, mesh);

    TerrainContact tc(&stl, /*friction=*/0.0);
    tc.setDistanceThreshold(1.5);
    tc.enableFixedContact(true);
    tc.computeDistanceLevelSetFunction(&mesh);

    Elastic mat(1, 2000.0, 1.0e7, 0.3);
    auto* pApproach = new Particle(Vector3d(2.0, 2.0, 1.2), &mat, Vector3d::Constant(0.5));
    auto* pRebound  = new Particle(Vector3d(2.0, 2.0, 1.2), &mat, Vector3d::Constant(0.5));

    const Vector3d vApproach(2.5, -1.0, -3.0);
    const Vector3d vRebound(1.5, 0.5, 2.0);
    const double dt = 0.01;

    for (auto* p : {pApproach, pRebound}) {
        p->setActive(true);
        p->setShape(new ShapeLinear());
        p->updateContributionNodes(&mesh);
    }
    pApproach->setVelocity(vApproach);
    pRebound->setVelocity(vRebound);

    std::vector<Particle*> particles = {pApproach, pRebound};
    tc.apply(&mesh, &particles, dt);

    EXPECT_TRUE(tc.isFixedContactEnabled());
    EXPECT_EQ(tc.getContactPairs().size(), 2u);

    // Approaching particle completely arrested with exact reaction forces
    EXPECT_NEAR(pApproach->getVelocity().norm(), 0.0, 1e-12);
    const double m = pApproach->getMass();
    EXPECT_NEAR(pApproach->getContactNormalForce().z(), -m * vApproach.z() / dt, 1e-8 * m / dt);
    EXPECT_NEAR(pApproach->getContactTangentialForce().x(), -m * vApproach.x() / dt, 1e-8 * m / dt);
    EXPECT_NEAR(pApproach->getContactTangentialForce().y(), -m * vApproach.y() / dt, 1e-8 * m / dt);

    // Rebounding particle also completely arrested (no separation during stress initialization)
    EXPECT_NEAR(pRebound->getVelocity().norm(), 0.0, 1e-12);
    EXPECT_NEAR(pRebound->getContactNormalForce().z(), -m * vRebound.z() / dt, 1e-8 * m / dt);
    EXPECT_NEAR(pRebound->getContactTangentialForce().x(), -m * vRebound.x() / dt, 1e-8 * m / dt);

    delete pApproach;
    delete pRebound;
}

TEST_CASE(TerrainContactFixed, DisabledFixedPreservesCoulombBehavior) {
    ScopedSeismicFlag guard;
    TempFile stlFile("mpm_tc_coulomb_plane.stl", kFlatPlaneStl);

    STLReader stl;
    Mesh mesh;
    buildSimpleTerrainSetup(stlFile.path.string(), stl, mesh);

    TerrainContact tc(&stl, /*friction=*/0.0);
    tc.setDistanceThreshold(1.5);
    tc.enableFixedContact(false);
    tc.computeDistanceLevelSetFunction(&mesh);

    Elastic mat(1, 2000.0, 1.0e7, 0.3);
    auto* pApproach = new Particle(Vector3d(2.0, 2.0, 1.2), &mat, Vector3d::Constant(0.5));
    auto* pRebound  = new Particle(Vector3d(2.0, 2.0, 1.2), &mat, Vector3d::Constant(0.5));

    const Vector3d vApproach(2.5, 0.0, -3.0);
    const Vector3d vRebound(1.5, 0.0, 2.0);
    const double dt = 0.01;

    for (auto* p : {pApproach, pRebound}) {
        p->setActive(true);
        p->setShape(new ShapeLinear());
        p->updateContributionNodes(&mesh);
    }
    pApproach->setVelocity(vApproach);
    pRebound->setVelocity(vRebound);

    std::vector<Particle*> particles = {pApproach, pRebound};
    tc.apply(&mesh, &particles, dt);

    // Frictionless contact cancels normal approach velocity but preserves tangential slip
    EXPECT_NEAR(pApproach->getVelocity().x(), vApproach.x(), 1e-12);
    EXPECT_NEAR(pApproach->getVelocity().z(), 0.0, 1e-12);
    EXPECT_NEAR(pApproach->getContactTangentialForce().norm(), 0.0, 1e-12);

    // Rebounding particle untouched when fixed=false
    EXPECT_NEAR((pRebound->getVelocity() - vRebound).norm(), 0.0, 1e-12);

    delete pApproach;
    delete pRebound;
}

TEST_CASE(TerrainContactFixed, DistanceThresholdFactorAndLegacyCompatibility) {
    {
        TempFile json("mpm_tc_dt_unset.json", R"({
            "terrain_contact": { "active": true, "stl_mesh": "topo.stl" }
        })");
        Input::readInputFile(json.path.string());
        EXPECT_NEAR(Input::getDistanceThreshold(), 0.0, 1e-12);
    }
    {
        TempFile json("mpm_tc_dt_factor.json", R"({
            "terrain_contact": { "active": true, "stl_mesh": "topo.stl", "distance_threshold_factor": 1.5 }
        })");
        Input::readInputFile(json.path.string());
        EXPECT_NEAR(Input::getDistanceThreshold(), 1.5, 1e-12);
    }
    {
        TempFile json("mpm_tc_dt_legacy.json", R"({
            "terrain_contact": { "active": true, "stl_mesh": "topo.stl", "distance_threshold": 0.75 }
        })");
        Input::readInputFile(json.path.string());
        EXPECT_NEAR(Input::getDistanceThreshold(), 0.75, 1e-12);
    }
    {
        TempFile json("mpm_tc_dt_both.json", R"({
            "terrain_contact": {
                "active": true,
                "stl_mesh": "topo.stl",
                "distance_threshold_factor": 1.25,
                "distance_threshold": 0.5
            }
        })");
        Input::readInputFile(json.path.string());
        ScopedCerrCapture cerrCapture;
        EXPECT_NEAR(Input::getDistanceThreshold(), 1.25, 1e-12);
        EXPECT_TRUE(cerrCapture.str().find("distance_threshold_factor") != std::string::npos);
    }
}

TEST_CASE(TerrainContactFixed, FixedContactArrestsFluidVelocityInTwoPhase) {
    ScopedSeismicFlag guard;
    ModelSetup::setHydroMechanicalCouplingType(
        ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);
    TempFile stlFile("mpm_tc_fluid_fixed.stl", kFlatPlaneStl);

    STLReader stl;
    Mesh mesh;
    buildSimpleTerrainSetup(stlFile.path.string(), stl, mesh);

    TerrainContact tc(&stl, /*friction=*/0.0);
    tc.setDistanceThreshold(1.5);
    tc.enableFixedContact(true);
    tc.computeDistanceLevelSetFunction(&mesh);

    Elastic mat(1, 2600.0, 1.0e7, 0.3);
    mat.setDensityFluid(1000.0);
    mat.setPorosity(0.35);

    auto* pSat = new ParticleMixture(Vector3d(2.0, 2.0, 1.2), &mat, Vector3d::Constant(0.5));
    auto* pDry = new ParticleMixture(Vector3d(2.0, 2.0, 1.2), &mat, Vector3d::Constant(0.5));
    pSat->setSaturation(1.0);
    pDry->setSaturation(0.0);

    const Vector3d vfInit(1.2, -0.4, -2.5);
    for (auto* p : {pSat, pDry}) {
        p->setActive(true);
        p->setShape(new ShapeLinear());
        p->updateContributionNodes(&mesh);
        p->setVelocity(Vector3d(0.5, 0.0, -1.0));
        p->setVelocityFluid(vfInit);
    }

    std::vector<Particle*> particles = {pSat, pDry};
    tc.apply(&mesh, &particles, 0.01);

    // Saturated particle: both solid and fluid fully arrested
    EXPECT_NEAR(pSat->getVelocity().norm(), 0.0, 1e-12);
    EXPECT_NEAR(pSat->getVelocityFluid()->norm(), 0.0, 1e-12);

    // Dry particle (S = 0): solid arrested, fluid velocity left untouched
    EXPECT_NEAR(pDry->getVelocity().norm(), 0.0, 1e-12);
    EXPECT_NEAR((*pDry->getVelocityFluid() - vfInit).norm(), 0.0, 1e-12);

    delete pSat;
    delete pDry;
}

TEST_CASE(TerrainContactFixed, SlidingContactImpermeableFluidAllowsTangentialFlow) {
    ScopedSeismicFlag guard;
    ModelSetup::setHydroMechanicalCouplingType(
        ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);
    TempFile stlFile("mpm_tc_fluid_slide.stl", kFlatPlaneStl);

    STLReader stl;
    Mesh mesh;
    buildSimpleTerrainSetup(stlFile.path.string(), stl, mesh);

    TerrainContact tc(&stl, /*friction=*/0.2);
    tc.setDistanceThreshold(1.5);
    tc.enableFixedContact(false);
    tc.computeDistanceLevelSetFunction(&mesh);

    Elastic mat(1, 2600.0, 1.0e7, 0.3);
    mat.setDensityFluid(1000.0);
    mat.setPorosity(0.35);

    auto* p = new ParticleMixture(Vector3d(2.0, 2.0, 1.2), &mat, Vector3d::Constant(0.5));
    p->setSaturation(1.0);
    p->setActive(true);
    p->setShape(new ShapeLinear());
    p->updateContributionNodes(&mesh);

    // Solid is rebounding upward (v_s.z > 0), while fluid pushes downward into terrain (v_f.z < 0)
    const Vector3d vsInit(0.3, 0.0, 1.0);
    const Vector3d vfInit(1.5, -0.5, -2.0);
    p->setVelocity(vsInit);
    p->setVelocityFluid(vfInit);

    std::vector<Particle*> particles = {p};
    tc.apply(&mesh, &particles, 0.01);

    // Solid rebounding untouched
    EXPECT_NEAR((p->getVelocity() - vsInit).norm(), 0.0, 1e-12);

    // Fluid normal penetration canceled, tangential seepage velocity preserved
    EXPECT_NEAR(p->getVelocityFluid()->x(), vfInit.x(), 1e-12);
    EXPECT_NEAR(p->getVelocityFluid()->y(), vfInit.y(), 1e-12);
    EXPECT_NEAR(p->getVelocityFluid()->z(), 0.0, 1e-12);

    delete p;
}
