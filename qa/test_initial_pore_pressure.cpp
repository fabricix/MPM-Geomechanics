// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "TestRunner.h"
#include "Input.h"
#include "Loads.h"
#include "Model.h"
#include "Interpolation.h"
#include "Materials/Elastic.h"
#include "Body/BodyParticle.h"
#include "Particle/ParticleMixture.h"
#include "Mesh/Mesh.h"
#include "Mesh/NodeMixture.h"
#include "Shape/ShapeLinear.h"

namespace {

Elastic makeFluidMaterial(int id, double rho_s, double rho_f, double n0, double g_ref = 9.81) {
    Elastic mat(id, rho_s, /*young=*/1.0e7, /*poisson=*/0.3);
    mat.setDensityFluid(rho_f);
    mat.setPorosity(n0);
    mat.setBulkModulusFluid(2.0e9);
    mat.setHydraulicConductivity(Vector3d::Constant(1.0e-4));
    mat.setReferenceGravity(g_ref);
    return mat;
}

struct ScopedHydroState {
    ModelSetup::HydroMechanicalCouplingType prevCoupling;
    bool prevTwoPhase;
    bool prevGravityActive;
    Vector3d prevGravity;
    ModelSetup::InterpolationFunctionType prevShape;

    ScopedHydroState()
        : prevCoupling(ModelSetup::getHydroMechanicalCouplingType()),
          prevTwoPhase(ModelSetup::getTwoPhaseActive()),
          prevGravityActive(ModelSetup::getGravityActive()),
          prevGravity(ModelSetup::getGravity()),
          prevShape(ModelSetup::getInterpolationFunction()) {}

    ~ScopedHydroState() {
        ModelSetup::setHydroMechanicalCouplingType(prevCoupling);
        ModelSetup::setTwoPhaseActive(prevTwoPhase);
        ModelSetup::setGravityActive(prevGravityActive);
        ModelSetup::setGravity(prevGravity);
        ModelSetup::setInterpolationFunction(prevShape);
    }
};

struct TempJsonFile {
    std::filesystem::path path;

    TempJsonFile(const std::string& filename, const std::string& content)
        : path(std::filesystem::temp_directory_path() / filename) {
        std::ofstream out(path, std::ios::out | std::ios::trunc);
        out << content;
    }

    ~TempJsonFile() {
        std::error_code ec;
        std::filesystem::remove(path, ec);
    }
};

} // namespace

// -----------------------------------------------------------------------------
// 1. Horizontal plane phreatic surface: exact hydrostatic profile and clamping
// -----------------------------------------------------------------------------
TEST_CASE(InitialPorePressure, PlaneHorizontalHydrostatic) {
    const double rho_f = 1000.0;
    const double g = 9.81;
    const double zw = 10.0;

    Loads::PhreaticSurface surf;
    surf.type = Loads::PhreaticSurfaceType::PLANE;
    surf.referencePoint = Vector3d(0.0, 0.0, zw);
    surf.slopeX = 0.0;
    surf.slopeY = 0.0;
    EXPECT_TRUE(Loads::fitPhreaticSurface(surf));

    // Below water table
    EXPECT_NEAR(Loads::computeHydrostaticPressure(surf, Vector3d(5.0, -3.0, 2.5), rho_f, g),
                rho_f * g * (zw - 2.5), 1e-9);
    // On water table
    EXPECT_NEAR(Loads::computeHydrostaticPressure(surf, Vector3d(12.0, 4.0, zw), rho_f, g),
                0.0, 1e-12);
    // Above water table (clamped to 0)
    EXPECT_NEAR(Loads::computeHydrostaticPressure(surf, Vector3d(1.0, 2.0, 15.0), rho_f, g),
                0.0, 1e-12);
}

// -----------------------------------------------------------------------------
// 2. Inclined 3D plane defined by 3 non-collinear points
// -----------------------------------------------------------------------------
TEST_CASE(InitialPorePressure, PlaneInclinedFromThreePoints) {
    const double rho_f = 1050.0;
    const double g = 9.81;

    // z_w(x, y) = 12 - 0.1*x + 0.05*y
    Loads::PhreaticSurface surf;
    surf.type = Loads::PhreaticSurfaceType::PLANE;
    surf.controlPoints = {
        Vector3d(0.0, 0.0, 12.0),
        Vector3d(20.0, 0.0, 10.0),
        Vector3d(0.0, 20.0, 13.0)
    };
    EXPECT_TRUE(Loads::fitPhreaticSurface(surf));

    const Vector3d pt(10.0, 8.0, 5.0);
    const double expected_zw = 12.0 - 0.1 * pt.x() + 0.05 * pt.y();
    EXPECT_NEAR(Loads::evaluatePhreaticElevation(surf, pt.x(), pt.y()), expected_zw, 1e-12);
    EXPECT_NEAR(Loads::computeHydrostaticPressure(surf, pt, rho_f, g),
                rho_f * g * (expected_zw - pt.z()), 1e-8);
}

// -----------------------------------------------------------------------------
// 3. 3D Quadratic/Parabolic surface: direct coefficients & UTM-offset fitting
// -----------------------------------------------------------------------------
TEST_CASE(InitialPorePressure, QuadraticSurfaceCoefficientsAndFitting) {
    // Direct global coefficients: z_w = 12 - 0.05*x + 0.02*y - 0.002*x^2 + 0.001*x*y - 0.001*y^2
    Loads::PhreaticSurface direct;
    direct.type = Loads::PhreaticSurfaceType::QUADRATIC;
    direct.quadraticCoeffs = {12.0, -0.05, 0.02, -0.002, 0.001, -0.001};
    EXPECT_TRUE(Loads::fitPhreaticSurface(direct));

    const double qx = 15.0;
    const double qy = -6.0;
    const double expected_direct = 12.0 - 0.05 * qx + 0.02 * qy
                                 - 0.002 * qx * qx + 0.001 * qx * qy - 0.001 * qy * qy;
    EXPECT_NEAR(Loads::evaluatePhreaticElevation(direct, qx, qy), expected_direct, 1e-12);

    // Least-squares fit with large UTM-style horizontal offset
    const double x0 = 500000.0;
    const double y0 = 7500000.0;
    auto exactZ = [x0, y0](double x, double y) {
        const double dx = x - x0;
        const double dy = y - y0;
        return 850.0 - 0.08 * dx + 0.02 * dy - 0.0015 * dx * dx + 0.0005 * dx * dy - 0.0008 * dy * dy;
    };

    Loads::PhreaticSurface fitted;
    fitted.type = Loads::PhreaticSurfaceType::QUADRATIC;
    for (double dx : {0.0, 20.0, 40.0}) {
        for (double dy : {0.0, 15.0, 30.0}) {
            fitted.controlPoints.emplace_back(x0 + dx, y0 + dy, exactZ(x0 + dx, y0 + dy));
        }
    }
    EXPECT_TRUE(Loads::fitPhreaticSurface(fitted));

    const double tx = x0 + 27.5;
    const double ty = y0 + 11.2;
    EXPECT_NEAR(Loads::evaluatePhreaticElevation(fitted, tx, ty), exactZ(tx, ty), 1e-9);
}

// -----------------------------------------------------------------------------
// 4. 3D Thin-Plate Spline (RBF) for curved tailings dam phreatic surface
// -----------------------------------------------------------------------------
TEST_CASE(InitialPorePressure, RbfThinPlateSplineCurvedDam) {
    // Upstream high pond (x=0) sloping smoothly down toward downstream toe (x=40)
    Loads::PhreaticSurface rbf;
    rbf.type = Loads::PhreaticSurfaceType::RBF;
    rbf.smoothing = 0.0;
    rbf.controlPoints = {
        Vector3d(0.0,  0.0, 15.0),
        Vector3d(15.0, 0.0, 14.0),
        Vector3d(30.0, 0.0, 9.5),
        Vector3d(40.0, 0.0, 3.0),
        Vector3d(0.0,  20.0, 14.8),
        Vector3d(15.0, 20.0, 13.7),
        Vector3d(30.0, 20.0, 9.1),
        Vector3d(40.0, 20.0, 2.8)
    };
    EXPECT_TRUE(Loads::fitPhreaticSurface(rbf));

    // Exact interpolation at every control point
    for (const auto& pt : rbf.controlPoints) {
        EXPECT_NEAR(Loads::evaluatePhreaticElevation(rbf, pt.x(), pt.y()), pt.z(), 1e-9);
    }

    // Smooth monotonic drawdown along mid-section (y = 10)
    const double z_up = Loads::evaluatePhreaticElevation(rbf, 5.0, 10.0);
    const double z_mid = Loads::evaluatePhreaticElevation(rbf, 22.0, 10.0);
    const double z_toe = Loads::evaluatePhreaticElevation(rbf, 36.0, 10.0);
    EXPECT_TRUE(z_up > z_mid && z_mid > z_toe);
    EXPECT_TRUE(z_up < 15.2 && z_toe > 2.5);

    // Exact reproduction of an inclined plane
    Loads::PhreaticSurface rbfPlane;
    rbfPlane.type = Loads::PhreaticSurfaceType::RBF;
    rbfPlane.controlPoints = {
        Vector3d(0.0,  0.0, 10.0),
        Vector3d(10.0, 0.0,  8.0),
        Vector3d(0.0,  10.0, 11.0),
        Vector3d(10.0, 10.0,  9.0)
    };
    EXPECT_TRUE(Loads::fitPhreaticSurface(rbfPlane));
    EXPECT_NEAR(Loads::evaluatePhreaticElevation(rbfPlane, 4.0, 6.0), 10.0 - 0.2 * 4.0 + 0.1 * 6.0, 1e-10);
}

// -----------------------------------------------------------------------------
// 5. JSON input parsing (3 surface types + legacy uniform pressure)
// -----------------------------------------------------------------------------
TEST_CASE(InitialPorePressure, JsonInputParsingAndLegacyCompatibility) {
    ScopedHydroState guard;
    ModelSetup::setGravityActive(true);
    ModelSetup::setGravity(Vector3d(0.0, 0.0, -9.81));

    const std::string jsonContent = R"({
        "initial_pressure_material": [
            {
                "material_id": 1,
                "phreatic_surface": {
                    "type": "plane",
                    "point": [0.0, 0.0, 10.0],
                    "slope_x": -0.1,
                    "slope_y": 0.0
                }
            },
            {
                "material_id": 2,
                "pressure": 5000.0
            },
            {
                "material_id": 3,
                "fluid_density": 1200.0,
                "gravity": 10.0,
                "phreatic_surface": {
                    "type": "parabolic",
                    "coefficients": [8.0, 0.0, 0.0, -0.01, 0.0, 0.0]
                }
            },
            {
                "material_id": 4,
                "phreatic_surface": {
                    "type": "tps",
                    "points": [
                        [0.0, 0.0, 6.0],
                        [10.0, 0.0, 4.0],
                        [0.0, 10.0, 6.0],
                        [10.0, 10.0, 4.0]
                    ]
                }
            }
        ]
    })";

    TempJsonFile tmp("mpm_initial_pp_test.json", jsonContent);
    Input::readInputFile(tmp.path.string());

    auto entries = Input::getInitialPressureMaterial();
    EXPECT_EQ(entries.size(), 4u);

    Elastic mat1 = makeFluidMaterial(1, 2600.0, 1000.0, 0.35);
    Elastic mat2 = makeFluidMaterial(2, 2600.0, 1000.0, 0.35);
    Elastic mat3 = makeFluidMaterial(3, 2600.0, 1000.0, 0.35);
    Elastic mat4 = makeFluidMaterial(4, 2600.0, 1000.0, 0.35);

    auto* p1 = new ParticleMixture(Vector3d(10.0, 0.0, 4.0), &mat1, Vector3d::Constant(0.5));
    auto* p2 = new ParticleMixture(Vector3d(1.0, 2.0, 3.0), &mat2, Vector3d::Constant(0.5));
    auto* p3 = new ParticleMixture(Vector3d(10.0, 0.0, 2.0), &mat3, Vector3d::Constant(0.5));
    auto* p4 = new ParticleMixture(Vector3d(5.0, 5.0, 1.0), &mat4, Vector3d::Constant(0.5));

    BodyParticle body;
    body.setParticles({p1, p2, p3, p4});
    std::vector<Body*> bodies = {&body};

    Loads::setInitialPorePressureMaterial(bodies, entries);

    // mat1: z_w(10,0) = 9.0, p = 1000 * 9.81 * (9 - 4)
    EXPECT_NEAR(p1->getPressureFluid(), 1000.0 * 9.81 * 5.0, 1e-8);
    // mat2: legacy uniform pressure
    EXPECT_NEAR(p2->getPressureFluid(), 5000.0, 1e-12);
    // mat3: z_w(10,0) = 8 - 0.01*100 = 7.0, overridden rho_f=1200, g=10 => 1200*10*(7-2)
    EXPECT_NEAR(p3->getPressureFluid(), 1200.0 * 10.0 * 5.0, 1e-8);
    // mat4: TPS on plane z_w(5,5) = 5.0 => 1000 * 9.81 * (5 - 1)
    EXPECT_NEAR(p4->getPressureFluid(), 1000.0 * 9.81 * 4.0, 1e-8);
}

// -----------------------------------------------------------------------------
// 6. 3D MPM Hydrostatic Equilibrium Verification (interior nodal force balance)
// -----------------------------------------------------------------------------
TEST_CASE(InitialPorePressure, HydrostaticEquilibriumNodalForceBalance) {
    ScopedHydroState guard;
    ModelSetup::setTwoPhaseActive(true);
    ModelSetup::setHydroMechanicalCouplingType(
        ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);
    ModelSetup::setInterpolationFunction(ModelSetup::LINEAR);
    ModelSetup::setGravityActive(true);
    ModelSetup::setGravity(Vector3d(0.0, 0.0, -9.81));

    const double rho_s = 2650.0;
    const double rho_f = 1000.0;
    const double n0 = 0.4;
    const double g = 9.81;
    const double zw = 6.0;

    Mesh mesh;
    mesh.setOrigin(0.0, 0.0, 0.0);
    mesh.setCellDimension(1.0, 1.0, 1.0);
    mesh.setNumCells(3, 3, 3);
    mesh.setNumGhosts(2);
    mesh.createGrid(/*is_two_phase_simulation=*/true);
    mesh.setBoundaryRestrictions({
        Boundary::SLIDING, Boundary::SLIDING, Boundary::FIXED,
        Boundary::SLIDING, Boundary::SLIDING, Boundary::FREE
    });
    mesh.setBoundaryRestrictionsFluid({
        Boundary::SLIDING, Boundary::SLIDING, Boundary::SLIDING,
        Boundary::SLIDING, Boundary::SLIDING, Boundary::FREE
    });

    Elastic mat = makeFluidMaterial(1, rho_s, rho_f, n0, g);

    std::vector<Particle*> pvec;
    int pid = 1;
    for (int ix = 0; ix < 3; ++ix) {
        for (int iy = 0; iy < 3; ++iy) {
            for (int iz = 0; iz < 3; ++iz) {
                for (double ox : {0.25, 0.75}) {
                    for (double oy : {0.25, 0.75}) {
                        for (double oz : {0.25, 0.75}) {
                            auto* pm = new ParticleMixture(
                                Vector3d(ix + ox, iy + oy, iz + oz),
                                &mat,
                                Vector3d(0.5, 0.5, 0.5));
                            pm->setId(pid++);
                            pm->setBodyId(1);
                            pm->setActive(true);
                            pm->setShape(new ShapeLinear());
                            pm->updateContributionNodes(&mesh);
                            pvec.push_back(pm);
                        }
                    }
                }
            }
        }
    }

    BodyParticle body;
    body.setId(1);
    body.setMaterialId(1);
    body.setParticles(pvec);
    std::vector<Body*> bodies = {&body};
    std::vector<Particle*>* particles = body.getParticles();

    // Configure initial hydrostatic pore pressure from a horizontal 3D plane
    Loads::PressureMaterial pmCfg;
    pmCfg.materialId = 1;
    pmCfg.usePhreaticSurface = true;
    pmCfg.phreaticSurface.type = Loads::PhreaticSurfaceType::PLANE;
    pmCfg.phreaticSurface.referencePoint = Vector3d(0.0, 0.0, zw);
    EXPECT_TRUE(Loads::fitPhreaticSurface(pmCfg.phreaticSurface));

    Loads::setGravity(bodies);
    Loads::setInitialPorePressureMaterial(bodies, {pmCfg});

    // Assemble fluid internal & external nodal forces
    Interpolation::nodalMassFluid(&mesh, &bodies);
    Interpolation::nodalInternalForceFluid(&mesh, particles);
    Interpolation::nodalExternalForceFluid(&mesh, &bodies);

    // Every strictly interior node (x, y, z in {1.0, 2.0}) must have zero net fluid force
    const double refWeight = rho_f * g * n0 * 1.0; // fluid weight per unit cell
    int interiorCount = 0;
    for (Node* baseNode : *mesh.getNodes()) {
        const Vector3d x = baseNode->getCoordinates();
        const bool isInterior = (x.x() > 0.5 && x.x() < 2.5)
                             && (x.y() > 0.5 && x.y() < 2.5)
                             && (x.z() > 0.5 && x.z() < 2.5);
        if (!isInterior) {
            continue;
        }

        auto* nm = dynamic_cast<NodeMixture*>(baseNode);
        EXPECT_TRUE(nm != nullptr);
        nm->updateTotalForce();
        const Vector3d& fTot = *nm->getTotalForceFluid();

        EXPECT_NEAR(fTot.x(), 0.0, 1e-10 * refWeight);
        EXPECT_NEAR(fTot.y(), 0.0, 1e-10 * refWeight);
        EXPECT_NEAR(fTot.z(), 0.0, 1e-10 * refWeight);
        ++interiorCount;
    }
    EXPECT_EQ(interiorCount, 8);
}

// -----------------------------------------------------------------------------
// 7. Saturation deactivation (S = 0) & fluid gravity above phreatic surface
// -----------------------------------------------------------------------------
TEST_CASE(InitialPorePressure, SaturationSplitAndGravityAbovePhreaticSurface) {
    ScopedHydroState guard;
    ModelSetup::setTwoPhaseActive(true);
    ModelSetup::setHydroMechanicalCouplingType(
        ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT);
    ModelSetup::setGravityActive(true);
    ModelSetup::setGravity(Vector3d(0.0, 0.0, -9.81));

    Elastic mat = makeFluidMaterial(1, 2600.0, 1000.0, 0.35, 9.81);
    auto* pBelow = new ParticleMixture(Vector3d(0.0, 0.0, 2.0), &mat, Vector3d::Constant(0.5));
    auto* pOn    = new ParticleMixture(Vector3d(0.0, 0.0, 5.0), &mat, Vector3d::Constant(0.5));
    auto* pAbove = new ParticleMixture(Vector3d(0.0, 0.0, 8.0), &mat, Vector3d::Constant(0.5));

    BodyParticle body;
    body.setId(1);
    body.setMaterialId(1);
    body.setParticles({pBelow, pOn, pAbove});
    std::vector<Body*> bodies = {&body};

    Loads::PressureMaterial cfg;
    cfg.materialId = 1;
    cfg.usePhreaticSurface = true;
    cfg.phreaticSurface.type = Loads::PhreaticSurfaceType::PLANE;
    cfg.phreaticSurface.referencePoint = Vector3d(0.0, 0.0, 5.0);
    EXPECT_TRUE(Loads::fitPhreaticSurface(cfg.phreaticSurface));

    // Apply phreatic surface before gravity (matching MPM::setupLoads ordering)
    Loads::setInitialPorePressureMaterial(bodies, {cfg});
    Loads::setGravity(bodies);

    // Below water table: saturated with hydrostatic pressure + fluid weight
    EXPECT_NEAR(pBelow->getSaturation(), 1.0, 1e-12);
    EXPECT_NEAR(pBelow->getPressureFluid(), 1000.0 * 9.81 * 3.0, 1e-8);
    EXPECT_NEAR(pBelow->getExternalForce().z(), -(pBelow->getMass() + pBelow->getMassFluid()) * 9.81, 1e-8);
    EXPECT_NEAR((*pBelow->getExternalForceFluid()).z(), -pBelow->getMassFluid() * 9.81, 1e-8);

    // On and above water table: dry/unsaturated (S = 0), zero pressure, no fluid weight
    for (auto* pDry : {pOn, pAbove}) {
        EXPECT_NEAR(pDry->getSaturation(), 0.0, 1e-12);
        EXPECT_NEAR(pDry->getPressureFluid(), 0.0, 1e-12);
        EXPECT_NEAR(pDry->getExternalForce().z(), -pDry->getMass() * 9.81, 1e-8);
        EXPECT_NEAR((*pDry->getExternalForceFluid()).z(), 0.0, 1e-12);

        // Dilative strain must not generate negative pore pressure when S = 0
        pDry->setStrainIncrement(Matrix3d::Identity() * 1.0e-3);
        pDry->setStrainIncrementFluid(Matrix3d::Identity() * 1.0e-3);
        pDry->updatePressure(0.01);
        EXPECT_NEAR(pDry->getPressureFluid(), 0.0, 1e-12);
    }

    delete pBelow;
    delete pOn;
    delete pAbove;
}

// -----------------------------------------------------------------------------
// 8. Optional tensile (negative) pore pressure clamp input and updatePressure
// -----------------------------------------------------------------------------
TEST_CASE(InitialPorePressure, ClampNegativePressureInputAndCutoff) {
    ScopedHydroState guard;
    const bool prevClamp = ModelSetup::getClampNegativePressure();

    // Default is false when omitted
    {
        TempJsonFile tmp("mpm_hmc_clamp_default.json", R"({
            "hydro_mechanical_coupling": {
                "enabled": true,
                "type": "semi_implicit"
            }
        })");
        Input::readInputFile(tmp.path.string());
        Input::getHydroMechanicalCouplingType();
        EXPECT_TRUE(!ModelSetup::getClampNegativePressure());
    }

    // Enabled when clamp_negative_pressure is true
    {
        TempJsonFile tmp("mpm_hmc_clamp_true.json", R"({
            "hydro_mechanical_coupling": {
                "enabled": true,
                "type": "semi_implicit",
                "clamp_negative_pressure": true
            }
        })");
        Input::readInputFile(tmp.path.string());
        Input::getHydroMechanicalCouplingType();
        EXPECT_TRUE(ModelSetup::getClampNegativePressure());
    }

    Elastic mat = makeFluidMaterial(1, 2600.0, 1000.0, 0.35, 9.81);
    auto* p = new ParticleMixture(Vector3d(0.0, 0.0, 1.0), &mat, Vector3d::Constant(0.5));
    p->setSaturation(1.0);
    p->setPressureFluid(1000.0);
    // Volumetric expansion (dilation) => negative dp
    p->setStrainIncrement(Matrix3d::Identity() * 1.0e-4);
    p->setStrainIncrementFluid(Matrix3d::Identity() * 1.0e-4);

    // Without clamp: pressure goes negative
    ModelSetup::setClampNegativePressure(false);
    p->updatePressure(0.01);
    EXPECT_TRUE(p->getPressureFluid() < 0.0);

    // With clamp: pressure clamped to 0.0
    p->setPressureFluid(1000.0);
    ModelSetup::setClampNegativePressure(true);
    p->updatePressure(0.01);
    EXPECT_NEAR(p->getPressureFluid(), 0.0, 1e-12);

    ModelSetup::setClampNegativePressure(prevClamp);
    delete p;
}
