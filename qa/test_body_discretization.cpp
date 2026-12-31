// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <cmath>
#include <limits>
#include <set>
#include <tuple>
#include <vector>

#include "TestRunner.h"
#include "Body/BodyCuboid.h"
#include "Body/BodyPolygon.h"
#include "Body/BodySphere.h"
#include "Materials/Elastic.h"
#include "Mesh/Mesh.h"
#include "Model.h"
#include "Particle/Particle.h"
#include "Particle/ParticleMixture.h"
#include "Shape/ShapeGimpMultiLevel.h"

namespace {

void clearBodyParticles(Body& body) {
    auto* pts = body.getParticles();
    for (Particle* p : *pts) {
        delete p;
    }
    pts->clear();
}

void buildUniformMesh(Mesh& mesh, const Vector3i& nCells, const Vector3d& cellDim,
                      const Vector3d& origin = Vector3d::Zero(), bool twoPhase = false) {
    ModelSetup::setHydroMechanicalCouplingType(
        twoPhase ? ModelSetup::HydroMechanicalCouplingType::FULL_EXPLICIT
                 : ModelSetup::HydroMechanicalCouplingType::NONE);
    ModelSetup::setTwoPhaseActive(twoPhase);
    mesh.setOrigin(origin);
    mesh.setNumCells(nCells);
    mesh.setCellDimension(cellDim);
    mesh.setNumGhosts(2);
    mesh.createGrid(twoPhase);
}

} // namespace

TEST_CASE(BodyDiscretization, CuboidClipsParticlesStrictlyInsideNonMultipleBounds) {
    Mesh mesh;
    buildUniformMesh(mesh, Vector3i(4, 4, 4), Vector3d(0.4, 0.4, 0.4));
    Elastic mat(1, 2000.0, 1.0e7, 0.3);

    BodyCuboid cuboid;
    cuboid.setPoints(Vector3d(0.0, 0.0, 0.0), Vector3d(1.0, 1.0, 1.0));
    cuboid.create(mesh, &mat);

    const auto* pts = cuboid.getParticles();
    // dx=0.4 -> particle coords along each axis: 0.1, 0.3, 0.5, 0.7, 0.9 (1.1 clipped) -> 5^3 = 125
    EXPECT_EQ(pts->size(), static_cast<size_t>(125));
    for (const Particle* p : *pts) {
        const Vector3d pos = p->getPosition();
        EXPECT_TRUE(pos.x() >= 0.0 && pos.x() < 1.0);
        EXPECT_TRUE(pos.y() >= 0.0 && pos.y() < 1.0);
        EXPECT_TRUE(pos.z() >= 0.0 && pos.z() < 1.0);
    }
    clearBodyParticles(cuboid);
}

TEST_CASE(BodyDiscretization, CuboidNormalizesInvertedCornersP1GreaterThanP2) {
    Mesh mesh;
    buildUniformMesh(mesh, Vector3i(4, 4, 4), Vector3d(0.5, 0.5, 0.5));
    Elastic mat(1, 2000.0, 1.0e7, 0.3);

    BodyCuboid cuboid;
    cuboid.setPoints(Vector3d(1.0, 1.0, 1.0), Vector3d(0.0, 0.0, 0.0));
    cuboid.create(mesh, &mat);

    const auto* pts = cuboid.getParticles();
    EXPECT_EQ(pts->size(), static_cast<size_t>(64));
    for (const Particle* p : *pts) {
        const Vector3d pos = p->getPosition();
        EXPECT_TRUE(pos.x() >= 0.0 && pos.x() < 1.0);
        EXPECT_TRUE(pos.y() >= 0.0 && pos.y() < 1.0);
        EXPECT_TRUE(pos.z() >= 0.0 && pos.z() < 1.0);
    }
    clearBodyParticles(cuboid);
}

TEST_CASE(BodyDiscretization, CuboidAdaptsToMultilevelRefinedMesh) {
    Mesh mesh;
    buildUniformMesh(mesh, Vector3i(2, 2, 2), Vector3d(0.5, 0.5, 0.5));
    // Refine bottom z-layer (z = 0.25 plane) to level 1 -> bottom 4 cells split into 32 L1 cells, top 4 remain L0
    std::vector<Vector3d> surf = {Vector3d(0.0, 0.0, 0.25), Vector3d(1.0, 0.0, 0.25)};
    mesh.refineSurface(surf, 1, 1.0, 1, 0, false);

    Elastic mat(1, 2000.0, 1.0e7, 0.3);
    BodyCuboid cuboid;
    cuboid.setPoints(Vector3d(0.0, 0.0, 0.0), Vector3d(1.0, 1.0, 1.0));
    cuboid.create(mesh, &mat);

    const auto* pts = cuboid.getParticles();
    // 4 L0 cells * 8 + 32 L1 cells * 8 = 32 + 256 = 288 particles
    EXPECT_EQ(pts->size(), static_cast<size_t>(288));
    size_t nFine = 0;
    size_t nCoarse = 0;
    for (Particle* p : *pts) {
        const Vector3d pos = p->getPosition();
        EXPECT_TRUE(pos.x() >= 0.0 && pos.x() < 1.0);
        EXPECT_TRUE(pos.y() >= 0.0 && pos.y() < 1.0);
        EXPECT_TRUE(pos.z() >= 0.0 && pos.z() < 1.0);
        if (p->getSize().x() < 0.2) {
            ++nFine;
        } else {
            ++nCoarse;
        }
    }
    EXPECT_EQ(nCoarse, static_cast<size_t>(32));
    EXPECT_EQ(nFine, static_cast<size_t>(256));
    clearBodyParticles(cuboid);
}

TEST_CASE(BodyDiscretization, SphereAdaptsToMultilevelRefinedMesh) {
    Mesh uniformMesh;
    buildUniformMesh(uniformMesh, Vector3i(2, 2, 2), Vector3d(0.5, 0.5, 0.5));
    Mesh refinedMesh;
    buildUniformMesh(refinedMesh, Vector3i(2, 2, 2), Vector3d(0.5, 0.5, 0.5));
    std::vector<Vector3d> surf = {Vector3d(0.0, 0.0, 0.25), Vector3d(1.0, 0.0, 0.25)};
    refinedMesh.refineSurface(surf, 1, 1.0, 1, 0, false);

    Elastic mat(1, 2000.0, 1.0e7, 0.3);
    const Vector3d center(0.5, 0.5, 0.5);
    const double diameter = 0.8;
    const double radius = 0.4;

    BodySphere sUniform;
    sUniform.setCenter(center);
    sUniform.setDiameter(diameter);
    sUniform.setParticlesPerDirection(Vector3d(2, 2, 2));
    sUniform.create(uniformMesh, &mat);

    BodySphere sRefined;
    sRefined.setCenter(center);
    sRefined.setDiameter(diameter);
    sRefined.setParticlesPerDirection(Vector3d(2, 2, 2));
    sRefined.create(refinedMesh, &mat);

    EXPECT_TRUE(sUniform.getParticles()->size() > 0);
    EXPECT_TRUE(sRefined.getParticles()->size() > sUniform.getParticles()->size());
    for (const Particle* p : *sRefined.getParticles()) {
        EXPECT_TRUE((p->getPosition() - center).norm() <= radius + 1e-12);
    }
    clearBodyParticles(sUniform);
    clearBodyParticles(sRefined);
}

TEST_CASE(BodyDiscretization, PolygonUnrefinedClipsExtrusionThickness) {
    Mesh mesh;
    buildUniformMesh(mesh, Vector3i(4, 4, 4), Vector3d(0.4, 0.4, 0.4));
    Elastic mat(1, 2000.0, 1.0e7, 0.3);

    BodyPolygon poly;
    poly.setExtrudeDirection("y");
    poly.setExtrudeDisplacement(1.0);
    poly.setPoints({
        Vector3d(0.0, 0.0, 0.0),
        Vector3d(1.0, 0.0, 0.0),
        Vector3d(1.0, 0.0, 1.0),
        Vector3d(0.0, 0.0, 1.0),
    });
    poly.create(mesh, &mat);

    const auto* pts = poly.getParticles();
    EXPECT_EQ(pts->size(), static_cast<size_t>(125));
    for (const Particle* p : *pts) {
        const Vector3d pos = p->getPosition();
        EXPECT_TRUE(pos.x() >= 0.0 && pos.x() <= 1.0);
        EXPECT_TRUE(pos.y() >= 0.0 && pos.y() < 1.0);
        EXPECT_TRUE(pos.z() >= 0.0 && pos.z() <= 1.0);
    }
    clearBodyParticles(poly);
}

TEST_CASE(BodyDiscretization, CuboidRefinedAdjacentInterfacesDoNotDuplicateParticles) {
    // Test both standard coordinates and large UTM-scale coordinates where 1e-12 < 1 ULP
    const std::vector<Vector3d> origins = {
        Vector3d(0.0, 0.0, 0.0),
        Vector3d(500000.0, 7400000.0, 2500.0)
    };
    Elastic mat(1, 2000.0, 1.0e7, 0.3);

    for (const Vector3d& origin : origins) {
        Mesh mesh;
        buildUniformMesh(mesh, Vector3i(2, 2, 2), Vector3d(1.0, 1.0, 1.0), origin);
        // Refine top layer z=origin.z+1.75 so bottom cell [0,1]^3 stays L0 (particle centers at 0.25 and 0.75)
        mesh.refineSurface({origin + Vector3d(0.0, 0.0, 1.75), origin + Vector3d(2.0, 0.0, 1.75)},
                           1, 2.0, 1, 0, false);

        // Interface at y = origin.y + 0.75 coincides with L0 particle centers
        BodyCuboid b1;
        b1.setPoints(origin, origin + Vector3d(1.0, 0.75, 1.0));
        b1.create(mesh, &mat);

        BodyCuboid b2;
        b2.setPoints(origin + Vector3d(0.0, 0.75, 0.0), origin + Vector3d(1.0, 1.0, 1.0));
        b2.create(mesh, &mat);

        std::set<std::tuple<long long, long long, long long>> seen;
        size_t duplicates = 0;
        auto collect = [&](Body& body) {
            for (const Particle* p : *body.getParticles()) {
                const Vector3d rel = p->getPosition() - origin;
                auto key = std::make_tuple(
                    static_cast<long long>(std::llround(rel.x() * 1e6)),
                    static_cast<long long>(std::llround(rel.y() * 1e6)),
                    static_cast<long long>(std::llround(rel.z() * 1e6)));
                if (!seen.insert(key).second) {
                    ++duplicates;
                }
            }
        };
        collect(b1);
        collect(b2);

        EXPECT_EQ(b1.getParticles()->size(), static_cast<size_t>(4));
        EXPECT_EQ(b2.getParticles()->size(), static_cast<size_t>(4));
        EXPECT_EQ(seen.size(), static_cast<size_t>(8));
        EXPECT_EQ(duplicates, static_cast<size_t>(0));

        clearBodyParticles(b1);
        clearBodyParticles(b2);
    }
}

TEST_CASE(BodyDiscretization, CuboidUniformHalfOpenExcludesExactUpperBoundaryCenter) {
    Mesh mesh;
    buildUniformMesh(mesh, Vector3i(4, 4, 4), Vector3d(0.4, 0.4, 0.4));
    Elastic mat(1, 2000.0, 1.0e7, 0.3);

    // dx=0.4 -> x centers at 0.1, 0.3, 0.5; half-open [0, 0.5) excludes center at 0.5 -> 2*2*2 = 8 particles
    BodyCuboid cuboid;
    cuboid.setPoints(Vector3d(0.0, 0.0, 0.0), Vector3d(0.5, 0.4, 0.4));
    cuboid.create(mesh, &mat);

    const auto* pts = cuboid.getParticles();
    EXPECT_EQ(pts->size(), static_cast<size_t>(8));
    for (const Particle* p : *pts) {
        EXPECT_TRUE(p->getPosition().x() < 0.5 - 1e-12);
    }
    clearBodyParticles(cuboid);
}

TEST_CASE(BodyDiscretization, CuboidAndSphereRefinedMultilevelGimpPartitionOfUnity) {
    Mesh mesh;
    buildUniformMesh(mesh, Vector3i(2, 2, 2), Vector3d(0.5, 0.5, 0.5));
    std::vector<Vector3d> surf = {Vector3d(0.0, 0.0, 0.25), Vector3d(1.0, 0.0, 0.25)};
    mesh.refineSurface(surf, 1, 1.0, 1, 0, false);

    Elastic mat(1, 2000.0, 1.0e7, 0.3);
    ShapeGimpMultiLevel gimpShape;

    BodyCuboid cuboid;
    cuboid.setPoints(Vector3d(0.0, 0.0, 0.0), Vector3d(1.0, 1.0, 1.0));
    cuboid.create(mesh, &mat);

    BodySphere sphere;
    sphere.setCenter(Vector3d(0.5, 0.5, 0.5));
    sphere.setDiameter(0.8);
    sphere.setParticlesPerDirection(Vector3d(2, 2, 2));
    sphere.create(mesh, &mat);

    auto verifyGimp = [&](Body& body) {
        EXPECT_TRUE(body.getParticles()->size() > 0);
        for (Particle* p : *body.getParticles()) {
            p->setShape(&gimpShape);
            p->updateContributionNodes(&mesh);
            double wSum = 0.0;
            Vector3d gSum = Vector3d::Zero();
            for (const auto& c : *p->getContributionNodes()) {
                wSum += c.getWeight();
                gSum += c.getGradients();
            }
            EXPECT_TRUE(std::abs(wSum - 1.0) < 1e-12);
            EXPECT_TRUE(gSum.norm() < 1e-11);
        }
    };

    verifyGimp(cuboid);
    verifyGimp(sphere);

    clearBodyParticles(cuboid);
    clearBodyParticles(sphere);
}

TEST_CASE(BodyDiscretization, CuboidAndSphereRefinedTwoPhaseCreatesParticleMixture) {
    Mesh mesh;
    buildUniformMesh(mesh, Vector3i(2, 2, 2), Vector3d(0.5, 0.5, 0.5), Vector3d::Zero(), true);
    std::vector<Vector3d> surf = {Vector3d(0.0, 0.0, 0.25), Vector3d(1.0, 0.0, 0.25)};
    mesh.refineSurface(surf, 1, 1.0, 1, 0, true);

    Elastic mat(1, 2650.0, 1.0e7, 0.3);
    mat.setPorosity(0.4);
    mat.setDensityFluid(1000.0);

    BodyCuboid cuboid;
    cuboid.setPoints(Vector3d(0.0, 0.0, 0.0), Vector3d(1.0, 1.0, 1.0));
    cuboid.create(mesh, &mat);

    BodySphere sphere;
    sphere.setCenter(Vector3d(0.5, 0.5, 0.5));
    sphere.setDiameter(0.8);
    sphere.setParticlesPerDirection(Vector3d(2, 2, 2));
    sphere.create(mesh, &mat);

    auto verifyTwoPhase = [&](Body& body) {
        EXPECT_TRUE(body.getParticles()->size() > 0);
        for (Particle* p : *body.getParticles()) {
            auto* pm = dynamic_cast<ParticleMixture*>(p);
            EXPECT_TRUE(pm != nullptr);
            EXPECT_TRUE(pm->getMass() > 0.0);
            EXPECT_TRUE(pm->getMassFluid() > 0.0);
        }
    };

    verifyTwoPhase(cuboid);
    verifyTwoPhase(sphere);

    clearBodyParticles(cuboid);
    clearBodyParticles(sphere);
    ModelSetup::setHydroMechanicalCouplingType(ModelSetup::HydroMechanicalCouplingType::NONE);
    ModelSetup::setTwoPhaseActive(false);
}

TEST_CASE(BodyDiscretization, PolygonUnrefinedClipsExtrusionAlongAllAxes) {
    Mesh mesh;
    buildUniformMesh(mesh, Vector3i(4, 4, 4), Vector3d(0.4, 0.4, 0.4));
    Elastic mat(1, 2000.0, 1.0e7, 0.3);

    // Extrude along x: [0, 0.5) -> x centers 0.1, 0.3 (0.5 excluded); y,z in [0,1] -> 5*5 = 25 -> 50 total
    BodyPolygon polyX;
    polyX.setExtrudeDirection("x");
    polyX.setExtrudeDisplacement(0.5);
    polyX.setPoints({
        Vector3d(0.0, 0.0, 0.0),
        Vector3d(0.0, 1.0, 0.0),
        Vector3d(0.0, 1.0, 1.0),
        Vector3d(0.0, 0.0, 1.0),
    });
    polyX.create(mesh, &mat);
    EXPECT_EQ(polyX.getParticles()->size(), static_cast<size_t>(50));
    for (const Particle* p : *polyX.getParticles()) {
        EXPECT_TRUE(p->getPosition().x() >= 0.0 && p->getPosition().x() < 0.5 - 1e-12);
    }
    clearBodyParticles(polyX);

    // Extrude along z: [0, 1.0) -> z centers 0.1..0.9 (5), x,y in [0,1] (5x5) -> 125 total
    BodyPolygon polyZ;
    polyZ.setExtrudeDirection("z");
    polyZ.setExtrudeDisplacement(1.0);
    polyZ.setPoints({
        Vector3d(0.0, 0.0, 0.0),
        Vector3d(1.0, 0.0, 0.0),
        Vector3d(1.0, 1.0, 0.0),
        Vector3d(0.0, 1.0, 0.0),
    });
    polyZ.create(mesh, &mat);
    EXPECT_EQ(polyZ.getParticles()->size(), static_cast<size_t>(125));
    for (const Particle* p : *polyZ.getParticles()) {
        EXPECT_TRUE(p->getPosition().z() >= 0.0 && p->getPosition().z() < 1.0 - 1e-12);
    }
    clearBodyParticles(polyZ);
}

TEST_CASE(BodyDiscretization, GuardsDegenerateAndNonFiniteInputs) {
    Mesh mesh;
    buildUniformMesh(mesh, Vector3i(4, 4, 4), Vector3d(0.5, 0.5, 0.5));
    Elastic mat(1, 2000.0, 1.0e7, 0.3);
    const double nanVal = std::numeric_limits<double>::quiet_NaN();

    // Cuboid with zero span and NaN coordinates
    BodyCuboid badCuboid1;
    badCuboid1.setPoints(Vector3d(0.0, 0.0, 0.0), Vector3d(0.0, 1.0, 1.0));
    badCuboid1.create(mesh, &mat);
    EXPECT_EQ(badCuboid1.getParticles()->size(), static_cast<size_t>(0));

    BodyCuboid badCuboid2;
    badCuboid2.setPoints(Vector3d(nanVal, 0.0, 0.0), Vector3d(1.0, 1.0, 1.0));
    badCuboid2.create(mesh, &mat);
    EXPECT_EQ(badCuboid2.getParticles()->size(), static_cast<size_t>(0));

    // Sphere with non-positive/NaN diameter, and clamped ppd <= 0
    BodySphere badSphere;
    badSphere.setCenter(Vector3d(1.0, 1.0, 1.0));
    badSphere.setDiameter(nanVal);
    badSphere.create(mesh, &mat);
    EXPECT_EQ(badSphere.getParticles()->size(), static_cast<size_t>(0));

    BodySphere clampedSphere;
    clampedSphere.setCenter(Vector3d(1.0, 1.0, 1.0));
    clampedSphere.setDiameter(1.0);
    clampedSphere.setParticlesPerDirection(Vector3d(0.0, -2.0, 1.0));
    clampedSphere.create(mesh, &mat);
    EXPECT_TRUE(clampedSphere.getParticles()->size() > 0);
    clearBodyParticles(clampedSphere);

    // Polygon with invalid extrusion displacement / NaN point
    BodyPolygon badPoly;
    badPoly.setExtrudeDirection("y");
    badPoly.setExtrudeDisplacement(-1.0);
    badPoly.setPoints({
        Vector3d(0.0, 0.0, 0.0),
        Vector3d(1.0, 0.0, 0.0),
        Vector3d(1.0, 0.0, 1.0),
    });
    badPoly.create(mesh, &mat);
    EXPECT_EQ(badPoly.getParticles()->size(), static_cast<size_t>(0));

    BodyPolygon nanPoly;
    nanPoly.setExtrudeDirection("y");
    nanPoly.setExtrudeDisplacement(1.0);
    nanPoly.setPoints({
        Vector3d(nanVal, 0.0, 0.0),
        Vector3d(1.0, 0.0, 0.0),
        Vector3d(1.0, 0.0, 1.0),
    });
    nanPoly.create(mesh, &mat);
    EXPECT_EQ(nanPoly.getParticles()->size(), static_cast<size_t>(0));
}
