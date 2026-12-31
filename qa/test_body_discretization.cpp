// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <cmath>
#include <vector>

#include "TestRunner.h"
#include "Body/BodyCuboid.h"
#include "Body/BodyPolygon.h"
#include "Body/BodySphere.h"
#include "Materials/Elastic.h"
#include "Mesh/Mesh.h"
#include "Model.h"
#include "Particle/Particle.h"

namespace {

void clearBodyParticles(Body& body) {
    auto* pts = body.getParticles();
    for (Particle* p : *pts) {
        delete p;
    }
    pts->clear();
}

void buildUniformMesh(Mesh& mesh, const Vector3i& nCells, const Vector3d& cellDim) {
    ModelSetup::setTwoPhaseActive(false);
    mesh.setOrigin(0.0, 0.0, 0.0);
    mesh.setNumCells(nCells);
    mesh.setCellDimension(cellDim);
    mesh.setNumGhosts(2);
    mesh.createGrid(false);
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
        EXPECT_TRUE(pos.x() >= 0.0 && pos.x() <= 1.0);
        EXPECT_TRUE(pos.y() >= 0.0 && pos.y() <= 1.0);
        EXPECT_TRUE(pos.z() >= 0.0 && pos.z() <= 1.0);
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
        EXPECT_TRUE(pos.x() >= 0.0 && pos.x() <= 1.0);
        EXPECT_TRUE(pos.y() >= 0.0 && pos.y() <= 1.0);
        EXPECT_TRUE(pos.z() >= 0.0 && pos.z() <= 1.0);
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
        EXPECT_TRUE(pos.x() >= 0.0 && pos.x() <= 1.0);
        EXPECT_TRUE(pos.y() >= 0.0 && pos.y() <= 1.0);
        EXPECT_TRUE(pos.z() >= 0.0 && pos.z() <= 1.0);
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
        EXPECT_TRUE(pos.y() >= 0.0 && pos.y() <= 1.0);
        EXPECT_TRUE(pos.z() >= 0.0 && pos.z() <= 1.0);
    }
    clearBodyParticles(poly);
}
