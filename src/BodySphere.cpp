// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Body/BodySphere.h"
#include "Particle/ParticleMixture.h"
#include "Model.h"

#include <algorithm>
#include <cmath>

BodySphere::BodySphere(): center(0,0,0), particlesPerDirection(2,2,2), diameter(1.0), materialId(-1) { }

BodySphere::~BodySphere() { }

void BodySphere::create(Mesh& mesh, Material* material) {

    // radius of the sphere
    const double radius = diameter / 2.0;
    if (radius <= 0.0) {
        return;
    }

    // particles in each direction (clamped >= 1)
    const int px = std::max(1, static_cast<int>(this->particlesPerDirection.x()));
    const int py = std::max(1, static_cast<int>(this->particlesPerDirection.y()));
    const int pz = std::max(1, static_cast<int>(this->particlesPerDirection.z()));

    // verify if it's two phase calculations
    const bool is_two_phase = ModelSetup::getTwoPhaseActive();
    const double r2 = radius * radius;
    const double tol = 1e-12 * std::max(1.0, r2);

    // multilevel refined mesh: seed px x py x pz particles per leaf cell inside sphere
    if (mesh.isRefined()) {
        for (Cell* cell : *mesh.getCells()) {
            const std::vector<Node*> nodes = cell->getNodes();
            const Vector3d minimum = nodes.at(0)->getCoordinates();
            const Vector3d maximum = nodes.at(7)->getCoordinates();
            if (maximum.x() < center.x() - radius || minimum.x() > center.x() + radius ||
                maximum.y() < center.y() - radius || minimum.y() > center.y() + radius ||
                maximum.z() < center.z() - radius || minimum.z() > center.z() + radius) {
                continue;
            }
            const Vector3d cellDim = maximum - minimum;
            const Vector3d particleSize(cellDim.x() / px, cellDim.y() / py, cellDim.z() / pz);
            for (int p = 0; p < px; ++p) {
                for (int q = 0; q < py; ++q) {
                    for (int r = 0; r < pz; ++r) {
                        const Vector3d particlePos = minimum + Vector3d(
                            (p + 0.5) * particleSize.x(),
                            (q + 0.5) * particleSize.y(),
                            (r + 0.5) * particleSize.z());
                        if (!mesh.getIsInsideMesh(particlePos)) continue;
                        if ((particlePos - center).squaredNorm() <= r2 + tol) {
                            Body::particles.push_back(is_two_phase
                                ? new ParticleMixture(particlePos, material, particleSize)
                                : new Particle(particlePos, material, particleSize));
                        }
                    }
                }
            }
        }
        return;
    }

    // uniform mesh cell dimension
    const Vector3d cellDimension = mesh.getCellDimension();
    if (cellDimension.x() <= 0.0 || cellDimension.y() <= 0.0 || cellDimension.z() <= 0.0) {
        return;
    }

    // particle size
    const Vector3d particleSize(
        cellDimension.x() / px,
        cellDimension.y() / py,
        cellDimension.z() / pz);

    // calculate the bounding box of the sphere
    const Vector3d minPoint = center - Vector3d(radius, radius, radius);
    const Vector3d maxPoint = center + Vector3d(radius, radius, radius);

    // calculate the number of cells in each direction
    const int ncx = static_cast<int>(std::ceil((maxPoint.x() - minPoint.x()) / cellDimension.x()));
    const int ncy = static_cast<int>(std::ceil((maxPoint.y() - minPoint.y()) / cellDimension.y()));
    const int ncz = static_cast<int>(std::ceil((maxPoint.z() - minPoint.z()) / cellDimension.z()));

    // create the particles within the sphere
    for (int i = 0; i < ncx; ++i) {
        for (int j = 0; j < ncy; ++j) {
            for (int k = 0; k < ncz; ++k) {
                const Vector3d cellBase = minPoint + Vector3d(
                    i * cellDimension.x(),
                    j * cellDimension.y(),
                    k * cellDimension.z());

                for (int p = 0; p < px; ++p) {
                    for (int q = 0; q < py; ++q) {
                        for (int r = 0; r < pz; ++r) {
                            const Vector3d particlePos = cellBase + Vector3d(
                                (p + 0.5) * particleSize.x(),
                                (q + 0.5) * particleSize.y(),
                                (r + 0.5) * particleSize.z());

                            if ((particlePos - center).squaredNorm() <= r2 + tol) {
                                Body::particles.push_back(is_two_phase
                                    ? new ParticleMixture(particlePos, material, particleSize)
                                    : new Particle(particlePos, material, particleSize));
                            }
                        }
                    }
                }
            }
        }
    }
}
