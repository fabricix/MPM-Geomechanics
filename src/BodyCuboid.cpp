// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Body/BodyCuboid.h"
#include "Particle/ParticleMixture.h"
#include "Model.h"

#include <algorithm>
#include <cmath>

void BodyCuboid::create(Mesh& mesh, Material* material) {

	// normalize opposite corners so P1/P2 order does not produce an empty body
	const Vector3d pMin = pointP1.cwiseMin(pointP2);
	const Vector3d pMax = pointP1.cwiseMax(pointP2);
	const Vector3d span = pMax - pMin;
	if (span.x() <= 0.0 || span.y() <= 0.0 || span.z() <= 0.0) {
		return;
	}

	// verify if is two phase calculations
	const bool is_two_phase = ModelSetup::getTwoPhaseActive();
	const double eps = 1e-12;

	// multilevel refined mesh: seed 2x2x2 particles per leaf cell clipped strictly inside [pMin, pMax]
	if (mesh.isRefined()) {
		for (Cell* cell : *mesh.getCells()) {
			const std::vector<Node*> nodes = cell->getNodes();
			const Vector3d minimum = nodes.at(0)->getCoordinates();
			const Vector3d maximum = nodes.at(7)->getCoordinates();
			if (maximum.x() < pMin.x() - eps || minimum.x() > pMax.x() + eps ||
				maximum.y() < pMin.y() - eps || minimum.y() > pMax.y() + eps ||
				maximum.z() < pMin.z() - eps || minimum.z() > pMax.z() + eps) {
				continue;
			}
			const Vector3d size = (maximum - minimum) / 2.0;
			for (int m = 0; m < 8; ++m) {
				const Vector3d point = minimum + size.cwiseProduct(Vector3d(
					(m & 1) ? 1.5 : 0.5,
					(m & 2) ? 1.5 : 0.5,
					(m & 4) ? 1.5 : 0.5));
				if (!mesh.getIsInsideMesh(point)) continue;
				if (point.x() < pMin.x() - eps || point.x() > pMax.x() + eps ||
					point.y() < pMin.y() - eps || point.y() > pMax.y() + eps ||
					point.z() < pMin.z() - eps || point.z() > pMax.z() + eps) {
					continue;
				}
				Body::particles.push_back(is_two_phase
					? new ParticleMixture(point, material, size)
					: new Particle(point, material, size));
			}
		}
		return;
	}

	// uniform mesh cell dimension
	const Vector3d cellDimension = mesh.getCellDimension();
	const double dx = cellDimension.x();
	const double dy = cellDimension.y();
	const double dz = cellDimension.z();
	if (dx <= 0.0 || dy <= 0.0 || dz <= 0.0) {
		return;
	}

	// particles in each direction
	const Vector3i particlesInDirection(2, 2, 2);

	// particle size
	const Vector3d particleSize(
		dx / particlesInDirection.x(),
		dy / particlesInDirection.y(),
		dz / particlesInDirection.z());

	// number of cells covering the cuboid bounding box
	const int ncx = std::max(1, static_cast<int>(std::ceil(span.x() / dx - eps)));
	const int ncy = std::max(1, static_cast<int>(std::ceil(span.y() / dy - eps)));
	const int ncz = std::max(1, static_cast<int>(std::ceil(span.z() / dz - eps)));

	// create the particles clipped strictly inside [pMin, pMax]
	for (int i = 0; i < ncx; ++i) {
		for (int j = 0; j < ncy; ++j) {
			for (int k = 0; k < ncz; ++k) {
				const Vector3d cellBase = pMin + Vector3d(dx * i, dy * j, dz * k);
				for (int m = 0; m < 8; ++m) {
					const Vector3d pt = cellBase + Vector3d(
						((m & 1) ? 0.75 : 0.25) * dx,
						((m & 2) ? 0.75 : 0.25) * dy,
						((m & 4) ? 0.75 : 0.25) * dz);
					if (pt.x() < pMin.x() - eps || pt.x() > pMax.x() + eps ||
						pt.y() < pMin.y() - eps || pt.y() > pMax.y() + eps ||
						pt.z() < pMin.z() - eps || pt.z() > pMax.z() + eps) {
						continue;
					}
					Body::particles.push_back(is_two_phase
						? new ParticleMixture(pt, material, particleSize)
						: new Particle(pt, material, particleSize));
				}
			}
		}
	}
}
