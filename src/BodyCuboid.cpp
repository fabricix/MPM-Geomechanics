// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Body/BodyCuboid.h"
#include "Logger.h"
#include "Particle/ParticleMixture.h"
#include "Model.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>

namespace {

inline bool isFiniteDouble(double v) {
	std::uint64_t bits = 0;
	std::memcpy(&bits, &v, sizeof(bits));
	return (bits & 0x7ff0000000000000ULL) != 0x7ff0000000000000ULL;
}

inline bool isFiniteVec3(const Vector3d& v) {
	return isFiniteDouble(v.x()) && isFiniteDouble(v.y()) && isFiniteDouble(v.z());
}

} // namespace

void BodyCuboid::create(Mesh& mesh, Material* material) {

	if (!isFiniteVec3(pointP1) || !isFiniteVec3(pointP2)) {
		Logger::warning("Cuboid body corner coordinates must be finite");
		return;
	}

	// normalize opposite corners so P1/P2 order does not produce an empty body
	const Vector3d pMin = pointP1.cwiseMin(pointP2);
	const Vector3d pMax = pointP1.cwiseMax(pointP2);
	const Vector3d span = pMax - pMin;
	if (!isFiniteVec3(span) || span.x() <= 0.0 || span.y() <= 0.0 || span.z() <= 0.0) {
		Logger::warning("Cuboid body must have positive finite dimensions along all axes");
		return;
	}

	// verify if is two phase calculations
	const bool is_two_phase = ModelSetup::getTwoPhaseActive();
	const size_t initialCount = Body::particles.size();
	const Vector3d coordEps(
		1e-12 * std::max({1.0, std::abs(pMin.x()), std::abs(pMax.x())}),
		1e-12 * std::max({1.0, std::abs(pMin.y()), std::abs(pMax.y())}),
		1e-12 * std::max({1.0, std::abs(pMin.z()), std::abs(pMax.z())}));

	// multilevel refined mesh: seed 2x2x2 particles per leaf cell clipped to half-open [pMin, pMax)
	if (mesh.isRefined()) {
		for (Cell* cell : *mesh.getCells()) {
			const std::vector<Node*> nodes = cell->getNodes();
			const Vector3d minimum = nodes.at(0)->getCoordinates();
			const Vector3d maximum = nodes.at(7)->getCoordinates();
			if (maximum.x() < pMin.x() - coordEps.x() || minimum.x() > pMax.x() + coordEps.x() ||
				maximum.y() < pMin.y() - coordEps.y() || minimum.y() > pMax.y() + coordEps.y() ||
				maximum.z() < pMin.z() - coordEps.z() || minimum.z() > pMax.z() + coordEps.z()) {
				continue;
			}
			const Vector3d size = (maximum - minimum) / 2.0;
			for (int m = 0; m < 8; ++m) {
				const Vector3d point = minimum + size.cwiseProduct(Vector3d(
					(m & 1) ? 1.5 : 0.5,
					(m & 2) ? 1.5 : 0.5,
					(m & 4) ? 1.5 : 0.5));
				if (!mesh.getIsInsideMesh(point)) continue;
				if (point.x() < pMin.x() - coordEps.x() || point.x() >= pMax.x() - coordEps.x() ||
					point.y() < pMin.y() - coordEps.y() || point.y() >= pMax.y() - coordEps.y() ||
					point.z() < pMin.z() - coordEps.z() || point.z() >= pMax.z() - coordEps.z()) {
					continue;
				}
				Body::particles.push_back(is_two_phase
					? new ParticleMixture(point, material, size)
					: new Particle(point, material, size));
			}
		}
		if (Body::particles.size() == initialCount) {
			Logger::warning("Cuboid body produced no particles; verify bounds and mesh limits");
		}
		return;
	}

	// uniform mesh cell dimension
	const Vector3d cellDimension = mesh.getCellDimension();
	const double dx = cellDimension.x();
	const double dy = cellDimension.y();
	const double dz = cellDimension.z();
	if (!isFiniteVec3(cellDimension) || dx <= 0.0 || dy <= 0.0 || dz <= 0.0) {
		Logger::warning("Mesh cell dimensions must be finite and positive for cuboid creation");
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
	const double ratioEps = 1e-12;
	const int ncx = std::max(1, static_cast<int>(std::ceil(span.x() / dx - ratioEps)));
	const int ncy = std::max(1, static_cast<int>(std::ceil(span.y() / dy - ratioEps)));
	const int ncz = std::max(1, static_cast<int>(std::ceil(span.z() / dz - ratioEps)));

	// create the particles clipped to half-open [pMin, pMax)
	for (int i = 0; i < ncx; ++i) {
		for (int j = 0; j < ncy; ++j) {
			for (int k = 0; k < ncz; ++k) {
				const Vector3d cellBase = pMin + Vector3d(dx * i, dy * j, dz * k);
				for (int m = 0; m < 8; ++m) {
					const Vector3d pt = cellBase + Vector3d(
						((m & 1) ? 0.75 : 0.25) * dx,
						((m & 2) ? 0.75 : 0.25) * dy,
						((m & 4) ? 0.75 : 0.25) * dz);
					if (pt.x() < pMin.x() - coordEps.x() || pt.x() >= pMax.x() - coordEps.x() ||
						pt.y() < pMin.y() - coordEps.y() || pt.y() >= pMax.y() - coordEps.y() ||
						pt.z() < pMin.z() - coordEps.z() || pt.z() >= pMax.z() - coordEps.z()) {
						continue;
					}
					Body::particles.push_back(is_two_phase
						? new ParticleMixture(pt, material, particleSize)
						: new Particle(pt, material, particleSize));
				}
			}
		}
	}

	if (Body::particles.size() == initialCount) {
		Logger::warning("Cuboid body produced no particles; verify bounds and cell dimensions");
	}
}
