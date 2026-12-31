// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Body/BodyPolygon.h"
#include "Geometry.h"
#include "Model.h"
#include "Particle/ParticleMixture.h"
#include "Logger.h"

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

BodyPolygon::BodyPolygon():
materialId(0),extrudeDirection(""),extrudeDisplacement(0),distretizationLength(0) { }

BodyPolygon::~BodyPolygon() { }

void BodyPolygon::create(Mesh& mesh, Material* material) {

	const size_t initialCount = Body::particles.size();

	if (mesh.isRefined()) {
		if (distretizationLength > 0.0) {
			Logger::warning("discretization_length is not supported for polygon bodies with mesh refinement");
			throw 0;
		}
		const int axis = extrudeDirection == "x" ? 0 : (extrudeDirection == "y" ? 1 : (extrudeDirection == "z" ? 2 : -1));
		if (axis < 0 || polygonPoints.size() < 3 || !isFiniteDouble(extrudeDisplacement) || extrudeDisplacement <= 0.0) {
			Logger::warning("Invalid polygon body extrusion for refined mesh");
			throw 0;
		}
		double start = polygonPoints.front()[axis];
		for (const Vector3d& point : polygonPoints) {
			if (!isFiniteVec3(point) || point[axis] != start) {
				Logger::warning("Polygon points must be finite and lie in the extrusion plane");
				throw 0;
			}
		}
		const double end = start + extrudeDisplacement;
		if (!isFiniteDouble(end)) {
			Logger::warning("Invalid polygon body extrusion limit");
			throw 0;
		}
		const double extEps = 1e-12 * std::max({1.0, std::abs(start), std::abs(end)});
		const bool twoPhase = ModelSetup::getTwoPhaseActive();
		for (Cell* cell : *mesh.getCells()) {
			const std::vector<Node*> nodes = cell->getNodes();
			const Vector3d minimum = nodes.at(0)->getCoordinates();
			const Vector3d size = (nodes.at(7)->getCoordinates() - minimum) / 2.0;
			for (int i = 0; i < 8; ++i) {
				Vector3d point = minimum + size.cwiseProduct(Vector3d((i & 1) ? 1.5 : 0.5,
					(i & 2) ? 1.5 : 0.5, (i & 4) ? 1.5 : 0.5));
				if (!mesh.getIsInsideMesh(point) || point[axis] < start - extEps || point[axis] >= end - extEps ||
					!Geometry::getInsidePolygon(polygonPoints, point, extrudeDirection)) continue;
				particles.push_back(twoPhase ? new ParticleMixture(point, material, size) : new Particle(point, material, size));
			}
		}
		if (Body::particles.size() == initialCount) {
			Logger::warning("Polygon body produced no particles on refined mesh; verify polygon bounds and mesh limits");
		}
		polygonPoints.clear();
		return;
	}

	// validate extrusion direction, displacement, and polygon vertices
	const int extAxis = extrudeDirection == "x" ? 0 : (extrudeDirection == "y" ? 1 : (extrudeDirection == "z" ? 2 : -1));
	if (extAxis < 0 || polygonPoints.size() < 3 || !isFiniteDouble(extrudeDisplacement) || extrudeDisplacement <= 0.0) {
		Logger::warning("Invalid polygon body definition (extrude_direction, extrude_displacement, or points)");
		polygonPoints.clear();
		return;
	}
	for (const Vector3d& point : polygonPoints) {
		if (!isFiniteVec3(point)) {
			Logger::warning("Polygon body points must be finite");
			polygonPoints.clear();
			return;
		}
	}

	// cell dimension
	double cellDimension = this->distretizationLength <= 0 ? mesh.getCellDimension().mean() : this->distretizationLength;
	if (!isFiniteDouble(cellDimension) || cellDimension <= 0.0) {
		Logger::warning("Polygon body discretization length / mesh cell dimension must be finite and positive");
		polygonPoints.clear();
		return;
	}

	// particles in each direction
	Vector3i particlesInDirection(2,2,2);

	// particle size
	Vector3d particleSize;
	particleSize.x()=cellDimension/particlesInDirection.x();
	particleSize.y()=cellDimension/particlesInDirection.y();
	particleSize.z()=cellDimension/particlesInDirection.z();

	// calculate the bounding box of the points
	vector<Vector3d> box;
	Geometry::getBoundingBox(this->polygonPoints,box);

	Vector3d minPoint = box.at(0); // left-lower point
	Vector3d maxPoint = box.at(1); // right-upper point

	// reference cell dimension
	double dx = cellDimension;
	double dy = cellDimension;
	double dz = cellDimension;

	// compute number of cells in each direction
	int ncellx(0), ncelly(0), ncellz(0);

	if (extrudeDirection=="y")
	{
		ncellx = (int)std::ceil((maxPoint.x()-minPoint.x())/dx);
		ncelly = (int)std::ceil(this->extrudeDisplacement/dy);
		ncellz = (int)std::ceil((maxPoint.z()-minPoint.z())/dz);
	}
	else if (extrudeDirection=="x")
	{
		ncellx = (int)std::ceil(this->extrudeDisplacement/dx);		
		ncelly = (int)std::ceil((maxPoint.y()-minPoint.y())/dy);
		ncellz = (int)std::ceil((maxPoint.z()-minPoint.z())/dz);
	}
	else if (extrudeDirection=="z")
	{
		ncellx = (int)std::ceil((maxPoint.x()-minPoint.x())/dx);
		ncelly = (int)std::ceil((maxPoint.y()-minPoint.y())/dy);
		ncellz = (int)std::ceil(this->extrudeDisplacement/dz);
	}

	// verify if is two phase calculations
	bool is_two_phase = ModelSetup::getTwoPhaseActive();

	// reference point and half-open extrusion bounds [extStart, extEnd)
	Vector3d p1 = minPoint;
	const double extStart = p1[extAxis];
	const double extEnd = extStart + this->extrudeDisplacement;
	if (!isFiniteDouble(extEnd)) {
		Logger::warning("Invalid polygon body extrusion limit");
		polygonPoints.clear();
		return;
	}
	const double extEps = 1e-12 * std::max({1.0, std::abs(extStart), std::abs(extEnd)});

	// create the body inside the polygon and within half-open [extStart, extEnd)
	for (int i = 0; i < ncellx; ++i)
	{    
		for (int j = 0; j < ncelly; ++j)
		{
			for (int k = 0; k < ncellz; ++k)
			{ 
				const Vector3d cellBase = p1 + Vector3d(dx * i, dy * j, dz * k);
				for (int m = 0; m < 8; ++m) {
					const Vector3d pt = cellBase + Vector3d(
						((m & 1) ? 0.75 : 0.25) * dx,
						((m & 2) ? 0.75 : 0.25) * dy,
						((m & 4) ? 0.75 : 0.25) * dz);
					if (pt[extAxis] < extStart - extEps || pt[extAxis] >= extEnd - extEps) {
						continue;
					}
					if (Geometry::getInsidePolygon(this->polygonPoints, pt, this->extrudeDirection)) {
						Body::particles.push_back(is_two_phase
							? new ParticleMixture(pt, material, particleSize)
							: new Particle(pt, material, particleSize));
					}
				}
			}
		}
	}
	if (Body::particles.size() == initialCount) {
		Logger::warning("Polygon body produced no particles; verify polygon geometry, extrusion, and cell dimensions");
	}
	// release memory
	polygonPoints.clear();
}
