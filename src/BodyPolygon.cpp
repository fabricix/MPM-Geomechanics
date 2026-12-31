// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Body/BodyPolygon.h"
#include "Geometry.h"
#include "Model.h"
#include "Particle/ParticleMixture.h"
#include "Logger.h"

#include <math.h>

BodyPolygon::BodyPolygon():
materialId(0),extrudeDirection(""),extrudeDisplacement(0),distretizationLength(0) { }

BodyPolygon::~BodyPolygon() { }

void BodyPolygon::create(Mesh& mesh, Material* material) {

	if (mesh.isRefined()) {
		if (distretizationLength > 0.0) {
			Logger::warning("discretization_length is not supported for polygon bodies with mesh refinement");
			throw 0;
		}
		const int axis = extrudeDirection == "x" ? 0 : (extrudeDirection == "y" ? 1 : (extrudeDirection == "z" ? 2 : -1));
		if (axis < 0 || polygonPoints.size() < 3 || !std::isfinite(extrudeDisplacement) || extrudeDisplacement <= 0.0) {
			Logger::warning("Invalid polygon body extrusion for refined mesh");
			throw 0;
		}
		double start = polygonPoints.front()[axis];
		for (const Vector3d& point : polygonPoints) {
			if (!point.allFinite() || point[axis] != start) {
				Logger::warning("Polygon points must be finite and lie in the extrusion plane");
				throw 0;
			}
		}
		const double end = start + extrudeDisplacement;
		if (!std::isfinite(end)) {
			Logger::warning("Invalid polygon body extrusion limit");
			throw 0;
		}
		const bool twoPhase = ModelSetup::getTwoPhaseActive();
		for (Cell* cell : *mesh.getCells()) {
			const std::vector<Node*> nodes = cell->getNodes();
			const Vector3d minimum = nodes.at(0)->getCoordinates();
			const Vector3d size = (nodes.at(7)->getCoordinates() - minimum) / 2.0;
			for (int i = 0; i < 8; ++i) {
				Vector3d point = minimum + size.cwiseProduct(Vector3d((i & 1) ? 1.5 : 0.5,
					(i & 2) ? 1.5 : 0.5, (i & 4) ? 1.5 : 0.5));
				if (!mesh.getIsInsideMesh(point) || point[axis] < start || point[axis] >= end ||
					!Geometry::getInsidePolygon(polygonPoints, point, extrudeDirection)) continue;
				particles.push_back(twoPhase ? new ParticleMixture(point, material, size) : new Particle(point, material, size));
			}
		}
		polygonPoints.clear();
		return;
	}

	// unused for now
	(void)mesh;
	
	// cell dimension
	double cellDimension = this->distretizationLength <= 0 ? mesh.getCellDimension().mean() : this->distretizationLength;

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

	// reference point and extrusion bounds along extrudeDirection
	Vector3d p1 = minPoint;
	const int extAxis = extrudeDirection == "x" ? 0 : (extrudeDirection == "y" ? 1 : (extrudeDirection == "z" ? 2 : -1));
	if (extAxis < 0 || this->extrudeDisplacement <= 0.0) {
		polygonPoints.clear();
		return;
	}
	const double extStart = p1[extAxis];
	const double extEnd = extStart + this->extrudeDisplacement;
	const double eps = 1e-12;

	// create the body inside the polygon and strictly within [extStart, extEnd]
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
					if (pt[extAxis] < extStart - eps || pt[extAxis] > extEnd + eps) {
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
	// release memory
	polygonPoints.clear();
}
