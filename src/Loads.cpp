// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Loads.h"
#include "Model.h"
#include "Geometry.h"
#include "Input.h"
#include "Warning.h"
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <limits>

namespace Loads 
{
	vector<PrescribedPorePressure> prescribedPorePressureParticlesList;
	NodalPointLoadData nodalPointLoadList;
    vector<PrescribedVelocity> prescribedVelocities;
}

vector<Loads::PrescribedVelocity>& Loads::getPrescribedVelocities() { return prescribedVelocities; }

void Loads::resetPrescribedVelocityReactions() {
	
	if (prescribedVelocities.empty()) return;

    for (auto& condition : prescribedVelocities) {
        condition.nodalReactionForces.clear();
    }
}

void Loads::setPrescribedVelocity(vector<Body*>& bodies) {
	
	Input::getPrescribedVelocity(bodies,prescribedVelocities);
}

Loads::NodalPointLoadData& Loads::getNodalPointList() { return nodalPointLoadList; }

void Loads::setGravity(vector<Body*>& bodies) {

	// return if gravity is not activated
	if (!ModelSetup::getGravityActive()) { return; }

	// get gravity
	Vector3d gravity = ModelSetup::getGravity();

	// is two-phase calculations 
	bool isTwoPhase = ModelSetup::getTwoPhaseActive();

	// for each body
	for (size_t ibody = 0; ibody < bodies.size(); ++ibody){

		// get particles
		vector<Particle*>* particles = bodies.at(ibody)->getParticles();

		// for each particle 
		for (size_t i = 0; i < particles->size(); ++i) {

			// get particle handle
			Particle* particle = particles->at(i);

			// compute the gravitational force of solid
			particle->addExternalForce(particle->getMass()*gravity);

			if (isTwoPhase)
			{
				// body force of fluid to solid phase
				particle->addExternalForce(particle->getMassFluid()*gravity);

				// body force of fluid in fluid phase
				particle->addExternalForceFluid(particle->getMassFluid()*gravity);
			}
		}
	}
}

void Loads::setLoadDistributedBox(vector<Body*>& bodies, vector<Loads::LoadDistributedBox> loads, bool refinedMesh) {

	// for each load box
	for (size_t iload = 0; iload < loads.size(); ++iload)
	{
		const auto& load = loads.at(iload);
		if (refinedMesh && load.surfaceAxis < 0) {
			Warning::printMessage("A distributed load on a refined mesh requires surface_normal (+x, -x, +y, -y, +z or -z)");
			throw 0;
		}
		if (load.surfaceAxis >= 0) {
			struct Patch { Particle* particle; double x0, x1, y0, y1, face; };
			vector<Patch> selected;
			const int axis = load.surfaceAxis;
			const int x = (axis + 1) % 3, y = (axis + 2) % 3;
			double outerFace = -std::numeric_limits<double>::infinity();
			double scale = 1.0;
			for (Body* body : bodies) for (Particle* particle : *body->getParticles()) {
				const Vector3d& p = particle->getPosition();
				if (!Geometry::getInsideBox(load.pointP1, load.pointP2, p)) continue;
				const Vector3d& size = particle->getSize();
				if (!size.allFinite() || (size.array() <= 0).any() || !p.allFinite()) {
					Warning::printMessage("Invalid particle dimensions for a surface distributed load");
					throw 0;
				}
				const double face = load.surfaceSide * p[axis] + size[axis] / 2.0;
				selected.push_back({particle, p[x]-size[x]/2, p[x]+size[x]/2,
					p[y]-size[y]/2, p[y]+size[y]/2, face});
				outerFace = std::max(outerFace, face);
				scale = std::max(scale, p.cwiseAbs().maxCoeff() + size.maxCoeff());
			}
			if (selected.empty()) {
				Warning::printMessage("Surface distributed load selects no particles");
				throw 0;
			}
			const double tolerance = 1e-10 * scale;
			vector<Patch> surface;
			for (const Patch& p : selected) if (outerFace - p.face <= tolerance) surface.push_back(p);
			std::sort(surface.begin(), surface.end(), [](const Patch& a, const Patch& b) { return a.x0 < b.x0; });
			double maxWidth = 0;
			for (const Patch& p : surface) maxWidth = std::max(maxWidth, p.x1-p.x0);
			// A projected area must belong to exactly one outer particle. This also
			// rejects nonplanar surfaces that a single planar load cannot represent.
			for (const Patch& p : selected) {
				double covered = 0;
				const auto first = std::lower_bound(surface.begin(), surface.end(), p.x0-maxWidth-tolerance,
					[](const Patch& s, double x0) { return s.x0 < x0; });
				for (auto it = first; it != surface.end(); ++it) {
					const Patch& s = *it;
					if (s.x0 >= p.x1 - tolerance) break;
					if (s.x1 <= p.x0 + tolerance) continue;
					const double dx = std::max(0.0, std::min(p.x1, s.x1) - std::max(p.x0, s.x0));
					const double dy = std::max(0.0, std::min(p.y1, s.y1) - std::max(p.y0, s.y0));
					covered += dx * dy;
				}
				const double area = (p.x1-p.x0)*(p.y1-p.y0);
				if (std::abs(covered-area) > 1e-8*area + tolerance*tolerance) {
					Warning::printMessage("Surface distributed load requires a planar, nonoverlapping outer particle layer covering the selected particles");
					throw 0;
				}
			}
			double totalArea = 0;
			for (const Patch& p : surface) totalArea += (p.x1-p.x0)*(p.y1-p.y0);
			if (!std::isfinite(totalArea) || totalArea <= 0) {
				Warning::printMessage("Invalid surface area for distributed load");
				throw 0;
			}
			for (const Patch& p : surface) {
				const double area = (p.x1-p.x0)*(p.y1-p.y0);
				p.particle->addExternalForce(load.load * (area / totalArea));
			}
			continue;
		}
		// get total particle in the box 
		int totalParticles = 0;
		for (size_t ibody = 0; ibody < bodies.size(); ++ibody){

			// get particles
			vector<Particle*>* particles = bodies.at(ibody)->getParticles();

			// for each particle 
			for (size_t i = 0; i < particles->size(); ++i) {

				// verify if the particle is inside the box and count total particles
				if(Geometry::getInsideBox(loads.at(iload).pointP1, loads.at(iload).pointP2, particles->at(i)->getPosition())){

					totalParticles++;
				}
			}
		}

		// distributed load between  particles
		for (size_t ibody = 0; ibody < bodies.size(); ++ibody){

			// get particles
			vector<Particle*>* particles = bodies.at(ibody)->getParticles();

			// for each particle 
			for (size_t i = 0; i < particles->size(); ++i) {

				// distributed the load in particles inside the box
				if(Geometry::getInsideBox(loads.at(iload).pointP1, loads.at(iload).pointP2, particles->at(i)->getPosition()))
				{
					particles->at(i)->addExternalForce(loads.at(iload).load/totalParticles);
				}
			}
		}
	}
}

void Loads::setPrescribedPorePressureBox(vector<Body*>& bodies, vector<Loads::PressureBox> loads) {

	// for each pressure box
	for (size_t iload = 0; iload < loads.size(); ++iload)
	{
		// for each body
		for (size_t ibody = 0; ibody < bodies.size(); ++ibody){

			// get particles
			vector<Particle*>* particles = bodies.at(ibody)->getParticles();

			// for each particle 
			for (size_t ipart = 0; ipart < particles->size(); ++ipart) {

				// verify if particle is inside the box and store its index for set up the pressure during simulation
				if(Geometry::getInsideBox(loads.at(iload).pointP1, loads.at(iload).pointP2, particles->at(ipart)->getPosition()))
				{
					// create the particle list
					Loads::prescribedPorePressureParticlesList.push_back(Loads::PrescribedPorePressure(static_cast<unsigned int>(ibody), static_cast<unsigned int>(ipart),loads.at(iload).pressure));

					// set the pressure in particle
					particles->at(ipart)->setPressureFluid(loads.at(iload).pressure);
				}
			}
		}
	}
}

void Loads::setPrescribedPorePressureBoundaryForceBox(vector<Body*>& bodies, vector<Loads::PressureBoundaryForceBox> loads) {

	// for each pressure force box
	for (size_t iload = 0; iload < loads.size(); ++iload)
	{
		// for each body
		for (size_t ibody = 0; ibody < bodies.size(); ++ibody){

			// get particles
			vector<Particle*>* particles = bodies.at(ibody)->getParticles();

			// for each particle 
			for (size_t ipart = 0; ipart < particles->size(); ++ipart) {

				// verify is particle is inside the box and configure the pressure force
				if(Geometry::getInsideBox(loads.at(iload).pointP1, loads.at(iload).pointP2, particles->at(ipart)->getPosition()))
				{
					// set external boundary condition of fluid phase
					bodies.at(ibody)->getParticles()->at(ipart)->addExternalForceFluid(-loads.at(iload).pressureForce);
				}
			}
		}
	}
}

void Loads::updatePrescribedPorePressure(vector<Body*>* bodies) {

	// for each particle in prescribed pressure list
	for (size_t i = 0; i < Loads::prescribedPorePressureParticlesList.size(); ++i)
	{	
		// get bodies and particles indexes and pressure value
		const int ibody = Loads::prescribedPorePressureParticlesList.at(i).bodyIndex;
		const int ipart = Loads::prescribedPorePressureParticlesList.at(i).particleIndex;
		const double ipressure = Loads::prescribedPorePressureParticlesList.at(i).pressure;

		// setup pressure at particle
		bodies->at(ibody)->getParticles()->at(ipart)->setPressureFluid(ipressure);
	}
}

void Loads::configureNodalPointLoads(Mesh* mesh)
{
	Loads::NodalPointLoadData loadlist = Input::readNodalPointLoads();

	if (!mesh->isRefined()) {
		for (auto& ipoint : loadlist.points)
		{
			double min_distance = 1e10;
			int node_id = -1;
			size_t ipoint_indx = 0;

			// for each load point calculate the min distance inside the nodes
			for (const auto& inode : mesh->getNodesInCell(ipoint))
			{
				Vector3d xI = mesh->getNodes()->at(inode)->getCoordinates();
				double new_distance = (xI - ipoint).norm();
				if (new_distance <= min_distance)
				{
					min_distance = new_distance;
					node_id = mesh->getNodes()->at(inode)->getId();
				}
			}

			if (node_id==-1)
				Warning::printMessage("Bad point load node id configuration");
			else
				loadlist.nodal_ids.at(ipoint_indx)=node_id;
		}
		nodalPointLoadList = loadlist;
		return;
	}

	Loads::NodalPointLoadData configured;
	for (size_t ipoint_indx = 0; ipoint_indx < loadlist.points.size(); ++ipoint_indx)
	{	
		const Vector3d& ipoint = loadlist.points[ipoint_indx];
		Cell* cell = mesh->getContainingCell(ipoint);
		if (!cell) throw std::runtime_error("Point load lies outside the physical mesh");
		double min_distance = std::numeric_limits<double>::infinity();
		int node_id = -1;

		// for each load point calculate the min distance inside the nodes
		for (const auto& entry : cell->getContributionNodes())
		{	
			Node* node = entry.second;
			Vector3d xI = node->getCoordinates();
			
			double new_distance = (xI - ipoint).norm();

			if (new_distance <= min_distance)
			{
				min_distance = new_distance;
				node_id = node->getId();
			}
		}

		if (node_id == -1) throw std::runtime_error("Point load has no mesh node");
		const auto append = [&](int id, double weight) {
			configured.points.push_back(ipoint);
			configured.loads.push_back(weight * loadlist.loads[ipoint_indx]);
			configured.nodal_ids.push_back(id);
		};
		// Apply the transpose of the displacement constraint, preserving virtual work.
		for (const auto& master : mesh->getIndependentNodes(node_id))
			append(master.first, master.second);
	}
	// set nodal-id load vector
	nodalPointLoadList = configured;
}

void Loads::setInitialPorePressureBox(vector<Body*>& bodies, vector<Loads::PressureBox> loads) {

	// for each pressure box
	for (size_t iload = 0; iload < loads.size(); ++iload)
	{
		// for each body
		for (size_t ibody = 0; ibody < bodies.size(); ++ibody){

			// get particles
			vector<Particle*>* particles = bodies.at(ibody)->getParticles();

			// for each particle 
			for (size_t i = 0; i < particles->size(); ++i) {

				// verify is the particle is inside the box and configure the pressure
				if(Geometry::getInsideBox(loads.at(iload).pointP1, loads.at(iload).pointP2, particles->at(i)->getPosition()))
				{
					particles->at(i)->setPressureFluid(loads.at(iload).pressure);
				}
			}
		}
	}
}

void Loads::setInitialPorePressureMaterial(vector<Body*>& bodies, vector<Loads::PressureMaterial> loads) {

	// for each load box
	for (size_t iload = 0; iload < loads.size(); ++iload)
	{
		// get material
		int materialId = loads.at(iload).materialId;
		
		// get pressure
		double pressure = loads.at(iload).pressure;

		// for each material 
		for (size_t ibody = 0; ibody < bodies.size(); ++ibody){

			// get particles
			vector<Particle*>* particles = bodies.at(ibody)->getParticles();

			// verify the material of each particle and setup the pressure 
			for (size_t i = 0; i < particles->size(); ++i) {

				if (particles->at(i)->getMaterialId()==materialId){

					particles->at(i)->setPressureFluid(pressure);
				}
				
			}
		}
	}
}

void Loads::setInitialVelocity(vector<Body*>& bodies) {

	// for each body
	for (auto& body : bodies) {

		// get particles
		auto* particles = body->getParticles();

		// apply initial velocity
		for (auto& particle : *particles) {
			particle->setVelocity(body->getInitialVelocity());
		}
	}
}
