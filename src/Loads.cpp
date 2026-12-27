// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Loads.h"
#include "Model.h"
#include "Geometry.h"
#include "Input.h"
#include "Logger.h"
#include "Eigen/Dense"
#include <cmath>
#include <algorithm>
#include <limits>
#include <stdexcept>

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
				const double saturation = particle->getSaturation();
				if (saturation > 0.0) {
					const Vector3d fluidWeight = (saturation * particle->getMassFluid()) * gravity;

					// body force of fluid to solid phase
					particle->addExternalForce(fluidWeight);

					// body force of fluid in fluid phase
					particle->addExternalForceFluid(fluidWeight);
				}
			}
		}
	}
}

void Loads::setLoadDistributedBox(vector<Body*>& bodies, vector<Loads::LoadDistributedBox> loads) {

	// for each load box
	for (size_t iload = 0; iload < loads.size(); ++iload)
	{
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
			Logger::warning("Bad point load node id configuration");
		else
			loadlist.nodal_ids.at(ipoint_indx)=node_id;
	}
	// set nodal-id load vector
	nodalPointLoadList = loadlist;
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

namespace {
	double tpsKernel(double r) {
		return (r > 0.0) ? (r * r * std::log(r)) : 0.0;
	}

	void computeHorizontalNormalization(const std::vector<Vector3d>& pts,
	                                    Vector3d& originOut,
	                                    double& scaleOut) {
		double sumX = 0.0;
		double sumY = 0.0;
		for (const auto& p : pts) {
			sumX += p.x();
			sumY += p.y();
		}
		const double invN = 1.0 / static_cast<double>(pts.size());
		originOut = Vector3d(sumX * invN, sumY * invN, 0.0);

		double maxExtent = 0.0;
		for (const auto& p : pts) {
			maxExtent = std::max(maxExtent, std::abs(p.x() - originOut.x()));
			maxExtent = std::max(maxExtent, std::abs(p.y() - originOut.y()));
		}
		scaleOut = (maxExtent > 1.0e-12) ? maxExtent : 1.0;
	}
} // namespace

bool Loads::fitPhreaticSurface(Loads::PhreaticSurface& surface) {
	surface.fitted = false;

	switch (surface.type) {
		case PhreaticSurfaceType::NONE:
			return false;

		case PhreaticSurfaceType::PLANE: {
			if (surface.controlPoints.empty()) {
				surface.coordScale = 1.0;
				surface.fitted = true;
				return true;
			}
			if (surface.controlPoints.size() != 3) {
				Logger::warning("Phreatic plane requires either 0 points (using point/slopes) or exactly 3 points.");
				return false;
			}
			const Vector3d& p1 = surface.controlPoints[0];
			const Vector3d& p2 = surface.controlPoints[1];
			const Vector3d& p3 = surface.controlPoints[2];
			const Vector3d normal = (p2 - p1).cross(p3 - p1);
			if (std::abs(normal.z()) <= 1.0e-12) {
				Logger::warning("Phreatic plane control points are collinear or define a vertical plane.");
				return false;
			}
			surface.referencePoint = p1;
			surface.slopeX = -normal.x() / normal.z();
			surface.slopeY = -normal.y() / normal.z();
			surface.coordScale = 1.0;
			surface.fitted = true;
			return true;
		}

		case PhreaticSurfaceType::QUADRATIC: {
			if (surface.controlPoints.empty()) {
				surface.referencePoint = Vector3d::Zero();
				surface.coordScale = 1.0;
				surface.fitted = true;
				return true;
			}
			if (surface.controlPoints.size() < 6) {
				Logger::warning("Phreatic quadratic surface requires at least 6 control points (or 6 direct coefficients).");
				return false;
			}

			computeHorizontalNormalization(surface.controlPoints, surface.referencePoint, surface.coordScale);
			const Eigen::Index n = static_cast<Eigen::Index>(surface.controlPoints.size());
			Eigen::MatrixXd A(n, 6);
			Eigen::VectorXd z(n);

			for (Eigen::Index i = 0; i < n; ++i) {
				const auto& pt = surface.controlPoints[static_cast<size_t>(i)];
				const double xi = (pt.x() - surface.referencePoint.x()) / surface.coordScale;
				const double eta = (pt.y() - surface.referencePoint.y()) / surface.coordScale;
				A(i, 0) = 1.0;
				A(i, 1) = xi;
				A(i, 2) = eta;
				A(i, 3) = xi * xi;
				A(i, 4) = xi * eta;
				A(i, 5) = eta * eta;
				z(i) = pt.z();
			}

			const auto qr = A.colPivHouseholderQr();
			if (qr.rank() < 6) {
				Logger::warning("Phreatic quadratic control points are rank-deficient; cannot fit 3D quadratic surface.");
				return false;
			}

			const Eigen::VectorXd coeffs = qr.solve(z);
			if (!coeffs.allFinite()) {
				Logger::warning("Phreatic quadratic surface fit produced non-finite coefficients.");
				return false;
			}
			for (int j = 0; j < 6; ++j) {
				surface.quadraticCoeffs[static_cast<size_t>(j)] = coeffs(j);
			}
			surface.fitted = true;
			return true;
		}

		case PhreaticSurfaceType::RBF: {
			if (surface.controlPoints.size() < 3) {
				Logger::warning("Phreatic RBF (thin-plate spline) surface requires at least 3 control points.");
				return false;
			}
			if (surface.smoothing < 0.0) {
				Logger::warning("Phreatic RBF smoothing parameter must be non-negative.");
				return false;
			}

			computeHorizontalNormalization(surface.controlPoints, surface.referencePoint, surface.coordScale);
			const Eigen::Index n = static_cast<Eigen::Index>(surface.controlPoints.size());
			const Eigen::Index m = n + 3;

			Eigen::MatrixXd M = Eigen::MatrixXd::Zero(m, m);
			Eigen::VectorXd rhs = Eigen::VectorXd::Zero(m);

			for (Eigen::Index i = 0; i < n; ++i) {
				const auto& pi = surface.controlPoints[static_cast<size_t>(i)];
				const double xi = (pi.x() - surface.referencePoint.x()) / surface.coordScale;
				const double eta_i = (pi.y() - surface.referencePoint.y()) / surface.coordScale;

				rhs(i) = pi.z();
				M(i, n + 0) = 1.0;
				M(i, n + 1) = xi;
				M(i, n + 2) = eta_i;
				M(n + 0, i) = 1.0;
				M(n + 1, i) = xi;
				M(n + 2, i) = eta_i;

				M(i, i) = surface.smoothing;
				for (Eigen::Index j = i + 1; j < n; ++j) {
					const auto& pj = surface.controlPoints[static_cast<size_t>(j)];
					const double xj = (pj.x() - surface.referencePoint.x()) / surface.coordScale;
					const double eta_j = (pj.y() - surface.referencePoint.y()) / surface.coordScale;
					const double r = std::hypot(xi - xj, eta_i - eta_j);
					const double phi = tpsKernel(r);
					M(i, j) = phi;
					M(j, i) = phi;
				}
			}

			const auto lu = M.fullPivLu();
			if (!lu.isInvertible()) {
				Logger::warning("Phreatic RBF (thin-plate spline) system is singular (check for duplicate or collinear points).");
				return false;
			}

			const Eigen::VectorXd sol = lu.solve(rhs);
			if (!sol.allFinite()) {
				Logger::warning("Phreatic RBF (thin-plate spline) fit produced non-finite weights.");
				return false;
			}

			surface.rbfWeights.resize(static_cast<size_t>(n));
			for (Eigen::Index i = 0; i < n; ++i) {
				surface.rbfWeights[static_cast<size_t>(i)] = sol(i);
			}
			surface.rbfPoly[0] = sol(n + 0);
			surface.rbfPoly[1] = sol(n + 1);
			surface.rbfPoly[2] = sol(n + 2);
			surface.fitted = true;
			return true;
		}
	}

	return false;
}

double Loads::evaluatePhreaticElevation(const Loads::PhreaticSurface& surface, double x, double y) {
	if (!surface.fitted) {
		return 0.0;
	}

	switch (surface.type) {
		case PhreaticSurfaceType::PLANE:
			return surface.referencePoint.z()
			     + surface.slopeX * (x - surface.referencePoint.x())
			     + surface.slopeY * (y - surface.referencePoint.y());

		case PhreaticSurfaceType::QUADRATIC: {
			const double xi = (x - surface.referencePoint.x()) / surface.coordScale;
			const double eta = (y - surface.referencePoint.y()) / surface.coordScale;
			const auto& c = surface.quadraticCoeffs;
			return c[0] + c[1] * xi + c[2] * eta + c[3] * xi * xi + c[4] * xi * eta + c[5] * eta * eta;
		}

		case PhreaticSurfaceType::RBF: {
			const double xi = (x - surface.referencePoint.x()) / surface.coordScale;
			const double eta = (y - surface.referencePoint.y()) / surface.coordScale;
			double zw = surface.rbfPoly[0] + surface.rbfPoly[1] * xi + surface.rbfPoly[2] * eta;
			for (size_t i = 0; i < surface.controlPoints.size(); ++i) {
				const auto& pt = surface.controlPoints[i];
				const double xj = (pt.x() - surface.referencePoint.x()) / surface.coordScale;
				const double eta_j = (pt.y() - surface.referencePoint.y()) / surface.coordScale;
				zw += surface.rbfWeights[i] * tpsKernel(std::hypot(xi - xj, eta - eta_j));
			}
			return zw;
		}

		case PhreaticSurfaceType::NONE:
		default:
			return 0.0;
	}
}

double Loads::computeHydrostaticPressure(const Loads::PhreaticSurface& surface,
                                         const Vector3d& position,
                                         double fluidDensity,
                                         double gravityMagnitude) {
	const double zw = evaluatePhreaticElevation(surface, position.x(), position.y());
	const double depth = zw - position.z();
	return (depth > 0.0 && fluidDensity > 0.0 && gravityMagnitude > 0.0)
	     ? (fluidDensity * gravityMagnitude * depth)
	     : 0.0;
}

void Loads::setInitialPorePressureMaterial(vector<Body*>& bodies, vector<Loads::PressureMaterial> loads) {

	const bool isOneWay =
		(ModelSetup::getHydroMechanicalCouplingType() == ModelSetup::HydroMechanicalCouplingType::ONE_WAY);

	// for each initial pressure entry
	for (size_t iload = 0; iload < loads.size(); ++iload)
	{
		Loads::PressureMaterial& load = loads.at(iload);
		const int materialId = load.materialId;

		if (load.usePhreaticSurface) {
			if (!load.phreaticSurface.fitted && !fitPhreaticSurface(load.phreaticSurface)) {
				Logger::error("Failed to fit 3D phreatic surface for material_id " + std::to_string(materialId) + ".");
				continue;
			}
		}

		// for each body
		for (size_t ibody = 0; ibody < bodies.size(); ++ibody){

			// get particles
			vector<Particle*>* particles = bodies.at(ibody)->getParticles();

			// verify the material of each particle and setup the pressure
			for (size_t i = 0; i < particles->size(); ++i) {

				Particle* particle = particles->at(i);
				if (particle->getMaterialId() != materialId) {
					continue;
				}

				double pressure = load.pressure;
				if (load.usePhreaticSurface) {
					const double rhoF = (load.fluidDensity >= 0.0)
					                  ? load.fluidDensity
					                  : particle->getDensityFluid();
					double g = load.gravity;
					if (g < 0.0) {
						if (ModelSetup::getGravityActive() && ModelSetup::getGravity().z() != 0.0) {
							g = std::abs(ModelSetup::getGravity().z());
						} else if (particle->getMaterial() != nullptr) {
							g = particle->getMaterial()->getReferenceGravity();
						} else {
							g = 9.81;
						}
					}
					const double zw = evaluatePhreaticElevation(
						load.phreaticSurface, particle->getPosition().x(), particle->getPosition().y());
					const double depth = zw - particle->getPosition().z();
					if (depth > 0.0) {
						particle->setSaturation(1.0);
						pressure = (rhoF > 0.0 && g > 0.0) ? (rhoF * g * depth) : 0.0;
					} else {
						// Above (or on) the phreatic surface: deactivate fluid phase
						particle->setSaturation(0.0);
						pressure = 0.0;
					}
				}

				particle->setPressureFluid(pressure);
				if (isOneWay) {
					particle->setPorePressure(pressure);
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
