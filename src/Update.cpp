// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Update.h"
#include "Loads.h"
#include "Logger.h"
#include "Interpolation.h"
#include "Seismic.h"
#include <array>
#include <map>
#include <set>
#include <limits>
#include <exception>
#include <sstream>
#include <stdexcept>
#include "Mesh/NodeMixture.h"

void Update::prescribedVelocityNodes(Mesh* mesh, bool constrainForce) {
	
	if(Loads::getPrescribedVelocities().empty()) return;

    try {
        // Contact bodies have independent fields; other nodes have one shared field.
        // Use explicit active flags instead of NaN sentinels so -ffast-math builds stay valid.
        struct NodalPrescription {
            std::array<bool, 3> active{false, false, false};
            std::array<double, 3> velocity{0.0, 0.0, 0.0};
            std::array<size_t, 3> owner{0, 0, 0};
        };
        std::map<std::pair<int,int>, NodalPrescription> values;
        auto& contact = mesh->getContactNodes();
        auto& conditions = Loads::getPrescribedVelocities();
        for (size_t conditionIndex = 0; conditionIndex < conditions.size(); ++conditionIndex) {
            auto& condition = conditions[conditionIndex];
            for (auto* p : condition.particles) {
                if (!p->getActive()) {
                    Logger::warning("Prescribed velocity particle is inactive; inactive particles skipped");
                    continue;
                }
                for (const auto& contribution : *p->getContributionNodes()) {
                    if (contribution.getWeight() <= 1e-12) continue;
                    const int id = contribution.getNodeId();
                    const auto it = contact.find(id);
                    const int body = it == contact.end() ? -1 : static_cast<int>(p->getBodyId());
                    auto& entry = values[std::make_pair(id, body)];
                    for (int axis = 0; axis < 3; ++axis) {
                        if (!condition.constrained[axis]) continue;
                        if (entry.active[axis] && entry.velocity[axis] != condition.velocity[axis]) {
                            Logger::warning("Conflicting prescribed velocities on a shared grid field");
                            throw(0);
                        }
                        // Attribute a shared component to the first condition, without duplicating its reaction.
                        if (!entry.active[axis]) {
                            entry.active[axis] = true;
                            entry.owner[axis] = conditionIndex;
                        }
                        entry.velocity[axis] = condition.velocity[axis];
                    }
                }
            }
        }
        for (const auto& item : values) {
            const auto& key = item.first;
            const auto& prescribed = item.second;
            auto* node = mesh->getNodes()->at(key.first);
            const auto it = contact.find(key.first);
            if (it == contact.end()) {
                auto value = constrainForce ? node->getTotalForce() : node->getMomentum();
                for (int axis = 0; axis < 3; ++axis) {
                    if (!prescribed.active[axis]) continue;
                    if (constrainForce)
                        conditions[prescribed.owner[axis]].nodalReactionForces
                            .try_emplace(key.first, Vector3d::Zero()).first->second[axis] -= value[axis];
                    value[axis] = constrainForce ? 0 : node->getMass()*prescribed.velocity[axis];
                }
                if (constrainForce) node->setTotalForce(value); else node->setMomentum(value);
            } else {
                auto& data = it->second;
                const bool master = key.second == data.bodyMasterId;
                if (!master && key.second != data.bodySlaveId) {
                    Logger::warning("Prescribed velocity body is absent from contact field");
                    throw(0);
                }
                Vector3d& value = constrainForce ? (master ? data.totalForceMaster : data.totalForceSlave)
                                                : (master ? data.momentumMaster : data.momentumSlave);
                const double mass = master ? data.massMaster : data.massSlave;
                for (int axis = 0; axis < 3; ++axis) {
                    if (!prescribed.active[axis]) continue;
                    if (constrainForce)
                        conditions[prescribed.owner[axis]].nodalReactionForces
                            .try_emplace(key.first, Vector3d::Zero()).first->second[axis] -= value[axis];
                    value[axis] = constrainForce ? 0 : mass*prescribed.velocity[axis];
                }
            }
        }
    }
    catch (...)
    {
        Logger::warning("Unable to apply prescribed nodal velocities");
        throw;
    }
}

void Update::prescribedVelocityParticles(double time) {

    if (Loads::getPrescribedVelocities().empty()) {	return;	}
	
	std::set<std::pair<Particle*,int>> constrainedComponents;
    
	for (auto& condition : Loads::getPrescribedVelocities()) {
        for (auto* p : condition.particles) {
            if (!p->getActive()) continue;
            auto velocity = p->getVelocity();
            auto position = p->getPosition();
            for (int axis = 0; axis < 3; ++axis) {
                if (!condition.constrained[axis]) continue;
                // FLIP updates velocities from forces. Record only the remaining particle correction;
                // grid momentum projections (including MUSL) are not extra physical impulses.
                if (constrainedComponents.emplace(p, axis).second) {
                    const double forceTimeStep = ModelSetup::getTimeStep() * (ModelSetup::getLoopCounter() == 1 ? 0.5 : 1.0);
                    const double reactionForce = p->getMass() * (condition.velocity[axis] - velocity[axis]) / forceTimeStep;
                    // Distribute the complementary particle correction with its current shape weights.
                    for (const auto& contribution : *p->getContributionNodes()) {
                        condition.nodalReactionForces.try_emplace(contribution.getNodeId(), Vector3d::Zero())
                            .first->second[axis] += contribution.getWeight() * reactionForce;
                    }
                }
                velocity[axis] = condition.velocity[axis];
                position[axis] = p->getInitialPosition()[axis]+condition.velocity[axis]*time;
            }
            p->setVelocity(velocity); p->setPosition(position);
        }
    }
}

void Update::nodalVelocity(Mesh* mesh) {

	// get nodes
	vector<Node*>* gNodes = mesh->getNodes();

	// for each node
#ifdef _OPENMP
	#pragma omp parallel for shared(gNodes)
#endif
	for (int i = 0; i < static_cast<int>(gNodes->size()); ++i)
	{	
		if(!gNodes->at(i)->getActive()){ continue; }
		
		// update the velocity
		gNodes->at(i)->updateVelocity();

		//check if it is a contact problem
		if (ModelSetup::getContactActive()) {

			//check contact at this node
			unordered_map<int, Node::ContactNodeData>& contactNodes = mesh->getContactNodes();
			auto it = contactNodes.find(i);

			if (it != contactNodes.end()) {
				Node::ContactNodeData& contactNodeData = it->second;

				contactNodeData.velocityMaster = contactNodeData.momentumMaster / contactNodeData.massMaster;
				contactNodeData.velocitySlave = contactNodeData.momentumSlave / contactNodeData.massSlave;
			}
		}
	}
}

void Update::nodalTotalForce(Mesh* mesh) {

	// get nodes
	vector<Node*>* gNodes = mesh->getNodes();

	// for each node
#ifdef _OPENMP
	#pragma omp parallel for shared(gNodes)
#endif
	for (int i = 0; i < static_cast<int>(gNodes->size()); ++i) {

		if(!gNodes->at(i)->getActive()){ continue; }

		// update damping forces
		gNodes->at(i)->updateDampingForce();
			
		// update total forces
		gNodes->at(i)->updateTotalForce();

		//check if it is a contact problem
		if (ModelSetup::getContactActive()) {

			//check contact at this node
			unordered_map<int, Node::ContactNodeData>& contactNodes = mesh->getContactNodes();
			auto it = contactNodes.find(i);

			if (it != contactNodes.end()) {
				Node::ContactNodeData& contactNodeData = it->second;

				contactNodeData.totalForceMaster = contactNodeData.internalForceMaster + contactNodeData.externalForceMaster;
				contactNodeData.totalForceSlave = contactNodeData.internalForceSlave + contactNodeData.externalForceSlave;
			}
		}
	}
}

void Update::resetNodalValues(Mesh* mesh) {

	// get nodes
	vector<Node*>* gNodes = mesh->getNodes();

	// for each node
#ifdef _OPENMP
	#pragma omp parallel for shared(gNodes)
#endif
	for (int i = 0; i < static_cast<int>(gNodes->size()); ++i) {

		if(!gNodes->at(i)->getActive()){ continue; }

		// reset values
		gNodes->at(i)->resetValues();
	}
}

void Update::resetNodalMomentum(Mesh* mesh) {

	// get nodes
	vector<Node*>* gNodes = mesh->getNodes();

	// for each node
#ifdef _OPENMP
	#pragma omp parallel for shared(gNodes)
#endif
	for (int i = 0; i < static_cast<int>(gNodes->size()); ++i) {

		if(!gNodes->at(i)->getActive()){ continue; }

		// explicitly nullify momentum
		gNodes->at(i)->setMomentum(Vector3d::Zero());
	}
	if (ModelSetup::getContactActive()) {
    	auto& contactNodes = mesh->getContactNodes();

    	for (auto& entry : contactNodes) {
        	auto& contactData = entry.second;

        	contactData.momentumMaster.setZero();
        	contactData.momentumSlave.setZero();
    	}
	}
}

void Update::resetNodalMomentumFluid(Mesh* mesh) {

	// get nodes
	vector<Node*>* gNodes = mesh->getNodes();

	// for each node
#ifdef _OPENMP
	#pragma omp parallel for shared(gNodes)
#endif
	for (int i = 0; i < static_cast<int>(gNodes->size()); ++i) {

		if(!gNodes->at(i)->getActive()){ continue; }

		// explicitly nullify momentum
		gNodes->at(i)->setMomentumFluid(Vector3d::Zero());
	}
}

void Update::particleDensity(vector<Particle*>* particles) {
	
#ifdef _OPENMP
	#pragma omp parallel for shared(particles)
#endif
	for (int i = 0; i < static_cast<int>(particles->size()); ++i) {

		// only active particle can contribute
		if (!particles->at(i)->getActive()) { continue; }
		
		// update density
		particles->at(i)->updateDensity();
	}
}

void Update::particlePorosity(vector<Particle*>* particles) {

#ifdef _OPENMP
	#pragma omp parallel for shared(particles)
#endif
	for (int i = 0; i < static_cast<int>(particles->size()); ++i) {

		// only active particle can contribute
		if (!particles->at(i)->getActive()) { continue; }
		
		// update density
		particles->at(i)->updatePorosity();
	}
}

void Update::particleStress(vector<Particle*>* particles) {

#ifdef _OPENMP
	#pragma omp parallel for shared(particles)
#endif
	for (int i = 0; i < static_cast<int>(particles->size()); ++i) {

		// only active particle can contribute
		if (!particles->at(i)->getActive()) { continue; }

		// update particle stress
		particles->at(i)->updateStress();
	}
}

void Update::particlePressure(vector<Body*>* bodies, double dt) {

	// for each body
	for (size_t ibody = 0; ibody < bodies->size(); ++ibody) {

		// get particles
		vector<Particle*>* particles = bodies->at(ibody)->getParticles();

		// for each particle
#ifdef _OPENMP
		#pragma omp parallel for shared(particles)
#endif
		for (int i = 0; i < static_cast<int>(particles->size()); ++i) {

			// only active particle can contribute
			if (!particles->at(i)->getActive()) { continue; }

			// update particle stress
			particles->at(i)->updatePressure(dt);
		}
	}
	// set up prescribed pore pressure
	Loads::updatePrescribedPorePressure(bodies);
}

void Update::particleVelocity(Mesh* mesh, vector<Particle*>* particles, double dt) {

	// get nodes
	vector<Node*>* nodes = mesh->getNodes();

	// for each particle
#ifdef _OPENMP
	#pragma omp parallel for shared(particles, nodes, dt)
#endif
	for (int i = 0; i < static_cast<int>(particles->size()); ++i) {

		// only active particle can contribute
		if (!particles->at(i)->getActive()) { continue; }

		// get nodes and weights that the particle contributes
		const vector<Contribution>* contribution = particles->at(i)->getContributionNodes();

		// initialize the velocity rate vector
		Vector3d velocityRate = Vector3d::Zero();
		
		// for each node in the contribution list
		for (size_t j = 0; j < contribution->size(); ++j)
		{	
			// get the contributing node structure
			const Contribution contribI = contribution->at(j);

			// get the contributing node handle
			Node* nodeI = nodes->at(contribI.getNodeId());

			if (nodeI->getMass()!=0.0) {

				//check if it is a contact problem
				if (ModelSetup::getContactActive()) {

					//check contact at this node
					unordered_map<int, Node::ContactNodeData>& contactNodes = mesh->getContactNodes();
					auto it = contactNodes.find(contribution->at(j).getNodeId());

					if (it != contactNodes.end()) {
						Node::ContactNodeData& contactNodeData = it->second;

						//compute the velocity rate contribution of the master body 
						if (static_cast<int>(particles->at(i)->getBodyId()) == contactNodeData.bodyMasterId) {
							if (contactNodeData.massMaster > 0.0){
								velocityRate += contactNodeData.totalForceMaster * contribI.getWeight() / contactNodeData.massMaster;
							}
						}
						// compute the velocity rate contribution of the slave body 
						else if (static_cast<int>(particles->at(i)->getBodyId()) == contactNodeData.bodySlaveId) {
							if (contactNodeData.massSlave > 0.0){
								velocityRate += contactNodeData.totalForceSlave * contribI.getWeight() / contactNodeData.massSlave;
							}
						}
					}
					else {
						// compute the velocity rate contribution
						velocityRate += nodeI->getTotalForce() * contribI.getWeight() / nodeI->getMass();
					}
				}
				else {
				// compute the velocity rate contribution
				velocityRate += nodeI->getTotalForce() * contribI.getWeight() / nodeI->getMass();
				}
			}
		}

		// get particle handle
		Particle* particleP = particles->at(i);

		// update particle velocity
		particleP->setVelocity(particleP->getVelocity()+velocityRate*dt);
	}
}

void Update::particleVelocityFluid(Mesh* mesh, vector<Particle*>* particles, double dt) {

	// get nodes
	vector<Node*>* nodes = mesh->getNodes();

		// for each particle
#ifdef _OPENMP 
	#pragma omp parallel for shared(particles, nodes, dt)
#endif
	for (int i = 0; i < static_cast<int>(particles->size()); ++i) {

		// only active particle can contribute
		if (!particles->at(i)->getActive()) { continue; }

		// get nodes and weights that the particle contributes
		const vector<Contribution>* contribution = particles->at(i)->getContributionNodes();

		// initialize the velocity rate vector
		Vector3d velocityRate = Vector3d::Zero();
		
		// for each node in the contribution list
		for (size_t j = 0; j < contribution->size(); ++j)
		{	
			// get the contributing node structure
			const Contribution contribI = contribution->at(j);

			// get the contributing node handle
			Node* nodeI = nodes->at(contribI.getNodeId());

			if (nodeI->getMassFluid()!=0.0) {

				// compute the velocity rate contribution
				velocityRate+= (*(nodeI->getTotalForceFluid()))*contribI.getWeight()/nodeI->getMassFluid();
			}
		}

		// get particle handle
		Particle* particleP = particles->at(i);

		// update particle velocity
		particleP->setVelocityFluid((*particleP->getVelocityFluid())+velocityRate*dt);
	}
}

void Update::particlePosition(Mesh* mesh, vector<Particle*>* particles, double dt) {

	// get nodes
	vector<Node*>* nodes = mesh->getNodes();

	// for each particle
#ifdef _OPENMP
	#pragma omp parallel for shared(particles, nodes, dt)
#endif
	for (int i = 0; i < static_cast<int>(particles->size()); ++i) {

		// only active particle can contribute
		if (!particles->at(i)->getActive()) { continue; }

		// stl contact velocity is corrected without nodal momentum
		// only using corrected stl particle velocity
		if(particles->at(i)->getIfSTLContact())
		{
			Vector3d newPosition = particles->at(i)->getPosition() + particles->at(i)->getVelocity() * dt;
			particles->at(i)->setPosition(newPosition);
			continue;
		}

		// get nodes and weights that the particle contributes
		const vector<Contribution>* contribution = particles->at(i)->getContributionNodes();

		// initialize the position rate vector
		Vector3d positionRate = Vector3d::Zero();
		
		// for each node in the contribution list
		for (size_t j = 0; j < contribution->size(); ++j)
		{	
			// get the contributing structure
			const Contribution contribI = contribution->at(j);

			// get the contributing node
			Node* nodeI = nodes->at(contribI.getNodeId());

			if (nodeI->getMass()!=0.0){

					//check if it is a contact problem
					if (ModelSetup::getContactActive()) {

						//check contact at this node
						unordered_map<int, Node::ContactNodeData>& contactNodes = mesh->getContactNodes();
						auto it = contactNodes.find(contribution->at(j).getNodeId());

						if (it != contactNodes.end()) {
							Node::ContactNodeData& contactNodeData = it->second;

							//compute the velocity rate contribution of the master body 
							if (static_cast<int>(particles->at(i)->getBodyId()) == contactNodeData.bodyMasterId) {
								if (contactNodeData.massMaster>0.0){
									positionRate += contactNodeData.momentumMaster * contribI.getWeight() / contactNodeData.massMaster;
								}
								
							}
							// compute the velocity rate contribution of the slave body 
							else if (static_cast<int>(particles->at(i)->getBodyId()) == contactNodeData.bodySlaveId) {
								if (contactNodeData.massSlave>0.0){
									positionRate += contactNodeData.momentumSlave * contribI.getWeight() / contactNodeData.massSlave;
								}
								
							}
						}
						else {
							// compute the position rate contribution
							positionRate += nodeI->getMomentum() * contribI.getWeight() / nodeI->getMass();
						}
					}
					else {
					// compute the position rate contribution
					positionRate += nodeI->getMomentum() * contribI.getWeight() / nodeI->getMass();
					}
			}
		}

		// get particle handle
		Particle* particleP = particles->at(i);

		// update particle position
		particleP->setPosition(particleP->getPosition()+positionRate*dt);
	}
}

void Update::setPlaneMomentum(const Boundary::planeBoundary* plane, vector<Node*>* nodes, unsigned dir) {

#ifdef _OPENMP
	#pragma omp parallel for shared(plane, nodes, dir)
#endif
	for (int i = 0; i < static_cast<int>(plane->nodes.size()); ++i){

		// get node handle
		Node* nodeI = nodes->at(plane->nodes.at(i));

		if (nodeI->getActive()) {

			// witch type of restriction
			switch(plane->restriction) 
			{
				// free condition
				case Boundary::BoundaryType::FREE: { break; }
				
				// earthquake condition
				case Boundary::BoundaryType::EARTHQUAKE:
				{ 	
					// set the seismic momentum
					if(ModelSetup::getUpdateStressScheme() == ModelSetup::StressUpdateScheme::MUSL) {
                		nodeI->setMomentum(nodeI->getMass()*Seismic::getAccumulatedVelocity());
					}
					break;
				}

				// fixed condition
				case Boundary::BoundaryType::FIXED:
				{
					// set all momentum components as zero
					nodeI->setMomentum(Vector3d::Zero());
					break;
				}

				// absorbing condition
				case Boundary::BoundaryType::ABSORBING:
				// fall through: treat as SLIDING for now

				// sliding restriction
				case Boundary::BoundaryType::SLIDING:
				{
					// get current boundary nodal momentum
					Vector3d momentum = nodeI->getMomentum();

					// witch direction of the normal vector
					switch (dir) 
					{
						// normal pointed to x
						case Update::Direction::X:
						{
							momentum.x() = 0.0;
							break;
						}
						// normal pointed to y
						case Update::Direction::Y:
						{
							momentum.y() = 0.0;
							break;
						}
						// normal pointed to z
						case Update::Direction::Z:
						{
							momentum.z() = 0.0;
							break;
						}
					}

					// set the boundary nodal momentum
					nodeI->setMomentum(momentum);
					break;
				}
			}
		}
	}
}

void Update::setPlaneMomentumFluid(const Boundary::planeBoundary* plane, vector<Node*>* nodes, unsigned dir) {

#ifdef _OPENMP
	#pragma omp parallel for shared(plane, nodes, dir)
#endif
	for (int i = 0; i < static_cast<int>(plane->nodes.size()); ++i){

		// get node handle
		Node* nodeI = nodes->at(plane->nodes.at(i));

		if (nodeI->getActive()) {

			// witch type of restriction of fluid
			switch(plane->restrictionFluid) {

				// free condition
				case Boundary::BoundaryType::FREE:
					break;

				// earthquake condition
				case Boundary::BoundaryType::EARTHQUAKE: 
					break;

				// fixed condition
				case Boundary::BoundaryType::FIXED:

					// set all momentum components as zero
					nodeI->setMomentumFluid(Vector3d::Zero());
					break;
				
				// Absorbing condition
				case Boundary::BoundaryType::ABSORBING:
				// fall through: treat as SLIDING for now

				// perpendicular restriction
				case Boundary::BoundaryType::SLIDING:
				{	
					// get current boundary nodal momentum of fluid
					Vector3d momentum = *(nodeI->getMomentumFluid());
					
					// witch direction of the normal vector
					switch(dir) {

						// normal pointed to x
						case Update::Direction::X :
							momentum.x()=0.0;
							break;

						// normal pointed to y
						case Update::Direction::Y :
							momentum.y()=0.0;
							break;

						// normal pointed to z
						case Update::Direction::Z :
							momentum.z()=0.0;
							break;
					}

					// set the boundary nodal momentum
					nodeI->setMomentumFluid(momentum);
					break;
				}
			}
		}
	}
}

void Update::setPlaneMomentumContact(const Boundary::planeBoundary* plane, Mesh* mesh, unsigned dir) {

	unordered_map<int, Node::ContactNodeData>& contactNodes = mesh->getContactNodes();

	// get nodes
	vector<Node*>* nodes = mesh->getNodes();

	// get boundary nodes
	for (int i = 0; i < static_cast<int>(plane->nodes.size()); ++i) {

		// get node handle 
		Node* nodeI = nodes->at(plane->nodes.at(i));

		//check contact at this node
		auto it = contactNodes.find(nodes->at(plane->nodes.at(i))->getId());

		if (it != contactNodes.end()) {
			Node::ContactNodeData& contactNodeData = it->second;

			// check if the node is active
			// and apply the boundary condition based on the restriction type
			if (nodeI->getActive()) {

				// witch type of restriction
				switch (plane->restriction)
				{
					// free condition
				case Boundary::BoundaryType::FREE: { break; }

												 // fixed condition f_iI = 0
				case Boundary::BoundaryType::FIXED:
				{
					// set all force component as zero 
					contactNodeData.momentumMaster = Vector3d::Zero();
					contactNodeData.momentumSlave = Vector3d::Zero();
					break;
				}

				// absorbing condition
				case Boundary::BoundaryType::ABSORBING:
					// fall through: treat as SLIDING for now

					// perpendicular restriction
				case Boundary::BoundaryType::SLIDING:
				{
					// witch direction of the normal vector
					switch (dir)
					{
						// normal pointed to x
					case Update::Direction::X:
					{
						contactNodeData.momentumMaster.x() = 0.0;
						contactNodeData.momentumSlave.x() = 0.0;
						break;
					}
					// normal pointed to y
					case Update::Direction::Y:
					{
						contactNodeData.momentumMaster.y() = 0.0;
						contactNodeData.momentumSlave.y() = 0.0;
						break;
					}
					// normal pointed to z
					case Update::Direction::Z:
					{
						contactNodeData.momentumMaster.z() = 0.0;
						contactNodeData.momentumSlave.z() = 0.0;
						break;
					}
					}
					break;
				}
				// Earthquake boundary condition in term of force
				case Boundary::BoundaryType::EARTHQUAKE:
				{
					// set the seismic momentum
					if (ModelSetup::getUpdateStressScheme() == ModelSetup::StressUpdateScheme::MUSL) {
						contactNodeData.momentumMaster = contactNodeData.massMaster * Seismic::getAccumulatedVelocity();
						contactNodeData.momentumSlave = contactNodeData.massSlave * Seismic::getAccumulatedVelocity();
					}
					break;
				}
				}
			}
		}
	}
}

void Update::boundaryConditionsMomentumFluid(Mesh* mesh) {

	// get nodes
	vector<Node*>* nodes = mesh->getNodes();

	// set p=0 in fixed nodes

	setPlaneMomentumFluid(mesh->getBoundary()->getPlaneX0(), nodes, Update::Direction::X);
	setPlaneMomentumFluid(mesh->getBoundary()->getPlaneY0(), nodes, Update::Direction::Y);
	setPlaneMomentumFluid(mesh->getBoundary()->getPlaneZ0(), nodes, Update::Direction::Z);
	
	setPlaneMomentumFluid(mesh->getBoundary()->getPlaneXn(), nodes, Update::Direction::X);
	setPlaneMomentumFluid(mesh->getBoundary()->getPlaneYn(), nodes, Update::Direction::Y);
	setPlaneMomentumFluid(mesh->getBoundary()->getPlaneZn(), nodes, Update::Direction::Z);
}

void Update::boundaryConditionsMomentum(Mesh* mesh) 
{
	// Verify if seismic was disabled during the simulation.
	// This can happen if the simulation time is greater than the seismic data time.
	if (!ModelSetup::getSeismicAnalysisActive() && mesh->getBoundary()->getPlaneZ0()->restriction == Boundary::BoundaryType::EARTHQUAKE) {
		// change EARTHQUAKE to FIXED for the mesh boundary
		mesh->getBoundary()->setRestrictions(Boundary::BoundaryType::FIXED);
		mesh->updateNodeBoundaryRegistry();
	}

	// get nodes
	vector<Node*>* nodes = mesh->getNodes();

	// set p = 0 in fixed direction

	setPlaneMomentum(mesh->getBoundary()->getPlaneX0(), nodes, Update::Direction::X);
	setPlaneMomentum(mesh->getBoundary()->getPlaneY0(), nodes, Update::Direction::Y);
	setPlaneMomentum(mesh->getBoundary()->getPlaneZ0(), nodes, Update::Direction::Z);

	setPlaneMomentum(mesh->getBoundary()->getPlaneXn(), nodes, Update::Direction::X);
	setPlaneMomentum(mesh->getBoundary()->getPlaneYn(), nodes, Update::Direction::Y);
	setPlaneMomentum(mesh->getBoundary()->getPlaneZn(), nodes, Update::Direction::Z);

	if (ModelSetup::getContactActive()) {
		setPlaneMomentumContact(mesh->getBoundary()->getPlaneX0(), mesh, Update::Direction::X);
		setPlaneMomentumContact(mesh->getBoundary()->getPlaneY0(), mesh, Update::Direction::Y);
		setPlaneMomentumContact(mesh->getBoundary()->getPlaneZ0(), mesh, Update::Direction::Z);

		setPlaneMomentumContact(mesh->getBoundary()->getPlaneXn(), mesh, Update::Direction::X);
		setPlaneMomentumContact(mesh->getBoundary()->getPlaneYn(), mesh, Update::Direction::Y);
		setPlaneMomentumContact(mesh->getBoundary()->getPlaneZn(), mesh, Update::Direction::Z);
	}
} 

/// @brief Set force boundary conditions in the specified plane
/// @details This function applies boundary conditions to the nodal forces based on the specified plane
void Update::setPlaneForce( const Boundary::planeBoundary* plane, vector<Node*>* nodes, unsigned dir) 
{
	// get boundary nodes
#ifdef _OPENMP
	#pragma omp parallel for shared(plane, nodes, dir)
#endif
	for (int i = 0; i < static_cast<int>(plane->nodes.size()); ++i) {

		// get node handle 
		Node* nodeI = nodes->at(plane->nodes.at(i));

		// check if the node is active
		// and apply the boundary condition based on the restriction type
		if (nodeI->getActive()) {
			
			// witch type of restriction
			switch(plane->restriction)
			{
				// free condition
				case Boundary::BoundaryType::FREE: { break; }
				
				// fixed condition f_iI = 0
				case Boundary::BoundaryType::FIXED:
				{
					// set all force component as zero 
					nodeI->setTotalForce(Vector3d::Zero());
					break;
				}

				// absorbing condition
				case Boundary::BoundaryType::ABSORBING:
				// fall through: treat as SLIDING for now

				// perpendicular restriction
				case Boundary::BoundaryType::SLIDING:
				{
					// get current boundary nodal force
					Vector3d force = nodeI->getTotalForce();
					
					// witch direction of the normal vector
					switch(dir)
					{
						// normal pointed to x
						case Update::Direction::X :
						{
							force.x()=0.0;
							break;
						}
						// normal pointed to y
						case Update::Direction::Y :
						{
							force.y()=0.0;
							break;
						}
						// normal pointed to z
						case Update::Direction::Z :
						{
							force.z()=0.0;
							break;
						}
					}

					// set boundary nodal force
					nodeI->setTotalForce(force);
					break;
				}
				// Earthquake boundary condition in term of force
				case Boundary::BoundaryType::EARTHQUAKE:
				{ 
					nodeI->setTotalForce(Seismic::getAcceleration()*nodeI->getMass());
					break;
				}
			}
		}
	}
}


/// @brief Set force boundary conditions in the specified plane for contact analysis
/// @details This function applies boundary conditions to the nodal forces based on the specified plane for contact analysis
void Update::setPlaneForceContact(const Boundary::planeBoundary* plane, Mesh* mesh, unsigned dir)
{
	unordered_map<int, Node::ContactNodeData>& contactNodes = mesh->getContactNodes();

	// get nodes
	vector<Node*>* nodes = mesh->getNodes();

	// get boundary nodes
	for (int i = 0; i < static_cast<int>(plane->nodes.size()); ++i) {

		// get node handle 
		Node* nodeI = nodes->at(plane->nodes.at(i));

		// check contact at this node
		auto it = contactNodes.find(nodes->at(plane->nodes.at(i))->getId());

		if (it != contactNodes.end()) {

			Node::ContactNodeData& contactNodeData = it->second;

			// check if the node is active
			// and apply the boundary condition based on the restriction type
			if (nodeI->getActive()) {

				// witch type of restriction
				switch (plane->restriction)
				{
					// free condition
					case Boundary::BoundaryType::FREE: { break; }

					 // fixed condition f_iI = 0
					case Boundary::BoundaryType::FIXED:
					{
						// set all force component as zero 
						contactNodeData.totalForceMaster = Vector3d::Zero();
						contactNodeData.totalForceSlave = Vector3d::Zero();
						break;
					}
					
					// absorbing condition
					case Boundary::BoundaryType::ABSORBING:
					// fall through: treat as SLIDING for now

					// perpendicular restriction
					case Boundary::BoundaryType::SLIDING:
					{
						// witch direction of the normal vector
						switch (dir)
						{
							// normal pointed to x
							case Update::Direction::X:
							{
								contactNodeData.totalForceMaster.x() = 0.0;
								contactNodeData.totalForceSlave.x() = 0.0;
								break;
							}
							// normal pointed to y
							case Update::Direction::Y:
							{
								contactNodeData.totalForceMaster.y() = 0.0;
								contactNodeData.totalForceSlave.y() = 0.0;
								break;
							}
							// normal pointed to z
							case Update::Direction::Z:
							{
								contactNodeData.totalForceMaster.z() = 0.0;
								contactNodeData.totalForceSlave.z() = 0.0;
								break;
							}
						}
						break;
					}
					// Earthquake boundary condition in term of force
					case Boundary::BoundaryType::EARTHQUAKE:
					{
						contactNodeData.totalForceMaster = Seismic::getAcceleration() * contactNodeData.massMaster;
						contactNodeData.totalForceSlave = Seismic::getAcceleration() * contactNodeData.massSlave;
						break;
					}
				}
			}
		}		
	}
}

/// @brief Set force boundary conditions
/// @param mesh Pointer to the mesh object 
void Update::boundaryConditionsForce(Mesh* mesh)
{	
	// get nodes
	vector<Node*>* nodes = mesh->getNodes();

	// set f = 0 in fixed direction
	setPlaneForce(mesh->getBoundary()->getPlaneX0(), nodes, Update::Direction::X);
	setPlaneForce(mesh->getBoundary()->getPlaneY0(), nodes, Update::Direction::Y);
	setPlaneForce(mesh->getBoundary()->getPlaneZ0(), nodes, Update::Direction::Z);

	setPlaneForce(mesh->getBoundary()->getPlaneXn(), nodes, Update::Direction::X);
	setPlaneForce(mesh->getBoundary()->getPlaneYn(), nodes, Update::Direction::Y);
	setPlaneForce(mesh->getBoundary()->getPlaneZn(), nodes, Update::Direction::Z);

	boundaryConditionsContactForce(mesh);
}

/// @brief Set force boundary conditions for contact problems
/// @param mesh Pointer to the mesh object 
void Update::boundaryConditionsContactForce(Mesh* mesh)
{
	setPlaneForceContact(mesh->getBoundary()->getPlaneX0(), mesh, Update::Direction::X);
	setPlaneForceContact(mesh->getBoundary()->getPlaneY0(), mesh, Update::Direction::Y);
	setPlaneForceContact(mesh->getBoundary()->getPlaneZ0(), mesh, Update::Direction::Z);

	setPlaneForceContact(mesh->getBoundary()->getPlaneXn(), mesh, Update::Direction::X);
	setPlaneForceContact(mesh->getBoundary()->getPlaneYn(), mesh, Update::Direction::Y);
	setPlaneForceContact(mesh->getBoundary()->getPlaneZn(), mesh, Update::Direction::Z);
}

void Update::setPlaneForceFluid(const Boundary::planeBoundary* plane, vector<Node*>* nodes, unsigned dir) {

	// get boundary nodes
#ifdef _OPENMP
	#pragma omp parallel for shared(plane, nodes, dir)
#endif
	for (int i = 0; i < static_cast<int>(plane->nodes.size()); ++i) {

		// get node handle 
		Node* nodeI = nodes->at(plane->nodes.at(i));

		if (nodeI->getActive()) {
			
			// witch type of restriction
			switch(plane->restrictionFluid) {

				// free condition
				case Boundary::BoundaryType::FREE:
					break;

				// fixed condition
				case Boundary::BoundaryType::FIXED:

					// set all force component as zero 
					nodeI->setTotalForceFluid(Vector3d::Zero());
					break;
				
				// earthquake boundary condition
				case Boundary::BoundaryType::EARTHQUAKE:
				{ 
					nodeI->setTotalForceFluid(Eigen::Vector3d::Zero());
					break;
				}

				// absorbing condition
				case Boundary::BoundaryType::ABSORBING:
				// fall through: treat as SLIDING for now

				// perpendicular restriction
				case Boundary::BoundaryType::SLIDING:
					
					// get current boundary nodal force of fluid phase
					Vector3d force = *(nodeI->getTotalForceFluid());
					
					// witch direction of the normal vector
					switch(dir) {

						// normal pointed to x
						case Update::Direction::X :
							force.x()=0.0;
							break;

						// normal pointed to y
						case Update::Direction::Y :
							force.y()=0.0;
							break;

						// normal pointed to z
						case Update::Direction::Z :
							force.z()=0.0;
							break;
					}

					// set boundary nodal force in fluid phase
					nodeI->setTotalForceFluid(force);
					break;
			}
		}
	}
}

void Update::boundaryConditionsForceFluid(Mesh* mesh) {

	// get nodes
	vector<Node*>* nodes = mesh->getNodes();
		
	// set f=0 in fixed nodes
	setPlaneForceFluid(mesh->getBoundary()->getPlaneX0(), nodes, Update::Direction::X);
	setPlaneForceFluid(mesh->getBoundary()->getPlaneY0(), nodes, Update::Direction::Y);
	setPlaneForceFluid(mesh->getBoundary()->getPlaneZ0(), nodes, Update::Direction::Z);
	
	setPlaneForceFluid(mesh->getBoundary()->getPlaneXn(), nodes, Update::Direction::X);
	setPlaneForceFluid(mesh->getBoundary()->getPlaneYn(), nodes, Update::Direction::Y);
	setPlaneForceFluid(mesh->getBoundary()->getPlaneZn(), nodes, Update::Direction::Z);
}

void Update::contributionNodes(Mesh* mesh, vector<Particle*>* particles) 
{
	if (mesh->isRefined()) {
		std::exception_ptr failure;
		int failedIndex = -1;
#ifdef _OPENMP
		#pragma omp parallel for shared(particles, mesh, failure, failedIndex)
#endif
		for (int i = 0; i < static_cast<int>(particles->size()); ++i) {
			Particle* particle = particles->at(i);
			if (!particle->getActive()) continue;
			try {
				particle->updateContributionNodes(mesh);
			} catch (...) {
#ifdef _OPENMP
				#pragma omp critical(refined_contribution_failure)
#endif
				{
					if (failedIndex < 0) { failedIndex = i; failure = std::current_exception(); }
				}
			}
		}
		if (failedIndex >= 0) {
			std::ostringstream message;
			message << "Refined mesh interpolation failed for particle " << particles->at(failedIndex)->getId();
			try { std::rethrow_exception(failure); }
			catch (const std::exception& e) { message << ": " << e.what(); }
			catch (...) { message << ": unknown interpolation error"; }
			throw std::runtime_error(message.str());
		}
		return;
	}

	// for each particle
#ifdef _OPENMP
	#pragma omp parallel for shared(particles, mesh)
#endif
	for (int i = 0; i < static_cast<int>(particles->size()); ++i) {

		// only active particle can contribute
		if (!particles->at(i)->getActive()) { continue; }
		
		// update the contribution nodes
		particles->at(i)->updateContributionNodes(mesh);
	}
}

void Update::particlePressureProjection(Mesh* mesh, vector<Body*>* bodies, double theta) {
    if (!ModelSetup::getTwoPhaseActive() || theta <= 0.0) return;

    vector<Node*>* nodes = mesh->getNodes();

    for (size_t ibody = 0; ibody < bodies->size(); ++ibody) {
        vector<Particle*>* particles = bodies->at(ibody)->getParticles();

#ifdef _OPENMP
        #pragma omp parallel for schedule(static)
#endif
        for (int i = 0; i < static_cast<int>(particles->size()); ++i) {
            if (!particles->at(i)->getActive()) continue;
            if (particles->at(i)->getSaturation() <= 0.0) continue;

            const vector<Contribution>* contribution = particles->at(i)->getContributionNodes();
            double projectedPressure = 0.0;
			double totalFluidWeight = 0.0;

            for (size_t j = 0; j < contribution->size(); ++j) {
                const double w = contribution->at(j).getWeight();
                if (w <= 0.0) continue;

				const NodeMixture* nodeI = static_cast<const NodeMixture*>((*nodes)[contribution->at(j).getNodeId()]);
				if (nodeI->getMassFluid() > 0.0) {
					projectedPressure += nodeI->getPressureFluid() * w;
					totalFluidWeight += w;
				}

            }

			if (totalFluidWeight > 0.0) {
				projectedPressure /= totalFluidWeight;
				const double currentPressure = particles->at(i)->getPressureFluid();
				double smoothedPressure = (1.0 - theta) * currentPressure + theta * projectedPressure;
				if (ModelSetup::getClampNegativePressure() && smoothedPressure < 0.0) {
					smoothedPressure = 0.0;
				}
				particles->at(i)->setPressureFluid(smoothedPressure);
			}
        }
    }
}