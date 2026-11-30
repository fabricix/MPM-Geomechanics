// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2025 MPM-Geomechanics Development Team

#include<string>
using std::string;
using std::to_string;

#include "Particle/Particle.h"
#include "Mesh/Mesh.h"
#include "Shape/ShapeLinearMultiLevel.h"
#include "Shape/ShapeGimpMultiLevel.h"
#include <map>
#include "Warning.h"

int Particle::totalParticles=0;

Particle::Particle(const Vector3d& position, Material* material, const Vector3d& size){

	// local variables

	double porosity = material!=0?material->getPorosity():0.0;
	
	// configures members
	
	this->active=true;
	this->id=totalParticles;
	this->bodyId=0;

	this->density=material!=0?material->getDensity():0.0;
	this->mass=(size.x()*size.y()*size.z())*this->density*(1.0-porosity);
	this->plasticStrain=0.0;

	this->initialPosition=position;
	this->position=position;
	this->velocity.setZero();
	
	this->externalForce.setZero();
	
	this->contactNormalForce.setZero();
	this->contactTangentialForce.setZero();

	this->size=size;

	this->stress.setZero();
	this->strain.setZero();
	this->strainIncrement.setZero();
	this->vorticityIncrement.setZero();
	this->deformationGradient=Matrix3d::Identity();

	this->contributionNodes.clear();
	this->contributionNodes.resize(ModelSetup::getContributionNodesNum());
	
	this->shape=0;
	this->material=material;

	totalParticles++;
}

void Particle::updateContributionNodes(Mesh* mesh)
{
	// verify if the particle in inside the mesh
	if (!mesh->getIsInsideMesh(position)){

		setActive(false);
		return;
	}

	if (mesh->isRefined()) {
		if (auto* gimp = dynamic_cast<ShapeGimpMultiLevel*>(shape)) {
			const auto cells=mesh->getIntersectingCells(position-size/2.0,position+size/2.0);
			struct Values { double weight=0.0; Vector3d gradient=Vector3d::Zero(); };
			std::map<int,Values> accumulated;
			for (Cell* cell:cells) {
				const auto corners=cell->getNodes();
				for (size_t i=0;i<corners.size();++i) {
					gimp->setCellAndNode(*cell,i);
					gimp->update(position,corners[i]->getCoordinates(),Vector3d::Zero(),size);
					for (const auto& master:mesh->getIndependentNodes(corners[i]->getId())) {
						auto& value=accumulated[master.first];
						value.weight+=master.second*gimp->getWeight();
						value.gradient+=master.second*gimp->getGradient();
					}
				}
			}
			vector<Contribution> updated;
			updated.reserve(accumulated.size());
			for (const auto& entry:accumulated) {
				Contribution contribution;
				contribution.setNodeId(entry.first);
				contribution.setWeight(entry.second.weight);
				contribution.setGradients(entry.second.gradient);
				updated.push_back(contribution);
			}
			contributionNodes.swap(updated);
			return;
		}
		ShapeLinearMultiLevel* multilevel = dynamic_cast<ShapeLinearMultiLevel*>(shape);
		if (!multilevel) {
			Warning::printMessage("Refined mesh interpolation currently requires the multilevel linear shape");
			throw 0;
		}
		Cell* cell = mesh->getContainingCell(position);
		if (!cell) {
			Warning::printMessage("Cannot locate particle in the refined mesh");
			throw 0;
		}
		const auto nodes = cell->getContributionNodes();
		const auto corners = cell->getNodes();
		const Vector3d dimensions = corners.at(7)->getCoordinates() - corners.at(0)->getCoordinates();
		const vector<Node*>& gridNodes = *mesh->getNodes();
		vector<Contribution> updated;
		updated.reserve(nodes.size());
		for (const auto& entry : nodes) {
			Node* node = entry.second;
			const int id = node->getId();
			if (id < 0 || static_cast<size_t>(id) >= gridNodes.size() || gridNodes[id] != node) {
				Warning::printMessage("Invalid node index in refined mesh");
				throw 0;
			}
			multilevel->setCellAndNode(*cell, entry.first);
			multilevel->update(position, node->getCoordinates(), dimensions, size);
			Contribution contribution;
			contribution.setNodeId(id);
			contribution.setWeight(multilevel->getWeight());
			contribution.setGradients(multilevel->getGradient());
			updated.push_back(contribution);
		}
		contributionNodes.swap(updated);
		return;
	}

	// nodes that the particle contributed
	vector<int> nodesId;
	mesh->getContributionNodes(position,nodesId);
	
	// reference to grid nodes
	vector<Node*>* gNodes = mesh->getNodes();

	// update the shape function for all nodes that this particle contributes
	for (size_t i = 0; i < nodesId.size(); ++i)
	{	
		// set the node id
		contributionNodes.at(i).setNodeId(nodesId.at(i));
		
		// update the shape functions and gradients
		shape->update(position,gNodes->at(nodesId.at(i))->getCoordinates(),mesh->getCellDimension(),size);

        // Use complete weights and gradients for both separable and cell-based shapes.
        contributionNodes.at(i).setWeight(shape->getWeight());
        contributionNodes.at(i).setGradients(shape->getGradient());
	}
}

void Particle::updateDensity() {

	// volumetric strain increment
	double volStrainInc = strainIncrement.trace();
	
	// update particle density
	if ((1.0+volStrainInc)!=0.0){

		density = density / (1.0+volStrainInc);
	}
}

void Particle::setMaterial(Material* material) { 

	// set material pointer
	this->material=material;

	// update attributes
	double porosity = material!=0?material->getPorosity():0.0;
	this->density=material!=0?material->getDensity():0.0;
	this->mass=(size.x()*size.y()*size.z())*this->density*(1.0-porosity);
}
