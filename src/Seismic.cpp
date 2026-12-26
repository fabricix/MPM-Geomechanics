// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Seismic.h"
#include "Input.h"
#include "Interpolation.h"

#include <unordered_set>

namespace Seismic
{
    std::vector<int> seismicNodeIndices;
    std::unordered_set<int> seismicNodeSet;
    Eigen::Vector3d accumulatedVelocity = Eigen::Vector3d::Zero();
    Eigen::Vector3d seismicAcceleration = Eigen::Vector3d::Zero();
    Eigen::Vector3d previousAcceleration = Eigen::Vector3d::Zero();
    bool hasPreviousAcceleration = false;

    // Seismic file information
    SeismicAnalysis seismic_analysis;
    
    // Seismic data record
    SeismicData seismicRecord;

    // Get seismic analysis information
    SeismicAnalysis& getSeismicAnalysis() { return seismic_analysis; }

    // Get accumulated velocity
    const Eigen::Vector3d& getAccumulatedVelocity() { return accumulatedVelocity; }

    // Get seismic acceleration
    const Eigen::Vector3d& getAcceleration() { return seismicAcceleration; }

    // Set seismic analysis information
    void setSeismicAnalysis(const SeismicAnalysis& info) { seismic_analysis = info; }

    // disable seismic analysis
    void disableSeismicAnalysis() 
    {
        ModelSetup::setSeismicAnalysisActive(false);
        seismic_analysis.isActive = false;
        seismicRecord.time.clear();
        seismicRecord.acceleration.clear();
        accumulatedVelocity = Eigen::Vector3d::Zero();
        seismicAcceleration = Eigen::Vector3d::Zero();
        previousAcceleration = Eigen::Vector3d::Zero();
        hasPreviousAcceleration = false;
        seismicNodeIndices.clear();
        seismicNodeSet.clear();
    }

    // Get seismic data
    SeismicData& getSeismicData() { return seismicRecord; }

    // Set seismic data from file
    void setSeismicData()
    {
	    if(!seismic_analysis.isActive) return;
	    accumulatedVelocity = Eigen::Vector3d::Zero();
	    seismicAcceleration = Eigen::Vector3d::Zero();
	    previousAcceleration = Eigen::Vector3d::Zero();
	    hasPreviousAcceleration = false;
	    seismicRecord = Input::readSeismicData(seismic_analysis);
    }

    // mark seismic nodes based on distance from level set
    void markSeismicNodes(double epsilon, Mesh* mesh)
    {
        if (!mesh) return;

        // Clear previous seismic node indices and set
        seismicNodeIndices.clear();
        seismicNodeSet.clear();

        // Iterate through nodes and mark those within epsilon distance from the level set    
        std::vector<Node*>* nodes = mesh->getNodes();
        seismicNodeIndices.clear();
        seismicNodeSet.clear();

        for (int i = 0; i < static_cast<int>(nodes->size()); ++i) {
            Node* node = nodes->at(i);
            double d = std::abs(node->getDistanceLevelSet());

            if (d < epsilon) {
                seismicNodeIndices.push_back(i);
                seismicNodeSet.insert(i);  // store in set for quick access
            }
        }
    }

    // get seismic node indices
    const std::vector<int>& getSeismicNodeIndices() { return seismicNodeIndices; }

    // check if a node is a seismic node
    bool isSeismicNode(int nodeId) { return seismicNodeSet.count(nodeId) > 0; }

    // Update seismic vectors based on current time and time step
    // This function integrates the seismic acceleration to update the accumulated velocity
    void updateSeismicVectors(const double currentTime, const double dt) {

        if(!seismic_analysis.isActive) return;
        
        // Interpolate seismic acceleration at the current time
        Eigen::Vector3d a_sismo = Interpolation::interpolateVector(
            seismicRecord.time,
            seismicRecord.acceleration,
            currentTime
        );

        // Trapezoidal integration after the initial step (preserves half-step leapfrog startup at t = 0)
        if (!hasPreviousAcceleration) {
            accumulatedVelocity += a_sismo * dt;
            hasPreviousAcceleration = true;
        } else {
            accumulatedVelocity += 0.5 * (previousAcceleration + a_sismo) * dt;
        }
        previousAcceleration = a_sismo;
        seismicAcceleration = a_sismo; // Update the seismic acceleration
    }

    void applySeismicVelocityMarkedSTLNodes(Mesh* mesh)
    {
        if(!seismic_analysis.isActive) return;

        std::vector<Node*>* nodes = mesh->getNodes();
#ifdef _OPENMP
        #pragma omp parallel for
#endif 
        for (int i = 0; i < static_cast<int>(seismicNodeIndices.size()); ++i) {
            
            int nodeId = seismicNodeIndices[i];
            Node* node = nodes->at(nodeId);
            
            if (node->getActive()){
                node->setVelocity(accumulatedVelocity);
            }
        }
    }
}