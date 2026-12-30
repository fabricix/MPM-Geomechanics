// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "States.h"
#include "Model.h"

#include <fstream>
#include <iostream>

#include "Eigen/Core"
using Eigen::Vector3d;
using Eigen::Matrix3d;

#include "Json/json.hpp"
using json = nlohmann::json;

#include "Logger.h"

namespace {
    bool gLoadedFluidState = false;
}

bool States::hasLoadedFluidState() {
    return gLoadedFluidState;
}

void States::resetLoadedFluidState() {
    gLoadedFluidState = false;
}

void States::saveParticleStress(const std::string& filename, const std::vector<Particle*>& particles) {

    const bool isTwoPhase = ModelSetup::getTwoPhaseActive();
    const bool isOneWay =
        (ModelSetup::getHydroMechanicalCouplingType() == ModelSetup::HydroMechanicalCouplingType::ONE_WAY);

    // initialize json structure    
    json jsonData;
    
    // for each particle append data to be saved in the json 
    for (size_t i = 0; i < particles.size(); ++i) {
        
        // get particle
        const auto* particle = particles[i];
        
        // init json data to be appended
        json particleData;

        // fill data structure with index (used for find the particle during loading states)
        particleData["index"] = i;

        // fill data structure with the stress of the particle
        particleData["stress"] = {
            { particle->getStress()(0,0), particle->getStress()(0,1), particle->getStress()(0,2)},
            { particle->getStress()(1,0), particle->getStress()(1,1), particle->getStress()(1,2) },
            { particle->getStress()(2,0), particle->getStress()(2,1), particle->getStress()(2,2) }
        };

        if (isTwoPhase) {
            particleData["pressure"] = particle->getPressureFluid();
            particleData["saturation"] = particle->getSaturation();
        } else if (isOneWay) {
            particleData["pressure"] = particle->getPorePressure();
        }

        const std::size_t nIntVars = particle->getNumberOfInternalVariables();
        if (nIntVars > 0) {
            json intVars = json::array();
            for (std::size_t k = 0; k < nIntVars; ++k) {
                intVars.push_back(particle->getInternalVariable(k));
            }
            particleData["internal_variables"] = intVars;
        }

        // append filled data in to the exportable json structure
        jsonData.push_back(particleData);
    }

    // create output file and verify if is it open
    std::ofstream outFile(filename);
    if (!outFile.is_open()) {
        Logger::warning("Can not open state field.");
        return;
    }

    // write json data in to the file
    outFile << jsonData << std::endl;
    outFile.close();
}

void States::loadParticleStress(const std::string& filename, std::vector<Particle*>& particles) {

    gLoadedFluidState = false;

    // open state file and check if is it open
    std::ifstream inFile(filename);
    if (!inFile.is_open()) {
        Logger::warning("Error: Can not load state file.");
        return;
    }

    // initialize json structure
    json jsonData;

    // read the file
    inFile >> jsonData;

    const bool isTwoPhase = ModelSetup::getTwoPhaseActive();
    const bool isOneWay =
        (ModelSetup::getHydroMechanicalCouplingType() == ModelSetup::HydroMechanicalCouplingType::ONE_WAY);
    bool restoredPressure = false;
    bool restoredSaturation = false;
    
    // get each particle data
    for (const auto& particleData : jsonData) {
        
        // get particle by read index
        Particle* particle = particles.at(particleData["index"]);

        // get stress from data
        auto stress = particleData["stress"];

        // define a stress tensor and filled it with data
        Matrix3d sigma; 
        sigma.setZero();
        for (int i = 0; i < sigma.rows(); i++) { 
            for (int j = 0; j < sigma.cols(); j++) {    
                sigma(i, j) = stress[i][j];
            }     
        }
        // set stress in particle
        particle->setStress(sigma);

        if (particleData.contains("pressure") && particleData["pressure"].is_number()) {
            const double p = particleData["pressure"].get<double>();
            if (isTwoPhase) {
                particle->setPressureFluid(p);
                restoredPressure = true;
            } else if (isOneWay) {
                particle->setPorePressure(p);
                restoredPressure = true;
            }
        }

        if (isTwoPhase && particleData.contains("saturation") && particleData["saturation"].is_number()) {
            particle->setSaturation(particleData["saturation"].get<double>());
            restoredSaturation = true;
        }

        if (particleData.contains("internal_variables") && particleData["internal_variables"].is_array()) {
            const auto& vars = particleData["internal_variables"];
            particle->initializeInternalVariables(vars.size());
            for (std::size_t k = 0; k < vars.size(); ++k) {
                if (vars[k].is_number()) {
                    particle->setInternalVariable(k, vars[k].get<double>());
                }
            }
        }
    }

    gLoadedFluidState = isTwoPhase ? (restoredPressure && restoredSaturation) : restoredPressure;

    // close file and print information
    inFile.close();
}