// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "HydroMechanicalCoupling.h"
#include "Input.h"
#include "Model.h"
#include "Particle/Particle.h"
#include "Logger.h"

#include "Json/json.hpp"
using json = nlohmann::json;

#include <fstream>
#include <iostream>

namespace HydroMechanicalCoupling {

    bool isOneWayEnabled() {
        return ModelSetup::getHydroMechanicalCouplingType() == ModelSetup::HydroMechanicalCouplingType::ONE_WAY;
    }

    void configureOneDirectionCoupling(std::vector<Particle*>& particles) {

        if (!isOneWayEnabled()) {
            return;
        }

        const std::string filename = Input::getPorePressureFilename();
        if (filename.empty()) {
            Logger::error("One-way hydro-mechanical coupling requires 'pore_pressure_field'.");
            return;
        }

        std::ifstream file(filename);
        if (!file.is_open()) {
            Logger::error("Cannot open pore pressure file: " + filename);
            return;
        }

        const bool refinedMesh = Input::getMeshRefinement().enabled;
        const double tolerance = Input::getCellDimension().mean() * 0.5;

        nlohmann::json jpressure;
        file >> jpressure;

        // Assign pressure to particles based on position
        for (const auto& entry : jpressure) {
            Vector3d pos(entry["position"][0], entry["position"][1], entry["position"][2]);
            double pressure = entry["pressure"];
            bool assigned = false;

            for (auto* particle : particles) {
                const double particleTol = refinedMesh ? particle->getSize().mean() : tolerance;
                if ((particle->getPosition() - pos).norm() < particleTol) {
                    particle->setPorePressure(pressure);
                    assigned = true;
                }
            }

            if (!assigned) {
                std::ostringstream oss;
                oss << "No particle found near position (" << pos.transpose() << ") to assign pressure";
                Logger::warning(oss.str());
            }
        }
    }

    Eigen::Matrix3d computeTotalStress(const Eigen::Matrix3d& sigma_effective, double pore_pressure) {
        return sigma_effective - pore_pressure * Eigen::Matrix3d::Identity();
    }

}
