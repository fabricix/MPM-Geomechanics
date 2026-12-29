// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <string>
#include "Particle/Particle.h"

#ifndef STATES_H_
#define STATES_H_

/// \namespace States
/// \brief Functions to save and load states of the simulation
namespace States {

	/// \brief Save particle state (stress, and pressure/saturation for coupled runs) into a JSON file
	/// \param[in] filename File name
	/// \param[in] particles List containing pointers to particles
	void saveParticleStress(const std::string& filename, const std::vector<Particle*>& particles);

	/// \brief Load particle state (stress, and pressure/saturation when present) from a JSON file
	/// \param[in] filename File name
	/// \param[in] particles List containing pointers to particles
	void loadParticleStress(const std::string& filename, std::vector<Particle*>& particles);

	/// \brief Return true if the last loadParticleStress() restored pressure/saturation data
	bool hasLoadedFluidState();

	/// \brief Reset the loaded-fluid-state flag
	void resetLoadedFluidState();
}

#endif /* STATES_H_ */