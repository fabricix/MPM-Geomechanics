// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Model.h"
#include "Body/Body.h"
#include "Logger.h"
#include <algorithm>
#include <limits>
#include <string>

#include <cmath>
using std::floor;

#ifdef _OPENMP
#include <omp.h>
#endif

#include <iostream>

namespace ModelSetup {

	///
	/// Default values for the model
	///

	// counter for the general bucle
	int loopCounter = 0;

	// terrain contact
	bool terrainContactActive=false; //!< is terrain contact active
	bool getTerrainContactActive() { return terrainContactActive; }
	void setTerrainContactActive(bool d) { terrainContactActive=d; }

	// coupled hydro-mechanical analysis 
	bool twoPhaseActive=false; //!< is two-phase calculation active

	// master slave contact
	bool contactActive = false; //!< is contact active
	bool getContactActive() { return contactActive; }
	void setContactActive(bool d) { contactActive = d; }

	double minContactWeight = 0.0; //!< minimum shape weight to flag a split contact node (0 = legacy)
	double getMinContactWeight() { return minContactWeight; }
	void setMinContactWeight(double w) { minContactWeight = (w > 0.0) ? w : 0.0; }
	
	int contactNormalType = 0;
	bool getContactNormal() { return contactNormalType; }
	void setContactNormal(int d) { contactNormalType = d; }

	bool real_distance_active = false;
	void setRealDistanceActive(bool a){ real_distance_active = a; }
	bool getRealDistanceActive(){ return real_distance_active; }

	// states
	bool loadState = false; //!< if state need to be loaded
	bool saveState = false; //!< if state need to be salved
	
	// gravity active
	bool gravityActive=false; //!< is gravity active

	// gravity default value
	Vector3d gravity(0,0,-10); //!< gravity vector
	
	// axisymmetric model
	bool axisymetricActive=false; //!< is axisymmetric model
	
	// Jaumann stress rate 
	bool jaumannActive=true; //!< is Jaumann rate active
	
	// threads
	unsigned nThreads=1; //!< number of threads in current job
	
	// contribution nodes
	unsigned contributionNodes=27; //!< nodes that the particles contributed
	
	// results
	unsigned resultNumber=10; //!< number of results to write

	double pressureProjectionFactor = 0.0;
    double getPressureProjectionFactor() { return pressureProjectionFactor; }
    void setPressureProjectionFactor(double factor) { pressureProjectionFactor = factor; }

	bool clampNegativePressure = false;
	bool getClampNegativePressure() { return clampNegativePressure; }
	void setClampNegativePressure(bool clamp) { clampNegativePressure = clamp; }
	
	// time
	double dt = 0.0; //!< time step
	double time = 0.0; //!< simulation time
	double currentTime = 0.0; //!< current simulation time
	
	// critical time step
	double dt_critical = 0.0;
	double dt_critical_multiplier = 0.25; //!< default critical time step fraction
	bool autoTimeStep = true;
	std::string timeStepLimitCriterion = "CFL-acoustic";

	bool customMultiplier = false;
	
    bool getCustomMultiplier() { return customMultiplier; }
    void setCustomMultiplier(bool b) { customMultiplier = b; }

	double getCriticalTimeStep() { return dt_critical; }
	void setCriticalTimeStep(double d) { dt_critical = d; }

	bool getAutoTimeStep() { return autoTimeStep; }
	void setAutoTimeStep(bool b) { autoTimeStep = b; }

	std::string getTimeStepLimitCriterion() { return timeStepLimitCriterion; }
	void setTimeStepLimitCriterion(const std::string& s) { timeStepLimitCriterion = s; }

	// initial time simulation
    std::chrono::system_clock::time_point initialSimulationTime;
	
	// default damping
	DampingType damping=DampingType::UNDAMPED; //!< damping type
	
	// default local damping value
	double localDamping=0.0; //!< local damping value
	
	// input file
	string inputFile=""; //!< input file name
	
	// default stress update scheme
	StressUpdateScheme stress=StressUpdateScheme::USL; //!< current stress scheme
	
	// default interpolation functions
    InterpolationFunctionType interpolationType = InterpolationFunctionType::GIMP; //!< interpolation function type
	
    // seismic analysis
	bool seismicAnalysisActive = false; //!< is seismic analysis
	
	// hydro-mechanical coupling type
	HydroMechanicalCouplingType hydroMechanicalCouplingType = HydroMechanicalCouplingType::NONE;	
	///
	/// Function members
	///

	// loop counter
	int getLoopCounter() { return loopCounter; }
	void setLoopCounter(int a) { loopCounter = a; }
	int incrementLoopCounter() { loopCounter++; return loopCounter; }

	// states 
	bool getLoadState() { return loadState; }
	void setLoadState(bool st) { loadState = st; }
	bool getSaveState() { return saveState; }
	void setSaveState(bool st) { saveState = st; }

	// contribution nodes
	unsigned getContributionNodesNum() { return contributionNodes; }

	// total time
	double getTime() { return time; }
	void setTime(double d) { time=d; }

	// results
	unsigned getResultNum() { return resultNumber; }
	void setResultNum(unsigned d) { resultNumber=d; }
	
	unsigned getResultSteps() {
		unsigned totalSteps = static_cast<unsigned>(floor(time / dt));
		if (resultNumber == 0) return 1;
		unsigned resultSteps = totalSteps / resultNumber;
		return std::max(1u, resultSteps);
	}
	
	// time step
	double getTimeStep() { return dt; }
	void setTimeStep(double d) { dt=d; }
	double getCriticalTimeStepMultiplier() { return dt_critical_multiplier; }
	void setCriticalTimeStepMultiplier(double d) { dt_critical_multiplier=d; }

	// threads
	unsigned getThreads() { return nThreads; }
	void setThreads(unsigned d) { nThreads=d; }

	// gravity
	bool getGravityActive() { return gravityActive; }
	void setGravityActive(bool d) { gravityActive=d; }
	const Vector3d& getGravity() { return gravity; }

	void setGravity(const Vector3d& gravity_in) {
		gravity=gravity_in; 
		setGravityActive((gravity.x()!=0.0||gravity.y()!=0.0||gravity.z()!=0.0)?true:false);
	}

	// coupled analysis
	bool getTwoPhaseActive() { 
		return (hydroMechanicalCouplingType == HydroMechanicalCouplingType::FULL_EXPLICIT ||
            hydroMechanicalCouplingType == HydroMechanicalCouplingType::SEMI_IMPLICIT);

	}
	void setTwoPhaseActive(bool d) { twoPhaseActive=d; }

    // simulation time
    void setInitialSimulationTime(std::chrono::system_clock::time_point initialTime) { ModelSetup::initialSimulationTime = initialTime; }
    std::chrono::system_clock::time_point getInitialSimulationTime() { return ModelSetup::initialSimulationTime;  }
	double getCurrentTime() { return currentTime; }
	void setCurrentTime(double a) { currentTime = a; }

    // axisymmetric analisys
	bool getAxisymetricActive() { return axisymetricActive; }
	void setAxisymetricActive(bool d) { axisymetricActive=d; }

	// Jaumann rate
	bool getJanumannActive() { return jaumannActive; }
	void setJanumannActive(bool d) { jaumannActive=d; }

	// input file
	string getInputFile() { return inputFile; }
	void setInputFile(string d) { inputFile=d; }

	// stress update scheme
	ModelSetup::StressUpdateScheme getUpdateStressScheme() { return stress; }
	void setUpdateStressScheme(ModelSetup::StressUpdateScheme d) { stress=d; }

	// damping
	ModelSetup::DampingType getDampingType() { return damping; }
	void setDampingType(ModelSetup::DampingType d) { damping=d; }
	double getDampingLocal() { return localDamping; }
	void setDampingLocalValue(double dampingValue) {localDamping = dampingValue; }

	// interpolation functions
	ModelSetup::InterpolationFunctionType getInterpolationFunction() { return interpolationType; }
	void setInterpolationFunction(ModelSetup::InterpolationFunctionType d) { interpolationType=d; }

	// print the number of active threads
	void printActiveThreads() {
#ifdef _OPENMP
	#pragma omp parallel
	{
		#pragma omp master
		{
			std::cout << "    OpenMP : Number of active threads: " << omp_get_num_threads() << std::endl;
		}
	}
#else
		std::cout <<"    OpenMP : Compilation without supporting OpenMP" << std::endl;
#endif
	}

	// openMP threads
	void setNumThreads(unsigned nThreads){

#ifdef _OPENMP
		// fix the number of threads
		omp_set_dynamic(0);
		// set the number of threads of the simulation
		const int procs = omp_get_num_procs();
		const unsigned maxProcs = (procs > 0) ? static_cast<unsigned>(procs) : 1u;
		const unsigned activeThreads = (nThreads > 0 && nThreads <= maxProcs) ? nThreads : maxProcs;
		if (nThreads > maxProcs) {
			Logger::warning("Requested thread count (" + std::to_string(nThreads) +
			                ") exceeds available processors (" + std::to_string(maxProcs) +
			                "); clamping to " + std::to_string(maxProcs) + ".");
		}
		omp_set_num_threads(static_cast<int>(activeThreads));
		setThreads(activeThreads);
#else
		(void)nThreads;
		setThreads(1);
#endif

		// print the number of active threads
		printActiveThreads();
	}

	// Seismic analysis
	bool getSeismicAnalysisActive() {return seismicAnalysisActive;}
	void setSeismicAnalysisActive(bool a) {seismicAnalysisActive = a;}

	// hydro-mechanical coupling

	/// get hydro-mechanical coupling type
	HydroMechanicalCouplingType getHydroMechanicalCouplingType() {
        return hydroMechanicalCouplingType;
    }

    void setHydroMechanicalCouplingType(HydroMechanicalCouplingType type) {
        hydroMechanicalCouplingType = type;
        twoPhaseActive = (type == HydroMechanicalCouplingType::FULL_EXPLICIT ||
                          type == HydroMechanicalCouplingType::SEMI_IMPLICIT);
    }

	/// get hydro-mechanical coupling enabled
	bool getHydroMechOneWayEnabled() {
		return hydroMechanicalCouplingType == HydroMechanicalCouplingType::ONE_WAY;
	}
}


