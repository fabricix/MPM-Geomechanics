// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#ifndef INPUT_H_
#define INPUT_H_

#include <string>
using std::string;

#include "Json/json.hpp"
using json = nlohmann::json;

#include "Eigen/Core"
using Eigen::Vector3i;
using Eigen::Vector3d;

#include "Solver/Solver.h"
#include "Materials/Material.h"
#include "Model.h"
#include "Boundary.h"
#include "Loads.h"
#include "Seismic.h"

/// \namespace Input
/// \brief Operations to read the input file.
namespace Input {
	
	struct MeshRefinement {
		bool enabled = false;
		bool previewOnly = false;
		unsigned level = 0;
		unsigned same_level_layers = 0;
		vector<Vector3d> points;
		int extrudeAxis = 0;
		double extrudeDisplacement = 0.0;
	};

	MeshRefinement getMeshRefinement();

	/// \brief Read the input file
	/// \param[in] file_name File name
	void readInputFile(string file_name);
	
	/// \brief Return the data file structure
	/// \return Json file structure containing all read data
	const json& getJson();

	/// \brief Return the file name
	/// \return File name
	string getFileName();

	/// \brief Return load state activated
	/// \return true for load state activated 
	bool getLoadState();

	/// \brief Return state file name
	/// \return string of the file name for loading particle state
	string getLoadStateFileName();

	/// \brief Return save state activated
	/// \return true for load state activated
	bool getSaveState();
	
	/// \brief Return save state file name
	/// \return string of the file name for saving particle state
	string getSaveStateFileName();

	/// \brief Return the simulation time
	/// \return Simulation time
	double getSimulationTime();
	
	/// \brief Return the time step
	/// \return Time step
	double getTimeStep();
	
	/// \brief Return the time step
	/// \return Time step
	double getTimeStep();
	
	/// \brief Return critical time step multiplier
	/// \return Critical time step multiplier
	double getCriticalTimeStepMultiplier();

	/// \brief Return the solver to be used in the model.
	///
	/// After read the input file this class creates an Solver instance and returns its pointer.
	/// \return Solver
	Solver* getSolver();
	
	/// \brief Return the interpolation functions type
	/// \return ModelSetup::InterpolationFunctionType
	ModelSetup::InterpolationFunctionType getInterpolationFunction();
	
	/// \brief Return the number of cells in each direction
	/// \return Number of cells in each direction
	Vector3i getCellsNum();
	
	/// \brief Return the cell dimension
	/// \return Cell dimension in each direction 
	Vector3d getCellDimension();
	
	/// \brief Return the origin of coordinates
	/// \return Coordinates of the origin of the mesh
	Vector3d getOrigin();
	
	/// \brief Return the material list
	/// \return A list containing Material pointers
	vector<Material*> getMaterialList();
	
	/// \brief Return the body list
	/// \return A list containing Body pointers
	vector<Body*> getBodyList(const vector<Material*>* );

	/// \brief Return the contact list
	/// \return A list containing Contact Manager pointers
	vector<Contact*> getContactList();
	
	/// \brief Return the gravity force
	/// \return Gravity force
	Vector3d getGravity();
	
	/// \brief Return the number of results
	/// \return Number of results to be written
	int getResultNum();

	/// \brief Keeps previous results
	/// \return false for deleting previous results
	bool getKeepPreviousResults();

	/// \brief Return the fields to be written
	///
	vector<string> getResultFields();

	/// \brief Return the grid result fields to be written
	vector<string> getGridResultFields();

	/// \brief Return the STL mesh files to be written
	vector<string> getWriteSTLMeshFields();

	/// \brief Read the damping definition in the input file
	/// \return ModelSetup::DampingType The damping type
	ModelSetup::DampingType getDampingType();

	/// \brief Read the damping value
	/// \return value The damping value
	double getDampingValue();

	/// \brief Return the mesh boundary conditions
	/// \return boundary_restriction_vector A vector containing 
	/// the restrictions of each plane: X0, Y0, Z0, Xn, Yn, and Zn.
	vector<Boundary::BoundaryType> getMeshBoundaryConditions();
	
	/// \brief Return the name of the SLT mesh for terrain contact 
	std::string getSTLMeshFile();

	/// \brief Return the mesh boundary conditions of fluid
	/// \return boundary_restriction_vector A vector containing 
	/// the restrictions of each plane: X0, Y0, Z0, Xn, Yn, and Zn.
	vector<Boundary::BoundaryType> getMeshBoundaryConditionsFluid();

	/// \brief Return number of threads using the following precedence:
	///        1) CLI override (--threads N / -t N)
	///        2) OMP_NUM_THREADS environment variable
	///        3) Input JSON "n_threads" field (legacy)
	///        4) SLURM_CPUS_PER_TASK environment variable
	///        5) OpenMP runtime default (omp_get_max_threads()), or 1 without OpenMP
	/// \return Number of threads
	unsigned getNumThreads();

	/// \brief Set command-line override for the number of threads (0 clears override)
	/// \param[in] nThreads Number of threads requested from the terminal
	void setNumThreadsOverride(unsigned nThreads);

	/// \brief Return command-line thread override (0 if unset)
	/// \return Command-line thread count override
	unsigned getNumThreadsOverride();

	/// \brief Return a human-readable label for the source of the resolved thread count
	/// \return Source label (e.g. "CLI", "OMP_NUM_THREADS", "input JSON")
	std::string getNumThreadsSource();

	/// \brief Return the number of phases in the simulation
	/// \return n_phases Number of phases in the simulation
	unsigned getNumberPhases();
	
	/// \brief Return loads distributed in particles inside a box
	/// \return loads_distributed_box  Loads distributed in particles inside a box
	vector<Loads::LoadDistributedBox> getLoadDistributedBox();
	
	/// \brief read nodal point loads
	/// This function reads a points from input file in the following format:
	/// "nodal_point_loads": [[p1x,p1y,p1z],[p1x,p1y,p1z]],...,[[pnx,pny,pnz],[pnx,pny,pnz]]
	/// \return nodal_point_load
	Loads::NodalPointLoadData readNodalPointLoads();

	/// \brief Return prescribed pressure in particles inside a box
	/// \return pressure_prescribed_box  Pressures prescribed in particles
	vector<Loads::PressureBox> getPrescribedPressureBox();

	/// \brief Return initial pore pressure in particles inside a box
	/// \return pressure_initial_box  Initial pressures in particles
	vector<Loads::PressureBox> getInitialPressureBox();

	/// \brief Return initial pore pressure in particles by material id
	/// \return pressure_initial_material  Initial pressures in particles
	vector<Loads::PressureMaterial> getInitialPressureMaterial();

	/// \brief Return pore pressure force in particles inside a box
	/// \return pressure_force  Pore pressure force
	vector<Loads::PressureBoundaryForceBox> getPressureBoundaryForceBox();

	/// \brief Get the prescribed-velocity loads for the model bodies.
	/// \param[in] bodies Bodies used to resolve or configure the prescribed velocities.
	/// \param[out] prescribed_velocity Prescribed-velocity loads.
	void getPrescribedVelocity(vector<Body*>& bodies, vector<Loads::PrescribedVelocity>& prescribed_velocity);

	/// \brief Return seismic data using legacy CSV reader (auto-detects supported formats)
	/// \return seismic_data Seismic data
	SeismicData readSeismicData(const std::string& filename, bool hasHeader = false);

	/// \brief Return seismic data using full SeismicAnalysis options (CSV, commented TXT, FLAC .acc)
	/// \param[in] info Seismic format, header, unit, direction, and scaling configuration
	/// \return seismic_data Seismic data with acceleration converted to m/s^2
	SeismicData readSeismicData(const SeismicAnalysis& info);

    /// \brief Return the seismic analysis information
	/// \return seismic_analisys_info Seismic analysis information
	SeismicAnalysis getSeismicAnalysisInfo();

	/// \brief Return the contact active
	bool getContactActive();

	/// \brief Return the friction coefficient
	/// \return friction_coefficient Friction coefficient
	double getFrictionCoefficient ();

	/// \brief Return the terrain contact active
	bool getTerrainContactActive();

	/// \brief Return if the penalty contact is active
	/// \return penalty_contact_active Penalty contact active
    bool getPenaltyContactActive();

	/// \brief Return the penalty stiffness
	/// \return penalty_stiffness Penalty stiffness
    double getPenaltyStiffness();

	/// \brief Return whether fixed (no-slip, no-separation) terrain contact is active
	/// \return True if "terrain_contact.fixed" is enabled
	bool getTerrainContactFixed();

	/// \brief Return the contact detection distance threshold factor (multiplier of mean cell size).
	///        Reads "terrain_contact.distance_threshold_factor" (preferred) or legacy
	///        "terrain_contact.distance_threshold". Returns 0.0 when unset (solver default: 2.0).
	double getDistanceThreshold();

	/// \brief Return the friction coefficient for contact analysis
	/// \return friction_coefficient Friction coefficient
	double getFrictionCoefficientContact();

	/// \brief Return the distance threshold for contact detection
	double RealDistanceCorrectionCoefficient();

	/// \brief Return optional minimum shape weight to flag split contact nodes (default 0.0 = legacy)
	double getMinContactWeight();

	/// \brief Return the hydro-mechanical coupling enabled
	/// \return hydro_mech_coupling_enabled Hydro-mechanical coupling enabled
	bool getHydroMechCouplingEnabled();

    /// \brief Return the hydro-mechanical coupling type
	/// \return hydro_mech_coupling_type Hydro-mechanical coupling type
	bool getHydroMechCouplingOneWay();

	/// \brief Reads and validates the hydro-mechanical coupling configuration.
	/// \return Active HydroMechanicalCouplingType (NONE, ONE_WAY, FULL_EXPLICIT, or SEMI_IMPLICIT).
	ModelSetup::HydroMechanicalCouplingType getHydroMechanicalCouplingType();

    /// \brief Return the pore pressure filename
	/// \return pore_pressure_filename Pore pressure filename
	std::string getPorePressureFilename();
};

#endif /* INPUT_H_ */
