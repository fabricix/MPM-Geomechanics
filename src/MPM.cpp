// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "MPM.h"
#include "Logger.h"
#include "Solver/SolverExplicitUSL.h"
#include "Materials/Elastic.h"
#include "Body/BodyCuboid.h"
#include "Body/BodyGmsh.h"
#include "Body/BodyParticle.h"
#include "Body/BodyPolygon.h"
#include "Body/BodySphere.h"
#include "Shape/ShapeGimp.h"
#include "Shape/ShapeGimpMultiLevel.h"
#include "Shape/ShapeLinear.h"
#include "Shape/ShapeLinearMultiLevel.h"
#include "Loads.h"
#include "TerrainContact.h"
#include "ContactManager.h"
#include "HydroMechanicalCoupling.h"
#include "Seismic.h"
#include "Contact.h"
#include "GmshMeshReader.h"
#include "Excavation.h"

#include "Json/json.hpp"
using json = nlohmann::json;

#include <chrono>
#include <filesystem>
#include <sstream>
#include <iomanip>
#include <typeinfo>

#include <cmath>
#include <cctype>
#include <cerrno>
#include <algorithm>
#include <limits>
#include <iostream>
using std::cout;

#include<string>
using std::to_string;

#include <cstdlib>
using std::exit;

MPM::MPM() {
	
	solver=0;
}

MPM::~MPM() { }

namespace {
	bool parseCliThreadCount(const std::string& raw, unsigned& out) {
		if (raw.empty() || !std::isdigit(static_cast<unsigned char>(raw[0]))) {
			return false;
		}
		errno = 0;
		char* end = nullptr;
		const unsigned long val = std::strtoul(raw.c_str(), &end, 10);
		if (errno == ERANGE || end == nullptr || *end != '\0' || val == 0 ||
		    val > static_cast<unsigned long>(std::numeric_limits<unsigned>::max())) {
			return false;
		}
		out = static_cast<unsigned>(val);
		return true;
	}
}

void MPM::readInputFile(int argc, char **argv) {

	const std::string usage = "Usage: MPM-Geomechanics <input.json> [--threads <N> | -t <N>]";

	try {
		Input::setNumThreadsOverride(0);
		std::string inputPath;

		for (int i = 1; i < argc; ++i) {
			const std::string arg(argv[i]);

			if (arg == "-h" || arg == "--help") {
				std::cout << usage << "\n"
				          << "Thread precedence: CLI (--threads/-t) > OMP_NUM_THREADS > JSON 'n_threads' > SLURM_CPUS_PER_TASK > OpenMP default.\n";
				exit(EXIT_SUCCESS);
			}
			else if (arg == "--threads" || arg == "-t") {
				if (i + 1 >= argc) {
					Logger::error("Missing value for '" + arg + "'. " + usage);
				}
				unsigned threads = 0;
				if (!parseCliThreadCount(argv[++i], threads)) {
					Logger::error("Invalid thread count '" + std::string(argv[i]) + "'. Expected a positive integer.");
				}
				Input::setNumThreadsOverride(threads);
			}
			else if (arg.rfind("--threads=", 0) == 0) {
				const std::string value = arg.substr(std::string("--threads=").size());
				unsigned threads = 0;
				if (!parseCliThreadCount(value, threads)) {
					Logger::error("Invalid thread count '" + value + "'. Expected a positive integer.");
				}
				Input::setNumThreadsOverride(threads);
			}
			else if (!arg.empty() && arg[0] == '-') {
				Logger::error("Unknown option '" + arg + "'. " + usage);
			}
			else {
				if (!inputPath.empty()) {
					Logger::error("Multiple input files specified ('" + inputPath + "' and '" + arg + "'). " + usage);
				}
				inputPath = arg;
			}
		}

		if (inputPath.empty()) {
			Logger::error("Missing input file. " + usage);
		}

		Input::readInputFile(inputPath);
	}
	catch(...)
	{
		Logger::error("Bad input file reading.");
	}
}

void MPM::setSimulationTime() {
	
	ModelSetup::setTime(Input::getSimulationTime());
	
	if(ModelSetup::getTime()<=0.0){
		
		Logger::warning("Simulation time must be greater that zero");
		throw (0);
	}
}

void MPM::setSolver() {
	
	solver = Input::getSolver();
	solver->registerMesh(&mesh);
	solver->registerBodies(&bodies);
	solver->registerParticles(&particles);
	solver->registerTerrainContact(terrainContact);
	solver->registerContactManager(contactManager);
}

void MPM::setInterpolationFunctions() {

	ModelSetup::setInterpolationFunction(Input::getInterpolationFunction());
}

void MPM::setTimeStep() {

	const double userTimeStep = Input::getTimeStep();
	const double userMultiplier = Input::getCriticalTimeStepMultiplier();

	ModelSetup::setCustomMultiplier(userMultiplier > 0.0);

	if (userTimeStep < 0.0) {
		Logger::error("Negative 'time_step' is not allowed.");
	}
	if (userMultiplier < 0.0) {
		Logger::error("Negative 'critical_time_step_multiplier' is not allowed.");
	}
	if (userMultiplier > 0.0) {
		ModelSetup::setCriticalTimeStepMultiplier(userMultiplier);
	}

	const bool twoPhaseActive = ModelSetup::getTwoPhaseActive();
	const bool isFullExplicit =
		(ModelSetup::getHydroMechanicalCouplingType() ==
		 ModelSetup::HydroMechanicalCouplingType::FULL_EXPLICIT);

	// Minimum cell dimension for CFL condition
	const double minCellDim = mesh.isRefined() ? mesh.getMinimumCellDimension() : mesh.getCellDimension().minCoeff();

	double maxWaveSpeed = 0.0;
	double minDragCriticalDt = std::numeric_limits<double>::max();

	for (size_t i = 0; i < materials.size(); ++i) {
		Material* mat = materials.at(i);
		double waveSpeed = mat->getSoundSpeed();

		if (twoPhaseActive) {
			const double rho_s = mat->getDensity();
			const double rho_f = mat->getDensityFluid();
			const double n     = mat->getPorosity();
			const double Kf    = mat->getBulkModulusFluid();

			// Constrained drained modulus M_s = rho_s * c_s^2 = K_s + 4/3 G
			const double Ms = rho_s * waveSpeed * waveSpeed;
			const double rho_mix = (1.0 - n) * rho_s + n * rho_f;

			if (n > 0.0 && rho_mix > 0.0) {
				// Undrained mixture P-wave speed
				const double c_undrained = std::sqrt((Ms + Kf / n) / rho_mix);
				waveSpeed = std::max(waveSpeed, c_undrained);
			}
			if (rho_f > 0.0 && Kf > 0.0) {
				// Pure pore-fluid acoustic wave speed
				const double c_fluid = std::sqrt(Kf / rho_f);
				waveSpeed = std::max(waveSpeed, c_fluid);
			}

			// Diffusive Darcy drag stability limit (only restricts FULL_EXPLICIT)
			if (isFullExplicit && n > 0.0 && rho_s > 0.0 && (1.0 - n) > 0.0) {
				const double k_min = mat->getHydraulicConductivity().minCoeff();
				const double g_ref = mat->getReferenceGravity();
				if (k_min > 0.0 && g_ref > 0.0) {
					const double mass_ratio_factor = 1.0 + (n * rho_f) / ((1.0 - n) * rho_s);
					const double dt_drag = (2.0 * k_min) / (n * g_ref * mass_ratio_factor);
					minDragCriticalDt = std::min(minDragCriticalDt, dt_drag);
				}
			}
		}

		maxWaveSpeed = std::max(maxWaveSpeed, waveSpeed);
	}

	if (maxWaveSpeed <= 0.0) {
		Logger::error("Invalid material sound speed (<= 0): verify material properties.");
	}

	const double cflTimeStep = minCellDim / maxWaveSpeed;
	const bool dragGoverns = (twoPhaseActive && isFullExplicit && minDragCriticalDt < cflTimeStep);
	const double criticalTimeStep = dragGoverns ? minDragCriticalDt : cflTimeStep;
	const std::string criterion = dragGoverns ? "Darcy-drag" : (twoPhaseActive ? "CFL-undrained" : "CFL-acoustic");

	// Always store the critical time step and governing criterion
	ModelSetup::setCriticalTimeStep(criticalTimeStep);
	ModelSetup::setTimeStepLimitCriterion(criterion);

	if (userTimeStep > 0.0) {
		ModelSetup::setAutoTimeStep(false);
		ModelSetup::setTimeStep(userTimeStep);

		if (userMultiplier > 0.0) {
			Logger::warning("Both 'time_step' and 'critical_time_step_multiplier' are defined; using manual 'time_step'.");
		}
		if (userTimeStep > criticalTimeStep) {
			std::ostringstream oss;
			oss << std::scientific << std::setprecision(4)
			    << "Manual time step " << userTimeStep << " s exceeds critical limit "
			    << criticalTimeStep << " s (" << criterion << ").";
			Logger::warning(oss.str());
		}
	}
	else {
		ModelSetup::setAutoTimeStep(true);
		ModelSetup::setTimeStep(ModelSetup::getCriticalTimeStepMultiplier() * criticalTimeStep);

		if (dragGoverns && minDragCriticalDt < 0.1 * cflTimeStep) {
			std::ostringstream oss;
			oss << std::scientific << std::setprecision(4)
			    << "Explicit time step is governed by Darcy drag (" << criticalTimeStep
			    << " s vs. acoustic CFL " << cflTimeStep << " s). Consider 'semi_implicit' coupling.";
			Logger::warning(oss.str());
		}
	}
}

void MPM::setupMesh() {
	
	// number of cells
	mesh.setNumCells(Input::getCellsNum());
	
	// set cell dimension
	mesh.setCellDimension(Input::getCellDimension());
	
	// set origin
	mesh.setOrigin(Input::getOrigin());

	// create the mesh
	mesh.createGrid(ModelSetup::getTwoPhaseActive());

	const Input::MeshRefinement refinement = Input::getMeshRefinement();
	if (refinement.enabled) {
		mesh.refineSurface(refinement.points, refinement.extrudeAxis, refinement.extrudeDisplacement,
			refinement.level, refinement.same_level_layers, ModelSetup::getTwoPhaseActive());
		std::cout << "Mesh refinement: " << mesh.getCells()->size() << " cells, "
			<< mesh.getNumNodes() << " nodes (including ghosts)" << std::endl;
	}


	// compute the nodal volumes
	mesh.computeNodeVolumes();

	// configure the mesh boundary conditions
	mesh.setBoundaryRestrictions(Input::getMeshBoundaryConditions());

	if(ModelSetup::getSeismicAnalysisActive()){
		// set the boundary conditions for seismic analysis
		mesh.setBoundaryRestrictionsSeismic();
	}
	if (ModelSetup::getTwoPhaseActive()){
		// configure the mesh boundary conditions of fluid
		mesh.setBoundaryRestrictionsFluid(Input::getMeshBoundaryConditionsFluid());		
	}
}

void MPM::setupContac()
{
	// verity if contact active
	bool contactActive = Input::getContactActive();
	ModelSetup::setContactActive(contactActive);

	double real_dist_coeff = Input::RealDistanceCorrectionCoefficient();
	ModelSetup::setRealDistanceActive(real_dist_coeff != -1 ? true : false);

	double min_contact_weight = Input::getMinContactWeight();
	ModelSetup::setMinContactWeight(min_contact_weight);

	if (!contactActive) { return; }
	else {	

		vector<Contact*> contactList = Input::getContactList();
		// set contact manager
		contactManager = new ContactManager(contactList, real_dist_coeff, min_contact_weight);
	}
}

void MPM::setupTerrainContact()
{
	// verity if terrain contact active
	bool terrainContactActive = Input::getTerrainContactActive();
	ModelSetup::setTerrainContactActive(terrainContactActive);
	if (!terrainContactActive) { return;}

	// configure STL mesh for terrain contact
	string stlMeshFile = Input::getSTLMeshFile();
	
	if (stlMeshFile!=""){
	
		// create a mesh reader and red the STL mesh
		STLReader* stlMesh = new STLReader;
		bool success = stlMesh->read(stlMeshFile);

		if (success) 
			stlMesh->recalculateNormals();
		else {
			Logger::warning("Error reading STL mesh file: "+stlMeshFile);
			throw (0);
		}
		
		// filtrate outside triangles
		stlMesh->removeTrianglesOutsideLimits(mesh.getMinLimits(), mesh.getMaxLimits());

		// set stl mesh in terrain contact
		terrainContact = new TerrainContact(stlMesh,Input::getFrictionCoefficient());

		// configure the threshold for contact detection
		terrainContact->setDistanceThreshold(Input::getDistanceThreshold());
		
		// compute distance level set function
		terrainContact->computeDistanceLevelSetFunction(&mesh);

		// mark seismic nodes for STL seismic loading
		if (ModelSetup::getSeismicAnalysisActive() && terrainContact != nullptr)
		{
	    	double epsilon = 0.25 * (mesh.isRefined() ? mesh.getMinimumCellDimension() : mesh.getCellDimension().mean());
    		
			// mark seismic nodes based on distance from level set
			// this will mark nodes that are close to the terrain contact surface
			// and will be used to apply seismic loading in the seismic analysis
			Seismic::markSeismicNodes(epsilon, &mesh);

			// disable Zo earthquake treatment for seismic nodes
			mesh.setRestriction(Boundary::BoundaryPlane::Z0, Boundary::BoundaryType::SLIDING);
		}

		// configure penalty contact method
		if (Input::getPenaltyContactActive()) {
			terrainContact->enablePenaltyContact(true);
			terrainContact->setPenaltyStiffness(Input::getPenaltyStiffness());
		}
		else {
			terrainContact->enablePenaltyContact(false);
		}

		// configure fixed (no-slip, no-separation) contact condition
		terrainContact->enableFixedContact(Input::getTerrainContactFixed());
	}
}

void MPM::setupMaterialList() {

	materials=Input::getMaterialList();
}

void MPM::setupBodyList() {

	bodies=Input::getBodyList(&materials);
}

void MPM::createBodies() {

	for (size_t i = 0; i < bodies.size(); ++i){

		// get material from list
		Material* iMaterial=0;
		for (size_t j = 0; j < materials.size(); ++j) {

			if (bodies.at(i)->getMaterialId()==materials.at(j)->getId()){

				iMaterial=materials.at(j);
				break;
			}
		}
		bodies.at(i)->create(mesh,iMaterial);
	}
	BodyGmsh::resetSharedMesh();
	Excavation::configure(bodies);
}

void MPM::setupParticles() {

	// clear particle list
	particles.clear();

	// set body id and shape function
	for (size_t i = 0; i < bodies.size(); ++i){

		vector<Particle*>* particles = bodies.at(i)->getParticles();

		for (size_t j = 0; j < particles->size(); ++j){

			// set body id
			particles->at(j)->setBodyId(bodies.at(i)->getId());

			// set shape function
			switch(ModelSetup::getInterpolationFunction())
			{
				case ModelSetup::LINEAR:
					particles->at(j)->setShape(mesh.isRefined() ? static_cast<Shape*>(new ShapeLinearMultiLevel()) : static_cast<Shape*>(new ShapeLinear()));
					break;

				case ModelSetup::GIMP:
					particles->at(j)->setShape(mesh.isRefined() ? static_cast<Shape*>(new ShapeGimpMultiLevel()) : static_cast<Shape*>(new ShapeGimp));
					break;

				default:
				Logger::warning("Bad definition of shape function in particle");
				throw (0);
			}

			// register particle is material point list
			this->particles.push_back(particles->at(j));
		}
	}
}

void MPM::setupLoads() {

	// configure gravity vector first so phreatic pressure can resolve g magnitude
	ModelSetup::setGravity(Input::getGravity());

	// set initial pore pressure (and saturation from phreatic surface) before applying fluid gravity,
	// unless pressure and saturation were already restored from load_state_file
	const auto initPressureBox = Input::getInitialPressureBox();
	const auto initPressureMat = Input::getInitialPressureMaterial();
	if (ModelSetup::getLoadState() && States::hasLoadedFluidState()) {
		if (!initPressureBox.empty() || !initPressureMat.empty()) {
			Logger::warning("Preserving pore pressure and saturation restored from 'load_state_file'; ignoring initial pore pressure entries.");
		}
	} else {
		Loads::setInitialPorePressureBox(bodies, initPressureBox);
		Loads::setInitialPorePressureMaterial(bodies, initPressureMat);
	}

	// apply solid and saturated-fluid gravity body forces
	Loads::setGravity(bodies);

	// set external forces in particles
	Loads::setLoadDistributedBox(bodies, Input::getLoadDistributedBox(), mesh.isRefined());

	// set nodal loads
	Loads::configureNodalPointLoads(&mesh);
	
	// set prescribed pore pressures
	Loads::setPrescribedPorePressureBox(bodies, Input::getPrescribedPressureBox());
	
	// set traction pore pressure forces
	Loads::setPrescribedPorePressureBoundaryForceBox(bodies, Input::getPressureBoundaryForceBox());

	// set initial velocity
	Loads::setInitialVelocity(bodies);
	Loads::setPrescribedVelocity(bodies);
}

void MPM::setupSeismicAnalysis() {

	// set seismic analysis info
	Seismic::setSeismicAnalysis(Input::getSeismicAnalysisInfo());

	// configure seismic analysis in mpm model
	if(!Seismic::getSeismicAnalysis().isActive) return;
	
	ModelSetup::setSeismicAnalysisActive(true);

	// setup seismic data
	Seismic::setSeismicData();
}

void MPM::setupDamping() {

	// set damping type
	ModelSetup::setDampingType(Input::getDampingType());

	// set local damping value
	if (ModelSetup::getDampingType()==ModelSetup::LOCAL){

		ModelSetup::setDampingLocalValue(Input::getDampingValue());
	}
}

void MPM::setupResults() {

	// configure previous results
	Output::configurePreviousResults(Input::getKeepPreviousResults());

	// number of results
	ModelSetup::setResultNum(Input::getResultNum());
	
	// configures the fields
	Output::configureResultFields(Input::getResultFields());
	Output::configureGridResultFields(Input::getGridResultFields());
	Output::configureSTLContactFields(Input::getWriteSTLMeshFields());
}

void MPM::setThreads() {

	// configures the number of threads
	const unsigned nThreads = Input::getNumThreads();
	ModelSetup::setNumThreads(nThreads);
	std::cout << "    OpenMP : Thread source: " << Input::getNumThreadsSource() << std::endl;
}

void MPM::setNumberPhasesInSimulation() {

	ModelSetup::setHydroMechanicalCouplingType(Input::getHydroMechanicalCouplingType());
}

void MPM::loadState()
{
	ModelSetup::setLoadState(Input::getLoadState());

	if ( ModelSetup::getLoadState() ) 
	{
		States::loadParticleStress(Input::getLoadStateFileName(), particles);
	}
}

void MPM::saveState()
{
	ModelSetup::setSaveState(Input::getSaveState());

	if ( ModelSetup::getSaveState() )
	{
		States::saveParticleStress(Input::getSaveStateFileName(), particles);
	}
}

void MPM::setOneDirectionHydromechanicalCoupling()
{
	HydroMechanicalCoupling::configureOneDirectionCoupling(particles);
}

void MPM::createModel() {

	try{
		// set number of threads
		setThreads();

		// set the simulation time 
		setSimulationTime();
		
		// set the interpolation functions
		setInterpolationFunctions();

		// set number of phases in the simulations
		setNumberPhasesInSimulation();

		const Input::MeshRefinement refinement = Input::getMeshRefinement();
		if (refinement.enabled && !refinement.previewOnly) {
			const auto reject = [](const char* message) { Logger::warning(message); throw 0; };
			if (ModelSetup::getInterpolationFunction() != ModelSetup::GIMP)
				reject("Refined mesh simulation currently supports GIMP interpolation only");
		}

		// configures the seismic analysis
		setupSeismicAnalysis();

		// setup master-slave contact list
		setupContac();

		// setup the background mesh
		setupMesh();

		if (mesh.isRefined() && refinement.previewOnly) {
			setupMaterialList();
			setupBodyList();
			for (Body* body : bodies) {
				if (!dynamic_cast<BodyPolygon*>(body) && !dynamic_cast<BodyCuboid*>(body) &&
					!dynamic_cast<BodySphere*>(body) && !dynamic_cast<BodyParticle*>(body)) {
					Logger::warning("Body type is not yet supported for particle creation on a refined mesh");
					throw 0;
				}
			}
			createBodies();
			setupParticles();
			setupResults();
			if (Input::getLoadState())
				Logger::warning("The refined mesh preview does not load a saved particle state");
			size_t particleCount = 0;
			for (Body* body : bodies) particleCount += body->getParticles()->size();
			std::cout << "Refined mesh: " << particleCount << " body particles created" << std::endl;
			// Isolate the preview from previous simulation results.
			namespace fs = std::filesystem;
			const fs::path originalDirectory = fs::current_path();
			fs::path previewDirectory = originalDirectory / "refined-mesh-preview";
			for (unsigned suffix = 1; !fs::create_directory(previewDirectory); ++suffix)
				previewDirectory = originalDirectory / ("refined-mesh-preview-" + std::to_string(suffix));
			try {
				fs::current_path(previewDirectory);
				Output::writeBodies(&bodies, 0.0);
				Output::writeGrid(&mesh, Output::CELLS, 0.0);
				if (!fs::exists("particles/particles_1.vtu") || !fs::exists("grid/eulerianGrid_1.vtu") ||
					fs::file_size("particles/particles_1.vtu") == 0 || fs::file_size("grid/eulerianGrid_1.vtu") == 0)
					throw std::runtime_error("Could not write the refined mesh preview");
				fs::current_path(originalDirectory);
			} catch (...) {
				fs::current_path(originalDirectory);
				Logger::warning("Could not write the refined mesh preview");
				throw;
			}
			std::cout << "Initial state written to " << previewDirectory.string() << std::endl;
			std::cout << "Refined mesh preview completed; simulation not started" << std::endl;
			Output::farewellScreen();
			exit(EXIT_SUCCESS);
		}

		// setup terrain contact
		setupTerrainContact();

		// setup the material list
		setupMaterialList();

		// set time step
		setTimeStep();

		// setup the body list
		setupBodyList();
		if (mesh.isRefined()) {
			for (Body* body : bodies) {
				if (!dynamic_cast<BodyPolygon*>(body) && !dynamic_cast<BodyCuboid*>(body) &&
					!dynamic_cast<BodySphere*>(body) && !dynamic_cast<BodyParticle*>(body)) {
					Logger::warning("Body type is not yet supported for particle creation on a refined mesh");
					throw 0;
				}
			}
		}

		// create the bodies
		createBodies();

		// setup the solver
		setSolver();

		// configures the particles in the model
		setupParticles();

		// load previous state
		loadState();

		// configures the loads
		setupLoads();

		// configures hydro-mechanical coupling
		setOneDirectionHydromechanicalCoupling();

		// configures the damping
		setupDamping();

		// configures the results
		setupResults();
	}
	catch(...)
	{
		Logger::error("Bad model creation: please verify the input file");
	}
}

void MPM::solve(){
	
	if (solver==0){
		Logger::error("Bad solver definition.");
	}
	else{
		ModelSetup::setInitialSimulationTime(std::chrono::system_clock::now());
		if (mesh.isRefined()) {
			try { solver->Solve(); }
			catch (const std::exception& error) {
				Logger::warning(std::string("Refined mesh simulation stopped: ") + error.what());
				Output::farewellScreen();
				exit(EXIT_FAILURE);
			}
			catch (...) {
				Logger::warning("Refined mesh simulation stopped due to an unexpected error");
				Output::farewellScreen();
				exit(EXIT_FAILURE);
			}
		} else solver->Solve();
	}
}

void MPM::end() { Output::printElapsedTime(); }
