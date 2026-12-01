// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2025 MPM-Geomechanics Development Team

#include "MPM.h"
#include "Warning.h"
#include "Solver/SolverExplicitUSL.h"
#include "Warning.h"
#include "Body/BodyCuboid.h"
#include "Body/BodyGmsh.h"
#include "Body/BodyParticle.h"
#include "Body/BodyPolygon.h"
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

#include "Json/json.hpp"
using json = nlohmann::json;

#include <chrono>
#include <filesystem>
#include <sstream>
#include <iomanip>
#include <typeinfo>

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

void MPM::readInputFile(int argc, char **argv) {
	
	try{
		if (argc!=2){

			Warning::printMessage("Bad argument list");
		}
		else{

			Input::readInputFile(string(argv[1]));
		}
	}
	catch(...)
	{	
		Warning::printMessage("Error during reading the input file");
		Warning::printMessage("The program finished");
		Output::farewellScreen();
		exit(EXIT_FAILURE);
	}
}

void MPM::setSimulationTime() {
	
	ModelSetup::setTime(Input::getSimulationTime());
	
	if(ModelSetup::getTime()<=0.0){
		
		Warning::printMessage("Simulation time must be greater that zero");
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

	// time step
	ModelSetup::setTimeStep(Input::getTimeStep());

	// critical time step multiplier
	ModelSetup::setCriticalTimeStepMultiplier(Input::getCriticalTimeStepMultiplier()>0 ? Input::getCriticalTimeStepMultiplier(): ModelSetup::getCriticalTimeStepMultiplier());

	// verify the Courant-Friedrichs-Lewy condition
	
	// maximum sound speed of materials
	double maxSoundSpeed = 0.0;
	for (size_t i = 0; i < materials.size(); ++i){

		double currentSoundSpeed = materials.at(i)->getSoundSpeed();
		
		if (currentSoundSpeed>maxSoundSpeed) { maxSoundSpeed=currentSoundSpeed;	}
	}

	// Mean cells dimensions for uniform-grid calculation, 
	// and minimal cells dimensionsedge for multilevel-grid.
	const double cellsDimention = mesh.isRefined() ? mesh.getMinimumCellDimension() : mesh.getCellDimension().mean();

	// critical time step
	if (maxSoundSpeed!=0.0)
	{
		double criticalTimeStep = cellsDimention/maxSoundSpeed;

		if (ModelSetup::getTimeStep()!=0 && ModelSetup::getTimeStep()>criticalTimeStep){

			if (mesh.isRefined()) {
				std::ostringstream message;
				message << "time step is greater than critical time step: " << std::scientific << std::setprecision(6) << criticalTimeStep;
				Warning::printMessage(message.str());
			} else {
				Warning::printMessage("time step is greater than critical time step: "+to_string(criticalTimeStep));
			}
		}

		else if (ModelSetup::getTimeStep()==0)
		{
			// set the default time step using critical time step multiplier
			ModelSetup::setTimeStep(ModelSetup::getCriticalTimeStepMultiplier()*criticalTimeStep);
		}
	}
	else
	{
		Warning::printMessage("verify the material sound speed: "+to_string(maxSoundSpeed));
		throw (0);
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

	if (!contactActive) { return; }
	else {	

		vector<Contact*> contactList = Input::getContactList();
		// set contact manager
		contactManager = new ContactManager(contactList,real_dist_coeff);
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
			Warning::printMessage("Error reading STL mesh file: "+stlMeshFile);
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
	    	double epsilon = 0.25 * mesh.getCellDimension().mean();
    		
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
				Warning::printMessage("Bad definition of shape function in particle");
				throw (0);
			}

			// register particle is material point list
			this->particles.push_back(particles->at(j));
		}
	}
}

void MPM::setupLoads() {

	// gravity
	ModelSetup::setGravity(Input::getGravity());
	Loads::setGravity(bodies);

	// set external forces in particles
	Loads::setLoadDistributedBox(bodies, Input::getLoadDistributedBox());

	// set nodal loads
	Loads::configureNodalPointLoads(&mesh);

	// set initial pore pressure
	Loads::setInitialPorePressureBox(bodies, Input::getInitialPressureBox());
	Loads::setInitialPorePressureMaterial(bodies, Input::getInitialPressureMaterial());
	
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
	ModelSetup::setNumThreads(Input::getNumThreads());
}

void MPM::setNumberPhasesInSimulation() {

	// configures the number of phases in the simulation
	ModelSetup::setTwoPhaseActive(Input::getNumberPhases()>1?true:false);

	if(ModelSetup::getTwoPhaseActive())
	{
		ModelSetup::setHydroMechanicalCouplingType(ModelSetup::HydroMechanicalCouplingType::FULL_EXPLICIT);
	}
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
			const auto reject = [](const char* message) { Warning::printMessage(message); throw 0; };
			const auto& input = Input::getJson();
			const auto requested = [&input](const char* key) {
				return input.contains(key) && !input.at(key).is_null() && !input.at(key).empty();
			};
			if (ModelSetup::getInterpolationFunction() != ModelSetup::GIMP)
				reject("Refined mesh simulation currently supports GIMP interpolation only");
			if (ModelSetup::getTwoPhaseActive())
				reject("Refined mesh simulation currently supports one phase only");
			if (input.contains("stress_scheme_update") && !input.at("stress_scheme_update").is_null() &&
				(!input.at("stress_scheme_update").is_string() || input.at("stress_scheme_update") != "USL"))
				reject("Refined mesh simulation currently supports the USL scheme only");
			if (Input::getContactActive() || Input::getTerrainContactActive() || Input::getPenaltyContactActive())
				reject("Contact is not yet supported in refined mesh simulations");
			if (Input::getSeismicAnalysisInfo().isActive)
				reject("Seismic analysis is not yet supported in refined mesh simulations");
			if (Input::getHydroMechCouplingEnabled())
				reject("Hydromechanical coupling is not yet supported in refined mesh simulations");
			if (Input::getDampingType() != ModelSetup::UNDAMPED)
				reject("Damping is not yet supported in refined mesh simulations");
			if (Input::getLoadState() || Input::getSaveState())
				reject("Loading or saving particle state is not yet supported in refined mesh simulations");
			if (requested("nodal_point_load") || requested("load_distributed_box") || requested("prescribed_velocity"))
				reject("Point loads, distributed box loads and prescribed velocity are not yet supported in refined mesh simulations");
			if (requested("prescribed_pressure_box") || requested("initial_pressure_box") ||
				requested("initial_pressure_material") || requested("pressure_force_box"))
				reject("Pore pressure conditions are not yet supported in refined mesh simulations");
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
				if (!dynamic_cast<BodyPolygon*>(body) && !dynamic_cast<BodyParticle*>(body)) {
					Warning::printMessage("Body type is not yet supported for particle creation on a refined mesh");
					throw 0;
				}
			}
			createBodies();
			setupParticles();
			setupResults();
			if (Input::getLoadState())
				Warning::printMessage("The refined mesh preview does not load a saved particle state");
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
				Warning::printMessage("Could not write the refined mesh preview");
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
				if (!dynamic_cast<BodyPolygon*>(body) && !dynamic_cast<BodyParticle*>(body)) {
					Warning::printMessage("Body type is not yet supported for particle creation on a refined mesh");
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
		Warning::printMessage("Error during model creation");
		Warning::printMessage("Verify the input file");
		Warning::printMessage("The program finished");
		Output::farewellScreen();
		exit(EXIT_FAILURE);
	}
}

void MPM::solve(){
	
	if (solver==0){

		Warning::printMessage("The solver was not correctly defined");
		Warning::printMessage("The program finished");
		Output::farewellScreen();
		exit(EXIT_FAILURE);
	}
	else{
		ModelSetup::setInitialSimulationTime(std::chrono::system_clock::now());
		if (mesh.isRefined()) {
			try { solver->Solve(); }
			catch (const std::exception& error) {
				Warning::printMessage(std::string("Refined mesh simulation stopped: ") + error.what());
				Output::farewellScreen();
				exit(EXIT_FAILURE);
			}
			catch (...) {
				Warning::printMessage("Refined mesh simulation stopped due to an unexpected error");
				Output::farewellScreen();
				exit(EXIT_FAILURE);
			}
		} else solver->Solve();
	}
}

void MPM::end() { Output::printElapsedTime(); }
