// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Input.h"
#include "Solver/SolverExplicit.h"
#include "Materials/Elastic.h"
#include "Materials/MohrCoulomb.h"
#include "Materials/Newtonian.h"
#include "Body/BodyCuboid.h"
#include "Body/BodyPolygon.h"
#include "Body/BodyParticle.h"
#include "Body/BodySphere.h"
#include "Body/BodyGmsh.h"
#include "Particle/Particle.h"
#include "Particle/ParticleMixture.h"
#include "Logger.h"
#include "Loads.h"
#include "Seismic.h"
#include "GmshMeshReader.h"
#include "MPM.h"

#include <limits>
#include <cmath>
#include <cctype>
#include <cstdlib>
#include <cerrno>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif
using std::numeric_limits;

#include <fstream>
using std::ifstream;

#include<string>
using std::string;
using std::to_string;

#include <vector>
#include <string>
#include <sstream>
#include <iostream>
#include <algorithm>
using namespace Loads;


namespace Input {

	json inputFile; //!< data structure containing all the model information
	string inputFileName; //!< file name to be read
	unsigned cliNumThreadsOverride = 0; //!< optional CLI override (--threads / -t)
	string numThreadsSource = "default"; //!< source of resolved thread count

	namespace {
		const char* skipLeadingWhitespace(const char* s) {
			while (s != nullptr && std::isspace(static_cast<unsigned char>(*s))) {
				++s;
			}
			return s;
		}

		bool parsePositiveThreadCount(const char* raw, unsigned& out, bool allowCommaList) {
			const char* p = skipLeadingWhitespace(raw);
			if (p == nullptr || *p == '\0' || !std::isdigit(static_cast<unsigned char>(*p))) {
				return false;
			}

			errno = 0;
			char* end = nullptr;
			const unsigned long val = std::strtoul(p, &end, 10);
			if (errno == ERANGE || end == p || val == 0 ||
			    val > static_cast<unsigned long>(std::numeric_limits<unsigned>::max())) {
				return false;
			}

			end = const_cast<char*>(skipLeadingWhitespace(end));
			if (*end != '\0' && !(allowCommaList && *end == ',')) {
				return false;
			}

			out = static_cast<unsigned>(val);
			return true;
		}
	}

	using json = nlohmann::json;

	template<typename T>
	T get_number(const json& j, const std::string& key, T default_value = T()) {
		if (j.contains(key) && j[key].is_number()) {
			return j[key].get<T>();
		}
		return default_value;
	}

	bool get_boolean(const json& j, const std::string& key, bool default_value = false) {
		if (j.contains(key) && j[key].is_boolean()) {
			return j[key].get<bool>();
		}
		return default_value;
	}

	std::string get_string(const json& j, const std::string& key, const std::string& default_value = "") {
		if (j.contains(key) && j[key].is_string()) {
			return j[key].get<std::string>();
		}
		return default_value;
	}
}

inline const json& Input::getJson( ) { return inputFile; }

inline string Input::getFileName( ) { return inputFileName; }

bool Input::getLoadState() { 
	return Input::get_boolean(Input::getJson(), "load_state", false);
}

std::string Input::getLoadStateFileName(){
	return Input::get_string(Input::getJson(),"load_state_file","particle_stress_data.json");
}

bool Input::getSaveState() { 
	return Input::get_boolean(Input::getJson(), "save_state", false);
}

std::string Input::getSaveStateFileName(){
	return Input::get_string(Input::getJson(),"save_state_file","particle_stress_data.json");
}

void Input::readInputFile(string filename) 
{
	try{
		// configures the input file	
		inputFileName = filename;
		
		if ( inputFileName != "" ) {

			// read the file
			ifstream i(inputFileName);
			
			// initialize the json structure
			i >> inputFile;	
		}
		else
			throw(0);
	}
	catch(...)
	{
		Logger::error("Failed to read input file.");
		return ;
	}
}

double Input::getSimulationTime(){
	
	try{
		double time = get_number(inputFile,"time",0.0);
		
		if(time>0) 
		{ 
			return time; 
		}
		else
			throw(0);
	}
	catch(...)
	{
		Logger::error("Negative simulation time negative.");
		return 0.0;
	}
}

Solver* Input::getSolver() {
	try
	{
		std::string key = "stress_scheme_update";

		// default value
		if (inputFile[key].is_null()) {
			ModelSetup::setUpdateStressScheme(ModelSetup::USL);
			//if (ModelSetup::getTwoPhaseActive()) {
			//	return new SolverExplicitTwoPhaseUSL();
			//}
			return new SolverExplicit();
		}

		if (inputFile[key].is_string()) {
			std::string scheme = inputFile[key];

			if (scheme == "USL") {
				ModelSetup::setUpdateStressScheme(ModelSetup::USL);
				// if (ModelSetup::getTwoPhaseActive()) {
				// 	return new SolverExplicitTwoPhaseUSL();
				// }
				return new SolverExplicit();
			}
			else if (scheme == "MUSL") {
				ModelSetup::setUpdateStressScheme(ModelSetup::MUSL);
				return new SolverExplicit();
			}
			else {
				throw key;
			}
		}
		throw 0;
	}

	catch(std::string& key)
	{
		Logger::error("Invalid keyword: " + key+".");
		return nullptr;
	}

	catch(...)
	{
		Logger::error("Not solver definition.");
		return nullptr;
	}
}

ModelSetup::InterpolationFunctionType Input::getInterpolationFunction() {
	
	try
	{	
		// default value
		if (inputFile["shape_function"].is_null())
		{
			return ModelSetup::GIMP;	
		}

		if (inputFile["shape_function"].is_string()) {

			if(inputFile["shape_function"]=="GIMP") {

				// return GIMP shape function type
				return ModelSetup::GIMP;
			}

			if(inputFile["shape_function"]=="linear") {

				// return Linear shape function type
				return ModelSetup::LINEAR;
			}

			throw(0);
		}

		throw(0);
	}
	catch(...)
	{
		Logger::error("Not shape function definition.");
		return ModelSetup::InterpolationFunctionType::GIMP;
	}
}

double Input::getTimeStep(){

	try
	{
		if (inputFile["time_step"].is_null() || !inputFile["time_step"].is_number() )
		{ 
			return 0;
		}
		else
		{
			return inputFile["time_step"];
		}
		throw(0);
	}
	catch(...)
	{
		Logger::error("Not time step definition.");
		return 0.0;
	}
}

double Input::getCriticalTimeStepMultiplier()
{
	try
	{
		string key = "critical_time_step_multiplier";
		
		if (!inputFile[key].is_null() && inputFile[key].is_number())
		{
			return inputFile[key];
		}
		else
		{
			return 0;
		}
	}
	catch(...)
	{
		Logger::error("Not critical time step multiplier definition.");
		return 0.0;
	}	
}

Vector3i Input::getCellsNum()
{
	try
	{
		if(inputFile["mesh"]["cells_number"].is_array()){
			
			// return the number of cells
			Vector3i cellsNumber;
			cellsNumber(0)=inputFile["mesh"]["cells_number"][0];
			cellsNumber(1)=inputFile["mesh"]["cells_number"][1];
			cellsNumber(2)=inputFile["mesh"]["cells_number"][2];

			return cellsNumber;	
		}

		throw(0);
	}
	catch(...)
	{
		Logger::error("Not cells number definition.");
		return Eigen::Vector3i::Zero();
	}
}

Vector3d Input::getCellDimension() {

	try
	{	
		if(inputFile["mesh"]["cells_dimension"].is_array()){
			
			Vector3d cellDimension; 
			cellDimension(0)=inputFile["mesh"]["cells_dimension"][0];
			cellDimension(1)=inputFile["mesh"]["cells_dimension"][1];
			cellDimension(2)=inputFile["mesh"]["cells_dimension"][2];

			return cellDimension;
		}

		throw(0);
	}
	catch(...)
	{
		Logger::error("Not cell dimension definition.");
		return Eigen::Vector3d::Zero();
	}
}

Vector3d Input::getOrigin() {

	try
	{
		
		if(inputFile["mesh"]["origin"].is_null() || !inputFile["mesh"]["origin"].is_array()) {
			// default origin
			return Vector3d(0.0, 0.0, 0.0);
		}

		if(inputFile["mesh"]["origin"].is_array()){
				
			Vector3d originVector;
			originVector(0)=inputFile["mesh"]["origin"][0];
			originVector(1)=inputFile["mesh"]["origin"][1];
			originVector(2)=inputFile["mesh"]["origin"][2];

			return originVector;	
		}
		throw(0);
	}
	catch(...)
	{
		Logger::error("Not mesh origin definition.");
		return Eigen::Vector3d::Zero();
	}
}

vector<Material*> Input::getMaterialList(){

	try{

	vector<Material*> materials;

	// Setup the material list
	if (!inputFile["material"].is_null() || !inputFile["materials"].is_null()) {
		
	// Determine the correct key
	auto materialKey = inputFile["material"].is_null() ? "materials" : "material";

    // Loop over all defined materials
    json::iterator it;
    for (it = inputFile[materialKey].begin(); it != inputFile[materialKey].end(); it++) {
	
				// verify material type
				if (!(*it)["type"].is_null() && (*it)["type"].is_string()){
					
					Material* material = NULL;

					// elastic material
					if ((*it)["type"] == "elastic")
					{
						// material properties
						int id=0; if ((*it)["id"].is_number()) { id = ((*it)["id"]); }
						double young=0.0; if ((*it)["young"].is_number()) { young = ((*it)["young"]); }
						double poisson=0.0; if ((*it)["poisson"].is_number()) { poisson = ((*it)["poisson"]); }
						double density=0.0; if ((*it)["density"].is_number()) { density = ((*it)["density"]); }
						
						// create a new elastic material
						material = new Elastic(id, density, young, poisson);
					}

					// newtonian fluid material
					if ((*it)["type"] == "newtonian")
					{
						// material properties
						int id = 0; 
						if ((*it)["id"].is_number()) { id = ((*it)["id"]); }

						double viscosity = 0.0; 
						if ((*it)["viscosity"].is_number()) { viscosity = ((*it)["viscosity"]); }

						double bulk = 0.0; 
						if ((*it)["bulk"].is_number()) { bulk = ((*it)["bulk"]); }

						double density = 0.0; 
						if ((*it)["density"].is_number()) { density = ((*it)["density"]); }
						
						// create a new newtonian material
						material = new Newtonian(id, density, viscosity, bulk);
					}

					// mohr-coulomb material
					else if ((*it)["type"] == "mohr-coulomb")
					{	
						// material properties
						int id=0; if ((*it)["id"].is_number()) { id = ((*it)["id"]); }
						double young=0.0; if ((*it)["young"].is_number()) { young = ((*it)["young"]); }
						double poisson=0.0; if ((*it)["poisson"].is_number()) { poisson = ((*it)["poisson"]); }
						double density=0.0; if ((*it)["density"].is_number()) { density = ((*it)["density"]); }
						double friction=0.0; if ((*it)["friction"].is_number()) { friction = ((*it)["friction"]); }
						double cohesion=0.0; if ((*it)["cohesion"].is_number()) { cohesion = ((*it)["cohesion"]); }
						double dilation=0.0; if ((*it)["dilation"].is_number()) { dilation = ((*it)["dilation"]); }
						double tensile = 0.0; if ((*it)["tensile"].is_number()) { tensile = ((*it)["tensile"]); }

						// undrained strength vertical stress factor
						double su_factor = 0.0; 
						if ((*it)["su_vertical_stress"].is_number()) {su_factor = ((*it)["su_vertical_stress"]);}

						// create a new softening object and configure it
						MohrCoulomb::Softening softening;
						if ((*it).contains("softening") && (*it)["softening"]=="exponential")
						{
							softening.softening_type = MohrCoulomb::Softening::SofteningType::EXPONENTIAL;
							softening.exponential_shape_factor = get_number((*it),"softening.exponential.eta",0.0);
							softening.friction_residual = get_number((*it),"softening.friction.residual",friction);
							softening.cohesion_residual = get_number((*it),"softening.cohesion.residual",cohesion); 
							softening.tensile_residual = get_number((*it),"softening.tensile.residual",tensile);
							softening.dilation_residual = get_number((*it),"softening.dilation.residual",dilation);

							softening.friction_softening_active = get_boolean((*it),"softening.friction.active",false);
							softening.cohesion_softening_active = get_boolean((*it),"softening.cohesion.active",false);
							softening.tensile_softening_active = get_boolean((*it),"softening.tensile.active",false);
							softening.dilation_softening_active = get_boolean((*it),"softening.dilation.active",false);
						}
						
						// create a new material
						material = new MohrCoulomb(id, density, young, poisson, friction, cohesion, dilation, tensile, softening);
						static_cast<MohrCoulomb*>(material)->setSuVerticalStressFactor(su_factor);
					}

					// set up the two phases parameters
					if (ModelSetup::getTwoPhaseActive() && material!=NULL)
					{
						double density_fluid=0.0; if ((*it)["density_fluid"].is_number()) { density_fluid = ((*it)["density_fluid"]); }
						double porosity=0.0; if ((*it)["porosity"].is_number()) { porosity = ((*it)["porosity"]); }
						double bulk_fluid=0.0; if ((*it)["bulk_fluid"].is_number()) { bulk_fluid = ((*it)["bulk_fluid"]); }

						Vector3d hydraulic_conductivity(0,0,0); 
						if ((*it)["hydraulic_conductivity"].is_array()) { 

							hydraulic_conductivity.x() = ((*it)["hydraulic_conductivity"])[0];
							hydraulic_conductivity.y() = ((*it)["hydraulic_conductivity"])[1];
							hydraulic_conductivity.z() = ((*it)["hydraulic_conductivity"])[2];
						}

						material->setDensityFluid(density_fluid);
						material->setPorosity(porosity);
						material->setBulkModulusFluid(bulk_fluid);
						material->setHydraulicConductivity(hydraulic_conductivity);

						// Reference gravity (default 9.81 set in Material constructor)
						if (it->contains("reference_gravity") && (*it)["reference_gravity"].is_number()) {
							double referenceGravity = (*it)["reference_gravity"];
							if (referenceGravity > 0.0) {
								material->setReferenceGravity(referenceGravity);
							} else {
								Logger::warning("Reference gravity must be positive. Using default (9.81).");
							}
						}
					}

					if (material!=NULL){

						// set up the current material
						materials.push_back(material);
					}

				}
			}
		}

		if (materials.empty())
		{
			throw(0);
		}
		return materials;
	}
	catch(...)
	{
		Logger::error("Not material definition.");
		return {};
	}
}

vector<Body*> Input::getBodyList(const vector<Material*>* materials){

	vector<Body*> bodies;
	try
	{
		if (!inputFile["body"].is_null()){

			// loop aver all bodies
			json::iterator it;
			for(it=inputFile["body"].begin(); it!=inputFile["body"].end();it++) 
			{	
				// Read excavation time
				bool hasExcavation = false;
				double excavationTime = 0.0;
				if (it->contains("excavation_time")) {
					const json& value = (*it)["excavation_time"];
					if (!value.is_number() || value.get<double>() < 0.0) {
						Logger::error("Body '" + it.key() + "': excavation_time must be a number greater than or equal to zero, in seconds");
						return{};
					}
					excavationTime = value.get<double>();
					hasExcavation = true;
				}

				const size_t firstBodyIndex = bodies.size();

				// sphere body
				if ((*it)["type"] == "sphere") {

					// active flag
					bool active = true;
					if ((*it).contains("active") && (*it)["active"].is_boolean()) {
						active = (*it)["active"];
					}
					if(!active) continue;

					// center of the sphere
					Vector3d center = Vector3d::Zero();
					if ((*it)["center"].is_array()) {
						center(0) = (*it)["center"][0];
						center(1) = (*it)["center"][1];
						center(2) = (*it)["center"][2];
					} else {
						Logger::error("Not center sphere definition.");
						return{};
					}

					// diameter of the sphere
					double diameter = 0.0;
					if ((*it)["diameter"].is_number()) {
						diameter = ((*it)["diameter"]);
					} else {
						Logger::error("Not diameter sphere definition.");
						return{};
					}

					// material id
					int material_id = 0;
					if ((*it)["material_id"].is_number()) {
						material_id = ((*it)["material_id"]);
					} else {
						Logger::error("Not material sphere definition.");
						return{};
					}

					// initial velocity
					Vector3d initial_velocity = Vector3d::Zero();
					if (!(*it)["initial_velocity"].is_null() && (*it)["initial_velocity"].is_array()) {
						initial_velocity(0) = (*it)["initial_velocity"][0];
						initial_velocity(1) = (*it)["initial_velocity"][1];
						initial_velocity(2) = (*it)["initial_velocity"][2];
					}

					// particles per direction (e.g., Vector3i(2, 2, 2) for 8 particles per cell)
					Vector3d particles_in_direction(2, 2, 2);  // Default to 2 particles in each direction (8 per cell)
					if ((*it)["particles_per_direction"].is_array()) {
						particles_in_direction(0) = (*it)["particles_per_direction"][0];
						particles_in_direction(1) = (*it)["particles_per_direction"][1];
						particles_in_direction(2) = (*it)["particles_per_direction"][2];
					}

					// create a new sphere
					BodySphere* iBody = new BodySphere();
					if (iBody == NULL) {
						throw(0);
					} else {
						iBody->setId(static_cast<int> (bodies.size() + 1) );
						iBody->setCenter(center);
						iBody->setDiameter(diameter);
						iBody->setMaterialId(material_id);
						iBody->setInitialVelocity(initial_velocity);
						iBody->setParticlesPerDirection(particles_in_direction);
					}

					bodies.push_back(iBody);
				}

				// cuboid body
				if ((*it)["type"] == "cuboid") {

					// active flag
					bool active = true;
					if ((*it).contains("active") && (*it)["active"].is_boolean()) {
						active = (*it)["active"];
					}
					if(!active) continue;

					// point P1
					Vector3d pointP1=Vector3d::Zero();
					if ((*it)["point_p1"].is_array())
					{
						pointP1(0)=(*it)["point_p1"][0];
						pointP1(1)=(*it)["point_p1"][1];
						pointP1(2)=(*it)["point_p1"][2];
					}
					else
					{
						Logger::error("Cuboid point P1 not defined.");
						return{};
					}
					
					// point P2
					Vector3d pointP2=Vector3d::Zero();
					if ((*it)["point_p2"].is_array())
					{
						pointP2(0)=(*it)["point_p2"][0];
						pointP2(1)=(*it)["point_p2"][1];
						pointP2(2)=(*it)["point_p2"][2];
					}
					else{
						Logger::error("Cuboid point P2 not defined.");
						return{};
					}

					// material id
					int material_id=0; 
					if ((*it)["material_id"].is_number()) 
					{
						material_id = ((*it)["material_id"]);
					}
					else{
						Logger::error("Bad material in cuboid definition.");
						return{};
					}

					// initial velocity
					Vector3d initial_velocity=Vector3d::Zero(); 
					if (!(*it)["initial_velocity"].is_null() && (*it)["initial_velocity"].is_array())
					{
						initial_velocity(0) = (*it)["initial_velocity"][0];
						initial_velocity(1) = (*it)["initial_velocity"][1];
						initial_velocity(2) = (*it)["initial_velocity"][2];
					}

					// create a new cuboid
					BodyCuboid* iBody = new BodyCuboid();

					if (iBody==NULL)
					{
						Logger::error("Bad body cuboid definition.");
					}
					else
					{
						iBody->setId(static_cast<int> (bodies.size() + 1));
						iBody->setPoints(pointP1,pointP2);
						iBody->setMaterialId(material_id);
						iBody->setInitialVelocity(initial_velocity);
					}

					bodies.push_back(iBody);
				}

				// 2d polygon type
				if ((*it)["type"] == "polygon_2d") {

					// active flag
					bool active = true;
					if ((*it).contains("active") && (*it)["active"].is_boolean()) {
						active = (*it)["active"];
					}
					if(!active) continue;

					// material id
					int material_id=0; 
					if ((*it)["material_id"].is_number()) 
					{
						material_id = ((*it)["material_id"]);
					}
					else{
						Logger::error("Not polygon material defined.");
						return{};
					}

					// extrude direction
					string extrude_direction=""; 
					if ((*it)["extrude_direction"].is_string()) 
					{
						extrude_direction = ((*it)["extrude_direction"]);
					}
					else{
						Logger::error("Bad polygon extrude direction definition.");
						return{};
					}

					// extrude displacement
					double extrude_displacement=0; 
					if ((*it)["extrude_displacement"].is_number()) 
					{
						extrude_displacement = ((*it)["extrude_displacement"]);
					}
					else{
						Logger::error("Bad extrude displacement definition.");
						return{};
					}

					// discretization length
					double discretization_length=-1.0; 
					if ((*it)["discretization_length"].is_number()) 
					{
						discretization_length = ((*it)["discretization_length"]);
					}

					// points
					vector<Vector3d> polygon_points;
					if ((*it)["points"].is_array()) 
					{
						for (size_t i = 0; i < (*it)["points"].size(); ++i)
						{
							// point position
							double px = (*it)["points"].at(i).at(0);
							double py = (*it)["points"].at(i).at(1);
							double pz = (*it)["points"].at(i).at(2);

							polygon_points.push_back(Vector3d(px,py,pz));
						}
						
						if (polygon_points.size()!=0)
						{
							// create a new polygon body
							BodyPolygon* iBody = new BodyPolygon();

							if (iBody==NULL)
							{
								Logger::error("Polygon body null pointer.");
								return{};
							}
							else
							{
								iBody->setId(static_cast<int> (bodies.size() + 1));
								iBody->setPoints(polygon_points);
								iBody->setMaterialId(material_id);
								iBody->setExtrudeDirection(extrude_direction);
								iBody->setExtrudeDisplacement(extrude_displacement);
								iBody->setDiscretizationLength(discretization_length);
							}
						
							bodies.push_back(iBody);
						}
						else
							throw(0);
					}
					else
						throw(0);
				}

				// particle list from external file
				if ((*it)["type"] == "particles_list" || (*it)["type"] =="particles_from_file") {

					// active flag
					bool active = true;
					if ((*it).contains("active") && (*it)["active"].is_boolean()) {
						active = (*it)["active"];
					}
					if(!active) continue;

					bool homogeneous_flag = false;
					int mat_id_homogeneous = 0;
					if ((*it).contains("material_id") && (*it)["material_id"].is_number_integer()) {
						homogeneous_flag = true;
						mat_id_homogeneous = (*it)["material_id"];
					}
					
					// external file name
					std::string filename;
					if ((*it)["file"].is_string()) {
						filename = (*it)["file"];
					} else {
						throw(0);
					}

					// open the file
					std::ifstream file_stream(filename);
					if (!file_stream.is_open()) {
						Logger::error("Cannot open file: " + filename);
						return{};
					}

					json json_particles;
					file_stream >> json_particles;

					// particle list
					std::vector<Vector3d> particles_position;
					std::vector<double> particles_volume;
					std::vector<unsigned> particles_material;

					for (const auto& p : json_particles) 
					{
						if (!p.contains("position") ) {
							Logger::error("Bad position keyword definition.");
							return{};
						}
						if (!p.contains("volume")) {
							Logger::error("Bad volume keyword definition.");
							return{};
						}
						if (!p.contains("material_id") && homogeneous_flag == false) {
							Logger::error("Bad material id keyword definition.");
							return{};
						}

						Vector3d pos(p["position"][0], p["position"][1], p["position"][2]);
						double vol = p["volume"];

						unsigned material_id = 0;
						if(homogeneous_flag)
							material_id = mat_id_homogeneous;
						else
							material_id = p["material_id"];
						
						particles_position.push_back(pos);
						particles_volume.push_back(vol);
						particles_material.push_back(material_id);
					}

					// create the body
					BodyParticle* iBody = new BodyParticle();
					if (iBody == NULL) {
						throw(0);
					} else {
						iBody->setId(static_cast<int> (bodies.size() + 1));
						
						// iBody->setMaterialId(material_id);
						bool is_two_phase = ModelSetup::getTwoPhaseActive();
						
						std::vector<Particle*> particle_list;

						for (size_t i = 0; i < particles_position.size(); ++i) {
							
							// position
							Vector3d pt1 = particles_position[i];

							// volume
							double particleSize = std::pow(particles_volume[i], 1.0 / 3.0);
							
							// material
							Material* imat=nullptr;
							unsigned int target_material_id = particles_material[i];

							// search material in material list
							for (auto* p : *materials) {
								if(target_material_id == (unsigned) p->getId())
								imat = p;
							}

							// verify in material is defined
							if (imat == nullptr) 
							{
								Logger::error("Material id null pointer in material list.");
								return{};
							}

							// create the list
							particle_list.push_back(is_two_phase ?
								new ParticleMixture(pt1, imat, Vector3d(particleSize, particleSize, particleSize)) :
								new Particle(pt1, imat, Vector3d(particleSize, particleSize, particleSize)));
						}
						iBody->insertParticles(particle_list);
					}
					bodies.push_back(iBody);
				}

				// particle list body type
				if ((*it)["type"]=="particles")
				{
					// active flag
					bool active = true;
					if ((*it).contains("active") && (*it)["active"].is_boolean()) {
						active = (*it)["active"];
					}
					if(!active) continue;
					
					// particle's id
					std::vector<unsigned> paricles_id;
					if ((*it)["particles"]["id"].is_array()) 
					{
						for (size_t i = 0; i < (*it)["particles"]["id"].size(); ++i)
						{
							// particle id
							paricles_id.push_back((*it)["particles"]["id"].at(i));
						}
					}
					else
						throw(0);

					// particle position
					std::vector<Vector3d> particles_position;
					if ((*it)["particles"]["position"].is_array()) 
					{
						for (size_t i = 0; i < (*it)["particles"]["position"].size(); ++i)
						{
							// particle position
							double px = (*it)["particles"]["position"].at(i).at(0);
							double py = (*it)["particles"]["position"].at(i).at(1);
							double pz = (*it)["particles"]["position"].at(i).at(2);

							particles_position.push_back(Vector3d(px,py,pz));
						}
					}
					else
						throw(0);

					// particle volume
					std::vector<double> particles_volume;
					if ((*it)["particles"]["volume"].is_array()) 
					{
						for (size_t i = 0; i < (*it)["particles"]["volume"].size(); ++i)
						{
							// particle volume
							particles_volume.push_back((*it)["particles"]["volume"].at(i));
						}
					}
					else
						throw(0);

					// particle material id
					std::vector<double> particles_material_id;
					if ((*it)["particles"]["material_id"].is_array()) 
					{
						for (size_t i = 0; i < (*it)["particles"]["material_id"].size(); ++i)
						{
							particles_material_id.push_back((*it)["particles"]["material_id"].at(i));
						}
					}
					else
						throw(0);


					// create the body
					BodyParticle* iBody = new BodyParticle();

					if (iBody==NULL)
					{
						throw(0);
					}
					else
					{
						iBody->setId(static_cast<int> (bodies.size() + 1));
						unsigned n_particles = static_cast<unsigned int>((*it)["particles"]["id"].size());
						std::vector<Particle*> particle_list;
						bool is_two_phase = ModelSetup::getTwoPhaseActive();

						for (size_t i = 0; i < n_particles; ++i)
						{
							Vector3d pt1 = particles_position.at(i);
							double particleSize = std::pow(particles_volume.at(i), 1.0/3.0);
						
							// material
							Material* imat=nullptr;
							unsigned int target_material_id = static_cast<unsigned int>(particles_material_id[i]);

							// search material in material list
							for (auto* p : *materials) {
								if(target_material_id == (unsigned) p->getId())
								imat = p;
							}

							// verify in material is defined
							if (imat == nullptr) {
								Logger::error("Material id null in material list.");
								return{};
							}
						
							particle_list.push_back( is_two_phase ? (new ParticleMixture(pt1,imat,Vector3d(particleSize,particleSize,particleSize))) : (new Particle(pt1,imat,Vector3d(particleSize,particleSize,particleSize))));
						}
						iBody->insertParticles(particle_list);
					}
					bodies.push_back(iBody);
				}
				
				// gmsh body type
				if ((*it)["type"]=="gmsh")
				{
					// active flag
					bool active = true;
					if ((*it).contains("active") && (*it)["active"].is_boolean()) {
						active = (*it)["active"];
					}
					if(!active) continue;

					// mesh file name
					std::string mesh_file="";
					if ((*it)["mesh_file"].is_string()) 
					{
						mesh_file = ((*it)["mesh_file"]);
					}
					else{
						Logger::error("Not mesh file definition in gmsh body.");
						return{};
					}
					// material to physical group
					std::map<std::string,int> physical_to_material;
					if ((*it)["physical_to_material"].is_object()) 
					{
						for (json::iterator itmat=(*it)["physical_to_material"].begin(); itmat!=(*it)["physical_to_material"].end(); itmat++)
						{
							// physical to material map
							physical_to_material[itmat.key()]=(*it)["physical_to_material"][itmat.key()];
						}
					}
					else{
						Logger::error("Not material definition in gmsh body.");
						return{};
					}

					// particles in cell distribution
					std::string particles_in_cell_distribution="barycentric";

					if ((*it)["particle_distribution"].is_string()) 
					{
						particles_in_cell_distribution = ((*it)["particle_distribution"]);
						
						if (particles_in_cell_distribution!="barycentric" && particles_in_cell_distribution!="gaussian")
						{	
							Logger::warning("Not particle distribution defined in gmsh body.");
							Logger::warning("Assuming barycentric distribution.");
							particles_in_cell_distribution="barycentric";
						}
					}
					
					// create a new gmsh body
					for (auto &kv : physical_to_material) 
					{
						if (kv.second <= 0) continue;
						BodyGmsh* ibody = new BodyGmsh(mesh_file, physical_to_material, particles_in_cell_distribution);
						ibody->setMaterialId(kv.second);
						ibody->setId(static_cast<int> (bodies.size() + 1));
						bodies.push_back(ibody);
					}
				}
				
				for (size_t ibody = firstBodyIndex; ibody < bodies.size(); ++ibody) {
 				   bodies[ibody]->setExcavationTime(hasExcavation ? excavationTime : -1.0);
				}
			}
		}

		if (bodies.empty()){
			Logger::error("Not bodies created.");
			return{};
		}

		return bodies;
	}
	catch(...)
	{
		Logger::error("Not body definition in input file.");
		return{};
	}
}

vector<Contact*> Input::getContactList() {

	vector<Contact*> contacts;
	try
	{
		const json* pairsArray = nullptr;

		if (inputFile.contains("material_contact") && inputFile["material_contact"].contains("pairs") && inputFile["material_contact"]["pairs"].is_array()) {
			pairsArray = &inputFile["material_contact"]["pairs"];
		}
		else if (inputFile.contains("contact") && inputFile["contact"].is_array()) {
			Logger::warning("Deprecated contact key 'contact'; use 'material_contact.pairs' instead");
			pairsArray = &inputFile["contact"];
		}

		if (pairsArray != nullptr) {

			for (auto it = pairsArray->begin(); it != pairsArray->end(); ++it) {

				// contact id
				int id = 0;
				if ((*it)["id"].is_number()) {
					id = (*it)["id"];
				}
				else {
					throw(0);
				}

				// contact friction
				double friction = 0;
				if ((*it)["friction"].is_number()) {
					friction = (*it)["friction"];
				}
				else {
					throw(0);
				}

				// master id
				int master_id = 0;
				if ((*it)["master_body_id"].is_number()) {
					master_id = (*it)["master_body_id"];
				}
				else if ((*it)["master_id"].is_number()) {
					Logger::warning("Deprecated contact key 'master_id'; use 'master_body_id' instead");
					master_id = (*it)["master_id"];
				}
				else {
					throw(0);
				}

				// slave id
				int slave_id = 0;
				if ((*it)["slave_body_id"].is_number()) {
					slave_id = (*it)["slave_body_id"];
				}
				else if ((*it)["slave_id"].is_number()) {
					Logger::warning("Deprecated contact key 'slave_id'; use 'slave_body_id' instead");
					slave_id = (*it)["slave_id"];
				}
				else {
					throw(0);
				}

				// real distance correction coefficient
				Contact::NormalType normal_type;
				if ((*it)["normal_type"].is_string()) {
					string normal_type_str = ((*it)["normal_type"]);

					if (normal_type_str != "collinear" && normal_type_str != "master" && normal_type_str != "slave") {
						Logger::warning("Invalid normal type in contact definition.");
						Logger::warning("Assuming normal type 'master'");

						normal_type_str = "master";
					}

					normal_type = Contact::getNormalTypeString(normal_type_str);
				}
				else {
					Logger::error("Bad normal type definition.");
					return{};
				}

				// create a new contact object
				Contact* iContact = new Contact(id, friction, master_id, slave_id, normal_type);
				if (iContact == NULL) {
					throw(0);
				}

				contacts.push_back(iContact);
			}
		}

		if (contacts.empty()) {
			throw(0);
		}

		return contacts;
	}
	catch (...)
	{
		Logger::error("Not contact definition in input file.");
		return{};
	}
}

Vector3d Input::getGravity(){

	try
	{
		Vector3d gravity=Vector3d::Zero();
		
		// default value
		if (inputFile["gravity"].is_null())
		{
			return gravity;
		}

		if (inputFile["gravity"].is_array())
		{
			gravity.x()=inputFile["gravity"][0];
			gravity.y()=inputFile["gravity"][1];
			gravity.z()=inputFile["gravity"][2];
			return gravity;
		}
		
		throw(0);
	}
	catch(...)
	{
		Logger::error("Not gravity defined.");
		return Eigen::Vector3d::Zero();
	}
}

int Input::getResultNum(){

	try
	{
		int results = 10;

		if (inputFile["results"]["print"].is_null())
		{
			return results;
		}		

		if (inputFile["results"]["print"].is_number())
		{
			return inputFile["results"]["print"];
		}
		
		throw(0);
	}
	catch(...)
	{
		Logger::error("Not results number defined.");
		return 0;
	}
}

vector<string> Input::getWriteSTLMeshFields()
{
	try
	{
		vector<string> stl_files;

		// verify if STL files are defined
		if (inputFile.contains("results") &&
			inputFile["results"].contains("stl_contact_mesh") &&
			inputFile["results"]["stl_contact_mesh"].is_array())
		{
			for (const auto& file : inputFile["results"]["stl_contact_mesh"])
			{
				if (file.is_string()) {
					stl_files.push_back(file);
				}
			}
		}
		else
		{
			stl_files.push_back("none");
			return stl_files;
		}

		return stl_files;
	}
	catch (...)
	{
		Logger::error("Bad STL mesh results defined.");
		return {};
	}
}

vector<string> Input::getGridResultFields()
{
	try
	{
		vector<string> fields;
		
		// verify if results are defined
		if ((!inputFile.contains("results") || inputFile["results"].is_null()) || 
			(!inputFile["results"].contains("grid_nodal_results") || inputFile["results"]["grid_nodal_results"].is_null()))
		{
			fields.push_back("none");
			fields.push_back("id");
			return fields;
		}

		// check for none field
		if (inputFile.contains("results") &&
			inputFile["results"].contains("grid_nodal_results") &&
			inputFile["results"]["grid_nodal_results"].is_array())
		{
			for (const auto& field : inputFile["results"]["grid_nodal_results"])
			{
				if (field == "none")
				{
					fields.push_back("none");
					fields.push_back("id");
					return fields;
				}
			}
		}

		// check for all fields
		if (inputFile.contains("results") &&
			inputFile["results"].contains("grid_nodal_results") &&
			inputFile["results"]["grid_nodal_results"].is_array())
		{
			for (const auto& field : inputFile["results"]["grid_nodal_results"])
			{
				if (field == "all")
				{
					fields.push_back("all");
					return fields;
				}
			}
		}

		// get all results fields
		json::iterator it;
		for (it = inputFile["results"]["grid_nodal_results"].begin(); it != inputFile["results"]["grid_nodal_results"].end(); it++)
		{
			if ((*it).is_string()) {
				fields.push_back(*it);
			}
		}

		if (fields.empty()) {
			throw (0);
		}

		return fields;
	}
	catch (...)
	{
		Logger::error("Bad grid field results definition.");
		return {};
	}
}

bool Input::getKeepPreviousResults(){

		if (inputFile.contains("results") &&
			inputFile["results"].contains("keep_previous") &&
			inputFile["results"]["keep_previous"].is_boolean())
		{
			return inputFile["results"]["keep_previous"];
		}
		return false;
}

vector<string> Input::getResultFields()
{
	try
	{
		vector<string> fields;
		
		// verify if results are defined
		if ((!inputFile.contains("results") || inputFile["results"].is_null()) || 
			(!inputFile["results"].contains("material_point_results") || inputFile["results"]["material_point_results"].is_null()))
		{
			fields.push_back("id");
			fields.push_back("displacement");
			Logger::warning("assuming default results fields");
			return fields;
		}

		// check for none field
		if (inputFile.contains("results") &&
			inputFile["results"].contains("material_point_results") &&
			inputFile["results"]["material_point_results"].is_array())
		{
			for (const auto& field : inputFile["results"]["material_point_results"])
			{
				if (field == "none")
				{
					fields.push_back("none");
					return fields;
				}
			}
		}

		// check for all field
		if (inputFile.contains("results") &&
			inputFile["results"].contains("material_point_results")  &&
			inputFile["results"]["material_point_results"].is_array())
		{
			for (const auto& field : inputFile["results"]["material_point_results"])
			{
				if (field == "all")
				{
					fields.push_back("all");
					return fields;
				}
			}
		}

		// get needed results fields
		json::iterator it;
		for (it = inputFile["results"]["material_point_results"].begin(); it != inputFile["results"]["material_point_results"].end(); it++) {

			if ((*it).is_string()) {
				fields.push_back(*it);
			}
		}

		if (fields.empty()){
			throw (0);
		}

		return fields;
	}
	catch(...)
	{
		Logger::error("Bad field results definition.");
		return {};
	}
}

ModelSetup::DampingType Input::getDampingType() {

	try
	{
		if (inputFile["damping"].is_null()){
			return ModelSetup::DampingType::UNDAMPED;
		}

		if (inputFile["damping"]["type"].is_null()){
			throw(0);
		}
		
		if(inputFile["damping"]["type"]=="local"){
			return ModelSetup::DampingType::LOCAL;
		}

		if(inputFile["damping"]["type"]=="kinetic"){
			return ModelSetup::DampingType::KINETIC_DYNAMIC_RELAXATION;
		}

		if(inputFile["damping"]["type"]=="none"){
			return ModelSetup::DampingType::UNDAMPED;
		}

		throw(0);
	}
	catch(...)
	{
		Logger::error("Bad damping keyword definition.");
		return ModelSetup::DampingType::UNDAMPED;
	}
}

double Input::getDampingValue() {

	try
	{
		if (inputFile["damping"].is_null()){
			return 0.0;
		}

		if (inputFile["damping"]["type"].is_string())
		{
			// LEGACY (value)
			if (inputFile["damping"]["type"]=="local" && inputFile["damping"]["value"].is_number())
			{
				return inputFile["damping"]["value"];
			}

			if (inputFile["damping"]["type"]=="local" && inputFile["damping"]["alpha"].is_number())
			{
				return inputFile["damping"]["alpha"];
			}
				
			Logger::warning("Assuming alpha=0 (undaped)");
			return 0.0;
		}

		throw (0);
	}
	catch(...)
	{
		Logger::error("Bad damping value definition.");
		return 0.0;
	}
}

static void setRestriction(size_t index,vector<Boundary::BoundaryType>& restrictions, string resPlane ) {

	if (resPlane=="fixed")
	{
		restrictions.at(index)=Boundary::BoundaryType::FIXED;
	}
	else if (resPlane=="free")
	{
		restrictions.at(index)=Boundary::BoundaryType::FREE;
	}
	else if (resPlane=="sliding")
	{
		restrictions.at(index)=Boundary::BoundaryType::SLIDING;
	}
	else
	{
		throw(0);
	}
}

vector<Boundary::BoundaryType> Input::getMeshBoundaryConditions() {

	try{
		// initialize the vector as sliding restriction
		vector<Boundary::BoundaryType> restrictions(6,Boundary::BoundaryType::SLIDING);

		// if not defined set all sliding boundaries
		if(inputFile["mesh"]["boundary_conditions"].is_null()) {
			return 	restrictions;
		}

		// Planes X0, Y0 and Z0
		setRestriction(0,restrictions,inputFile["mesh"]["boundary_conditions"]["plane_X0"]);
		setRestriction(1,restrictions,inputFile["mesh"]["boundary_conditions"]["plane_Y0"]);
		setRestriction(2,restrictions,inputFile["mesh"]["boundary_conditions"]["plane_Z0"]);

		// Planes Xn, Yn and Zn
		setRestriction(3,restrictions,inputFile["mesh"]["boundary_conditions"]["plane_Xn"]);
		setRestriction(4,restrictions,inputFile["mesh"]["boundary_conditions"]["plane_Yn"]);
		setRestriction(5,restrictions,inputFile["mesh"]["boundary_conditions"]["plane_Zn"]);

		return restrictions;
	}
	catch (...) {
		Logger::error("Bad boundary conditions definition.");
		return {};
	}
}

vector<Boundary::BoundaryType> Input::getMeshBoundaryConditionsFluid() {

	try{
		// initialize the vector as sliding restriction
		vector<Boundary::BoundaryType> restrictions(6,Boundary::BoundaryType::SLIDING);

		// if not defined set all sliding boundaries
		if(inputFile["mesh"]["boundary_conditions_fluid"].is_null()) {
			return 	restrictions;
		}

		// Planes X0, Y0 and Z0
		setRestriction(0,restrictions,inputFile["mesh"]["boundary_conditions_fluid"]["plane_X0"]);
		setRestriction(1,restrictions,inputFile["mesh"]["boundary_conditions_fluid"]["plane_Y0"]);
		setRestriction(2,restrictions,inputFile["mesh"]["boundary_conditions_fluid"]["plane_Z0"]);

		// Planes Xn, Yn and Zn
		setRestriction(3,restrictions,inputFile["mesh"]["boundary_conditions_fluid"]["plane_Xn"]);
		setRestriction(4,restrictions,inputFile["mesh"]["boundary_conditions_fluid"]["plane_Yn"]);
		setRestriction(5,restrictions,inputFile["mesh"]["boundary_conditions_fluid"]["plane_Zn"]);

		return restrictions;
	}
	catch (...) {
		Logger::error("Bad fluid boundary conditions definition.");
		return {};
	}
}

void Input::setNumThreadsOverride(unsigned nThreads) {
	cliNumThreadsOverride = nThreads;
}

unsigned Input::getNumThreadsOverride() {
	return cliNumThreadsOverride;
}

std::string Input::getNumThreadsSource() {
	return numThreadsSource;
}

unsigned Input::getNumThreads() {

	try
	{
		// 1. Explicit command-line override (--threads N / -t N)
		if (cliNumThreadsOverride > 0) {
			numThreadsSource = "CLI";
			return cliNumThreadsOverride;
		}

		// 2. Standard OpenMP terminal environment variable (OMP_NUM_THREADS)
		if (const char* ompEnv = std::getenv("OMP_NUM_THREADS")) {
			const char* trimmed = skipLeadingWhitespace(ompEnv);
			if (*trimmed != '\0') {
				unsigned envThreads = 0;
				if (parsePositiveThreadCount(trimmed, envThreads, /*allowCommaList=*/true)) {
					numThreadsSource = "OMP_NUM_THREADS";
					return envThreads;
				}
				Logger::warning("Invalid OMP_NUM_THREADS value '" + std::string(ompEnv) + "'; ignoring.");
			}
		}

		// 3. Legacy input JSON "n_threads" field
		if (inputFile.is_object() && inputFile.contains("n_threads") && !inputFile["n_threads"].is_null()) {
			const json& nt = inputFile["n_threads"];
			if (nt.is_number_integer()) {
				const long long val = nt.get<long long>();
				if (val > 0 && val <= static_cast<long long>(std::numeric_limits<unsigned>::max())) {
					numThreadsSource = "input JSON";
					return static_cast<unsigned>(val);
				}
				if (val < 0) {
					Logger::warning("Invalid negative 'n_threads' in input file (" + std::to_string(val) + "); using default.");
				}
			}
			else if (nt.is_number()) {
				const double val = nt.get<double>();
				if (val > 0.0 && std::floor(val) == val &&
				    val <= static_cast<double>(std::numeric_limits<unsigned>::max())) {
					numThreadsSource = "input JSON";
					return static_cast<unsigned>(val);
				}
				Logger::warning("Invalid 'n_threads' in input file; expected a positive integer.");
			}
		}

		// 4. Slurm allocation fallback (e.g. Santos Dumont #SBATCH --cpus-per-task)
		if (const char* slurmEnv = std::getenv("SLURM_CPUS_PER_TASK")) {
			const char* trimmed = skipLeadingWhitespace(slurmEnv);
			if (*trimmed != '\0') {
				unsigned slurmThreads = 0;
				if (parsePositiveThreadCount(trimmed, slurmThreads, /*allowCommaList=*/false)) {
					numThreadsSource = "SLURM_CPUS_PER_TASK";
					return slurmThreads;
				}
				Logger::warning("Invalid SLURM_CPUS_PER_TASK value '" + std::string(slurmEnv) + "'; ignoring.");
			}
		}

		// 5. OpenMP runtime default
		#ifdef _OPENMP
		const int maxThreads = omp_get_max_threads();
		numThreadsSource = "OpenMP default";
		return (maxThreads > 0) ? static_cast<unsigned>(maxThreads) : 1u;
		#else
		numThreadsSource = "single-threaded";
		return 1u;
		#endif
	}
	catch(...)
	{
		Logger::error("Bad number of threads definition.");
		return 0;
	}
}

unsigned Input::getNumberPhases(){

	try
	{
		string keyword = "n_phases";

		// default simulations is one phase
		if(inputFile[keyword].is_null()) { return 1; }

		// define the number of phases by an input
		if(inputFile[keyword].is_number()) {
			
			unsigned nPhases = inputFile[keyword];

			if (nPhases>0 && nPhases<=2){

				return nPhases; 	
			}
			else{

				throw(nPhases);
			}
		}

		throw(keyword);
	}

	catch(std::string& keyword)
	{
		Logger::error("Bad keyword: '" + std::string(keyword) + "'");
		return 0;
	}

	catch(unsigned nPhases)
	{
		(void)nPhases;
		Logger::error("Bad number of phases (must be 1 or 2).");
		return 0;
	}
}

NodalPointLoadData Input::readNodalPointLoads( ) {

    Loads::NodalPointLoadData nodalPointLoads;

    if (inputFile.contains("nodal_point_load")) {

        for (const auto& item : inputFile["nodal_point_load"]) {

            if (item.size() == 2 && item[0].is_array() && item[1].is_array() && 
                item[0].size() == 3 && item[1].size() == 3) {

				Vector3d point, load;
				int id;

                for (size_t i = 0; i < 3; ++i)
				{
                    point[i] = item[0][i];
                    load[i] = item[1][i];
					id = -1; // this must be configured with the mesh
                }

				nodalPointLoads.points.push_back(point);
				nodalPointLoads.loads.push_back(load);
				nodalPointLoads.nodal_ids.push_back(id);

            } else {
                Logger::error("Invalid nodal point load definition.");
				return {};

            }
        }
    }
    return nodalPointLoads;
}

vector<Loads::LoadDistributedBox> Input::getLoadDistributedBox() {

	try{
		vector<Loads::LoadDistributedBox> load_box_distributed;

		string key = "load_distributed_box";

		if (!inputFile[key].is_null()){
		
			json::iterator it;
			for(it = inputFile[key].begin(); it!=inputFile[key].end();it++) {

				Loads::LoadDistributedBox iload;

				Vector3d p1(0,0,0), p2(0,0,0), load(0,0,0); 
				
				if ((*it)["point_p1"].is_array()) { 
					p1.x() = ((*it)["point_p1"])[0]; 
					p1.y() = ((*it)["point_p1"])[1]; 
					p1.z() = ((*it)["point_p1"])[2];

					iload.pointP1 = p1;
				}

				if ((*it)["point_p2"].is_array()) { 
					p2.x() = ((*it)["point_p2"])[0]; 
					p2.y() = ((*it)["point_p2"])[1]; 
					p2.z() = ((*it)["point_p2"])[2]; 

					iload.pointP2 = p2;
				}

				if ((*it)["load"].is_array()) { 
					load.x() = ((*it)["load"])[0]; 
					load.y() = ((*it)["load"])[1]; 
					load.z() = ((*it)["load"])[2]; 

					iload.load = load;
				}

				load_box_distributed.push_back(iload);
			}
		}

		return load_box_distributed;
	}
	catch(...)
	{
		Logger::error("Bad load box definition.");
		return {};
	}
}

vector<Loads::PressureBox> Input::getPrescribedPressureBox() {

	try{
		vector<Loads::PressureBox> pressure_box_list;

		string key = "prescribed_pressure_box";

		if (!inputFile[key].is_null()){
		
			json::iterator it;
			for(it = inputFile[key].begin(); it!=inputFile[key].end();it++) {

				Loads::PressureBox ipressure_box;

				Vector3d p1(0,0,0), p2(0,0,0);

				double pressure(0); 
				
				if ((*it)["point_p1"].is_array()) { 
					p1.x() = ((*it)["point_p1"])[0]; 
					p1.y() = ((*it)["point_p1"])[1]; 
					p1.z() = ((*it)["point_p1"])[2];

					ipressure_box.pointP1 = p1;
				}

				if ((*it)["point_p2"].is_array()) { 
					p2.x() = ((*it)["point_p2"])[0]; 
					p2.y() = ((*it)["point_p2"])[1]; 
					p2.z() = ((*it)["point_p2"])[2]; 

					ipressure_box.pointP2 = p2;
				}

				if ((*it)["pressure"].is_number()) { 
					pressure = ((*it)["pressure"]); 

					ipressure_box.pressure = pressure;
				}

				pressure_box_list.push_back(ipressure_box);
			}
		}

		return pressure_box_list;
	}
	catch(...)
	{
		Logger::error("Bad prescribed pressure definition.");
		return {};
	}
}

vector<Loads::PressureBox> Input::getInitialPressureBox() {

	try{
		vector<Loads::PressureBox> pressure_box_list;

		string key = "initial_pressure_box";

		if (!inputFile[key].is_null()){
		
			json::iterator it;
			for(it = inputFile[key].begin(); it!=inputFile[key].end();it++) {

				Loads::PressureBox ipressure_box;

				Vector3d p1(0,0,0), p2(0,0,0);

				double pressure(0); 
				
				if ((*it)["point_p1"].is_array()) { 
					p1.x() = ((*it)["point_p1"])[0]; 
					p1.y() = ((*it)["point_p1"])[1]; 
					p1.z() = ((*it)["point_p1"])[2];

					ipressure_box.pointP1 = p1;
				}

				if ((*it)["point_p2"].is_array()) { 
					p2.x() = ((*it)["point_p2"])[0]; 
					p2.y() = ((*it)["point_p2"])[1]; 
					p2.z() = ((*it)["point_p2"])[2]; 

					ipressure_box.pointP2 = p2;
				}

				if ((*it)["pressure"].is_number()) { 
					pressure = ((*it)["pressure"]); 

					ipressure_box.pressure = pressure;
				}

				pressure_box_list.push_back(ipressure_box);
			}
		}

		return pressure_box_list;
	}
	catch(...)
	{
		Logger::error("Bad initial pressure box definition.");
		return {};
	}
}

vector<Loads::PressureMaterial> Input::getInitialPressureMaterial() {

	try{
		vector<Loads::PressureMaterial> pressure_material_list;

		string key = "initial_pressure_material";

		if (inputFile.is_object() && inputFile.contains(key) && !inputFile[key].is_null()) {

			auto toLower = [](std::string s) {
				std::transform(s.begin(), s.end(), s.begin(),
				               [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
				return s;
			};

			for (auto it = inputFile[key].begin(); it != inputFile[key].end(); ++it) {

				const json& entry = *it;
				if (!entry.is_object()) {
					Logger::error("Each entry in 'initial_pressure_material' must be a JSON object.");
					continue;
				}

				Loads::PressureMaterial pm;

				if (entry.contains("material_id") && entry["material_id"].is_number_integer()) {
					pm.materialId = entry["material_id"].get<int>();
				} else {
					Logger::error("Missing or invalid integer 'material_id' in 'initial_pressure_material'.");
					continue;
				}

				if (entry.contains("phreatic_surface") && !entry["phreatic_surface"].is_null()) {
					const json& surfJson = entry["phreatic_surface"];
					if (!surfJson.is_object()) {
						Logger::error("'phreatic_surface' must be a JSON object.");
						continue;
					}

					pm.usePhreaticSurface = true;
					pm.fluidDensity = get_number<double>(entry, "fluid_density", -1.0);
					pm.gravity = get_number<double>(entry, "gravity", -1.0);

					std::string surfType = toLower(get_string(surfJson, "type", ""));
					Loads::PhreaticSurface& surf = pm.phreaticSurface;

					if (surfType == "plane") {
						surf.type = Loads::PhreaticSurfaceType::PLANE;
						if (surfJson.contains("point") && surfJson["point"].is_array() && surfJson["point"].size() == 3) {
							surf.referencePoint = Vector3d(
								surfJson["point"][0].get<double>(),
								surfJson["point"][1].get<double>(),
								surfJson["point"][2].get<double>());
						} else if (surfJson.contains("z0") && surfJson["z0"].is_number()) {
							surf.referencePoint = Vector3d(0.0, 0.0, surfJson["z0"].get<double>());
						}
						surf.slopeX = get_number<double>(surfJson, "slope_x", 0.0);
						surf.slopeY = get_number<double>(surfJson, "slope_y", 0.0);
					}
					else if (surfType == "quadratic" || surfType == "parabolic") {
						surf.type = Loads::PhreaticSurfaceType::QUADRATIC;
						if (surfJson.contains("coefficients") && surfJson["coefficients"].is_array()) {
							const auto& c = surfJson["coefficients"];
							if (c.size() != 6) {
								Logger::error("Quadratic phreatic surface 'coefficients' must contain exactly 6 numbers [c0, cx, cy, cxx, cxy, cyy].");
								continue;
							}
							for (size_t k = 0; k < 6; ++k) {
								surf.quadraticCoeffs[k] = c[k].get<double>();
							}
						}
					}
					else if (surfType == "rbf" || surfType == "tps" || surfType == "thin_plate_spline") {
						surf.type = Loads::PhreaticSurfaceType::RBF;
						surf.smoothing = get_number<double>(surfJson, "smoothing", 0.0);
					}
					else {
						Logger::error("Unknown 'phreatic_surface.type': '" + surfType +
						              "'. Supported types: 'plane', 'quadratic' ('parabolic'), 'rbf' ('tps'/'thin_plate_spline').");
						continue;
					}

					if (surfJson.contains("points") && surfJson["points"].is_array()) {
						for (const auto& pt : surfJson["points"]) {
							if (!pt.is_array() || pt.size() != 3) {
								Logger::error("Each entry in 'phreatic_surface.points' must be a 3-element array [x, y, z].");
								return {};
							}
							surf.controlPoints.emplace_back(
								pt[0].get<double>(),
								pt[1].get<double>(),
								pt[2].get<double>());
						}
					}

					if (!Loads::fitPhreaticSurface(surf)) {
						Logger::error("Invalid 'phreatic_surface' configuration for material_id " + std::to_string(pm.materialId) + ".");
						continue;
					}
				}
				else if (entry.contains("pressure") && entry["pressure"].is_number()) {
					pm.pressure = entry["pressure"].get<double>();
				}

				pressure_material_list.push_back(pm);
			}
		}

		return pressure_material_list;
	}
	catch(...)
	{
		Logger::error("Bad initial pressure by material definition.");
		return {};
	}
}

vector<Loads::PressureBoundaryForceBox> Input::getPressureBoundaryForceBox() {

	try {
		vector<Loads::PressureBoundaryForceBox> pressure_box_list;

		string key = "pressure_force_box";

		if (!inputFile[key].is_null()) {

			json::iterator it;
			for (it = inputFile[key].begin(); it != inputFile[key].end(); it++) {

				Loads::PressureBoundaryForceBox ipressure_box;

				Vector3d p1(0, 0, 0), p2(0, 0, 0), force(0, 0, 0);

				if ((*it)["point_p1"].is_array()) {
					p1.x() = ((*it)["point_p1"])[0];
					p1.y() = ((*it)["point_p1"])[1];
					p1.z() = ((*it)["point_p1"])[2];

					ipressure_box.pointP1 = p1;
				}

				if ((*it)["point_p2"].is_array()) {
					p2.x() = ((*it)["point_p2"])[0];
					p2.y() = ((*it)["point_p2"])[1];
					p2.z() = ((*it)["point_p2"])[2];

					ipressure_box.pointP2 = p2;
				}

				if ((*it)["pressure_force"].is_array()) {
					force.x() = ((*it)["pressure_force"])[0];
					force.y() = ((*it)["pressure_force"])[1];
					force.z() = ((*it)["pressure_force"])[2];

					ipressure_box.pressureForce = force;
				}

				pressure_box_list.push_back(ipressure_box);
			}
		}

		return pressure_box_list;
	}
	catch (...)
	{
		Logger::error("Bad pressure force box definition.");
		return {};
	}
};

double Input::getDistanceThreshold(){

	try
	{
		if (!inputFile.is_object() || !inputFile.contains("terrain_contact") || inputFile["terrain_contact"].is_null()){

			return 0.0;
		}

		const json& tc = inputFile["terrain_contact"];
		const bool hasFactor = tc.contains("distance_threshold_factor") && !tc["distance_threshold_factor"].is_null();
		const bool hasLegacy = tc.contains("distance_threshold") && !tc["distance_threshold"].is_null();

		if (hasFactor)
		{
			if (!tc["distance_threshold_factor"].is_number())
			{
				throw(0);
			}
			if (hasLegacy)
			{
				Logger::warning("Both 'distance_threshold_factor' and legacy 'distance_threshold' are defined in 'terrain_contact'; using 'distance_threshold_factor'.");
			}
			return tc["distance_threshold_factor"].get<double>();
		}

		if (hasLegacy)
		{
			if (!tc["distance_threshold"].is_number())
			{
				throw(0);
			}
			return tc["distance_threshold"].get<double>();
		}

		return 0.0;
	}
	catch(...)
	{
		Logger::error("Bad distance threshold factor definition.");
		return 0.0;
	}
}

bool Input::getContactActive() 
{
	try
	{
		if (inputFile.contains("material_contact") && inputFile["material_contact"].is_object()) {
			return get_boolean(inputFile["material_contact"], "active", false);
		}

		if (inputFile.contains("contact_manager") && !inputFile["contact_manager"].is_null()) {
			Logger::warning("Deprecated contact key 'contact_manager'; use 'material_contact' instead");
			return get_boolean(inputFile["contact_manager"], "active", false);
		}

		return false;
	}
	catch (...)
	{
		Logger::error("Bad contact keyword");
		return false;
	}
}

double Input::getFrictionCoefficient() {

	try
	{
		if (inputFile["terrain_contact"].is_null()){

			return 0.0;
		}

		if (inputFile["terrain_contact"]["friction"].is_null()){

			return 0.0;
		}

		if (inputFile["terrain_contact"]["friction"].is_number())
		{
			return inputFile["terrain_contact"]["friction"];
		}

		throw(0);
	}
	catch(...)
	{
		Logger::error("Bad friction coefficient definition.");
		return 0.0;
	}
}

double Input::getFrictionCoefficientContact() {

	try
	{
		if (inputFile["contact"].is_null()) {

			return 0.0;
		}

		if (inputFile["contact"]["friction"].is_null()) {

			return 0.0;
		}

		if (inputFile["contact"]["friction"].is_number())
		{
			return inputFile["contact"]["friction"];
		}

		throw(0);
	}
	catch (...)
	{
		Logger::error("Bad contact friction coefficient definition.");
		return 0.0;
	}
}

double Input::RealDistanceCorrectionCoefficient() {

	try
	{
		if (inputFile.contains("material_contact") && inputFile["material_contact"].contains("real_distance_lambda")) {
			if (inputFile["material_contact"]["real_distance_lambda"].is_number()) {
				return inputFile["material_contact"]["real_distance_lambda"];
			}
			throw(0);
		}

		if (inputFile.contains("contact_manager") && inputFile["contact_manager"].contains("real_distance_correction_coefficient")) {
			Logger::warning("Deprecated contact key 'contact_manager'; move 'real_distance_lambda' into 'material_contact'");
			if (inputFile["contact_manager"]["real_distance_correction_coefficient"].is_number()) {
				return inputFile["contact_manager"]["real_distance_correction_coefficient"];
			}
			throw(0);
		}

		return -1;
	}
	catch (...)
	{
		Logger::error("Bad real distance coefficient definition.");
		return 0.0;
	}
}

bool Input::getTerrainContactActive()
{
	try
	{
		if (inputFile["terrain_contact"].is_null()){

			return false;
		}

		if (inputFile["terrain_contact"]["active"].is_null()){

			return false;
		}

		if (inputFile["terrain_contact"]["active"].is_boolean())
		{
			return inputFile["terrain_contact"]["active"];
		}

		throw(0);
	}
	catch(...)
	{
		Logger::error("Bad terrain flag definition.");
		return false;
	}
}

bool Input::getPenaltyContactActive()
{
    try
    {
        if (inputFile["terrain_contact"].is_null()) { return false; }
        if (inputFile["terrain_contact"]["penalty_contact_active"].is_null()) { return false; }
        if (inputFile["terrain_contact"]["penalty_contact_active"].is_boolean()) {
            return inputFile["terrain_contact"]["penalty_contact_active"];
        }
        throw(0);
    }
    catch (...)
    {
        Logger::error("Bad penalty contact definition.");
		return false;
    }
}

double Input::getPenaltyStiffness()
{
    try
    {
        if (inputFile["terrain_contact"].is_null()) { return 0.0; }
        if (inputFile["terrain_contact"]["penalty_stiffness"].is_null()) { return 0.0; }
        if (inputFile["terrain_contact"]["penalty_stiffness"].is_number()) {
            return inputFile["terrain_contact"]["penalty_stiffness"];
        }
        throw(0);
    }
    catch (...)
    {
        Logger::error("Bad penalty stiffness definition.");
		return 0.0;
    }
}

bool Input::getTerrainContactFixed()
{
    try
    {
        if (!inputFile.is_object() || !inputFile.contains("terrain_contact") || inputFile["terrain_contact"].is_null()) {
            return false;
        }
        const json& tc = inputFile["terrain_contact"];
        if (!tc.contains("fixed") || tc["fixed"].is_null()) {
            return false;
        }
        if (tc["fixed"].is_boolean()) {
            return tc["fixed"].get<bool>();
        }
        throw(0);
    }
    catch (...)
    {
        Logger::error("Bad terrain contact 'fixed' definition.");
        return false;
    }
}

std::string Input::getSTLMeshFile()
{
	try
	{
		if (inputFile["terrain_contact"]["stl_mesh"].is_null())
		{
			throw(0);
		}

		if (inputFile["terrain_contact"]["stl_mesh"].is_string())
		{
			return inputFile["terrain_contact"]["stl_mesh"];
		}

		Logger::error("Bad STL mesh file definition.");
		return {};
	}
	catch(...)
	{
		Logger::error("Bad STL file definition.");
		return {};
	}
}

SeismicAnalysis Input::getSeismicAnalysisInfo()
{
	SeismicAnalysis info;

	try {
		// Check if "earthquake" block exists
		if (!inputFile.contains("earthquake") || inputFile["earthquake"].is_null())
			return info;

		const auto& eq = inputFile["earthquake"];

		// Check activation field
		if (eq.contains("active") && eq["active"].is_boolean()) {
			info.isActive = eq["active"];
		} else {
			// If no explicit flag, assume false (disabled)
			info.isActive = false;
			return info;
		}

		// If active, ensure file name exists
		if (!eq.contains("file") || !eq["file"].is_string()) {
			Logger::error("Bad earthquake definition.");
			return {};
		}
		info.filename = eq["file"];

		// Optional header field
		if (eq.contains("header") && eq["header"].is_boolean()) {
			info.hasHeader = eq["header"];
		}

		return info;
	}
	catch (...) {
		Logger::error("Bad earthquake definition.");
		return {};
	}
}

SeismicData Input::readSeismicData(const std::string& filename, bool hasHeader = false) {
	
	SeismicData data;
	
	std::ifstream file(filename);
	
	if (!file.is_open()) {
		std::ostringstream oss;
		oss << "Bad seismic data definition: " << filename << std::endl;
		Logger::error(oss.str());
		return {};
	}

	std::string line;
	// ignore headers if we have ones
	if (hasHeader && std::getline(file, line)) {
		// headers manipulations if needed
	}

    while (std::getline(file, line)) {
        if (line.empty()) continue;

        // replace commas and tabs with spaces
        std::replace(line.begin(), line.end(), ',', ' ');
        std::replace(line.begin(), line.end(), '\t', ' ');
		std::replace(line.begin(), line.end(), ';', ' ');

        // use istringstream to parse the line with spaces
        std::istringstream ss(line);
        double t, ax, ay, az;

		// if the line does not have almost 4 values, skip it
        if (!(ss >> t >> ax >> ay >> az)) continue;

        data.time.push_back(t);
        data.acceleration.push_back(Eigen::Vector3d(ax, ay, az));
    }

    file.close();
    return data;
}

bool Input::getHydroMechCouplingEnabled() {
	if (inputFile.contains("hydro_mechanical_coupling") &&
		inputFile["hydro_mechanical_coupling"].contains("enabled") &&
		inputFile["hydro_mechanical_coupling"]["enabled"].is_boolean())
		return inputFile["hydro_mechanical_coupling"]["enabled"];
	return false;
}

bool Input::getHydroMechCouplingOneWay() {
	if (inputFile.contains("hydro_mechanical_coupling") &&
		inputFile["hydro_mechanical_coupling"].contains("type") &&
		inputFile["hydro_mechanical_coupling"]["type"].is_string())
		return inputFile["hydro_mechanical_coupling"]["type"] == "one_way";
	return false;
}

std::string Input::getPorePressureFilename() {
	if (inputFile.contains("hydro_mechanical_coupling") &&
		inputFile["hydro_mechanical_coupling"].contains("pore_pressure_field") &&
		inputFile["hydro_mechanical_coupling"]["pore_pressure_field"].is_string())
		return inputFile["hydro_mechanical_coupling"]["pore_pressure_field"];
	return "";
}

void Input::getPrescribedVelocity(vector<Body*>& bodies, vector<Loads::PrescribedVelocity>& prescribedVelocities){

	prescribedVelocities.clear();

    const auto& input = Input::getJson();
    if (!input.contains("prescribed_velocity")) return;
    if (ModelSetup::getTwoPhaseActive()) {
        Logger::warning("prescribed_velocity currently supports single-phase USL/MUSL only; conditions ignored");
        return;
    }
    const auto& entries = input.at("prescribed_velocity");
    if (!entries.is_array()) {
        Logger::warning("prescribed_velocity must be an array; conditions ignored");
        return;
    }
    for (size_t index = 0; index < entries.size(); ++index) {
        try {
            const auto& entry = entries[index];
            PrescribedVelocity condition;
            bool validVelocity = entry.is_object() && entry.contains("velocity") &&
                                 entry["velocity"].is_array() && entry["velocity"].size() == 3;
            bool any = false;
            if (validVelocity) {
                for (const auto& component : entry["velocity"]) {
                    if (component.is_number()) any = true;
                    if (!component.is_null() &&
                        (!component.is_number() || !std::isfinite(component.get<double>()))) {
                        validVelocity = false;
                        break;
                    }
                }
            }
            if (!validVelocity || !any) {
                Logger::warning("prescribed_velocity: 'velocity' must be an array [vx, vy, vz] with exactly three entries. "
                                      "Each entry must be a finite number or null to leave that direction unconstrained; "
                                      "At least one entry must be a number; for example, [0.01, null, 0.0].");
                throw(0);
            }
            if (entry.contains("body_id") &&
                (!entry["body_id"].is_number_integer() ||
                 entry["body_id"].get<double>() < std::numeric_limits<int>::min() ||
                 entry["body_id"].get<double>() > std::numeric_limits<int>::max())) {
                Logger::warning("Invalid body_id (expected an integer)");
                throw(0);
            }
            const auto& velocity = entry.at("velocity");
            for (int axis = 0; axis < 3; ++axis) {
                if (velocity[axis].is_null()) continue;
                condition.constrained[axis] = true;
                condition.velocity[axis] = velocity[axis].get<double>();
            }
            const bool box = entry.contains("point_p1") || entry.contains("point_p2");
            if (!box && !entry.contains("body_id")) {
                Logger::warning("prescribed_velocity: select particles using 'body_id', a box ('point_p1' and 'point_p2'), or both");
                throw(0);
            }
            Vector3d p1 = Vector3d::Zero(), p2 = Vector3d::Zero();
            if (box) {
                bool validBox = entry.contains("point_p1") && entry.contains("point_p2") &&
                                entry["point_p1"].is_array() && entry["point_p1"].size() == 3 &&
                                entry["point_p2"].is_array() && entry["point_p2"].size() == 3;
                if (validBox) {
                    for (int axis = 0; axis < 3; ++axis) {
                        if (!entry["point_p1"][axis].is_number() || !entry["point_p2"][axis].is_number()) {
                            validBox = false;
                            break;
                        }
                        p1[axis] = entry["point_p1"][axis].get<double>();
                        p2[axis] = entry["point_p2"][axis].get<double>();
                        if (!std::isfinite(p1[axis]) || !std::isfinite(p2[axis]) || p1[axis] > p2[axis]) {
                            validBox = false;
                            break;
                        }
                    }
                }
                if (!validBox) {
                    Logger::warning("prescribed_velocity: a box requires 'point_p1' and 'point_p2', each with three finite numeric coordinates [x, y, z]. "
                                          "Each coordinate of point_p1 must be less than or equal to the corresponding coordinate of point_p2.");
                    throw(0);
                }
            }
            for (auto* body : bodies) {
                if (entry.contains("body_id") && body->getId() != entry["body_id"].get<int>()) continue;
                for (auto* p : *body->getParticles()) {
                    const auto& x = p->getInitialPosition();
                    if (box && ((x.array() < p1.array()).any() || (x.array() > p2.array()).any())) continue;
                    for (const auto& previous : prescribedVelocities) {
                        if (std::find(previous.particles.begin(), previous.particles.end(), p) == previous.particles.end()) continue;
                        for (int axis = 0; axis < 3; ++axis)
                            if (previous.constrained[axis] && condition.constrained[axis] &&
                                previous.velocity[axis] != condition.velocity[axis]) {
                                Logger::warning("Conflicting prescribed velocities on a particle");
                                throw(0);
                            }
                    }
                    condition.particles.push_back(p);
                }
            }
            if (condition.particles.empty()) {
                Logger::warning("prescribed_velocity selects no particles");
                throw(0);
            }
            // Validate the whole condition before changing any particle velocity.
            prescribedVelocities.push_back(condition);
            for (auto* p : condition.particles) {
                auto value = p->getVelocity();
                for (int axis = 0; axis < 3; ++axis)
                    if (condition.constrained[axis]) value[axis] = condition.velocity[axis];
                p->setVelocity(value);
            }
        }
        catch (...)
        {
            Logger::warning("prescribed_velocity condition " + std::to_string(index + 1) +
                                  ": invalid definition");
            throw;
        }
    }
}

ModelSetup::HydroMechanicalCouplingType Input::getHydroMechanicalCouplingType() {

    ModelSetup::HydroMechanicalCouplingType couplingType = ModelSetup::HydroMechanicalCouplingType::NONE;
    bool twoPhaseActive = false;
    double projFactor = 0.0;

    // Unified block hydro_mechanical_coupling
    if (inputFile.contains("hydro_mechanical_coupling") && inputFile["hydro_mechanical_coupling"].is_object()) {
        const auto& hmc = inputFile["hydro_mechanical_coupling"];

        // Optional "enabled" flag (defaults to true if "type" is explicitly provided)
        bool enabled = true;
        if (hmc.contains("enabled")) {
            if (!hmc["enabled"].is_boolean()) {
                Logger::error("Bad keyword in 'hydro_mechanical_coupling': 'enabled' must be a boolean.");
                ModelSetup::setTwoPhaseActive(false);
                ModelSetup::setPressureProjectionFactor(0.0);
                return ModelSetup::HydroMechanicalCouplingType::NONE;
            }
            enabled = hmc["enabled"].get<bool>();
        }

        if (!enabled) {
            ModelSetup::setTwoPhaseActive(false);
            ModelSetup::setPressureProjectionFactor(0.0);
            return ModelSetup::HydroMechanicalCouplingType::NONE;
        }

        if (!hmc.contains("type") || !hmc["type"].is_string()) {
            Logger::error("Bad keyword in 'hydro_mechanical_coupling': missing or invalid 'type' (expected 'one_way', 'full_explicit', or 'semi_implicit').");
            ModelSetup::setTwoPhaseActive(false);
            ModelSetup::setPressureProjectionFactor(0.0);
            return ModelSetup::HydroMechanicalCouplingType::NONE;
        }

        const std::string typeStr = hmc["type"].get<std::string>();

        if (typeStr == "none") {
            couplingType = ModelSetup::HydroMechanicalCouplingType::NONE;
            twoPhaseActive = false;
        }
        else if (typeStr == "one_way") {
            couplingType = ModelSetup::HydroMechanicalCouplingType::ONE_WAY;
            twoPhaseActive = false;
        }
        else if (typeStr == "full_explicit") {
            couplingType = ModelSetup::HydroMechanicalCouplingType::FULL_EXPLICIT;
            twoPhaseActive = true;
        }
        else if (typeStr == "semi_implicit") {
            couplingType = ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT;
            twoPhaseActive = true;
        }
        else {
            Logger::error("Invalid hydro-mechanical coupling type: '" + typeStr + "'.");
            ModelSetup::setTwoPhaseActive(false);
            ModelSetup::setPressureProjectionFactor(0.0);
            return ModelSetup::HydroMechanicalCouplingType::NONE;
        }

        if (hmc.contains("pressure_projection_factor")) {
            if (!hmc["pressure_projection_factor"].is_number()) {
                Logger::error("Invalid 'pressure_projection_factor': must be a number within [0.0, 1.0].");
            }
            else {
                projFactor = hmc["pressure_projection_factor"].get<double>();
                if (projFactor < 0.0 || projFactor > 1.0) {
                    Logger::error("Invalid 'pressure_projection_factor': must be within [0.0, 1.0].");
                    projFactor = 0.0;
                }
                else if (projFactor > 0.0 && !twoPhaseActive) {
                    Logger::warning("'pressure_projection_factor' is ignored when two-phase coupling is inactive.");
                    projFactor = 0.0;
                }
            }
        }

        ModelSetup::setTwoPhaseActive(twoPhaseActive);
        ModelSetup::setPressureProjectionFactor(projFactor);
        return couplingType;
    }

    // Legacy fallback: "n_phases"
    if (inputFile.contains("n_phases") && inputFile["n_phases"].is_number_integer()) {
        const int nPhases = inputFile["n_phases"].get<int>();
        if (nPhases == 2) {
            Logger::warning("Deprecated keyword 'n_phases: 2'; use '\"hydro_mechanical_coupling\": {\"enabled\": true, \"type\": \"full_explicit\"}' instead.");
            ModelSetup::setTwoPhaseActive(true);
            ModelSetup::setPressureProjectionFactor(0.0);
            return ModelSetup::HydroMechanicalCouplingType::FULL_EXPLICIT;
        }
        else if (nPhases == 1) {
            ModelSetup::setTwoPhaseActive(false);
            ModelSetup::setPressureProjectionFactor(0.0);
            return ModelSetup::HydroMechanicalCouplingType::NONE;
        }
        else {
            Logger::error("Bad number of phases (must be 1 or 2).");
        }
    }

    ModelSetup::setTwoPhaseActive(false);
    ModelSetup::setPressureProjectionFactor(0.0);
    return ModelSetup::HydroMechanicalCouplingType::NONE;
}