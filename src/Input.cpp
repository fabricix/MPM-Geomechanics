// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Input.h"
#include "Solver/SolverExplicit.h"
#include "Materials/Elastic.h"
#include "Materials/MohrCoulomb.h"
#include "Materials/Newtonian.h"
#include "Materials/CamClay.h"
#include "Materials/OriginalCamClay.h"
#include "Materials/CASM.h"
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
#include <iomanip>
#include <sstream>
#include <algorithm>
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

Input::MeshRefinement Input::getMeshRefinement() {
	MeshRefinement result;
	if (!inputFile.contains("mesh") || !inputFile["mesh"].contains("refinement")) return result;
	try {
		const auto& r = inputFile.at("mesh").at("refinement");
		if (!r.is_object() || !r.contains("level") || !r.at("level").is_number_integer() ||
			r.at("level").get<long long>() < 1 || r.at("level").get<long long>() > 30 ||
			!r.contains("same_level_layers") || !r.at("same_level_layers").is_number_integer() ||
			(r.at("same_level_layers").is_number_unsigned() ?
			 r.at("same_level_layers").get<unsigned long long>() > std::numeric_limits<unsigned>::max() :
			 r.at("same_level_layers").get<long long>() < 0 ||
			 static_cast<unsigned long long>(r.at("same_level_layers").get<long long>()) > std::numeric_limits<unsigned>::max())) {
			Logger::warning("mesh.refinement requires a level (1 to 30) and nonnegative same_level_layers"); throw 0;
		}
		result.level = r.at("level").get<unsigned>();
		result.same_level_layers = r.at("same_level_layers").get<unsigned>();
		if (r.contains("preview_only")) {
			if (!r.at("preview_only").is_boolean()) {
				Logger::warning("mesh.refinement.preview_only must be a boolean"); throw 0;
			}
			result.previewOnly = r.at("preview_only").get<bool>();
		}
		const auto& surface = r.at("surface");
		const std::string axis = surface.at("extrude_direction").get<std::string>();
		if (axis != "x" && axis != "y" && axis != "z") {
			Logger::warning("refinement surface extrude_direction must be x, y or z"); throw 0;
		}
		result.extrudeAxis = axis == "x" ? 0 : (axis == "y" ? 1 : 2);
		result.extrudeDisplacement = surface.at("extrude_displacement").get<double>();
		if (!std::isfinite(result.extrudeDisplacement) || result.extrudeDisplacement == 0.0) {
			Logger::warning("refinement surface extrude_displacement must be finite and nonzero"); throw 0;
		}
		const auto& points = surface.at("points");
		if (!points.is_array() || points.size() < 2) { Logger::warning("refinement surface needs at least two points"); throw 0; }
		for (const auto& p : points) {
			if (!p.is_array() || p.size() != 3) { Logger::warning("refinement surface points require three coordinates"); throw 0; }
			Vector3d point;
			for (int a=0; a<3; ++a) {
				if (!p.at(a).is_number()) { Logger::warning("refinement surface coordinates must be numeric"); throw 0; }
				point[a] = p.at(a).get<double>();
				if (!std::isfinite(point[a])) { Logger::warning("refinement surface coordinates must be finite"); throw 0; }
			}
			if (!result.points.empty() && point[result.extrudeAxis] != result.points.front()[result.extrudeAxis]) {
				Logger::warning("refinement surface points must lie in the same extrusion plane"); throw 0;
			}
			if (!result.points.empty() && (point - result.points.back()).norm() == 0.0) {
				Logger::warning("refinement surface contains a zero-length segment"); throw 0;
			}
			result.points.push_back(point);
		}
		if ((result.points.front() - result.points.back()).norm() == 0.0) {
			Logger::warning("refinement surface polyline must be open"); throw 0;
		}
		result.enabled = true;
	} catch (...) { Logger::warning("Error reading mesh refinement surface definition"); throw; }
	return result;
}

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

namespace {
double resolveMaterialDensity(const json& matJson, int id, bool twoPhase) {
	const bool hasLegacy = matJson.contains("density") && matJson["density"].is_number();
	const bool hasSolidAlias = matJson.contains("solid_density") && matJson["solid_density"].is_number();
	const bool hasBulkAlias = matJson.contains("bulk_density") && matJson["bulk_density"].is_number();

	const double legacyVal = hasLegacy ? matJson["density"].get<double>() : 0.0;
	const double solidVal = hasSolidAlias ? matJson["solid_density"].get<double>() : 0.0;
	const double bulkVal = hasBulkAlias ? matJson["bulk_density"].get<double>() : 0.0;

	const auto differs = [](double a, double b) {
		return std::abs(a - b) > 1.0e-9 * std::max(1.0, std::max(std::abs(a), std::abs(b)));
	};

	if (twoPhase) {
		if (hasBulkAlias) {
			Logger::warning("Material id=" + std::to_string(id) +
				" specifies 'bulk_density' in a two-phase model; ignoring it because two-phase models require solid grain density ('solid_density' or 'density').");
		}
		if (hasSolidAlias) {
			if (hasLegacy && differs(legacyVal, solidVal)) {
				Logger::warning("Material id=" + std::to_string(id) +
					" specifies both 'solid_density' and 'density' with different values; using 'solid_density'.");
			}
			return solidVal;
		}
		return legacyVal;
	}

	if (hasBulkAlias) {
		if (hasLegacy && differs(legacyVal, bulkVal)) {
			Logger::warning("Material id=" + std::to_string(id) +
				" specifies both 'bulk_density' and 'density' with different values; using 'bulk_density'.");
		}
		return bulkVal;
	}
	if (hasLegacy) {
		return legacyVal;
	}
	if (hasSolidAlias) {
		Logger::warning("Material id=" + std::to_string(id) +
			" specifies 'solid_density' in a single-phase model where bulk density is expected; using its value directly without porosity scaling.");
		return solidVal;
	}
	return 0.0;
}
} // namespace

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
					const bool twoPhaseMat = ModelSetup::getTwoPhaseActive();

					// elastic material
					if ((*it)["type"] == "elastic")
					{
						// material properties
						int id=0; if ((*it)["id"].is_number()) { id = ((*it)["id"]); }
						double young=0.0; if ((*it)["young"].is_number()) { young = ((*it)["young"]); }
						double poisson=0.0; if ((*it)["poisson"].is_number()) { poisson = ((*it)["poisson"]); }
						double density = resolveMaterialDensity(*it, id, twoPhaseMat);
						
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

						double density = resolveMaterialDensity(*it, id, twoPhaseMat);
						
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
						double density = resolveMaterialDensity(*it, id, twoPhaseMat);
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

					// Modified Cam-Clay or Original Cam-Clay critical-state material
					else if ((*it)["type"] == "cam-clay" || (*it)["type"] == "modified-cam-clay" || (*it)["type"] == "mcc" ||
					         (*it)["type"] == "original-cam-clay" || (*it)["type"] == "occ")
					{
						const std::string matType = (*it)["type"].get<std::string>();
						int id = 0; if ((*it)["id"].is_number()) { id = (*it)["id"]; }
						double density = resolveMaterialDensity(*it, id, twoPhaseMat);
						double poisson = get_number(*it, "poisson", 0.3);
						double lambda = get_number(*it, "lambda", 0.0);
						double kappa = get_number(*it, "kappa", 0.0);

						double Mc = get_number(*it, "Mc", -1.0);
						if (Mc < 0.0) { Mc = get_number(*it, "mc", -1.0); }
						if (Mc < 0.0) { Mc = get_number(*it, "M", 0.0); }

						double Me = get_number(*it, "Me", -1.0);
						if (Me < 0.0) { Me = get_number(*it, "me", Mc); }

						double nu0 = get_number(*it, "nu0", -1.0);
						if (nu0 < 0.0) { nu0 = get_number(*it, "specific_volume", -1.0); }
						if (nu0 < 0.0 && (*it).contains("e0") && (*it)["e0"].is_number()) {
							nu0 = 1.0 + (*it)["e0"].get<double>();
						}

						double p0 = get_number(*it, "p0", -1.0);
						if (p0 < 0.0) { p0 = get_number(*it, "initial_p0", -1.0); }
						if (p0 < 0.0) { p0 = get_number(*it, "preconsolidation_pressure", 0.0); }

						if (matType == "original-cam-clay" || matType == "occ") {
							material = new OriginalCamClay(id, density, poisson, lambda, kappa, Mc, Me, nu0, p0);
						} else {
							material = new CamClay(id, density, poisson, lambda, kappa, Mc, Me, nu0, p0);
						}
					}

					// CASM: Clay And Sand Model (Yu, 1998)
					else if ((*it)["type"] == "casm")
					{
						int id = 0; if ((*it)["id"].is_number()) { id = (*it)["id"]; }
						double density = resolveMaterialDensity(*it, id, twoPhaseMat);

						double poisson = get_number(*it, "poisson", -1.0);
						if (poisson < 0.0) { poisson = get_number(*it, "mu", 0.3); }

						double lambda = get_number(*it, "lambda", 0.0);
						double kappa = get_number(*it, "kappa", 0.0);

						double Mc = get_number(*it, "Mc", -1.0);
						if (Mc < 0.0) { Mc = get_number(*it, "mc", -1.0); }
						if (Mc < 0.0) { Mc = get_number(*it, "M", 0.0); }

						double Me = get_number(*it, "Me", -1.0);
						if (Me < 0.0) { Me = get_number(*it, "me", Mc); }

						double nu0 = get_number(*it, "nu0", -1.0);
						if (nu0 < 0.0) { nu0 = get_number(*it, "specific_volume", -1.0); }
						if (nu0 < 0.0 && (*it).contains("e0") && (*it)["e0"].is_number()) {
							nu0 = 1.0 + (*it)["e0"].get<double>();
						}

						// Spacing ratio r (or derived from reference state parameter xi_R)
						double r = get_number(*it, "r", -1.0);
						if (r < 0.0) { r = get_number(*it, "spacing_ratio", -1.0); }
						if (r < 0.0) {
							double xiR = get_number(*it, "xi_R", -1.0);
							if (xiR < 0.0) { xiR = get_number(*it, "xiR", -1.0); }
							if (xiR > 0.0 && lambda > kappa) {
								r = std::exp(xiR / (lambda - kappa));
							}
						}

						// Stress-state coefficient n
						double nExp = get_number(*it, "n", -1.0);
						if (nExp < 0.0) { nExp = get_number(*it, "stress_state_exponent", -1.0); }
						if (nExp < 0.0) { nExp = get_number(*it, "stress_state_coefficient", 2.0); }

						// Preconsolidation pressure p0 (or derived from xi0 and p_init via Yu Eq. 11)
						double p0 = get_number(*it, "p0", -1.0);
						if (p0 < 0.0) { p0 = get_number(*it, "initial_p0", -1.0); }
						if (p0 < 0.0) { p0 = get_number(*it, "preconsolidation_pressure", -1.0); }
						if (p0 < 0.0 && (*it).contains("xi0") && (*it)["xi0"].is_number() &&
						    (*it).contains("p_init") && (*it)["p_init"].is_number() && r > 1.0 && lambda > kappa) {
							p0 = CASM::preconsolidationFromStateParameter(
								(*it)["p_init"].get<double>(),
								(*it)["xi0"].get<double>(),
								lambda, kappa, r);
						}

						material = new CASM(id, density, poisson, lambda, kappa, Mc, Me, nu0, p0, r, nExp);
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

						const double rhoS = material->getDensity();
						if (porosity < 0.0 || porosity >= 1.0) {
							Logger::warning("Material id=" + std::to_string(material->getId()) +
								" has porosity outside [0, 1); check 'porosity' input.");
						}
						if (porosity > 0.0 && density_fluid > 0.0 && rhoS > 0.0 && rhoS <= density_fluid) {
							Logger::warning("Material id=" + std::to_string(material->getId()) +
								" has solid grain density rho_s <= rho_f; verify that 'density'/'solid_density' is the intrinsic grain density and not a bulk or buoyant density.");
						}
					}

					if (material!=NULL){
						// Log per-material density summary to mpm.log only (keeps terminal [Model info] clean)
						std::ostringstream oss;
						oss << std::fixed << std::setprecision(1)
							<< "Material id=" << material->getId();
						if (ModelSetup::getTwoPhaseActive()) {
							const double rhoS = material->getDensity();
							const double rhoF = material->getDensityFluid();
							const double n = material->getPorosity();
							const double rhoDry = (1.0 - n) * rhoS;
							const double rhoSat = rhoDry + n * rhoF;
							oss << " (two-phase): rho_s=" << rhoS
								<< ", rho_f=" << rhoF
								<< std::setprecision(4) << ", n=" << n
								<< std::setprecision(1)
								<< ", rho_dry=" << rhoDry
								<< ", rho_sat=" << rhoSat << " kg/m^3";
						} else {
							oss << " (single-phase): rho_bulk=" << material->getDensity() << " kg/m^3";
						}
						Logger::log(oss.str());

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
				if (it.value().contains("surface_normal")) {
					const auto& normal = it.value().at("surface_normal");
					if (!normal.is_string()) {
						Logger::warning("load_distributed_box surface_normal must be +x, -x, +y, -y, +z or -z");
						throw 0;
					}
					const string direction = normal.get<string>();
					if (direction.size() != 2 || (direction[0] != '+' && direction[0] != '-') ||
						(direction[1] != 'x' && direction[1] != 'y' && direction[1] != 'z')) {
						Logger::warning("load_distributed_box surface_normal must be +x, -x, +y, -y, +z or -z");
						throw 0;
					}
					iload.surfaceAxis = direction[1] - 'x';
					iload.surfaceSide = direction[0] == '+' ? 1 : -1;
				}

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

double Input::getMinContactWeight() {
	try
	{
		if (inputFile.contains("material_contact") && inputFile["material_contact"].contains("min_contact_weight")) {
			const auto& v = inputFile["material_contact"]["min_contact_weight"];
			if (v.is_number()) {
				const double w = v.get<double>();
				if (w >= 0.0) {
					return w;
				}
			}
			throw(0);
		}
		return 0.0;
	}
	catch (...)
	{
		Logger::error("Bad 'material_contact.min_contact_weight' definition (expected number >= 0).", false);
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

namespace {
	constexpr double kStandardGravity = 9.81;

	std::string toLowerCopy(std::string s) {
		std::transform(s.begin(), s.end(), s.begin(),
		               [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
		return s;
	}

	std::string trimWhitespace(const std::string& s) {
		size_t start = 0;
		while (start < s.size() && std::isspace(static_cast<unsigned char>(s[start]))) {
			++start;
		}
		size_t end = s.size();
		while (end > start && std::isspace(static_cast<unsigned char>(s[end - 1]))) {
			--end;
		}
		return s.substr(start, end - start);
	}

	std::string replaceDelimiters(std::string line) {
		std::replace(line.begin(), line.end(), ',', ' ');
		std::replace(line.begin(), line.end(), '\t', ' ');
		std::replace(line.begin(), line.end(), ';', ' ');
		return line;
	}

	bool isCommentLine(const std::string& trimmed) {
		if (trimmed.empty()) return false;
		const char c = trimmed[0];
		if (c == '#' || c == '!' || c == '%') return true;
		return (trimmed.size() >= 2 && c == '/' && trimmed[1] == '/');
	}

	bool parseDoubleLineTokens(const std::string& line, std::vector<double>& values) {
		values.clear();
		std::istringstream ss(replaceDelimiters(line));
		std::string token;
		while (ss >> token) {
			errno = 0;
			char* end = nullptr;
			const double v = std::strtod(token.c_str(), &end);
			if (errno == ERANGE || end == token.c_str() || *end != '\0') {
				values.clear();
				return false;
			}
			values.push_back(v);
		}
		return !values.empty();
	}

	bool parseFlacHeaderLine(const std::string& line,
	                         size_t& nPts,
	                         double& dt,
	                         int& nCols,
	                         std::string& unitToken) {
		std::istringstream ss(line);
		double nRaw = 0.0;
		double dtRaw = 0.0;
		int colsRaw = 0;
		std::string unit;
		std::string extra;
		if (!(ss >> nRaw >> dtRaw >> colsRaw >> unit)) {
			return false;
		}
		if (ss >> extra) {
			return false;
		}
		if (nRaw <= 0.0 || std::floor(nRaw) != nRaw || dtRaw <= 0.0 || colsRaw <= 0) {
			return false;
		}
		const std::string u = toLowerCopy(unit);
		if (u != "g" && u != "m/s2" && u != "m/s^2" && u != "m/s**2" && u != "mps2" &&
		    u != "cm/s2" && u != "cm/s^2" && u != "gal") {
			return false;
		}
		nPts = static_cast<size_t>(nRaw);
		dt = dtRaw;
		nCols = colsRaw;
		unitToken = u;
		return true;
	}

	double unitScaleFromString(const std::string& unitRaw, bool& recognized) {
		const std::string u = toLowerCopy(trimWhitespace(unitRaw));
		recognized = true;
		if (u == "g") {
			return kStandardGravity;
		}
		if (u == "m/s2" || u == "m/s^2" || u == "m/s**2" || u == "mps2") {
			return 1.0;
		}
		if (u == "cm/s2" || u == "cm/s^2" || u == "gal") {
			return 0.01;
		}
		recognized = false;
		return 1.0;
	}

	std::string detectUnitsFromHeader(const std::vector<std::string>& headerLines) {
		for (const auto& raw : headerLines) {
			const std::string lower = toLowerCopy(raw);
			if (lower.find("[g]") != std::string::npos ||
			    lower.find("(g)") != std::string::npos ||
			    lower.find("units: g") != std::string::npos ||
			    lower.find("unit: g") != std::string::npos ||
			    lower.find("units:g") != std::string::npos) {
				return "g";
			}
			if (lower.find("[m/s2]") != std::string::npos ||
			    lower.find("[m/s^2]") != std::string::npos ||
			    lower.find("(m/s2)") != std::string::npos ||
			    lower.find("(m/s^2)") != std::string::npos ||
			    lower.find("units: m/s2") != std::string::npos ||
			    lower.find("units: m/s^2") != std::string::npos) {
				return "m/s2";
			}
			if (lower.find("[cm/s2]") != std::string::npos ||
			    lower.find("[gal]") != std::string::npos ||
			    lower.find("units: gal") != std::string::npos) {
				return "cm/s2";
			}
		}
		return "";
	}

	std::string fileExtensionLower(const std::string& filename) {
		const size_t dot = filename.find_last_of('.');
		if (dot == std::string::npos) return "";
		return toLowerCopy(filename.substr(dot));
	}

	std::string normalizeSeismicFormat(const std::string& raw) {
		const std::string f = toLowerCopy(trimWhitespace(raw));
		if (f.empty() || f == "auto") return "auto";
		if (f == "csv" || f == "time_3d" || f == "3d") return "time_3d";
		if (f == "txt" || f == "time_1d" || f == "1d") return "time_1d";
		if (f == "acc" || f == "flac_acc" || f == "flac") return "flac_acc";
		if (f == "single_column" || f == "series") return "single_column";
		return f;
	}
} // namespace

SeismicAnalysis Input::getSeismicAnalysisInfo()
{
	SeismicAnalysis info;

	try {
		// Check if "earthquake" block exists
		if (!inputFile.is_object() || !inputFile.contains("earthquake") || inputFile["earthquake"].is_null())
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

		// Optional format ("auto", "csv"/"time_3d", "txt"/"time_1d", "acc"/"flac_acc", "single_column")
		if (eq.contains("format") && eq["format"].is_string()) {
			info.format = normalizeSeismicFormat(eq["format"].get<std::string>());
		}

		// Optional explicit number of header lines to skip
		if (eq.contains("skip_lines") && eq["skip_lines"].is_number_integer()) {
			const int skip = eq["skip_lines"].get<int>();
			if (skip < 0) {
				Logger::error("Invalid negative 'earthquake.skip_lines'.");
				return {};
			}
			info.skipLines = skip;
		}

		// Optional sampling interval override (s)
		if (eq.contains("dt") && eq["dt"].is_number()) {
			const double dtVal = eq["dt"].get<double>();
			if (dtVal < 0.0) {
				Logger::error("Invalid negative 'earthquake.dt'.");
				return {};
			}
			info.dt = dtVal;
		}

		// Optional units ("auto", "m/s2", "g", "cm/s2")
		if (eq.contains("units") && eq["units"].is_string()) {
			info.units = toLowerCopy(trimWhitespace(eq["units"].get<std::string>()));
		}

		// Optional direction vector for 1D scalar records
		if (eq.contains("direction") && eq["direction"].is_array()) {
			const auto& dirJson = eq["direction"];
			if (dirJson.size() != 3) {
				Logger::error("'earthquake.direction' must be a 3-element array [dx, dy, dz].");
				return {};
			}
			Eigen::Vector3d dir(
				dirJson[0].get<double>(),
				dirJson[1].get<double>(),
				dirJson[2].get<double>());
			const double norm = dir.norm();
			if (norm <= 1.0e-12) {
				Logger::error("'earthquake.direction' must be a non-zero vector.");
				return {};
			}
			info.direction = dir / norm;
		}

		// Optional scaling factor (e.g. PGA scaling or sign inversion)
		if (eq.contains("scale_factor") && eq["scale_factor"].is_number()) {
			info.scaleFactor = eq["scale_factor"].get<double>();
		}

		return info;
	}
	catch (...) {
		Logger::error("Bad earthquake definition.");
		return {};
	}
}

SeismicData Input::readSeismicData(const std::string& filename, bool hasHeader) {
	SeismicAnalysis info;
	info.filename = filename;
	info.hasHeader = hasHeader;
	info.isActive = true;
	return Input::readSeismicData(info);
}

SeismicData Input::readSeismicData(const SeismicAnalysis& info) {

	SeismicData data;

	std::ifstream file(info.filename);
	if (!file.is_open()) {
		Logger::error("Bad seismic data definition: cannot open '" + info.filename + "'.");
		return {};
	}

	std::vector<std::string> lines;
	std::string rawLine;
	while (std::getline(file, rawLine)) {
		if (!rawLine.empty() && rawLine.back() == '\r') {
			rawLine.pop_back();
		}
		lines.push_back(rawLine);
	}
	file.close();

	if (lines.empty()) {
		Logger::error("Seismic data file is empty: '" + info.filename + "'.");
		return {};
	}

	std::string fmt = normalizeSeismicFormat(info.format);
	const std::string ext = fileExtensionLower(info.filename);

	// Detect FLAC/Itasca .acc metadata line (e.g. "8192  0.005  8  G")
	size_t flacMetaIdx = std::string::npos;
	size_t flacExpectedPts = 0;
	double flacDt = 0.0;
	int flacCols = 0;
	std::string flacUnitToken;

	const size_t scanLimit = std::min<size_t>(lines.size(), 15);
	for (size_t i = 0; i < scanLimit; ++i) {
		const std::string trimmed = trimWhitespace(lines[i]);
		if (trimmed.empty() || isCommentLine(trimmed)) continue;
		if (parseFlacHeaderLine(trimmed, flacExpectedPts, flacDt, flacCols, flacUnitToken)) {
			flacMetaIdx = i;
			break;
		}
	}

	if (fmt == "auto") {
		if (ext == ".acc" || flacMetaIdx != std::string::npos) {
			fmt = "flac_acc";
		}
	}

	// Normalize direction vector
	Eigen::Vector3d dir = info.direction;
	if (dir.norm() <= 1.0e-12) {
		dir = Eigen::Vector3d(1.0, 0.0, 0.0);
	} else {
		dir.normalize();
	}

	// Determine unit scale factor
	std::string resolvedUnit = toLowerCopy(trimWhitespace(info.units));
	auto resolveUnitScale = [&](const std::string& headerDetected) -> double {
		std::string chosen = resolvedUnit;
		if (chosen.empty() || chosen == "auto") {
			chosen = headerDetected.empty() ? "m/s2" : headerDetected;
		}
		bool ok = false;
		const double scale = unitScaleFromString(chosen, ok);
		if (!ok) {
			Logger::error("Unknown seismic acceleration unit '" + chosen +
			              "'. Supported units: 'auto', 'm/s2', 'g', 'cm/s2'.");
			return 1.0;
		}
		return scale;
	};

	if (fmt == "flac_acc") {
		size_t startIdx = 0;
		std::vector<std::string> headerLines;

		if (info.skipLines > 0) {
			startIdx = static_cast<size_t>(info.skipLines);
			for (size_t i = 0; i < std::min(startIdx, lines.size()); ++i) {
				headerLines.push_back(lines[i]);
			}
		} else if (flacMetaIdx != std::string::npos) {
			// Skip metadata block and any non-numeric description lines after it
			// (e.g. "0 0 0 G", "8192 POINTS OF SCALED ACCEL DATA ...")
			startIdx = flacMetaIdx + 1;
			for (size_t i = 0; i < std::min(startIdx, lines.size()); ++i) {
				headerLines.push_back(lines[i]);
			}
			std::vector<double> probe;
			while (startIdx < lines.size()) {
				const std::string trimmed = trimWhitespace(lines[startIdx]);
				if (trimmed.empty() || isCommentLine(trimmed)) {
					++startIdx;
					continue;
				}
				const std::string lower = toLowerCopy(trimmed);
				// Skip lines containing alphabetic/unit tags (e.g. "0 0 0 G", "POINTS OF...")
				if (lower.find_first_of("abcdefghijklmnopqrstuvwxyz") != std::string::npos) {
					// Distinguish scientific notation numbers from description text
					if (!parseDoubleLineTokens(trimmed, probe)) {
						headerLines.push_back(lines[startIdx]);
						++startIdx;
						continue;
					}
				}
				break;
			}
		}

		const double dt = (info.dt > 0.0) ? info.dt : flacDt;
		if (dt <= 0.0) {
			Logger::error("FLAC .acc seismic file '" + info.filename +
			              "' requires a valid positive sampling interval 'dt' (in header or JSON 'earthquake.dt').");
			return {};
		}

		const std::string detectedUnit = !flacUnitToken.empty() ? flacUnitToken : detectUnitsFromHeader(headerLines);
		const double factor = resolveUnitScale(detectedUnit) * info.scaleFactor;

		std::vector<double> values;
		std::vector<double> row;
		for (size_t i = startIdx; i < lines.size(); ++i) {
			const std::string trimmed = trimWhitespace(lines[i]);
			if (trimmed.empty() || isCommentLine(trimmed)) continue;
			if (!parseDoubleLineTokens(trimmed, row)) continue;
			for (double v : row) {
				values.push_back(v);
			}
		}

		if (values.empty()) {
			Logger::error("No numeric acceleration samples found in seismic file: '" + info.filename + "'.");
			return {};
		}

		if (flacExpectedPts > 0 && values.size() != flacExpectedPts) {
			Logger::warning("FLAC .acc header specifies " + std::to_string(flacExpectedPts) +
			                " samples, but read " + std::to_string(values.size()) + " samples from '" +
			                info.filename + "'.");
		}

		data.time.reserve(values.size());
		data.acceleration.reserve(values.size());
		for (size_t i = 0; i < values.size(); ++i) {
			data.time.push_back(static_cast<double>(i) * dt);
			data.acceleration.push_back((values[i] * factor) * dir);
		}
		return data;
	}

	// Text / CSV formats: collect header lines and find first numeric data line
	size_t startIdx = 0;
	std::vector<std::string> headerLines;
	if (info.skipLines > 0) {
		startIdx = static_cast<size_t>(info.skipLines);
		for (size_t i = 0; i < std::min(startIdx, lines.size()); ++i) {
			headerLines.push_back(lines[i]);
		}
	}

	std::vector<double> firstRow;
	size_t dataStartIdx = startIdx;
	bool skippedSingleTextHeader = false;
	while (dataStartIdx < lines.size()) {
		const std::string trimmed = trimWhitespace(lines[dataStartIdx]);
		if (trimmed.empty()) {
			++dataStartIdx;
			continue;
		}
		if (isCommentLine(trimmed)) {
			headerLines.push_back(lines[dataStartIdx]);
			++dataStartIdx;
			continue;
		}
		if (parseDoubleLineTokens(trimmed, firstRow)) {
			break;
		}
		if (info.hasHeader && !skippedSingleTextHeader) {
			headerLines.push_back(lines[dataStartIdx]);
			skippedSingleTextHeader = true;
			++dataStartIdx;
			continue;
		}
		++dataStartIdx;
	}

	if (firstRow.empty()) {
		Logger::error("No numeric seismic data rows found in '" + info.filename + "'.");
		return {};
	}

	if (fmt == "auto") {
		if (firstRow.size() >= 4) {
			fmt = "time_3d";
		} else if (firstRow.size() == 2) {
			fmt = "time_1d";
		} else if (firstRow.size() == 1) {
			fmt = "single_column";
		} else {
			Logger::error("Unsupported column count (" + std::to_string(firstRow.size()) +
			              ") in seismic file '" + info.filename + "'.");
			return {};
		}
	}

	const std::string detectedUnit = detectUnitsFromHeader(headerLines);
	const double factor = resolveUnitScale(detectedUnit) * info.scaleFactor;

	std::vector<double> row;
	if (fmt == "time_3d") {
		for (size_t i = dataStartIdx; i < lines.size(); ++i) {
			const std::string trimmed = trimWhitespace(lines[i]);
			if (trimmed.empty() || isCommentLine(trimmed)) continue;
			if (!parseDoubleLineTokens(trimmed, row) || row.size() < 4) continue;
			data.time.push_back(row[0]);
			data.acceleration.emplace_back(row[1] * factor, row[2] * factor, row[3] * factor);
		}
	} else if (fmt == "time_1d") {
		for (size_t i = dataStartIdx; i < lines.size(); ++i) {
			const std::string trimmed = trimWhitespace(lines[i]);
			if (trimmed.empty() || isCommentLine(trimmed)) continue;
			if (!parseDoubleLineTokens(trimmed, row) || row.size() < 2) continue;
			data.time.push_back(row[0]);
			data.acceleration.push_back((row[1] * factor) * dir);
		}
	} else if (fmt == "single_column") {
		if (info.dt <= 0.0) {
			Logger::error("Single-column seismic file '" + info.filename +
			              "' requires a positive 'earthquake.dt' sampling interval.");
			return {};
		}
		size_t idx = 0;
		for (size_t i = dataStartIdx; i < lines.size(); ++i) {
			const std::string trimmed = trimWhitespace(lines[i]);
			if (trimmed.empty() || isCommentLine(trimmed)) continue;
			if (!parseDoubleLineTokens(trimmed, row)) continue;
			for (double v : row) {
				data.time.push_back(static_cast<double>(idx++) * info.dt);
				data.acceleration.push_back((v * factor) * dir);
			}
		}
	} else {
		Logger::error("Unknown seismic format '" + fmt +
		              "'. Supported formats: 'auto', 'csv'/'time_3d', 'txt'/'time_1d', 'acc'/'flac_acc', 'single_column'.");
		return {};
	}

	if (data.time.empty()) {
		Logger::error("No valid seismic samples parsed from '" + info.filename + "'.");
		return {};
	}

	for (size_t i = 1; i < data.time.size(); ++i) {
		if (data.time[i] <= data.time[i - 1]) {
			Logger::error("Seismic record time values must be strictly increasing in '" + info.filename + "'.");
			return {};
		}
	}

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
    bool clampNegPressure = false;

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

        if (hmc.contains("clamp_negative_pressure")) {
            if (!hmc["clamp_negative_pressure"].is_boolean()) {
                Logger::error("Invalid 'clamp_negative_pressure': must be a boolean.");
            }
            else {
                clampNegPressure = hmc["clamp_negative_pressure"].get<bool>();
                if (clampNegPressure && !twoPhaseActive) {
                    Logger::warning("'clamp_negative_pressure' is ignored when two-phase coupling is inactive.");
                    clampNegPressure = false;
                }
            }
        }

        ModelSetup::setTwoPhaseActive(twoPhaseActive);
        ModelSetup::setPressureProjectionFactor(projFactor);
        ModelSetup::setClampNegativePressure(clampNegPressure);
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