// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#if defined (linux) || defined(__linux__)
#include <sys/stat.h>
#endif

#if defined (_WIN64) || defined(_WIN32)
#include <direct.h>
#include <windows.h>
#endif

#include "Output.h"
#include "Energy.h"
#include "DynamicRelaxation.h"
#include "Seismic.h"
#include "Excavation.h"
#include "Loads.h"

#include <iostream>
using std::cout;
using std::left;
using std::right;

#include<string>
using std::string;
using std::to_string;

#include <fstream>
using std::ofstream;

#include <iomanip>
using std::fixed;
using std::scientific;
using std::setw;

#include <algorithm>

#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <Materials/MohrCoulomb.h>
using std::vector;

#include <filesystem>
namespace fs = std::filesystem;

namespace Output{
	
	bool delete_results_flag = true;
	vector<string> printParticleFields;
	vector<string> printNodeFields;
	vector<string> printSTLContactFields;

	void configurePreviousResults(bool flag_keep) {
		delete_results_flag=!flag_keep;
	}

	namespace OutputTolerance {
		
		double deltaValue=1.0e-38;
	}
	
	namespace Folders
	{
		string edian="";
		
		// grid
		bool gridFolderExist=false;
		string gridFolderName="grid";
		string gridFileName="eulerianGrid";
		string gridFileTimeSerie = "gridTimeSerie";
		vector<double> gridFilesTime;
		
		// particles
		bool particleFolderExist=false;
		string particleFolderName="particles";
		string particleFileName="particles";
		string particleFileTimeSerie = "particleTimeSerie";
		vector<double> particlesFilesTime;
		
		// stl mesh
		bool stlContactFolderExist = false;
		std::string stlContactFolderName = "centroid_points_stl_contact";
		std::string stlContactFileName   = "centroid_points_stl_contact";
		std::string stlContactFileTimeSerie = "centroid_points_stl_contactTimeSerie";
		std::vector<double> stlContactFilesTime;
	}
	
	bool isSTLFieldRequired(string ifield)
	{
		for (size_t i = 0; i < printSTLContactFields.size(); ++i) {
			
			if (printSTLContactFields.at(i) == ifield || (printSTLContactFields.at(i) == "all" && ifield != "none")) {
				return true;
			}
		}

		return false;
	}
	
	bool isGridFieldRequired(string ifield)
	{
		for (size_t i = 0; i < printNodeFields.size(); ++i) {
			
			if (printNodeFields.at(i) == ifield || (printNodeFields.at(i) == "all" && ifield != "none")) {
				return true;
			}
		}
		return false;
	}
	
	void configureResultFields(vector<string> fields)
	{
		printParticleFields=fields;
	}

	void configureGridResultFields(vector<string> fields)
	{
		printNodeFields=fields;
	}

	void configureSTLContactFields(vector<string> fields)
	{
		printSTLContactFields=fields;
	}

	bool isFieldRequired(string ifield) {

		for (size_t i = 0; i < printParticleFields.size(); ++i) {

			if (printParticleFields.at(i)==ifield || (printParticleFields.at(i)=="all"  && ifield != "none")) {

				return true;
			}
		}
		return false;
	}
	void defineEdian(){
		int16_t i = 1;
		int8_t *p = (int8_t*) &i;
		Folders::edian=(p[0]==1)?"LittleEndian":"BigEndian";
	}

	void createGridFolder(){

		if (Folders::gridFolderExist)
			return;
		
		int status=0;

		#if defined (linux) || defined(__linux__)
		status=mkdir(Folders::gridFolderName.c_str(),0777);
		#endif

		#if defined (_WIN64) || defined(_WIN32)
		status=_mkdir(Folders::gridFolderName.c_str());
		#endif

		if (status==-1)
			Folders::gridFolderExist=true;
	}

	void deleteResults(const std::string& folderPath, const std::string& extension)
	{
		try {
			if (fs::exists(folderPath) && fs::is_directory(folderPath)) {

				for (const auto& entry : fs::directory_iterator(folderPath)) {
					
					if (entry.is_regular_file()) {
						
						if (entry.path().extension() == extension) {
							fs::remove(entry.path());
						}
					}
				}
			}
		} 
		catch (const fs::filesystem_error& e) {
		std::cerr << "File system error: " << e.what() << std::endl;
		}
	}

	void deletePreviousResults()
	{
		if (delete_results_flag) { delete_results_flag=false; }
		else { return; }
		
		// delete particles and nodal results
		deleteResults(Folders::particleFolderName, ".vtu");
		deleteResults(Folders::gridFolderName, ".vtu");
	}

	void createParticleFolder(){

		if (Folders::particleFolderExist)
		{
			return;
		}
		
		int status=0;

		#if defined (linux) || defined(__linux__)
		status=mkdir(Folders::particleFolderName.c_str(),0777);
		#endif

		#if defined (_WIN64) || defined(_WIN32)
		status=_mkdir(Folders::particleFolderName.c_str());
		#endif

		if (status==-1)
			Folders::particleFolderExist=true;
	}
	
	void createSTLContactFolder() {

		if (Folders::stlContactFolderExist)
		return;

		int status = 0;

		#if defined (linux) || defined(__linux__)
		status = mkdir(Folders::stlContactFolderName.c_str(), 0777);
		#endif

		#if defined (_WIN64) || defined(_WIN32)
		status = _mkdir(Folders::stlContactFolderName.c_str());
		#endif

		if (status == -1)
			Folders::stlContactFolderExist = true;
	}

	void writeParticles(vector<Particle*>* particles, double time)
	{
		if (isFieldRequired("none") && ModelSetup::getLoopCounter() != 0) {
			return;
		}

		// define edian
		if(Folders::edian==""){
			defineEdian();
		}

		// create particle folder
		if(!Folders::particleFolderExist){
			createParticleFolder();
		}

		// add time in loop time vector
		Folders::particlesFilesTime.push_back(time);

		// open particle file
		ofstream partFile;
		partFile.open(Folders::particleFolderName + "/" + Folders::particleFileName + "_" + to_string(Folders::particlesFilesTime.size()) + ".vtu");
		partFile.precision(4);

		// particle data
		int nPoints= static_cast<unsigned int>(particles->size());

		// write results
		partFile<<"<?xml version=\"1.0\"?>\n";
		partFile<<"<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\""<<Folders::edian.c_str()<<"\">\n";
		partFile<<"<UnstructuredGrid>\n";
		
		// piece
		partFile<<fixed<<"<Piece NumberOfPoints=\""<<nPoints<<"\" NumberOfCells=\""<<nPoints<<"\">\n";
		
		// points
		partFile<<"<Points>\n";
		
		// particle position
		partFile<<"<DataArray type=\"Float64\" NumberOfComponents=\"3\" Format=\"ascii\">\n";
		partFile.precision(17);
		for (int i = 0; i < nPoints; ++i) {
			Vector3d pos=particles->at(i)->getPosition();
			partFile<<scientific<<pos(0)<<" "<<pos(1)<<" "<<pos(2)<<"\n";
		}
		partFile.precision(4);
		partFile<<"</DataArray>\n";

		// end points
		partFile<<"</Points>\n";
		
		// point data
		partFile<<"<PointData>\n";
		
		if (isFieldRequired("id")) {

			// particle Id
			partFile<<"<DataArray type=\"UInt64\" Name=\"Particle Id\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getId()<<"\n";
			}
			partFile<<"</DataArray>\n";
		}

		if (isFieldRequired("material")){
			
			// particle material Id
			partFile<<"<DataArray type=\"UInt32\" Name=\"Material Id\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getMaterialId()<<"\n";
			}
			partFile<<"</DataArray>\n";
		}

		if (isFieldRequired("Su")) {
			partFile << "<DataArray type=\"Float64\" Name=\"Su\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				double su = 0.0;
				if (particles->at(i)->getMaterialPntr()->getType() == Material::MaterialType::MOHRCOULOMB)
				{
					MohrCoulomb* mcmat = static_cast<MohrCoulomb*>(particles->at(i)->getMaterialPntr());
					double stress_zz = particles->at(i)->getStress()(2,2);
					su = stress_zz>0 ? 0.0 : -mcmat->getSuVerticalStressFactor()*stress_zz;
				}
				partFile << scientific << su << "\n";
			}
			partFile << "</DataArray>\n";
		}

		if (isFieldRequired("active")){
			
			// particle active status
			partFile<<"<DataArray type=\"UInt8\" Name=\"Particle Active\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getActive()<<"\n";
			}
			partFile<<"</DataArray>\n";
		}

		if (isFieldRequired("mass")){
			// particle mass
			partFile<<"<DataArray type=\"Float64\" Name=\"Mass\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getMass()<<"\n";
			}
			partFile<<"</DataArray>\n";
		}

		if (isFieldRequired("pressure")){
			
			// fluid pressure
			partFile<<"<DataArray type=\"Float64\" Name=\"Pressure\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {

				double pressure = 0.0;

				if(ModelSetup::getHydroMechanicalCouplingType() == ModelSetup::HydroMechanicalCouplingType::ONE_WAY)
		           pressure = particles->at(i)->getPorePressure();
				else
		           pressure = particles->at(i)->getPressureFluid();
				
				partFile << scientific << pressure <<"\n";
			}
			partFile<<"</DataArray>\n";
		}

		if (isFieldRequired("pore_pressure")) {
			// particle pore pressure
			partFile << "<DataArray type=\"Float64\" Name=\"Pore Pressure\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile << scientific << particles->at(i)->getPorePressure() << "\n";
			}
			partFile << "</DataArray>\n";
		}

		
		if (isFieldRequired("plastic_strain")){
			
			// effective plastic strain
			partFile<<"<DataArray type=\"Float64\" Name=\"Effective Plastic Strain\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getPlasticStrain()<<"\n";
			}
			partFile<<"</DataArray>\n";
		}

		if (isFieldRequired("external_force")){

			// external force in particle
			partFile<<"<DataArray type=\"Float64\" Name=\"External Force\" NumberOfComponents=\"3\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getExternalForce().transpose()<<"\n";
			}
			partFile<<"</DataArray>\n";
		}

		if (isFieldRequired("displacement")){

			// particle displacement
			partFile<<"<DataArray type=\"Float64\" Name=\"Displacement\" NumberOfComponents=\"3\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<(particles->at(i)->getPosition()-particles->at(i)->getInitialPosition()).transpose()<<"\n";
			}
			partFile<<"</DataArray>\n";
		}

		if (isFieldRequired("distance_levelset")){

			// particle distance level-set
			partFile<<"<DataArray type=\"Float64\" Name=\"Distance-levelset\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getDistanceLevelSet()<<"\n";
			}
			partFile<<"</DataArray>\n";
		}

		if (isFieldRequired("particle_contact_force"))
		{
			partFile << "<DataArray type=\"Float64\" Name=\"particle_contact_force\" NumberOfComponents=\"3\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i)
			{
				auto* p = particles->at(i);
				Vector3d f = p->getContactNormalForce() + p->getContactTangentialForce();
				partFile << std::scientific << f.x() << " " << f.y() << " " << f.z() << "\n";
			}
			partFile << "</DataArray>\n";
		}

		if (isFieldRequired("particle_contact_force_tangential"))
		{
			partFile << "<DataArray type=\"Float64\" Name=\"particle_contact_force_tangential\" NumberOfComponents=\"3\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i)
			{
				auto* p = particles->at(i);
				Vector3d f = p->getContactTangentialForce();
				partFile << std::scientific << f.x() << " " << f.y() << " " << f.z() << "\n";
			}
			partFile << "</DataArray>\n";
		}

		if (isFieldRequired("particle_contact_force_normal"))
		{
			partFile << "<DataArray type=\"Float64\" Name=\"particle_contact_force_normal\" NumberOfComponents=\"3\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i)
			{
				auto* p = particles->at(i);
				Vector3d f = p->getContactNormalForce();
				partFile << std::scientific << f.x() << " " << f.y() << " " << f.z() << "\n";
			}
			partFile << "</DataArray>\n";
		}

		if (isFieldRequired("particle_contact_flag"))
		{
			partFile << "<DataArray type=\"UInt8\" Name=\"particle_contact_flag\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i)
			{
				partFile << (particles->at(i)->getIfSTLContact() ? 1 : 0) << "\n";
			}
			partFile << "</DataArray>\n";
		}

		if (isFieldRequired("velocity")) {

			// particle velocity
			partFile << "<DataArray type=\"Float64\" Name=\"Velocity\" NumberOfComponents=\"3\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile << scientific << particles->at(i)->getVelocity() << "\n";
			}
			partFile << "</DataArray>\n";
		}

		if (isFieldRequired("stress")){

			// particle stress xx
			partFile<<"<DataArray type=\"Float64\" Name=\"Stress_XX\" NumberOfComponents=\"1\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getStress()(0,0)<<"\n";
			}
			partFile<<"</DataArray>\n";

			// particle stress yy
			partFile<<"<DataArray type=\"Float64\" Name=\"Stress_YY\" NumberOfComponents=\"1\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getStress()(1,1)<<"\n";
			}
			partFile<<"</DataArray>\n";

			// particle stress zz
			partFile<<"<DataArray type=\"Float64\" Name=\"Stress_ZZ\" NumberOfComponents=\"1\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getStress()(2,2)<<"\n";
			}
			partFile<<"</DataArray>\n";

			// particle stress xy
			partFile<<"<DataArray type=\"Float64\" Name=\"Stress_XY\" NumberOfComponents=\"1\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getStress()(0,1)<<"\n";
			}
			partFile<<"</DataArray>\n";

			// particle stress xz
			partFile<<"<DataArray type=\"Float64\" Name=\"Stress_XZ\" NumberOfComponents=\"1\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getStress()(0,2)<<"\n";
			}
			partFile<<"</DataArray>\n";

			// particle stress yz
			partFile<<"<DataArray type=\"Float64\" Name=\"Stress_YZ\" NumberOfComponents=\"1\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getStress()(1,2)<<"\n";
			}
			partFile<<"</DataArray>\n";

		}

		if (isFieldRequired("body")){
			
			// particle body Id
			partFile<<"<DataArray type=\"UInt32\" Name=\"Body Id\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				partFile<<scientific<<particles->at(i)->getBodyId()<<"\n";
			}
			partFile<<"</DataArray>\n";
		}

		// end point data
		partFile<<"</PointData>\n";
		
		// cells
		partFile<<"<Cells>\n";

		// connectivity
		partFile<<"<DataArray type=\"UInt64\" Name=\"connectivity\" Format=\"ascii\">\n";
		for (int i = 0; i < int(particles->size()); ++i)
		{
			partFile<<i<<"\n";
		}
		partFile<<"</DataArray>\n";
		
		// offsets
		partFile<<"<DataArray type=\"UInt64\" Name=\"offsets\" Format=\"ascii\">\n";
		for (int i = 0; i < int(particles->size()); ++i)
		{
			partFile<<i+1<<"\n";
		}
		partFile<<"</DataArray>\n";
		
		// types
		partFile<<"<DataArray type=\"UInt8\" Name=\"types\" Format=\"ascii\">\n";
		for (int i = 0; i < nPoints; ++i) {
			partFile<<1<<"\n";
		}
		partFile<<"</DataArray>\n";
		
		// end cells
		partFile<<"</Cells>\n";
		
		// end piece
		partFile<<"</Piece>\n";
		
		// end file
		partFile<<"</UnstructuredGrid>\n";
		partFile<<"</VTKFile>\n";

		// close file
		partFile.close();
	}

	void writeGrid(Mesh* mesh, CellType gridType, double time)
	{
		if (isGridFieldRequired("none") && ModelSetup::getLoopCounter() != 0) {
			return;
		}
		
		vector<Node*>* inodes = mesh->getNodes();
		vector<Cell*>* icells = mesh->getCells();
		std::unordered_map<Node*, size_t> nodeIndices;
		for (size_t i = 0; i < inodes->size(); ++i) nodeIndices.emplace(inodes->at(i), i);

		// define edian
		if(Folders::edian==""){
			defineEdian();
		}

		// create grid folder
		if(!Folders::gridFolderExist){
			createGridFolder();
		}
		
		// add time in loop time vector
		Folders::gridFilesTime.push_back(time);

		// open grid file
		ofstream gridFile;
		gridFile.open(Folders::gridFolderName + "/" + Folders::gridFileName + "_" + to_string(Folders::gridFilesTime.size()) + ".vtu");
		gridFile.precision(4);

		// mesh data
		int nPoints=mesh->getNumNodes();
		const size_t nCells = gridType == CellType::POINTS ? inodes->size() : icells->size();

		// write results
		gridFile<<"<?xml version=\"1.0\"?>\n";
		gridFile<<"<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\""<<Folders::edian.c_str()<<"\">\n";
		gridFile<<"<UnstructuredGrid>\n";
		
		// piece
		gridFile<<fixed<<"<Piece NumberOfPoints=\""<<nPoints<<"\" NumberOfCells=\""<<nCells<<"\">\n";
		
		// points
		gridFile<<"<Points>\n";
		gridFile<<"<DataArray type=\"Float64\" NumberOfComponents=\"3\" Format=\"ascii\">\n";
		if (mesh->isRefined()) gridFile.precision(17);
		for (int i = 0; i < nPoints; ++i) {
			Vector3d pos=inodes->at(i)->getCoordinates();
			gridFile<<scientific<<pos(0)<<" "<<pos(1)<<" "<<pos(2)<<"\n";
		}
		gridFile.precision(4);
		gridFile<<"</DataArray>\n";
		gridFile<<"</Points>\n";
		
		// point data
		gridFile<<"<PointData>\n";

		if (mesh->isRefined()) {
			std::unordered_set<Node*> hanging;
			for (Cell* cell : *icells) {
				for (size_t i = 0; i < static_cast<size_t>(Cell::HangingNodePosition::Count); ++i) {
					Node* node = cell->getHangingNode(static_cast<Cell::HangingNodePosition>(i));
					if (node) hanging.insert(node);
				}
			}
			gridFile << "<DataArray type=\"UInt8\" Name=\"HangingNode\" Format=\"ascii\">\n";
			for (Node* node : *inodes) gridFile << (hanging.count(node) ? 1 : 0) << "\n";
			gridFile << "</DataArray>\n";
		}

		if (isGridFieldRequired("id")) {
			// local ID of nodes
			gridFile << "<DataArray type=\"UInt64\" Name=\"NodeId\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				gridFile << scientific << inodes->at(i)->getId() << "\n";
			}
			gridFile << "</DataArray>\n";
		}

		if (isGridFieldRequired("active")) {
			// active nodes
			gridFile << "<DataArray type=\"UInt8\" Name=\"Active\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				gridFile << scientific << (inodes->at(i)->getActive()) << "\n";
			}
			gridFile << "</DataArray>\n";
		}

		if (isGridFieldRequired("mass")) {
			// nodal mass
			gridFile << "<DataArray type=\"Float64\" Name=\"Mass\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				gridFile << scientific << (inodes->at(i)->getMass()) << "\n";
			}
			gridFile << "</DataArray>\n";
		}

		if (isGridFieldRequired("velocity")) {
			// nodal velocity
			gridFile << "<DataArray type=\"Float64\" Name=\"Velocity\" NumberOfComponents=\"3\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				gridFile << scientific << (inodes->at(i)->getVelocity()) << "\n";
			}
			gridFile << "</DataArray>\n";
		}
		
		if (isGridFieldRequired("velocity_Slave")) {
			// nodal velocity
			gridFile << "<DataArray type=\"Float64\" Name=\"velocity_Slave\" NumberOfComponents=\"3\" Format=\"ascii\">\n";
			
			const auto contactNodes = mesh->getContactNodes();
			
			for (int i = 0; i < nPoints; ++i) {
				//check contact at this node
				auto it = contactNodes.find(i);

				if (it != contactNodes.end()) {
					gridFile << scientific << (it->second.velocitySlave) << "\n";
				}
				else {
					gridFile << scientific << (inodes->at(i)->getVelocity()) << "\n";
				}
			}
			gridFile << "</DataArray>\n";
		}

		// TODO: Write option for Normal slave -  Normal master and for Contact force
		if (isGridFieldRequired("mass_gradient_vector")) {
			
			// nodal mass unit vector
			gridFile << "<DataArray type=\"Float64\" NumberOfComponents=\"3\" Name=\"mass gradient vector (norm)\" Format=\"ascii\">\n";
	
			const auto contactNodes = mesh->getContactNodes();

			for (int i = 0; i < nPoints; ++i) {
				//check contact at this node
				auto it = contactNodes.find(i);

				if (it != contactNodes.end()) {
					gridFile << scientific << (it->second.normal) << "\n";
				}
				else {
					gridFile << scientific << 0 << "\n";
					gridFile << scientific << 0 << "\n";
					gridFile << scientific << 0 << "\n";
				}
			}
			gridFile << "</DataArray>\n";
		}

		if (isGridFieldRequired("mass_gradient_vectorL_slave")) {

			// nodal mass unit vector
			gridFile << "<DataArray type=\"Float64\" NumberOfComponents=\"3\" Name=\"slave mass gradient vector (norm)\" Format=\"ascii\">\n";

			const auto contactNodes = mesh->getContactNodes();

			for (int i = 0; i < nPoints; ++i) {
				//check contact at this node
				auto it = contactNodes.find(i);

				if (it != contactNodes.end()) {
					gridFile << scientific << (it->second.normalSlave) << "\n";
				}
				else {
					gridFile << scientific << 0 << "\n";
					gridFile << scientific << 0 << "\n";
					gridFile << scientific << 0 << "\n";
				}
			}
			gridFile << "</DataArray>\n";
		}

		if (isGridFieldRequired("mass_gradient_vectorL_master")) {

			// nodal mass unit vector
			gridFile << "<DataArray type=\"Float64\" NumberOfComponents=\"3\" Name=\"master mass gradient vector (norm)\" Format=\"ascii\">\n";

			const auto contactNodes = mesh->getContactNodes();

			for (int i = 0; i < nPoints; ++i) {
				//check contact at this node
				auto it = contactNodes.find(i);

				if (it != contactNodes.end()) {
					gridFile << scientific << (it->second.normalMaster) << "\n";
				}
				else {
					gridFile << scientific << 0 << "\n";
					gridFile << scientific << 0 << "\n";
					gridFile << scientific << 0 << "\n";
				}
			}
			gridFile << "</DataArray>\n";
		}

        if (isGridFieldRequired("prescribed_velocity_reaction")) {
            const auto& conditions = Loads::getPrescribedVelocities();
            for (size_t conditionIndex = 0; conditionIndex < conditions.size(); ++conditionIndex) {
                gridFile << "<DataArray type=\"Float64\" NumberOfComponents=\"3\" Name=\"prescribed_velocity_reaction_"
                         << conditionIndex + 1 << "\" Format=\"ascii\">\n";
                const auto& reactions = conditions[conditionIndex].nodalReactionForces;
                for (int i = 0; i < nPoints; ++i) {
                    const auto reaction = reactions.find(inodes->at(i)->getId());
                    const Vector3d force = reaction == reactions.end() ? Vector3d::Zero().eval() : reaction->second;
                    gridFile << scientific << force[0] << ' ' << force[1] << ' ' << force[2] << '\n';
                }
                gridFile << "</DataArray>\n";
            }
        }

		if (isGridFieldRequired("contact_force")) {

			// nodal mass unit vector
			gridFile << "<DataArray type=\"Float64\" NumberOfComponents=\"3\" Name=\"contact force\" Format=\"ascii\">\n";

			const auto contactNodes = mesh->getContactNodes();

			for (int i = 0; i < nPoints; ++i) {
				//check contact at this node
				auto it = contactNodes.find(i);

				if (it != contactNodes.end()) {
					gridFile << scientific << (it->second.contactForce) << "\n";
				}
				else {
					gridFile << scientific << 0 << "\n";
					gridFile << scientific << 0 << "\n";
					gridFile << scientific << 0 << "\n";
				}
			}
			gridFile << "</DataArray>\n";
		}

		if (isGridFieldRequired("distance_levelset")) {
			// nodal distance level set function value
			gridFile << "<DataArray type=\"Float64\" Name=\"distance level set\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				gridFile << scientific << (inodes->at(i)->getDistanceLevelSet()) << "\n";
			}
			gridFile << "</DataArray>\n";
		}

		if (isGridFieldRequired("density_levelset")) {
			// nodal density levelset value
			gridFile << "<DataArray type=\"Float64\" Name=\"density levelset\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				gridFile << scientific << (inodes->at(i)->getDensityLevelSet()) << "\n";
			}
			gridFile << "</DataArray>\n";
		}

		// print seismic nodes
		if (ModelSetup::getTerrainContactActive() && ModelSetup::getSeismicAnalysisActive()) {
			// export seismic nodes
			gridFile << "<DataArray type=\"UInt8\" Name=\"Seismic Node\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				gridFile << (Seismic::isSeismicNode(i) ? 1 : 0) << "\n";
			}
			gridFile << "</DataArray>\n";
		}

		if (isGridFieldRequired("volume")) {
			// nodal volume
			gridFile << "<DataArray type=\"Float64\" Name=\"Volume\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				gridFile << scientific << (inodes->at(i)->getVolume()) << "\n";
			}
			gridFile << "</DataArray>\n";
		}

		// end point data
		gridFile<<"</PointData>\n";
		
		// cells
		gridFile<<"<Cells>\n";

		// connectivity
		gridFile<<"<DataArray type=\"UInt64\" Name=\"connectivity\" Format=\"ascii\">\n";
		
		if (gridType == CellType::POINTS) {
			for (size_t i = 0; i < inodes->size(); ++i) gridFile << i << "\n";
		} else {
			// Cell corners are stored in binary order; VTK expects a perimeter order.
			const int vtkOrder[8] = {0, 1, 3, 2, 4, 5, 7, 6};
			for (Cell* cell : *icells) {
				const vector<Node*> corners = cell->getNodes();
				for (int i : vtkOrder) gridFile << nodeIndices.at(corners.at(i)) << " ";
				gridFile << "\n";
			}
		}
		gridFile<<"</DataArray>\n";
		
		// offsets
		gridFile<<"<DataArray type=\"UInt64\" Name=\"offsets\" Format=\"ascii\">\n";
		for (size_t i = 0; i < nCells; ++i) {
			gridFile << (gridType == CellType::POINTS ? i+1 : 8*(i+1)) << "\n";
		}
		gridFile<<"</DataArray>\n";
		
		// types
		int cellsType=gridType==CellType::POINTS?1:(gridType==CellType::CELLS?12:1);

		gridFile<<"<DataArray type=\"UInt8\" Name=\"types\" Format=\"ascii\">\n";
		for (size_t i = 0; i < nCells; ++i) {
			gridFile<<cellsType<<"\n";
		}
		gridFile<<"</DataArray>\n";
		
		// end cells
		gridFile<<"</Cells>\n";
		
		// Cell data (IDs)
		gridFile << "<CellData>\n";
		if (gridType == CellType::CELLS) {
			gridFile << "<DataArray type=\"UInt64\" Name=\"CellId\" Format=\"ascii\">\n";
			for (Cell* cell : *icells) gridFile << cell->getId() << "\n";
			gridFile << "</DataArray>\n";
		}
		gridFile << "</CellData>\n";

		// end piece
		gridFile<<"</Piece>\n";
		
		// end file
		gridFile<<"</UnstructuredGrid>\n";
		gridFile<<"</VTKFile>\n";

		// close file
		gridFile.close();
	}

	void writeSTLContact(TerrainContact* tc, double time)
	{	
		if(tc==nullptr){
			return;
		}
		
		if (isSTLFieldRequired("none") && ModelSetup::getLoopCounter() != 0) {
			return;
		}

		if (Folders::edian == "") {
			defineEdian();
		}

		// create stl folder
		if (!Folders::stlContactFolderExist) {
			createSTLContactFolder();
		}

		// register time
		Folders::stlContactFilesTime.push_back(time);

		// get triangles and densities
		const auto& triangles = tc->getSTLMesh()->getTriangles();
		const auto& densities = tc->getTriangleDensityLevelSet();

		const int nPoints = static_cast<int>(triangles.size());

		std::ofstream file;
		file.open(Folders::stlContactFolderName + "/" + Folders::stlContactFileName + "_" + std::to_string(Folders::stlContactFilesTime.size()) + ".vtu");
		file.precision(4);
		file << "<?xml version=\"1.0\"?>\n";
		file << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\""<< Folders::edian.c_str() <<"\">\n";
		file << "<UnstructuredGrid>\n";

		// centroid points as VTK_VERTEX cells
		file << "<Piece NumberOfPoints=\"" << nPoints << "\" NumberOfCells=\"" << nPoints << "\">\n";

		// centroid points
		file << "<Points>\n";
		file << "<DataArray type=\"Float64\" NumberOfComponents=\"3\" Format=\"ascii\">\n";
		for (int i = 0; i < nPoints; ++i) {
			Vector3d pos = triangles[i].getCentroid();
			file << std::scientific << pos.x() << " " << pos.y() << " " << pos.z() << "\n";
		}
		file << "</DataArray>\n";
		file << "</Points>\n";
	
		// point data
		file << "<PointData>\n";

		if(isSTLFieldRequired("stl_density_levelset")){
			// density level-set at centroids
			file << "<DataArray type=\"Float64\" Name=\"stl_density_levelset\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				file << std::scientific << densities[i] << "\n";
			}
			file << "</DataArray>\n";
		}
		
		if(isSTLFieldRequired("stl_normal")){
			// normal vectors at centroids
			file << "<DataArray type=\"Float64\" Name=\"stl_normal\" NumberOfComponents=\"3\" Format=\"ascii\">\n";
			for (int i = 0; i < nPoints; ++i) {
				Vector3d n = triangles[i].getNormal().normalized();
				file << std::scientific << n.x() << " " << n.y() << " " << n.z() << "\n";
			}
			file << "</DataArray>\n";
		}

		file << "</PointData>\n";

		// one VTK_VERTEX per centroid
		file << "<Cells>\n";

		// connectivity
		file << "<DataArray type=\"UInt64\" Name=\"connectivity\" Format=\"ascii\">\n";
		for (int i = 0; i < nPoints; ++i) {
			file << i << "\n";
		}
		file << "</DataArray>\n";

		// offsets
		file << "<DataArray type=\"UInt64\" Name=\"offsets\" Format=\"ascii\">\n";
		for (int i = 0; i < nPoints; ++i) {
			file << i + 1 << "\n";
		}
		file << "</DataArray>\n";

		// types: 1 = VTK_VERTEX
		file << "<DataArray type=\"UInt8\" Name=\"types\" Format=\"ascii\">\n";
		for (int i = 0; i < nPoints; ++i) {
			file << 1 << "\n";
		}
		file << "</DataArray>\n";

		file << "</Cells>\n";
		file << "</Piece>\n";
		file << "</UnstructuredGrid>\n";
		file << "</VTKFile>\n";
		
		file.close();
	}

	void writeBody(Body* body, double time){

		writeParticles(body->getParticles(),time);
	}

	void writeBodies(vector<Body*>* bodies, double time){

		vector<Particle*> particles;
		for (size_t i = 0; i < bodies->size(); ++i)
		{
			particles.insert(particles.end(),bodies->at(i)->getParticles()->begin(),bodies->at(i)->getParticles()->end());
		}

		writeParticles(&particles,time);
	}

	void writeResultsSeries() {

		// Write results time series files for particles, grid and stl mesh
		
		// define edian
		if(Folders::edian=="") { defineEdian(); }

		// create folders if not exist
		if(!Folders::particleFolderExist) { createParticleFolder(); }
		if(!Folders::gridFolderExist) { createGridFolder(); }
		if(!Folders::stlContactFolderExist) { createSTLContactFolder(); }
		
		// create streams for series files
		ofstream serieFile, gridSerieFile, stlContactSerieFile;
		
		// open series files
		serieFile.open(Folders::particleFolderName+"/"+Folders::particleFileTimeSerie+".pvd");
		gridSerieFile.open(Folders::gridFolderName + "/" + Folders::gridFileTimeSerie + ".pvd");
		stlContactSerieFile.open(Folders::stlContactFolderName + "/" + Folders::stlContactFileTimeSerie + ".pvd");

		// vector of file pointers
		std::vector<std::ofstream*> openFiles = { &serieFile, &gridSerieFile, &stlContactSerieFile };
		
		// Header for all files
		for (auto filePtr : openFiles) {
			
			if (!filePtr->is_open()) {
				throw std::runtime_error("Error: Unable to create series result file.");
			}
			
			// write the file header
			*filePtr <<"<?xml version=\"1.0\"?>\n";
			*filePtr <<"<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\" compressor=\"vtkZLibDataCompressor\">\n";
			*filePtr <<"\t<Collection>\n";
		}

		// particle series
		for (size_t i = 0; i < Folders::particlesFilesTime.size(); ++i){
			serieFile << "\t\t<DataSet timestep=\"" << Folders::particlesFilesTime.at(i) << "\" group=\"\" part=\"0\" file=\"" << Folders::particleFileName << "_" << i + 1 << ".vtu\"/>\n";
		}	
		
		// grid series
		for (size_t i = 0; i < Folders::gridFilesTime.size(); ++i){
			gridSerieFile << "\t\t<DataSet timestep=\"" << Folders::gridFilesTime.at(i) << "\" group=\"\" part=\"0\" file=\"" << Folders::gridFileName << "_" << i + 1 << ".vtu\"/>\n";
		}

		// stl contact series
		for (size_t i = 0; i < Folders::stlContactFilesTime.size(); ++i) {
			stlContactSerieFile << "\t\t<DataSet timestep=\"" << Folders::stlContactFilesTime.at(i) << "\" group=\"\" part=\"0\" file=\"" << Folders::stlContactFileName << "_" << i + 1 << ".vtu\"/>\n";
		}

		// Write end collection in all files
		for (auto filePtr : openFiles) {
			*filePtr << "\t</Collection>\n";
			*filePtr << "</VTKFile>\n";
			filePtr->close();
		}		
	}

	void clearScreen() {
	
		#ifdef _WIN32
    		system("cls");
		#else
    		std::cout << "\033[2J\033[1;1H" << std::flush; // Clear screen for Unix systems
		#endif
	}

	void showProgressBar(double progress, int width = 47) {
		std::cout << "[";
		int pos = static_cast<int>(width * progress);
		for (int i = 0; i < width; ++i) {
			if (i < pos) std::cout << "=";
			else if (i == pos) std::cout << ">";
			else std::cout << " ";
		}
		std::cout << "] " << int(progress * 100.0) << " %\r";
		std::cout.flush();
	}
	
	void welcomeScreen() {

		// common format
		int width = 55;

		// information
		string programName="MPM-Geomechanics";
		string programDescription="A material point method program for geomechanics";
		string programAuthor="";
		string hLines(width-2,'-');
		string hSpaces(width-2,' ');
		string hSpacesArterisc(width-6,' ');
		
		// set screen
		cout<<"\n"<<left<<" "<<setw(width)<<hLines<<" \n";
		cout<<"| *"+hSpacesArterisc+"* |"<<"\n";
		cout<<"|"<<right<<setw(34)<<programName<<setw(21)<<right<<"|\n";
		cout<<"|"+hSpaces+"|"<<"\n";
		cout<<"|"<<right<<setw(50)<<programDescription<<setw(5)<<right<<"|\n";
		cout<<"|"+hSpaces+"|"<<"\n";
		cout<<left<<" "<<setw(width)<<hLines<<"\n";
		cout << "\n[Model info]\n";
	}

	void farewellScreen() {
		 int width = 55;
		 string hLines(width,'-');
		 cout<<"\n"<<left<<setw(width)<<hLines<<"\n";
	}

	void updateTerminal(double itime)
	{
		const double totalTime = ModelSetup::getTime();
		const double ratio = (totalTime > 0.0)
			? std::clamp(itime / totalTime, 0.0, 1.0)
			: 0.0;
		const int progressPct = static_cast<int>(100.0 * ratio);
		const double kineticEnergy = Energy::getCurrentKineticEnergy();

		std::cout << "  [" << std::right << std::setw(3) << progressPct << " %] | "
				<< std::scientific << std::setprecision(4) << itime << "  | "
				<< std::scientific << std::setprecision(4) << kineticEnergy << "\n";
	}

	void printModelInfo(vector<Body*>* bodies, double itime)
	{
		(void)bodies;
		(void)itime;

		std::cout << " Time step : " << std::scientific << std::setprecision(4)
	   			<< ModelSetup::getTimeStep() << " s ";
		if (!ModelSetup::getAutoTimeStep()) {
			std::cout << "(manual)\n";
		} 
		else if (ModelSetup::getCustomMultiplier()) {
			std::cout << "(CFL = " << std::defaultfloat << std::setprecision(3)
					<< ModelSetup::getCriticalTimeStepMultiplier() << ")\n";
		} 
		else {
			std::cout << "(auto, CFL = " << std::defaultfloat << std::setprecision(3)
				<< ModelSetup::getCriticalTimeStepMultiplier() << ")\n";
		}

		std::cout << "Crit. step : " << std::scientific << std::setprecision(4)
		          << ModelSetup::getCriticalTimeStep() << " s ("
		          << ModelSetup::getTimeStepLimitCriterion() << ")\n";

		std::cout << " Particles : " << Particle::getTotalParticles() << std::endl;
		std::cout << "   Results : " << ModelSetup::getResultNum() << std::endl;
		std::cout << "    Solver : " << (ModelSetup::getUpdateStressScheme() == ModelSetup::StressUpdateScheme::USL ? "USL" : "MUSL") << std::endl;

		const auto couplingType = ModelSetup::getHydroMechanicalCouplingType();
		if (couplingType == ModelSetup::HydroMechanicalCouplingType::ONE_WAY) {
			std::cout << "  Coupling : One-way\n";
		}
		else if (couplingType == ModelSetup::HydroMechanicalCouplingType::FULL_EXPLICIT) {
			std::cout << "  Coupling : Full explicit\n";
		}
		else if (couplingType == ModelSetup::HydroMechanicalCouplingType::SEMI_IMPLICIT) {
			std::cout << "  Coupling : Semi-implicit (projection = "
			          << std::defaultfloat << std::setprecision(4)
			          << ModelSetup::getPressureProjectionFactor() << ")\n";
		}

		if (ModelSetup::getDampingType() == ModelSetup::DampingType::LOCAL) {
			std::cout << "   Damping : Local (alpha = "
					<< std::defaultfloat << std::setprecision(4)
					<< ModelSetup::getDampingLocal() << ")\n";
		}
		else if (ModelSetup::getDampingType() == ModelSetup::DampingType::KINETIC_DYNAMIC_RELAXATION){
			std::cout << "   Damping : Kinetic" << std::endl;
		}
		else if (ModelSetup::getDampingType() == ModelSetup::DampingType::UNDAMPED){ 
			std::cout << "   Damping : Undamped" << std::endl; 
		}

		
		if (ModelSetup::getSaveState()) {
			std::cout << "Save state : Enabled" << std::endl;
		}
		if (ModelSetup::getLoadState()) {
			std::cout << "Load state : Enabled" << std::endl;
		}
		if (ModelSetup::getTerrainContactActive()) {
			std::cout << "   Contact : Terrain STL" << std::endl;
		}
		if (ModelSetup::getContactActive()) {
			std::cout << "   Contact : Master-Slave" << std::endl;

			if(ModelSetup::getRealDistanceActive()){
				std::cout << "Real dist. : Active" << std::endl;
			}
			else{
				std::cout << "Real dist. : False" << std::endl;
			}
		}
		if (Excavation::hasScheduledExcavations()) {
			std::cout << "Excavation : Enabled" << std::endl;
		}
		// init simulation process
		std::cout << "\n";
		std::cout << "[Simulation]\n";
		std::cout << " Progress | Time (s)    | Kinetic Energy (J)\n";
	}

	void initializeCSVFile(const std::string& filename) {
		// Check if the file exists
		if (std::ifstream(filename)) {
			// If it exists, delete the file
			std::remove(filename.c_str());
		}
	}

	void writeCSVEnergyFile(double iTime) 
	{
		// Get total kinetic energy
		double ienergy = Energy::getCurrentKineticEnergy();

		// Open the simulation CSV file in append mode
		std::ofstream csv_file("time-energy.csv", std::ios::app);
		if (!csv_file.is_open()) {
			std::cerr << "Error opening the CSV file" << std::endl;
		}
		
		// Write time and energy to the file
		if(iTime==0){
			csv_file << "time,energy" << "\n";
		}
		
		csv_file << iTime << "," << std::scientific << std::setprecision(5) << ienergy << "\n";
		
		// Close the file
		csv_file.close();
	}

	void writeResultInStep(int resultSteps,vector<Particle*>* particles, double iTime)
	{
		if (ModelSetup::getLoopCounter() % resultSteps == 0)
		{
			// write model results
			writeParticles(particles,iTime);

			// update terminal
			updateTerminal(iTime);

			// write energy in the CSV file
			writeCSVEnergyFile(iTime);
		}
	}

	void writeInitialState(vector<Body*>* bodies, double iTime, Mesh* mesh, TerrainContact* tc)
	{
		// delete previous results
		deletePreviousResults();

		// write initial state 
		printModelInfo(bodies, iTime);

		// initialize CSV file
		initializeCSVFile("time-energy.csv");

		// write time and energy in the terminal
		updateTerminal(iTime);

		// write energy in the CSV file
		writeCSVEnergyFile(iTime);

		// write particles as a .vtu files
		writeBodies(bodies, iTime);

		// write grid as a .vtu files
		writeGrid(mesh, Output::CELLS);

		// write STL contact results as a .vtu files
		writeSTLContact(tc, iTime);
	}

	void writeGridInStep(int resultSteps, Mesh* mesh, double iTime)
	{
		if (ModelSetup::getLoopCounter()%resultSteps == 0) 
			writeGrid(mesh, Output::CELLS, iTime);
	}

	void writeSTLContactInStep(int resultSteps, TerrainContact* tc, double iTime)
	{
		if (!ModelSetup::getTerrainContactActive()) return;
		
		if (ModelSetup::getLoopCounter()%resultSteps == 0) 
			writeSTLContact(tc, iTime);
	}

	void printElapsedTime() {
		const std::chrono::duration<double> elapsed = std::chrono::system_clock::now() - ModelSetup::getInitialSimulationTime();
		const double totalSeconds = elapsed.count();

		const auto hours = std::chrono::duration_cast<std::chrono::hours>(elapsed);
		const auto minutes = std::chrono::duration_cast<std::chrono::minutes>(elapsed) - hours;
		const double seconds = totalSeconds - (hours.count() * 3600 + minutes.count() * 60);

		const unsigned int totalSteps = ModelSetup::getLoopCounter();
		const double stepsPerSec = (totalSeconds > 0.0)
			? (static_cast<double>(totalSteps) / totalSeconds)
			: 0.0;

		std::cout << "\n[Summary]\n";
		std::cout << std::right << std::setw(10) << "Status" << " : Completed\n";
		std::cout << std::right << std::setw(10) << "Total time" << " : "
		          << std::setfill('0') << std::setw(2) << hours.count() << "h "
		          << std::setw(2) << minutes.count() << "m "
		          << std::fixed << std::setprecision(2) << std::setw(5) << seconds << "s\n"
		          << std::setfill(' ');
		std::cout << std::right << std::setw(10) << "Steps/s" << " : "
		          << std::fixed << std::setprecision(1) << stepsPerSec << "\n";

		farewellScreen();
	}
}
