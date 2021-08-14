/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/


#include <pkg/VPN_dem-cfd/engine/writeVTU.hpp>
#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>

#include <string>
#include <utility>
#include <ios>

#include <lib/serialization/Serializable.hpp>
#include <fstream>
#include <iostream>

#include <boost/smart_ptr/shared_ptr.hpp>
#include <boost/tuple/tuple_comparison.hpp>
#include <boost/filesystem.hpp>



namespace yade { // Cannot have #include directive inside.


YADE_PLUGIN((writeVTU));
CREATE_LOGGER(writeVTU);

using namespace std;


writeVTU::~writeVTU()
{
}



void writeVTU::writePoints(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	/* WRITE VERTICES ****************************************** */
	indent += indent_unit;
	vtk_file << indent + "<Points>" << std::endl;

	indent += indent_unit;
	vtk_file << indent;
	vtk_file << "<DataArray type=\"Float32\" NumberOfComponents=\"3\" Format=\"ascii\">" << std::endl;


	indent += indent_unit;

	for (std::map< int, Vertex_handle_2D >::iterator it = vetricesReverse.begin(); it != vetricesReverse.end(); it++)
	{
		Vertex_handle_2D currVertex = it->second;
		
		vtk_file << indent;
		vtk_file << currVertex->point().x() << " " << currVertex->point().y() << " " << "0.0" << std::endl;
	}

	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;

	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</Points>" << std::endl;
	/* ********************************************************* */
}


void writeVTU::writeCells(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	/* WRITE CELLS (TRIANGLES) ********************************* */
	vtk_file << indent << "<Cells>" << std::endl;

	indent += indent_unit;
	vtk_file << indent;
	vtk_file << "<DataArray type=\"Int32\" Name=\"connectivity\" Format=\"ascii\">";
	vtk_file << std::endl;

	indent += indent_unit;
	
	
	if (includeEnegyEquation)
	{
		for (std::vector<Face_handle_2D>::iterator it = cellsInSpheres.begin(); it != cellsInSpheres.end(); it++)
		{
			Face_handle_2D currFace = *it;

			vtk_file << indent;

			for (int i = 0; i < 3; i++)
			{
				Vertex_handle_2D currVertex = currFace->vertex(i);
				int vertNumber = -1;
				
				if (vetrices.find(currVertex) != vetrices.end())
					vertNumber = vetrices.find(currVertex)->second;
				else
				{
					std::cerr << "ERROR:   In VTU writer wrong vertex number has been found.\n\n";
					exit(1);
				}

				vtk_file << vertNumber << " ";
			}

			vtk_file << std::endl;
		}
	}
	else
	{
		for (std::set<std::pair<Face_handle_2D, Body::id_t>>::iterator it = facesInsideSpheres.begin(); it != facesInsideSpheres.end(); it++)
		{
			Face_handle_2D currFace = it->first;

			vtk_file << indent;

			for (int i = 0; i < 3; i++)
			{
				Vertex_handle_2D currVertex = currFace->vertex(i);
				int vertNumber = -1;
				
				if (vetrices.find(currVertex) != vetrices.end())
					vertNumber = vetrices.find(currVertex)->second;
				else
				{
					std::cerr << "ERROR:   In VTU writer wrong vertex number has been found.\n\n";
					exit(1);
				}
				
				vtk_file << vertNumber << " ";
			}

			vtk_file << std::endl;
		}
	}
	
	for (std::vector<std::set<Face_handle_2D>>::iterator it = virtPores.begin(); it != virtPores.end(); it++)
	{
		Face_handle_2D currFace = *it->begin();
		
		vtk_file << indent;
		
		for (int i = 0; i < 3; i++)
		{
			Vertex_handle_2D currVertex = currFace->vertex(i);
			int vertNumber = -1;
				
			if (vetrices.find(currVertex) != vetrices.end())
				vertNumber = vetrices.find(currVertex)->second;
			else
			{
				std::cerr << "ERROR:   In VTU writer wrong vertex number has been found.\n\n";
				exit(1);
			}
			
			vtk_file << vertNumber << " ";
		}
		
		vtk_file << std::endl;
	}

	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
	/* ********************************************************* */

	
	/* WRITE OFFSETS ******************************************* */
	// every element is a 3 node triangle so all offsets are multiples of 3
	vtk_file << indent;
	vtk_file << "<DataArray type=\"Int32\" Name=\"offsets\" Format=\"ascii\">";
	vtk_file << std::endl;
	
	int count = 3;
	indent += indent_unit;
	
	for (int i = 0; i < cellNo; i++)
	{
		vtk_file << indent << count << std::endl;
		count += 3;
	}

	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
	/* ********************************************************* */
	
	

	/* CELL TYPES (TYPE 5 IS A 3 NODE TRIANGLE) **************** */
	vtk_file << indent;
	vtk_file << "<DataArray type=\"Int32\" Name=\"types\" Format=\"ascii\">";
	vtk_file << std::endl;
	indent += indent_unit;
	
	for (int i = 0; i < cellNo; i++)
		vtk_file << indent << "5" << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
	/* ********************************************************* */
	
	
	
	/* ********************************************************* */
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</Cells>" << std::endl;
	/* END OF WRITE CELLS DATA ********************************* */
}


void writeVTU::writeSubdomains(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	// WRITE SUBDOMAINS
	indent += indent_unit;
	vtk_file << indent + "<DataArray type=\"Int32\" Name=\"Subdomain index\" Format=\"ascii\">" << std::endl;

	indent += indent_unit;
	for (std::set<std::pair<Face_handle_2D, Body::id_t>>::iterator it = facesInsideSpheres.begin(); it != facesInsideSpheres.end(); it++)
	{
		Face_handle_2D currFace = it->first;
		int material = matInSpheres.find(currFace)->second;
		
		vtk_file << indent << material << std::endl;
	}
	
	for (int i = 0; i < (int)virtPores.size(); i++)
		vtk_file << indent << maxMatID+1 << std::endl;

	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writePressure(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	// WRITE PRESSURE
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Pressure\" Format=\"ascii\">" << std::endl;

	indent += indent_unit;
	for (int i = 0; i < (int)facesInsideSpheres.size(); i++)
		vtk_file << indent << initPressure << std::endl;
	
	
	for (int i = 0; i < (int)porePressure.size(); i++)
		vtk_file << indent << porePressure[i] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writeLiquidPhase(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	// WRITE LIQUID PHASE FRACTION
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Liquid phase fraction\" Format=\"ascii\">" << std::endl;

	indent += indent_unit;
	for (int i = 0; i < (int)facesInsideSpheres.size(); i++)
		vtk_file << indent << initLiquidFraction << std::endl;
	
	
	for (int i = 0; i < (int)liquidFraction.size(); i++)
		vtk_file << indent << liquidFraction[i] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}



void writeVTU::writeGasPhase(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Gas phase fraction\" Format=\"ascii\">" << std::endl;

	indent += indent_unit;
	for (int i = 0; i < (int)facesInsideSpheres.size(); i++)
		vtk_file << indent << 1-initLiquidFraction << std::endl;
	
	
	for (int i = 0; i < (int)liquidFraction.size(); i++)
		vtk_file << indent << 1.0-liquidFraction[i] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writeGasRePhase(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Gas phase Re number\" Format=\"ascii\">" << std::endl;

	indent += indent_unit;
	for (int i = 0; i < (int)facesInsideSpheres.size(); i++)
		vtk_file << indent << 0.0 << std::endl;
	
	
	for (int i = 0; i < (int)liquidFraction.size(); i++)
		vtk_file << indent << gasReNo[i] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writeLiquidRePhase(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Liquid phase Re number\" Format=\"ascii\">" << std::endl;

	indent += indent_unit;
	for (int i = 0; i < (int)facesInsideSpheres.size(); i++)
		vtk_file << indent << 0.0 << std::endl;
	
	
	for (int i = 0; i < (int)liquidFraction.size(); i++)
		vtk_file << indent << liquidReNo[i] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writeCapillaryPressure(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Capillary Pressure\" Format=\"ascii\">" << std::endl;

	indent += indent_unit;
	for (int i = 0; i < (int)facesInsideSpheres.size(); i++)
		vtk_file << indent << 0.0 << std::endl;
	
	
	for (int i = 0; i < (int)capilPresure.size(); i++)
		vtk_file << indent << capilPresure[i] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writeGasDensity(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Gas Density\" Format=\"ascii\">" << std::endl;

	indent += indent_unit;
	for (int i = 0; i < (int)facesInsideSpheres.size(); i++)
		vtk_file << indent << 0.0 << std::endl;
	
	
	for (int i = 0; i < (int)gasDensityInPore.size(); i++)
		vtk_file << indent << gasDensityInPore[i] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writeLiquidDensity(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Liquid Density\" Format=\"ascii\">" << std::endl;

	indent += indent_unit;
	for (int i = 0; i < (int)facesInsideSpheres.size(); i++)
		vtk_file << indent << 0.0 << std::endl;
	
	
	for (int i = 0; i < (int)liquidDensityInPore.size(); i++)
		vtk_file << indent << liquidDensityInPore[i] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writeTemperature(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Temperature\" Format=\"ascii\">" << std::endl;
	
	indent += indent_unit;
	for (int i = 0; i < (int)cTemperature.size(); i++)
		vtk_file << indent << cTemperature[i] << std::endl;
	
	for (int i = 0; i < (int)pTemperature.size(); i++)
		vtk_file << indent << pTemperature[i] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writeEnergy(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Energy\" Format=\"ascii\">" << std::endl;
	
	indent += indent_unit;
	for (int i = 0; i < (int)cEnergy.size(); i++)
		vtk_file << indent << cEnergy[i] << std::endl;
	
	for (int i = 0; i < (int)pEnergy.size(); i++)
		vtk_file << indent << pEnergy[i] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writeGasVelocityVectors(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Gas velocity vectors\" NumberOfComponents=\"3\" Format=\"ascii\">" << std::endl;

	indent += indent_unit;
	for (int i = 0; i < (int)facesInsideSpheres.size(); i++)
		vtk_file << indent << "0.0 0.0 0.0" << std::endl;
	
	
	for (int i = 0; i < (int)liquidFraction.size(); i++)
		vtk_file << indent << gasVelVect[i][0] << " " << gasVelVect[i][1] << " " << gasVelVect[i][2] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writeLiquidVelocityVectors(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Liquid velocity vectors\" NumberOfComponents=\"3\" Format=\"ascii\">" << std::endl;

	indent += indent_unit;
	for (int i = 0; i < (int)facesInsideSpheres.size(); i++)
		vtk_file << indent << "0.0 0.0 0.0" << std::endl;
	
	
	for (int i = 0; i < (int)liquidFraction.size(); i++)
		vtk_file << indent << liquidVelVect[i][0] << " " << liquidVelVect[i][1] << " " << liquidVelVect[i][2] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writeVelocityVectors(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Fluid velocity vectors\" NumberOfComponents=\"3\" Format=\"ascii\">" << std::endl;

	indent += indent_unit;
	for (int i = 0; i < (int)facesInsideSpheres.size(); i++)
		vtk_file << indent << "0.0 0.0 0.0" << std::endl;
	
	
	for (int i = 0; i < (int)liquidFraction.size(); i++)
		vtk_file << indent << velocityVect[i][0] << " " << velocityVect[i][1] << " " << velocityVect[i][2] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writeEffectiveVelocityVectors(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	vtk_file << indent + "<DataArray type=\"Float32\" Name=\"Fluid effective velocity vectors\" NumberOfComponents=\"3\" Format=\"ascii\">" << std::endl;

	indent += indent_unit;
	for (int i = 0; i < (int)facesInsideSpheres.size(); i++)
		vtk_file << indent << "0.0 0.0 0.0" << std::endl;
	
	
	for (int i = 0; i < (int)effVelVect.size(); i++)
		vtk_file << indent << effVelVect[i][0] << " " << effVelVect[i][1] << " " << effVelVect[i][2] << std::endl;
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</DataArray>" << std::endl;
}


void writeVTU::writePieceOfGrid(std::ofstream& vtk_file, std::string& indent)
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	
	
	/* ********************************************************* */
	/* WRITE MESH ********************************************** */
	indent += indent_unit;
	vtk_file << indent + "<Piece NumberOfPoints=\"" << vertexNo << "\" ";
	vtk_file << "NumberOfCells=\"" << cellNo << "\">" << std::endl;

	

	/* WRITE VERTICES ****************************************** */
	writePoints(vtk_file, indent);
	/* ********************************************************* */
	

	/* WRITE CELLS (TRIANGLES) ********************************* */
	writeCells(vtk_file, indent);
	/* END OF WRITE CELLS DATA ********************************* */

	
	
	
	/* ********************************************************* */
	// CELL DATA SECTION
	vtk_file << indent + "<CellData Scalars=\"Subdomain index\" " +  
					"Vectors=\"Gas velocity vectors\">" << std::endl;
	
	
	/* ********************************************************* */
	// CELL SCALARS SECTION
	/* ********************************************************* */
	
	/* ********************************************************* */
	// WRITE SUBDOMAINS
	writeSubdomains(vtk_file, indent);
	/* ********************************************************* */

	/* ********************************************************* */
	// WRITE PRESSURE
	writePressure(vtk_file, indent);
	// END OF WRITE PRESSURE IN PORES
	/* ********************************************************* */

	/* ********************************************************* */
	// WRITE GAS PHASE FRACTION
	writeGasPhase(vtk_file, indent);
	// END OF GAS PHASE FRACTION
	/* ********************************************************* */
	
	/* ********************************************************* */
	// WRITE LIQUID PHASE FRACTION
	writeLiquidPhase(vtk_file, indent);
	// END OF LIQUID PHASE FRACTION
	/* ********************************************************* */
	
	/* ********************************************************* */
	// WRITE REYNOLDS NUMBERS OF GAS PHASE
	writeGasRePhase(vtk_file, indent);
	// END OF LIQUID PHASE FRACTION
	/* ********************************************************* */
	
	/* ********************************************************* */
	// WRITE REYNOLDS NUMBERS OF LIQUID PHASE
	writeLiquidRePhase(vtk_file, indent);
	// END OF LIQUID PHASE FRACTION
	/* ********************************************************* */
	
	/* ********************************************************* */
	// WRITE CAPILLARY PRESSURE IN PORE
	writeCapillaryPressure(vtk_file, indent);
	// END OF LIQUID PHASE FRACTION
	/* ********************************************************* */
	
	/* ********************************************************* */
	// WRITE DENSITY OF GAS PHASE
	writeGasDensity(vtk_file, indent);
	// END OF LIQUID PHASE FRACTION
	/* ********************************************************* */
	
	/* ********************************************************* */
	// WRITE WRITE DENSITY OF LIQUID PHASE
	writeLiquidDensity(vtk_file, indent);
	// END OF LIQUID PHASE FRACTION
	/* ********************************************************* */
	
	if (includeEnegyEquation)
	{
		/* ********************************************************* */
		// WRITE TEMPERATURE
		writeTemperature(vtk_file, indent);
		// END OF TEMPERATURE
		/* ********************************************************* */
		
		/* ********************************************************* */
		// WRITE ENERGY
		writeEnergy(vtk_file, indent);
		// END OF ENERGY
		/* ********************************************************* */
	}
	
	
	/* ********************************************************* */
	// CELL VECTORS SECTION
	/* ********************************************************* */
	
	/* ********************************************************* */
	// WRITE GAS PHASE VELOCITY VECTORS
	writeGasVelocityVectors(vtk_file, indent);
	// END OF GAS PHASE VELOCITY VECTORS
	/* ********************************************************* */
	
	/* ********************************************************* */
	// WRITE LIQUID PHASE VELOCITY VECTORS
	writeLiquidVelocityVectors(vtk_file, indent);
	// END OF LIQUID PHASE VELOCITY VECTORS
	/* ********************************************************* */
	
	if (includeEnegyEquation)
	{
		/* ********************************************************* */
		// WRITE FLUID VELOCITY VECTORS
		writeVelocityVectors(vtk_file, indent);
		writeEffectiveVelocityVectors(vtk_file, indent);
		// END OF FLUID VELOCITY VECTORS
		/* ********************************************************* */
	}
	
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</CellData>" << std::endl;
	// END OF CELL DATA
	/* ********************************************************* */
	


	
	/* CLOSE DATA IN PIECE ************************************** */
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</Piece>" << std::endl;
}


void writeVTU::output_vtu()
{
	int indent_size = 2;
	std::string indent_unit(indent_size, ' ');
	std::string indent = indent_unit;


	/* ********************************************************* */
	/* OPEN FILE *********************************************** */
	std::ofstream vtk_file(fileNameVTU, std::ofstream::out);
	/* ********************************************************* */

	
	/* ********************************************************* */
	/* HEADER *********************************************** */
	vtk_file << "<VTKFile type=\"UnstructuredGrid\" ";
	vtk_file << "version=\"0.1\" ";
	vtk_file << "byte_order=\"BigEndian\">" << std::endl;

	vtk_file << indent + "<UnstructuredGrid>" << std::endl;
	/* ********************************************************* */

	
	/* ********************************************************* */
	/* WRITE GRID DATA ***************************************** */
	writePieceOfGrid(vtk_file, indent);
	/* ********************************************************* */
	

	
	/* ********************************************************* */
	/* CLOSE DATA OF GRID ************************************** */
	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << indent + "</UnstructuredGrid>" << std::endl;

	indent.erase(indent.length()-indent_size, indent_size);
	vtk_file << "</VTKFile>" << std::endl;
	
	vtk_file.close();
	/* ********************************************************* */
}



bool writeVTU::writeResultsToVTUfile(std::set<std::pair<Face_handle_2D, Body::id_t> >& facesInsideSpheres2d,
										std::vector<std::set<Face_handle_2D> >& pores,
										std::vector<Real>& porePressureTrans,
										std::vector<Real>& liquidFractionTrans,
										std::vector<Vector3r>& gasVelVectors,
										std::vector<Vector3r>& liquidVelVectors,
										std::vector<Vector3r>& velocityVectors,
										std::map<Face_handle_2D, int>& materialsInSphereTriangles,
										std::vector<Real>& gasReynoldsNo,
										std::vector<Real>& liquidReynoldsNo,
										std::vector<Real>& poreTemperature,
										std::vector<Real>& poreEnergy,
										std::vector<Real>& cellTemperature,
										std::vector<Real>& cellEnergy,
										std::vector<Vector3r>& effVelVectors,
										std::vector<Real>& capillaryPresure,
										std::vector<Real>& gasDensity,
										std::vector<Real>& liquidDensity,
										std::vector<Face_handle_2D> facesInSpheres)
{
	bool	err = false;
	int		counter = 0;
	int		matIt = 0;
	
	
	
	facesInsideSpheres = facesInsideSpheres2d;
	virtPores = pores;
	porePressure = porePressureTrans;
	liquidFraction = liquidFractionTrans;
	gasVelVect = gasVelVectors;
	liquidVelVect = liquidVelVectors;
	velocityVect = velocityVectors;
	matInSpheres = materialsInSphereTriangles;
	gasReNo = gasReynoldsNo;
	liquidReNo = liquidReynoldsNo;
	pTemperature = poreTemperature;
	pEnergy = poreEnergy;
	cTemperature = cellTemperature;
	cEnergy = cellEnergy;
	effVelVect = effVelVectors;
	capilPresure = capillaryPresure;
	gasDensityInPore = gasDensity;
	liquidDensityInPore = liquidDensity;
	cellsInSpheres = facesInSpheres;
	
	
	counter = 0;
	maxMatID = 0;
	
	if (includeEnegyEquation)
		cellNo = (int)cellsInSpheres.size() + (int)virtPores.size();
	else
		cellNo = (int)facesInsideSpheres.size() + (int)virtPores.size();
	
	
	// COMPUTE MAX. ID OF SPHERE MATERIALS
	for (std::map<Face_handle_2D, int>::iterator it = matInSpheres.begin(); it != matInSpheres.end(); it++)
	{
		matIt = it->second;
		if (matIt > maxMatID) maxMatID = matIt;
	}
	

	vetrices.clear();
	vetricesReverse.clear();
	

	//  ADD VERTICES FROM SPHERES
	counter = 0;
	
	if (includeEnegyEquation)
	{
		for (std::vector<Face_handle_2D>::iterator it = cellsInSpheres.begin(); it != cellsInSpheres.end(); it++)
		{
			Face_handle_2D currFace = *it;

			for (int i = 0; i < 3; i++)
			{
				if (vetrices.find(currFace->vertex(i)) == vetrices.end())
				{
					vetrices.insert( std::pair< Vertex_handle_2D, int >(currFace->vertex(i), counter) );
					counter++;
				}
			}
		}
	}
	else
	{
		for (std::set<std::pair<Face_handle_2D, Body::id_t> >::iterator it = facesInsideSpheres.begin(); it != facesInsideSpheres.end(); it++)
		{
			Face_handle_2D currFace = it->first;

			for (int i = 0; i < 3; i++)
			{
				if (vetrices.find(currFace->vertex(i)) == vetrices.end())
				{
					vetrices.insert( std::pair< Vertex_handle_2D, int >(currFace->vertex(i), counter) );
					counter++;
				}
			}
		}
	}
	
	
	//  ADD VERTICES FROM PORES
	for (std::vector<std::set<Face_handle_2D> >::iterator it = virtPores.begin(); it != virtPores.end(); it++)
	{
		Face_handle_2D currFace = *it->begin();
		
		for (int i = 0; i < 3; i++)
		{
			if (vetrices.find(currFace->vertex(i)) == vetrices.end())
			{
				vetrices.insert( std::pair< Vertex_handle_2D, int >(currFace->vertex(i), counter) );
				counter++;
			}
		}
	}
	
	vertexNo = vetrices.size();
	
	
	// Reverse order of vertices
	for (std::map< Vertex_handle_2D, int >::iterator it = vetrices.begin(); it != vetrices.end(); it++)
		vetricesReverse.insert( std::pair<int, Vertex_handle_2D>(it->second, it->first) );
	
	
	if (fileNameVTU != "")
		output_vtu();
	else
		err = true;
	
	return err;
}


} // end of namespace YADE
