/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#ifndef WRITEVTU_HPP
#define WRITEVTU_HPP


#include <string>
#include <utility>
#include <ios>

#include <fstream>
#include <iostream>

#include <limits>
#include <time.h>
#include <gmp.h>
#include <mpfr.h>
#include <thread>

#include <lib/serialization/Serializable.hpp>
#include <core/Body.hpp>

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polygon_2.h>

#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>



namespace yade { // Cannot have #include directive inside.

class writeVTU: public Serializable
{
	
public:
	
	virtual ~writeVTU();
	
	
	/* MEMBERS */
	std::string fileNameVTU;
	Real initPressure;
	Real initLiquidFraction;
	bool includeEnegyEquation;
	
	
	/* METHODS */
	bool writeResultsToVTUfile(std::set<std::pair<Face_handle_2D, Body::id_t> >& facesInsideSpheres2d,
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
										std::vector<Face_handle_2D>& facesInSpheres);

	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
    ( // Class
		writeVTU
		, // Base
		Serializable
		, // Doc
		"writeVTU"
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		fileNameVTU = "";
		cellNo = 0;
		vertexNo = 0;
		initPressure = 0.0;
		initLiquidFraction = 0.0;
		maxMatID = 0;
		, // Py
    )

    DECLARE_LOGGER;
	
	
private:
	
	/* MEMBERS */
	std::set<std::pair<Face_handle_2D, Body::id_t>>		facesInsideSpheres;
	std::vector<std::set<Face_handle_2D>>				virtPores;
	std::map< Vertex_handle_2D, int >					vetrices;
	std::map< int, Vertex_handle_2D >					vetricesReverse;
	std::vector<Real>									porePressure;
	std::vector<Real>									liquidFraction;
	std::vector<Vector3r>								gasVelVect;
	std::vector<Vector3r>								liquidVelVect;
	std::vector<Vector3r>								velocityVect;
	std::map<Face_handle_2D, int>						matInSpheres;
	std::vector<Real>									gasReNo;
	std::vector<Real>									liquidReNo;
	std::vector<Real>									pTemperature;
	std::vector<Real>									pEnergy;
	std::vector<Real>									cTemperature;
	std::vector<Real>									cEnergy;
	std::vector<Vector3r>								effVelVect;
	std::vector<Real>									capilPresure;
	std::vector<Real>									gasDensityInPore;
	std::vector<Real>									liquidDensityInPore;
	std::vector<Face_handle_2D>							cellsInSpheres;

	int cellNo;
	int vertexNo;
	int maxMatID;
	
	
	
	/* METHODS */
	void output_vtu();
	void writePieceOfGrid(std::ofstream&, std::string&);
	void writeSubdomains(std::ofstream&, std::string&);
	void writePoints(std::ofstream&, std::string&);
	void writeCells(std::ofstream&, std::string&);
	void writePressure(std::ofstream&, std::string&);
	void writeLiquidPhase(std::ofstream&, std::string&);
	void writeGasPhase(std::ofstream&, std::string&);
	void writeGasRePhase(std::ofstream&, std::string&);
	void writeLiquidRePhase(std::ofstream&, std::string&);
	void writeCapillaryPressure(std::ofstream&, std::string&);
	void writeGasDensity(std::ofstream&, std::string&);
	void writeLiquidDensity(std::ofstream&, std::string&);
	void writeTemperature(std::ofstream&, std::string&);
	void writeEnergy(std::ofstream&, std::string&);
	void writeGasVelocityVectors(std::ofstream&, std::string&);
	void writeLiquidVelocityVectors(std::ofstream&, std::string&);
	void writeVelocityVectors(std::ofstream&, std::string&);
	void writeEffectiveVelocityVectors(std::ofstream&, std::string&);
};



REGISTER_SERIALIZABLE(writeVTU);

} // end of namespace YADE

#endif /* WRITEVTU_HPP */

