/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/



#include <pkg/VPN_dem-cfd/heat/cellsystem.hpp>
#include <pkg/VPN_dem-cfd/heat/cell.hpp>


#include <lib/serialization/Serializable.hpp>

#include <Eigen/Sparse>
#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>

#include <vector>
#include <utility>
#include <fstream>
#include <iostream>



namespace yade { // Cannot have #include directive inside.

YADE_PLUGIN((cellsystem));
CREATE_LOGGER(cellsystem);

using namespace std;



cellsystem::~cellsystem()
{
}


void cellsystem::setCellsNo(int cellNo)
{
	cellsList.clear();
	cellsList.resize(cellNo);
	
	for (int i = 0; i < cellNo; i++)
	{
		cellsList[i].bodyID = 0;
		cellsList[i].cBCtype = cell::noBC;
		cellsList[i].cBCvalue = 0.0;
		cellsList[i].cBCairTemperature = 0.0;
		cellsList[i].cBCconvectiveCoeff = 0.0;
		cellsList[i].cellFace = NULL;
		cellsList[i].cellNumb = i;
		cellsList[i].cellVolume = 0.0;
		cellsList[i].cp = 0.0;
		cellsList[i].density = 0.0;
		cellsList[i].coeffThermExpansion = 0.0;
		cellsList[i].edgeID = -1;
		cellsList[i].gravityCenter.setZero();
		cellsList[i].isOnEdge = false;
		cellsList[i].isToAverage = false;
		cellsList[i].lambda = 0.0;
		cellsList[i].neighbors.clear();
		cellsList[i].next_Pressure = 0.0;
		cellsList[i].next_Temperature = 0.0;
		cellsList[i].next_VelocityVect.setZero();
		cellsList[i].prevSphereNumbers.clear();
		cellsList[i].prev_Pressure = 0.0;
		cellsList[i].prev_Temperature = 0.0;
		cellsList[i].prev_VelocityVect.setZero();
		cellsList[i].sPointBoundEdge.setZero();
		cellsList[i].ePointBoundEdge.setZero();
		cellsList[i].vertCoords.clear();
		cellsList[i].vertNumbs.clear();
		cellsList[i].existInNextGrid = false;
		cellsList[i].dVol = 0.0;
		cellsList[i].oldGridVolUsed = 0.0;
		cellsList[i].oldGridPercUsed = 0.0;
		cellsList[i].isNewCell = false;
		cellsList[i].isToSmooth = false;
		cellsList[i].prev_Energy = 0.0;
		cellsList[i].next_Energy = 0.0;
	}
}


void cellsystem::setCellsInitData(int cNo, Real cVo, bool isOnEd)
{
	cellsList[cNo].cellVolume = cVo;
	cellsList[cNo].isOnEdge = isOnEd;
}


void cellsystem::setCellsBasicData(int cNo, Real cVo, bool isOnEd, int bodyID, cell::pType bcType, Real bcValue,
			Face_handle_2D cFace, Real cp, Real dens, int edgeID, Eigen::Vector3d gCenter, Real lambda,
			Eigen::Vector3d sBoundEdge, Eigen::Vector3d eBoundEdge, std::vector< Vector3r > vertCoords)
{
	cellsList[cNo].bodyID = bodyID;
	cellsList[cNo].cBCtype = bcType;
	cellsList[cNo].cBCvalue = bcValue;
	cellsList[cNo].cellFace = cFace;
	cellsList[cNo].cellNumb = cNo;
	cellsList[cNo].cellVolume = cVo;
	cellsList[cNo].cp = cp;
	cellsList[cNo].density = dens;
	cellsList[cNo].edgeID = edgeID;
	cellsList[cNo].gravityCenter = gCenter;
	cellsList[cNo].isOnEdge = isOnEd;
	cellsList[cNo].lambda = lambda;
	cellsList[cNo].sPointBoundEdge = sBoundEdge;
	cellsList[cNo].ePointBoundEdge = eBoundEdge;
	cellsList[cNo].vertCoords = vertCoords;
}


void cellsystem::updateCellBC(int cNo, Real bcValue, Real bcTemperature, Real bcHcoeff)
{
	cellsList[cNo].cBCvalue = bcValue;
	cellsList[cNo].cBCairTemperature = bcTemperature;
	cellsList[cNo].cBCconvectiveCoeff = bcHcoeff;
}


void cellsystem::setPrevCellsToCell(int cNo, int prevCellNo, Real prevCellVolume)
{
	cellsList[cNo].prevSphereNumbers.push_back( std::pair<int, Real>(prevCellNo, prevCellVolume) );
}


void cellsystem::setCellNeighbors(int cNo, std::vector< std::pair<int, cell::cType> > neighbors)
{
	cellsList[cNo].neighbors = neighbors;
}


void cellsystem::setCellThermalProperties(int cNo, Real cp, Real lambda, Real density, Real cExpansion)
{
	cellsList[cNo].cp = cp;
	cellsList[cNo].lambda = lambda;
	cellsList[cNo].density = density;
	cellsList[cNo].coeffThermExpansion = cExpansion;
}


} // end of namespace YADE
