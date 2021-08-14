/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/



#include <vector>
#include <utility>
#include <fstream>
#include <iostream>

#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>

#include <Eigen/Sparse>
#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>



namespace yade { // Cannot have #include directive inside.


YADE_PLUGIN((poresystem));
CREATE_LOGGER(poresystem);

using namespace std;




poresystem::~poresystem()
{
}


/* ************************************************************/
/* ************************************************************/
/* PORES definitions ******************************************/


int poresystem::getPoresNo()
{
    return _poresNo;
}


bool poresystem::setPoresNo(int pNo)
{
    bool err = false;


	_poreList.clear();
    _poreList.resize(pNo);
    _poresNo = pNo;
	
	for (int i = 0; i < pNo; i++)
	{
		_poreList[i].ductsList.clear();
		_poreList[i].poreDuctsList.clear();
		_poreList[i].prevPoreNumbers.clear();
		
		_poreList[i].existInNextGrid = false;
		_poreList[i].oldGridPercUsed = 0.0;
		_poreList[i].oldGridVolUsed = 0.0;
		_poreList[i].pBCtype = pore::noBC;
		_poreList[i].pBCvalue = 0.0;
		_poreList[i].isBCconservative = false;
		_poreList[i].pBCliquidFract = 1.0;
		_poreList[i].pIsFilled_prev = false;
		_poreList[i].pIsFilled_next = false;
		_poreList[i].pNumber = 0;
		_poreList[i].pPressure_prev = 0.0;
		_poreList[i].pPressure_next = 0.0;
		_poreList[i].pVolume = 0.0;
		_poreList[i].pVolume_next = 0.0;
		
		_poreList[i].isOnEdge = false;
		_poreList[i].edgeID = -1;
		_poreList[i].isNewPore = false;
		_poreList[i].isToSmooth = false;
		_poreList[i].dVol = 0.0;
		_poreList[i].doNotSolve = false;
		_poreList[i].avgChannelWidth = 0.0;
		
		_poreList[i].gasRe = 0.0;
		_poreList[i].liquidRe = 0.0;
		
		_poreList[i].sPointBoundEdge.setZero();
		_poreList[i].ePointBoundEdge.setZero();
		_poreList[i].gravityCenter.setZero();
		
		_poreList[i].setPoreFilledVolume_prev(0.0);
		_poreList[i].setPoreFilledVolume_next(0.0);
		
		_poreList[i].vertexes.resize(3);
		for (int j = 0; j < 3; j++) _poreList[i].vertexes[j].setZero();
		
		/* MULTI_PHASE FLOW */
		_poreList[i].alfaP_prev = 1.0;
		_poreList[i].alfaQ_prev = 0.0;
		_poreList[i].alfaP_next = 0.0;
		_poreList[i].alfaQ_next = 0.0;
		_poreList[i].ro_P_prev = 0.0;
		_poreList[i].ro_Q_prev = 0.0;
		_poreList[i].ro_P_next = 0.0;
		_poreList[i].ro_Q_next = 0.0;
		
		_poreList[i].isStartPore = false;
		_poreList[i].isOnStartPath = false;
		
		_poreList[i].gasVelocity = 0.0;
		_poreList[i].liquidVelocity = 0.0;
		
		_poreList[i].gasVelVector = Vector3r(0,0,0);
		_poreList[i].liquidVelVector = Vector3r(0,0,0);
		_poreList[i].velocityVector = Vector3r(0,0,0);
		_poreList[i].eff_velocityVector = Vector3r(0,0,0);
		
		// Thermal data
		_poreList[i].temperature_prev = 0.0;
		_poreList[i].temperature_next = 0.0;
		_poreList[i].neighbors.clear();
		_poreList[i].thermBCtype = pore::nothermalBC;
		_poreList[i].pBCthermalvalue = 0.0;
		_poreList[i].pBCthermalAirTemperature = 0.0;
		_poreList[i].pBCthermalConvectiveCoeff = 0.0;
		_poreList[i].gas_cp = 0.0;
		_poreList[i].gas_lambda = 0.0;
		_poreList[i].liquid_cp = 0.0;
		_poreList[i].liquid_lambda = 0.0;
		_poreList[i].prev_Energy = 0.0;
		_poreList[i].next_Energy = 0.0;
		
		_poreList[i].poreFace = nullptr;
		_poreList[i].Nu_number = 0.0;
		_poreList[i].energySource_S2S = 0.0;
		_poreList[i].diffusionEnergySource_S2S = 0.0;
		_poreList[i].fluidRe = 0.0;
		_poreList[i].capilPressure_prev = 0.0;
		_poreList[i].capilPressure_next = 0.0;
		
		
		_poreList[i].isArtifDuct = false;
		_poreList[i].artifDuctVector = Vector3r(0,0,0);
		_poreList[i].artifFluidVelocity = 0.0;
		_poreList[i].artifGasVelocity = 0.0;
		_poreList[i].artifLiquidVelocity = 0.0;
	}

    return err;
}


void poresystem::setPoreData(int pNo, Real pVol, std::vector< Eigen::Vector3d > vert)
{
	if (_poresNo > pNo)
	{
		_poreList[pNo].pNumber = pNo;
		_poreList[pNo].pVolume = pVol;
		_poreList[pNo].pBCvalue = 0.0;
		_poreList[pNo].pBCliquidFract = 1.0;
		_poreList[pNo].pIsFilled_prev = false;
		_poreList[pNo].pBCtype = pore::noBC;
		_poreList[pNo].isBCconservative = false;
		_poreList[pNo].pPressure_prev = 0.0;
		
		_poreList[pNo].oldGridVolUsed = 0.0;
		_poreList[pNo].pVolume_next = pVol;
		_poreList[pNo].pPressure_next = 0.0;
		_poreList[pNo].pIsFilled_next = false;
		_poreList[pNo].existInNextGrid = false;
		
		_poreList[pNo].isOnEdge = false;
		_poreList[pNo].edgeID = -1;
		_poreList[pNo].isNewPore = false;
		_poreList[pNo].isToSmooth = false;
		_poreList[pNo].dVol = 0.0;
		_poreList[pNo].doNotSolve = false;
		_poreList[pNo].avgChannelWidth = 0.0;
		
		_poreList[pNo].gasRe = 0.0;
		_poreList[pNo].liquidRe = 0.0;
		
		_poreList[pNo].sPointBoundEdge.setZero();
		_poreList[pNo].ePointBoundEdge.setZero();
		_poreList[pNo].gravityCenter.setZero();
		
		_poreList[pNo].setPoreFilledVolume_prev(0.0);
		_poreList[pNo].setPoreFilledVolume_next(0.0);
		
		_poreList[pNo].vertexes.resize(3);
		_poreList[pNo].vertexes = vert;
		
		/* MULTI_PHASE FLOW */
		_poreList[pNo].alfaP_prev = 1.0;
		_poreList[pNo].alfaQ_prev = 0.0;
		_poreList[pNo].alfaP_next = 0.0;
		_poreList[pNo].alfaQ_next = 0.0;
		_poreList[pNo].ro_P_prev = 0.0;
		_poreList[pNo].ro_Q_prev = 0.0;
		_poreList[pNo].ro_P_next = 0.0;
		_poreList[pNo].ro_Q_next = 0.0;
		
		_poreList[pNo].isStartPore = false;
		_poreList[pNo].isOnStartPath = false;
		
		_poreList[pNo].gasVelocity = 0.0;
		_poreList[pNo].liquidVelocity = 0.0;
		
		_poreList[pNo].gasVelVector = Vector3r(0,0,0);
		_poreList[pNo].liquidVelVector = Vector3r(0,0,0);
		_poreList[pNo].velocityVector = Vector3r(0,0,0);
		_poreList[pNo].eff_velocityVector = Vector3r(0,0,0);
		
		// Thermal data
		_poreList[pNo].temperature_prev = 0.0;
		_poreList[pNo].temperature_next = 0.0;
		_poreList[pNo].neighbors.clear();
		_poreList[pNo].thermBCtype = pore::nothermalBC;
		_poreList[pNo].pBCthermalvalue = 0.0;
		_poreList[pNo].pBCthermalAirTemperature = 0.0;
		_poreList[pNo].pBCthermalConvectiveCoeff = 0.0;
		_poreList[pNo].gas_cp = 0.0;
		_poreList[pNo].gas_lambda = 0.0;
		_poreList[pNo].liquid_cp = 0.0;
		_poreList[pNo].liquid_lambda = 0.0;
		_poreList[pNo].prev_Energy = 0.0;
		_poreList[pNo].next_Energy = 0.0;
		
		_poreList[pNo].poreFace = nullptr;
		_poreList[pNo].Nu_number = 0.0;
		_poreList[pNo].energySource_S2S = 0.0;
		_poreList[pNo].diffusionEnergySource_S2S = 0.0;
		_poreList[pNo].fluidRe = 0.0;
		
		_poreList[pNo].capilPressure_prev = 0.0;
		_poreList[pNo].capilPressure_next = 0.0;
		
		
		_poreList[pNo].isArtifDuct = false;
		_poreList[pNo].artifDuctVector = Vector3r(0,0,0);
		_poreList[pNo].artifFluidVelocity = 0.0;
		_poreList[pNo].artifGasVelocity = 0.0;
		_poreList[pNo].artifLiquidVelocity = 0.0;
	}
}


void poresystem::setPoreData(int pNo, Face_handle_2D face, Real pVol, bool isOnEd)
{
	if (_poresNo > pNo)
	{
		_poreList[pNo].pNumber = pNo;
		_poreList[pNo].pVolume = pVol;
		_poreList[pNo].pBCvalue = 0.0;
		_poreList[pNo].pBCliquidFract = 1.0;
		_poreList[pNo].pIsFilled_prev = false;
		_poreList[pNo].pBCtype = pore::noBC;
		_poreList[pNo].isBCconservative = false;
		_poreList[pNo].pPressure_prev = 0.0;
		
		_poreList[pNo].oldGridVolUsed = 0.0;
		_poreList[pNo].pVolume_next = pVol;
		_poreList[pNo].pPressure_next = 0.0;
		_poreList[pNo].pIsFilled_next = false;
		_poreList[pNo].existInNextGrid = false;
		
		_poreList[pNo].isOnEdge = isOnEd;
		_poreList[pNo].edgeID = -1;
		_poreList[pNo].isNewPore = false;
		_poreList[pNo].isToSmooth = false;
		_poreList[pNo].dVol = 0.0;
		_poreList[pNo].doNotSolve = false;
		_poreList[pNo].avgChannelWidth = 0.0;
		
		_poreList[pNo].gasRe = 0.0;
		_poreList[pNo].liquidRe = 0.0;
		
		_poreList[pNo].sPointBoundEdge.setZero();
		_poreList[pNo].ePointBoundEdge.setZero();
		_poreList[pNo].gravityCenter.setZero();
		
		_poreList[pNo].setPoreFilledVolume_prev(0.0);
		_poreList[pNo].setPoreFilledVolume_next(0.0);
		
		_poreList[pNo].vertexes.resize(3);
		for (int j = 0; j < 3; j++) _poreList[pNo].vertexes[j].setZero();
		
		/* MULTI_PHASE FLOW */
		_poreList[pNo].alfaP_prev = 1.0;
		_poreList[pNo].alfaQ_prev = 0.0;
		_poreList[pNo].alfaP_next = 0.0;
		_poreList[pNo].alfaQ_next = 0.0;
		_poreList[pNo].ro_P_prev = 0.0;
		_poreList[pNo].ro_Q_prev = 0.0;
		_poreList[pNo].ro_P_next = 0.0;
		_poreList[pNo].ro_Q_next = 0.0;
		
		_poreList[pNo].isStartPore = false;
		_poreList[pNo].isOnStartPath = false;
		
		_poreList[pNo].gasVelocity = 0.0;
		_poreList[pNo].liquidVelocity = 0.0;
		
		_poreList[pNo].gasVelVector = Vector3r(0,0,0);
		_poreList[pNo].liquidVelVector = Vector3r(0,0,0);
		_poreList[pNo].velocityVector = Vector3r(0,0,0);
		_poreList[pNo].eff_velocityVector = Vector3r(0,0,0);
		
		// Thermal data
		_poreList[pNo].temperature_prev = 0.0;
		_poreList[pNo].temperature_next = 0.0;
		_poreList[pNo].neighbors.clear();
		_poreList[pNo].thermBCtype = pore::nothermalBC;
		_poreList[pNo].pBCthermalvalue = 0.0;
		_poreList[pNo].pBCthermalAirTemperature = 0.0;
		_poreList[pNo].pBCthermalConvectiveCoeff = 0.0;
		_poreList[pNo].gas_cp = 0.0;
		_poreList[pNo].gas_lambda = 0.0;
		_poreList[pNo].liquid_cp = 0.0;
		_poreList[pNo].liquid_lambda = 0.0;
		_poreList[pNo].prev_Energy = 0.0;
		_poreList[pNo].next_Energy = 0.0;
		
		_poreList[pNo].poreFace = face;
		_poreList[pNo].Nu_number = 0.0;
		_poreList[pNo].energySource_S2S = 0.0;
		_poreList[pNo].diffusionEnergySource_S2S = 0.0;
		_poreList[pNo].fluidRe = 0.0;
		
		_poreList[pNo].capilPressure_prev = 0.0;
		_poreList[pNo].capilPressure_next = 0.0;
		
		
		_poreList[pNo].isArtifDuct = false;
		_poreList[pNo].artifDuctVector = Vector3r(0,0,0);
		_poreList[pNo].artifFluidVelocity = 0.0;
		_poreList[pNo].artifGasVelocity = 0.0;
		_poreList[pNo].artifLiquidVelocity = 0.0;
	}
}


void poresystem::setPoreData(int pNo, Face_handle_2D face, Real pVol, bool isOnEd, Eigen::Vector3d cGravity, std::vector< Eigen::Vector3d > vert)
{
	if (_poresNo > pNo)
	{
		_poreList[pNo].pNumber = pNo;
		_poreList[pNo].pVolume = pVol;
		_poreList[pNo].pBCvalue = 0.0;
		_poreList[pNo].isBCconservative = false;
		_poreList[pNo].pBCliquidFract = 1.0;
		_poreList[pNo].pIsFilled_prev = false;
		_poreList[pNo].pBCtype = pore::noBC;
		_poreList[pNo].pPressure_prev = 0.0;
		
		_poreList[pNo].oldGridVolUsed = 0.0;
		_poreList[pNo].pVolume_next = pVol;
		_poreList[pNo].pPressure_next = 0.0;
		_poreList[pNo].pIsFilled_next = false;
		_poreList[pNo].existInNextGrid = false;
		
		_poreList[pNo].isOnEdge = isOnEd;
		_poreList[pNo].edgeID = -1;
		_poreList[pNo].isNewPore = false;
		_poreList[pNo].isToSmooth = false;
		_poreList[pNo].dVol = 0.0;
		_poreList[pNo].doNotSolve = false;
		_poreList[pNo].avgChannelWidth = 0.0;
		
		_poreList[pNo].gasRe = 0.0;
		_poreList[pNo].liquidRe = 0.0;
		
		_poreList[pNo].sPointBoundEdge.setZero();
		_poreList[pNo].ePointBoundEdge.setZero();
		_poreList[pNo].gravityCenter = cGravity;
		
		_poreList[pNo].setPoreFilledVolume_prev(0.0);
		_poreList[pNo].setPoreFilledVolume_next(0.0);
		
		_poreList[pNo].vertexes.resize(3);
		_poreList[pNo].vertexes = vert;
		
		/* MULTI_PHASE FLOW */
		_poreList[pNo].alfaP_prev = 1.0;
		_poreList[pNo].alfaQ_prev = 0.0;
		_poreList[pNo].alfaP_next = 0.0;
		_poreList[pNo].alfaQ_next = 0.0;
		_poreList[pNo].ro_P_prev = 0.0;
		_poreList[pNo].ro_Q_prev = 0.0;
		_poreList[pNo].ro_P_next = 0.0;
		_poreList[pNo].ro_Q_next = 0.0;
		
		_poreList[pNo].isStartPore = false;
		_poreList[pNo].isOnStartPath = false;
		
		_poreList[pNo].gasVelocity = 0.0;
		_poreList[pNo].liquidVelocity = 0.0;
		
		_poreList[pNo].gasVelVector = Vector3r(0,0,0);
		_poreList[pNo].liquidVelVector = Vector3r(0,0,0);
		_poreList[pNo].velocityVector = Vector3r(0,0,0);
		_poreList[pNo].eff_velocityVector = Vector3r(0,0,0);
		
		// Thermal data
		_poreList[pNo].temperature_prev = 0.0;
		_poreList[pNo].temperature_next = 0.0;
		_poreList[pNo].neighbors.clear();
		_poreList[pNo].thermBCtype = pore::nothermalBC;
		_poreList[pNo].pBCthermalvalue = 0.0;
		_poreList[pNo].pBCthermalAirTemperature = 0.0;
		_poreList[pNo].pBCthermalConvectiveCoeff = 0.0;
		_poreList[pNo].gas_cp = 0.0;
		_poreList[pNo].gas_lambda = 0.0;
		_poreList[pNo].liquid_cp = 0.0;
		_poreList[pNo].liquid_lambda = 0.0;
		_poreList[pNo].prev_Energy = 0.0;
		_poreList[pNo].next_Energy = 0.0;
		
		_poreList[pNo].poreFace = face;
		_poreList[pNo].Nu_number = 0.0;
		_poreList[pNo].energySource_S2S = 0.0;
		_poreList[pNo].diffusionEnergySource_S2S = 0.0;
		_poreList[pNo].fluidRe = 0.0;
		
		_poreList[pNo].capilPressure_prev = 0.0;
		_poreList[pNo].capilPressure_next = 0.0;
		
		
		_poreList[pNo].isArtifDuct = false;
		_poreList[pNo].artifDuctVector = Vector3r(0,0,0);
		_poreList[pNo].artifFluidVelocity = 0.0;
		_poreList[pNo].artifGasVelocity = 0.0;
		_poreList[pNo].artifLiquidVelocity = 0.0;
	}
}


void poresystem::setPoreData(int pNo, Face_handle_2D face, Real pVol, bool isOnEd, int eID, Eigen::Vector3d sBound, Eigen::Vector3d eBound, Eigen::Vector3d cGravity, std::vector< Eigen::Vector3d > vert)
{
	if (_poresNo > pNo)
	{
		_poreList[pNo].pNumber = pNo;
		_poreList[pNo].pVolume = pVol;
		_poreList[pNo].pBCvalue = 0.0;
		_poreList[pNo].isBCconservative = false;
		_poreList[pNo].pBCliquidFract = 1.0;
		_poreList[pNo].pIsFilled_prev = false;
		_poreList[pNo].pBCtype = pore::noBC;
		_poreList[pNo].pPressure_prev = 0.0;
		
		_poreList[pNo].oldGridVolUsed = 0.0;
		_poreList[pNo].pVolume_next = pVol;
		_poreList[pNo].pPressure_next = 0.0;
		_poreList[pNo].pIsFilled_next = false;
		_poreList[pNo].existInNextGrid = false;
		
		_poreList[pNo].isOnEdge = isOnEd;
		_poreList[pNo].edgeID = eID;
		_poreList[pNo].isNewPore = false;
		_poreList[pNo].isToSmooth = false;
		_poreList[pNo].dVol = 0.0;
		_poreList[pNo].doNotSolve = false;
		_poreList[pNo].avgChannelWidth = 0.0;
		
		_poreList[pNo].gasRe = 0.0;
		_poreList[pNo].liquidRe = 0.0;
		
		_poreList[pNo].sPointBoundEdge = sBound;
		_poreList[pNo].ePointBoundEdge = eBound;
		_poreList[pNo].gravityCenter = cGravity;
		
		_poreList[pNo].setPoreFilledVolume_prev(0.0);
		_poreList[pNo].setPoreFilledVolume_next(0.0);
		
		_poreList[pNo].vertexes.resize(3);
		_poreList[pNo].vertexes = vert;
		
		/* MULTI_PHASE FLOW */
		_poreList[pNo].alfaP_prev = 1.0;
		_poreList[pNo].alfaQ_prev = 0.0;
		_poreList[pNo].alfaP_next = 0.0;
		_poreList[pNo].alfaQ_next = 0.0;
		_poreList[pNo].ro_P_prev = 0.0;
		_poreList[pNo].ro_Q_prev = 0.0;
		_poreList[pNo].ro_P_next = 0.0;
		_poreList[pNo].ro_Q_next = 0.0;
		
		_poreList[pNo].isStartPore = false;
		_poreList[pNo].isOnStartPath = false;
		
		_poreList[pNo].gasVelocity = 0.0;
		_poreList[pNo].liquidVelocity = 0.0;
		
		_poreList[pNo].gasVelVector = Vector3r(0,0,0);
		_poreList[pNo].liquidVelVector = Vector3r(0,0,0);
		_poreList[pNo].velocityVector = Vector3r(0,0,0);
		_poreList[pNo].eff_velocityVector = Vector3r(0,0,0);
		
		// Thermal data
		_poreList[pNo].temperature_prev = 0.0;
		_poreList[pNo].temperature_next = 0.0;
		_poreList[pNo].neighbors.clear();
		_poreList[pNo].thermBCtype = pore::nothermalBC;
		_poreList[pNo].pBCthermalvalue = 0.0;
		_poreList[pNo].pBCthermalAirTemperature = 0.0;
		_poreList[pNo].pBCthermalConvectiveCoeff = 0.0;
		_poreList[pNo].gas_cp = 0.0;
		_poreList[pNo].gas_lambda = 0.0;
		_poreList[pNo].liquid_cp = 0.0;
		_poreList[pNo].liquid_lambda = 0.0;
		_poreList[pNo].prev_Energy = 0.0;
		_poreList[pNo].next_Energy = 0.0;
		
		_poreList[pNo].poreFace = face;
		_poreList[pNo].Nu_number = 0.0;
		_poreList[pNo].energySource_S2S = 0.0;
		_poreList[pNo].diffusionEnergySource_S2S = 0.0;
		_poreList[pNo].fluidRe = 0.0;
		
		_poreList[pNo].capilPressure_prev = 0.0;
		_poreList[pNo].capilPressure_next = 0.0;
		
		
		_poreList[pNo].isArtifDuct = false;
		_poreList[pNo].artifDuctVector = Vector3r(0,0,0);
		_poreList[pNo].artifFluidVelocity = 0.0;
		_poreList[pNo].artifGasVelocity = 0.0;
		_poreList[pNo].artifLiquidVelocity = 0.0;
	}
}


void poresystem::setPoreData(int pNo, Face_handle_2D face, Real pVol, pore::pType pBCtype, Real pBCval, std::vector< Eigen::Vector3d > vert)
{
	if (_poresNo > pNo)
	{
		_poreList[pNo].pNumber = pNo;
		_poreList[pNo].pVolume = pVol;
		_poreList[pNo].pBCvalue = pBCval;
		_poreList[pNo].isBCconservative = false;
		_poreList[pNo].pBCliquidFract = 1.0;
		_poreList[pNo].pIsFilled_prev = false;
		_poreList[pNo].pBCtype = pBCtype;
		_poreList[pNo].pPressure_prev = 0.0;
		
		_poreList[pNo].oldGridVolUsed = 0.0;
		_poreList[pNo].pVolume_next = pVol;
		_poreList[pNo].pPressure_next = 0.0;
		_poreList[pNo].pIsFilled_next = false;
		_poreList[pNo].existInNextGrid = false;
		
		if (pBCtype == pore::periodicBC)
			_poreList[pNo].isOnEdge = true;
		else
			_poreList[pNo].isOnEdge = false;
		
		
		_poreList[pNo].edgeID = -1;
		_poreList[pNo].isNewPore = false;
		_poreList[pNo].isToSmooth = false;
		_poreList[pNo].dVol = 0.0;
		_poreList[pNo].doNotSolve = false;
		_poreList[pNo].avgChannelWidth = 0.0;
		
		_poreList[pNo].gasRe = 0.0;
		_poreList[pNo].liquidRe = 0.0;
		
		_poreList[pNo].sPointBoundEdge.setZero();
		_poreList[pNo].ePointBoundEdge.setZero();
		_poreList[pNo].gravityCenter.setZero();
		
		_poreList[pNo].setPoreFilledVolume_prev(0.0);
		_poreList[pNo].setPoreFilledVolume_next(0.0);
		
		_poreList[pNo].vertexes.resize(3);
		_poreList[pNo].vertexes = vert;
		
		/* MULTI_PHASE FLOW */
		_poreList[pNo].alfaP_prev = 1.0;
		_poreList[pNo].alfaQ_prev = 0.0;
		_poreList[pNo].alfaP_next = 0.0;
		_poreList[pNo].alfaQ_next = 0.0;
		_poreList[pNo].ro_P_prev = 0.0;
		_poreList[pNo].ro_Q_prev = 0.0;
		_poreList[pNo].ro_P_next = 0.0;
		_poreList[pNo].ro_Q_next = 0.0;
		
		_poreList[pNo].isStartPore = false;
		_poreList[pNo].isOnStartPath = false;
		
		_poreList[pNo].gasVelocity = 0.0;
		_poreList[pNo].liquidVelocity = 0.0;
		
		_poreList[pNo].gasVelVector = Vector3r(0,0,0);
		_poreList[pNo].liquidVelVector = Vector3r(0,0,0);
		_poreList[pNo].velocityVector = Vector3r(0,0,0);
		_poreList[pNo].eff_velocityVector = Vector3r(0,0,0);
		
		// Thermal data
		_poreList[pNo].temperature_prev = 0.0;
		_poreList[pNo].temperature_next = 0.0;
		_poreList[pNo].neighbors.clear();
		_poreList[pNo].thermBCtype = pore::nothermalBC;
		_poreList[pNo].pBCthermalvalue = 0.0;
		_poreList[pNo].pBCthermalAirTemperature = 0.0;
		_poreList[pNo].pBCthermalConvectiveCoeff = 0.0;
		_poreList[pNo].gas_cp = 0.0;
		_poreList[pNo].gas_lambda = 0.0;
		_poreList[pNo].liquid_cp = 0.0;
		_poreList[pNo].liquid_lambda = 0.0;
		_poreList[pNo].prev_Energy = 0.0;
		_poreList[pNo].next_Energy = 0.0;
		
		_poreList[pNo].poreFace = face;
		_poreList[pNo].Nu_number = 0.0;
		_poreList[pNo].energySource_S2S = 0.0;
		_poreList[pNo].diffusionEnergySource_S2S = 0.0;
		_poreList[pNo].fluidRe = 0.0;
		
		_poreList[pNo].capilPressure_prev = 0.0;
		_poreList[pNo].capilPressure_next = 0.0;
		
		
		_poreList[pNo].isArtifDuct = false;
		_poreList[pNo].artifDuctVector = Vector3r(0,0,0);
		_poreList[pNo].artifFluidVelocity = 0.0;
		_poreList[pNo].artifGasVelocity = 0.0;
		_poreList[pNo].artifLiquidVelocity = 0.0;
	}
}


void poresystem::setPoreData(int pNo, Face_handle_2D face, Real pVol, pore::pType pBCtype, Real pBCval, bool isOnEd, std::vector< Eigen::Vector3d > vert)
{
	if (_poresNo > pNo)
	{
		_poreList[pNo].pNumber = pNo;
		_poreList[pNo].pVolume = pVol;
		_poreList[pNo].pBCvalue = pBCval;
		_poreList[pNo].isBCconservative = false;
		_poreList[pNo].pBCliquidFract = 1.0;
		_poreList[pNo].pIsFilled_prev = false;
		_poreList[pNo].pBCtype = pBCtype;
		_poreList[pNo].pPressure_prev = 0.0;
		
		_poreList[pNo].oldGridVolUsed = 0.0;
		_poreList[pNo].pVolume_next = pVol;
		_poreList[pNo].pPressure_next = 0.0;
		_poreList[pNo].pIsFilled_next = false;
		_poreList[pNo].existInNextGrid = false;
		
		if (pBCtype == pore::periodicBC)
			_poreList[pNo].isOnEdge = true;
		else
			_poreList[pNo].isOnEdge = isOnEd;
		
		_poreList[pNo].edgeID = -1;
		_poreList[pNo].isNewPore = false;
		_poreList[pNo].isToSmooth = false;
		_poreList[pNo].dVol = 0.0;
		_poreList[pNo].doNotSolve = false;
		_poreList[pNo].avgChannelWidth = 0.0;
		
		_poreList[pNo].gasRe = 0.0;
		_poreList[pNo].liquidRe = 0.0;
		
		_poreList[pNo].sPointBoundEdge.setZero();
		_poreList[pNo].ePointBoundEdge.setZero();
		_poreList[pNo].gravityCenter.setZero();
		
		_poreList[pNo].setPoreFilledVolume_prev(0.0);
		_poreList[pNo].setPoreFilledVolume_next(0.0);
		
		_poreList[pNo].vertexes.resize(3);
		_poreList[pNo].vertexes = vert;
		
		/* MULTI_PHASE FLOW */
		_poreList[pNo].alfaP_prev = 1.0;
		_poreList[pNo].alfaQ_prev = 0.0;
		_poreList[pNo].alfaP_next = 0.0;
		_poreList[pNo].alfaQ_next = 0.0;
		_poreList[pNo].ro_P_prev = 0.0;
		_poreList[pNo].ro_Q_prev = 0.0;
		_poreList[pNo].ro_P_next = 0.0;
		_poreList[pNo].ro_Q_next = 0.0;
		
		_poreList[pNo].isStartPore = false;
		_poreList[pNo].isOnStartPath = false;
		
		_poreList[pNo].gasVelocity = 0.0;
		_poreList[pNo].liquidVelocity = 0.0;
		
		_poreList[pNo].gasVelVector = Vector3r(0,0,0);
		_poreList[pNo].liquidVelVector = Vector3r(0,0,0);
		_poreList[pNo].velocityVector = Vector3r(0,0,0);
		_poreList[pNo].eff_velocityVector = Vector3r(0,0,0);
		
		// Thermal data
		_poreList[pNo].temperature_prev = 0.0;
		_poreList[pNo].temperature_next = 0.0;
		_poreList[pNo].neighbors.clear();
		_poreList[pNo].thermBCtype = pore::nothermalBC;
		_poreList[pNo].pBCthermalvalue = 0.0;
		_poreList[pNo].pBCthermalAirTemperature = 0.0;
		_poreList[pNo].pBCthermalConvectiveCoeff = 0.0;
		_poreList[pNo].gas_cp = 0.0;
		_poreList[pNo].gas_lambda = 0.0;
		_poreList[pNo].liquid_cp = 0.0;
		_poreList[pNo].liquid_lambda = 0.0;
		_poreList[pNo].prev_Energy = 0.0;
		_poreList[pNo].next_Energy = 0.0;
		
		_poreList[pNo].poreFace = face;
		_poreList[pNo].Nu_number = 0.0;
		_poreList[pNo].energySource_S2S = 0.0;
		_poreList[pNo].diffusionEnergySource_S2S = 0.0;
		_poreList[pNo].fluidRe = 0.0;
		
		_poreList[pNo].capilPressure_prev = 0.0;
		_poreList[pNo].capilPressure_next = 0.0;
		
		
		_poreList[pNo].isArtifDuct = false;
		_poreList[pNo].artifDuctVector = Vector3r(0,0,0);
		_poreList[pNo].artifFluidVelocity = 0.0;
		_poreList[pNo].artifGasVelocity = 0.0;
		_poreList[pNo].artifLiquidVelocity = 0.0;
	}
}


void poresystem::setPoreData(int pNo, Face_handle_2D face, Real pVol, pore::pType pBCtype, Real pBCval, bool isOnEd, int eID, Eigen::Vector3d sBound, Eigen::Vector3d eBound, Eigen::Vector3d cGravity, std::vector< Eigen::Vector3d > vert, Real lFract, bool isCons)
{
	if (_poresNo > pNo)
	{
		_poreList[pNo].pNumber = pNo;
		_poreList[pNo].pVolume = pVol;
		_poreList[pNo].pBCvalue = pBCval;
		_poreList[pNo].isBCconservative = isCons;
		_poreList[pNo].pBCliquidFract = lFract;
		_poreList[pNo].pIsFilled_prev = false;
		_poreList[pNo].pBCtype = pBCtype;
		_poreList[pNo].pPressure_prev = 0.0;
		
		_poreList[pNo].oldGridVolUsed = 0.0;
		_poreList[pNo].pVolume_next = pVol;
		_poreList[pNo].pPressure_next = 0.0;
		_poreList[pNo].pIsFilled_next = false;
		_poreList[pNo].existInNextGrid = false;
		
		if (pBCtype == pore::periodicBC)
			_poreList[pNo].isOnEdge = true;
		else
			_poreList[pNo].isOnEdge = isOnEd;
		
		_poreList[pNo].edgeID = eID;
		_poreList[pNo].isNewPore = false;
		_poreList[pNo].isToSmooth = false;
		_poreList[pNo].dVol = 0.0;
		_poreList[pNo].doNotSolve = false;
		_poreList[pNo].avgChannelWidth = 0.0;
		
		_poreList[pNo].gasRe = 0.0;
		_poreList[pNo].liquidRe = 0.0;
		
		_poreList[pNo].sPointBoundEdge = sBound;
		_poreList[pNo].ePointBoundEdge = eBound;
		_poreList[pNo].gravityCenter = cGravity;
		
		_poreList[pNo].setPoreFilledVolume_prev(0.0);
		_poreList[pNo].setPoreFilledVolume_next(0.0);
		
		_poreList[pNo].vertexes.resize(3);
		_poreList[pNo].vertexes = vert;
		
		/* MULTI_PHASE FLOW */
		_poreList[pNo].alfaP_prev = 1.0;
		_poreList[pNo].alfaQ_prev = 0.0;
		_poreList[pNo].alfaP_next = 0.0;
		_poreList[pNo].alfaQ_next = 0.0;
		_poreList[pNo].ro_P_prev = 0.0;
		_poreList[pNo].ro_Q_prev = 0.0;
		_poreList[pNo].ro_P_next = 0.0;
		_poreList[pNo].ro_Q_next = 0.0;
		
		_poreList[pNo].isStartPore = false;
		_poreList[pNo].isOnStartPath = false;
		
		_poreList[pNo].gasVelocity = 0.0;
		_poreList[pNo].liquidVelocity = 0.0;
		
		_poreList[pNo].gasVelVector = Vector3r(0,0,0);
		_poreList[pNo].liquidVelVector = Vector3r(0,0,0);
		_poreList[pNo].velocityVector = Vector3r(0,0,0);
		_poreList[pNo].eff_velocityVector = Vector3r(0,0,0);
		
		// Thermal data
		_poreList[pNo].temperature_prev = 0.0;
		_poreList[pNo].temperature_next = 0.0;
		_poreList[pNo].neighbors.clear();
		_poreList[pNo].thermBCtype = pore::nothermalBC;
		_poreList[pNo].pBCthermalvalue = 0.0;
		_poreList[pNo].pBCthermalAirTemperature = 0.0;
		_poreList[pNo].pBCthermalConvectiveCoeff = 0.0;
		_poreList[pNo].gas_cp = 0.0;
		_poreList[pNo].gas_lambda = 0.0;
		_poreList[pNo].liquid_cp = 0.0;
		_poreList[pNo].liquid_lambda = 0.0;
		_poreList[pNo].prev_Energy = 0.0;
		_poreList[pNo].next_Energy = 0.0;
		
		_poreList[pNo].poreFace = face;
		_poreList[pNo].Nu_number = 0.0;
		_poreList[pNo].energySource_S2S = 0.0;
		_poreList[pNo].diffusionEnergySource_S2S = 0.0;
		_poreList[pNo].fluidRe = 0.0;
		
		_poreList[pNo].capilPressure_prev = 0.0;
		_poreList[pNo].capilPressure_next = 0.0;
		
		
		_poreList[pNo].isArtifDuct = false;
		_poreList[pNo].artifDuctVector = Vector3r(0,0,0);
		_poreList[pNo].artifFluidVelocity = 0.0;
		_poreList[pNo].artifGasVelocity = 0.0;
		_poreList[pNo].artifLiquidVelocity = 0.0;
	}
}


void poresystem::setPoreVertexes(int pNo, std::vector< Eigen::Vector3d > vert)
{
	_poreList[pNo].vertexes = vert;
}


std::vector< Eigen::Vector3d > poresystem::getPoreVertexes(int pNo)
{
	return _poreList[pNo].vertexes;
}


pore poresystem::getPoreAccess(int pNo)
{
    return _poreList[pNo];
}


void poresystem::setPoreAvgPressure_prev(int pNo, Real pPress)
{
	if (_poresNo > pNo)
		_poreList[pNo].pPressure_prev = pPress;
}


Real poresystem::getPoreAvgPressure_prev(int pNo)
{
	if (_poresNo > pNo)
		return _poreList[pNo].pPressure_prev;
	else return 0.0;
}


void poresystem::setPoreAvgPressure_next(int pNo, Real pPress)
{
	if (_poresNo > pNo)
		_poreList[pNo].pPressure_next = pPress;
}


Real poresystem::getPoreAvgPressure_next(int pNo)
{
	if (_poresNo > pNo)
		return _poreList[pNo].pPressure_next;
	else return 0.0;
}


Real poresystem::getPoreVolume(int pNo)
{
	if (_poresNo > pNo)
		return _poreList[pNo].pVolume;
	else return 0.0;
}


void poresystem::setFilledVolume_prev(int pNo, Real pFilledVol)
{
	if (_poresNo > pNo)
		_poreList[pNo].setPoreFilledVolume_prev(pFilledVol);
}


void poresystem::addFilledVolume_prev(int pNo, Real pFilledVol)
{
	if (_poresNo > pNo)
		_poreList[pNo].addPoreFilledVolume_prev(pFilledVol);
}


void poresystem::setFilledVolume_next(int pNo, Real pFilledVol)
{
	if (_poresNo > pNo)
		_poreList[pNo].setPoreFilledVolume_next(pFilledVol);
}


void poresystem::addFilledVolume_next(int pNo, Real pFilledVol)
{
	if (_poresNo > pNo)
		_poreList[pNo].addPoreFilledVolume_next(pFilledVol);
}


Real poresystem::getFilledVolume_next(int pNo)
{
	if (_poresNo > pNo)
		return _poreList[pNo].getPoreFilledVolume_next();
	else return 0.0;
}


Real poresystem::getFilledVolume_prev(int pNo)
{
	if (_poresNo > pNo)
		return _poreList[pNo].getPoreFilledVolume_prev();
	else return 0.0;
}


Real poresystem::getFilledPercent_next(int pNo)
{
	if (_poresNo > pNo)
		return _poreList[pNo].getPoreFilledPercent_next();
	else return 0.0;
}


Real poresystem::getFilledPercent_prev(int pNo)
{
	if (_poresNo > pNo)
		return _poreList[pNo].getPoreFilledPercent_prev();
	else return 0.0;
}


bool poresystem::isPoreFilled(int pNo)
{
	if (_poresNo > pNo)
		return _poreList[pNo].pIsFilled_prev;
	else return false;
}


bool poresystem::isPoreFilled_next(int pNo)
{
	if (_poresNo > pNo)
		return _poreList[pNo].pIsFilled_next;
	else return false;
}


int poresystem::getNoPoresFilled_prev()
{
	int noPores = 0;
	
	for (std::vector<pore>::iterator currPore = _poreList.begin(); currPore != _poreList.end(); currPore++)
	{
		if (currPore->pIsFilled_prev)
			noPores++;
	}
	
	return noPores;
}


int poresystem::getNoPoresFilled_next()
{
	int noPores = 0;
	
	for (std::vector<pore>::iterator currPore = _poreList.begin(); currPore != _poreList.end(); currPore++)
	{
		if (currPore->pIsFilled_next)
			noPores++;
	}
	
	return noPores;
}


void poresystem::setPoreEvolStatus(int pNo, bool pStatus)
{
	if (_poresNo > pNo)
		_poreList[pNo].existInNextGrid = pStatus;
}


bool poresystem::getPoreEvolStatus(int pNo)
{
	if (_poresNo > pNo)
		return _poreList[pNo].existInNextGrid;
	else return false;
}


void poresystem::setPrevPoresToPore(int pNo, int prevPoreNo, Real evolVolume, pore::pEvolType pEvol)
{
	std::pair< int, std::pair<int, Real> > oldPore;
	
	if (_poresNo > pNo)
	{
		oldPore = std::pair< int, std::pair<int, Real> >( pEvol, std::make_pair(prevPoreNo, evolVolume) );
		_poreList[pNo].prevPoreNumbers.push_back( oldPore );
	}
}


void poresystem::addOldPoreVolumeTransf(int pNo, Real evolVolume)
{
	if (_poresNo > pNo)
	{
		_poreList[pNo].oldGridVolUsed += evolVolume;
		if (_poreList[pNo].oldGridVolUsed > 0.0)
			_poreList[pNo].oldGridPercUsed = _poreList[pNo].oldGridVolUsed / _poreList[pNo].pVolume;
		else
			_poreList[pNo].oldGridPercUsed = 0.0;
	}
}


Real poresystem::getOldPorePercVolumeTransf(int pNo)
{
	return _poreList[pNo].oldGridPercUsed;
}


Real poresystem::getOldPoresVolumeInPore(int pNo)
{
	Real prevPoresVolume = 0.0;
	
	for (std::vector< std::pair< int, std::pair<int, Real> > >::iterator it = _poreList[pNo].prevPoreNumbers.begin(); it != _poreList[pNo].prevPoreNumbers.end(); it++)
	{
		if (it->first == pore::fromPore)
			prevPoresVolume += it->second.second;
	}
	
	return prevPoresVolume;
}


void poresystem::setNewPoreInGridStatus(int pNo, bool isNew)
{
	_poreList[pNo].isNewPore = isNew;
}


bool poresystem::getNewPoreInGridStatus(int pNo)
{
	return _poreList[pNo].isNewPore;
}


void poresystem::setPoreSmoothingStatus(int pNo, bool toSmooth)
{
	_poreList[pNo].isToSmooth = toSmooth;
}


bool poresystem::getPoreSmoothingStatus(int pNo)
{
	return _poreList[pNo].isToSmooth;
}


void poresystem::setPoreVolumeChange(int pNo, Real dV)
{
	_poreList[pNo].dVol = dV;
	_poreList[pNo].pVolume_next = _poreList[pNo].pVolume + dV;
}


void poresystem::setDoNotSolvePore(int pNo, bool toSolve)
{
	_poreList[pNo].doNotSolve = toSolve;
}


bool poresystem::getDoNotSolvePore(int pNo)
{
	return _poreList[pNo].doNotSolve;
}


void poresystem::setAvgChannelWidth(int pNo, Real cWidth)
{
	_poreList[pNo].avgChannelWidth = cWidth;
}


Real poresystem::getAvgChannelWidth(int pNo)
{
	return _poreList[pNo].avgChannelWidth;
}


void poresystem::setStartPore(int pNo, bool sPore)
{
	_poreList[pNo].isStartPore = sPore;
}


bool poresystem::getStartPore(int pNo)
{
	return _poreList[pNo].isStartPore;
}


void poresystem::setPoreOnStartPath(int pNo, bool isOn)
{
	_poreList[pNo].isOnStartPath = isOn;
}


bool poresystem::getPoreOnStartPath(int pNo)
{
	return _poreList[pNo].isOnStartPath;
}


void poresystem::setPoreBoundaryCond(int pNo, pore::pType typeBC)
{
	_poreList[pNo].pBCtype = typeBC;
	_poreList[pNo].pBCvalue = 0.0;
}


bool poresystem::isNewPoreInGrid()
{
	bool isNew = false;
	
	
	for (int i = 0; i < _poresNo; i++)
	{
		if (_poreList[i].isNewPore)
		{
			isNew = true;
			break;
		}
	}
	
	return isNew;
}


void poresystem::setGasPoreVelocity(int pNo, Real vel)
{
	_poreList[pNo].gasVelocity = vel;
}


Real poresystem::getGasPoreVelocity(int pNo)
{
	return _poreList[pNo].gasVelocity;
}


void poresystem::setLiquidPoreVelocity(int pNo, Real vel)
{
	_poreList[pNo].liquidVelocity = vel;
}


Real poresystem::getLiquidPoreVelocity(int pNo)
{
	return _poreList[pNo].liquidVelocity;
}


pore::pType poresystem::getPoreBCtype(int pNo)
{
	return _poreList[pNo].pBCtype;
}


void poresystem::setPoreBCvalue(int pNo, Real valBC, bool isCons)
{
	_poreList[pNo].pBCvalue = valBC;
	_poreList[pNo].isBCconservative = isCons;
}


void poresystem::setPoreThermalBCvaluea(int pNo, pore::thermalBCtype tType, Real valBC, Real tTemp, Real tHeatTransCoeff)
{
	_poreList[pNo].thermBCtype = tType;
	_poreList[pNo].pBCthermalvalue = valBC;
	_poreList[pNo].pBCthermalAirTemperature = tTemp;
	_poreList[pNo].pBCthermalConvectiveCoeff = tHeatTransCoeff;
}


void poresystem::update_dVol(int pNo, Real newVol, Real dVol, std::vector< Eigen::Vector3d > vert)
{
	_poreList[pNo].pVolume = newVol - dVol;
	_poreList[pNo].pVolume_next = newVol;
	_poreList[pNo].dVol = dVol;
	_poreList[pNo].vertexes = vert;
}


void poresystem::setGasVelVector(int pNo, Vector3r vel)
{
	_poreList[pNo].gasVelVector = vel;
}





// ARTIFICIAL CHANNEL OPERATING FUNCTIONS ***********************************
void poresystem::setIsArtifDuct(int pNo, bool isArt)
{
	_poreList[pNo].isArtifDuct = isArt;
}


bool poresystem::getIsArtifDuct(int pNo)
{
	return _poreList[pNo].isArtifDuct;
}


void poresystem::setArtifDuctVector(int pNo, Vector3r artDuct)
{
	_poreList[pNo].artifDuctVector = artDuct;
}


Vector3r poresystem::getArtifDuctVector(int pNo)
{
	return _poreList[pNo].artifDuctVector;
}


void poresystem::setArtifGasVelocity(int pNo, Real artGasVel)
{
	_poreList[pNo].artifGasVelocity = artGasVel;
}


Real poresystem::getArtifGasVelocity(int pNo)
{
	return _poreList[pNo].artifGasVelocity;
}


void poresystem::setArtifLiquidVelocity(int pNo, Real artLiquidVel)
{
	_poreList[pNo].artifLiquidVelocity = artLiquidVel;
}


Real poresystem::getArtifLiquidVelocity(int pNo)
{
	return _poreList[pNo].artifLiquidVelocity;
}


void poresystem::setArtifFluidVelocity(int pNo, Real artFluidVel)
{
	_poreList[pNo].artifFluidVelocity = artFluidVel;
}


Real poresystem::getArtifFluidVelocity(int pNo)
{
	return _poreList[pNo].artifFluidVelocity;
}
// **************************************************************************





void poresystem::setLiquidVelVector(int pNo, Vector3r vel)
{
	_poreList[pNo].liquidVelVector = vel;
}


void poresystem::setVelocityVector(int pNo, Vector3r vel)
{
	_poreList[pNo].velocityVector = vel;
}


void poresystem::setEffVelocityVector(int pNo, Vector3r vel)
{
	_poreList[pNo].eff_velocityVector = vel;
}


Vector3r poresystem::getGasVelVector(int pNo)
{
	return _poreList[pNo].gasVelVector;
}


Vector3r poresystem::getLiquidVelVector(int pNo)
{
	return _poreList[pNo].liquidVelVector;
}


Vector3r poresystem::getVelocityVector(int pNo)
{
	return _poreList[pNo].velocityVector;
}


Vector3r poresystem::getEffVelocityVector(int pNo)
{
	return _poreList[pNo].eff_velocityVector;
}


void poresystem::setGasRe(int pNo, Real Re)
{
	_poreList[pNo].gasRe = Re;
}

void poresystem::setLiquidRe(int pNo, Real Re)
{
	_poreList[pNo].liquidRe = Re;
}


Real poresystem::getGasRe(int pNo)
{
	return _poreList[pNo].gasRe;
}


Real poresystem::getLiquidRe(int pNo)
{
	return _poreList[pNo].liquidRe;
}


void poresystem::setFluidRe(int pNo, Real Re)
{
	_poreList[pNo].fluidRe = Re;
}


Real poresystem::getFluidRe(int pNo)
{
	return _poreList[pNo].fluidRe;
}


void poresystem::setPoreNeighbors(int pNo, std::vector< std::pair<int, pore::connectType> > neighbors)
{
	_poreList[pNo].neighbors = neighbors;
}


void poresystem::addPoreNeighbor(int pNo, std::pair<int, pore::connectType> neighbor)
{
	_poreList[pNo].neighbors.push_back(neighbor);
}


Real poresystem::getPoreTemperature_prev(int pNo)
{
	return _poreList[pNo].temperature_prev;
}


Real poresystem::getPoreTemperature_next(int pNo)
{
	return _poreList[pNo].temperature_next;
}


void poresystem::setPoreTemperature_prev(int pNo, Real pTemperature)
{
	_poreList[pNo].temperature_prev = pTemperature;
}


void poresystem::setPoreTemperature_next(int pNo, Real pTemperature)
{
	_poreList[pNo].temperature_next = pTemperature;
}


void poresystem::setCapillaryPressure_prev(int pNo, Real press)
{
	_poreList[pNo].capilPressure_prev = press;
}


void poresystem::setCapillaryPressure_next(int pNo, Real press)
{
	_poreList[pNo].capilPressure_next = press;
}


Real poresystem::getCapillaryPressure_prev(int pNo)
{
	return _poreList[pNo].capilPressure_prev;
}


Real poresystem::getCapillaryPressure_next(int pNo)
{
	return _poreList[pNo].capilPressure_next;
}


Real poresystem::getPoreEnergy_prev(int pNo)
{
	return _poreList[pNo].prev_Energy;
}


Real poresystem::getPoreEnergy_next(int pNo)
{
	return _poreList[pNo].next_Energy;
}


void poresystem::setPoreEnergy_prev(int pNo, Real pEnergy)
{
	_poreList[pNo].prev_Energy = pEnergy;
}


void poresystem::setPoreEnergy_next(int pNo, Real pEnergy)
{
	_poreList[pNo].next_Energy = pEnergy;
}


void poresystem::setPoreHeatProperties(int pNo, Real gas_cp, Real gas_lambda, Real liquid_cp, Real liquid_lambda)
{
	_poreList[pNo].gas_cp = gas_cp;
	_poreList[pNo].gas_lambda = gas_lambda;
	_poreList[pNo].liquid_cp = liquid_cp;
	_poreList[pNo].liquid_lambda = liquid_lambda;
}


void poresystem::setEffLambda(int pNo, Real eLambda)
{
	_poreList[pNo].eff_lambda = eLambda;
}


Real poresystem::getEffLambda(int pNo)
{
	return _poreList[pNo].eff_lambda;
}


void poresystem::setNu_number(int pNo, Real enumber)
{
	_poreList[pNo].Nu_number = enumber;
}


Real poresystem::getLiquidCp(int pNo)
{
	return _poreList[pNo].liquid_cp;
}


Real poresystem::getLiquidLambda(int pNo)
{
	return _poreList[pNo].liquid_lambda;
}


Real poresystem::getGasCp(int pNo)
{
	return _poreList[pNo].gas_cp;
}


Real poresystem::getGasLambda(int pNo)
{
	return _poreList[pNo].gas_lambda;
}


void poresystem::setEnergySource(int pNo, Real eSource)
{
	_poreList[pNo].energySource_S2S = eSource;
}


void poresystem::setDeffusionEnergySource(int pNo, Real dSource)
{
	_poreList[pNo].diffusionEnergySource_S2S = dSource;
}


/* ************************************************************/
/* ************************************************************/
/* PORECONNECTS definitions ***********************************/


bool poresystem::setPoreConnectionsNo(int pcNo)
{
    bool err = false;


    _poreConnections.resize(pcNo);
    _poresConnNo = pcNo;
	
	for (int i = 0; i < pcNo; i++)
	{
		_poreConnections[i].chBCtype = poreconnects::noBC;
		
		_poreConnections[i].chCetroid.setZero();
		_poreConnections[i].startPoint.setZero();
		_poreConnections[i].endPoint.setZero();
		
		_poreConnections[i].chDOWNconnect = 0;
		_poreConnections[i].chLength = 0.0;
		_poreConnections[i].chNumber = -1;
		_poreConnections[i].chUPconnect = 0;
		_poreConnections[i].chWidth = 0.0;
		_poreConnections[i].valueBC = 0.0;
		_poreConnections[i].chBCtype = poreconnects::noBC;
		_poreConnections[i].isILLduct = false;
		_poreConnections[i].isDuctPathActive = true;
		_poreConnections[i].isUPconnActive = true;
		_poreConnections[i].isDOWNconnActive = true;
		_poreConnections[i].isConnectInPath = false;
		_poreConnections[i].isItPeakConncetion = false;
		
		_poreConnections[i].avgPressure_next = 0.0;
		_poreConnections[i].avgPressure_prev  = 0.0;
		_poreConnections[i].avgShearStress_prev = 0.0;
		_poreConnections[i].avgShearStress_next = 0.0;
		
		_poreConnections[i].ductBetween2Spheres = false;
		
		_poreConnections[i].isApertureCorrected = false;
		
		_poreConnections[i].gasVelocity_prev = 0.0;
		_poreConnections[i].gasVelocity_next = 0.0;
		_poreConnections[i].liquidVelocity_prev = 0.0;
		_poreConnections[i].liquidVelocity_next = 0.0;
		_poreConnections[i].fluidPhase_prev = poreconnects::liquid;
		_poreConnections[i].fluidPhase_next = poreconnects::liquid;
		_poreConnections[i].gasNumbRe_prev = 0.0;
		_poreConnections[i].gasNumbRe_next = 0.0;
		_poreConnections[i].liquidNumbRe_prev = 0.0;
		_poreConnections[i].liquidNumbRe_next = 0.0;
		_poreConnections[i].contForce = 0.0;
		_poreConnections[i].contStress = 0.0;
		_poreConnections[i].contArea = 0.0;
		_poreConnections[i].fluidNumbRe_prev = 0.0;
		_poreConnections[i].fluidNumbRe_next = 0.0;
		
		_poreConnections[i].fluidVelocity_prev = 0.0;
		_poreConnections[i].fluidVelocity_next = 0.0;
		
		_poreConnections[i].isChecked = false;
	}

    return err;
}


void poresystem::setPoreToPoreConnectionData(int pcNo, int pcUPc, int pcDOWNc, Real pcWidth, Real pcLen, bool duct2Spheres, Real cForce, Real cStress, Real cArea)
{
	if (_poresConnNo > pcNo)
	{
		_poreConnections[pcNo].chNumber = pcNo;
		_poreConnections[pcNo].chBCtype = poreconnects::noBC;
		_poreConnections[pcNo].chUPconnect = pcUPc;
		_poreConnections[pcNo].chDOWNconnect = pcDOWNc;
		_poreConnections[pcNo].chWidth = pcWidth;
		_poreConnections[pcNo].chLength = pcLen;
		_poreConnections[pcNo].valueBC = 0.0;
		_poreConnections[pcNo].isILLduct = false;
		_poreConnections[pcNo].isDuctPathActive = true;
		_poreConnections[pcNo].isUPconnActive = true;
		_poreConnections[pcNo].isDOWNconnActive = true;
		_poreConnections[pcNo].isConnectInPath = false;
		_poreConnections[pcNo].isItPeakConncetion = false;
		
		_poreConnections[pcNo].avgPressure_next = 0.0;
		_poreConnections[pcNo].avgPressure_prev  = 0.0;
		_poreConnections[pcNo].avgShearStress_prev = 0.0;
		_poreConnections[pcNo].avgShearStress_next = 0.0;
		
		_poreConnections[pcNo].chCetroid.setZero();
		_poreConnections[pcNo].startPoint.setZero();
		_poreConnections[pcNo].endPoint.setZero();
		
		_poreConnections[pcNo].ductBetween2Spheres = duct2Spheres;
		
		_poreConnections[pcNo].isApertureCorrected = false;
		
		_poreConnections[pcNo].gasVelocity_prev = 0.0;
		_poreConnections[pcNo].gasVelocity_next = 0.0;
		_poreConnections[pcNo].liquidVelocity_prev = 0.0;
		_poreConnections[pcNo].liquidVelocity_next = 0.0;
		_poreConnections[pcNo].fluidPhase_prev = poreconnects::liquid;
		_poreConnections[pcNo].fluidPhase_next = poreconnects::liquid;
		_poreConnections[pcNo].gasNumbRe_prev = 0.0;
		_poreConnections[pcNo].gasNumbRe_next = 0.0;
		_poreConnections[pcNo].liquidNumbRe_prev = 0.0;
		_poreConnections[pcNo].liquidNumbRe_next = 0.0;
		
		_poreConnections[pcNo].contForce = cForce;
		_poreConnections[pcNo].contStress = cStress;
		_poreConnections[pcNo].contArea = cArea;
		
		_poreConnections[pcNo].fluidNumbRe_prev = 0.0;
		_poreConnections[pcNo].fluidNumbRe_next = 0.0;
		
		_poreConnections[pcNo].fluidVelocity_prev = 0.0;
		_poreConnections[pcNo].fluidVelocity_next = 0.0;
		
		_poreConnections[pcNo].isChecked = false;
	}
}


void poresystem::setPoreToPoreConnectionData(int pcNo, int pcUPc, int pcDOWNc, Real pcWidth, Real pcLen, Eigen::Vector3d sPoint, Eigen::Vector3d ePoint, bool duct2Spheres, Real cForce, Real cStress, Real cArea)
{
	if (_poresConnNo > pcNo)
	{
		_poreConnections[pcNo].chNumber = pcNo;
		_poreConnections[pcNo].chBCtype = poreconnects::noBC;
		_poreConnections[pcNo].chUPconnect = pcUPc;
		_poreConnections[pcNo].chDOWNconnect = pcDOWNc;
		_poreConnections[pcNo].chWidth = pcWidth;
		_poreConnections[pcNo].chLength = pcLen;
		_poreConnections[pcNo].valueBC = 0.0;
		_poreConnections[pcNo].isILLduct = false;
		_poreConnections[pcNo].isDuctPathActive = true;
		_poreConnections[pcNo].isUPconnActive = true;
		_poreConnections[pcNo].isDOWNconnActive = true;
		_poreConnections[pcNo].isConnectInPath = false;
		_poreConnections[pcNo].isItPeakConncetion = false;
		
		_poreConnections[pcNo].avgPressure_next = 0.0;
		_poreConnections[pcNo].avgPressure_prev  = 0.0;
		_poreConnections[pcNo].avgShearStress_prev = 0.0;
		_poreConnections[pcNo].avgShearStress_next = 0.0;
		
		_poreConnections[pcNo].chCetroid.setZero();
		_poreConnections[pcNo].startPoint = sPoint;
		_poreConnections[pcNo].endPoint = ePoint;
		
		_poreConnections[pcNo].ductBetween2Spheres = duct2Spheres;
		
		_poreConnections[pcNo].isApertureCorrected = false;
		
		_poreConnections[pcNo].gasVelocity_prev = 0.0;
		_poreConnections[pcNo].gasVelocity_next = 0.0;
		_poreConnections[pcNo].liquidVelocity_prev = 0.0;
		_poreConnections[pcNo].liquidVelocity_next = 0.0;
		_poreConnections[pcNo].fluidPhase_prev = poreconnects::liquid;
		_poreConnections[pcNo].fluidPhase_next = poreconnects::liquid;
		_poreConnections[pcNo].gasNumbRe_prev = 0.0;
		_poreConnections[pcNo].gasNumbRe_next = 0.0;
		_poreConnections[pcNo].liquidNumbRe_prev = 0.0;
		_poreConnections[pcNo].liquidNumbRe_next = 0.0;
		
		_poreConnections[pcNo].contForce = cForce;
		_poreConnections[pcNo].contStress = cStress;
		_poreConnections[pcNo].contArea = cArea;
		
		_poreConnections[pcNo].fluidNumbRe_prev = 0.0;
		_poreConnections[pcNo].fluidNumbRe_next = 0.0;
		
		_poreConnections[pcNo].fluidVelocity_prev = 0.0;
		_poreConnections[pcNo].fluidVelocity_next = 0.0;
		
		_poreConnections[pcNo].isChecked = false;
	}
}


void poresystem::updatePoreToPoreConnectionData(int pcNo, Real pcWidth, Real cForce, Real cStress, Real cArea)
{
	if (_poresConnNo > pcNo)
	{
		_poreConnections[pcNo].chWidth = pcWidth;
		_poreConnections[pcNo].contForce = cForce;
		_poreConnections[pcNo].contStress = cStress;
		_poreConnections[pcNo].contArea = cArea;
	}
}


void poresystem::setIllDuctStatus(int pcNo, bool status)
{
	_poreConnections[pcNo].isILLduct = status;
}


bool poresystem::getIllDuctStatus(int pcNo)
{
	return _poreConnections[pcNo].isILLduct;
}


poreconnects poresystem::getConnectionAccess(int pcNo)
{
    return _poreConnections[pcNo];
}


int poresystem::getConnectionsNo()
{
    return _poresConnNo;
}


void poresystem::setDuctsToPore(int pNo)
{
	if (_poresNo > pNo)
	{
		_poreList[pNo].ductsList.clear();
		_poreList[pNo].poreDuctsList.clear();

		for (std::vector<poreconnects>::iterator duct = _poreConnections.begin(); duct != _poreConnections.end(); duct++ )
		{
			if (duct->isILLduct) continue;
			
			if (duct->chBCtype == poreconnects::noBC)
			{
				if (duct->chDOWNconnect == pNo)
				{
					_poreList[pNo].ductsList.push_back(duct->chNumber);
					_poreList[pNo].poreDuctsList.push_back(duct->chUPconnect);
				}
				else if (duct->chUPconnect == pNo)
				{
					_poreList[pNo].ductsList.push_back(duct->chNumber);
					_poreList[pNo].poreDuctsList.push_back(duct->chDOWNconnect);
				}
			}
			else if (duct->chBCtype == poreconnects::interface)
			{
				if (duct->chUPconnect == pNo)
				{
					/* connection to other domain (crack), cell number should be identified and assigned to chDOWNconnect */

					_poreList[pNo].ductsList.push_back(duct->chNumber);
					_poreList[pNo].poreDuctsList.push_back(duct->chDOWNconnect);
				}
			}
			else if (duct->chBCtype == poreconnects::pressureBC)
			{
				_poreList[pNo].ductsList.push_back(duct->chNumber);
				_poreList[pNo].poreDuctsList.push_back(duct->chDOWNconnect);
			}
		}
	}
}


bool poresystem::setDuctsToPores()
{
	bool err = false;
	
	
	/* CLEAR DATA VECTORS */
	for (int j = 0; j < _poresNo; j++)
	{
		_poreList[j].ductsList.clear();
		_poreList[j].poreDuctsList.clear();
	}
	
	/* Loop over ducts */
	for (int i = 0; i < _poresConnNo; i++)
	{
		_poreList[_poreConnections[i].chDOWNconnect].ductsList.push_back(i);
		_poreList[_poreConnections[i].chDOWNconnect].poreDuctsList.push_back(_poreConnections[i].chUPconnect);

		_poreList[_poreConnections[i].chUPconnect].ductsList.push_back(i);
		_poreList[_poreConnections[i].chUPconnect].poreDuctsList.push_back(_poreConnections[i].chDOWNconnect);
	}
	
	
	return err;
}


void poresystem::setConnectAperture(int pcNo, Real cWidth)
{
	_poreConnections[pcNo].chWidth = cWidth;
}


void poresystem::setProblemDim(int pDim)
{
	_ND_ND = pDim;
}


Real poresystem::getConnectAvgPressure_next(int pcNo)
{
	return _poreConnections[pcNo].avgPressure_next;
}


Real poresystem::getConnectAvgPressure_prev(int pcNo)
{
	return _poreConnections[pcNo].avgPressure_prev;
}


void poresystem::setConnectAvgPressure_next(int pcNo, Real presVal)
{
	_poreConnections[pcNo].avgPressure_next = presVal;
}


void poresystem::setConnectAvgPressure_prev(int pcNo, Real presVal)
{
	_poreConnections[pcNo].avgPressure_prev = presVal;
}


void poresystem::setAvgShearStress_next(int pcNo, Real stressVal)
{
	_poreConnections[pcNo].avgShearStress_next = stressVal;
}


void poresystem::setAvgShearStress_prev(int pcNo, Real stressVal)
{
	_poreConnections[pcNo].avgShearStress_prev = stressVal;
}


Real poresystem::getAvgShearStress_next(int pcNo)
{
	return _poreConnections[pcNo].avgShearStress_next;
}


Real poresystem::getAvgShearStress_prev(int pcNo)
{
	return _poreConnections[pcNo].avgShearStress_prev;
}


void poresystem::setIsDuctPathActive(int pcNo, bool isPath)
{
	_poreConnections[pcNo].isDuctPathActive = isPath;
}


bool poresystem::getIsDuctPathActive(int pcNo)
{
	return _poreConnections[pcNo].isDuctPathActive;
}


void poresystem::setIsUPconnActive(int pcNo, bool isUPactive)
{
	_poreConnections[pcNo].isUPconnActive = isUPactive;
}


bool poresystem::getIsUPconnActive(int pcNo)
{
	return _poreConnections[pcNo].isUPconnActive;
}


void poresystem::setIsDOWNconnActive(int pcNo, bool isDOWNactive)
{
	_poreConnections[pcNo].isDOWNconnActive = isDOWNactive;
}


bool poresystem::getIsDOWNconnActive(int pcNo)
{
	return _poreConnections[pcNo].isDOWNconnActive;
}


void poresystem::setIsConnectInPath(int pcNo, bool isInPath)
{
	_poreConnections[pcNo].isConnectInPath = isInPath;
}


bool poresystem::getIsConnectInPath(int pcNo)
{
	return _poreConnections[pcNo].isConnectInPath;
}


void poresystem::setIsItPeakConncetion(int pcNo, bool isPeakConn)
{
	_poreConnections[pcNo].isItPeakConncetion = isPeakConn;
}


bool poresystem::getIsItPeakConncetion(int pcNo)
{
	return _poreConnections[pcNo].isItPeakConncetion;
}


void poresystem::setApertureCorrected(int pcNo, bool isCorr)
{
	_poreConnections[pcNo].isApertureCorrected = isCorr;
}


bool poresystem::getApertureCorrected(int pcNo)
{
	return _poreConnections[pcNo].isApertureCorrected;
}


void poresystem::setGasVelocity_prev(int pcNo, Real vel)
{
	_poreConnections[pcNo].gasVelocity_prev = vel;
}


Real poresystem::getGasVelocity_prev(int pcNo)
{
	return _poreConnections[pcNo].gasVelocity_prev;
}


void poresystem::setGasVelocity_next(int pcNo, Real vel)
{
	_poreConnections[pcNo].gasVelocity_next = vel;
}


Real poresystem::getGasVelocity_next(int pcNo)
{
	return _poreConnections[pcNo].gasVelocity_next;
}


void poresystem::setLiquidVelocity_prev(int pcNo, Real vel)
{
	_poreConnections[pcNo].liquidVelocity_prev = vel;
}


Real poresystem::getLiquidVelocity_prev(int pcNo)
{
	return _poreConnections[pcNo].liquidVelocity_prev;
}


void poresystem::setLiquidVelocity_next(int pcNo, Real vel)
{
	_poreConnections[pcNo].liquidVelocity_next = vel;
}


Real poresystem::getLiquidVelocity_next(int pcNo)
{
	return _poreConnections[pcNo].liquidVelocity_next;
}




Real poresystem::getChenFluidVelocity_prev(int pcNo)
{
	return _poreConnections[pcNo].fluidVelocity_prev;
}


void poresystem::setChenFluidVelocity_prev(int pcNo, Real vel)
{
	_poreConnections[pcNo].fluidVelocity_prev = vel;
}


Real poresystem::getChenFluidVelocity_next(int pcNo)
{
	return _poreConnections[pcNo].fluidVelocity_next;
}


void poresystem::setChenFluidVelocity_next(int pcNo, Real vel)
{
	_poreConnections[pcNo].fluidVelocity_next = vel;
}






void poresystem::setGasNumbRe_prev(int pcNo, Real Re)
{
	_poreConnections[pcNo].gasNumbRe_prev = Re;
}


Real poresystem::getGasNumbRe_prev(int pcNo)
{
	return _poreConnections[pcNo].gasNumbRe_prev;
}


void poresystem::setGasNumbRe_next(int pcNo, Real Re)
{
	_poreConnections[pcNo].gasNumbRe_next = Re;
}


Real poresystem::getGasNumbRe_next(int pcNo)
{
	return _poreConnections[pcNo].gasNumbRe_next;
}


void poresystem::setLiquidNumbRe_prev(int pcNo, Real Re)
{
	_poreConnections[pcNo].liquidNumbRe_prev = Re;
}


Real poresystem::getLiquidNumbRe_prev(int pcNo)
{
	return _poreConnections[pcNo].liquidNumbRe_prev;
}


void poresystem::setLiquidNumbRe_next(int pcNo, Real Re)
{
	_poreConnections[pcNo].liquidNumbRe_next = Re;
}


Real poresystem::getLiquidNumbRe_next(int pcNo)
{
	return _poreConnections[pcNo].liquidNumbRe_next;
}


void poresystem::setFluidNumbRe_prev(int pcNo, Real Re)
{
	_poreConnections[pcNo].fluidNumbRe_prev = Re;
}


Real poresystem::getFluidNumbRe_prev(int pcNo)
{
	return _poreConnections[pcNo].fluidNumbRe_prev;
}


void poresystem::setFluidNumbRe_next(int pcNo, Real Re)
{
	_poreConnections[pcNo].fluidNumbRe_next = Re;
}


Real poresystem::getFluidNumbRe_next(int pcNo)
{
	return _poreConnections[pcNo].fluidNumbRe_next;
}




void poresystem::setIsChecked(int pcNo, bool checked)
{
	_poreConnections[pcNo].isChecked = checked;
}


bool poresystem::getIsChecked(int pcNo)
{
	return _poreConnections[pcNo].isChecked;
}







void poresystem::setFluidPhase_prev(int pcNo, poreconnects::chFluidType fluidPhase)
{
	_poreConnections[pcNo].fluidPhase_prev = fluidPhase;
}


poreconnects::chFluidType poresystem::getFluidPhase_prev(int pcNo)
{
	return _poreConnections[pcNo].fluidPhase_prev;
}


void poresystem::setFluidPhase_next(int pcNo, poreconnects::chFluidType fluidPhase)
{
	_poreConnections[pcNo].fluidPhase_next = fluidPhase;
}


poreconnects::chFluidType poresystem::getFluidPhase_next(int pcNo)
{
	return _poreConnections[pcNo].fluidPhase_next;
}





/* ************************************************************/
/* ************************************************************/
/* MULTI-PHASE definitions ***********************************/

void poresystem::setPoreLiquidFracture_prev(int pNo, Real pFract)
{
	if (pFract > 1.0)
		pFract = 1.0;
	else if (pFract < 0.0)
		pFract = 0.0;
		
	_poreList[pNo].alfaQ_prev = pFract;
	_poreList[pNo].alfaP_prev = 1.0 - pFract;
	_poreList[pNo].setPoreFilledVolume_prev(_poreList[pNo].pVolume*pFract);
}


void poresystem::setPoreLiquidFracture_next(int pNo, Real pFract)
{
	if (pFract > 1.0)
		pFract = 1.0;
	else if (pFract < 0.0)
		pFract = 0.0;
	
	_poreList[pNo].alfaQ_next = pFract;
	_poreList[pNo].alfaP_next = 1.0 - pFract;
	_poreList[pNo].setPoreFilledVolume_next(_poreList[pNo].pVolume*pFract);
}


void poresystem::setPoreGasRo_prev(int pNo, Real pFract)
{
	_poreList[pNo].ro_P_prev = pFract;
}


void poresystem::setPoreLiquidRo_prev(int pNo, Real pFract)
{
	_poreList[pNo].ro_Q_prev = pFract;
}


void poresystem::setPoreGasRo_next(int pNo, Real pFract)
{
	_poreList[pNo].ro_P_next = pFract;
}


void poresystem::setPoreLiquidRo_next(int pNo, Real pFract)
{
	_poreList[pNo].ro_Q_next = pFract;
}


Real poresystem::getPoreGasFracture_prev(int pNo)
{
	return _poreList[pNo].alfaP_prev;
}


Real poresystem::getPoreLiquidFracture_prev(int pNo)
{
	return _poreList[pNo].alfaQ_prev;
}


Real poresystem::getPoreGasFracture_next(int pNo)
{
	return _poreList[pNo].alfaP_next;
}


Real poresystem::getPoreLiquidFracture_next(int pNo)
{
	return _poreList[pNo].alfaQ_next;
}


Real poresystem::getPoreGasRo_prev(int pNo)
{
	return _poreList[pNo].ro_P_prev;
}


Real poresystem::getPoreLiquidRo_prev(int pNo)
{
	return _poreList[pNo].ro_Q_prev;
}


Real poresystem::getPoreGasRo_next(int pNo)
{
	return _poreList[pNo].ro_P_next;
}


Real poresystem::getPoreLiquidRo_next(int pNo)
{
	return _poreList[pNo].ro_Q_next;
}

/* END OF MULTI-PHASE definitions ***********************************/
/* ************************************************************/
/* ************************************************************/


} // end of namespace YADE
