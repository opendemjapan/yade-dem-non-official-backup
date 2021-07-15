/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/



#include <vector>
#include <fstream>
#include <iostream>

#include <pkg/VPN_dem-cfd/cfd/poresysflow.hpp>
#include <pkg/VPN_dem-cfd/cfd/shaleflow.hpp>
#include <pkg/VPN_dem-cfd/cfd/fluidflowsystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/errmess.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>



namespace yade { // Cannot have #include directive inside.


YADE_PLUGIN((shaleflow));
CREATE_LOGGER(shaleflow);

using namespace std;



shaleflow::~shaleflow()
{
}


/* *********************************************************************** */
/* Members supporting FLUID FLOW IN PORE SYSTEMS ************************* */

/* PORES */

/*
 * Function sets pNo pores for pores system of  psNo.
 * Function allocates memory for pNo pores in pore system of  psNo.
 * psNo - pore system number,
 * cNo  - number of pores in pore system of psNo.
 */
bool shaleflow::setPoresNoInPoreSys(int psNo, int pNo)
{
    bool err = false;

    if (psNo < _maxPoresysNo)
        err = simFlowPoresys.porecracksys._poresysList[psNo].setPoresNo(pNo);
    else
        err = true;

    return err;
}


/*
 * Function sets data defining the pore :
 * psNo     - pore system number,
 * pNo      - pore number,
 * pVo      - volume of pore,
 *
 * Function returns:
 * false    - if no error occured,
 * true     - if error occured.
 */
bool shaleflow::setPoreToPoreSys(int psNo, int pNo, Real pVo, std::vector< Eigen::Vector3d > ver)
{ // informacje wyłącznie o objętościach pory
    bool err = false;

    if (psNo < _maxPoresysNo)
    {
        if (pNo < simFlowPoresys.porecracksys._poresysList[psNo].getPoresNo())
            simFlowPoresys.porecracksys._poresysList[psNo].setPoreData(pNo, pVo, ver);
        else
            err = true;
    }
    else
        err = true;

    return err;
}


/*
 * Function sets data defining the pore :
 * psNo     - pore system number,
 * pNo      - pore number,
 * pVo      - volume of pore,
 * isOnEd	- is pore located on domain boundary (true - yes, false - no)
 *
 * Function returns:
 * false    - if no error occured,
 * true     - if error occured.
 */
bool shaleflow::setPoreToPoreSys(int psNo, int pNo, Face_handle_2D face, Real pVo, bool isOnEd)
{
    bool err = false;

    if (psNo < _maxPoresysNo)
    {
        if (pNo < simFlowPoresys.porecracksys._poresysList[psNo].getPoresNo())
            simFlowPoresys.porecracksys._poresysList[psNo].setPoreData(pNo, face, pVo, isOnEd);
        else
            err = true;
    }
    else
        err = true;

    return err;
}


/*
 * Function sets data defining the pore :
 * psNo     - pore system number,
 * pNo      - pore number,
 * pVo      - volume of pore,
 * isOnEd	- is pore located on domain boundary (true - yes, false - no)
 *
 * Function returns:
 * false    - if no error occured,
 * true     - if error occured.
 */
bool shaleflow::setPoreToPoreSys(int psNo, int pNo, Face_handle_2D face, Real pVo, bool isOnEd, Eigen::Vector3d cGravity, std::vector< Eigen::Vector3d > ver)
{
    bool err = false;

    if (psNo < _maxPoresysNo)
    {
        if (pNo < simFlowPoresys.porecracksys._poresysList[psNo].getPoresNo())
            simFlowPoresys.porecracksys._poresysList[psNo].setPoreData(pNo, face, pVo, isOnEd, cGravity, ver);
        else
            err = true;
    }
    else
        err = true;

    return err;
}


/*
 * Function sets data defining the pore :
 * psNo			- pore system number,
 * pNo			- pore number,
 * pVo			- volume of pore,
 * isOnEd		- is pore located on domain boundary (true - yes, false - no),
 * eID			- ID of boundary,
 * sBound[3]		- coordinates of start point of triangle edge parallel to boundary,
 * eBound[3]		- coordinates of end point of triangle edge parallel to boundary.
 *
 * Function returns:
 * false    - if no error occured,
 * true     - if error occured.
 */
bool shaleflow::setPoreToPoreSys(int psNo, int pNo, Face_handle_2D face, Real pVo, bool isOnEd, int eID, Eigen::Vector3d sBound, Eigen::Vector3d eBound, Eigen::Vector3d cGravity,std::vector< Eigen::Vector3d > ver)
{
    bool err = false;

    if (psNo < _maxPoresysNo)
    {
        if (pNo < simFlowPoresys.porecracksys._poresysList[psNo].getPoresNo())
            simFlowPoresys.porecracksys._poresysList[psNo].setPoreData(pNo, face, pVo, isOnEd, eID, sBound, eBound, cGravity, ver);
        else
            err = true;
    }
    else
        err = true;

    return err;
}


/*
 * Function sets data defining the pore :
 * psNo     - pore system number,
 * pNo      - pore number,
 * pVo      - volume of pore,
 * pBCtype  - type of boundary condition
 * pBCval   - value of boundary condition
 *
 * Function returns:
 * false    - if no error occured,
 * true     - if error occured.
 */
bool shaleflow::setPoreToPoreSys(int psNo, int pNo, Face_handle_2D face, Real pVo, pore::pType pBCtype, Real pBCval, std::vector< Eigen::Vector3d > ver)
{
	bool err = false;

	if (psNo < _maxPoresysNo)
	{
		if (pNo < simFlowPoresys.porecracksys._poresysList[psNo].getPoresNo())
			simFlowPoresys.porecracksys._poresysList[psNo].setPoreData(pNo, face, pVo, pBCtype, pBCval, ver);
		else
			err = true;
	}
	else
		err = true;

	return err;
}


/*
 * Function sets data defining the pore :
 * psNo     - pore system number,
 * pNo      - pore number,
 * pVo      - volume of pore,
 * pBCtype  - type of boundary condition
 * pBCval   - value of boundary condition
 * isOnEd	- is pore located on domain boundary (true - yes, false - no)
 *
 * Function returns:
 * false    - if no error occured,
 * true     - if error occured.
 */
bool shaleflow::setPoreToPoreSys(int psNo, int pNo, Face_handle_2D face, Real pVo, pore::pType pBCtype, Real pBCval, bool isOnEd, std::vector< Eigen::Vector3d > ver)
{
	bool err = false;

	if (psNo < _maxPoresysNo)
	{
		if (pNo < simFlowPoresys.porecracksys._poresysList[psNo].getPoresNo())
			simFlowPoresys.porecracksys._poresysList[psNo].setPoreData(pNo, face, pVo, pBCtype, pBCval, isOnEd, ver);
		else
			err = true;
	}
	else
		err = true;

	return err;
}


/*
 * Function sets data defining the pore :
 * psNo			- pore system number,
 * pNo			- pore number,
 * pVo			- volume of pore,
 * pBCtype		- type of boundary condition
 * pBCval		- value of boundary condition
 * isOnEd		- is pore located on domain boundary (true - yes, false - no),
 * eID			- ID of boundary,
 * sBound[3]		- coordinates of start point of triangle edge parallel to boundary,
 * eBound[3]		- coordinates of end point of triangle edge parallel to boundary.error
 *
 * Function returns:
 * false    - if no error occured,
 * true     - if error occured.
 */
bool shaleflow::setPoreToPoreSys(int psNo, int pNo, Face_handle_2D face, Real pVo, pore::pType pBCtype, Real pBCval, bool isOnEd, int eID,
				Eigen::Vector3d sBound, Eigen::Vector3d eBound, Eigen::Vector3d cGravity, std::vector< Eigen::Vector3d > ver, Real lFract, bool isCons)
{
	bool err = false;

	if (psNo < _maxPoresysNo)
	{
		if (pNo < simFlowPoresys.porecracksys._poresysList[psNo].getPoresNo())
			simFlowPoresys.porecracksys._poresysList[psNo].setPoreData(pNo, face, pVo, pBCtype, pBCval, isOnEd, eID, sBound, eBound, cGravity, ver, lFract, isCons);
		else
			err = true;
	}
	else
		err = true;

	return err;
}


/*
 * Function retrieves pore status: is filled with water or isn't filled with water:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns :
 * true  - is filled with water,
 * false - isn't filled with water
 */
bool shaleflow::isPoreFilled(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].isPoreFilled(pNo);
}


/*
 * Function retrieves pressure magnitude in pore at time step n:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns magnitude of a volume averaged fluid pressure in the pore at time step n
 */
Real shaleflow::getPoreAvgPressure_prev(int psNo, int pNo)
{
    return simFlowPoresys.porecracksys._poresysList[psNo].getPoreAvgPressure_prev(pNo);
}


/*
 * Function retrieves pressure magnitude in pore at time step n+1:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns magnitude of a volume averaged fluid pressure in the pore at time step n+1
 */
Real shaleflow::getPoreAvgPressure_next(int psNo, int pNo)
{
    return simFlowPoresys.porecracksys._poresysList[psNo].getPoreAvgPressure_next(pNo);
}


/*
 * Function retrieves pore volume:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns magnitude of a pore volume
 */
Real shaleflow::getPoreVolume(int psNo, int pNo)
{
    return simFlowPoresys.porecracksys._poresysList[psNo].getPoreVolume(pNo);
}


/*
 * Function retrieves pore filled volume at time step n:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns magnitude of a pore filled volume
 */
Real shaleflow::getPoreFilledVolume_prev(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getFilledVolume_prev(pNo);
}


/*
 * Function retrieves pore filled volume at time step n+1:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns magnitude of a pore filled volume
 */
Real shaleflow::getPoreFilledVolume_next(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getFilledVolume_next(pNo);
}


/*
 * Function retrieves pore filled volume at time step n:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns magnitude of a pore filled volume
 */
Real shaleflow::getPoreFilledPercent_prev(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getFilledPercent_prev(pNo);
}


/*
 * Function retrieves pore filled volume at time step n+1:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns magnitude of a pore filled volume
 */
Real shaleflow::getPoreFilledPercent_next(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getFilledPercent_next(pNo);
}


/*
 * Function retrieves number of pores in pore system:
 * psNo - pore system number.
 *
 * Function returns number of pores
 */
int shaleflow::getPoresNoInPoreSys(int psNo)
{
    return simFlowPoresys.porecracksys._poresysList[psNo].getPoresNo();
}


/*
 * Function gets access to pore in pore system:
 * psNo - pore system number,
 * pNo	- pore number.
 *
 * Function returns pore.
 */
pore shaleflow::getPoreAccess(int crNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[crNo].getPoreAccess(pNo);
}


/*
 * Function sets a list of previous pores and their volumes (time step n) consumed by new pore (time steeeeeeeep n+1)
 * psNo			- pore system number (should be 1),
 * pNo			- new pore number (time step n+1),
 * prevPoreNo	- old pore number (time step n),
 * evolVolume	- volume of old pore assigned to new pore.
 *
 * Function returns nothing
 */
void shaleflow::setPrevPoresToPore(int psNo, int pNo, int prevPoreNo, Real evolVolume, pore::pEvolType pEvol)
{
	simFlowPoresys.porecracksys._poresysList[psNo].setPrevPoresToPore(pNo, prevPoreNo, evolVolume, pEvol);
}


/*
 * Function retrieves percent of old pore volume transferred to new pores:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns magnitude of percent of old pore volume transferred to new pores
 */
Real shaleflow::getOldPorePercVolumeTransf(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getOldPorePercVolumeTransf(pNo);
}


/*
 * Function retrieves liquid phase concennnntration in pore:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns magnitude of liquid phase concennnntration in pore.
 */
Real shaleflow::getPoreLiqPhase_next(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getPoreLiquidFracture_next(pNo);
}


/*
 * Function updates boundary condition value (not type) in pore:
 * psNo		- pore system number,
 * pNo		- pore number,
 * valueBC	- new value of baundary conditions.
 *
 * Function returns nothing.
 */
void shaleflow::updatePoreBC(int psNo, int pNo, Real valueBC, bool isConserv)
{
	simFlowPoresys.porecracksys._poresysList[psNo].setPoreBCvalue(pNo, valueBC, isConserv);
}


/*
 * Function sets thermal boundary conditions in pore:
 * psNo					- pore system number,
 * pNo					- pore number,
 * valueBC				- new value of thermal baundary conditions,
 * airTemperature		- ambient air temperature for convective boundary condition,
 * convHeatTransCoeff	- convective heat transfer coefficient for convective boundary condition.
 *
 * Function returns nothing.
 */
void shaleflow::updatePoreThermalBC(int psNo, int pNo, pore::thermalBCtype tType, Real valueBC, Real airTemperature, Real convHeatTransCoeff)
{
	simFlowPoresys.porecracksys._poresysList[psNo].setPoreThermalBCvaluea(pNo, tType, valueBC, airTemperature, convHeatTransCoeff);
}


/*
 * Function updates volume increase in pore:
 * psNo		- pore system number,
 * pNo		- pore number,
 * newVol	- new value of pore volume,
 * dVol		- pore volume increase.
 *
 * Function returns magnitude of liquid phase concennnntration in pore.
 */
void shaleflow::update_dVol(int psNo, int pNo, Real newVol, Real dVol, std::vector< Eigen::Vector3d > vert)
{
	simFlowPoresys.porecracksys._poresysList[psNo].update_dVol(pNo, newVol, dVol, vert);
}


/*
 * Function retrieves boundary condition of pore:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns type of boundary condition of pore.
 */
pore::pType shaleflow::getPoreBC(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getPoreBCtype(pNo);
}


/* PORE CONNECTIONS (DUCTS) */

/*
 * Function sets pcNo connections for pore system of psNo.
 * Function allocates memory for pcNo connections in pore system of  psNo.
 * psNo - pore system number,
 * pcNo  - number of connections in pore system of psNo.
 */
bool shaleflow::setConnectionsNoInPoreSys(int psNo, int pcNo)
{
    bool err = false;

    if (psNo < _maxPoresysNo)
        err = simFlowPoresys.porecracksys._poresysList[psNo].setPoreConnectionsNo(pcNo);
    else
        err = true;

    return err;
}


/*
 * Function retrieves volume of PREV (from old grid) pores assigned to pore in new grid:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns volume of PREV (from old grid) pores assigned to pore in new grid
 */
Real shaleflow::getOldPoresVolumeInPore(int psNo, int pcNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getOldPoresVolumeInPore(pcNo);
}


/*
 * Function sets data defining the connection without prescrebed boundary condition:
 * psNo			- pore system number,
 * pcNo			- connection number,
 * pcUPc		- pore number in upstream direction,
 * pcDOWNc		- pore number in downstream direction,
 * pcWidth		- connection (duct) height,
 * pcLen			- connection (duct) length,
 * duct2Spheres	- true if connection is located between 2 spheres.
 *
 * Function returns:
 * false    - if no error occured,
 * true     - if error occured.
 */
bool shaleflow::setPoreToPoreConnection(int psNo, int pcNo, int pcUPc, int pcDOWNc, Real pcWidth, Real pcLen, bool duct2Spheres, Real cForce, Real cStress, Real cArea)
{
    bool err = false;

    if (psNo < _maxPoresysNo)
           simFlowPoresys.porecracksys._poresysList[psNo].setPoreToPoreConnectionData(pcNo,pcUPc,pcDOWNc,pcWidth,pcLen,duct2Spheres, cForce, cStress, cArea);
    else
        err = true;

    return err;
}


/*
 * Function sets data defining the connection without prescrebed boundary condition:
 * psNo			- pore system number,
 * pcNo			- connection number,
 * pcUPc		- pore number in upstream direction,
 * pcDOWNc		- pore number in downstream direction,
 * pcWidth		- connection (duct) height,
 * pcLen			- connection (duct) length,
 * duct2Spheres	- true if connection is located between 2 spheres.
 *
 * Function returns:
 * false    - if no error occured,
 * true     - if error occured.
 */
bool shaleflow::setPoreToPoreConnection(int psNo, int pcNo, int pcUPc, int pcDOWNc, Real pcWidth, Real pcLen, Eigen::Vector3d sPoint, Eigen::Vector3d ePoint, bool duct2Spheres, Real cForce, Real cStress, Real cArea)
{
    bool err = false;

    if (psNo < _maxPoresysNo)
           simFlowPoresys.porecracksys._poresysList[psNo].setPoreToPoreConnectionData(pcNo,pcUPc,pcDOWNc,pcWidth,pcLen,sPoint,ePoint,duct2Spheres, cForce, cStress, cArea);
    else
        err = true;

    return err;
}


/*
 * Function updates data defining the connection without prescrebed boundary condition:
 * psNo			- pore system number,
 * pcNo			- connection number,
 * pcWidth		- connection (duct) height,
 * cForce		- normal force between spheres in contact,
 * cStress		- normal stress between spheres in contact.
 *
 * Function returns:
 * false    - if no error occured,
 * true     - if error occured.
 */
bool shaleflow::updatePoreToPoreConnection(int psNo, int pcNo, Real pcWidth, Real cForce, Real cStress, Real cArea)
{
    bool err = false;

    if (psNo < _maxPoresysNo)
           simFlowPoresys.porecracksys._poresysList[psNo].updatePoreToPoreConnectionData(pcNo, pcWidth, cForce, cStress, cArea);
    else
        err = true;

    return err;
}


/*
 * Function retrieves number of pores in pore system:
 * psNo - pore system number.
 *
 * Function returns number of pores
 */
int shaleflow::getConnectionsNoInPoresys(int psNo)
{
    return simFlowPoresys.porecracksys._poresysList[psNo].getConnectionsNo();
}


/*
 * Function retrieves average pressure in duct (pore connection) at time step n+1:
 * psNo - pore system number,
 * pcNo - connection number.
 *
 * Function returns pressure.
 * 
 * WARNING:
 *		The return value has sens only in case of pore connection (channel) located between 2 spheres being in contact.
 */
Real shaleflow::getConnectionAvgPressure_next(int psNo, int pcNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getConnectAvgPressure_next(pcNo);
}


/*
 * Function retrieves average pressure in duct (pore connection) at time step n:
 * psNo - pore system number,
 * pcNo - connection number.
 *
 * Function returns pressure.
 * 
 * WARNING:
 *		The return value has sens only in case of pore connection (channel) located between 2 spheres being in contact.
 */
Real shaleflow::getConnectionAvgPressure_prev(int psNo, int pcNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getConnectAvgPressure_prev(pcNo);
}


/*
 * Function retrieves average shear stress in duct (pore connection) at time step n+1:
 * psNo - pore system number,
 * pcNo - connection number.
 *
 * Function returns shear stress.
 */
Real shaleflow::getAvgShearStress_next(int psNo, int pcNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getAvgShearStress_next(pcNo);
}


/*
 * Function retrieves average shear stress in duct (pore connection) at time step n:
 * psNo - pore system number,
 * pcNo - connection number.
 *
 * Function returns shear stress.
 */
Real shaleflow::getAvgShearStress_prev(int psNo, int pcNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getAvgShearStress_prev(pcNo);
}


std::set<int> shaleflow::getChannelsOnPaths()
{
	return simFlowPoresys.channelsOnPath;
}


void shaleflow::setWriteMainPathTrackerToFile(bool wtrack)
{
	simFlowPoresys.writeMainPathTrackerToFile = wtrack;
}


/*
 * Function retrieves gas phase velocity vector:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns gas phase velocity vector.
 */
Vector3r shaleflow::getGasVelVector(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getGasVelVector(pNo);
}


/*
 * Function retrieves liquid phase velocity vector:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns liquid phase velocity vector.
 */
Vector3r shaleflow::getLiquidVelVector(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getLiquidVelVector(pNo);
}


/*
 * Function retrieves fluid velocity vector:
 * psNo - pore system number,
 * pNo - pore number.
 *
 * Function returns fluid velocity vector.
 */
Vector3r shaleflow::getVelocityVector(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getVelocityVector(pNo);
}


/*
 * Function retrieves fluid effective velocity vector:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns fluid effective velocity vector.
 */
Vector3r shaleflow::getEffectiveVelocityVector(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getEffVelocityVector(pNo);
}


/*
 * Function retrieves Reynolds number of gas phase in pore:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns Reynolds number of gas phase in pore.
 */
Real shaleflow::getGasRe(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getGasRe(pNo);
}


/*
 * Function retrieves Reynolds number of liquid phase in pore:
 * psNo - pore system number,
 * pcNo - pore number.
 *
 * Function returns Reynolds number of liquid phase in pore.
 */
Real shaleflow::getLiquidRe(int psNo, int pcNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getLiquidRe(pcNo);
}


/*
 * Function retrieves capillary pressure in pore:
 * psNo - pore system number,
 * pNo - pore number.
 *
 * Function returns Reynolds number of liquid phase in pore.
 */
Real shaleflow::getCapillaryPressure_next(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getCapillaryPressure_next(pNo);
}


/*
 * Function retrieves Reynolds number of fluid in pore:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns Reynolds number of fluid in pore.
 */
Real shaleflow::getFluidRe(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getFluidRe(pNo);
}


void shaleflow::setPoreNeighbors(int psNo, int pNo, std::vector< std::pair<int, pore::connectType> > neighbors)
{
	simFlowPoresys.porecracksys._poresysList[psNo].setPoreNeighbors(pNo, neighbors);
}


void shaleflow::setPoreHeatProperties(int psNo, int pNo, Real gas_cp, Real gas_lambda, Real liquid_cp, Real liquid_lambda)
{
	simFlowPoresys.porecracksys._poresysList[psNo].setPoreHeatProperties(pNo, gas_cp, gas_lambda, liquid_cp, liquid_lambda);
}


void shaleflow::setGasEOS_model_Ideal(bool EOSmodel)
{
	simFlowPoresys.gasEOS_IdealGas_model = EOSmodel;
}


void shaleflow::setLiquidCriticalTemperature(Real cTemp)
{
	simFlowPoresys.liquidCriticalTemperature = cTemp;
}


void shaleflow::setLiquidCriticalPressure(Real cPress)
{
	simFlowPoresys.liquidCriticalPressure = cPress;
}


void shaleflow::setLiquidAcentricCoefficient(Real cAcentr)
{
	simFlowPoresys.liquidAcentricCoefficient = cAcentr;
}


void shaleflow::setGasCriticalTemperature(Real cTemp)
{
	simFlowPoresys.gasCriticalTemperature = cTemp;
}


void shaleflow::setGasCriticalPressure(Real cPress)
{
	simFlowPoresys.gasCriticalPressure = cPress;
}


void shaleflow::setGasAcentricCoefficient(Real cAcentr)
{
	simFlowPoresys.gasAcentricCoefficient = cAcentr;
}


void shaleflow::setLiquidMolecularWeight(Real molWeight)
{
	simFlowPoresys.liquidMolecularWeight = molWeight;
}


void shaleflow::setFluidReferenceTemperature(Real refTemperature)
{
	simFlowPoresys.fluidRefrenceTemperature = refTemperature;
}


void shaleflow::setLiquidSpecificHeat(Real cp)
{
	simFlowPoresys.liquidSpecificHeat = cp;
}


void shaleflow::setLiquidThemalCoefficient(Real lambda)
{
	simFlowPoresys.liquidThemalCoefficient = lambda;
}


void shaleflow::setGasSpecificHeat(Real cp)
{
	simFlowPoresys.gasSpecificHeat = cp;
}


void shaleflow::setGasThemalCoefficient(Real lambda)
{
	simFlowPoresys.gasThemalCoefficient = lambda;
}


Real shaleflow::getPoreTemperature(int psNo, int pcNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getPoreTemperature_next(pcNo);
}


Real shaleflow::getPoreEnergy(int psNo, int pcNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getPoreEnergy_next(pcNo);
}


Real shaleflow::getCellTemperature(int psNo, int pcNo)
{
	return simFlowPoresys.porecracksys._spheresysList[psNo].cellsList[pcNo].next_Temperature;
}


Real shaleflow::getCellEnergy(int psNo, int pcNo)
{
	return simFlowPoresys.porecracksys._spheresysList[psNo].cellsList[pcNo].next_Energy;
}


Real shaleflow::getGasDensityInPore(int psNo, int pcNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getPoreGasRo_next(pcNo);
}


Real shaleflow::getLiquidDensityInPore(int psNo, int pcNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getPoreLiquidRo_next(pcNo);
}


/* END OF Members supporting FLUID FLOW IN PORE SYSTEMS ****************** */
/* *********************************************************************** */




/* *********************************************************************** */
/* RUN SIMULATIONS ******************************************************* */


/*
 * Function returns status of simulation initialization.
 * 
 * Function returns:
 * TRUE		- simulation is initiated,
 * FALSE	- simulation isn't initiated.
 */
bool shaleflow::isSimulInitiated()
{
	return _isSimulInitiated;
}


/*
 * Function returns status of simulation initialization.
 * 
 * Function returns:
 * TRUE		- simulation is initiated,
 * FALSE	- simulation isn't initiated.
 */
void shaleflow::setSimulUnInitiated()
{
	_isSimulInitiated = false;;
}


/*
 * Function initiate pore system with initial conditions.
 * Initial conditions mast be uniform.
 * 
 * initConditions - magnitude of initial pressure (Pa), by default 0.0 Pa
 * initFilledVol  - initial content of water in pore (m3), by default 0.0 m3
 * 
 * Function returns error status:
 * false  - if no error occured,
 * true   - if error occured.
 */
bool shaleflow::initSimulation(Real initFluidPressure, Real initFluidTemperature, Real initFluidFilledVol)
{
	bool err = false;
	

	_isCrack = false;
		
	if (simFlowPoresys.porecracksys._poresysList[0].getPoresNo() > 0)
	{
		simFlowPoresys.liquidKf = _liquidKf;
		simFlowPoresys.liquidCf = _liquidCf;
		simFlowPoresys.liquidMi = _liquidMi;
		simFlowPoresys.liquidRo_ref = _liquidRo_ref;
		simFlowPoresys.P_ref = _P_ref;
		simFlowPoresys.ND_ND = ND_ND;
		simFlowPoresys.gasMi = _gasMi;

		_initConditions = initFluidPressure;

		/* PORES SYSTEM INITIALIZATION */
		err = simFlowPoresys.initPoreSystem(initFluidPressure, initFluidTemperature, initFluidFilledVol);
		if (err) return true;
		
		_isSimulInitiated = true;
	}
	else
		return errM.raport(errmess::error, "The pore system hasn't been defined.");
	
	return err;
}


/*
 * Functions runs CFD computations for all pore systems
 * in the pore systems list.
 * Results (average pressure in pore) are stored in
 * the pore class. Average pressure can be retrieved
 * by function pore::getAvgPressure(). Input data is:
 *
 * initCond	- initial conditions, water pressure magnitude
 *
 * Function returns:
 * false    - if no error occured,
 * true     - if error occured.
 */
std::pair<bool, Real> shaleflow::runSimulation(Real prev_tInc, Real tInc, Real dT_CFD, bool skipTransformation, Real specimenMaxSize,
												std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/> >& all_channels_by_checksum)
{
    std::pair<bool, Real> errCode;
	errmess errM;


    if ( !_isSimulInitiated )
	{
		errM.raport(errmess::error, "Simulation hasn't been initiated. Initiate simulation first.");
		return std::pair<bool, Real>(true, 0.0);
	}

	_dTime = tInc;

	errCode = simFlowPoresys.runSimulation(prev_tInc, tInc, dT_CFD, skipTransformation, specimenMaxSize, all_channels_by_checksum);


    return errCode;
}


/*
 * Function terminates simulation.
 * 
 * Function returns nothing.
*/
void shaleflow::closeSimulation()
{
	_isSimulInitiated = false;
}


/*
 * Function sets run mode:
 * opMode = runMode		- this is run of simulation.
 * opMode = testMode	- this is test run.
 * 
 * Function returns nothing.
*/
void shaleflow::setRunMode(int opMode)
{
	_opMode = opMode;
	simFlowPoresys.setRunMode(opMode);
}


/* END OF RUN SIMULATIONS ************************************************ */
/* *********************************************************************** */






/* *********************************************************************** */
/* Members defining model, e.g. fluid properties ************************* */


/*
 * Function sets dimension of model:
 * nD - dimension (2 for 2D problem, 3 for 3D problem).
 * 
 * Function returns nothing.
 */
void shaleflow::setModelDimension(int nD)
{
    ND_ND = nD;
}


/*
 * Function retrieves model dimension:
 *
 * Function returns model dimension (2 for 2D problem, 3 for 3D problem).
 */
int shaleflow::getModelDimension()
{
    return ND_ND;
}


/*
 * Function sets time step for transient simulation:
 * tStep - time step.
 */
void shaleflow::setTimeStep(Real tStep)
{
    _dTime = tStep;
}


/*
 * Function retrieves current time step for transient simulation:
 *
 * Function returns current time step.
 */
Real shaleflow::getTimeStep()
{
    return _dTime;
}


/*
 * Function sets fluid properties:
 * mKf - fluid bulk modulus, Pa,
 * mmi - fluid dynamic viscosity, Pa s,
 * mro - fluid density, kg/m3.
 */
void shaleflow::setLiquidProperties(Real mKf, Real mmi, Real mro, Real mP)
{
    _liquidKf = mKf;
    _liquidMi = mmi;
    _liquidRo_ref = mro;
	_P_ref = mP;
}


/*
 * Function sets fluid bulk modulus:
 * mKf - fluid bulk modulus, Pa.
 */
void shaleflow::setLiquidBulkMod(Real mKf)
{
    _liquidKf = mKf;
}


/*
 * Function sets fluid dynamic viscosity:
 * mmi - fluid dynamic viscosity, Pa s.
 */
void shaleflow::setLiquidDynViscosity(Real mmi)
{
    _liquidMi = mmi;
}


/*
 * Function sets fluid density:
 * mro - fluid density, kg/m3.
 */
void shaleflow::setLiquidRefDensity(Real mro)
{
    _liquidRo_ref = mro;
}


/*
 * Function sets interfacial tesion of liquid phase:
 * tension - liquid interfacial tension  (N/m).
 * 
 * Function returns nothing.
 */
void shaleflow::setLiquidInterfacialTension(Real tension)
{
	simFlowPoresys.liquidInterfacialTension = tension;
}


/*
 * Function sets contact angle of liquid phase:
 * tension - liquid contact angle  (deg).
 * 
 * Function returns nothing.
 */
void shaleflow::setLiquidContactAngle(Real angle)
{
	simFlowPoresys.liquidContactAngle = angle;
}


/*
 * Function sets maximum value of aperture of capillary:
 * maxApert - max aperture  (m).
 * 
 * Function returns nothing.
 */
void shaleflow::setLiquidMaxCapillaryAperture(Real maxApert)
{
	simFlowPoresys.liquidMaxCapillaryAperture = maxApert;
}


/*
 * Function sets minimum value of aperture of capillary:
 * minApert - min aperture  (m).
 * 
 * Function returns nothing.
 */
void shaleflow::setLiquidMinCapillaryAperture(Real minApert)
{
	simFlowPoresys.liquidMinCapillaryAperture = minApert;
}


/*
 * Function retrieves fluid bulk modulus
 */
Real shaleflow::getLiquidBulkMod()
{
    return _liquidKf;
}


/*
 * Function retrieves fluid dynamic viscosity
 */
Real shaleflow::getLiquidDynViscosity()
{
    return _liquidMi;
}


/*
 * Function retrieves fluid density
 */
Real shaleflow::getLiquidRefDensity()
{
    return _liquidRo_ref;
}


/*
 * Function sets fluid reference pressure:
 * mP - fluid reference pressure, Pa.
 */
void shaleflow::setRefPressure(Real mP)
{
    _P_ref = mP;
}


/*
 * Function retrieves fluid reference pressure
 */
Real shaleflow::getRefPressurre()
{
    return _P_ref;
}


/*
 * Function sets fluid reference pressure:
 * mP - fluid reference pressure, Pa.
 */
void shaleflow::setLiquidCompress(Real mCf)
{
    _liquidCf = mCf;
}


/*
 * Function retrieves fluid reference pressure
 */
Real shaleflow::getLiquidCompress()
{
    return _liquidCf;
}


Real shaleflow::getLiquidCp(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getLiquidCp(pNo);
}


Real shaleflow::getGasCp(int psNo, int pNo)
{
	return simFlowPoresys.porecracksys._poresysList[psNo].getGasCp(pNo);
}


/*
 * Function sets fluid dynamic viscosity:
 * mmi - fluid dynamic viscosity, Pa s.
 */
void shaleflow::setGasDynViscosity(Real mmi)
{
    _gasMi = mmi;
}


/*
 * Function sets gas molecuar weight:
 * mol - molecuar weight , (kg/kmol).
 */
void shaleflow::setGasMolecularWeight(Real mol)
{
    simFlowPoresys.gasMolecularWeight = mol;
}


/*
 * Function sets gas constant:
 * gConst - gas constant).
 */
void shaleflow::setGasConstant(Real gConst)
{
    simFlowPoresys.gasConstant = gConst;
}


/*
 * Function sets operating temperature of the system:
 * opTemp - temperature of the system (K).
 */
void shaleflow::setOperatingTemperature(Real opTemp)
{
    simFlowPoresys.operatingTemperature = opTemp;
}


/*
 * Function sets gas compressibility factor (-) for operating temperature:
 * compFactor - gas compressibility factor (-).
 */
void shaleflow::setGasCompressFactor(Real compFactor)
{
    simFlowPoresys.gasCompressFactor = compFactor;
}


/*
 * Function retrieves upper time step limit, according to Courant-Friedrichs-Lewy criterion:
 * psNo	- grid number ( 0 - old grid, 1 - new grid )
 * 
 * Function returns time step limit.
 */
Real shaleflow::getMAXtimestep(int psNo)
{
	Real maxTimeStep = 0.01;
	Real numberCFL = _courantNumber;
	Real minChLength = 0.0;
	Real maxVelocity = 0.0;
	

	
	if ( _isSimulInitiated )
	{
		minChLength = simFlowPoresys.minChennelLength;
		
		if (maxVelocity < fabs(simFlowPoresys.maxVelS2S_Pphase))
			maxVelocity = fabs(simFlowPoresys.maxVelS2S_Pphase);
		
		if (maxVelocity < fabs(simFlowPoresys.maxVelS2S_Qphase))
			maxVelocity = fabs(simFlowPoresys.maxVelS2S_Qphase);
		
		if (maxVelocity < fabs(simFlowPoresys.maxVelT2T_Pphase))
			maxVelocity = fabs(simFlowPoresys.maxVelT2T_Pphase);
		
		if (maxVelocity < fabs(simFlowPoresys.maxVelT2T_Qphase))
			maxVelocity = fabs(simFlowPoresys.maxVelT2T_Qphase);
		
		
		if (maxVelocity < fabs(simFlowPoresys.maxPoreVelocity))
			maxVelocity = fabs(simFlowPoresys.maxPoreVelocity);

		
		if (maxVelocity == 0.0)
			maxTimeStep = 0.01;
		else
			maxTimeStep = numberCFL * minChLength / maxVelocity;
		

		if (!simFlowPoresys.isQuietMode)
		{
			std::cerr << "\nINFO: Max liquid velocity      = " << simFlowPoresys.maxVel_Qphase << " [m/s]\n";
			std::cerr <<   "      Max gas velocity         = " << simFlowPoresys.maxVel_Pphase << " [m/s]\n";
			std::cerr << "\nINFO: Max phase Q vel. in T2T  = " << simFlowPoresys.maxVelT2T_Qphase << " [m/s]\n";
			std::cerr <<   "      Max phase P vel. in T2T  = " << simFlowPoresys.maxVelT2T_Pphase << " [m/s]\n";
			std::cerr <<   "      Max phase Q vel. in S2S  = " << simFlowPoresys.maxVelS2S_Qphase << " [m/s]\n";
			std::cerr <<   "      Max phase P vel. in S2S  = " << simFlowPoresys.maxVelS2S_Pphase << " [m/s]\n";

			std::cerr << "\n      Max pore velocity        = " << simFlowPoresys.maxPoreVelocity << " [m/s]\n";

			std::cerr << "\nINFO: Reynolds numb. Q phase   = " << simFlowPoresys.maxReNumberQ << " [-]\n";
			std::cerr <<   "      Reynolds numb. P phase   = " << simFlowPoresys.maxReNumberP << " [-]\n\n";
		}
	}

	
	return maxTimeStep;
}


/*
 * Function opens debug file in CFD module.
 * 
 * Function returns nothing.
*/
void shaleflow::openDebugFile()
{
	simFlowPoresys.isDebugToFile = true;
	_isDebugToFile = true;
}


/*
 * Function closes debug file in CFD module.
 * 
 * Function returns nothing.
*/
void shaleflow::closeDebugFile()
{
	simFlowPoresys.isDebugToFile = false;
	_isDebugToFile = false;
}


/*
 * Function opens file to write results.
 * 
 * Function returns nothing.
*/
void shaleflow::setInitResultsFile()
{
	simFlowPoresys.initResultsFile();
}


/*
 * Function closes single results file.
 * 
 * Function returns nothing.
*/
void shaleflow::closeResultsFile()
{
	simFlowPoresys.closeResultsFile();
}


/*
 * Function opens file to write results of controlling fluxBC.
 * 
 * Function returns nothing.
*/
void shaleflow::openFluxBCresultsFile()
{
	simFlowPoresys.openFluxBCresultsFile();
}


/*
 * Function closes single results file.
 * 
 * Function returns nothing.
*/
void shaleflow::closeFluxBCresultsFile()
{
	simFlowPoresys.closeFluxBCresultsFile();
}


/*
 * Function requests solver to compute fluxes normal to domain boundaries.
 * 
 * Function returns nothing.
*/
void shaleflow::setComputeFluxesOnBoundaries(bool compFluxes)
{
	simFlowPoresys.computePoreFluxes = compFluxes;
}


/*
 * Function sets a Courant number for max. time step calculations:
 * curantNo	- value of Courant number.
 * 
 * Function returns nothing.
*/
void shaleflow::setCourantNumber(Real curantNo)
{
	simFlowPoresys.courantNumber = curantNo;
	_courantNumber = curantNo;
}


/*
 * Function sets whether include capillary pressure:
 * capPress	- true (include capillary pressure), false (do not include).
 * 
 * Function returns nothing.
*/
void shaleflow::setIncludeCapillaryPressure(bool capPress)
{
	simFlowPoresys.includeCapillaryPressure = capPress;
}


/*
 * Function siwitch ON/OFF writing results of computations to file:
 * resToFile - true - write results to file, false - do not write results.
 * 
 * Function returns nothing.
*/
void shaleflow::setWriteResultsToFile(bool resToFile)
{
	simFlowPoresys.setResToFile(resToFile);
}


/*
 * Function sets directory for results files:
 * fpath - directory.
 * 
 * Function returns nothing.
*/
void shaleflow::setWriteFilePath(std::string fpath)
{
	simFlowPoresys.writeFilePath = fpath;
}


void shaleflow::setWriteCrackPathFinderResultsTofile(bool cWrite)
{
	simFlowPoresys.writeCrackPathFinderResultsTofile = cWrite;
}


/*
 * Function sets a number of iterations to skip during writing results to file:
 * itSkip = no. 0f iterations to skip.
 * 
 * Function returns nothing.
*/
void shaleflow::setWriteResIterToSkip(int itSkip)
{
	simFlowPoresys.setResToSkip(itSkip);
}


/*
 * Function sets whether basic results of computations should be written to results file:
 * resToFile - true - write basic results of computations, false - don't write.
 * 
 * Function returns nothing.
*/
void shaleflow::setWriteBasicResults(bool basRes)
{
	simFlowPoresys.writeBasicResults = basRes;
}


/*
 * Function sets whether computed fluxes on boundaries should be written to results file:
 * resToFile - true - write results of computation of fluxes, false - don't write.
 * 
 * Function returns nothing.
*/
void shaleflow::setFluxesToWrite(bool resToFile)
{
	simFlowPoresys.writeFluxesResults = resToFile;
}


/*
 * Function sets whether Principle Flow Path should be written to file:
 * princFlowPath - true - write Principle Flow Path to results file, false - don't write.
 * 
 * Function returns nothing.
*/
void shaleflow::setPrincFlowPathToWrite(bool princFlowPath)
{
	simFlowPoresys.writePrincFlowPath = princFlowPath;
}


/*
 * Function sets whether results should be written in to 1 file or to 1 file per iteration:
 * multiFile - true - write results to 1 file per iteration, false - write results to 1 file for entire simulation.
 * 
 * Function returns nothing.
*/
void shaleflow::setWriteMultiResFiles(bool multiFile)
{
	simFlowPoresys.writeMultiResFiles = multiFile;
}


bool shaleflow::getWriteResultsToVTUfile()
{
	return simFlowPoresys.writeResultsToVTUfile;
}


int shaleflow::getIncNumber()
{
	return simFlowPoresys.totalIncNumber;
}


/*
 * Function sets increase coefficient of the flow rate of fluid flow in peak S2S channel in the fracture:
 * incCoeff	= increase coefficient of the flow rate of fluid flow in peak S2S channel.
 * 
 * Function returns nothing.
*/
void shaleflow::setIncreasePeakFlowCoeff(Real incCoeff)
{
	simFlowPoresys.increasePeakFlowCoeff = incCoeff;
}


/*
 * Function sets increase coefficient of the flow rate of fluid flow along upstream path of T2T channels in the fracture:
 * incCoeff	= increase coefficient of the flow rate.
 * 
 * Function returns nothing.
*/
void shaleflow::setIncreaseUpStreamFlowCoeff(Real incCoeff)
{
	simFlowPoresys.increaseUpStreamFlowCoeff = incCoeff;
}


/*
 * Function sets length weight value of sniffing path:
 * incCoeff	- length weight.
 * 
 * Function returns nothing.
*/
void shaleflow::setVelocityWeightValue(Real incCoeff)
{
	simFlowPoresys.lengthWeightValue = incCoeff;
}


/*
 * Function sets coefficient to callibrate T2T channels:
 * coeff	= cllibrating coefficient.
 * 
 * Function returns nothing.
*/
void shaleflow::setChannelT2TapertureCoeff(Real coeff)
{
	simFlowPoresys.channelT2TapertureCoeff = coeff;
}


/*
 * Function sets wheather shear stresses are to be computed:
 * compShearStress	- true - compute, false - do not compute.
 * 
 * Function returns nothing.
*/
void shaleflow::setComputeShearStresses(bool compShearStress)
{
	simFlowPoresys.computeShearStresses = compShearStress;
}


/*
 * Function sets coordinates of start points of boundary conditions:
 * startPoints = vector of coordinates of BC start points (Vector3r).
 * 
 * Function returns nothing.
*/
void shaleflow::setStartPointsBC(std::vector<Vector3r> startPoints)
{
	simFlowPoresys.startPointsBC = startPoints;
}


/*
 * Function sets coordinates of end points of boundary conditions:
 * endPoints = vector of coordinates of BC end points (Vector3r).
 * 
 * Function returns nothing.
*/
void shaleflow::setEndPointsBC(std::vector<Vector3r> endPoints)
{
	simFlowPoresys.endPointsBC = endPoints;
}


/*
 * Function sets types of boundary conditions:
 * typesBC = vector of types of BC (strings).
 * 
 * Function returns nothing.
*/
void shaleflow::setTypesBC(std::vector<std::string> typesBC)
{
	simFlowPoresys.typesBC = typesBC;
}


/*
 * Function sets whether boundary condition main flow path must be traced :
 * traceBC = vector of main flow path to be traced (strings).
 * 
 * Function returns nothing.
*/
void shaleflow::setBCmainFlowPath(std::vector<std::string> traceBC)
{
	simFlowPoresys.isMainFlowPath = traceBC;
}


/*
 * Function sets coordinates of start points of heat boundary conditions:
 * startPoints = vector of coordinates of BC start points (Vector3r).
 * 
 * Function returns nothing.
*/
void shaleflow::setStartPointsHeatBC(std::vector<Vector3r> startPoints)
{
	simFlowPoresys.startPointsHeatBC = startPoints;
}


/*
 * Function sets coordinates of end points of heat boundary conditions:
 * startPoints = vector of coordinates of BC start points (Vector3r).
 * 
 * Function returns nothing.
*/
void shaleflow::setEndPointsHeatBC(std::vector<Vector3r> endPoints)
{
	simFlowPoresys.endPointsHeatBC = endPoints;
}

/*
 * Function sets types of heat boundary conditions:
 * typesBC = vector of types of BC (strings).
 * 
 * Function returns nothing.
*/
void shaleflow::setTypesHeatBC(std::vector<std::string> typesBC)
{
	simFlowPoresys.BCthermalTypes = typesBC;
}


/*
 * Function sets values of heat boundary conditions:
 * typesBC = vector of types of BC (strings).
 * 
 * Function returns nothing.
*/
void shaleflow::setValuesHeatBC(std::vector<Real> valuesBC)
{
	simFlowPoresys.BCthermalValue = valuesBC;
}


/*
 * Function sets air temperature of convective heat boundary conditions:
 * airTemp = vector of temperature values BC (strings).
 * 
 * Function returns nothing.
*/
void shaleflow::setAirTempHeatBC(std::vector<Real> airTemp)
{
	simFlowPoresys.BCthermalAirTemperature = airTemp;
}


/*
 * Function sets convective heat transfer coefficients of convective heat boundary conditions:
 * airTemp = vector of convective heat transfer coefficients BC (strings).
 * 
 * Function returns nothing.
*/
void shaleflow::setConvCoeffHeatBC(std::vector<Real> convCoeff)
{
	simFlowPoresys.BCthermalConvectiveCoeff = convCoeff;
}


/*
 * Function sets limit value of velocity (max) time derivative:
 * velLimiter = value of velocity (max) time derivative.
 * 
 * Function returns nothing.
*/
void shaleflow::setVelTimeDerivLimiter(Real velLimiter)
{
	simFlowPoresys.velTimeDerivLimiter = velLimiter;
}


/*
 * Function sets control data for prescribed volumetric flux at boundary:
 * contrlFlux	= true - control max pressure, false do not control max pressure,
 * maxPress		= max value of pressure in pore with fluxBC boundary condition,
 * histeresis	= value of pressure deviation in respect to maximum value.
 * 
 * Function returns nothing.
*/
void shaleflow::setFluxBCcontrols(bool contrlFlux, Real maxPress, Real histeresis)
{
	simFlowPoresys.fluxBCcontrolled = contrlFlux;
	simFlowPoresys.fluxBCmaxPressure = maxPress;
	simFlowPoresys.fluxBCpressureHisteresis = histeresis;
}


/*
 * Function retrieves maximum value of capillary pressure.
 * 
 * Function returns maximum value of capillary pressure.
*/
Real shaleflow::getMaxCapillaryPressure()
{
	return simFlowPoresys.maxCapillaryPressure;
}

/*
 * Function sets rock pereability for free boundary conditions:
 * perm = value of permeability  (m2).
 * 
 * Function returns nothing.
*/
void shaleflow::setBoundaryFreePermeability(Real perm)
{
	simFlowPoresys.boundaryFreePermeability = perm;
}


/*
 * Function sets value of precision of computing liquid fraction:
 * frPrec = precision value (-).
 * 
 * Function returns nothing.
*/
void shaleflow::setFractPrecision(Real frPrec)
{
	simFlowPoresys.fractPrecision = frPrec;
}


/*
 * Function sets rounding order in computing liquid fraction:
 * frOrder = precision value (-).
 * 
 * Function returns nothing.
*/
void shaleflow::setFractRoundOrder(int frOrder)
{
	simFlowPoresys.fractRoundOrder = frOrder;
}


/*
 * Function retrieves maximum value of volumetric flux on freeBC boundary.
 * 
 * Function returns maximum value of volumetric flux.
*/
Real shaleflow::getMaxFreeBCflux()
{
	return simFlowPoresys.maxFreeBCflux;
}


/*
 * Function sets value of updatePoreVolumes:
 * updateVol = true (consider pore volumes increase), false (do not consider pore volumes increase).
 * 
 * Function returns nothing.
*/
void shaleflow::updatePoreVolumes(bool updateVol)
{
	simFlowPoresys.updatePoreVolumes = updateVol;
}


void shaleflow::UpdatePoreVolLimit(Real volLimit)
{
	simFlowPoresys.UpdatePoreVolLimit = volLimit;
}


/*
 * Function sets whether detect ILL triangles or not:
 * illTriang = true (detect ILL triangles), false (do not detect ILL triangles).
 * 
 * Function returns nothing.
*/
void shaleflow::setIllTrianglesDetect(bool illTriang)
{
	simFlowPoresys.illTrianglesDetect =  illTriang;
}


/*
 * Function sets skewness treshold:
 * triangTreshold - treshold value.
 * 
 * Function returns nothing.
*/
void shaleflow::setIllTrianglesTreshold(Real triangTreshold)
{
	simFlowPoresys.illTrianglesTreshold =  triangTreshold;
}


/*
 * Function sets volume treshold:
 * volTreshold - treshold value.
 * 
 * Function returns nothing.
*/
void shaleflow::setIllTrianglesVolumeTreshold(Real volTreshold)
{
	simFlowPoresys.illTrianglesVolumeTreshold = volTreshold;
}


/*
 * Function sets whether switch on Performance Profiler:
 * isON = true (switch on PP), false (switch off PP).
 * 
 * Function returns nothing.
*/
void shaleflow::setPerformanceProfilerON(bool isON)
{
	simFlowPoresys.isPerformanceProfilerON = isON;
}


/*
 * Function sets whether switch on Performance Profiler:
 * isON = true (switch on PP), false (switch off PP).
 * 
 * Function returns nothing.
*/
void shaleflow::setRemeshingControlLogged(bool isON)
{
	simFlowPoresys.remeshingControlLogged = isON;
}


/*
 * Function sets whether include Energy Equation into the solution:
 * isON = true (switch on EE), false (switch off EE).
 * 
 * Function returns nothing.
*/
void shaleflow::setEnergyEquationON(bool isON)
{
	simFlowPoresys.includeEnegyEquation = isON;
}


/*
 * Function sets whether to apply full model of real gas for both phases (heat transfer)?
 * false - for gas phase Real Gas model and for liquid phase barotropic fluid model, true - for gas and liquid phase Real Gas model:
 * 
 * isON	- full EOS model.
 * 
 * Function returns nothing.
*/
void shaleflow::setFullEOSmodel(bool isON)
{
	simFlowPoresys.fullEOSmodel = isON;
}


/*
 * Function sets whether messages can be displayed on screen:
 * isON = true (switch on QuietMode), false (switch off QuietMode).
 * 
 * Function returns nothing.
*/
void shaleflow::setQuietMode(bool isON)
{
	simFlowPoresys.isQuietMode = isON;
}


/*
 * Function sets average spheres diameter and porosity:
 * avgDiam	- average spheres diameter,
 * poros	- porosity.
 * 
 * Function returns nothing.
*/
void shaleflow::setReData(Real avgDiam, Real poros)
{
	simFlowPoresys.avgDiameter = avgDiam;
	simFlowPoresys.porosity = poros;
}


void shaleflow::setCoresNumber(int cores, int chunks)
{
	simFlowPoresys.coresNumber = cores;
	simFlowPoresys.chunkNo = chunks;
}


void shaleflow::setMaxGradPressure(Real maxPress)
{
	simFlowPoresys.maxGradPressure = maxPress;
}


void shaleflow::setPathfinderCriterion_global_local(bool isGlobal)
{
	simFlowPoresys.pathfinderCriterion_global_local = isGlobal;
}


void shaleflow::setPathFinder_bottom_circle_coeff(Real pCoeff)
{
	simFlowPoresys.pathFinder_bottom_circle_coeff = pCoeff;
}


void shaleflow::setPathFinder_vertical_limits(bool vLimits)
{
	simFlowPoresys.pathFinder_vertical_limits = vLimits;
}


void shaleflow::setPathFinder_circle_coeff(Real pCoeff)
{
	simFlowPoresys.pathFinder_circle_coeff = pCoeff;
}


void shaleflow::setUse_SNAP_OFF_model(bool snapModel)
{
	simFlowPoresys.use_SNAP_OFF_model = snapModel;
}


void shaleflow::setHeatCorrectCoeff(Real cCoeff)
{
	simFlowPoresys.heatCorrectCoeff = cCoeff;
}


void shaleflow::setHeatBCinPoreVolume(bool pBCvolume)
{
	simFlowPoresys.heatBCinPoreVolume = pBCvolume;
}


void shaleflow::setHeatEnergyMatPropCurrent(bool heMatProp)
{
	simFlowPoresys.heatEnergyMatPropCurrent = heMatProp;
}


void shaleflow::setRun_in_DEM_THM_mode(bool run)
{
	simFlowPoresys.run_in_DEM_THM_mode = run;
}

/* END OF Members defining model, e.g. fluid properties ****************** */
/* *********************************************************************** */


} // end of namespace YADE

