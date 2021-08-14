/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/


#include <pkg/VPN_dem-cfd/cfd/fluidflowsystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>


namespace yade { // Cannot have #include directive inside.


YADE_PLUGIN((fluidflowsystem));
CREATE_LOGGER(fluidflowsystem);

using namespace std;



fluidflowsystem::~fluidflowsystem()
{

};


/* *********************************************************************** */
/* Members supporting FLUID FLOW IN PORE SYSTEMS ************************* */

/* PORES */

/*
 * Function sets pNo pores for pores system of  psNo.
 * Function allocates memory for pNo pores in pore system of  psNo.
 * psNo - pore system number,
 * cNo  - number of pores in pore system of psNo.
 */
bool fluidflowsystem::setPoresNoInPoreSys(int psNo, int pNo)
{
    bool err = false;

    if (!_poresysList.empty() && (psNo < _maxPoresysNo))
    {
        err = _poresysList[psNo].setPoresNo(pNo);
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
 *
 * Function returns:
 * false    - if no error occured,
 * true     - if error occured.
 */
bool fluidflowsystem::setPoreToPoreSys(int psNo, int pNo, Real pVo, std::vector< Eigen::Vector3d > vert)
{ // informacje wyłącznie o objętościach pory
    bool err = false;

    if (psNo < _maxPoresysNo)
    {
        if (pNo < _poresysList[psNo].getPoresNo())
            _poresysList[psNo].setPoreData(pNo, pVo, vert);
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
bool fluidflowsystem::setPoreToPoreSys(int psNo, int pNo, Face_handle_2D face, Real pVo, pore::pType pBCtype, Real pBCval, std::vector< Eigen::Vector3d > vert)
{ // informacje wyłącznie o objętościach pory
	bool err = false;

	if (psNo < _maxPoresysNo)
	{
		if (pNo < _poresysList[psNo].getPoresNo())
			_poresysList[psNo].setPoreData(pNo, face, pVo, pBCtype, pBCval, vert);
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
bool fluidflowsystem::isPoreFilled(int psNo, int pNo)
{
	return _poresysList[psNo].isPoreFilled(pNo);
}


/*
 * Function retrieves pressure magnitude in pore at time step n:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns magnitude of a volume averaged fluid pressure in the pore at time step n
 */
Real fluidflowsystem::getPoreAvgPressure_prev(int psNo, int pNo)
{
    return _poresysList[psNo].getPoreAvgPressure_prev(pNo);
}


/*
 * Function retrieves pressure magnitude in pore at time step n+1:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns magnitude of a volume averaged fluid pressure in the pore at time step n+1
 */
Real fluidflowsystem::getPoreAvgPressure_next(int psNo, int pNo)
{
    return _poresysList[psNo].getPoreAvgPressure_next(pNo);
}


/*
 * Function retrieves pore volume:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns magnitude of a pore volume
 */
Real fluidflowsystem::getPoreVolume(int psNo, int pNo)
{
    return _poresysList[psNo].getPoreVolume(pNo);
}


/*
 * Function retrieves pore filled volume:
 * psNo - pore system number,
 * pNo  - pore number.
 *
 * Function returns magnitude of a pore filled volume
 */
Real fluidflowsystem::getPoreFilledVolume(int psNo, int pNo)
{
	return _poresysList[psNo].getFilledVolume_prev(pNo);
}


/*
 * Function retrieves number of pores in pore system:
 * psNo - pore number.
 *
 * Function returns number of pores
 */
int fluidflowsystem::getPoresNoInPoreSys(int psNo)
{
    return _poresysList[psNo].getPoresNo();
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
void fluidflowsystem::setPrevPoresToPore(int psNo, int pNo, int prevPoreNo, Real evolVolume, pore::pEvolType pEvol)
{
	_poresysList[psNo].setPrevPoresToPore(pNo, prevPoreNo, evolVolume, pEvol);
}



/* PORE CONNECTIONS (DUCTS) */

/*
 * Function sets pcNo connections for pore system of psNo.
 * Function allocates memory for pcNo connections in pore system of  psNo.
 * psNo - pore system number,
 * pcNo  - number of connections in pore system of psNo.
 */
bool fluidflowsystem::setConnectionsNoInPoreSys(int psNo, int pcNo)
{
    bool err = false;

	
    err = _poresysList[psNo].setPoreConnectionsNo(pcNo);

    return err;
}


/*
 * Function sets data defining the connection between 2 pores:
 * psNo     - pore system number,
 * pcNo     - connection number,
 * pcUPc    - pore number in upstream direction,
 * pcDOWNc  - pore number in downstream direction,
 * pcWidth	- connection (duct) height,
 * pcLen	- connection (duct) length,
 * duct2Spheres	- true if connection is located between 2 spheres.
 *
 * Function returns:
 * false    - if no error occured,
 * true     - if error occured.
 */
bool fluidflowsystem::setPoreToPoreConnection(int psNo, int pcNo, int pcUPc, int pcDOWNc, Real pcWidth, Real pcLen, bool duct2Spheres, Real cForce, Real cStress, Real cArea)
{
    bool err = false;

	
    _poresysList[psNo].setPoreToPoreConnectionData(pcNo,pcUPc,pcDOWNc,pcWidth,pcLen,duct2Spheres,cForce,cStress,cArea);

    return err;
}


/*
 * Function retrieves number of pores in pore system:
 * psNo - pore system number.
 *
 * Function returns number of pores
 */
int fluidflowsystem::getConnectionsNoInPoresys(int psNo)
{
    return _poresysList[psNo].getConnectionsNo();
}


/* END OF Members supporting FLUID FLOW IN PORE SYSTEMS ****************** */
/* *********************************************************************** */


/*
 * Function sets flow model dimension:
 * pDim = 2		- 2D model,
 * pDim = 3		- 3D model.
 * 
 * Function returns nothing.
 */
void fluidflowsystem::setProblemDim(int pDim)
{
	_ND_ND = pDim;
	_poresysList[0].setProblemDim(pDim);
	_poresysList[1].setProblemDim(pDim);
}


/*
 * Function copies _poresysList fromSystem to toSystem:
 * fromSystem		- index of the system to copy from,
 * toSystem3		- index of the system to copy to.
 * 
 * Function returns nothing.
 */
void fluidflowsystem::copy_poresystem(int fromSystem, int toSystem)
{
	_poresysList[toSystem] = _poresysList[fromSystem];
}


/*
 * Function copies _poresysList fromSystem to toSystem:
 * fromSystem		- index of the system to copy from,
 * toSystem3		- index of the system to copy to.
 * 
 * Function returns nothing.
 */
void fluidflowsystem::copy_cellsystem(int fromSystem, int toSystem)
{
	_spheresysList[toSystem] = _spheresysList[fromSystem];
}


} // end of namespace YADE
