/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/




#include <vector>
#include <utility>
#include <string>
#include <time.h>

#include <lib/base/Math.hpp>
#include <boost/tuple/tuple_comparison.hpp>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/LU>
#include <Eigen/QR>
#include <Eigen/SVD>
#include "Eigen/Sparse"

#include <iostream>
#include <fstream>
#include <stdio.h>
#include <time.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Polygon_2_algorithms.h>
#include <CGAL/Polygon_2.h>
#include <CGAL/intersections.h>

#include <pkg/VPN_dem-cfd/cfd/errmess.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresysflow.hpp>
#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/fluidflowsystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/flowTools.hpp>
#include <pkg/VPN_dem-cfd/cfd/flowSolvers.hpp>
#include <pkg/VPN_dem-cfd/heat/energySolvers.hpp>

#include <omp.h>



namespace yade { // Cannot have #include directive inside.



YADE_PLUGIN((poresysflow));
CREATE_LOGGER(poresysflow);

using namespace std;

#define PI 3.14159265


poresysflow::~poresysflow()
{
	if (_debugFile.is_open())
		_debugFile.close();
	
	if (_fileToWriteResults.is_open())
		_fileToWriteResults.close();
}


/*
 * Function initiates error file:
 * 
 * Function returns nothing.
*/
void poresysflow::initErrorFile()
{
	time_t timer;
	struct tm * timeinfo;
	
	
	if (_errorFile.is_open()) _errorFile.close();
	
	_errorFile.open(writeFilePath + "VPN_cfd_error_log.txt", std::ofstream::trunc);
	
	time(&timer);
	timeinfo = localtime(&timer);
	
	_errorFile << "RUN TIME ERROR LOG:   " << asctime(timeinfo);
	_errorFile << "\n";
	
	_errorFile.close();
}


/*
 * Function initiates results file:
 * 
 * Function returns nothing.
*/
void poresysflow::initResultsFile()
{
	if (!_fileToWriteResults.is_open())
	{
		_fileToWriteResults.open(writeFilePath + "VPN_results_CFD.txt", std::ofstream::trunc);
		_fileToWriteResults << "\n                             RESULTS OF COMPUTING\n\n\n";
		_fileToWriteResults.flush();
	}
}


/*
 * Function closes results file:
 * 
 * Function returns nothing.
*/
void poresysflow::closeResultsFile()
{
	if (_fileToWriteResults.is_open())
	{
		_fileToWriteResults.flush();
		_fileToWriteResults.close();
	}
}


/*
 * Function opens results file of controlling fluxBC:
 * 
 * Function returns nothing.
*/
void poresysflow::openFluxBCresultsFile()
{
	time_t timer;
	struct tm * timeinfo;
	
	
	if (!_fluxBCfile.is_open())
	{
		time(&timer);
		timeinfo = localtime(&timer);
	
		_fluxBCfile.open(writeFilePath + "VPN_results_CFD_fluxBC.txt", std::ofstream::trunc);
		_fluxBCfile << "CONTROL fluxBC LOG:   " << asctime(timeinfo);
		_fluxBCfile << "\n";
		
		_fluxBCfile.flush();
	}
}


/*
 * Function closes results file of controlling fluxBC:
 * 
 * Function returns nothing.
*/
void poresysflow::closeFluxBCresultsFile()
{
	if (_fluxBCfile.is_open())
	{
		_fluxBCfile.flush();
		_fluxBCfile.close();
	}
}


/*
 * Function reopens debug file:
 * dbFile	- debug output stream.
 * 
 * Function returns nothing.
*/
void poresysflow::reopenDebugFile()
{
	if (_debugFile.is_open())
	{
		_debugFile.flush();
		_debugFile.close();
	}

	
	time_t timer;
	struct tm * timeinfo;
	std::string fpath = writeFilePath + "VPN_cfd_debug_log.txt";

	time(&timer);
	timeinfo = localtime(&timer);

	_debugFile.open(fpath, std::ofstream::trunc);
	_debugFile << "DEBUG INFORMATION:   Iteration no. = " << _incNumber << ",   Time = " << asctime(timeinfo) << "\n\n";
}


/*
 * Function closes debug output stream to file:
 * dbFile	- debug output stream.
 * 
 * Function returns nothing.
*/
void poresysflow::closeDebugFile()
{
	if (_debugFile.is_open())
		_debugFile.close();
}


/*
 * Function opens or closes the file with computations results:
 * setRes	- true open file, false close file.
 * 
 * Function returns nothing.
*/
void poresysflow::setResToFile(bool setRes)
{
	_writeResultsToFile = setRes;
}


/*
 * Function sets a number of iterations to skip when writing results to file:
 * noSkip	- number of iterations to skip.
 * 
 * Function returns nothing.
*/
void poresysflow::setResToSkip(int noSkip)
{
	_writeResIterToSkip = noSkip;
}


/*
 * Functions sets console displey mode:
 * opMode = runMode					- displays only runtime messages,
 * opMode = testModeImportantOnly	- displays only basic test messages,
 * opMode = testModeFull			- displays all available test messages.
 * 
 * Function returns nothing.
 */
void poresysflow::setRunMode(int opMode)
{
	_opMode = opMode;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function initiates simulation (calculations) of pores system.
 * Function must run before running simulation:
 * psInitCond	- initial conditions (initial Pressure magnitude),
 * psFilledVol	- initial water fill ratio in pores system, from 0.0 to 1.0.
 * 
 * Function returns error status.
 */
bool poresysflow::initPoreSystem(Real psInitPress, Real psInitTemp, Real psFillRate)
{
	bool err = false;

	
	Real press = psInitPress;
	Real initTemperature = includeEnegyEquation ? psInitTemp : operatingTemperature;

	_initialPressure = psInitPress;
	_psFillRate = psFillRate;
	_simulTime = 0.0;
	_incNumber = 0;
	skippedIter = 0;
	initFluidTemperature = psInitTemp;

	/* ************************************************** */
	/* INITIALIZATION OF TOOLS MODULE ******************* */
	ftools.gasEOS_IdealGas_model = gasEOS_IdealGas_model;
	ftools.fullEOSmodel = fullEOSmodel;

	ftools.P_ref = P_ref;
	ftools.gasCompressFactor = gasCompressFactor;
	ftools.gasConstant = gasConstant;
	ftools.gasMi = gasMi;
	ftools.gasCriticalTemperature = gasCriticalTemperature;
	ftools.gasCriticalPressure = gasCriticalPressure;
	ftools.gasAcentricCoefficient = gasAcentricCoefficient;

	ftools.liquidCf = liquidCf;
	ftools.liquidContactAngle = liquidContactAngle;
	ftools.liquidInterfacialTension = liquidInterfacialTension;
	ftools.liquidKf = liquidKf;
	ftools.liquidMaxCapillaryAperture = liquidMaxCapillaryAperture;
	ftools.liquidMi = liquidMi;
	ftools.liquidMinCapillaryAperture = liquidMinCapillaryAperture;
	ftools.liquidRo_ref = liquidRo_ref;
	ftools.liquidCriticalTemperature = liquidCriticalTemperature;
	ftools.liquidCriticalPressure = liquidCriticalPressure;
	ftools.liquidAcentricCoefficient = liquidAcentricCoefficient;
	ftools.liquidMolecularWeight = liquidMolecularWeight;

	ftools.fluidRefrenceTemperature = fluidRefrenceTemperature;

	ftools.gasMolecularWeight = gasMolecularWeight;
	ftools.operatingTemperature = operatingTemperature;
	ftools._initialPressure = _initialPressure;
	ftools.increasePeakFlowCoeff = increasePeakFlowCoeff;
	ftools.increaseUpStreamFlowCoeff = increaseUpStreamFlowCoeff;
	ftools._psFillRate = _psFillRate;
	ftools.writeFilePath = writeFilePath;
	ftools.fractPrecision = fractPrecision;
	ftools.fractRoundOrder = fractRoundOrder;
	ftools.isQuietMode = isQuietMode;
	ftools.initFluidTemperature = initFluidTemperature;
	ftools.includeEnegyEquation = includeEnegyEquation;
	ftools.writeMainPathTrackerToFile = writeMainPathTrackerToFile;
	ftools.pathfinderCriterion_global_local = pathfinderCriterion_global_local;
	ftools.pathFinder_circle_coeff = pathFinder_circle_coeff;
	ftools.heatBCinPoreVolume = heatBCinPoreVolume;
	/* ************************************************** */


	/* ************************************************** */
	/* INITIALIZATION OF SOLVER MODULE ****************** */
	fsolvers.gasEOS_IdealGas_model = gasEOS_IdealGas_model;
	fsolvers.fullEOSmodel = fullEOSmodel;

	fsolvers.P_ref = P_ref;
	fsolvers._initialPressure = _initialPressure;
	fsolvers._psFillRate = _psFillRate;
	fsolvers.boundaryFreePermeability = boundaryFreePermeability;
	fsolvers.channelT2TapertureCoeff = channelT2TapertureCoeff;
	fsolvers.gasCompressFactor = gasCompressFactor;
	fsolvers.gasConstant = gasConstant;
	fsolvers.gasMi = gasMi;
	fsolvers.gasCriticalTemperature = gasCriticalTemperature;
	fsolvers.gasCriticalPressure = gasCriticalPressure;
	fsolvers.gasAcentricCoefficient = gasAcentricCoefficient;
	fsolvers.gasMolecularWeight = gasMolecularWeight;

	fsolvers.fluidRefrenceTemperature = fluidRefrenceTemperature;

	fsolvers.illTrianglesDetect = illTrianglesDetect;
	fsolvers.includeCapillaryPressure = includeCapillaryPressure;
	fsolvers.use_SNAP_OFF_model = use_SNAP_OFF_model;
	fsolvers.liquidContactAngle = liquidContactAngle;
	fsolvers.liquidInterfacialTension = liquidInterfacialTension;
	fsolvers.liquidKf = liquidKf;
	fsolvers.liquidMaxCapillaryAperture = liquidMaxCapillaryAperture;
	fsolvers.liquidMi = liquidMi;
	fsolvers.liquidMinCapillaryAperture = liquidMinCapillaryAperture;
	fsolvers.liquidRo_ref = liquidRo_ref;
	fsolvers.liquidCriticalTemperature = liquidCriticalTemperature;
	fsolvers.liquidCriticalPressure = liquidCriticalPressure;
	fsolvers.liquidAcentricCoefficient = liquidAcentricCoefficient;
	fsolvers.liquidMolecularWeight = liquidMolecularWeight;

	fsolvers.operatingTemperature = operatingTemperature;
	fsolvers.updatePoreVolumes = updatePoreVolumes;
	fsolvers.initFluidTemperature = initFluidTemperature;

	fsolvers.avgDiameter = avgDiameter;
	fsolvers.porosity = porosity;

	fsolvers.fractPrecision = fractPrecision;
	fsolvers.maxGradPressure = maxGradPressure;
	fsolvers.heatBCinPoreVolume = heatBCinPoreVolume;
	fsolvers.Runge_Kutta_correction = Runge_Kutta_correction;
	/* ************************************************** */



	if (!run_in_DEM_THM_mode)
	{
		cfinder.isQuietMode = isQuietMode;
		cfinder.pathFinder_circle_coeff = pathFinder_circle_coeff;
		cfinder.writeFilePath = writeFilePath;
		cfinder.writeMainPathTrackerToFile = writeMainPathTrackerToFile;
		cfinder.pathFinder_bottom_circle_coeff = pathFinder_bottom_circle_coeff;
		cfinder.pathFinder_vertical_limits = pathFinder_vertical_limits;
		cfinder.writeCrackPathFinderResultsTofile = writeCrackPathFinderResultsTofile;
	}


	err = ftools.checkILLducts(gridStatus::oldGrid, porecracksys);
	if (err) return true;

	if (psFillRate <= fractPrecision)
		psFillRate = 0.0;

	for (int i = 0; i < porecracksys._poresysList[gridStatus::oldGrid].getPoresNo(); i++)
	{
		Real newGasRo = 0.0;
		Real newLiquidRo = 0.0;
		pore currPore = porecracksys._poresysList[gridStatus::oldGrid].getPoreAccess(i);


		/* ASSIGN INITIAL PRESSURE TO PORE */
		porecracksys._poresysList[gridStatus::oldGrid].setPoreAvgPressure_prev(i,press);
		porecracksys._poresysList[gridStatus::oldGrid].setPoreAvgPressure_next(i,press);

		/* FULL MULTIPHASE FLOW */
		porecracksys._poresysList[gridStatus::oldGrid].setPoreLiquidFracture_prev(i, psFillRate);
		porecracksys._poresysList[gridStatus::oldGrid].setPoreLiquidFracture_next(i, psFillRate);


		// COMPUTE DENSITIES ********************************************
		std::pair<Real, Real>	densities = ftools.getFluidPhasesDensities(press, initTemperature);

		newGasRo = densities.first;
		newLiquidRo = densities.second;
		// **************************************************************


		porecracksys._poresysList[gridStatus::oldGrid].setPoreLiquidRo_prev(i, newLiquidRo);
		porecracksys._poresysList[gridStatus::oldGrid].setPoreLiquidRo_next(i, newLiquidRo);

		porecracksys._poresysList[gridStatus::oldGrid].setPoreGasRo_prev(i, newGasRo);
		porecracksys._poresysList[gridStatus::oldGrid].setPoreGasRo_next(i, newGasRo);


		porecracksys._poresysList[gridStatus::oldGrid].setPoreTemperature_prev(i, initTemperature);
		porecracksys._poresysList[gridStatus::oldGrid].setPoreTemperature_next(i, initTemperature);


		if (includeEnegyEquation)
		{
			Real cp_eff = ( (currPore.pBCtype == pore::fluxBC) || ( (currPore.pBCtype == pore::pressureBC) && !currPore.isBCconservative ) ) ? currPore.liquid_cp : (currPore.gas_cp * (1.0 - psFillRate) + currPore.liquid_cp * psFillRate);
			Real energy = cp_eff * (initTemperature - fluidRefrenceTemperature);


			porecracksys._poresysList[gridStatus::oldGrid].setPoreEnergy_prev(i, energy );
			porecracksys._poresysList[gridStatus::oldGrid].setPoreEnergy_next(i, energy );
		}
	}

	/* ADD DUCTS TO PORES */
	err = porecracksys._poresysList[gridStatus::oldGrid].setDuctsToPores();
	if (err) return true;


	_isEnvInitiated = true;
	initErrorFile();


	/* COPY from old grid to new grid */
	const poresystem temp = porecracksys._poresysList[gridStatus::oldGrid];
	porecracksys._poresysList[gridStatus::newGrid] = temp;

	
	
	
	if (_opMode == runModeType::debugMode)
	{
		reopenDebugFile();
		
		_debugFile << "\nINITIATION STAGE (data on NEW grid and previous values):\n\n\n";
		
		for (int i = 0; i < porecracksys._poresysList[gridStatus::newGrid].getPoresNo(); i++)
		{
			_debugFile << "Pore no. = " << i << "\n";
			_debugFile << "      Pressure              = " << porecracksys._poresysList[gridStatus::newGrid].getPoreAvgPressure_prev(i) << " Pa\n";
			_debugFile << "      Liquid phase fraction = " << porecracksys._poresysList[gridStatus::newGrid].getPoreLiquidFracture_prev(i) << " (-)\n";
			_debugFile << "      Gas phase fraction    = " << porecracksys._poresysList[gridStatus::newGrid].getPoreGasFracture_prev(i) << " (-)\n";
			_debugFile << "      Liquid phase density  = " << porecracksys._poresysList[gridStatus::newGrid].getPoreLiquidRo_prev(i) << " kg/m3\n";
			_debugFile << "      Gas phase density     = " << porecracksys._poresysList[gridStatus::newGrid].getPoreGasRo_prev(i) << " kg/m3\n";
			
			if (includeEnegyEquation)
			{
				_debugFile << "      Temperature           = " << porecracksys._poresysList[gridStatus::newGrid].getPoreTemperature_prev(i) << " K\n";
				_debugFile << "      Energy                = " << porecracksys._poresysList[gridStatus::newGrid].getPoreEnergy_prev(i) << " J/kg\n";
				_debugFile << "      Gas cp                = " << porecracksys._poresysList[gridStatus::newGrid].getGasCp(i) << " J/(kg K)\n";
				_debugFile << "      Liquid cp             = " << porecracksys._poresysList[gridStatus::newGrid].getLiquidCp(i) << " J/(kg K)\n";
				_debugFile << "      Gas lambda            = " << porecracksys._poresysList[gridStatus::newGrid].getGasLambda(i) << " W/(m K)\n";
				_debugFile << "      Liquid lambda         = " << porecracksys._poresysList[gridStatus::newGrid].getLiquidLambda(i) << " W/(m K)\n";
				_debugFile << "      Fluid ref.temperature = " << fluidRefrenceTemperature << " J/(kg K)\n";
			}
		}
		
		if (!includeEnegyEquation)
			_debugFile.close();
	}
	

	return err;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function initiates simulation (calculations) of pores system.
 * Function must run before running simulation:
 * psInitCond	- initial conditions (initial Pressure magnitude),
 * psFilledVol	- initial water fill ratio in pores system, from 0.0 to 1.0.
 * 
 * Function returns error status.
 */
bool poresysflow::initCellSystem(Real csInitTemp)
{
	bool err = false;


	initSpheresTemperature = csInitTemp;

	/* ************************************************** */
	/* INITIALIZATION OF TOOLS MODULE ******************* */
	ftools.initSpheresTemperature = initSpheresTemperature;
	/* ************************************************** */


	/* ************************************************** */
	/* INITIALIZATION OF SOLVER MODULE ****************** */
	esolvers.gasEOS_IdealGas_model = gasEOS_IdealGas_model;
	esolvers.fullEOSmodel = fullEOSmodel;

	esolvers._initialPressure = _initialPressure;
	esolvers._psFillRate = _psFillRate;
	esolvers.boundaryFreePermeability = boundaryFreePermeability;
	esolvers.channelT2TapertureCoeff = channelT2TapertureCoeff;


	esolvers.gasCompressFactor = gasCompressFactor;
	esolvers.gasConstant = gasConstant;
	esolvers.gasMi = gasMi;
	esolvers.gasCriticalTemperature = gasCriticalTemperature;
	esolvers.gasCriticalPressure = gasCriticalPressure;
	esolvers.gasAcentricCoefficient = gasAcentricCoefficient;
	esolvers.gasMolecularWeight = gasMolecularWeight;
	esolvers.gasSpecificHeat = gasSpecificHeat;
	esolvers.gasThemalCoefficient = gasThemalCoefficient;

	esolvers.fluidRefrenceTemperature = fluidRefrenceTemperature;

	esolvers.illTrianglesDetect = illTrianglesDetect;
	esolvers.includeCapillaryPressure = includeCapillaryPressure;

	esolvers.P_ref = P_ref;
	esolvers.liquidContactAngle = liquidContactAngle;
	esolvers.liquidInterfacialTension = liquidInterfacialTension;
	esolvers.liquidKf = liquidKf;
	esolvers.liquidMaxCapillaryAperture = liquidMaxCapillaryAperture;
	esolvers.liquidMi = liquidMi;
	esolvers.liquidMinCapillaryAperture = liquidMinCapillaryAperture;
	esolvers.liquidRo_ref = liquidRo_ref;
	esolvers.liquidCriticalTemperature = liquidCriticalTemperature;
	esolvers.liquidCriticalPressure = liquidCriticalPressure;
	esolvers.liquidAcentricCoefficient = liquidAcentricCoefficient;
	esolvers.liquidMolecularWeight = liquidMolecularWeight;
	esolvers.liquidSpecificHeat = liquidSpecificHeat;
	esolvers.liquidThemalCoefficient = liquidThemalCoefficient;

	esolvers.updatePoreVolumes = updatePoreVolumes;

	esolvers.initFluidTemperature = initFluidTemperature;
	esolvers.initSolidTemperature = initSpheresTemperature;
	esolvers.operatingTemperature = operatingTemperature;
	
	esolvers.avgDiameter = avgDiameter;
	esolvers.porosity = porosity;
	
	esolvers.heatCorrectCoeff = heatCorrectCoeff;
	esolvers.heatBCinPoreVolume = heatBCinPoreVolume;
	
	esolvers.Runge_Kutta_correction = Runge_Kutta_correction;
	/* ************************************************** */


	for (int i = 0; i < (int)porecracksys._spheresysList[gridStatus::oldGrid].cellsList.size(); i++)
	{
		Real	cp = porecracksys._spheresysList[gridStatus::oldGrid].cellsList[i].cp;
		Real	energy = cp * (csInitTemp - fluidRefrenceTemperature);

		/* Assign initial temperature to cell */
		porecracksys._spheresysList[gridStatus::oldGrid].cellsList[i].prev_Temperature = csInitTemp;
		porecracksys._spheresysList[gridStatus::oldGrid].cellsList[i].next_Temperature = csInitTemp;

		porecracksys._spheresysList[gridStatus::oldGrid].cellsList[i].prev_Energy = energy;
		porecracksys._spheresysList[gridStatus::oldGrid].cellsList[i].next_Energy = energy;
	}

	
	/* COPY from old grid to new grid */
	const cellsystem tmp = porecracksys._spheresysList[gridStatus::oldGrid];
	porecracksys._spheresysList[gridStatus::newGrid] = tmp;
	
	
	
	if (_opMode == runModeType::debugMode)
	{
		std::cerr << "\n\n";
		
		for (int i = 0; i < (int)porecracksys._spheresysList[gridStatus::newGrid].cellsList.size(); i++)
		{
			_debugFile << "Cell no. = " << i << "\n";
			_debugFile << "      Temperature           = " << porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].prev_Temperature << " K\n";
			_debugFile << "      Energy                = " << porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].prev_Energy << " J/kg\n";
			_debugFile << "      Specific heat cp      = " << porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].cp << " J/(kg K)\n";
			_debugFile << "      Lambda                = " << porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].lambda << " W/(m K)\n";
		}
		
		_debugFile.close();
	}
	
	

	return err;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function checks basic definitions and initialization of pore & crack systems
 * 
 * Function returns error status
 */
bool poresysflow::checkFluidFlowSystem(Real dT)
{
    bool err = false;


	/* CHECKING */
	if (!_isEnvInitiated)
	{
		sprintf(errBuffor, "Simulation hasn't been initiated. Initiate simulationm first."); ftools.writeToErrorFile(errBuffor, _errorFile);
		return errM.raport(errmess::error, "Simulation hasn't been initiated. Initiate simulationm first.");
	}

    return err;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function runs control procedure of fluxBC boundary conditions.
 * 
 * Function returns nothing.
 */
void poresysflow::adjustFluxBC()
{
	pore currPore;
	Real corCoeff = 0.0;
	Real dP = 0.0;
	Real powExp = 0.3333333333;
	
	
	for (int i = 0; i < porecracksys._poresysList[gridStatus::newGrid].getPoresNo(); i++)
	{
		if (porecracksys._poresysList[gridStatus::newGrid].getPoreBCtype(i) == pore::fluxBC)
		{
			currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
			dP = currPore.pPressure_prev - fluxBCmaxPressure;
			
			if (currPore.pPressure_prev > fluxBCmaxPressure)
			{
				corCoeff = 1.0 - pow(dP, powExp) / pow(fluxBCpressureHisteresis, powExp);
				
				if (corCoeff < 0.0)
					corCoeff = 0.0;
				
				porecracksys._poresysList[gridStatus::newGrid].setPoreBCvalue(i, corCoeff * currPore.pBCvalue, currPore.isBCconservative);
			}
		}
	}
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function outputs time in seconds that passed from last calling this function.
 * 
 * Function returns current time in number of ticks.
 */
int poresysflow::perfomanceProfiler(std::string str, int timeMarker)
{
	int retTimeMarker;
	
	retTimeMarker = clock();
	printf ("        %s : %f s\n", str.c_str(), ((float)( retTimeMarker - timeMarker) )/CLOCKS_PER_SEC);
	
	
	return retTimeMarker;
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function computes additional variables in NEW GRID at time step n+1.
 * 
 * Function returns nothing.
 */
void poresysflow::computeAdditionalVariables()
{
	if (fabs(maxVel_Qphase) > fabs(maxVel_Pphase))
	{
		velTimeDeriv = (fabs(maxVel_Qphase) - prevMaxVelocity) / _dTime;
		prevMaxVelocity = fabs(maxVel_Qphase);
	}
	else
	{
		velTimeDeriv = (fabs(maxVel_Pphase) - prevMaxVelocity) / _dTime;
		prevMaxVelocity = fabs(maxVel_Pphase);
	}
	
	if (velTimeDeriv > velTimeDerivLimiter)
		velTimeDeriv = velTimeDerivLimiter;
	else if (velTimeDeriv < 0.0)
		velTimeDeriv = 0.0;
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function computes voluemtric flow rates on defined boundaries in NEW GRID at time step n+1.
 * 
 * Function returns error status.
 */
void poresysflow::computeFluxesOnBoundaries(std::map< int, std::vector< int > >& boundPores, std::vector< std::pair< int, Real > >& boundFluxes)
{
	bool err = false;

	
	err = computePoreFluxesOnBoundaries(boundPores, boundFluxes);

	if (isPerformanceProfilerON)
		timeMarker_1 = perfomanceProfiler("Running computePoreFluxesOnBoundaries", timeMarker_1);

	if (!err)
	{
		if (!isQuietMode)
			std::cerr << "INFO: Fluxes have been computed\n";
	}
	else
	{
		sprintf(errBuffor, "Computing of fluid flow fluxes on boundaries has failed. Probably, the boundary conditions are defined improperly."); ftools.writeToErrorFile(errBuffor, _errorFile);
		errM.raport(errmess::error, "Computing of fluid flow fluxes on boundaries has failed. Probably, the boundary conditions are defined improperly.");
		return;
	}
	
	
	return;
}


/*
 * Function retrieves upper time step limit, according to Courant-Friedrichs-Lewy criterion:
 * psNo	- grid number ( 0 - old grid, 1 - new grid )
 * 
 * Function returns time step limit.
 */
Real poresysflow::getMAXtimestep(int psNo)
{
	Real maxTimeStep = 0.01;
	Real minChLength = 0.0;
	Real maxVelocity = 0.0;
	


	minChLength = minChennelLength;

	if (maxVelocity < fabs(maxVelS2S_Pphase))
		maxVelocity = fabs(maxVelS2S_Pphase);

	if (maxVelocity < fabs(maxVelS2S_Qphase))
		maxVelocity = fabs(maxVelS2S_Qphase);

	if (maxVelocity < fabs(maxVelT2T_Pphase))
		maxVelocity = fabs(maxVelT2T_Pphase);

	if (maxVelocity < fabs(maxVelT2T_Qphase))
		maxVelocity = fabs(maxVelT2T_Qphase);


	if (maxVelocity == 0.0)
		maxTimeStep = 0.01;
	else
		maxTimeStep = courantNumber * minChLength / maxVelocity;

	
	return maxTimeStep;
}


/*
 * Function stores current pressure, alfa Q, temperature and energy:
 * 
 * Function returns nothing.
 */
void poresysflow::storecurrentSolverResults()
{
	int		poresNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	int		cellsNo = porecracksys._spheresysList[gridStatus::newGrid].cellsList.size();
	int		counter = -1;
	
	/* ******************************************* */
	/* STORE PRESSURE AND ALFA Q ***************** */
	


	arch_vectorX.setZero();
	arch_vectorAlfaQ.setZero();
	arch_vectorT.setZero();
	arch_vectorE.setZero();
	
	if (includeEnegyEquation)
	{
		arch_vectorX.resize(poresNo+cellsNo);
		arch_vectorAlfaQ.resize(poresNo+cellsNo);
		arch_vectorT.resize(poresNo+cellsNo);
		arch_vectorE.resize(poresNo+cellsNo);
	}
	else
	{
		arch_vectorX.resize(poresNo);
		arch_vectorAlfaQ.resize(poresNo);
	}

	for (int i = 0; i < poresNo; i++)
	{
		pore	currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);

		counter++;
		
		arch_vectorX[counter] = currPore.pPressure_prev;
		arch_vectorAlfaQ[counter] = currPore.alfaQ_prev;
		
		if (includeEnegyEquation)
		{
			arch_vectorT[counter] = currPore.temperature_prev;
			arch_vectorE[counter] = currPore.prev_Energy;
		}
	}
	/* ******************************************* */
	
	
	
	/* ******************************************* */
	/* STORE TEMPERATURE AND ENERGY ************** */
	if (includeEnegyEquation)
	{
		for (int i = 0; i < cellsNo; i++)
		{
			counter++;
			
			arch_vectorT[counter] = porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].prev_Temperature;
			arch_vectorE[counter] = porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].prev_Energy;
		}
	}
	/* ******************************************* */
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function runs solvers to compute variables in NEW GRID at time step n+1.
 * 
 * Function returns error status.
 */
std::pair<bool, Real> poresysflow::solveEquations(bool skipTransformation, Real prev_dT, Real curr_dT)
{
	flowTools::solMessageType	runErr = flowTools::solveSuccess;
	bool						oldVelocity = false;
	bool						oldTemperature = false;
	

	maxPoreVelocity = -1e20;
	maxFreeBCflux = -1e20;



	/* ************************************************************* */
	/* FLUID FLOW EQUATIONS **************************************** */
	/* !!!!!!!!!  DENSITIES ARE UPDATED AUTOMATICALY BY SOLVER ***** */
	runErr = solveFluidFlowEquations(skipTransformation, prev_dT, curr_dT);

	if ( (runErr == flowTools::solveError) || (runErr == flowTools::solveNotConverged) )
	{
		errM.raport(errmess::error, "Solution on new grid failed.");
		return std::pair<bool, Real>(true, _simulTime);
	}

	if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running fluid flow solver", timeMarker_1);
	/* END OF FLUID FLOW EQUATIONS ********************************* */
	/* ************************************************************* */



	/* ********************************************************* */
	/* ENERGY EQUATION ***************************************** */
	if (includeEnegyEquation)
	{
		oldVelocity = false;
		ftools.updateVelocitiesInHeatPores(porecracksys, heatpores, oldVelocity);

		runErr = solveEnergyEquation(prev_dT, curr_dT, skipTransformation);

		if (runErr == flowTools::solveError)
		{
			errM.raport(errmess::error, "Solution on new grid failed.");
			return std::pair<bool, Real>(true, _simulTime);
		}

		if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running energy equation solver", timeMarker_1);
	}
	/* END OF ENERGY EQUATION ********************************** */
	/* ********************************************************* */



	/* ********************************************************* */
	/* UPDATE MATERIAL PROPERTIES ****************************** */
	{
		oldTemperature = false;
		ftools.updateMaterialProperties(porecracksys, oldTemperature);
	}
	/* END OF UPDATE MATERIAL PROPERTIES *********************** */

	

	/* COMPUTE ADDITIONAL VARIABLES ************************* */
	computeAdditionalVariables();
	/* END OF SOLVING FLOW PROBLEM ON NEW GRID ************** */
	/* ****************************************************** */
	/* ****************************************************** */

	

	if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Updating material properties", timeMarker_1);
	
	
	return std::pair<bool, Real>(false, _simulTime);
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function sets initial values in NEW GRID at time step n.
 * 
 * Function returns error status.
 */
std::pair<bool, Real> poresysflow::setInitialValues(int noPores_NewGrid)
{
	Real					maxSpecY = -1e20;
	Real					minSpecY = 1e20;
	Real					maxSpecX = -1e20;
	Real					minSpecX = 1e20;
	Real					specLengthX = 0.0;
	Real					specLengthY = 0.0;
	Real					sumPoreCirc = 0.0;
	Real					poreCirc = 0.0;
	pore					checkPore;
	std::pair<bool, Real>	ret;
	
	
	
	isFreeBC = false;
	avgPoreVolume = 0.0;
	fluxBCdefined = false;

	/* PREPARING BASIC DATA ********************************* */
	fluxBCdefined = false;
	sumPoreCirc = 0.0;

	if (_opMode == runModeType::debugMode)
		_debugFile << "\n\nPORE PARAMETERS :\n";

	for (int i = 0; i < noPores_NewGrid; i++)
	{
		/* CHECKING PORES VOLUMES IN NEW GRID ******************* */
		if (porecracksys._poresysList[gridStatus::newGrid].getPoreVolume(i) <= 0.0)
		{
			sprintf(errBuffor, "Volume of pore [%d] in new grid is equel or less than ZERO, V = %1.20e m3.", i, porecracksys._poresysList[gridStatus::newGrid].getPoreVolume(i)); ftools.writeToErrorFile(errBuffor, _errorFile);
			errM.raport(errmess::error, "ZERO (!) pore volume identified.");
			return std::pair<bool, Real>(true, _simulTime);
		}


		/* CHECKING WHETHER fluxBC MUST BE CONTROLLED */
		if ( (porecracksys._poresysList[gridStatus::newGrid].getPoreBCtype(i) == pore::fluxBC) && (fluxBCcontrolled) )
			fluxBCdefined = true;


		/* COMPUTING SPECIMEN DIMENSIONS */
		checkPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);


		if (maxSpecY < checkPore.vertexes[0][1])	maxSpecY = checkPore.vertexes[0][1];
		if (maxSpecX < checkPore.vertexes[0][0])	maxSpecX = checkPore.vertexes[0][0];
		if (maxSpecY < checkPore.vertexes[1][1])	maxSpecY = checkPore.vertexes[1][1];
		if (maxSpecX < checkPore.vertexes[1][0])	maxSpecX = checkPore.vertexes[1][0];
		if (maxSpecY < checkPore.vertexes[2][1])	maxSpecY = checkPore.vertexes[2][1];
		if (maxSpecX < checkPore.vertexes[2][0])	maxSpecX = checkPore.vertexes[2][0];

		if (minSpecY > checkPore.vertexes[0][1])	minSpecY = checkPore.vertexes[0][1];
		if (minSpecX > checkPore.vertexes[0][0])	minSpecX = checkPore.vertexes[0][0];
		if (minSpecY > checkPore.vertexes[1][1])	minSpecY = checkPore.vertexes[1][1];
		if (minSpecX > checkPore.vertexes[1][0])	minSpecX = checkPore.vertexes[1][0];
		if (minSpecY > checkPore.vertexes[2][1])	minSpecY = checkPore.vertexes[2][1];
		if (minSpecX > checkPore.vertexes[2][0])	minSpecX = checkPore.vertexes[2][0];


		/* COMPUTING CIRCUMFERENCE OF PORE */
		poreCirc = sqrt( pow(checkPore.vertexes[0][0] - checkPore.vertexes[1][0], 2.0) + pow(checkPore.vertexes[0][1] - checkPore.vertexes[1][1], 2.0) );
		poreCirc += sqrt( pow(checkPore.vertexes[1][0] - checkPore.vertexes[2][0], 2.0) + pow(checkPore.vertexes[1][1] - checkPore.vertexes[2][1], 2.0) );
		poreCirc += sqrt( pow(checkPore.vertexes[2][0] - checkPore.vertexes[0][0], 2.0) + pow(checkPore.vertexes[2][1] - checkPore.vertexes[0][1], 2.0) );
		sumPoreCirc += poreCirc;

		if (checkPore.pBCtype == pore::free)
			isFreeBC = true;

		/* COMPUTING AVERAGE VOLUME OF PORE */
		avgPoreVolume += checkPore.pVolume;
	}

	specLengthX  = maxSpecX - minSpecX;
	specLengthY  = maxSpecY - minSpecY;
	avgPoreCircumference = sumPoreCirc / noPores_NewGrid;

	if (specLengthY > specLengthX)
		maxSpecLength = specLengthY;
	else
		maxSpecLength = specLengthX;

	avgPoreVolume = avgPoreVolume / noPores_NewGrid;

	
	return std::pair<bool, Real>(false, _simulTime);
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function checks what pores volume in OLD GRID has been transformed to pore in NEW GRID at time step n.
 * 
 * Function returns nothing
 */
void poresysflow::checkingPoresEvolution(int noPores_NewGrid)
{
	Real transPerc = 0.0;
	Real sumVol = 0.0;
	pore checkPore;

	for (int i = 0; i < noPores_NewGrid; i++)
	{
		_debugFile << "\nPore [" << i << "] connects to:\n";

		checkPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);

		for ( std::vector<std::pair<int, pore::connectType>>::iterator it = checkPore.neighbors.begin(); it != checkPore.neighbors.end(); it++)
		{
			std::pair<int, pore::connectType>		neighbor = *it;
			
			if (neighbor.second == pore::toPore)
				_debugFile << "    Connection to pore [" << neighbor.first << "]\n";
			else if (neighbor.second == pore::toCell)
				_debugFile << "    Connection to cell [" << neighbor.first << "]\n";
			else if (neighbor.second == pore::toPore_S2S)
				_debugFile << "    Connection by S2S channel to pore [" << neighbor.first << "]\n";
			else if (neighbor.second == pore::toBoundary)
				_debugFile << "    Connection to boundary\n";
		}

		_debugFile << "\n";
	}

	/* CHECKING PORES EVOLUTION ***************************** */
	_debugFile << "\nCFD: Checking pores evolution from OLD GRID to NEW GRID\n";

	for (int i = 0; i < noPores_NewGrid; i++)
	{
		checkPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		if (checkPore.prevPoreNumbers.size() > 0)
		{
			transPerc = 0.0;
			sumVol = 0.0;

			_debugFile << "NEW pore [" << i << "] of volume = " << checkPore.pVolume << " m3, evolved from pores in OLD GRID:\n";

			for ( std::vector< std::pair< int, std::pair<int, Real> > >::iterator it = checkPore.prevPoreNumbers.begin(); it != checkPore.prevPoreNumbers.end(); it++)
			{
				transPerc = porecracksys._poresysList[gridStatus::oldGrid].getFilledPercent_next(it->second.first);
				sumVol += it->second.second;

				if (it->second.second <= 0.0)
					_debugFile << "     WARNING: New pore evolved from old pore [" << it->first << "] of " << it->second.second << " m3 volume.\n";
				else
					_debugFile << "     Liquid phase of OLD pore [" << it->second.first << "] of volume of " << it->second.second << " m3  is transferred in " << transPerc*100.0 << " %\n";
			}

			_debugFile << "     Total volume transferred from OLD pores to NEW pore is " << sumVol << " m3   (" << checkPore.pVolume*100.0/sumVol << "%)\n";
		}
	}

	_debugFile << "\n";
	_debugFile.flush();
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function transforms all computational results on time step n from OLD GRID to NEW GRID (after remeshing).
 * 
 * Function returns error status
 */
std::pair<bool, Real> poresysflow::transformResults(int noPores_OldGrid, fluidflowsystem& porecracksys, int coresNumber, int chunkNo)
{
	bool err = false;
	Real perc = 0.0;
	
	
	
	/* ****************************************************** */
	/* FLUID FLOW RESULTS TRANSFORMATION ******************** */
	err = transformResultsInPoresFromOldGridToNewGrid(porecracksys, coresNumber, chunkNo);

	if (err)
	{
		sprintf(errBuffor, "Pore system transformation from old grid to new grid failed."); ftools.writeToErrorFile(errBuffor, _errorFile);
		errM.raport(errmess::error, "Pore system transformation from old grid to new grid failed.");
		return std::pair<bool, Real>(true, _simulTime);
	}
	/* END OF FLUID FLOW RESULTS TRANSFORMATION ************* */
	/* ****************************************************** */



	/* ****************************************************** */
	/* HEAT TRANSFER RESULTS TRANSFORMATION ***************** */
	if (includeEnegyEquation)
	{
		err = transformResultsInSpheresFromOldGridToNewGrid(porecracksys, coresNumber, chunkNo);

		if (err)
		{
			sprintf(errBuffor, "Cells system transformation from old grid to new grid failed."); ftools.writeToErrorFile(errBuffor, _errorFile);
			errM.raport(errmess::error, "Cells system transformation from old grid to new grid failed.");
			return std::pair<bool, Real>(true, _simulTime);
		}

		/* TEST OF TRANSFERRED VOLUME OF OLD PORES TO NEW PORES */
		if (_opMode == runModeType::debugMode)
		{
			for (int i = 0; i < (int)porecracksys._spheresysList[gridStatus::oldGrid].cellsList.size(); i++)
			{
				perc = porecracksys._spheresysList[gridStatus::oldGrid].cellsList[i].oldGridPercUsed * 100.0;

				if ( (perc < 99.99) || (perc > 100.01) )
					_debugFile << "WARNING: Volume transferred from old cells [" << i << "] to cell in new grid = " << perc << " %.\n";
			}
			
			_debugFile.flush();
		}
		/* END OF HEAT TRANSFER RESULTS TRANSFORMATION ********** */
		/* ****************************************************** */
	}
	
	
	
	return std::pair<bool, Real>(false, _simulTime);
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function runs computation on time step n+1.
 * 
 * Function returns error status
 */
std::pair<bool, Real> poresysflow::runSimulation(Real prev_dT, Real curr_dT, Real dt_CFD, bool skipTransformation, Real specimenMaxSize)
{
	std::pair<bool, Real>	runErr;
	static int				noPores_NewGrid = 0;
	static int				noPores_OldGrid = 0;
	bool					err = false;
	pore					checkPore;


	

	/* CHECKING WHETHER THE SIMULAUION HAS BEEN INITAIATED ** */
	if (checkFluidFlowSystem(curr_dT))
	{
		std::cerr << "\nERROR: simulation hasn't been initiated yet!\n";
		return std::pair<bool, Real>(true, 0.0);
	}
	/* ****************************************************** */
	
	
	if (remeshingControlLogged)
	{
		if (!skipTransformation)
			_opMode = runModeType::debugMode;
		else
			_opMode = runModeType::runMode;
	}
	
	
	
	/* SETTING TIME STEP ************************************ */
	_dTime = curr_dT;
	_simulTime += _dTime;
	_incNumber += 1;
	timeMarker_1 = clock();
	
	ftools.isQuietMode = isQuietMode;
	/* ****************************************************** */
	
	
	
	if (_opMode == runModeType::debugMode)
		reopenDebugFile();
	
	

	/* ****************************************************** */
	/* GENERATING PORE SYSTEM IN NEW GRID ******************* */
	
	
	/* CHECKING ILL DUCTS AND DUCTS ON BOUNDARY ************* */
	if (!skipTransformation && run_in_DEM_THM_mode)
	{
		err = ftools.checkILLducts(gridStatus::newGrid, porecracksys);
		if (err)
		{
			std::cerr << "\nERROR: checking ILL ducts failed!\n";
			return std::pair<bool, Real>(true, _simulTime);
		}
	}

	if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running checkILLducts", timeMarker_1);
	/* ****************************************************** */
	

	/* SETTING INITIAL VALUES ******************************* */
	noPores_NewGrid = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	noPores_OldGrid = porecracksys._poresysList[gridStatus::oldGrid].getPoresNo();
	
	if (!skipTransformation)
	{
		runErr = setInitialValues(noPores_NewGrid);
		if (runErr.first)
		{
			std::cerr << "\nERROR: setting initial variables failed!\n";
			return runErr;
		}
	}
	
	if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running initial loop", timeMarker_1);
	/* ****************************************************** */
	

	/* ASSIGNING DUCTS TO PORES IN NEW GRID ***************** */
	if (!skipTransformation)
	{
		err = porecracksys._poresysList[gridStatus::newGrid].setDuctsToPores();
		if (err)
		{
			std::cerr << "\nERROR: setting channels to pores failed!\n";
			return std::pair<bool, Real>(true, _simulTime);
		}
	}

	if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running setDuctsToPores", timeMarker_1);
	/* ****************************************************** */
	
	
	/* CHECKING PORES AND CELLS EVOLUTION ******************* */
	if (!skipTransformation && run_in_DEM_THM_mode)
	{
		if (_opMode == runModeType::debugMode)
			checkingPoresEvolution(noPores_NewGrid);
	}
	/* END OF GENERATING PORE SYSTEM IN NEW GRID ************ */
	/* ****************************************************** */
	
	
	
	/* ******************************************************
	 * TRANSFORMING SOLUTION FROM OLD GRID 
	 * (time step n+1) TO NEW GRID (time step n) 
	*/
	if (!skipTransformation)
	{
		runErr = transformResults(noPores_OldGrid, porecracksys, coresNumber, chunkNo);
		if (runErr.first)
		{
			std::cerr << "\nERROR: results transformation failed!\n";
			return runErr;
		}
		
		if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running transformation results from OLD grid to NEW grid", timeMarker_1);
	}
	else
	{
		ftools.rewriteData_From_OLDGRID_Next_to_NEWGRID_Prev(porecracksys);
		
		if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Rewriting data from OLD grid to NEW grig took", timeMarker_1);
	}
	/* END OF TRANSFORMING SOLUTION ************************* */
	/* ****************************************************** */

	
	
	/* ****************************************************** */
	/* ADDITIONAL INITIAL PROCEDURES ************************ */
	/* Updates boundary conditions in pores and cell systems on NEW GRID at n time step (prev) */
	if (skipTransformation)
	{
		err = ftools.updateBoundCondInPoresAndCells(porecracksys);
		if (err)
		{
			sprintf(errBuffor, "Boundary conditions update in pore system failed."); ftools.writeToErrorFile(errBuffor, _errorFile);
			errM.raport(errmess::error, "Boundary conditions update in pore system failed.");
			return std::pair<bool, Real>(true, _simulTime);
		}

		if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running updateBoundCondInPores", timeMarker_1);
	}
	/* ****************************************************** */
	
	
	
	/* RUNS fluxBC CONTROL PROCEDURE */
	if ( fluxBCcontrolled && fluxBCdefined && run_in_DEM_THM_mode)
	{
		adjustFluxBC();
		
		if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running adjustFluxBC", timeMarker_1);
	}
	/* END OF ADDITIONAL INITIAL PROCEDURES ***************** */
	/* ****************************************************** */
		
	
	
	/* ******************************************************
	 * DETECT ILL PORES AND ELIMINATE THEM FROM CALCULATIONS
	*/
	if (!skipTransformation && illTrianglesDetect && run_in_DEM_THM_mode)
	{
		ftools.detectIllPores(porecracksys, illTrianglesTreshold, illTrianglesVolumeTreshold, avgPoreVolume, _opMode, _debugFile, coresNumber, chunkNo);
		
		if (includeEnegyEquation)
			ftools.detectIllCells(porecracksys, illTrianglesTreshold, illTrianglesVolumeTreshold, _opMode, _debugFile, coresNumber, chunkNo);
		
		if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running detectIllPores", timeMarker_1);
	}
	/* END OF ILL PORES DETECTION *************************** */
	/* ****************************************************** */
	
	

	/* ******************************************************
	 * GENERATING MAIN FLOW PATHS 
	*/
	if (!skipTransformation && run_in_DEM_THM_mode)
	{
		if ( ((increasePeakFlowCoeff != 1.0) || (increaseUpStreamFlowCoeff != 1.0)) && (isMainFlowPath.size() > 0) )
		{
			err = ftools.generateFlowPaths(porecracksys, firstIterStartPoint, copy_allStreamPaths,
											_opMode, _debugFile, _incNumber, _errorFile, lengthWeightValue,
											startPointsBC, endPointsBC, isMainFlowPath, channelsOnPath, specimenMaxSize);
			
			if (err)
			{
				std::cerr << "\nERROR: generating main flow path failed!\n";
				return std::pair<bool, Real>(true, _simulTime);
			}

			if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running generateFlowPaths", timeMarker_1);
		}
	}
	/* END OF GENERATING MAIN FLOW PATHS ******************** */
	/* ****************************************************** */

	
	/* ******************************************************
	 * SNIFFING FOR CRACK 
	*/
	if (!run_in_DEM_THM_mode)
	{
		cfinder.crack_generateCrackPaths(porecracksys, firstIterStartPoint, _opMode, _debugFile, _incNumber, _errorFile,
											startPointsBC, endPointsBC, isMainFlowPath, channelsOnPath, specimenMaxSize);
		
		if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running Crack Prediction", timeMarker_1);
	}
	/* END OF SNIFFING FOR CRACK **************************** */
	/* ****************************************************** */
	
	
	
	/* UPDATE HEAT PORE DESCRIPTION ************************* */
	if (run_in_DEM_THM_mode && includeEnegyEquation)
	{
		if (!skipTransformation)
		{
			/* UPDATE PORE NEIGHBORS ******************************** */
			err = ftools.updatePoreNeighbores(porecracksys);
			if (err)
			{
				std::cerr << "\nERROR: updating pore neighbors failed!\n";
				return std::pair<bool, Real>(true, _simulTime);
			}

			if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running update of pore neighbors", timeMarker_1);
			/* ****************************************************** */
			
			
			/* MODIFY PORES ***************************************** */
			err = ftools.updateHeatPores(porecracksys, heatpores, coresNumber, chunkNo);
			
			if (err)
			{
				std::cerr << "\nERROR: updating heatPores failed!\n";
				return std::pair<bool, Real>(true, _simulTime);
			}
			
			if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running update of heat pores list", timeMarker_1);
			/* ****************************************************** */
		}
		
		if (_opMode == runModeType::debugMode)
			ftools.checkNeighbors(porecracksys, _debugFile);
	}
	/* ****************************************************** */
	
	
	

	/* SOLVE EQATIONS *************************************** */
	if (run_in_DEM_THM_mode)
	{
		runErr = solveEquations(skipTransformation, prev_dT, curr_dT);
		if (runErr.first)
		{
			std::cerr << "\nERROR: solving equations failed!\n";
			return runErr;
		}
	}

	
	if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running solver", timeMarker_1);
	/* END OF SOLVE EQATIONS ******************************** */



	/* ****************************************************** */
	/* COMPUTE RESULTS IN CHANNELS ***************** */
	/* Computing average pressure in channels (time n+1) on NEW GRID */
	if (run_in_DEM_THM_mode)
		ftools.computeAvgPressure_In_Channels(gridStatus::newGrid, _opMode, porecracksys, _debugFile);
	
	if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running computeAvgPressure_In_Channels", timeMarker_1);
	/* END OF COMPUTE AVERAGE PRESSURE IN CHANNELS ********** */
	/* ****************************************************** */
	
	

	/* ****************************************************** */
	/* COMPUTE PORE FLUXES NORMAL TO BOUNDARIES ************** */
	if ( run_in_DEM_THM_mode && computePoreFluxes && (_psFillRate == 1.0) && (skippedIter >= _writeResIterToSkip) )
	{
		pairsBoundPore.clear();
		boundFluxesList.clear();
	
		computeFluxesOnBoundaries(pairsBoundPore, boundFluxesList);
		if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Running computeFluxesOnBoundaries", timeMarker_1);
	}
	else if ( run_in_DEM_THM_mode && computePoreFluxes && (_psFillRate != 1.0) )
	{
		if (!isQuietMode)
			std::cerr << "\nWARNING: Boundary fluxes can be computed only for pores fully filled with water.\n\n";
	}
	/* END OF COMPUTE PORE FUXES NORMAL TO BOUNDARIES ******* */
	/* ****************************************************** */
	
	

	/* ****************************************************** */
	/* WRITING RESULTS OF COMPUTATIONS TO FILE ************** */
	writeResultsToVTUfile = false;
	
	if (run_in_DEM_THM_mode)
	{
		writeControlFluxBClog();
		writeCompResultsToFile();
	}
	
	if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Writing results", timeMarker_1);
	/* END OF WRITING RESULTS OF COMPUTATIONS TO FILE ******* */
	/* ****************************************************** */
	
	
	

	
	/* ****************************************************** */
	/* FINALIZING SIMULATION ******************************** */
	/* COPY solution of pore system from NEW GRID to OLD GRID: NEW GRID is now ready to advance
	 * time increment and current results are in OLD GRID (time step n and n+1)
	*/
	porecracksys._poresysList[gridStatus::oldGrid] = porecracksys._poresysList[gridStatus::newGrid];

	if (includeEnegyEquation)
		porecracksys._spheresysList[gridStatus::oldGrid] = porecracksys._spheresysList[gridStatus::newGrid];

	if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Copying grids", timeMarker_1);
	/* END OF FINALIZING SIMULATION ************************* */
	/* ****************************************************** */
	
	
	
	
	if (_opMode == runModeType::debugMode)
		_debugFile.close();
	
	
	
	
	/* ****************************************************** */
	/* CHECKING SATURATION TEMPERATURE CRITERION ************ */
	if (includeEnegyEquation && run_in_DEM_THM_mode)
	{
		for (int i = 0; i < (int)porecracksys._poresysList[gridStatus::oldGrid].getPoresNo(); i++)
		{
			pore	cpore = porecracksys._poresysList[gridStatus::oldGrid].getPoreAccess(i);


			if (cpore.alfaQ_next > 0.0)
			{
				Real	Ts = ftools.getSaturationTemperature(cpore.pPressure_next);

				if ( cpore.temperature_next > Ts )
				{
					std::cerr << "\nERROR:  Liquid (water) phase temperature in pore  " << cpore.pNumber << "  is higher than a saturation temperature Ts = " << Ts << " K.\n\n";
					err = true;
					break;
				}
			}
		}
	}
	
	if (isPerformanceProfilerON) timeMarker_1 = perfomanceProfiler("Checking saturation temperature", timeMarker_1);
	/* ****************************************************** */

	
	

	return std::pair<bool, Real>(err, _simulTime);
}


/******************************************************************************/
/******************************************************************************/
/* Functions of Numerical Calculations ***************************************/

/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes solution at time step n+1 on NEW GRID
 * 
 * Function returns error status
 */
flowTools::solMessageType poresysflow::solveFluidFlowEquations(bool skipTransformation, Real prev_dT, Real curr_dT)
{
	bool err = false;
	int matrixAsize = 0;
	flowTools::solMessageType implicitErr = flowTools::solveSuccess;
	

	/* RUN EXPLICIT SOLVER !!!!!!!!!!!!!!!!! */
	matrixAsize = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();

	/* COMPUTES PRESSURES AND PHASES FRACTIONS */
	implicitErr = runFluidFlowExplicitSolver(matrixAsize, skipTransformation, prev_dT, curr_dT);
	if (implicitErr != flowTools::solveSuccess) return implicitErr;

	/* Updates averaged pressures in pores at time step n+1 on NEW GRID */
	/* IN CASE OF MULTIPHASE FLOW: It takes boundary conditions under consideration */
	err = ftools.updatePressuresFromSolution(matrixAsize, porecracksys, _opMode, _debugFile, vectorX, vectorAlfaQ);
	if (err) return flowTools::solveError;
	

	return implicitErr;
}



/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes solution at time step n+1 on NEW GRID
 * 
 * Function returns error status
 */
flowTools::solMessageType poresysflow::solveEnergyEquation(Real prev_dT, Real curr_dT, bool skipTransformation)
{
	flowTools::solMessageType implicitErr = flowTools::solveSuccess;
	int vectorSize = porecracksys._poresysList[gridStatus::newGrid].getPoresNo() + porecracksys._spheresysList[gridStatus::newGrid].cellsList.size();
	bool err = false;
	

	/* RUN EXPLICIT SOLVER !!!!!!!!!!!!!!!!! */
	implicitErr = runEnergyExplicitSolver(vectorSize, prev_dT, curr_dT, skipTransformation);
	if (implicitErr != flowTools::solveSuccess) return implicitErr;
	

	/* Updates averaged temperature and energy in pores and cells at time step n+1 on NEW GRID */
	err = ftools.updateTemperatureAndEnergyFromSolution(porecracksys, _opMode, _debugFile, vectorT, vectorE);
	if (err) return flowTools::solveError;

	return implicitErr;
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function transfers data from global variables of *this to object fsolvers.
 * 
 * Function returns nothing.
 */
void poresysflow::setMinMaxValuesToSolvers()
{
	fsolvers.maxReNumberP = -1e20;
	fsolvers.maxReNumberQ = -1e20;
	fsolvers.maxVelS2S_Pphase = -1e20;
	fsolvers.maxVelS2S_Qphase = -1e20;
	fsolvers.maxVelT2T_Pphase = -1e20;
	fsolvers.maxVelT2T_Qphase = -1e20;
	fsolvers.maxVel_Pphase = -1e20;
	fsolvers.maxVel_Qphase = -1e20;
	fsolvers.minChennelLength = 1e20;
	fsolvers.maxReNumberFluid = -1e20;
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function transfers data from object fsolvers to global variables of *this.
 * 
 * Function returns nothing.
 */
void poresysflow::getMinMaxValuesFromSolvers()
{
	maxReNumberP = fsolvers.maxReNumberP;
	maxReNumberQ = fsolvers.maxReNumberQ;
	maxVelS2S_Pphase = fsolvers.maxVelS2S_Pphase;
	maxVelS2S_Qphase = fsolvers.maxVelS2S_Qphase;
	maxVelT2T_Pphase = fsolvers.maxVelT2T_Pphase;
	maxVelT2T_Qphase = fsolvers.maxVelT2T_Qphase;
	maxVel_Pphase = fsolvers.maxVel_Pphase;
	maxVel_Qphase = fsolvers.maxVel_Qphase;
	minChennelLength = fsolvers.minChennelLength;
	maxReNumberFluid = fsolvers.maxReNumberFluid;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function computes pressure in virtual pores explicitly at time step n+1:
 * matrixAsize	- matrix A and vector b size = number of pores.
 * 
 * Function returns error status
 */
flowTools::solMessageType poresysflow::runFluidFlowExplicitSolver(int matrixAsize, bool skipTransformation, Real prev_dT, Real curr_dT)
{
	flowTools::solMessageType err = flowTools::solveSuccess;
	pore currPore;
	
	
	/* PREPARING VECTOR X FOR NEXT CALCULATIONS */
	vectorX.setZero();
	vectorAlfaQ.setZero();
	
	vectorX.resize(matrixAsize);
	vectorAlfaQ.resize(matrixAsize);
	
	setMinMaxValuesToSolvers();
	
	

	/* COMPUTE PORE PRESSURE IN VECTOR X AND LIQUID FRACTIONS IN VECTOR ALFAQ*/
	if (includeEnegyEquation)
		// ENERGY EQUATION IS TO BE SOLVED
		err = fsolvers.flowsolver_EOS_RealGas_Non_Isothermal(_opMode, _debugFile, vectorX,
								vectorAlfaQ, porecracksys, maxCapillaryPressure, prev_dT, curr_dT, _errorFile,
								maxPoreVelocity, maxSpecLength, maxFreeBCflux, ftools, skipTransformation, coresNumber, chunkNo);
	else
	{
		// ENERGY EQUATION ISN'T TO BE SOLVED
		if (gasEOS_IdealGas_model)
			// USE EQUATION OF STATE FOR IDEAL GAS
			err = fsolvers.flowsolver_EOS_IdealGas_Isothermal(_opMode, _debugFile, vectorX, vectorAlfaQ, porecracksys, maxCapillaryPressure, prev_dT,
																curr_dT, _errorFile, maxPoreVelocity, maxSpecLength, maxFreeBCflux, ftools, coresNumber, chunkNo, skipTransformation);
		else
			err = fsolvers.flowsolver_EOS_RealGas_Isothermal(_opMode, _debugFile, vectorX, vectorAlfaQ, porecracksys, maxCapillaryPressure, prev_dT, curr_dT, _errorFile,
										maxPoreVelocity, maxSpecLength, maxFreeBCflux, ftools, coresNumber, chunkNo, skipTransformation);
	}

	
	
	if (err != flowTools::solveSuccess)
		std::cerr << "\nERROR:   Solving flow equation failed\n";
	else
		getMinMaxValuesFromSolvers();

	

	return err;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function computes enthalpy and temperatures in virtual pores and cells explicitly at time step n+1:
 * matrixAsize	- matrix A and vector b size = number of pores.
 * 
 * Function returns error status
 */
flowTools::solMessageType poresysflow::runEnergyExplicitSolver(int vectorSize, Real prev_dT, Real curr_dT, bool skipTransformation)
{
	flowTools::solMessageType err = flowTools::solveSuccess;
	
	
	
	/* PREPARING VECTOR T and VECTOR E FOR NEXT CALCULATIONS */
	vectorT.setZero();
	vectorE.setZero();
	
	vectorT.resize(vectorSize);
	vectorE.resize(vectorSize);
	
	
	/* SOLVE ENERGY EQUATIONS IN FLUID */
	err = esolvers.energySolver_in_fluid(_opMode, _debugFile, vectorT, vectorE, porecracksys, prev_dT, curr_dT, _errorFile, ftools, heatpores, coresNumber, chunkNo, skipTransformation);
	

	
	/* SOLVE ENERGY EQUATIONS IN SPHERES */
	if (err == flowTools::solveSuccess)
		err = esolvers.energySolver_in_solid(_opMode, _debugFile, vectorT, vectorE, porecracksys, prev_dT, curr_dT, _errorFile, ftools, coresNumber, chunkNo, skipTransformation);
	


	return err;
}



/*
 * MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function transforms pore pressures and temperatures from OLD GRID onto NEW GRID
 * 
 * Function returns error status
 */
bool poresysflow::transformResultsInPoresFromOldGridToNewGrid(fluidflowsystem& porecracksys, int coresNumber, int chunkNo)
{
	bool										err = false;
	pore										poreNext;
	std::multimap< int, std::pair< int, Real> >	oldPoreEvol;
	std::pair< int, Real >						tempPair;
	Real										avgVol = 0.0;
	Real										sumVol = 0.0;
	Real										oldVol = 0.0;
	Real										newVol = 0.0;
	Real										floatErr = 1e-8;
	int											i = 0;
	int											size = (int)porecracksys._poresysList[gridStatus::newGrid].getPoresNo();

	
	/* Analyzing new pores topology (time n+1) */
	new_to_old_PoresMap.clear();
	
	
	if ((int)porecracksys._poresysList[gridStatus::newGrid].getPoresNo() <= 0)
	{
		sprintf(errBuffor, "There is no new pore mesh."); ftools.writeToErrorFile(errBuffor, _errorFile);
		return errM.raport(errmess::error, "There is no new pore mesh.");
	}
	

	
	for (i = 0; i < size; i++)
	{
		poreNext = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		sumVol += poreNext.pVolume;
		newVol = poreNext.pVolume;
			
		oldPoreEvol.clear();
		
		if (poreNext.prevPoreNumbers.size() > 0)
		{
			oldVol = 0.0;
			for (std::vector< std::pair< int, std::pair< int, Real > > >::iterator it = poreNext.prevPoreNumbers.begin(); it != poreNext.prevPoreNumbers.end(); it++)
			{
				oldPoreEvol.insert(*it);
				oldVol += it->second.second;
			}
			
			if (_opMode == runModeType::debugMode)
			{
				if ( fabs(1.0 - newVol / oldVol) > floatErr )
				{
					_debugFile << "Pore [" << i << "] ILL evolution:   old volume = " << oldVol << " m3,   new volume = " << newVol << " m3,  Volume change ratio = " << newVol/oldVol << "\n";
					_debugFile.flush();
				}
			}
		}
		else
		{
			/* The pore hasn't evolved from old pore */
			tempPair = std::pair< int, Real >(-1, 0.0);
			oldPoreEvol.insert( std::pair< int, std::pair< int, Real > >( pore::fromPore, tempPair) );
		}
		
		new_to_old_PoresMap.push_back(oldPoreEvol);
	}
	
	avgVol = sumVol / size;

	
	
	/* CHECKING EVOLUTION */
	if ((int)new_to_old_PoresMap.size() != porecracksys._poresysList[gridStatus::newGrid].getPoresNo())	
	{
		sprintf(errBuffor, "Pores evolution from old to new grid failed. Number of evolved pores isn't equal to number of pores."); ftools.writeToErrorFile(errBuffor, _errorFile);
		return errM.raport(errmess::error, "Pores evolution from old to new grid failed. Number of evolved pores isn't equal to number of pores.");
	}
	
	
	
	/* Transfoming old pores to new pore */
	if ((int)new_to_old_PoresMap.size() > 0)
	{
		int		new_to_old_PoresMap_size = (int)new_to_old_PoresMap.size();
		
		
#pragma omp parallel for schedule(dynamic,chunkNo) num_threads(coresNumber > 0 ? min(coresNumber, omp_get_max_threads()) : omp_get_max_threads()) \
								shared(_opMode, _debugFile, _errorFile, avgPoreCircumference, porecracksys, avgVol, new_to_old_PoresMap)
		
		for (i = 0; i < new_to_old_PoresMap_size; i++)
			err = ftools.transformOldPoresToNewPore(i, new_to_old_PoresMap[i], avgVol, _opMode, _debugFile, porecracksys, _errorFile, avgPoreCircumference);
	}
	else
	{
		sprintf(errBuffor, "Pores evolution from old to new grid failed. There is no connection between old and new grid."); ftools.writeToErrorFile(errBuffor, _errorFile);
		return errM.raport(errmess::error, "Pores evolution from old to new grid failed. There is no connection between old and new grid.");
	}

	
	if (!err)
	{
		/* CHECK NEW PORES IN THE PORE SYSTEM */
		bool repeatChecking = false;

		repeatChecking = check_NEW_PoresInPoreSystem(porecracksys);

		if (repeatChecking)
			check_NEW_PoresInPoreSystem(porecracksys);
	}
	
	
	return err;
}



/*
 * MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function transforms temperatures in spheres from OLD GRID into NEW GRID
 * 
 * Function returns error status
 */
bool poresysflow::transformResultsInSpheresFromOldGridToNewGrid(fluidflowsystem& porecracksys, int coresNumber, int chunkNo)
{
	bool						err = false;
	cell						cellNext;
	std::multimap< int, Real >	oldCellEvol;
	std::pair< int, Real >		tempPair;
	Real						avgVol = 0.0;
	Real						oldVol = 0.0;
	Real						newVol = 0.0;
	Real						floatErr = 1e-8;

	
	/* Analyzing new cells topology (time n+1) */
	new_to_old_CellsMap.clear();
	
	
	
	if ((int)porecracksys._spheresysList[gridStatus::newGrid].cellsList.size() <= 0)
	{
		sprintf(errBuffor, "There is no new pore mesh."); ftools.writeToErrorFile(errBuffor, _errorFile);
		return errM.raport(errmess::error, "There is no new cell mesh.");
	}
	

	for (int i = 0; i < (int)porecracksys._spheresysList[gridStatus::newGrid].cellsList.size(); i++)
	{
		cellNext = porecracksys._spheresysList[gridStatus::newGrid].cellsList[i];
		newVol = cellNext.cellVolume;
		avgVol += newVol;
			
		oldCellEvol.clear();
		
		if (cellNext.prevSphereNumbers.size() > 0)
		{
			oldVol = 0.0;
			for (std::vector< std::pair< int, Real > >::iterator it = cellNext.prevSphereNumbers.begin(); it != cellNext.prevSphereNumbers.end(); it++)
			{
				oldCellEvol.insert(*it);
				oldVol += it->second;
			}
			
			if (_opMode == runModeType::debugMode)
			{
				if ( fabs(1.0 - newVol / oldVol) > floatErr )
					_debugFile << "Cell [" << i << "] ILL evolution:   old volume = " << oldVol << " m3,   new volume = " << newVol << " m3,  Volume change ratio = " << newVol/oldVol << "\n";
			}
		}
		else
		{
			/* The cell hasn't evolved from old cells */
			tempPair = std::pair< int, Real >(-1, 0.0);
			oldCellEvol.insert( tempPair );
		}
		
		new_to_old_CellsMap.push_back(oldCellEvol);
	}
	
	avgVol = avgVol / porecracksys._spheresysList[gridStatus::newGrid].cellsList.size();

	
	
	/* CHECKING EVOLUTION */
	if (new_to_old_CellsMap.size() != porecracksys._spheresysList[gridStatus::newGrid].cellsList.size())	
	{
		sprintf(errBuffor, "Pores evolution from old to new grid failed. Number of evolved pores isn't equal to number of pores."); ftools.writeToErrorFile(errBuffor, _errorFile);
		return errM.raport(errmess::error, "Pores evolution from old to new grid failed. Number of evolved pores isn't equal to number of pores.");
	}
	
	

	/* Transfoming old pores to new pore */
	if ((int)new_to_old_CellsMap.size() > 0)
	{
		int		new_to_old_CellsMapSize = (int)new_to_old_CellsMap.size();
		int		i = 0;

		
#pragma omp parallel for schedule(dynamic,chunkNo) num_threads(coresNumber > 0 ? min(coresNumber, omp_get_max_threads()) : omp_get_max_threads()) \
								shared(_opMode, _debugFile, _errorFile, porecracksys, avgVol, new_to_old_CellsMap)
		
		
		for (i = 0; i < new_to_old_CellsMapSize; i++)
			err = ftools.transformOldCellsToNewCell(i, new_to_old_CellsMap[i], avgVol, _opMode, _debugFile, porecracksys, _errorFile);
	}
	else
	{
		sprintf(errBuffor, "Pores evolution from old to new grid failed. There is no connection between old and new grid."); ftools.writeToErrorFile(errBuffor, _errorFile);
		return errM.raport(errmess::error, "Pores evolution from old to new grid failed. There is no connection between old and new grid.");
	}

	
	
	/* CHECK NEW PORES IN THE PORE SYSTEM */
	check_NEW_SpheresInSphereSystem();

	
	return err;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes value of flux vector normal to boundaries.
 * 
 * Function returns nothing.
*/
bool poresysflow::computePoreFluxesOnBoundaries(std::map< int, std::vector< int > >& pairsBoundPores, std::vector< std::pair< int, Real > >& boundFluxeList)
{
	std::vector< int > boundList;									/* vector of boundaries numbers */
	int boundNo = 0;												/* number of boundaries  */
	int poresNo = 0;											/* number of pores in the domain */
	pore currPore;
	Real avgBoundFlux =0.0;
	bool err = false;
	
	
	boundList.clear();
	poresNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();

	/* Find numbers of boundaries */
	for (int i = 0; i < poresNo; i++)
	{
		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		
		if (currPore.isOnEdge && (currPore.pBCtype == pore::pressureBC) && (currPore.edgeID != -1))
		{
			/* pore is on boundary (?) and has assigned boundary number */
			if (boundList.size() == 0)
				boundList.push_back(currPore.edgeID);
			else
			{
				bool isInList = false;
				
				for (int j = 0; j < (int)boundList.size(); j++)
					if (currPore.edgeID == boundList[j])
					{
						isInList = true;
						break;
					}
				
				if (!isInList)
					boundList.push_back(currPore.edgeID);
			}
		}
	}
	
	boundNo = boundList.size();
	
	if (boundNo > 0)
	{
		/* BOUNDARY ARE PROPERLY DEFINED AND CAN BE PROCESSED */
		std::vector< int > poreList;	/* vector of pore numbers */
		
		/* Assigne pore numbers to boundary */
		for (int i = 0; i < boundNo; i++)
		{
			int										bNo = boundList[i];
			std::pair< int, std::vector< int > >	poresPair;
			
			
			poreList.clear();
			for (int j = 0; j < poresNo; j++)
			{
				currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(j);
				
				if ((bNo == currPore.edgeID) && (currPore.pBCtype == pore::pressureBC) && currPore.isOnEdge)
					poreList.push_back(j);
			}
			
			poresPair = std::pair< int, std::vector< int > >(bNo, poreList);
			pairsBoundPores.insert( poresPair );
		}

		
		for (int i = 0; i < boundNo; i++)
		{
			std::pair< int, Real > boundFlux;
			
			avgBoundFlux = computeAvgFlux( boundList[i], pairsBoundPores );
			boundFlux = std::pair< int, Real >(boundList[i], avgBoundFlux);
			
			boundFluxeList.push_back(boundFlux);
		}
	}
	else
		err = true;
	
	
	return err;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes edge of pore that most parralel to boundary of boundNo:
 * boundNo	- number of the boundary,
 * vertexes - vector of pore's vetexes.
 * 
 * Function returns number of edge. Must be in the range of (0, 2).
*/
int poresysflow::getEdgeNoParallelToBoundary(int boundNo, std::vector< Eigen::Vector3d > vertexes)
{
	int edgeNo = -1;
	Eigen::Vector3d boundVector(0, 0, 0);
	Eigen::Vector3d edgeVector(0, 0, 0);
	Real downCos = std::cos(M_PI/32);
	Real angleCos = 0.0;
	Real minCos = -1;
	
	boundVector[0] = endPointsBC[boundNo][0] - startPointsBC[boundNo][0];
	boundVector[1] = endPointsBC[boundNo][1] - startPointsBC[boundNo][1];
	boundVector[2] = 0.0;
	
	boundVector.normalize();
	
	for (int i = 0; i < 3; i++)
	{
		int sP = i;
		int eP = i + 1;
		
		if (eP > 2) eP = 0;
		
		edgeVector[0] = vertexes[eP][0] - vertexes[sP][0];
		edgeVector[1] = vertexes[eP][1] - vertexes[sP][1];
		edgeVector[2] = 0.0;
		
		edgeVector.normalize();
		
		angleCos = std::fabs(boundVector.dot(edgeVector));
		
		if ( (downCos <= angleCos) && (angleCos <= 1.0) && (angleCos > minCos) )
		{
			edgeNo = i;
			minCos = angleCos;
		}
	}
	
	
	
	return edgeNo;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes average value of velocity of fluid flowing through the boundary:
 * boundNo	- number of the boundary.
 * 
 * Function returns value of the average velocity of fluid flowing through the boundary.
*/
Real poresysflow::computeAvgFlux(int boundNo, std::map< int, std::vector< int > >& pBoundPores)
{
	Real avgFlux = 0.0;
	Real sumFlux = 0.0;
	Real sumLength = 0.0;
	Real edgeLen = 0.0;
	pore bPore;
	std::map< int, std::vector< int > >::iterator boundaryPoresIterator = pBoundPores.lower_bound(boundNo);
	
	
	sumFlux = 0.0;
	sumLength = 0.0;

	for (std::vector< int >::iterator it = boundaryPoresIterator->second.begin(); it != boundaryPoresIterator->second.end(); it++)
	{
		int edgeNo = 0;
		int sP = 0;
		int eP = 0;
		Real flux = 0.0;
		
		edgeLen = 0.0;

		bPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(*it);
		edgeNo = getEdgeNoParallelToBoundary(boundNo, bPore.vertexes);
		
		if (edgeNo == -1)
		{
			avgFlux = 0.0;
			return avgFlux;
		}
		
		sP = edgeNo;
		eP = edgeNo + 1;
		if (eP > 2) eP = 0;
		
		
		edgeLen = sqrt( pow(bPore.vertexes[sP][0] - bPore.vertexes[eP][0], 2.0) + pow(bPore.vertexes[sP][1] - bPore.vertexes[eP][1], 2.0) + pow(bPore.vertexes[sP][2] - bPore.vertexes[eP][2], 2.0));
		
		sumLength += edgeLen;
		flux = computeFlux(bPore);
		sumFlux += flux;
	}
	
	if (sumLength > 0.0)
		avgFlux = sumFlux / sumLength;			/* Average flux rate on boundary (m3/s) - fluid flowing through 1 m2 : equivalent to velocity of fluid flowing through the boundary */
	else
		avgFlux = 0.0;
	
	return avgFlux;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes channel length from pore GC to boundary edge:
 * poreI	- pore.
 * 
 * Function returns value of channel length.
*/
Real poresysflow::getChannelLength(pore poreI)
{
	Real			_L = 0.0;
	Face_handle_2D	poreI_face = poreI.poreFace;
	K::Triangle_2	triangle( poreI_face ->vertex(0)->point() , poreI_face ->vertex(1)->point() , poreI_face ->vertex(2)->point());
	Point_2D		ctr = CGAL::centroid(triangle);
	Point_2D		ctr_BC_point( (poreI.ePointBoundEdge[0] + poreI.sPointBoundEdge[0]) / 2.0, (poreI.ePointBoundEdge[1] + poreI.sPointBoundEdge[1]) / 2.0 );
	Vector3r		chVector(ctr_BC_point.x() - ctr.x(), ctr_BC_point.y() - ctr.y(), 0.0);
	Vector3r		normToBound(0.0, 0.0, 0.0);
	Vector3r		boundVector(poreI.ePointBoundEdge[0] - poreI.sPointBoundEdge[0], poreI.ePointBoundEdge[1] - poreI.sPointBoundEdge[1], 0.0);
	
	Eigen::Transform <Real , 3, Eigen::Affine > t = Eigen::Transform <Real, 3, Eigen::Affine>::Identity();
	
	t.rotate(Eigen::AngleAxisd( M_PI/2.0 , Vector3r::UnitZ () ));
	normToBound = t * boundVector;
	
	Point_2D		testPoint;
	Real			edgeLength = 0.0;
	
	edgeLength = boundVector.norm();
	testPoint = Point_2D(ctr_BC_point.x() + (0.005 * edgeLength) * normToBound[0], ctr_BC_point.y() + (0.005 * edgeLength) * normToBound[1]);
	
	if (triangle.has_on_bounded_side(testPoint))
		normToBound = (-1.0) * normToBound;
	
	Vector3r		normToBound_normalized = normToBound;
	Vector3r		chVector_normalized = chVector;
	
	normToBound_normalized.normalize();
	chVector_normalized.normalize();
	
	Real			acos = normToBound_normalized.dot(chVector_normalized);
	
	
	chVector = acos * chVector;
	_L = chVector.norm();

	
	return _L;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes value of flux of fluid flowing through the boundary for a single pore:
 * currPore	- pore.
 * 
 * Function returns value of the flux of fluid flowing through the boundary for a single pore.
*/
Real poresysflow::computeFlux(pore poreI)
{
	int				conNo = 0;
	poreconnects	currDuct;
	int				indxJ;
	Real			sumFluxes = 0.0;
	int				ductNo;
	Real			volFlux = 0.0;
	Real			_e = 0.0;
	Real			_L = 0.0;
	Real			dP = 0.0;
	pore			poreJ;
	Real			avg_H = 0.0;
	int				counter = 0;
	Real			mieff = 0.0;
	Real			area = 0.0;
	Real			alfaQ_J = 0.0;
	

	conNo = poreI.ductsList.size();
	
	if (conNo > 0)
	{
		if ( poreI.isBCconservative )
		{
			//         _H,             _L,  channel's vector
			std::pair<Real, std::pair<Real, Vector3r>>	ductData = fsolvers.getBoundaryChannelData(poreI, area);

			alfaQ_J = poreI.pBCliquidFract;
			mieff = liquidMi * alfaQ_J + gasMi * (1.0 - alfaQ_J);

			_e = ductData.first * channelT2TapertureCoeff;;
			_L = ductData.second.first;
			dP = poreI.pPressure_next - poreI.pBCvalue;
			
			if (_L > 0.0)
				volFlux = -(pow(_e, 3.0) * dP) / (12.0 * mieff * _L);
			else
				volFlux = 0.0;
			
			sumFluxes = -volFlux;
		}
		else
		{
			for (int i = 0; i < conNo; i++)
			{
				ductNo = poreI.ductsList[i];
				currDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(ductNo);

				if (currDuct.isILLduct) continue;

				indxJ = poreI.poreDuctsList[i];
				poreJ = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(indxJ);

				alfaQ_J = poreI.alfaQ_next;
				mieff = liquidMi * alfaQ_J + gasMi * (1.0 - alfaQ_J);
				
				_e = currDuct.chWidth;
				_L = currDuct.chLength;
				dP = poreI.pPressure_next - poreJ.pPressure_next;

				if (_L > 0.0)
					volFlux = -(pow(_e, 3.0) * dP) / (12.0 * mieff * _L);
				else
					volFlux = 0.0;

				sumFluxes += volFlux;
			}
		}
	}

	
	// Sign of flux is changed due to convention:
	//		- positive sign means fluid flow into domain
	//		- negative sign means fluid flow out from domain
	return -sumFluxes;
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function checks new pores in NEW GRID. If they exist, fills it with water (if necessary) and force average pressure
 * from neighbours.
 * 
 * Function returns nothing.
*/
bool poresysflow::check_NEW_PoresInPoreSystem(fluidflowsystem& porecracksys)
{
	pore currPore;
	Real newPress = 0.0;
	Real newAlfaQ = 0.0;
	Real _newRoQ = 0.0;
	Real _newRoP = 0.0;
	int noPores = 0;
	Real newTemperature = 0.0;
	Real newEnergy = 0.0;
	bool repeatChecking = false;
	

	

	noPores = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	
	for (int i = 0; i < noPores; i++)
	{
		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		
		if (currPore.isNewPore)
		{
			/* PORE IS NEW OR ILL IN THE NEW GRID */
			Real avgGasRe = 0.0;
			Real avgLiquidRe = 0.0;
			int count = 0;
			
			
			
			if (_opMode == runModeType::debugMode)
			{
				_debugFile << "CHECKING new pore " << i << ":\n";
				_debugFile.flush();
			}
			
			
			boost::tie(count, newPress, newAlfaQ, avgGasRe, avgLiquidRe, newTemperature) = ftools.getAvgVariables(currPore, porecracksys);
			
			// THE AVERAGE VALUES HASN'T BEEN FOUND
			if (count == 0) continue;
			
			if ( (currPore.pBCtype == pore::pressureBC) && (!currPore.isBCconservative) )
			{
				newPress = currPore.pBCvalue;
				newAlfaQ = currPore.pBCliquidFract;
			}
			
			if (currPore.pBCtype == pore::fluxBC)
			{
				newAlfaQ = 1.0;
			}
			
			if (includeEnegyEquation)
			{
				if (heatBCinPoreVolume && (currPore.thermBCtype == pore::temperatureBC))
					newTemperature = currPore.pBCthermalvalue;
			}
			

			newAlfaQ = ftools.roundAlfaQ(newAlfaQ);
			
			
			// SET NEW TEMPERATURE AND ENERGY
			if (includeEnegyEquation)
			{
				Real cp = currPore.liquid_cp * newAlfaQ + currPore.gas_cp * (1.0 - newAlfaQ);

				newEnergy = cp * (newTemperature - fluidRefrenceTemperature);

				porecracksys._poresysList[gridStatus::newGrid].setPoreTemperature_prev(i, newTemperature);
				porecracksys._poresysList[gridStatus::newGrid].setPoreEnergy_prev(i, newEnergy);
			}

			// SET NEW PRESSURE
			porecracksys._poresysList[gridStatus::newGrid].setPoreAvgPressure_prev(i, newPress);

			// COMPUTE DENSITIES ********************************************
			std::pair<Real, Real>	ret = ftools.getFluidPhasesDensities(newPress, newTemperature);

			_newRoP = ret.first;
			_newRoQ = ret.second;
			
			porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidRo_prev(i, _newRoQ);
			porecracksys._poresysList[gridStatus::newGrid].setPoreGasRo_prev(i, _newRoP);
			// **************************************************************

			// SET NEW ALFA Q AND P
			porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidFracture_prev(i, newAlfaQ);

			
			
			// The pore is no further NEW PORE !!!
			porecracksys._poresysList[gridStatus::newGrid].setNewPoreInGridStatus(i, false);

			
			
			if (_opMode == runModeType::debugMode)
			{
				_debugFile << "            New pressure   : " << newPress << " Pa\n";
				_debugFile << "            New fill rate  : " << newAlfaQ << " [-]\n";
				_debugFile << "            New ro Q       : " << _newRoQ << " [-]\n";
				_debugFile << "            New ro P       : " << _newRoP << " [-]\n";

				_debugFile.flush();

				if (includeEnegyEquation)
				{
					_debugFile << "            New temperature: " << newTemperature << " [K]\n";
					_debugFile << "            New energy     : " << newEnergy << " [J/kg]\n";

					_debugFile.flush();
				}
			}
		}
	}
	
	
	
	// CHECKING MISSED NEW PORES
	for (int i = 0; i < noPores; i++)
	{
		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		
		if (currPore.isNewPore)
		{
			repeatChecking = true;
			break;
		}
	}
	
	
	return repeatChecking;
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function checks new pores in NEW GRID. If they exist, fills it with water (if necessary) and force average pressure
 * from neighbours.
 * 
 * Function returns nothing.
*/
void poresysflow::check_NEW_SpheresInSphereSystem()
{
	cell currCell;
	int noSpheres = 0;
	Real newTemperature = 0.0;
	Real sumTemperature = 0.0;
	Real sumVolume = 0.0;


	
	noSpheres = porecracksys._spheresysList[gridStatus::newGrid].cellsList.size();
	
	for (int i = 0; i < noSpheres; i++)
	{
		currCell = porecracksys._spheresysList[gridStatus::newGrid].cellsList[i];
		
		if (currCell.isNewCell)
		{
			/* Cell IS NEW OR ILL IN THE NEW GRID */
			if (_opMode == runModeType::debugMode)
				_debugFile << "CHECKING new cell " << i << ":\n";
			
			sumTemperature = 0.0;
			sumVolume = 0.0;
			
			for (std::vector< std::pair<int, cell::cType> >::iterator it_neigh = currCell.neighbors.begin(); it_neigh != currCell.neighbors.end(); it_neigh++)
			{
				int			trianNo = it_neigh->first;
				cell::cType	trianType = it_neigh->second;
				
				if (trianType == cell::toCell)
				{
					sumTemperature += porecracksys._spheresysList[gridStatus::newGrid].cellsList[trianNo].prev_Temperature *
						porecracksys._spheresysList[gridStatus::newGrid].cellsList[trianNo].cellVolume;
					
					sumVolume += porecracksys._spheresysList[gridStatus::newGrid].cellsList[trianNo].cellVolume;
				}
			}
			
			if (sumVolume > 0.0)
				newTemperature = sumTemperature / sumVolume;
			else
				newTemperature = initSpheresTemperature;
			
			porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].prev_Temperature = newTemperature;
			porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].prev_Energy = currCell.cp * (newTemperature - fluidRefrenceTemperature);
			
			
			// The cell is no further NEW CELL
			porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].isNewCell = false;
			
			

			if (_opMode == runModeType::debugMode)
				_debugFile << "            New Temperature   : " << newTemperature << " Pa\n";
		}
	}
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function prints control results of fluxBC to file "results_CFD_fluxBC.txt" in directory in which Python script was run.
 * 
 * Function returns nothing.
*/
void poresysflow::writeControlFluxBClog()
{
	char buffor[2000];
	pore currPore;
	static bool headerWritten = false;
	int noStartPoints = firstIterStartPoint.size();
	Real xs = 0.0;
	Real ys = 0.0;
	Real xgc = 0.0;
	Real ygc = 0.0;
	Real minLen = 1e20;
	Real dist = 0.0;
	int poreBCno = 0;
	bool foundBCpore = false;
	
	
	if ( (!fluxBCcontrolled) || (!_writeResultsToFile) ) return;
	if (!_fluxBCfile.is_open())
	{
		sprintf(errBuffor, "The log file of control fluxBC isn't open"); ftools.writeToErrorFile(errBuffor, _errorFile);
		
		if (!isQuietMode)
			std::cerr << "\nERROR: The log file of control fluxBC isn't open\n\n";
		
		return;
	}
	
	if (skippedIter < _writeResIterToSkip) return;
	
	if (!headerWritten)
	{
		sprintf(buffor, "  Total_time         Pore_no        x_coord        y_coord       Pressure         fluxBC      \n");
		_fluxBCfile << buffor;
		_fluxBCfile.flush();
		headerWritten = true;
	}
	
	/* ************************************************** */
	/* WRITING PRESSURES IN PORES WITH fluxBC *********** */
	if ( fluxBCdefined )
	{
		sprintf(buffor, "%12.8f", _simulTime); _fluxBCfile << buffor;
		
		for (int j = 0; j < noStartPoints; j++)
		{
			xs = firstIterStartPoint[j][0];
			ys = firstIterStartPoint[j][1];
			
			foundBCpore = false;
			
			/* Find the closest pore to start point */
			for (int i = 0; i < porecracksys._poresysList[gridStatus::newGrid].getPoresNo(); i++)
			{
				if (porecracksys._poresysList[gridStatus::newGrid].getPoreBCtype(i) == pore::fluxBC)
				{
					currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
					
					xgc = currPore.gravityCenter[0];
					ygc = currPore.gravityCenter[1];
					
					dist = sqrt(pow(xs - xgc, 2.0) + pow(ys - ygc, 2.0));
					
					if (minLen > dist)
					{
						minLen = dist;
						poreBCno = i;
						foundBCpore = true;
					}
				}
			}
			
			if (foundBCpore)
			{
				currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(poreBCno);
				sprintf(buffor, "         %7d   %12.10f   %12.10f   %12.1f   %12.6f",
						poreBCno, xs, ys, currPore.pPressure_next, currPore.pBCvalue);
				
				_fluxBCfile << buffor;
			}
			
			_fluxBCfile << "\n";
		}

		_fluxBCfile.flush();
	}
	/* END OF WRITING PRESSURES IN PORES WITH fluxBC **** */
	/* ************************************************** */
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function prints results to file "results_CFD.txt" in directory in which Python script was run.
 * 
 * Function returns nothing.
*/
void poresysflow::writeCompResultsToFile()
{
	char buffor[500];
	pore currPore;
	cell currCell;
	poreconnects currDuct;
	int noPores = 0;
	int noConnects = 0;
						

	if (!_writeResultsToFile) return;
	
	
	
	if (skippedIter < _writeResIterToSkip)
	{
		skippedIter += 1;
		return;
	}
	else
		skippedIter = 0;
	
	
	
	if (!writeMultiResFiles)
	{
		/* ************************************************** */
		/* CHECK FILE IS OPEN ******************************* */
		if (!_fileToWriteResults.is_open())
		{
			sprintf(errBuffor, "The results file isn't open"); ftools.writeToErrorFile(errBuffor, _errorFile);
			
			if (!isQuietMode)
				std::cerr << "\nERROR: The results file isn't open\n\n";
			
			return;
		}
		/* END OF OPENNING FILE ***************************** */
		/* ************************************************** */
	}
	else
	{
		char intStr[30], str[512]="";

		sprintf(intStr, "%ld", _incNumber);
		strcat(str, writeFilePath.c_str());
		strcat(str, "VPN_results_CFD-");
		strcat(str, intStr);
		strcat(str, ".txt");
		
		_fileToWriteResults.open(str, std::ofstream::out |std::ofstream::trunc);
		
		writeResultsToVTUfile = true;
		totalIncNumber = _incNumber;
	}
	
	
	noPores = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	noConnects = porecracksys._poresysList[gridStatus::newGrid].getConnectionsNo();
	

	/* WRITING HEADER */
	_fileToWriteResults << "\n[Iteration]\n";
	sprintf(buffor, " Increment   Total time     Time step\n"); _fileToWriteResults << buffor;
	sprintf(buffor, "%10ld   %10.8f   %14.12f\n\n", (long int)_incNumber, _simulTime, _dTime); _fileToWriteResults << buffor;
	
	
	if (writeBasicResults)
	{
		/* ************************************************** */
		/* WRITING PRESSURES AND TEMPERATURES IN PORES ****** */
		_fileToWriteResults << "[Pressures in pores]\n";
		_fileToWriteResults << "  Pore_no      V1_x_coord     V1_y_coord     V2_x_coord     V2_y_coord     V3_x_coord     V3_y_coord     " <<
			"GC_x_coord     GC_y_coord        Volume                 Pressure     Liq_phase_fract     Gas_phase_fract      Liq_phase_dens" <<
			"      Gas_phase_dens      Gas_vel      Liq_vel    Fluid_vel   Capil_pressure      Gas_Re     Liquid_Re      Fluid_Re";
		
		if (includeEnegyEquation)
			_fileToWriteResults << " Temperature\n";
		else
			_fileToWriteResults << "\n";
			

		for (int i = 0; i < noPores; i++)
		{
			currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
			
			if (!includeEnegyEquation)
			{
				sprintf(buffor, "%10d   %12.10f   %12.10f   %12.10f   %12.10f   %12.10f   %12.10f   %12.10f   %12.10f   %18.16f   %15.2f   %17.15f   %17.15f   %17.11f   %17.11f  %11.6f  %11.6f  %11.6f   %10.1f    %10.1f    %10.1f    %10.1f\n",
					i, currPore.vertexes[0][0], currPore.vertexes[0][1], currPore.vertexes[1][0], currPore.vertexes[1][1], currPore.vertexes[2][0], currPore.vertexes[2][1],
					currPore.gravityCenter[0], currPore.gravityCenter[1], currPore.pVolume, currPore.pPressure_next,
					currPore.alfaQ_next, currPore.alfaP_next, currPore.ro_Q_next, currPore.ro_P_next, fabs(currPore.gasVelVector.norm()),
					fabs(currPore.liquidVelVector.norm()), fabs(currPore.velocityVector.norm()), currPore.capilPressure_next, currPore.gasRe,
					currPore.liquidRe, currPore.fluidRe); _fileToWriteResults << buffor;
			}
			else
			{
				sprintf(buffor, "%10d   %12.10f   %12.10f   %12.10f   %12.10f   %12.10f   %12.10f   %12.10f   %12.10f   %18.16f   %15.2f   %17.15f   %17.15f   %17.11f   %17.11f  %11.6f  %11.6f  %11.6f    %10.1f    %10.1f    %10.1f    %10.1f   %10.5f\n",
					i, currPore.vertexes[0][0], currPore.vertexes[0][1], currPore.vertexes[1][0], currPore.vertexes[1][1], currPore.vertexes[2][0], currPore.vertexes[2][1],
					currPore.gravityCenter[0], currPore.gravityCenter[1], currPore.pVolume, currPore.pPressure_next, currPore.alfaQ_next, currPore.alfaP_next, currPore.ro_Q_next,
					currPore.ro_P_next, fabs(currPore.gasVelVector.norm()), fabs(currPore.liquidVelVector.norm()), fabs(currPore.velocityVector.norm()), currPore.capilPressure_next,
					currPore.gasRe, currPore.liquidRe, currPore.fluidRe, currPore.temperature_next); _fileToWriteResults << buffor;
			}
		}
		_fileToWriteResults << "[End]\n\n";
		/* END OF WRITING PRESSURES AND TEMPERATURES IN PORES */
		/* ************************************************** */



		/* ************************************************** */
		/* WRITING PRESSURES IN CHANNELS ******************** */
		_fileToWriteResults << "[Pressures in channels]\n";
		sprintf(buffor, "Channel_no   Left_pore_no     Right_pore_no      Pressure          Gas_velocity  Liquid_velocity   Fluid_velocity           Gas_Re      Liquid_Re       Fluid_Re\n"); _fileToWriteResults << buffor;

		for (int i = 0; i < noConnects; i++)
		{
			currDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(i);
			sprintf(buffor, "%11d   %13d   %14d   %15.2f     %12.6f     %12.6f     %12.6f     %10.1f     %10.1f     %10.1f\n", i, currDuct.chUPconnect, currDuct.chDOWNconnect, currDuct.avgPressure_next, fabs(currDuct.gasVelocity_next),
				fabs(currDuct.liquidVelocity_next), fabs(currDuct.fluidVelocity_next), currDuct.gasNumbRe_next, currDuct.liquidNumbRe_next, currDuct.fluidNumbRe_next); _fileToWriteResults << buffor;
		}
		_fileToWriteResults << "[End]\n\n";
		/* END OF WRITING PRESSURES IN CHANNELS ************* */
		/* ************************************************** */
		
		
		
		
		if (includeEnegyEquation)
		{
			/* ************************************************** */
			/* WRITING TEMPERATURES IN CELLS ******************* */
			_fileToWriteResults << "[Temperatures in cells]\n";
			_fileToWriteResults << "  Cell_no      GC_x_coord     GC_y_coord        Volume                Temperature\n";
			
			for (int i = 0; i < (int)porecracksys._spheresysList[gridStatus::newGrid].cellsList.size(); i++)
			{
				currCell = porecracksys._spheresysList[gridStatus::newGrid].cellsList[i];
				
				sprintf(buffor, "%10d   %12.10f   %12.10f   %18.16f   %15.2f\n",
									i, currCell.gravityCenter[0], currCell.gravityCenter[1], currCell.cellVolume, currCell.next_Temperature); _fileToWriteResults << buffor;
			}
			_fileToWriteResults << "[End]\n\n";
			/* END OF WRITING TEMPERATURES IN CELLS ************* */
			/* ************************************************** */
		}
	}
	
	
	/* ************************************************** */
	/* WRITING PRINCILE FLOW PATH *********************** */
	if (writePrincFlowPath)
	{
		Real dist = 0.0;
		Real avgDens = 0.0;
		Real avg_Ro_Q = 0.0;
		Real avg_Ro_P = 0.0;
		Real avg_LiquidPhase = 0.0;

		if ( ((increasePeakFlowCoeff != 1.0) || (increaseUpStreamFlowCoeff != 1.0)) && (copy_allStreamPaths.size() > 0) )
		{
			_fileToWriteResults << "[Principle flow path]\n";
			_fileToWriteResults << copy_allStreamPaths.size() << "\n";
			
			
			for (std::vector< std::vector< std::pair< int, int >  > >::iterator path = copy_allStreamPaths.begin(); path != copy_allStreamPaths.end(); path++)
			{
				sprintf(buffor, "\nChannel_no    Dist_from_begin    Chenn_SP_x_coord    Chenn_SP_y_coord    Chenn_EP_x_coord    Chenn_EP_y_coord"); _fileToWriteResults << buffor;
				sprintf(buffor, "    End_pore_no        Pressure_(Pa)        Gas_vel_(m/s)    Liq_vel_(m/s)        Gas_Re_no    Liq_Re_no"); _fileToWriteResults << buffor;
				sprintf(buffor, "     Density  Liquid_phase   Gas_vel_(m/s)   Liq_vel_(m/s)   Fluid_Re_no\n"); _fileToWriteResults << buffor;

				for (std::vector< std::pair< int, int > >::iterator it = path->begin(); it != path->end(); it++)
				{
					currDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(it->first);
					currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(it->second);


					dist += sqrt(pow(currDuct.startPoint[0]-currDuct.endPoint[0], 2.0) + pow(currDuct.startPoint[1]-currDuct.endPoint[1], 2.0));

					switch (currDuct.fluidPhase_next)
					{
						case poreconnects::capillary:
						case poreconnects::liquid:
							avgDens = ( porecracksys._poresysList[gridStatus::newGrid].getPoreLiquidRo_next(currDuct.chDOWNconnect) +
								porecracksys._poresysList[gridStatus::newGrid].getPoreLiquidRo_next(currDuct.chUPconnect) ) / 2.0;

							avg_LiquidPhase = 1.0;

							break;
						case poreconnects::gas:
							avgDens = ( porecracksys._poresysList[gridStatus::newGrid].getPoreGasRo_next(currDuct.chDOWNconnect) +
								porecracksys._poresysList[gridStatus::newGrid].getPoreLiquidRo_next(currDuct.chUPconnect) ) / 2.0;

							avg_LiquidPhase = 0.0;

							break;
						case poreconnects::mixture:
							avg_Ro_Q = ( porecracksys._poresysList[gridStatus::newGrid].getPoreLiquidRo_next(currDuct.chDOWNconnect) +
								porecracksys._poresysList[gridStatus::newGrid].getPoreLiquidRo_next(currDuct.chUPconnect) ) / 2.0;
							avg_Ro_P = ( porecracksys._poresysList[gridStatus::newGrid].getPoreGasRo_next(currDuct.chDOWNconnect) +
								porecracksys._poresysList[gridStatus::newGrid].getPoreLiquidRo_next(currDuct.chUPconnect) ) / 2.0;

							avgDens = avg_Ro_Q * porecracksys._poresysList[gridStatus::newGrid].getPoreLiquidFracture_next(currDuct.chDOWNconnect) +
								avg_Ro_P * porecracksys._poresysList[gridStatus::newGrid].getPoreGasFracture_next(currDuct.chDOWNconnect);

							avg_LiquidPhase = ( porecracksys._poresysList[gridStatus::newGrid].getPoreLiquidFracture_next(currDuct.chDOWNconnect) +
								porecracksys._poresysList[gridStatus::newGrid].getPoreLiquidFracture_next(currDuct.chUPconnect) ) / 2.0;

							break;
					}

					sprintf(buffor, "%11d   %15.13f   %17.10f   %17.10f   %17.10f   %17.10f   %12d      %15.2f      %15.4f   %14.4f   %14.4f   %10.1f   %9.3f    %10.8f    %12.4f    %12.4f   %12.4f\n",
								it->first, dist, currDuct.startPoint[0], currDuct.startPoint[1], currDuct.endPoint[0], currDuct.endPoint[1],
								it->second, currDuct.avgPressure_next, currDuct.gasVelocity_next, currDuct.liquidVelocity_next, currDuct.gasNumbRe_next,
								currDuct.liquidNumbRe_next, avgDens, avg_LiquidPhase, currPore.gasVelocity, currPore.liquidVelocity, currDuct.fluidNumbRe_next);

					_fileToWriteResults << buffor;
				}
			}

			_fileToWriteResults << "[End]\n\n";
		}
	}
	/* END OF WRITING PRINCILE FLOW PATH **************** */
	/* ************************************************** */
	
	
	/* ************************************************** */
	/* WRITING AVG FLUXES ON BOUNDARIES ***************** */
	if (computePoreFluxes && writeFluxesResults)
	{
		_fileToWriteResults << "[Fluxes on boundaries]\n";
		_fileToWriteResults << "AVERAGE FLUX ON BOUNDARY:\n";
		_fileToWriteResults << "   Convention: positive sign means fluid flows into the domain through the boundary,\n";
		_fileToWriteResults << "               negative sign means fluid flows out from the domain through the boundary.\n\n";
		
		_fileToWriteResults << "   Results for average fluid velocity = " << ftools.compAvgFluidVelocity(porecracksys, liquidMi) << " m/s\n";

		if (boundFluxesList.size() > 0)
		{
			for (std::vector< std::pair< int, Real > >::iterator it = boundFluxesList.begin(); it != boundFluxesList.end(); it++)
				_fileToWriteResults << "   Boundary no: " << it->first << ":   Average flux = " << it->second << " m3/s\n";
		}
		else
			_fileToWriteResults << "   There is no boundary definition to compute average flux\n";
		
		_fileToWriteResults << "\n";
	}
	/* END OF WRITING AVG FLUXES ON BOUNDARIES ********** */
	/* ************************************************** */
	
	
	
	_fileToWriteResults.flush();
	
	if (writeMultiResFiles)
		_fileToWriteResults.close();
	
	return;
}



/* END OF Functions for Numerical Calculations ********************************/
/******************************************************************************/
/******************************************************************************/


} // end of namespace YADE
