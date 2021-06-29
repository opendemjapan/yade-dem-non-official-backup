

/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#include <pkg/VPN_dem-cfd/cfd/flowSolvers.hpp>

#include <vector>
#include <utility>
#include <string>
#include <time.h>
#include <omp.h>

#include <lib/base/Math.hpp>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/LU>
#include <Eigen/QR>
#include <Eigen/SVD>
#include "Eigen/Sparse"

#include <iostream>
#include <fstream>
#include <stdio.h>

#include <pkg/VPN_dem-cfd/cfd/errmess.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/fluidflowsystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/flowTools.hpp>
#include <chrono>



namespace yade { // Cannot have #include directive inside.
	


YADE_PLUGIN((flowSolvers));
CREATE_LOGGER(flowSolvers);

using namespace std;




flowSolvers::~flowSolvers()
{
}



/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes channel's parameters (from pore GC to boundary edge):
 * poreI	- pore,
 * area		- area of boundary face.
 * 
 * Function returns area of boundary face, value of channel height, length and channel's vector.
*/
//         _H,             _L,  channel's vector
std::pair<Real, std::pair<Real, Vector3r>> flowSolvers::getBoundaryChannelData(pore poreI, Real& area)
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
	

	Real			sinus_kata_pomiedzy_kanalem_a_wspolnym_bokiem_trojkatow	=  (boundVector.cross(chVector)).norm()/(boundVector.norm() * chVector.norm() );
	Real			_H														= edgeLength*sinus_kata_pomiedzy_kanalem_a_wspolnym_bokiem_trojkatow;
	
	
	_L = chVector.norm();
	chVector = _L * normToBound;
	area = sqrt( pow(poreI.ePointBoundEdge[0] - poreI.sPointBoundEdge[0], 2.0) + pow(poreI.ePointBoundEdge[1] - poreI.sPointBoundEdge[1], 2.0) );

	
	
	//                                                _H,                           _L,  channel's vector
	return std::pair<Real, std::pair<Real, Vector3r>>(_H, std::pair<Real, Vector3r>(_L, chVector));
}



/*
 * MULTIPHASE FLOW
 * EXPLICIT SOLVER
 * Function computes max, min velocities
 * velQ		- current velocity of liquid phase,
 * velP		- current velocity of gas phase,
 * velS2SQ	- current velocity of liquid phase in channel S2S,
 * velS2SP	- current velocity of gas phase in channel S2S,
 * velT2TQ	- current velocity of liquid phase in channel T2T,
 * velT2TP	- current velocity of gas phase in channel T2T,
 * ReQ		- Reynolds number of liquid phase,
 * ReP		- Reynolds number of gas phase.
 * 
 * Function returns nothing.
 */
void flowSolvers::maxminVelocities(fluidflowsystem& porecracksys)
{
	Real	minLength = 1e20;
    int     connectNo = porecracksys._poresysList[gridStatus::newGrid].getConnectionsNo();
	
	
	maxVel_Qphase = -1e20;
	maxVel_Pphase = -1e20;
	maxVelS2S_Qphase = -1e20;
	maxVelS2S_Pphase = -1e20;
	maxVelT2T_Qphase = -1e20;
	maxVelT2T_Pphase = -1e20;
	maxReNumberQ = -1e20;
	maxReNumberP = -1e20;
	maxReNumberP = -1e20;
	maxReNumberFluid = -1e20;
	
	
	for (int i = 0; i < connectNo; i++)
	{
		poreconnects	cDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(i);
		Real			velS2SQ = 0.0;
		Real			velS2SP = 0.0;
		Real			velT2TQ = 0.0;
		Real			velT2TP = 0.0;
		Real			velQ = cDuct.liquidVelocity_next;
		Real			velP = cDuct.gasVelocity_next;
		Real			ReQ = cDuct.liquidNumbRe_next;
		Real			ReP = cDuct.gasNumbRe_next;
		Real			ReFluid = cDuct.fluidNumbRe_next;
		

		if (cDuct.ductBetween2Spheres)
		{
			velS2SQ = velQ;
			velS2SP = velP;
			velT2TQ = 0.0;
			velT2TP = 0.0;
		}
		else
		{
			velS2SQ = 0.0;
			velS2SP = 0.0;
			velT2TQ = velQ;
			velT2TP = velP;
		}

		if (maxVel_Qphase < velQ) maxVel_Qphase = velQ;
		if (maxVel_Pphase < velP) maxVel_Pphase = velP;

		if (maxVelS2S_Qphase < velS2SQ) maxVelS2S_Qphase = velS2SQ;
		if (maxVelS2S_Pphase < velS2SP) maxVelS2S_Pphase = velS2SP;

		if (maxVelT2T_Qphase < velT2TQ) maxVelT2T_Qphase = velT2TQ;
		if (maxVelT2T_Pphase < velT2TP) maxVelT2T_Pphase = velT2TP;

		if (maxReNumberQ < ReQ) maxReNumberQ = ReQ;
		if (maxReNumberP < ReP) maxReNumberP = ReP;
		if (maxReNumberFluid < ReFluid) maxReNumberFluid = ReFluid;

		if (cDuct.chLength < minLength)
			minLength = cDuct.chLength;
	}
	
	minChennelLength = minLength;
}



Real flowSolvers::getAreaCorossedByChannel(Face_handle_2D face_c0, Face_handle_2D face_c1)
{
	Real	area = 0.0;
	int		indx = -1;
	
	
	for (int i = 0; i < 3; i++)
	{
		Face_handle_2D face_neighbor = face_c0->neighbor(i);
		
		if (face_c1 == face_neighbor)
		{
			indx = i;
			break;
		}
	}
	
	if (indx == -1)
	{
		// ERROR
		std::cerr << "\nCRITICAL ERROR:   In object flowSolvers, neighbor index hasn't been found.\n";
		exit(1);
	}
	
	area = sqrt( pow( face_c0->vertex(face_c0->ccw(indx))->point().x() - face_c0->vertex(face_c0->cw(indx))->point().x(), 2.0) +
				pow( face_c0->vertex(face_c0->ccw(indx))->point().y() - face_c0->vertex(face_c0->cw(indx))->point().y(), 2.0) );
	
	
	return area;
}


void flowSolvers::channelDEBUGinfo(std::ofstream& _debugFile, int ductNo, int poreNo, flowSolvers::flowType flowRegime, Real _H, Real _L, Real totalDP, Real faceAlfaQ,
									Real massRateQ, Real massRateP, Real volFluxQ, Real volFluxP, Real tau_avg, Real capPressure, Real _P_dimless,
									Real _Ups, Real _ufi, Real _q_q, Real _q_p, Real _uqs, Real _ups, Real _uq_avg, Real _up_avg,
									Vector3r velocityVect, Real effVelocity, Real area, bool energysolver)
{
	char						buffor[300];
	

	sprintf(buffor, "            Duct no = %i\n", ductNo); _debugFile << buffor;
	sprintf(buffor, "                Flow regime    = %d\n", flowRegime); _debugFile << buffor;
	sprintf(buffor, "                Duct width     = %1.20e m\n", _H); _debugFile << buffor;
	sprintf(buffor, "                Duct length    = %1.20e m\n", _L); _debugFile << buffor;
	sprintf(buffor, "                Delta pressure = %1.20e m\n", totalDP); _debugFile << buffor;
	sprintf(buffor, "                Old alfa Q     = %1.20e m\n", faceAlfaQ); _debugFile << buffor;

	sprintf(buffor, "                Mass rate Q    = %1.20e kg/s\n", massRateQ); _debugFile << buffor;
	sprintf(buffor, "                Mass rate P    = %1.20e kg/s\n", massRateP); _debugFile << buffor;
	sprintf(buffor, "                Vol. rate Q    = %1.20e m3/s\n", volFluxQ); _debugFile << buffor;
	sprintf(buffor, "                Vol. rate P    = %1.20e m3/s\n", volFluxP); _debugFile << buffor;

	sprintf(buffor, "                Shear stresses = %1.20e Pa\n", tau_avg); _debugFile << buffor;

	if (flowRegime == flowSolvers::flowType::capillary)
		sprintf(buffor, "                Capill. press. = %1.20e Pa\n", capPressure); _debugFile << buffor;

	if (flowRegime == flowSolvers::flowType::multiphase)
	{
		sprintf(buffor, "                _P_dimless     = %1.20e (-)\n", _P_dimless); _debugFile << buffor;
		sprintf(buffor, "                _Ups           = %1.20e m/s\n", _Ups); _debugFile << buffor;
		sprintf(buffor, "                _ufi           = %1.20e m/s\n", _ufi); _debugFile << buffor;
		sprintf(buffor, "                _q_q           = %1.20e m3/s\n", _q_q); _debugFile << buffor;
		sprintf(buffor, "                _q_p           = %1.20e m3/s\n", _q_p); _debugFile << buffor;
		sprintf(buffor, "                _uqs           = %1.20e m/s\n", _uqs); _debugFile << buffor;
		sprintf(buffor, "                _ups           = %1.20e m/s\n", _ups); _debugFile << buffor;
		sprintf(buffor, "                _uq_avg        = %1.20e m/s\n", _uq_avg); _debugFile << buffor;
		sprintf(buffor, "                _up_avg        = %1.20e m/s\n", _up_avg); _debugFile << buffor;
	}

	if (energysolver)
	{
		sprintf(buffor, "                Vel. vector  x = %1.20e m/s,   y = %1.20e m/s\n", velocityVect[0], velocityVect[1]); _debugFile << buffor;
		sprintf(buffor, "                Eff. velocity  = %1.20e m/s\n", effVelocity); _debugFile << buffor;
		sprintf(buffor, "                Area           = %1.20e m2\n", area); _debugFile << buffor;
	}

	_debugFile.flush();
}



void flowSolvers::poreDEBUGinfo(std::ofstream& _debugFile, pore aPore, int indxI, Eigen::VectorXd& vectorX, Real newAlfaQ, Real alfaQ_I, Real sumMassRateQ, Real fluxBC,
								Real sumMassRateP, Real roI_Q, Real roI_Q_next, Real roI_P, Real roI_P_next, Vector3r gasVect, Vector3r liquidVect, Real freeVolFlux, Vector3r sumEffVelVect, bool energysolver)
{
	char	buffor[300];
	
	
	
	sprintf(buffor, "    New pressure        = %1.20e [Pa]\n", vectorX[indxI]); _debugFile << buffor;
	sprintf(buffor, "    Old pressure        = %1.20e [Pa]\n", aPore.pPressure_prev); _debugFile << buffor;
	sprintf(buffor, "    New alfa Q          = %1.20e [-]\n", newAlfaQ); _debugFile << buffor;
	sprintf(buffor, "    Old alfa Q          = %1.20e [-]\n", alfaQ_I); _debugFile << buffor;
	sprintf(buffor, "    Alfa Q inc.         = %1.20e [-]\n", newAlfaQ - alfaQ_I); _debugFile << buffor;
	sprintf(buffor, "    Mass rate Q         = %1.20e [kg/s]\n", sumMassRateQ); _debugFile << buffor;
	sprintf(buffor, "    BC flux Q           = %1.20e [kg/s]\n", fluxBC); _debugFile << buffor;
	sprintf(buffor, "    Mass rate P         = %1.20e [kg/s]\n", sumMassRateP); _debugFile << buffor;
	sprintf(buffor, "    Pore volume         = %1.20e [m3]\n", aPore.pVolume); _debugFile << buffor;
	sprintf(buffor, "    Old ro Q I          = %1.20e [kg/m3]\n", roI_Q); _debugFile << buffor;
	sprintf(buffor, "    New ro Q I          = %1.20e [kg/m3]\n", roI_Q_next); _debugFile << buffor;
	sprintf(buffor, "    Old ro P I          = %1.20e [kg/m3]\n", roI_P); _debugFile << buffor;
	sprintf(buffor, "    New ro P I          = %1.20e [kg/m3]\n", roI_P_next); _debugFile << buffor;
	sprintf(buffor, "    Gas vel. vector   x = %1.20e [m/s],   y = %1.20e [m/s]\n", gasVect[0], gasVect[1]); _debugFile << buffor;
	sprintf(buffor, "    Liquid vel. vect. x = %1.20e [m/s],   y = %1.20e [m/s]\n\n", liquidVect[0], liquidVect[1]); _debugFile << buffor;
	
	if (energysolver)
	{
		sprintf(buffor, "    Eff. velocity vect. x = %1.20e [m/s],   y = %1.20e [m/s]\n", sumEffVelVect[0], sumEffVelVect[1]); _debugFile << buffor;
		sprintf(buffor, "    Old temperature     = %1.20e [K]\n", aPore.temperature_prev); _debugFile << buffor;
	}

	_debugFile.flush();

	if (aPore.pBCtype == pore::free)
	{
		sprintf(buffor, "    Free flux           = %1.20e [m3/s]\n\n", freeVolFlux); _debugFile << buffor;
	}
	else
	{
		sprintf(buffor, "\n"); _debugFile << buffor;
	}
}


/*
 * FULL MULTIPHASE FLOW
 * EXPLICIT SOLVER
 * Function computes throat radius (radius of the connected channel)
 * 
 * currDuct		- channel,
 * currPoreNo	- current pore number.
 * 
 * Function returns throat radius.
 */
Real flowSolvers::getThroatRadius(fluidflowsystem& porecracksys, poreconnects currDuct, int currPoreNo)
{
	Real	radius = 0.0;
	int		throatPoreNo = -1;
	
	if (currDuct.chDOWNconnect == currPoreNo)
		throatPoreNo = currDuct.chUPconnect;
	else
		throatPoreNo = currDuct.chDOWNconnect;
	
	
	for (int i = 0; i < porecracksys._poresysList[gridStatus::newGrid].getConnectionsNo(); i++)
	{
		poreconnects	checkDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(i);
		
		if ( (checkDuct.chDOWNconnect == throatPoreNo) || (checkDuct.chUPconnect == throatPoreNo) )
		{
			radius = checkDuct.chWidth / 2.0;
			break;
		}
	}
	
	return radius;
}


/*
 * FULL MULTIPHASE FLOW
 * EXPLICIT SOLVER
 * Function computes pressure, phases fractions in pore at time step n+1 and inserts it to vectorX (pressure) and vectorAlfaQ (liquid phase fraction)
 * using Equation of State for Ideal Gas, in ISOTHERMAL CONDITIONS
 * 
 * Function returns nothing.
 */
flowTools::solMessageType flowSolvers::flowsolver_EOS_IdealGas_Isothermal(int _opMode, std::ofstream& _debugFile, Eigen::VectorXd& vectorX,
								Eigen::VectorXd& vectorAlfaQ, fluidflowsystem& porecracksys,
								Real& maxCapillaryPressure, Real prev_dT, Real _dTime, std::ofstream& _errorFile,
								Real& maxPoreVelocity, Real maxSpecLength, Real& maxFreeBCflux, flowTools& ftools, int coresNumber, int chunkNo, bool skipTransformation)
{
	enum flowDirType
	{
		I_to_J,
		J_to_I,
		no_flow
	};
	// PRIVATE VARIABLES
	flowDirType					flowDir = flowDirType::no_flow;
	pore						aPore;
	flowTools::solMessageType	errRes = flowTools::solveSuccess;
	std::pair< bool, Real >		alfaRes;
	flowType					flowRegime;
	std::pair<Real, Real>		increasedVolFlux;
	int							indxI, indxJ;
	poreconnects				currDuct;
	int							chanNo = 0;
	Real						_L = 0.0;
	Real						dP = 0.0;
	pore						nPore;
	Real						alfaQ_I = 0.0;
	Real						alfaQ_J = 0.0;
	Real						alfaP_I = 0.0;
	Real						avgAlfaQ = 0.0;
	Real						avgAlfaP = 0.0;
	Real						faceAlfaQ = 0.0;
	Real						faceAlfaP = 0.0;
	Real						newAlfaQ = 0.0;
	Real						roI_P = 0.0;
	Real						roI_Q = 0.0;
	Real						roJ_P = 0.0;
	Real						roJ_Q = 0.0;
	Real						ro_Q_Avg = 0.0;
	Real						ro_P_Avg = 0.0;
	Real						volFluxQ = 0.0;
	Real						volFluxP = 0.0;
	Real						massRateQ = 0.0;
	Real						massRateP = 0.0;
	Real						sumMassRateQ = 0.0;
	Real						sumMassRateP = 0.0;
	Real						sumVolRateQ = 0.0;
	Real						sumVolRateP = 0.0;
	Real						freeVolFlux = 0.0;
	Real						freeBClength = 0.0;
	Real						fluxBClength = 0.0;
	Real						roI_Q_next = 0.0;
	Real						roI_P_next = 0.0;
	Real						vel_Q = 0.0;
	Real						vel_P = 0.0;
	Real						ReNumber_Q = 0.0;
	Real						ReNumber_P = 0.0;
	Real						ReNumber_Fluid = 0.0;
	bool						computeNewAlfaQ = true;
	bool						computeNewPressure = true;
	Real						_H = 0.0;
	Real						_h_q = 0.0;
	Real						_h_p = 0.0;
	Real						_ro_q = 0.0;
	Real						_ro_p = 0.0;
	Real						_q_q = 0.0;
	Real						_q_p = 0.0;
	Real						_m = 0.0;
	Real						_n = 0.0;
	Real						_q = 0.0;
	Real						_h = 0.0;
	Real						_Ups = 0.0;
	Real						_a1 = 0.0;
	Real						_a2 = 0.0;
	Real						_b1 = 0.0;
	Real						_b2 = 0.0;
	Real						_P_dimless = 0.0;
	Real						_ufi = 0.0;
	Real						_ui = 0.0;
	Real						_uqs = 0.0;
	Real						_ups = 0.0;
	Real						_uq_avg = 0.0;
	Real						_up_avg = 0.0;
	Real						vel = 0.0;
	Real						fluxBC = 0.0;
	Real						tau_p = 0.0;
	Real						tau_q = 0.0;
	Real						tau_avg = 0.0;
	Real						_mieff = 0.0;
	Real						totalDP = 0.0;
	Real						capPressure = 0.0;
	Real						freeBCro = 0.0;
	Vector3r					gasVelVect(0,0,0);
	Vector3r					liquidVelVect(0,0,0);
	Vector3r					velocityVect(0,0,0);
	Vector3r					gasVelPoreVect(0,0,0);
	Vector3r					liquidVelPoreVect(0,0,0);
	Vector3r					velocityPoreVect(0,0,0);
	Vector3r					currVect(0,0,0);
	Vector3r					sumEffVelVect(0,0,0);
	Real						sumEffVelocity = 0.0;
	Real						effVelocity = 0.0;
	Real						sumArea = 0.0;
	Real						area = 0.0;
	Vector3r					tempVelVect(0,0,0);
	Real						gasVel = 0.0;
	Real						liquidVel = 0.0;
	Real						density = 0.0;
	Real						avg_Height = 0.0;
	Real						avg_gas_Height = 0.0;
	Real						avg_liquid_Height = 0.0;
	int							chanCounter = 0;
	Real						avgPress = 0.0;
	Real						avgGasRe = 0.0;
	Real						avgLiquidRe = 0.0;
	Real						avgTemperature = 0.0;
	int							count = 0;
	int							j = 0;
	int							i = 0;
	int							poresNo = 0;
	Real						gradP = 0.0;
	Real						mi = 0.0;
	Real						ro = 0.0;
	Vector3r					gasVect;
	Vector3r					liquidVect;
	Real						poreRe = 0.0;
	Real						maxPoreCapPressure = 0.0;
	Real						capilarPressTreshold = 0.0;
	bool						pore_is_totaly_filled = false;
	char						buffor[300];
	std::pair<Real, Real>		densities;
	bool						isToSmooth;
	bool						add_pressureBC_duct = false;
	bool						is_fictitious_duct = false;
	bool						por_on_main_flow_path = false;


	
	poresNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	maxCapillaryPressure = 0.0;
	
	
#pragma omp parallel for schedule(dynamic,chunkNo) num_threads(coresNumber > 0 ? min(coresNumber, omp_get_max_threads()) : omp_get_max_threads()) \
								private(i, aPore, alfaRes, flowRegime, increasedVolFlux, indxI, indxJ, currDuct, chanNo, _L, dP, \
										nPore, alfaQ_I, alfaQ_J, alfaP_I, avgAlfaQ, avgAlfaP, faceAlfaQ, faceAlfaP, newAlfaQ, \
										roI_P, roI_Q, roJ_P, roJ_Q, ro_Q_Avg, ro_P_Avg, volFluxQ, volFluxP, massRateQ, massRateP, \
										sumMassRateQ, sumMassRateP, sumVolRateQ, sumVolRateP, freeVolFlux, freeBClength, roI_Q_next, \
										roI_P_next, vel_Q, vel_P, ReNumber_Q, ReNumber_P, ReNumber_Fluid, computeNewAlfaQ, computeNewPressure, \
										_H, _h_q, _h_p, _ro_q, _ro_p, _q_q, _q_p, _m, _n, _q, _h, _Ups, _a1, _a2, _b1, _b2, _P_dimless, \
										_ufi, _ui, _uqs, _ups, _uq_avg, _up_avg, densities, fluxBClength, add_pressureBC_duct, is_fictitious_duct, \
										vel, fluxBC, tau_p, tau_q, tau_avg, _mieff, totalDP, capPressure, freeBCro, gasVelVect, liquidVelVect, \
										velocityVect, gasVelPoreVect, liquidVelPoreVect, velocityPoreVect, currVect, gasVel, liquidVel, \
										density, avg_Height, avg_gas_Height, avg_liquid_Height, chanCounter, buffor, isToSmooth, por_on_main_flow_path, \
										avgPress, avgGasRe, avgLiquidRe, avgTemperature, count, gradP, mi, ro, gasVect, liquidVect, poreRe, maxPoreCapPressure, \
										sumEffVelVect, sumEffVelocity, effVelocity, sumArea, area, tempVelVect, capilarPressTreshold, pore_is_totaly_filled, flowDir) \
								shared(errRes, _opMode, _debugFile, vectorX, vectorAlfaQ, porecracksys, maxCapillaryPressure, prev_dT, _dTime, _errorFile, \
										maxPoreVelocity, maxSpecLength, maxFreeBCflux, ftools, skipTransformation)
	

	for (j = 0; j < poresNo; j++)
	{
		flowRegime = liquid_only;
		
		indxI = j;
		aPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(j);
		
		flowDir = flowDirType::no_flow;
		indxJ = 0;
		chanNo = aPore.ductsList.size();
		dP = 0.0;
		alfaQ_I = aPore.alfaQ_prev;
		alfaQ_J = 0.0;
		alfaP_I = 1.0 - alfaQ_I;
		avgAlfaQ = 0.0;
		avgAlfaP = 0.0;
		faceAlfaQ = 0.0;
		faceAlfaP = 0.0;
		newAlfaQ = 0.0;
		roI_P = aPore.ro_P_prev;
		roI_Q = aPore.ro_Q_prev;
		roJ_P = 0.0;
		roJ_Q = 0.0;
		ro_Q_Avg = 0.0;
		ro_P_Avg = 0.0;
		
		volFluxQ = 0.0;
		volFluxP = 0.0;
		massRateQ = 0.0;
		massRateP = 0.0;
		
		freeVolFlux = 0.0;
		freeBClength = 0.0;
		fluxBClength = 0.0;
		roI_Q_next = 0.0;
		roI_P_next = 0.0;
		vel_Q = 0.0;
		vel_P = 0.0;
		
		ReNumber_Q = 0.0;
		ReNumber_P = 0.0;
		ReNumber_Fluid = 0.0;
		
		_L = 0.0;
		_H = 0.0;
		_h_q = 0.0;
		_h_p = 0.0;
		_ro_q = 0.0;
		_ro_p = 0.0;
		_q_q = 0.0;
		_q_p = 0.0;
		_m = 0.0;
		_n = 0.0;
		_q = 0.0;
		_h = 0.0;
		_Ups = 0.0;
		_a1 = 0.0;
		_a2 = 0.0;
		_b1 = 0.0;
		_b2 = 0.0;
		_P_dimless = 0.0;
		_ufi = 0.0;
		_ui = 0.0;
		_uqs = 0.0;
		_ups = 0.0;
		_uq_avg = 0.0;
		_up_avg = 0.0;
		
		vel = 0.0;
		fluxBC = 0.0;
		tau_p = 0.0;
		tau_q = 0.0;
		tau_avg = 0.0;
		_mieff = 0.0;
		totalDP = 0.0;
		capPressure = 0.0;
		freeBCro = 0.0;
		effVelocity = 0.0;
		area = 0.0;
		gasVel = 0.0;
		liquidVel = 0.0;
		density = 0.0;
		chanCounter = 0;
		count = 0;
		i = 0;
		gradP = 0.0;
		mi = 0.0;
		ro = 0.0;
		poreRe = 0.0;
		
		gasVelVect = Vector3r(0,0,0);
		liquidVelVect = Vector3r(0,0,0);
		velocityVect = Vector3r(0,0,0);
		gasVelPoreVect = Vector3r(0,0,0);
		liquidVelPoreVect = Vector3r(0,0,0);
		velocityPoreVect = Vector3r(0,0,0);
		currVect = Vector3r(0,0,0);
		sumEffVelVect = Vector3r(0,0,0);
		tempVelVect = Vector3r(0,0,0);
		gasVect = Vector3r(0,0,0);
		liquidVect = Vector3r(0,0,0);
		
		pore_is_totaly_filled = false;
		computeNewAlfaQ = true;
		computeNewPressure = true;
		
		sumMassRateQ = 0.0;
		sumMassRateP = 0.0;
		sumVolRateQ = 0.0;
		sumVolRateP = 0.0;
		sumArea = 0.0;
		sumEffVelocity = 0.0;
		
		avg_Height = 0.0;
		avg_gas_Height = 0.0;
		avg_liquid_Height = 0.0;
		avgPress = 0.0;
		avgGasRe = 0.0;
		avgLiquidRe = 0.0;
		avgTemperature = 0.0;
		
		maxPoreCapPressure = 0.0;
		capilarPressTreshold = 0.0;
		
		isToSmooth = false;
		
		add_pressureBC_duct = false;
		is_fictitious_duct = false;
		por_on_main_flow_path = false;
		
		
		
	
		if (_opMode == runModeType::debugMode)
			_debugFile << "Explicit proc.: solving pore " << indxI << "\n";
		
		if (aPore.isToSmooth && (aPore.pBCtype != pore::pressureBC))
		{
			boost::tie(count, avgPress, avgAlfaQ, avgGasRe, avgLiquidRe, avgTemperature) = ftools.getAvgVariables(aPore, porecracksys);

			vectorX[indxI] = avgPress;
			vectorAlfaQ[indxI] = ftools.roundAlfaQ(avgAlfaQ);

			alfaQ_I = avgAlfaQ;
			alfaP_I = 1.0 - alfaQ_I;

			
			densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
			roI_P_next = densities.first;
			roI_Q_next = densities.second;
		
			roI_Q = roI_Q_next;
			roI_P = roI_P_next;
			
			isToSmooth = true;
		}
		else
		{
			alfaQ_I = aPore.alfaQ_prev;
			alfaP_I = 1.0 - alfaQ_I;

			roI_Q = aPore.ro_Q_prev;
			roI_P = aPore.ro_P_prev;
		}

		
		

		switch (aPore.pBCtype)
		{
			case pore::periodicBC:
				/* NO MORE SUPPORTED */
				std::cerr << "CRITICAL ERROR:   Periodic boundary conditions are not supported till now.\n";
				errRes = flowTools::solveError;

				break;
			case pore::interface:
				/* NO MORE SUPPORTED */
				std::cerr << "CRITICAL ERROR:   Interface is not supported till now.\n";
				errRes = flowTools::solveError;

				break;
			case pore::pressureBC:
			case pore::free:
			case pore::fluxBC:
			case pore::noBC:

				if (chanNo  > 0)
				{	
					if ( aPore.isBCconservative )
					{
						add_pressureBC_duct = true;
						chanNo += 1;
					}
					
					for (i = 0; i < chanNo; i++)
					{
						if (add_pressureBC_duct && (i == (chanNo-1)))
							is_fictitious_duct = true;
						else
							is_fictitious_duct = false;
						
						
						if (!is_fictitious_duct)
						{
							currDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(aPore.ductsList[i]);
							
							if (currDuct.isILLduct) continue;
							
							if (currDuct.isItPeakConncetion)
								por_on_main_flow_path = true;
								
							_H = currDuct.chWidth;
							_L = currDuct.chLength;
							
							indxJ = aPore.poreDuctsList[i];
							nPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(indxJ);
							
							alfaQ_J = nPore.alfaQ_prev;
							
							roJ_Q = nPore.ro_Q_prev;
							roJ_P = nPore.ro_P_prev;
							
							dP = aPore.pPressure_prev - nPore.pPressure_prev;
							
							flowDir = flowDirType::no_flow;
							
							if (currDuct.chDOWNconnect == indxI)
							{
								currVect[0] = currDuct.endPoint[0] - currDuct.startPoint[0];
								currVect[1] = currDuct.endPoint[1] - currDuct.startPoint[1];
								currVect[2] = 0.0;
							}
							else
							{
								currVect[0] = currDuct.startPoint[0] - currDuct.endPoint[0];
								currVect[1] = currDuct.startPoint[1] - currDuct.endPoint[1];
								currVect[2] = 0.0;
							}
							
							if (currDuct.ductBetween2Spheres)
								area = _H;
							else
								area = getAreaCorossedByChannel(aPore.poreFace, nPore.poreFace);
						}
						else
						{
							//         _H,             _L,  channel's vector
							std::pair<Real, std::pair<Real, Vector3r>>	ductData = getBoundaryChannelData(aPore, area);
								
							indxJ = -1;
							
							_L = ductData.second.first;
							_H = ductData.first * channelT2TapertureCoeff;
							
							alfaQ_J = aPore.pBCliquidFract;
							
							avgTemperature = operatingTemperature;
							densities = ftools.getFluidPhasesDensities(aPore.pBCvalue, avgTemperature);
							
							roJ_P = densities.first;
							roJ_Q = densities.second;
							
							dP = aPore.pPressure_prev - aPore.pBCvalue;
							
							currVect = ductData.second.second;
						}


						avg_Height += _H;
						avg_gas_Height += _H * aPore.alfaP_prev;
						avg_liquid_Height += _H * aPore.alfaQ_prev;

						avgAlfaQ = (alfaQ_I + alfaQ_J) / 2.0;
						avgAlfaP = 1.0 - avgAlfaQ;

						ro_Q_Avg = (roJ_Q + roI_Q) / 2.0;
						ro_P_Avg = (roJ_P + roI_P) / 2.0;

						

						/* FACE VALUES ***************************************************************** */
						if (dP <= 0.0)
						{
							faceAlfaQ = alfaQ_J;
							faceAlfaP = 1.0 - faceAlfaQ;
						}
						else
						{
							faceAlfaQ = alfaQ_I;
							faceAlfaP = 1.0 - faceAlfaQ;
						}



						/* DEFINE FLOW REGIME ********************************************************** */
						if ( !is_fictitious_duct && (includeCapillaryPressure && (_H >= liquidMinCapillaryAperture) && (_H <= liquidMaxCapillaryAperture) && currDuct.ductBetween2Spheres) 
								&& (((alfaQ_I >= 1.0) && (alfaQ_J < 1.0)) || ((alfaQ_J >= 1.0) && (alfaQ_I < 1.0))) )
							flowRegime = capillary;
						else if (faceAlfaQ >= fabs(1.0 - fractPrecision))
							flowRegime = liquid_only;
						else if (faceAlfaQ <= fabs(0.0 + fractPrecision))
							flowRegime = gas_only;
						else
							flowRegime = multiphase;
						
						
						
						/* CHECK SNAPP-OFF MECHANISM *************************************************** */
						if (!is_fictitious_duct && use_SNAP_OFF_model && includeCapillaryPressure && (flowRegime != capillary) && (_H >= liquidMinCapillaryAperture) && (_H <= liquidMaxCapillaryAperture) && currDuct.ductBetween2Spheres)
						{
							capilarPressTreshold = liquidInterfacialTension * (cos(liquidContactAngle * M_PI / 180.0) - sin(liquidContactAngle * M_PI / 180.0)) / (_H / 2.0);

							if ( (fabs(dP) > capilarPressTreshold) && (dP < 0.0) )
							{
								flowRegime = liquid_only;
								
								
                                // WETTING PHASE TOTALY FILS CURRENT PORE aPore (I)
                                pore_is_totaly_filled = true;

								alfaQ_J = 1.0;
								avgAlfaQ = 1.0;
								avgAlfaP = 0.0;

								faceAlfaQ = alfaQ_J;
								faceAlfaP = 1.0 - faceAlfaQ;
							}
						}


						/* DEFINE CAPILLARY PRESSURE *************************************************** */
						if (flowRegime == capillary)
						{
							if ((alfaQ_I >= 1.0) && (alfaQ_J < 1.0))
							{
								Real	cap_radius = getThroatRadius(porecracksys, currDuct, indxJ);
							

								capPressure = 2.0 * liquidInterfacialTension * cos(liquidContactAngle * M_PI / 180.0) / cap_radius;

								if (maxPoreCapPressure < fabs(capPressure))
									maxPoreCapPressure = fabs(capPressure);
							
								// CAPILLARY FLOW FROM PORE I TO PORE J
								if (dP >= 0)
								{
									totalDP = dP + capPressure;
									flowDir = flowDirType::I_to_J;
								}
								else if ( (dP < 0) && (fabs(dP) > capPressure) )
								{
									totalDP = dP + capPressure;
									flowDir = flowDirType::J_to_I;
								}
								else if ( (dP < 0) && (fabs(dP) <= capPressure) )
								{
									totalDP = dP + capPressure;
									flowDir = flowDirType::no_flow;
								}
								
								_mieff = liquidMi * alfaQ_J + gasMi * (1.0 - alfaQ_J);
							}
							else if ((alfaQ_J >= 1.0) && (alfaQ_I < 1.0))
							{
								Real	cap_radius = getThroatRadius(porecracksys, currDuct, indxI);
							

								capPressure = 2.0 * liquidInterfacialTension * cos(liquidContactAngle * M_PI / 180.0) / cap_radius;

								if (maxPoreCapPressure < fabs(capPressure))
									maxPoreCapPressure = fabs(capPressure);
								
								// CAPILLARY FLOW FROM PORE J TO PORE I
								if (dP <= 0)
								{
									totalDP = dP - capPressure;
									flowDir = flowDirType::J_to_I;
								}
								else if ( (dP > 0) && (fabs(dP) > capPressure) )
								{
									totalDP = dP - capPressure;
									flowDir = flowDirType::no_flow;
								}
								else if ( (dP > 0) && (fabs(dP) <= capPressure) )
								{
									totalDP = dP - capPressure;
									flowDir = flowDirType::I_to_J;
								}
								
								_mieff = liquidMi * alfaQ_I + gasMi * (1.0 - alfaQ_I);
							}
							
							faceAlfaQ = 1.0;
							faceAlfaP = 0.0;
						}
						else
							totalDP = dP;


						_h_q = _H * faceAlfaQ;
						_h_p = _H * faceAlfaP;
						_ro_q = ro_Q_Avg;
						_ro_p = ro_P_Avg;
						/* ***************************************************************************** */
 


						/* COMPUTE FLUXES ************************************************************** */
						if (totalDP == 0.0)
						{
							volFluxQ = 0.0;
							volFluxP = 0.0;
						}
						else
						{
							switch (flowRegime)
							{
								case liquid_only:
									volFluxQ = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * liquidMi * _L ) );
									volFluxP = 0.0;

									break;
								case gas_only:
									volFluxQ = 0.0;
									volFluxP = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * gasMi * _L ) );

									break;
								case capillary:
									volFluxQ = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * _mieff * _L ) );
									
									volFluxP = 0.0;

									break;
								case multiphase:
									_q_q = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * liquidMi * _L ) );
									_q_p = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * gasMi * _L ) );
									_m = liquidMi / gasMi;
									_n = _h_q / _h_p;


									if (totalDP == 0.0)
									{
										volFluxQ = 0.0;
										volFluxP = 0.0;

										_uqs = 0.0;
										_ups = 0.0;
									}
									else
									{
										_q = _q_q / _q_p;
										_h = _h_q / _H;
										_Ups = _q_p / _H;
										_a2 = (_m - pow(_n, 2.0)) / (pow(_n, 2.0) + _n);
										_a1 = _a2 / _m;
										_b1 = -(_m + _n) / ( (pow(_n, 2.0) + _n) * _m);
										_b2 = -(_m + _n) / (pow(_n, 2.0) + _n);

										_P_dimless = (3.0 * _m * _q * pow( (1.0 - _h), 2.0 ) - 4.0 * _m * _h * (1.0 - _h) - pow(_h, 2.0) ) /
											(4.0 * _h * pow( (1.0 - _h), 2.0 ) * ((1.0 + 2.0 * _h) * _m + (1.0 - _m) * _h * (4.0 - _h) - 3.0 * _h));

										_P_dimless = -1.0;

										_ufi = 6.0 * _h * (1.0 - _h) * (-_P_dimless) / (_m * (1.0 - _h) + _h);
										_ui = _ufi * _Ups;

										_uq_avg = _ui * ( (_n - _a1 * pow(_n, 2.0) / 2.0 + _b1 * pow(_n, 3.0) / 3.0) / _n );
										_up_avg = _ui * ( (1.0 + _a2 * 1.0 / 2.0 + _b2 * 1.0 / 3.0) / 1.0 );

										volFluxQ = _uq_avg * _h_q;
										volFluxP = _up_avg * _h_p;

										_uqs = volFluxQ / _h_q;
										_ups = volFluxP / _h_p;
									}

									break;
							}
						}

						if (!is_fictitious_duct)
						{
							increasedVolFlux = ftools.increaseFlux(currDuct, volFluxQ, volFluxP);
							volFluxQ = increasedVolFlux.first;
							volFluxP = increasedVolFlux.second;
						}
						else
						{
							if (por_on_main_flow_path)
							{
								increasedVolFlux = ftools.increaseFlux(volFluxQ, volFluxP);
								volFluxQ = increasedVolFlux.first;
								volFluxP = increasedVolFlux.second;
							}
						}

						massRateQ = _ro_q * volFluxQ;
						massRateP = _ro_p * volFluxP;

						sumMassRateQ += massRateQ;
						sumMassRateP += massRateP;
						sumVolRateQ += volFluxQ;
						sumVolRateP += volFluxP;
						/* ***************************************************************************** */


						/* SHEAR STRESSES IN CHANNEL *************************************************** */
						if ( !is_fictitious_duct && (currDuct.avgShearStress_next == 0.0) )
						{
							if (totalDP == 0.0)
								tau_avg = 0.0;
							else
							{
								switch (flowRegime)
								{
									case liquid_only:
										tau_q = 6.0 * liquidMi * volFluxQ / pow(_H, 2.0);
										tau_p = 0.0;
										tau_avg = (tau_q + tau_p) / 2.0;
										break;
									case gas_only:
										tau_q = 0.0;
										tau_p = 6.0 * gasMi * volFluxP / pow(_H, 2.0);
										tau_avg = (tau_q + tau_p) / 2.0;
										break;
									case capillary:
										tau_q = 6.0 * _mieff * volFluxQ / pow(_H, 2.0);
										tau_p = 0.0;
										tau_avg = (tau_q + tau_p) / 2.0;
										break;
									case multiphase:
										tau_p = ( _P_dimless * ( pow((1.0 - _h), 2.0) * (_m - 1.0) + 1.0) / (_m* (1.0 - _h) + _h) ) * (6.0 * gasMi * volFluxP / pow(_H, 2.0));
										tau_q = ( ( (1.0 - _h) * (_m * _P_dimless * (1.0 + _h)) + pow(_h, 2.0) * _P_dimless )
											/ (_q * _m * (_m * (1.0 - _h) +_h)) ) * (6.0 * liquidMi * volFluxQ / pow(_H, 2.0));
										tau_avg = (tau_q + tau_p) / 2.0;
										break;	
								}
							}

							if (currDuct.chUPconnect == aPore.pNumber)
							{
								if (totalDP < 0.0)
									tau_avg = -tau_avg;
							}
							else
							{
								if (totalDP > 0.0)
									tau_avg = -tau_avg;
							}

							porecracksys._poresysList[gridStatus::newGrid].setAvgShearStress_next(aPore.ductsList[i], tau_avg);
						}
						/* ***************************************************************************** */


						/* VELOCITIES OF PHASES ******************************************************** */
						switch (flowRegime)
						{
							case liquid_only:
								vel = volFluxQ / _H;
								vel_Q = fabs(vel);
								vel_P = 0.0;
								gasVel = 0.0;
								liquidVel = vel;
								ReNumber_Q = _ro_q * vel_Q * _H / liquidMi;
								ReNumber_P = 0.0;

								if (!is_fictitious_duct)
									porecracksys._poresysList[gridStatus::newGrid].setFluidPhase_next(aPore.ductsList[i], poreconnects::liquid);

								break;
							case gas_only:
								vel = volFluxP / _H;
								vel_Q = 0.0;
								vel_P = fabs(vel);
								gasVel = vel;
								liquidVel = 0.0;
								ReNumber_Q = 0.0;
								ReNumber_P = _ro_p * vel_P * _H / gasMi;

								if (!is_fictitious_duct)
									porecracksys._poresysList[gridStatus::newGrid].setFluidPhase_next(aPore.ductsList[i], poreconnects::gas);

								break;
							case capillary:
								vel = volFluxQ / _H;
								
								vel_Q = fabs(vel);
								vel_P = 0.0;
								gasVel = 0.0;
								liquidVel = vel;
								ReNumber_Q = _ro_q * vel_Q * _H / _mieff;
								ReNumber_P = 0.0;

								if (!is_fictitious_duct)
									porecracksys._poresysList[gridStatus::newGrid].setFluidPhase_next(aPore.ductsList[i], poreconnects::capillary);

								break;
							case multiphase:
								if ( fabs(_ups) > fabs(_uqs) )
									vel = _ups;
								else
									vel = _uqs;

								vel_Q = fabs(_uqs);
								vel_P = fabs(_ups);
								gasVel = _ups;
								liquidVel = _uqs;
								ReNumber_Q = _ro_q * vel_Q * _H * faceAlfaQ / liquidMi;
								ReNumber_P = _ro_p * vel_P * _H * faceAlfaP / gasMi;

								if (!is_fictitious_duct)
									porecracksys._poresysList[gridStatus::newGrid].setFluidPhase_next(aPore.ductsList[i], poreconnects::mixture);

								break;
						}

						if (!is_fictitious_duct)
						{
							porecracksys._poresysList[gridStatus::newGrid].setGasVelocity_next(aPore.ductsList[i], vel_P);
							porecracksys._poresysList[gridStatus::newGrid].setLiquidVelocity_next(aPore.ductsList[i], vel_Q);
							porecracksys._poresysList[gridStatus::newGrid].setGasNumbRe_next(aPore.ductsList[i], ReNumber_P);
							porecracksys._poresysList[gridStatus::newGrid].setLiquidNumbRe_next(aPore.ductsList[i], ReNumber_Q);
						}
						/* ***************************************************************************** */

						

						currVect.normalize();
						density = avgAlfaQ * ro_Q_Avg + avgAlfaP * ro_P_Avg;

						gasVelVect = currVect * gasVel;
						liquidVelVect = currVect * liquidVel;
						velocityVect = ( (avgAlfaQ * ro_Q_Avg / density) * liquidVel + (avgAlfaP * ro_P_Avg / density) * gasVel ) * currVect;

						gasVelPoreVect += gasVelVect;
						liquidVelPoreVect += liquidVelVect;
						velocityPoreVect += velocityVect;

						ReNumber_Fluid = density * velocityVect.norm() * _H / (avgAlfaQ * liquidMi + avgAlfaP * gasMi);
						
						if (!is_fictitious_duct)
						{
							porecracksys._poresysList[gridStatus::newGrid].setFluidNumbRe_next(aPore.ductsList[i], ReNumber_Fluid);
							porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_next(aPore.ductsList[i], fabs(velocityVect.norm()));
						}
						
						
						// *********************************************************
						// COMPUTING EFFECTIVE VELOCITY IN CHANNEL FOR HEAT TRANSFER
						chanCounter += 1;

						effVelocity = (massRateQ + massRateP) / (area * density);

						sumArea += area;
						sumEffVelocity += effVelocity * area;

						if (!is_fictitious_duct)
						{
							if (skipTransformation)
								porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_next(aPore.ductsList[i], fabs(effVelocity));
							else
							{
								porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_next(aPore.ductsList[i], fabs(effVelocity));
								porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_prev(aPore.ductsList[i], fabs(effVelocity));
							}
						}
						// *********************************************************

						
						if (!is_fictitious_duct)
						{
							if (_opMode == runModeType::debugMode)
								channelDEBUGinfo(_debugFile, currDuct.chNumber, i, flowRegime, _H, _L, totalDP, faceAlfaQ, massRateQ, massRateP, volFluxQ, volFluxP, tau_avg, capPressure, _P_dimless,
												_Ups, _ufi, _q_q, _q_p, _uqs, _ups, _uq_avg, _up_avg, Vector3r(0.0, 0.0, 0.0), 0.0, 0.0, false);
						}
						else
						{
							channelDEBUGinfo(_debugFile, -1, i, flowRegime, _H, _L, totalDP, faceAlfaQ, massRateQ, massRateP, volFluxQ, volFluxP, tau_avg, capPressure, _P_dimless,
												_Ups, _ufi, _q_q, _q_p, _uqs, _ups, _uq_avg, _up_avg, Vector3r(0.0, 0.0, 0.0), 0.0, 0.0, false);
						}
					}


					if ( (chanCounter > 0) && (aPore.pBCtype != pore::free) && (aPore.pBCtype != pore::fluxBC) )
						sumEffVelocity = sumEffVelocity / sumArea;
					
					
					if (chanCounter > 0)
					{
						avg_Height = avg_Height / chanCounter;
						avg_gas_Height = avg_gas_Height / chanCounter;
						avg_liquid_Height = avg_liquid_Height / chanCounter;
						velocityPoreVect = velocityPoreVect / chanCounter;
						gasVelPoreVect = gasVelPoreVect / chanCounter;
						liquidVelPoreVect = liquidVelPoreVect / chanCounter;
					}
				}



				/* VELOCITY VECTORS IN PORE **************************************************** */
				{
					porecracksys._poresysList[gridStatus::newGrid].setGasVelVector(indxI, gasVelPoreVect);
					porecracksys._poresysList[gridStatus::newGrid].setLiquidVelVector(indxI, liquidVelPoreVect);
					porecracksys._poresysList[gridStatus::newGrid].setVelocityVector(indxI, velocityPoreVect);
				}
				/* ***************************************************************************** */


				/* ARCHIVE CAPILLARY PRESSURE **************************************************** */
				porecracksys._poresysList[gridStatus::newGrid].setCapillaryPressure_next(indxI, maxPoreCapPressure);
				
				if (maxCapillaryPressure < maxPoreCapPressure)
					maxCapillaryPressure = maxPoreCapPressure;
				/* ***************************************************************************** */


				if (!isToSmooth)
				{
					/* CORRECTING FLUXES FOR free BOUNDARY CONDITIONS ******************************** */
					if (aPore.pBCtype == pore::free)
					{
						freeBClength = sqrt(pow(aPore.ePointBoundEdge[0] - aPore.sPointBoundEdge[0], 2.0) + pow(aPore.ePointBoundEdge[1] - aPore.sPointBoundEdge[1], 2.0));
						_mieff = liquidMi * _psFillRate + gasMi * (1.0 - _psFillRate);
						freeVolFlux = -boundaryFreePermeability * (1.0 * freeBClength) * (aPore.pPressure_prev - _initialPressure) / (_mieff * (100.0 * maxSpecLength));

						if (fullEOSmodel)
							freeBCro = ftools.getLiquidPhaseDensity_RealGas_full(aPore.pPressure_prev, initFluidTemperature) * aPore.alfaQ_prev + ftools.getGasPhaseDensity_RealGas_full(aPore.pPressure_prev, initFluidTemperature) * aPore.alfaP_prev;
						else
							freeBCro = ftools.getLiquidPhaseDensity_RealGas(aPore.pPressure_prev, initFluidTemperature) * aPore.alfaQ_prev + ftools.getGasPhaseDensity_RealGas_full(aPore.pPressure_prev, initFluidTemperature) * aPore.alfaP_prev;


						sumMassRateQ += freeVolFlux * freeBCro * aPore.alfaQ_prev;
						sumMassRateP += freeVolFlux * freeBCro * aPore.alfaP_prev;

						if (maxFreeBCflux < fabs(freeVolFlux))
							maxFreeBCflux = fabs(freeVolFlux);

						if (chanCounter > 0)
						{
							sumEffVelocity = sumEffVelocity / sumArea + freeVolFlux;
						}
						else
							sumEffVelocity = freeVolFlux * freeBClength;


						/* CORRECT VELOCITY VECTORS IN PORE ******************************************** */
						Vector3r	boundaryFluxVect = ftools.getVectorNormalToBoundary(aPore);

						liquidVelPoreVect = 0.5 * (liquidVelPoreVect + freeVolFlux * boundaryFluxVect);
						velocityPoreVect = 0.5 * (velocityPoreVect + freeVolFlux * boundaryFluxVect);

						porecracksys._poresysList[gridStatus::newGrid].setLiquidVelVector(indxI, liquidVelPoreVect);
						porecracksys._poresysList[gridStatus::newGrid].setVelocityVector(indxI, velocityPoreVect);
						/* ***************************************************************************** */
					}


					/* ADD BC : FLUX *************************************************************** */
					if (aPore.pBCtype == pore::fluxBC)
					{
						fluxBClength = sqrt(pow(aPore.ePointBoundEdge[0] - aPore.sPointBoundEdge[0], 2.0) + pow(aPore.ePointBoundEdge[1] - aPore.sPointBoundEdge[1], 2.0));
						computeNewAlfaQ = false;
						newAlfaQ = 1.0;
						vectorAlfaQ[indxI] = newAlfaQ;

						fluxBC = roI_Q * aPore.pBCvalue * fluxBClength * _dTime;
						sumMassRateQ += fluxBC;
						sumMassRateP = 0.0;

						if (chanCounter > 0)
						{
							sumArea += fluxBClength;
							sumEffVelocity = (sumEffVelocity + aPore.pBCvalue*fluxBClength) / sumArea;
						}
						else
							sumEffVelocity = 0.0;


						/* CORRECT VELOCITY VECTORS IN PORE ******************************************** */
						Vector3r	boundaryFluxVect = ftools.getVectorNormalToBoundary(aPore);

						liquidVelPoreVect = 0.5 * (liquidVelPoreVect + aPore.pBCvalue * boundaryFluxVect);
						velocityPoreVect = 0.5 * (velocityPoreVect + aPore.pBCvalue * boundaryFluxVect);

						porecracksys._poresysList[gridStatus::newGrid].setLiquidVelVector(indxI, liquidVelPoreVect);
						porecracksys._poresysList[gridStatus::newGrid].setVelocityVector(indxI, velocityPoreVect);
						/* ***************************************************************************** */
					}


					/* IF THERE IS NO FLUID FLOW *************************************************** */
					if ( (sumMassRateQ == 0.0) && (sumMassRateP == 0.0) )
					{
						if (!updatePoreVolumes || (aPore.dVol == 0.0))
						{
							computeNewAlfaQ = false;
							computeNewPressure = false;
							newAlfaQ = alfaQ_I;

							vectorX[indxI] = aPore.pPressure_prev;
							vectorAlfaQ[indxI] = newAlfaQ;

							roI_P_next = aPore.ro_P_prev;
							roI_Q_next = aPore.ro_Q_prev;
						}
					}
					else if (!add_pressureBC_duct && use_SNAP_OFF_model && includeCapillaryPressure && pore_is_totaly_filled)
					{
						computeNewAlfaQ = false;
						computeNewPressure = false;
						newAlfaQ = 1.0;

						vectorAlfaQ[indxI] = newAlfaQ;
						vectorX[indxI] = aPore.pPressure_prev;

						roI_P_next = aPore.ro_P_prev;
						roI_Q_next = aPore.ro_Q_prev;
					}
					
					
					/* IF THERE IS pressureBC BOUNDARY CONFITION *********************************** */
					if ( (aPore.pBCtype == pore::pressureBC) && !add_pressureBC_duct)
					{
						computeNewAlfaQ = false;
						computeNewPressure = false;

						vectorX[indxI] = aPore.pBCvalue;
						
						newAlfaQ = 1.0;
						vectorAlfaQ[indxI] = newAlfaQ;


						densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
						roI_P_next = densities.first;
						roI_Q_next = densities.second;
					}



					/* NEW PHASE FRACTIONS : VOLUME CHANGE INCLUDED ******************************** */
					if (computeNewAlfaQ)
					{
						if ( (alfaQ_I >= fabs(1.0 - fractPrecision)) && (sumMassRateP == 0.0) )
							newAlfaQ = 1.0;
						else if ( (alfaP_I >= fabs(1.0 - fractPrecision)) && (sumMassRateQ == 0.0) )
							newAlfaQ = 0.0;
						else
						{
							alfaRes = ftools.compAlfaQ(indxI, roI_Q, roI_P, aPore.pVolume, aPore.pVolume+aPore.dVol, alfaQ_I, alfaP_I, sumMassRateQ, sumMassRateP, _errorFile, _dTime);

							if (!alfaRes.first)
							{
								newAlfaQ = alfaRes.second;

								if (skipTransformation && Runge_Kutta_correction)
								{
									Real	prev_Val = porecracksys._poresysList[gridStatus::oldGrid].getPoreAccess(j).alfaQ_prev;
									Real	curr_Val = aPore.alfaQ_prev;
									Real	next_Val = newAlfaQ;

									newAlfaQ = ftools.correctSolution_RungeKutta(prev_Val, curr_Val, next_Val, prev_dT, _dTime);
								}
							}
							else
							{
								std::cerr << "ERROR:   Computing new alfa Q value failed.\n";
								errRes =  flowTools::solveNotConverged;
								continue;
							}
						}
					}
					/* ***************************************************************************** */



					/* NEW PRESSURE IN PORE ******************************************************** */
					if (computeNewPressure)
					{
						gradP = 0.0;


						if (newAlfaQ >= 1.0)
						{
							roI_Q_next = ( (roI_Q * aPore.pVolume * alfaQ_I + _dTime * sumMassRateQ) / ( (aPore.pVolume + aPore.dVol) * newAlfaQ) );

							vectorX[indxI] = ftools.computePressure_IdealGas(flowTools::fluidType::liquid, roI_Q_next, operatingTemperature);

							gradP = vectorX[indxI] - aPore.pPressure_prev;

							if (fabs(gradP) > (maxGradPressure * aPore.pPressure_prev))
							{
								if (gradP < 0.0)
									vectorX[indxI] = (1.0 - maxGradPressure/2.0) * aPore.pPressure_prev;
								else
									vectorX[indxI] = (1.0 + maxGradPressure/2.0) * aPore.pPressure_prev;

								densities = ftools.getFluidPhasesDensities(vectorX[indxI], operatingTemperature);
								roI_P_next = densities.first;
								roI_Q_next = densities.second;
							}
							else
							{
								densities = ftools.getFluidPhasesDensities(vectorX[indxI], operatingTemperature);
								roI_P_next = densities.first;
							}
						}
						else if ( (newAlfaQ > 0.25) && (newAlfaQ < 1.0) )
						{
							roI_Q_next = ( (roI_Q * aPore.pVolume * alfaQ_I + _dTime * sumMassRateQ) / ( (aPore.pVolume + aPore.dVol) * newAlfaQ) );
							roI_P_next = ( (roI_P * aPore.pVolume * alfaP_I + _dTime * sumMassRateP) / ( (aPore.pVolume + aPore.dVol) * (1.0-newAlfaQ)) );

							vectorX[indxI] = ftools.computePressure_IdealGas(flowTools::fluidType::liquid, roI_Q_next, operatingTemperature);

							gradP = vectorX[indxI] - aPore.pPressure_prev;

							if (fabs(gradP) > (maxGradPressure * aPore.pPressure_prev))
							{
								if (gradP < 0.0)
									vectorX[indxI] = (1.0 - maxGradPressure/2.0) * aPore.pPressure_prev;
								else
									vectorX[indxI] = (1.0 + maxGradPressure/2.0) * aPore.pPressure_prev;

								densities = ftools.getFluidPhasesDensities(vectorX[indxI], operatingTemperature);
								roI_P_next = densities.first;
								roI_Q_next = densities.second;
							}
						}
						else
						{
							roI_P_next = ( (roI_P * aPore.pVolume * alfaP_I + _dTime * sumMassRateP) / ( (aPore.pVolume + aPore.dVol) * (1.0-newAlfaQ)) );
							roI_Q_next = ( (roI_Q * aPore.pVolume * alfaQ_I + _dTime * sumMassRateQ) / ( (aPore.pVolume + aPore.dVol) * newAlfaQ) );

							vectorX[indxI] = ftools.computePressure_IdealGas(flowTools::fluidType::gas, roI_P_next, operatingTemperature);

							gradP = vectorX[indxI] - aPore.pPressure_prev;

							if (fabs(gradP) > (maxGradPressure * aPore.pPressure_prev))
							{
								if (gradP < 0.0)
									vectorX[indxI] = (1.0 - maxGradPressure/2.0) * aPore.pPressure_prev;
								else
									vectorX[indxI] = (1.0 + maxGradPressure/2.0) * aPore.pPressure_prev;

								densities = ftools.getFluidPhasesDensities(vectorX[indxI], operatingTemperature);
								roI_P_next = densities.first;
								roI_Q_next = densities.second;
							}
						}
					}
					/* ***************************************************************************** */


					/* NEW ALFA Q IN PORE ********************************************************** */
					if (computeNewAlfaQ)
						vectorAlfaQ[indxI] = ftools.roundAlfaQ(newAlfaQ);
					/* ***************************************************************************** */



					// *******************************************************************************
					// COMPUTING EFFECTIVE VELOCITY IN PORE FOR HEAT TRANSFER ************************
					tempVelVect = velocityPoreVect;

					tempVelVect.normalize();
					sumEffVelVect = fabs(sumEffVelocity)*tempVelVect;

					porecracksys._poresysList[gridStatus::newGrid].setEffVelocityVector(indxI, sumEffVelVect);

					if (maxPoreVelocity < sumEffVelVect.norm())
						maxPoreVelocity = sumEffVelVect.norm();
					// *******************************************************************************



					/* REYNOLDS NUMBER IN PORE ***************************************************** */
					if (computeNewPressure)
					{
						if (gasVelPoreVect.norm() >= 0.0)
							poreRe = roI_P_next * gasVelPoreVect.norm() * avg_gas_Height / gasMi;
						else
							poreRe = 0.0;

						porecracksys._poresysList[gridStatus::newGrid].setGasRe(indxI, poreRe);


						if (gasVelPoreVect.norm() >= 0.0)
							poreRe = roI_Q_next * liquidVelPoreVect.norm() * avg_liquid_Height / liquidMi;
						else
							poreRe = 0.0;

						porecracksys._poresysList[gridStatus::newGrid].setLiquidRe(indxI, poreRe);


						mi = gasMi * (1.0 - vectorAlfaQ[indxI]) + liquidMi * vectorAlfaQ[indxI];
						ro = roI_P_next * (1.0 - vectorAlfaQ[indxI]) + roI_Q_next * vectorAlfaQ[indxI];

						if (velocityPoreVect.norm() > 0.0)
							poreRe = ro * velocityPoreVect.norm() * avg_Height / mi;
						else
							poreRe = 0.0;

						porecracksys._poresysList[gridStatus::newGrid].setFluidRe(indxI, poreRe);
					}
					else
					{
						porecracksys._poresysList[gridStatus::newGrid].setGasRe(indxI, roI_P * gasVelPoreVect.norm() * avg_gas_Height / gasMi);
						porecracksys._poresysList[gridStatus::newGrid].setLiquidRe(indxI, roI_Q * liquidVelPoreVect.norm() * avg_liquid_Height / liquidMi);


						mi = gasMi * (1.0 - vectorAlfaQ[indxI]) + liquidMi * vectorAlfaQ[indxI];
						ro = roI_P * (1.0 - vectorAlfaQ[indxI]) + roI_Q * vectorAlfaQ[indxI];

						poreRe = ro * velocityPoreVect.norm() * avg_Height / mi;
						if (poreRe < 0.0)
							poreRe = 0.0;
						else if (poreRe > 100000.0)
							poreRe = 100000.0;

						porecracksys._poresysList[gridStatus::newGrid].setFluidRe(indxI, poreRe);
					}
					/* ***************************************************************************** */



					/* UPDATE DENSITIES ************************************************************** */
					porecracksys._poresysList[gridStatus::newGrid].setPoreGasRo_next(indxI, roI_P_next);
					porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidRo_next(indxI, roI_Q_next);
					/* ******************************************************************************* */



					if (_opMode == runModeType::debugMode)
					{
						gasVect = porecracksys._poresysList[gridStatus::newGrid].getGasVelVector(indxI);
						liquidVect = porecracksys._poresysList[gridStatus::newGrid].getLiquidVelVector(indxI);

						poreDEBUGinfo(_debugFile, aPore, indxI, vectorX, newAlfaQ, alfaQ_I, sumMassRateQ, fluxBC,
									sumMassRateP, roI_Q, roI_Q_next, roI_P, roI_P_next, gasVect, liquidVect, freeVolFlux, Vector3r(0.0, 0.0, 0.0), false);
					}
				}

				break;
		}
	}
	
	
	maxminVelocities(porecracksys);
	
	
	return errRes;
}


/*
 * FULL MULTIPHASE FLOW
 * EXPLICIT SOLVER
 * Function computes pressure, phases fractions in pore at time step n+1 and inserts it to vectorX (pressure) and vectorAlfaQ (liquid phase fraction)
 * using Equation of State for Real Gas, in ISOTHERMAL CONDITIONS
 * 
 * Function returns nothing.
 */
flowTools::solMessageType flowSolvers::flowsolver_EOS_RealGas_Isothermal(int _opMode, std::ofstream& _debugFile, Eigen::VectorXd& vectorX,
								Eigen::VectorXd& vectorAlfaQ, fluidflowsystem& porecracksys,
								Real& maxCapillaryPressure, Real prev_dT, Real _dTime, std::ofstream& _errorFile,
								Real& maxPoreVelocity, Real maxSpecLength, Real& maxFreeBCflux, flowTools& ftools, int coresNumber, int chunkNo, bool skipTransformation)
{
	// SHARED VARIABLE


	// PRIVATE VARIABLES
	enum flowDirType
	{
		I_to_J,
		J_to_I,
		no_flow
	};
	// PRIVATE VARIABLES
	flowDirType					flowDir = flowDirType::no_flow;
	pore						aPore;
	flowTools::solMessageType	errRes = flowTools::solveSuccess;
	std::pair< bool, Real >		alfaRes;
	flowType					flowRegime;
	std::pair<Real, Real>		increasedVolFlux;
	int							indxI, indxJ;
	poreconnects				currDuct;
	int							chanNo = 0;
	Real						_L = 0.0;
	Real						dP = 0.0;
	pore						nPore;
	Real						alfaQ_I = 0.0;
	Real						alfaQ_J = 0.0;
	Real						alfaP_I = 0.0;
	Real						avgAlfaQ = 0.0;
	Real						avgAlfaP = 0.0;
	Real						faceAlfaQ = 0.0;
	Real						faceAlfaP = 0.0;
	Real						newAlfaQ = 0.0;
	Real						roI_P = 0.0;
	Real						roI_Q = 0.0;
	Real						roJ_P = 0.0;
	Real						roJ_Q = 0.0;
	Real						ro_Q_Avg = 0.0;
	Real						ro_P_Avg = 0.0;
	Real						volFluxQ = 0.0;
	Real						volFluxP = 0.0;
	Real						massRateQ = 0.0;
	Real						massRateP = 0.0;
	Real						sumMassRateQ = 0.0;
	Real						sumMassRateP = 0.0;
	Real						sumVolRateQ = 0.0;
	Real						sumVolRateP = 0.0;
	Real						freeVolFlux = 0.0;
	Real						freeBClength = 0.0;
	Real						fluxBClength = 0.0;
	Real						roI_Q_next = 0.0;
	Real						roI_P_next = 0.0;
	Real						vel_Q = 0.0;
	Real						vel_P = 0.0;
	Real						ReNumber_Q = 0.0;
	Real						ReNumber_P = 0.0;
	Real						ReNumber_Fluid = 0.0;
	bool						computeNewAlfaQ = true;
	bool						computeNewPressure = true;
	Real						_H = 0.0;
	Real						_h_q = 0.0;
	Real						_h_p = 0.0;
	Real						_ro_q = 0.0;
	Real						_ro_p = 0.0;
	Real						_q_q = 0.0;
	Real						_q_p = 0.0;
	Real						_m = 0.0;
	Real						_n = 0.0;
	Real						_q = 0.0;
	Real						_h = 0.0;
	Real						_Ups = 0.0;
	Real						_a1 = 0.0;
	Real						_a2 = 0.0;
	Real						_b1 = 0.0;
	Real						_b2 = 0.0;
	Real						_P_dimless = 0.0;
	Real						_ufi = 0.0;
	Real						_ui = 0.0;
	Real						_uqs = 0.0;
	Real						_ups = 0.0;
	Real						_uq_avg = 0.0;
	Real						_up_avg = 0.0;
	Real						vel = 0.0;
	Real						fluxBC = 0.0;
	Real						tau_p = 0.0;
	Real						tau_q = 0.0;
	Real						tau_avg = 0.0;
	Real						_mieff = 0.0;
	Real						totalDP = 0.0;
	Real						capPressure = 0.0;
	Real						freeBCro = 0.0;
	Vector3r					gasVelVect(0,0,0);
	Vector3r					liquidVelVect(0,0,0);
	Vector3r					velocityVect(0,0,0);
	Vector3r					gasVelPoreVect(0,0,0);
	Vector3r					liquidVelPoreVect(0,0,0);
	Vector3r					velocityPoreVect(0,0,0);
	Vector3r					currVect(0,0,0);
	Vector3r					sumEffVelVect(0,0,0);
	Real						sumEffVelocity = 0.0;
	Real						effVelocity = 0.0;
	Real						sumArea = 0.0;
	Real						area = 0.0;
	Vector3r					tempVelVect(0,0,0);
	Real						gasVel = 0.0;
	Real						liquidVel = 0.0;
	Real						density = 0.0;
	Real						avg_Height = 0.0;
	Real						avg_gas_Height = 0.0;
	Real						avg_liquid_Height = 0.0;
	int							chanCounter = 0;
	Real						avgPress = 0.0;
	Real						avgGasRe = 0.0;
	Real						avgLiquidRe = 0.0;
	Real						avgTemperature = 0.0;
	int							count = 0;
	int							j = 0;
	int							i = 0;
	int							poresNo = 0;
	Real						gradP = 0.0;
	Real						mi = 0.0;
	Real						ro = 0.0;
	Vector3r					gasVect;
	Vector3r					liquidVect;
	Real						maxPoreCapPressure = 0.0;
	Real						capilarPressTreshold = 0.0;
	bool						pore_is_totaly_filled = false;
	std::pair<Real, Real>		densities;
	bool						isToSmooth;


	
	
	poresNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	maxCapillaryPressure = 0.0;
	
	
#pragma omp parallel for schedule(dynamic,chunkNo) num_threads(coresNumber > 0 ? min(coresNumber, omp_get_max_threads()) : omp_get_max_threads()) \
								private(i, aPore, alfaRes, flowRegime, increasedVolFlux, indxI, indxJ, currDuct, chanNo, _L, dP, \
										nPore, alfaQ_I, alfaQ_J, alfaP_I, avgAlfaQ, avgAlfaP, faceAlfaQ, faceAlfaP, newAlfaQ, \
										roI_P, roI_Q, roJ_P, roJ_Q, ro_Q_Avg, ro_P_Avg, volFluxQ, volFluxP, massRateQ, massRateP, \
										sumMassRateQ, sumMassRateP, sumVolRateQ, sumVolRateP, freeVolFlux, freeBClength, roI_Q_next, \
										roI_P_next, vel_Q, vel_P, ReNumber_Q, ReNumber_P, ReNumber_Fluid, computeNewAlfaQ, computeNewPressure, \
										_H, _h_q, _h_p, _ro_q, _ro_p, _q_q, _q_p, _m, _n, _q, _h, _Ups, _a1, _a2, _b1, _b2, _P_dimless, \
										_ufi, _ui, _uqs, _ups, _uq_avg, _up_avg, densities, fluxBClength, isToSmooth, \
										vel, fluxBC, tau_p, tau_q, tau_avg, _mieff, totalDP, capPressure, freeBCro, gasVelVect, liquidVelVect, \
										velocityVect, gasVelPoreVect, liquidVelPoreVect, velocityPoreVect, currVect, gasVel, liquidVel, \
										density, avg_Height, avg_gas_Height, avg_liquid_Height, chanCounter, maxPoreCapPressure, \
										avgPress, avgGasRe, avgLiquidRe, avgTemperature, count, gradP, mi, ro, gasVect, liquidVect, flowDir,\
										sumEffVelVect, sumEffVelocity, effVelocity, sumArea, area, tempVelVect, capilarPressTreshold, pore_is_totaly_filled) \
								shared(errRes, _opMode, _debugFile, vectorX, vectorAlfaQ, porecracksys, maxCapillaryPressure, prev_dT, _dTime, _errorFile, \
										maxPoreVelocity, maxSpecLength, maxFreeBCflux, ftools, skipTransformation)
	

	for (j = 0; j < poresNo; j++)
	{
		flowRegime = liquid_only;
		
		indxI = j;
		aPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(j);
		
		flowDir = flowDirType::no_flow;
		indxJ = 0;
		chanNo = aPore.ductsList.size();
		dP = 0.0;
		alfaQ_I = aPore.alfaQ_prev;
		alfaQ_J = 0.0;
		alfaP_I = 1.0 - alfaQ_I;
		avgAlfaQ = 0.0;
		avgAlfaP = 0.0;
		faceAlfaQ = 0.0;
		faceAlfaP = 0.0;
		newAlfaQ = 0.0;
		roI_P = aPore.ro_P_prev;
		roI_Q = aPore.ro_Q_prev;
		roJ_P = 0.0;
		roJ_Q = 0.0;
		ro_Q_Avg = 0.0;
		ro_P_Avg = 0.0;
		
		volFluxQ = 0.0;
		volFluxP = 0.0;
		massRateQ = 0.0;
		massRateP = 0.0;
		
		freeVolFlux = 0.0;
		freeBClength = 0.0;
		fluxBClength = 0.0;
		roI_Q_next = 0.0;
		roI_P_next = 0.0;
		vel_Q = 0.0;
		vel_P = 0.0;
		
		ReNumber_Q = 0.0;
		ReNumber_P = 0.0;
		ReNumber_Fluid = 0.0;
		
		_L = 0.0;
		_H = 0.0;
		_h_q = 0.0;
		_h_p = 0.0;
		_ro_q = 0.0;
		_ro_p = 0.0;
		_q_q = 0.0;
		_q_p = 0.0;
		_m = 0.0;
		_n = 0.0;
		_q = 0.0;
		_h = 0.0;
		_Ups = 0.0;
		_a1 = 0.0;
		_a2 = 0.0;
		_b1 = 0.0;
		_b2 = 0.0;
		_P_dimless = 0.0;
		_ufi = 0.0;
		_ui = 0.0;
		_uqs = 0.0;
		_ups = 0.0;
		_uq_avg = 0.0;
		_up_avg = 0.0;
		
		vel = 0.0;
		fluxBC = 0.0;
		tau_p = 0.0;
		tau_q = 0.0;
		tau_avg = 0.0;
		_mieff = 0.0;
		totalDP = 0.0;
		capPressure = 0.0;
		freeBCro = 0.0;
		effVelocity = 0.0;
		area = 0.0;
		gasVel = 0.0;
		liquidVel = 0.0;
		density = 0.0;
		chanCounter = 0;
		count = 0;
		i = 0;
		gradP = 0.0;
		mi = 0.0;
		ro = 0.0;
		
		gasVelVect = Vector3r(0,0,0);
		liquidVelVect = Vector3r(0,0,0);
		velocityVect = Vector3r(0,0,0);
		gasVelPoreVect = Vector3r(0,0,0);
		liquidVelPoreVect = Vector3r(0,0,0);
		velocityPoreVect = Vector3r(0,0,0);
		currVect = Vector3r(0,0,0);
		sumEffVelVect = Vector3r(0,0,0);
		tempVelVect = Vector3r(0,0,0);
		gasVect = Vector3r(0,0,0);
		liquidVect = Vector3r(0,0,0);
		
		pore_is_totaly_filled = false;
		computeNewAlfaQ = true;
		computeNewPressure = true;
		
		sumMassRateQ = 0.0;
		sumMassRateP = 0.0;
		sumVolRateQ = 0.0;
		sumVolRateP = 0.0;
		sumArea = 0.0;
		sumEffVelocity = 0.0;
		
		avg_Height = 0.0;
		avg_gas_Height = 0.0;
		avg_liquid_Height = 0.0;
		avgPress = 0.0;
		avgGasRe = 0.0;
		avgLiquidRe = 0.0;
		avgTemperature = 0.0;
		
		maxPoreCapPressure = 0.0;
		capilarPressTreshold = 0.0;
		
		isToSmooth = false;
		
		
		
		if (aPore.isToSmooth && (aPore.pBCtype != pore::pressureBC))
		{
			boost::tie(count, avgPress, avgAlfaQ, avgGasRe, avgLiquidRe, avgTemperature) = ftools.getAvgVariables(aPore, porecracksys);

			vectorX[indxI] = avgPress;
			vectorAlfaQ[indxI] = ftools.roundAlfaQ(avgAlfaQ);

			alfaQ_I = avgAlfaQ;
			alfaP_I = 1.0 - alfaQ_I;

			
			densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
			roI_P_next = densities.first;
			roI_Q_next = densities.second;
		
			roI_Q = roI_Q_next;
			roI_P = roI_P_next;
			
			isToSmooth = true;
		}
		else
		{
			alfaQ_I = aPore.alfaQ_prev;
			alfaP_I = 1.0 - alfaQ_I;

			roI_Q = aPore.ro_Q_prev;
			roI_P = aPore.ro_P_prev;
		}



		if (_opMode == runModeType::debugMode)
			_debugFile << "Explicit proc.: solving pore " << indxI << "\n";

		switch (aPore.pBCtype)
		{
			case pore::periodicBC:
				/* NO MORE SUPPORTED */
				std::cerr << "CRITICAL ERROR:   Periodic boundary conditions are not supported till now.\n";
				errRes = flowTools::solveError;

				break;
			case pore::interface:
				/* NO MORE SUPPORTED */
				std::cerr << "CRITICAL ERROR:   Interface is not supported till now.\n";
				errRes = flowTools::solveError;

				break;
			case pore::pressureBC:
			case pore::free:
			case pore::fluxBC:
			case pore::noBC:
			
				if (chanNo  > 0)
				{		
					for (i = 0; i < chanNo; i++)
					{
						currDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(aPore.ductsList[i]);

						if (currDuct.isILLduct) continue;

						_H = currDuct.chWidth;
						_L = currDuct.chLength;
						avg_Height += _H;
						avg_gas_Height += _H * aPore.alfaP_prev;
						avg_liquid_Height += _H * aPore.alfaQ_prev;

						indxJ = aPore.poreDuctsList[i];
						nPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(indxJ);

						alfaQ_J = nPore.alfaQ_prev;
						avgAlfaQ = (alfaQ_I + alfaQ_J) / 2.0;
						avgAlfaP = 1.0 - avgAlfaQ;

						roJ_Q = nPore.ro_Q_prev;
						roJ_P = nPore.ro_P_prev;
						ro_Q_Avg = (roJ_Q + roI_Q) / 2.0;
						ro_P_Avg = (roJ_P + roI_P) / 2.0;

						dP = aPore.pPressure_prev - nPore.pPressure_prev;

						/* FACE VALUES ***************************************************************** */
						if (dP <= 0.0)
						{
							faceAlfaQ = alfaQ_J;
							faceAlfaP = 1.0 - faceAlfaQ;
						}
						else
						{
							faceAlfaQ = alfaQ_I;
							faceAlfaP = 1.0 - faceAlfaQ;
						}



						/* DEFINE FLOW REGIME ********************************************************** */
						if ( (includeCapillaryPressure && (_H >= liquidMinCapillaryAperture) && (_H <= liquidMaxCapillaryAperture) && currDuct.ductBetween2Spheres) 
								&& (((alfaQ_I >= 1.0) && (alfaQ_J < 1.0)) || ((alfaQ_J >= 1.0) && (alfaQ_I < 1.0))) )
							flowRegime = capillary;
						else if (faceAlfaQ >= fabs(1.0 - fractPrecision))
							flowRegime = liquid_only;
						else if (faceAlfaQ <= fabs(0.0 + fractPrecision))
							flowRegime = gas_only;
						else
							flowRegime = multiphase;
						
						
						
						/* CHECK SNAPP-OFF MECHANISM *************************************************** */
						if (use_SNAP_OFF_model && includeCapillaryPressure && (flowRegime != capillary) && (_H >= liquidMinCapillaryAperture) && (_H <= liquidMaxCapillaryAperture) && currDuct.ductBetween2Spheres)
						{
							capilarPressTreshold = liquidInterfacialTension * (cos(liquidContactAngle * M_PI / 180.0) - sin(liquidContactAngle * M_PI / 180.0)) / (_H / 2.0);

							if ( (fabs(dP) > capilarPressTreshold) && (dP < 0.0) )
							{
								flowRegime = liquid_only;
								
								
                                // WETTING PHASE TOTALY FILS CURRENT PORE aPore (I)
                                pore_is_totaly_filled = true;

								alfaQ_J = 1.0;
								avgAlfaQ = 1.0;
								avgAlfaP = 0.0;

								faceAlfaQ = alfaQ_J;
								faceAlfaP = 1.0 - faceAlfaQ;
							}
						}


						/* DEFINE CAPILLARY PRESSURE *************************************************** */
						if (flowRegime == capillary)
						{
							if ((alfaQ_I >= 1.0) && (alfaQ_J < 1.0))
							{
								Real	cap_radius = getThroatRadius(porecracksys, currDuct, indxJ);
							

								capPressure = 2.0 * liquidInterfacialTension * cos(liquidContactAngle * M_PI / 180.0) / cap_radius;

								if (maxPoreCapPressure < fabs(capPressure))
									maxPoreCapPressure = fabs(capPressure);
							
								// CAPILLARY FLOW FROM PORE I TO PORE J
								if (dP >= 0)
								{
									totalDP = dP + capPressure;
									flowDir = flowDirType::I_to_J;
								}
								else if ( (dP < 0) && (fabs(dP) > capPressure) )
								{
									totalDP = dP + capPressure;
									flowDir = flowDirType::J_to_I;
								}
								else if ( (dP < 0) && (fabs(dP) <= capPressure) )
								{
									totalDP = dP + capPressure;
									flowDir = flowDirType::no_flow;
								}
								
								_mieff = liquidMi * alfaQ_J + gasMi * (1.0 - alfaQ_J);
							}
							else if ((alfaQ_J >= 1.0) && (alfaQ_I < 1.0))
							{
								Real	cap_radius = getThroatRadius(porecracksys, currDuct, indxI);
							

								capPressure = 2.0 * liquidInterfacialTension * cos(liquidContactAngle * M_PI / 180.0) / cap_radius;

								if (maxPoreCapPressure < fabs(capPressure))
									maxPoreCapPressure = fabs(capPressure);
								
								// CAPILLARY FLOW FROM PORE J TO PORE I
								if (dP <= 0)
								{
									totalDP = dP - capPressure;
									flowDir = flowDirType::J_to_I;
								}
								else if ( (dP > 0) && (fabs(dP) > capPressure) )
								{
									totalDP = dP - capPressure;
									flowDir = flowDirType::no_flow;
								}
								else if ( (dP > 0) && (fabs(dP) <= capPressure) )
								{
									totalDP = dP - capPressure;
									flowDir = flowDirType::I_to_J;
								}
								
								_mieff = liquidMi * alfaQ_I + gasMi * (1.0 - alfaQ_I);
							}
							
							faceAlfaQ = 1.0;
							faceAlfaP = 0.0;
						}
						else
							totalDP = dP;


						_h_q = _H * faceAlfaQ;
						_h_p = _H * faceAlfaP;
						_ro_q = ro_Q_Avg;
						_ro_p = ro_P_Avg;
						/* ***************************************************************************** */



						/* COMPUTE FLUXES ************************************************************** */
						if (totalDP == 0.0)
						{
							volFluxQ = 0.0;
							volFluxP = 0.0;
						}
						else
						{
							switch (flowRegime)
							{
								case liquid_only:
									volFluxQ = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * liquidMi * _L ) );
									volFluxP = 0.0;

									break;
								case gas_only:
									volFluxQ = 0.0;
									volFluxP = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * gasMi * _L ) );

									break;
								case capillary:
									_mieff = liquidMi;
									volFluxQ = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * _mieff * _L ) );
									volFluxP = 0.0;

									break;
								case multiphase:
									_q_q = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * liquidMi * _L ) );
									_q_p = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * gasMi * _L ) );
									_m = liquidMi / gasMi;
									_n = _h_q / _h_p;


									if (totalDP == 0.0)
									{
										volFluxQ = 0.0;
										volFluxP = 0.0;

										_uqs = 0.0;
										_ups = 0.0;
									}
									else
									{
										_q = _q_q / _q_p;
										_h = _h_q / _H;
										_Ups = _q_p / _H;
										_a2 = (_m - pow(_n, 2.0)) / (pow(_n, 2.0) + _n);
										_a1 = _a2 / _m;
										_b1 = -(_m + _n) / ( (pow(_n, 2.0) + _n) * _m);
										_b2 = -(_m + _n) / (pow(_n, 2.0) + _n);

										_P_dimless = (3.0 * _m * _q * pow( (1.0 - _h), 2.0 ) - 4.0 * _m * _h * (1.0 - _h) - pow(_h, 2.0) ) /
											(4.0 * _h * pow( (1.0 - _h), 2.0 ) * ((1.0 + 2.0 * _h) * _m + (1.0 - _m) * _h * (4.0 - _h) - 3.0 * _h));

										_P_dimless = -1.0;

										_ufi = 6.0 * _h * (1.0 - _h) * (-_P_dimless) / (_m * (1.0 - _h) + _h);
										_ui = _ufi * _Ups;

										_uq_avg = _ui * ( (_n - _a1 * pow(_n, 2.0) / 2.0 + _b1 * pow(_n, 3.0) / 3.0) / _n );
										_up_avg = _ui * ( (1.0 + _a2 * 1.0 / 2.0 + _b2 * 1.0 / 3.0) / 1.0 );

										volFluxQ = _uq_avg * _h_q;
										volFluxP = _up_avg * _h_p;

										_uqs = volFluxQ / _h_q;
										_ups = volFluxP / _h_p;
									}

									break;
							}
						}

						increasedVolFlux = ftools.increaseFlux(currDuct, volFluxQ, volFluxP);
						volFluxQ = increasedVolFlux.first;
						volFluxP = increasedVolFlux.second;

						massRateQ = _ro_q * volFluxQ;
						massRateP = _ro_p * volFluxP;

						sumMassRateQ += massRateQ;
						sumMassRateP += massRateP;
						sumVolRateQ += volFluxQ;
						sumVolRateP += volFluxP;
						/* ***************************************************************************** */


						/* SHEAR STRESSES IN CHANNEL *************************************************** */
						if (currDuct.avgShearStress_next == 0.0)
						{
							if (totalDP == 0.0)
								tau_avg = 0.0;
							else
							{
								switch (flowRegime)
								{
									case liquid_only:
										tau_q = 6.0 * liquidMi * volFluxQ / pow(_H, 2.0);
										tau_p = 0.0;
										tau_avg = (tau_q + tau_p) / 2.0;
										break;
									case gas_only:
										tau_q = 0.0;
										tau_p = 6.0 * gasMi * volFluxP / pow(_H, 2.0);
										tau_avg = (tau_q + tau_p) / 2.0;
										break;
									case capillary:
										tau_q = 6.0 * _mieff * volFluxQ / pow(_H, 2.0);
										tau_p = 0.0;
										tau_avg = (tau_q + tau_p) / 2.0;
										break;
									case multiphase:
										tau_p = ( _P_dimless * ( pow((1.0 - _h), 2.0) * (_m - 1.0) + 1.0) / (_m* (1.0 - _h) + _h) ) * (6.0 * gasMi * volFluxP / pow(_H, 2.0));
										tau_q = ( ( (1.0 - _h) * (_m * _P_dimless * (1.0 + _h)) + pow(_h, 2.0) * _P_dimless )
											/ (_q * _m * (_m * (1.0 - _h) +_h)) ) * (6.0 * liquidMi * volFluxQ / pow(_H, 2.0));
										tau_avg = (tau_q + tau_p) / 2.0;
										break;	
								}
							}

							if (currDuct.chUPconnect == aPore.pNumber)
							{
								if (totalDP < 0.0)
									tau_avg = -tau_avg;
							}
							else
							{
								if (totalDP > 0.0)
									tau_avg = -tau_avg;
							}

							porecracksys._poresysList[gridStatus::newGrid].setAvgShearStress_next(aPore.ductsList[i], tau_avg);
						}
						/* ***************************************************************************** */


						/* VELOCITIES OF PHASES ******************************************************** */
						switch (flowRegime)
						{
							case liquid_only:
								vel = volFluxQ / _H;
								vel_Q = fabs(vel);
								vel_P = 0.0;
								gasVel = 0.0;
								liquidVel = vel;
								ReNumber_Q = _ro_q * vel_Q * _H / liquidMi;
								ReNumber_P = 0.0;

								porecracksys._poresysList[gridStatus::newGrid].setFluidPhase_next(aPore.ductsList[i], poreconnects::liquid);

								break;
							case gas_only:
								vel = volFluxP / _H;
								vel_Q = 0.0;
								vel_P = fabs(vel);
								gasVel = vel;
								liquidVel = 0.0;
								ReNumber_Q = 0.0;
								ReNumber_P = _ro_p * vel_P * _H / gasMi;

								porecracksys._poresysList[gridStatus::newGrid].setFluidPhase_next(aPore.ductsList[i], poreconnects::gas);

								break;
							case capillary:
								vel = volFluxQ / _H;
								
								vel_Q = fabs(vel);
								vel_P = 0.0;
								gasVel = 0.0;
								liquidVel = vel;
								ReNumber_Q = _ro_q * vel_Q * _H / _mieff;
								ReNumber_P = 0.0;

								porecracksys._poresysList[gridStatus::newGrid].setFluidPhase_next(aPore.ductsList[i], poreconnects::capillary);

								break;
							case multiphase:
								if ( fabs(_ups) > fabs(_uqs) )
									vel = _ups;
								else
									vel = _uqs;

								vel_Q = fabs(_uqs);
								vel_P = fabs(_ups);
								gasVel = _ups;
								liquidVel = _uqs;
								ReNumber_Q = _ro_q * vel_Q * _H * faceAlfaQ / liquidMi;
								ReNumber_P = _ro_p * vel_P * _H * faceAlfaP / gasMi;

								porecracksys._poresysList[gridStatus::newGrid].setFluidPhase_next(aPore.ductsList[i], poreconnects::mixture);

								break;
						}

						porecracksys._poresysList[gridStatus::newGrid].setGasVelocity_next(aPore.ductsList[i], vel_P);
						porecracksys._poresysList[gridStatus::newGrid].setLiquidVelocity_next(aPore.ductsList[i], vel_Q);
						porecracksys._poresysList[gridStatus::newGrid].setGasNumbRe_next(aPore.ductsList[i], ReNumber_P);
						porecracksys._poresysList[gridStatus::newGrid].setLiquidNumbRe_next(aPore.ductsList[i], ReNumber_Q);
						/* ***************************************************************************** */


						if (currDuct.chDOWNconnect == indxI)
						{
							currVect[0] = currDuct.endPoint[0] - currDuct.startPoint[0];
							currVect[1] = currDuct.endPoint[1] - currDuct.startPoint[1];
							currVect[2] = 0.0;
						}
						else
						{
							currVect[0] = currDuct.startPoint[0] - currDuct.endPoint[0];
							currVect[1] = currDuct.startPoint[1] - currDuct.endPoint[1];
							currVect[2] = 0.0;
						}

						currVect.normalize();
						density = avgAlfaQ * ro_Q_Avg + avgAlfaP * ro_P_Avg;

						gasVelVect = currVect * gasVel;
						liquidVelVect = currVect * liquidVel;
						velocityVect = ( (avgAlfaQ * ro_Q_Avg / density) * liquidVel + (avgAlfaP * ro_P_Avg / density) * gasVel ) * currVect;

						gasVelPoreVect += gasVelVect;
						liquidVelPoreVect += liquidVelVect;
						velocityPoreVect += velocityVect;

						ReNumber_Fluid = density * velocityVect.norm() * _H / (avgAlfaQ * liquidMi + avgAlfaP * gasMi);
						porecracksys._poresysList[gridStatus::newGrid].setFluidNumbRe_next(aPore.ductsList[i], ReNumber_Fluid);
						porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_next(aPore.ductsList[i], fabs(velocityVect.norm()));
						
						
						// *********************************************************
						// COMPUTING EFFECTIVE VELOCITY IN CHANNEL FOR HEAT TRANSFER
						chanCounter += 1;

						if (currDuct.ductBetween2Spheres)
						{
							area = _H;
							effVelocity = (massRateQ + massRateP) / (area * density);
						}
						else
						{
							area = getAreaCorossedByChannel(aPore.poreFace, nPore.poreFace);
							effVelocity = (massRateQ + massRateP) / (area * density);
						}

						sumArea += area;

						sumEffVelocity += effVelocity * area;

						if (skipTransformation)
							porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_next(aPore.ductsList[i], fabs(effVelocity));
						else
						{
							porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_next(aPore.ductsList[i], fabs(effVelocity));
							porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_prev(aPore.ductsList[i], fabs(effVelocity));
						}
						// *********************************************************


						if (_opMode == runModeType::debugMode)
							channelDEBUGinfo(_debugFile, currDuct.chNumber, i, flowRegime, _H, _L, totalDP, faceAlfaQ, massRateQ, massRateP, volFluxQ, volFluxP, tau_avg, capPressure, _P_dimless,
												_Ups, _ufi, _q_q, _q_p, _uqs, _ups, _uq_avg, _up_avg, Vector3r(0.0, 0.0, 0.0), 0.0, 0.0, false);
					}

					
					if ( (chanCounter > 0) && (aPore.pBCtype != pore::free) && (aPore.pBCtype != pore::fluxBC) )
						sumEffVelocity = sumEffVelocity / sumArea;
					

					if (chanCounter > 0)
					{
						avg_Height = avg_Height / chanCounter;
						avg_gas_Height = avg_gas_Height / chanCounter;
						avg_liquid_Height = avg_liquid_Height / chanCounter;
						velocityPoreVect = velocityPoreVect / chanCounter;
						gasVelPoreVect = gasVelPoreVect / chanCounter;
						liquidVelPoreVect = liquidVelPoreVect / chanCounter;
					}
				}


				{
					/* VELOCITY VECTORS IN PORE **************************************************** */
					porecracksys._poresysList[gridStatus::newGrid].setGasVelVector(indxI, gasVelPoreVect);
					porecracksys._poresysList[gridStatus::newGrid].setLiquidVelVector(indxI, liquidVelPoreVect);
					porecracksys._poresysList[gridStatus::newGrid].setVelocityVector(indxI, velocityPoreVect);
					/* ***************************************************************************** */
				}


				/* ARCHIVE CAPILLARY PRESSURE **************************************************** */
				porecracksys._poresysList[gridStatus::newGrid].setCapillaryPressure_next(indxI, maxPoreCapPressure);
				
				if (maxCapillaryPressure < maxPoreCapPressure)
					maxCapillaryPressure = maxPoreCapPressure;
				/* ***************************************************************************** */


				
				if (!isToSmooth)
				{
					/* CORRECTING FLUXES FOR free BOUNDARY CONDITIONS ******************************** */
					if (aPore.pBCtype == pore::free)
					{
						freeBClength = sqrt(pow(aPore.ePointBoundEdge[0] - aPore.sPointBoundEdge[0], 2.0) + pow(aPore.ePointBoundEdge[1] - aPore.sPointBoundEdge[1], 2.0));
						_mieff = liquidMi * _psFillRate + gasMi * (1.0 - _psFillRate);
						freeVolFlux = -boundaryFreePermeability * (1.0 * freeBClength) * (aPore.pPressure_prev - _initialPressure) / (_mieff * (100.0 * maxSpecLength));

						if (fullEOSmodel)
							freeBCro = ftools.getLiquidPhaseDensity_RealGas_full(aPore.pPressure_prev, initFluidTemperature) * aPore.alfaQ_prev + ftools.getGasPhaseDensity_RealGas_full(aPore.pPressure_prev, initFluidTemperature) * aPore.alfaP_prev;
						else
							freeBCro = ftools.getLiquidPhaseDensity_RealGas(aPore.pPressure_prev, initFluidTemperature) * aPore.alfaQ_prev + ftools.getGasPhaseDensity_RealGas_full(aPore.pPressure_prev, initFluidTemperature) * aPore.alfaP_prev;


						sumMassRateQ += freeVolFlux * freeBCro * aPore.alfaQ_prev;
						sumMassRateP += freeVolFlux * freeBCro * aPore.alfaP_prev;

						if (maxFreeBCflux < fabs(freeVolFlux))
							maxFreeBCflux = fabs(freeVolFlux);

						if (chanCounter > 0)
						{
							sumEffVelocity = sumEffVelocity / sumArea + freeVolFlux;
						}
						else
							sumEffVelocity = freeVolFlux * freeBClength;


						/* CORRECT VELOCITY VECTORS IN PORE ******************************************** */
						Vector3r	boundaryFluxVect = ftools.getVectorNormalToBoundary(aPore);

						liquidVelPoreVect = 0.5 * (liquidVelPoreVect + freeVolFlux * boundaryFluxVect);
						velocityPoreVect = 0.5 * (velocityPoreVect + freeVolFlux * boundaryFluxVect);

						porecracksys._poresysList[gridStatus::newGrid].setLiquidVelVector(indxI, liquidVelPoreVect);
						porecracksys._poresysList[gridStatus::newGrid].setVelocityVector(indxI, velocityPoreVect);
						/* ***************************************************************************** */
					}


					/* ADD BC : FLUX *************************************************************** */
					if (aPore.pBCtype == pore::fluxBC)
					{
						fluxBClength = sqrt(pow(aPore.ePointBoundEdge[0] - aPore.sPointBoundEdge[0], 2.0) + pow(aPore.ePointBoundEdge[1] - aPore.sPointBoundEdge[1], 2.0));
						computeNewAlfaQ = false;
						newAlfaQ = 1.0;
						vectorAlfaQ[indxI] = newAlfaQ;

						fluxBC = roI_Q * aPore.pBCvalue * fluxBClength * _dTime;
						sumMassRateQ += fluxBC;
						sumMassRateP = 0.0;

						if (chanCounter > 0)
						{
							sumArea += fluxBClength;
							sumEffVelocity = (sumEffVelocity + aPore.pBCvalue*fluxBClength) / sumArea;
						}
						else
							sumEffVelocity = 0.0;


						/* CORRECT VELOCITY VECTORS IN PORE ******************************************** */
						Vector3r	boundaryFluxVect = ftools.getVectorNormalToBoundary(aPore);

						liquidVelPoreVect = 0.5 * (liquidVelPoreVect + aPore.pBCvalue * boundaryFluxVect);
						velocityPoreVect = 0.5 * (velocityPoreVect + aPore.pBCvalue * boundaryFluxVect);

						porecracksys._poresysList[gridStatus::newGrid].setLiquidVelVector(indxI, liquidVelPoreVect);
						porecracksys._poresysList[gridStatus::newGrid].setVelocityVector(indxI, velocityPoreVect);
						/* ***************************************************************************** */
					}


					/* IF THERE IS NO FLUID FLOW *************************************************** */
					if ( (sumMassRateQ == 0.0) && (sumMassRateP == 0.0) )
					{
						if (!updatePoreVolumes || (aPore.dVol == 0.0))
						{
							computeNewAlfaQ = false;
							computeNewPressure = false;
							newAlfaQ = alfaQ_I;

							vectorX[indxI] = aPore.pPressure_prev;
							vectorAlfaQ[indxI] = newAlfaQ;

							roI_P_next = aPore.ro_P_prev;
							roI_Q_next = aPore.ro_Q_prev;
						}
					}
					else if (use_SNAP_OFF_model && includeCapillaryPressure && pore_is_totaly_filled)
					{
						computeNewAlfaQ = false;
						computeNewPressure = false;
						newAlfaQ = 1.0;

						vectorAlfaQ[indxI] = newAlfaQ;
						vectorX[indxI] = aPore.pPressure_prev;

						roI_P_next = aPore.ro_P_prev;
						roI_Q_next = aPore.ro_Q_prev;
					}
					
					
					/* IF THERE ARE pressureBC BOUNDARY CONFITION *********************************** */
					if ( (aPore.pBCtype == pore::pressureBC) && !aPore.isBCconservative)
					{
						computeNewAlfaQ = false;
						computeNewPressure = false;

						vectorX[indxI] = aPore.pBCvalue;
						
						newAlfaQ = 1.0;
						vectorAlfaQ[indxI] = newAlfaQ;


						densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
						roI_P_next = densities.first;
						roI_Q_next = densities.second;
					}
					else if ( (aPore.pBCtype == pore::pressureBC) && aPore.isBCconservative && aPore.isOnEdge)
					{
						// uproszczony sposób obliczeń - FIXME
						//         _H,             _L,  channel's vector
						std::pair<Real, std::pair<Real, Vector3r>>	ductData = getBoundaryChannelData(aPore, area);
						
						computeNewAlfaQ = true;
						computeNewPressure = true;
						
						fluxBClength = sqrt(pow(aPore.ePointBoundEdge[0] - aPore.sPointBoundEdge[0], 2.0) + pow(aPore.ePointBoundEdge[1] - aPore.sPointBoundEdge[1], 2.0));
						_mieff = liquidMi * aPore.alfaQ_prev + gasMi * aPore.alfaP_prev;
						
						_L = ductData.second.first;
						
						totalDP = aPore.pPressure_prev - aPore.pBCvalue;
						volFluxQ = -( ( pow(avg_Height * aPore.alfaQ_prev, 3.0) * totalDP ) / ( 12.0 * liquidMi * _L ) );
						volFluxP = -( ( pow(avg_Height * aPore.alfaP_prev, 3.0) * totalDP ) / ( 12.0 * gasMi * _L ) );
						

						vel_Q = volFluxQ / (avg_Height * aPore.alfaQ_prev);
						vel_P = volFluxP / (avg_Height * aPore.alfaP_prev);

						liquidVel = -( ( pow(avg_Height, 3.0) * totalDP ) / ( 12.0 * _mieff * _L ) );
						
						sumMassRateQ += roI_Q * volFluxQ;
						sumMassRateP += roI_P * volFluxP;
						
						if (chanCounter > 0)
						{
							sumArea += avg_Height;
							sumEffVelocity = (sumEffVelocity + liquidVel * avg_Height) / sumArea;
						}
						else
							sumEffVelocity = liquidVel;
						
						/* CORRECT VELOCITY VECTORS IN PORE ******************************************** */
						Vector3r	boundaryFluxVect = ftools.getVectorNormalToBoundary(aPore);

						liquidVelPoreVect = 0.5 * (liquidVelPoreVect + liquidVel * boundaryFluxVect);
						velocityPoreVect = 0.5 * (velocityPoreVect + liquidVel * boundaryFluxVect);

						porecracksys._poresysList[gridStatus::newGrid].setLiquidVelVector(indxI, liquidVelPoreVect);
						porecracksys._poresysList[gridStatus::newGrid].setVelocityVector(indxI, velocityPoreVect);
						/* ***************************************************************************** */
					}


					/* NEW PHASE FRACTIONS : VOLUME CHANGE INCLUDED ******************************** */
					if (computeNewAlfaQ)
					{
						if ( (alfaQ_I >= fabs(1.0 - fractPrecision)) && (sumMassRateP == 0.0) )
							newAlfaQ = 1.0;
						else if ( (alfaP_I >= fabs(1.0 - fractPrecision)) && (sumMassRateQ == 0.0) )
							newAlfaQ = 0.0;
						else
						{
							alfaRes = ftools.compAlfaQ_RealGas(flowTools::solvers, aPore, operatingTemperature, roI_Q, roI_P, aPore.pVolume, aPore.pVolume+aPore.dVol, alfaQ_I, alfaP_I, sumMassRateQ, sumMassRateP, _dTime);

							if (!alfaRes.first)
							{
								newAlfaQ = alfaRes.second;

								if (skipTransformation && Runge_Kutta_correction)
								{
									Real	prev_Val = porecracksys._poresysList[gridStatus::oldGrid].getPoreAccess(j).alfaQ_prev;
									Real	curr_Val = aPore.alfaQ_prev;
									Real	next_Val = newAlfaQ;

									newAlfaQ = ftools.correctSolution_RungeKutta(prev_Val, curr_Val, next_Val, prev_dT, _dTime);
								}

							}
							else
							{
								std::cerr << "ERROR:   Computing new alfa Q value failed.\n";
								errRes = flowTools::solveNotConverged;
							}
						}
					}
					/* ***************************************************************************** */



					/* NEW PRESSURE IN PORE ******************************************************** */
					if (computeNewPressure)
					{
						gradP = 0.0;

						if (newAlfaQ >= 1.0)
						{
							roI_Q_next = ( (roI_Q * aPore.pVolume * alfaQ_I + _dTime * sumMassRateQ) / ( (aPore.pVolume + aPore.dVol) * newAlfaQ) );

							vectorX[indxI] = ftools.computePressure_IdealGas(flowTools::fluidType::liquid, roI_Q_next, operatingTemperature);

							gradP = vectorX[indxI] - aPore.pPressure_prev;

							if (fabs(gradP) > (maxGradPressure * aPore.pPressure_prev))
							{
								if (gradP < 0.0)
									vectorX[indxI] = (1.0 - maxGradPressure/2.0) * aPore.pPressure_prev;
								else
									vectorX[indxI] = (1.0 + maxGradPressure/2.0) * aPore.pPressure_prev;

								densities = ftools.getFluidPhasesDensities(vectorX[indxI], operatingTemperature);
								roI_P_next = densities.first;
								roI_Q_next = densities.second;
							}
							else
							{
								densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
								roI_P_next = densities.first;
							}
						}
						else if ( (newAlfaQ > 0.25) && (newAlfaQ < 1.0) )
						{
							roI_Q_next = ( (roI_Q * aPore.pVolume * alfaQ_I + _dTime * sumMassRateQ) / ( (aPore.pVolume + aPore.dVol) * newAlfaQ) );
							roI_P_next = ( (roI_P * aPore.pVolume * alfaP_I + _dTime * sumMassRateP) / ( (aPore.pVolume + aPore.dVol) * (1.0-newAlfaQ)) );

							vectorX[indxI] = ftools.computePressure_RealGas(flowTools::liquid, roI_Q_next, operatingTemperature);

							gradP = vectorX[indxI] - aPore.pPressure_prev;

							if (fabs(gradP) > (maxGradPressure * aPore.pPressure_prev))
							{
								if (gradP < 0.0)
									vectorX[indxI] = (1.0 - maxGradPressure/2.0) * aPore.pPressure_prev;
								else
									vectorX[indxI] = (1.0 + maxGradPressure/2.0) * aPore.pPressure_prev;

								densities = ftools.getFluidPhasesDensities(vectorX[indxI], operatingTemperature);
								roI_P_next = densities.first;
								roI_Q_next = densities.second;
							}
						}
						else
						{
							roI_P_next = ( (roI_P * aPore.pVolume * alfaP_I + _dTime * sumMassRateP) / ( (aPore.pVolume + aPore.dVol) * (1.0-newAlfaQ)) );
							roI_Q_next = ( (roI_Q * aPore.pVolume * alfaQ_I + _dTime * sumMassRateQ) / ( (aPore.pVolume + aPore.dVol) * newAlfaQ) );

							vectorX[indxI] = ftools.computePressure_RealGas(flowTools::gas, roI_Q_next, operatingTemperature);

							gradP = vectorX[indxI] - aPore.pPressure_prev;

							if (fabs(gradP) > (maxGradPressure * aPore.pPressure_prev))
							{
								if (gradP < 0.0)
									vectorX[indxI] = (1.0 - maxGradPressure/2.0) * aPore.pPressure_prev;
								else
									vectorX[indxI] = (1.0 + maxGradPressure/2.0) * aPore.pPressure_prev;

								densities = ftools.getFluidPhasesDensities(vectorX[indxI], operatingTemperature);
								roI_P_next = densities.first;
								roI_Q_next = densities.second;
							}
						}
					}
					/* ***************************************************************************** */


					/* NEW ALFA Q IN PORE ********************************************************** */
					if (computeNewAlfaQ)
						vectorAlfaQ[indxI] = ftools.roundAlfaQ(newAlfaQ);
					/* ***************************************************************************** */


					// *******************************************************************************
					// COMPUTING EFFECTIVE VELOCITY IN PORE FOR HEAT TRANSFER ************************
					tempVelVect = velocityPoreVect;

					tempVelVect.normalize();
					sumEffVelVect = fabs(sumEffVelocity)*tempVelVect;

					porecracksys._poresysList[gridStatus::newGrid].setEffVelocityVector(indxI, sumEffVelVect);

					if (maxPoreVelocity < sumEffVelVect.norm())
						maxPoreVelocity = sumEffVelVect.norm();
					// *******************************************************************************



					/* REYNOLDS NUMBER IN PORE ***************************************************** */
					if (computeNewPressure)
					{
						porecracksys._poresysList[gridStatus::newGrid].setGasRe(indxI, roI_P_next * gasVelPoreVect.norm() * avg_gas_Height / gasMi);
						porecracksys._poresysList[gridStatus::newGrid].setLiquidRe(indxI, roI_Q_next * liquidVelPoreVect.norm() * avg_liquid_Height / liquidMi);


						mi = gasMi * (1.0 - vectorAlfaQ[indxI]) + liquidMi * vectorAlfaQ[indxI];
						ro = roI_P_next * (1.0 - vectorAlfaQ[indxI]) + roI_Q_next * vectorAlfaQ[indxI];

						porecracksys._poresysList[gridStatus::newGrid].setFluidRe(indxI, ro * velocityPoreVect.norm() * avg_Height / mi);
					}
					else
					{
						porecracksys._poresysList[gridStatus::newGrid].setGasRe(indxI, roI_P * gasVelPoreVect.norm() * avg_gas_Height / gasMi);
						porecracksys._poresysList[gridStatus::newGrid].setLiquidRe(indxI, roI_Q * liquidVelPoreVect.norm() * avg_liquid_Height / liquidMi);


						mi = gasMi * (1.0 - vectorAlfaQ[indxI]) + liquidMi * vectorAlfaQ[indxI];
						ro = roI_P * (1.0 - vectorAlfaQ[indxI]) + roI_Q * vectorAlfaQ[indxI];

						porecracksys._poresysList[gridStatus::newGrid].setFluidRe(indxI, ro * velocityPoreVect.norm() * avg_Height / mi);
					}
					/* ***************************************************************************** */



					/* UPDATE DENSITIES ************************************************************** */
					porecracksys._poresysList[gridStatus::newGrid].setPoreGasRo_next(indxI, roI_P_next);
					porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidRo_next(indxI, roI_Q_next);
					/* ******************************************************************************* */



					if (_opMode == runModeType::debugMode)
					{
						gasVect = porecracksys._poresysList[gridStatus::newGrid].getGasVelVector(indxI);
						liquidVect = porecracksys._poresysList[gridStatus::newGrid].getLiquidVelVector(indxI);

						poreDEBUGinfo(_debugFile, aPore, indxI, vectorX, newAlfaQ, alfaQ_I, sumMassRateQ, fluxBC,
									sumMassRateP, roI_Q, roI_Q_next, roI_P, roI_P_next, gasVect, liquidVect, freeVolFlux, Vector3r(0.0, 0.0, 0.0), false);
					}

					break;
			}
		}
	}
	
	
	maxminVelocities(porecracksys);
	
	
	return errRes;
}


/*
 * FULL MULTIPHASE FLOW
 * EXPLICIT SOLVER
 * Function computes pressure, phases fractions in pore at time step n+1 and inserts it to vectorX (pressure) and vectorAlfaQ (liquid phase fraction)
 * using Equation of State for Real Gas, in NON-ISOTHERMAL CONDITIONS
 * 
 * Function returns nothing.
 */
flowTools::solMessageType flowSolvers::flowsolver_EOS_RealGas_Non_Isothermal(int _opMode, std::ofstream& _debugFile, Eigen::VectorXd& vectorX,
								Eigen::VectorXd& vectorAlfaQ, fluidflowsystem& porecracksys,
								Real& maxCapillaryPressure, Real prev_dT, Real _dTime, std::ofstream& _errorFile,
								Real& maxPoreVelocity, Real maxSpecLength, Real& maxFreeBCflux, flowTools& ftools, bool skipTransformation, int coresNumber, int chunkNo)
{
	// SHARED VARIABLE
	flowTools::solMessageType	errRes = flowTools::solveSuccess;
	
	
	
	// PRIVATE VARIABLES
	enum flowDirType
	{
		I_to_J,
		J_to_I,
		no_flow
	};
	// PRIVATE VARIABLES
	flowDirType					flowDir = flowDirType::no_flow;
	int							poresNo = 0;
	pore						aPore;
	std::pair< bool, Real >		alfaRes;
	flowType					flowRegime;
	std::pair<Real, Real>		increasedVolFlux;
	int							indxI, indxJ;
	poreconnects				currDuct;
	int							chanNo = 0;
	Real						_L = 0.0;
	Real						dP = 0.0;
	pore						nPore;
	Real						alfaQ_I = 0.0;
	Real						alfaQ_J = 0.0;
	Real						alfaP_I = 0.0;
	Real						avgAlfaQ = 0.0;
	Real						avgAlfaP = 0.0;
	Real						faceAlfaQ = 0.0;
	Real						faceAlfaP = 0.0;
	Real						newAlfaQ = 0.0;
	Real						roI_P = 0.0;
	Real						roI_Q = 0.0;
	Real						roJ_P = 0.0;
	Real						roJ_Q = 0.0;
	Real						ro_Q_Avg = 0.0;
	Real						ro_P_Avg = 0.0;
	Real						volFluxQ = 0.0;
	Real						volFluxP = 0.0;
	Real						massRateQ = 0.0;
	Real						massRateP = 0.0;
	Real						sumMassRateQ = 0.0;
	Real						sumMassRateP = 0.0;
	Real						sumVolRateQ = 0.0;
	Real						sumVolRateP = 0.0;
	Real						freeVolFlux = 0.0;
	Real						freeBClength = 0.0;
	Real						fluxBClength = 0.0;
	Real						roI_Q_next = 0.0;
	Real						roI_P_next = 0.0;
	Real						vel_Q = 0.0;
	Real						vel_P = 0.0;
	Real						ReNumber_Q = 0.0;
	Real						ReNumber_P = 0.0;
	Real						ReNumber_Fluid = 0.0;
	bool						computeNewAlfaQ = true;
	bool						computeNewPressure = true;
	Real						_H = 0.0;
	Real						_h_q = 0.0;
	Real						_h_p = 0.0;
	Real						_ro_q = 0.0;
	Real						_ro_p = 0.0;
	Real						_q_q = 0.0;
	Real						_q_p = 0.0;
	Real						_m = 0.0;
	Real						_n = 0.0;
	Real						_q = 0.0;
	Real						_h = 0.0;
	Real						_Ups = 0.0;
	Real						_a1 = 0.0;
	Real						_a2 = 0.0;
	Real						_b1 = 0.0;
	Real						_b2 = 0.0;
	Real						_P_dimless = 0.0;
	Real						_ufi = 0.0;
	Real						_ui = 0.0;
	Real						_uqs = 0.0;
	Real						_ups = 0.0;
	Real						_uq_avg = 0.0;
	Real						_up_avg = 0.0;
	Real						vel = 0.0;
	Real						fluxBC = 0.0;
	Real						tau_p = 0.0;
	Real						tau_q = 0.0;
	Real						tau_avg = 0.0;
	Real						_mieff = 0.0;
	Real						totalDP = 0.0;
	Real						capPressure = 0.0;
	Real						freeBCro = 0.0;
	Vector3r					gasVelVect(0,0,0);
	Vector3r					liquidVelVect(0,0,0);
	Vector3r					velocityVect(0,0,0);
	Vector3r					gasVelPoreVect(0,0,0);
	Vector3r					liquidVelPoreVect(0,0,0);
	Vector3r					velocityPoreVect(0,0,0);
	Vector3r					currVect(0,0,0);
	Real						gasVel = 0.0;
	Real						liquidVel = 0.0;
	Real						density = 0.0;
	Real						avg_Height = 0.0;
	Real						avg_gas_Height = 0.0;
	Real						avg_liquid_Height = 0.0;
	Real						sumEnergyRateQ = 0.0;
	Real						sumEnergyRateP = 0.0;
	Real						sumDifusionEnergyRate = 0.0;
	Vector3r					sumEffVelVect(0,0,0);
	Real						sumEffVelocity = 0.0;
	Real						effVelocity = 0.0;
	Real						sumArea = 0.0;
	bool						isToSmooth = false;
	int							chnCounter = 0;
	Real						avgPress = 0.0;
	Real						avgGasRe = 0.0;
	Real						avgLiquidRe = 0.0;
	Real						avgTemperature = 0.0;
	int							count = 0;
	Real						dTemperature = 0.0;
	Real						lambda_eff = 0.0;
	Real						area = 0.0;
	std::pair<Real, Real>		densities;
	Real						gradP = 0.0;
	Vector3r					tempVelVect;
	Real						mi = 0.0;
	Real						ro = 0.0;
	Vector3r					gasVect;
	Vector3r					liquidVect;
	int							i = 0;
	int							j = 0;
	Real						Renum = 0.0;
	Real						eSource = 0.0;
	Real						maxPoreCapPressure = 0.0;
	Real						capilarPressTreshold = 0.0;
	bool						pore_is_totaly_filled = false;
	bool						add_pressureBC_duct = false;
	bool						is_fictitious_duct = false;
	bool						por_on_main_flow_path = false;
	
	

	poresNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	maxCapillaryPressure = 0.0;
	
	
	
#pragma omp parallel for schedule(dynamic,chunkNo) num_threads(coresNumber > 0 ? min(coresNumber, omp_get_max_threads()) : omp_get_max_threads()) \
								private(i, aPore, alfaRes, flowRegime, increasedVolFlux, indxI, indxJ, currDuct, chanNo, _L, dP, nPore, alfaQ_I, alfaQ_J, alfaP_I, \
										avgAlfaQ, avgAlfaP, faceAlfaQ, faceAlfaP, newAlfaQ, roI_P, roI_Q, roJ_P, roJ_Q, ro_Q_Avg, ro_P_Avg, volFluxQ, volFluxP, \
										massRateQ, massRateP, sumMassRateQ, sumMassRateP, sumVolRateQ, sumVolRateP, freeVolFlux, freeBClength, roI_Q_next, roI_P_next, \
										vel_Q, vel_P, ReNumber_Q, ReNumber_P, ReNumber_Fluid, computeNewAlfaQ, computeNewPressure, _H, _h_q, _h_p, _ro_q, _ro_p, _q_q, _q_p, \
										_m, _n, _q, _h, _Ups, _a1, _a2, _b1, _b2, _P_dimless, _ufi, _ui, _uqs, _ups, _uq_avg, _up_avg, fluxBClength, add_pressureBC_duct, \
										vel, fluxBC, tau_p, tau_q, tau_avg, _mieff, totalDP, capPressure, freeBCro, gasVelVect, liquidVelVect, velocityVect, flowDir,\
										gasVelPoreVect, liquidVelPoreVect, velocityPoreVect, currVect, gasVel, liquidVel, density, avg_Height, avg_gas_Height, avg_liquid_Height, \
										sumEnergyRateQ, sumEnergyRateP, sumDifusionEnergyRate, sumEffVelVect, sumEffVelocity, effVelocity, sumArea, isToSmooth, chnCounter, \
										avgPress, avgGasRe, avgLiquidRe, avgTemperature, count, dTemperature, lambda_eff, area, densities, is_fictitious_duct, por_on_main_flow_path, \
										gradP, tempVelVect, mi, ro, gasVect, liquidVect, Renum, eSource,maxPoreCapPressure, capilarPressTreshold, pore_is_totaly_filled) \
								shared(errRes, _opMode, _debugFile, vectorX, vectorAlfaQ, porecracksys, maxCapillaryPressure, prev_dT, _dTime, _errorFile, \
										maxPoreVelocity, maxSpecLength, maxFreeBCflux, ftools, skipTransformation)
	
	
	for (j = 0; j < poresNo; j++)
	{
		flowRegime = liquid_only;
		
		indxI = j;
		aPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(j);
		
		flowDir = flowDirType::no_flow;
		indxJ = 0;
		chanNo = aPore.ductsList.size();
		dP = 0.0;
		alfaQ_I = 0.0;
		alfaQ_J = 0.0;
		alfaP_I = 0.0;
		avgAlfaQ = 0.0;
		avgAlfaP = 0.0;
		faceAlfaQ = 0.0;
		faceAlfaP = 0.0;
		newAlfaQ = 0.0;
		roI_P = 0.0;
		roI_Q = 0.0;
		roJ_P = 0.0;
		roJ_Q = 0.0;
		ro_Q_Avg = 0.0;
		ro_P_Avg = 0.0;
		
		volFluxQ = 0.0;
		volFluxP = 0.0;
		massRateQ = 0.0;
		massRateP = 0.0;
		
		freeVolFlux = 0.0;
		freeBClength = 0.0;
		fluxBClength = 0.0;
		roI_Q_next = 0.0;
		roI_P_next = 0.0;
		vel_Q = 0.0;
		vel_P = 0.0;
		
		ReNumber_Q = 0.0;
		ReNumber_P = 0.0;
		ReNumber_Fluid = 0.0;
		
		_L = 0.0;
		_H = 0.0;
		_h_q = 0.0;
		_h_p = 0.0;
		_ro_q = 0.0;
		_ro_p = 0.0;
		_q_q = 0.0;
		_q_p = 0.0;
		_m = 0.0;
		_n = 0.0;
		_q = 0.0;
		_h = 0.0;
		_Ups = 0.0;
		_a1 = 0.0;
		_a2 = 0.0;
		_b1 = 0.0;
		_b2 = 0.0;
		_P_dimless = 0.0;
		_ufi = 0.0;
		_ui = 0.0;
		_uqs = 0.0;
		_ups = 0.0;
		_uq_avg = 0.0;
		_up_avg = 0.0;
		
		vel = 0.0;
		fluxBC = 0.0;
		tau_p = 0.0;
		tau_q = 0.0;
		tau_avg = 0.0;
		_mieff = 0.0;
		totalDP = 0.0;
		capPressure = 0.0;
		freeBCro = 0.0;
		effVelocity = 0.0;
		area = 0.0;
		gasVel = 0.0;
		liquidVel = 0.0;
		density = 0.0;
		chnCounter = 0;
		count = 0;
		i = 0;
		gradP = 0.0;
		mi = 0.0;
		ro = 0.0;
		Renum = 0.0;
		eSource = 0.0;
		
		gasVelVect = Vector3r(0,0,0);
		liquidVelVect = Vector3r(0,0,0);
		velocityVect = Vector3r(0,0,0);
		gasVelPoreVect = Vector3r(0,0,0);
		liquidVelPoreVect = Vector3r(0,0,0);
		velocityPoreVect = Vector3r(0,0,0);
		currVect = Vector3r(0,0,0);
		sumEffVelVect = Vector3r(0,0,0);
		tempVelVect = Vector3r(0,0,0);
		gasVect = Vector3r(0,0,0);
		liquidVect = Vector3r(0,0,0);
		
		pore_is_totaly_filled = false;
		computeNewAlfaQ = true;
		computeNewPressure = true;
		isToSmooth = false;
		
		sumMassRateQ = 0.0;
		sumMassRateP = 0.0;
		sumVolRateQ = 0.0;
		sumVolRateP = 0.0;
		sumArea = 0.0;
		sumEffVelocity = 0.0;
		sumEnergyRateQ = 0.0;
		sumEnergyRateP = 0.0;
		sumDifusionEnergyRate = 0.0;
		
		avg_Height = 0.0;
		avg_gas_Height = 0.0;
		avg_liquid_Height = 0.0;
		avgPress = 0.0;
		avgGasRe = 0.0;
		avgLiquidRe = 0.0;
		avgTemperature = 0.0;
		
		maxPoreCapPressure = 0.0;
		capilarPressTreshold = 0.0;
		
		add_pressureBC_duct = false;
		is_fictitious_duct = false;
		por_on_main_flow_path = false;
		

		
		
		
		if (aPore.isToSmooth && (aPore.pBCtype != pore::pressureBC))
		{
			boost::tie(count, avgPress, avgAlfaQ, avgGasRe, avgLiquidRe, avgTemperature) = ftools.getAvgVariables(aPore, porecracksys);

			vectorX[indxI] = avgPress;
			vectorAlfaQ[indxI] = ftools.roundAlfaQ(avgAlfaQ);

			alfaQ_I = avgAlfaQ;
			alfaP_I = 1.0 - alfaQ_I;

			
			densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
			roI_P_next = densities.first;
			roI_Q_next = densities.second;
		
			roI_Q = roI_Q_next;
			roI_P = roI_P_next;
			
			isToSmooth = true;
		}
		else
		{
			alfaQ_I = aPore.alfaQ_prev;
			alfaP_I = 1.0 - alfaQ_I;

			roI_Q = aPore.ro_Q_prev;
			roI_P = aPore.ro_P_prev;
		}
		



		if (_opMode == runModeType::debugMode)
			_debugFile << "Explicit proc.: solving pore " << indxI << "\n";

		switch (aPore.pBCtype)
		{
			case pore::periodicBC:
				/* NO MORE SUPPORTED */
				std::cerr << "CRITICAL ERROR:   Periodic boundary conditions are not supported till now.\n";
				errRes = flowTools::solveError;

				break;
			case pore::interface:
				/* NO MORE SUPPORTED */
				std::cerr << "CRITICAL ERROR:   Interface is not supported till now.\n";
				errRes = flowTools::solveError;

				break;
			case pore::free:
			case pore::fluxBC:
			case pore::pressureBC:
			case pore::noBC:

				if (chanNo  > 0)
				{
					if ( aPore.isBCconservative && (chanNo > 0) )
					{
						add_pressureBC_duct = true;
						chanNo += 1;
					}
					
					for (i = 0; i < chanNo; i++)
					{
						if (add_pressureBC_duct && (i == (chanNo-1)))
							is_fictitious_duct = true;
						else
							is_fictitious_duct = false;
							
						if (!is_fictitious_duct)
						{
							currDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(aPore.ductsList[i]);
							
							if (currDuct.isILLduct) continue;
							
							if (currDuct.isItPeakConncetion)
								por_on_main_flow_path = true;
							
							_H = currDuct.chWidth;
							_L = currDuct.chLength;
							
							indxJ = aPore.poreDuctsList[i];
							nPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(indxJ);
							
							alfaQ_J = nPore.alfaQ_prev;
							
							roJ_Q = nPore.ro_Q_prev;
							roJ_P = nPore.ro_P_prev;
							
							dP = aPore.pPressure_prev - nPore.pPressure_prev;
							
							if (currDuct.chDOWNconnect == indxI)
							{
								currVect[0] = currDuct.endPoint[0] - currDuct.startPoint[0];
								currVect[1] = currDuct.endPoint[1] - currDuct.startPoint[1];
								currVect[2] = 0.0;
							}
							else
							{
								currVect[0] = currDuct.startPoint[0] - currDuct.endPoint[0];
								currVect[1] = currDuct.startPoint[1] - currDuct.endPoint[1];
								currVect[2] = 0.0;
							}
							
							if (currDuct.ductBetween2Spheres)
								area = _H;
							else
								area = getAreaCorossedByChannel(aPore.poreFace, nPore.poreFace);
						}
						else
						{
							//         _H,             _L,  channel's vector
							std::pair<Real, std::pair<Real, Vector3r>>	ductData = getBoundaryChannelData(aPore, area);
							
							indxJ = -1;
							
							_L = ductData.second.first;
							_H = ductData.first * channelT2TapertureCoeff;
							
							alfaQ_J = aPore.pBCliquidFract;
							
							avgTemperature = (aPore.thermBCtype == pore::temperatureBC) ? aPore.pBCthermalvalue : aPore.temperature_prev;
							densities = ftools.getFluidPhasesDensities(aPore.pBCvalue, avgTemperature);
							
							roJ_P = densities.first;
							roJ_Q = densities.second;
							
							dP = aPore.pPressure_prev - aPore.pBCvalue;
							
							currVect = ductData.second.second;
						}


						
						avg_Height += _H;
						avg_gas_Height += _H * aPore.alfaP_prev;
						avg_liquid_Height += _H * aPore.alfaQ_prev;

						avgAlfaQ = (alfaQ_I + alfaQ_J) / 2.0;
						avgAlfaP = 1.0 - avgAlfaQ;

						ro_Q_Avg = (roJ_Q + roI_Q) / 2.0;
						ro_P_Avg = (roJ_P + roI_P) / 2.0;

						

						/* FACE VALUES ***************************************************************** */
						if (dP <= 0.0)
						{
							faceAlfaQ = alfaQ_J;
							faceAlfaP = 1.0 - faceAlfaQ;
						}
						else
						{
							faceAlfaQ = alfaQ_I;
							faceAlfaP = 1.0 - faceAlfaQ;
						}



						/* DEFINE FLOW REGIME ********************************************************** */
						if ( !is_fictitious_duct && (includeCapillaryPressure && (_H >= liquidMinCapillaryAperture) && (_H <= liquidMaxCapillaryAperture)) 
								&& (((alfaQ_I >= 1.0) && (alfaQ_J < 1.0)) || ((alfaQ_J >= 1.0) && (alfaQ_I < 1.0))) && currDuct.ductBetween2Spheres)
							flowRegime = capillary;
						else if (faceAlfaQ >= fabs(1.0 - fractPrecision))
							flowRegime = liquid_only;
						else if (faceAlfaQ <= fabs(0.0 + fractPrecision))
							flowRegime = gas_only;
						else
							flowRegime = multiphase;
						
						
						/* CHECK SNAPP-OFF MECHANISM *************************************************** */
						if (!is_fictitious_duct && use_SNAP_OFF_model && includeCapillaryPressure && (flowRegime != capillary) && (_H >= liquidMinCapillaryAperture) && (_H <= liquidMaxCapillaryAperture) && currDuct.ductBetween2Spheres)
						{
							capilarPressTreshold = liquidInterfacialTension * (cos(liquidContactAngle * M_PI / 180.0) - sin(liquidContactAngle * M_PI / 180.0)) / (_H / 2.0);

							if ( (fabs(dP) > capilarPressTreshold) && (dP < 0.0) )
							{
								flowRegime = liquid_only;
								
								
                                // WETTING PHASE TOTALY FILS CURRENT PORE aPore (I)
                                pore_is_totaly_filled = true;

								alfaQ_J = 1.0;
								avgAlfaQ = 1.0;
								avgAlfaP = 0.0;

								faceAlfaQ = alfaQ_J;
								faceAlfaP = 1.0 - faceAlfaQ;
							}
						}


						/* DEFINE CAPILLARY PRESSURE *************************************************** */
						if (flowRegime == capillary)
						{
							if ((alfaQ_I >= 1.0) && (alfaQ_J < 1.0))
							{
								Real	cap_radius = getThroatRadius(porecracksys, currDuct, indxJ);
							

								capPressure = 2.0 * liquidInterfacialTension * cos(liquidContactAngle * M_PI / 180.0) / cap_radius;
								
								if (maxPoreCapPressure < fabs(capPressure))
									maxPoreCapPressure = fabs(capPressure);
								
								// CAPILLARY FLOW FROM PORE I TO PORE J
								if (dP >= 0)
								{
									totalDP = dP + capPressure;
									flowDir = flowDirType::I_to_J;
								}
								else if ( (dP < 0) && (fabs(dP) > capPressure) )
								{
									totalDP = dP + capPressure;
									flowDir = flowDirType::J_to_I;
								}
								else if ( (dP < 0) && (fabs(dP) <= capPressure) )
								{
									totalDP = dP + capPressure;
									flowDir = flowDirType::no_flow;
								}
								
								_mieff = liquidMi * alfaQ_J + gasMi * (1.0 - alfaQ_J);
							}
							else if ((alfaQ_J >= 1.0) && (alfaQ_I < 1.0))
							{
								Real	cap_radius = getThroatRadius(porecracksys, currDuct, indxI);
							

								capPressure = 2.0 * liquidInterfacialTension * cos(liquidContactAngle * M_PI / 180.0) / cap_radius;
								
								if (maxPoreCapPressure < fabs(capPressure))
									maxPoreCapPressure = fabs(capPressure);
								
								// CAPILLARY FLOW FROM PORE J TO PORE I
								if (dP <= 0)
								{
									totalDP = dP - capPressure;
									flowDir = flowDirType::J_to_I;
								}
								else if ( (dP > 0) && (fabs(dP) > capPressure) )
								{
									totalDP = dP - capPressure;
									flowDir = flowDirType::no_flow;
								}
								else if ( (dP > 0) && (fabs(dP) <= capPressure) )
								{
									totalDP = dP - capPressure;
									flowDir = flowDirType::I_to_J;
								}
								
								_mieff = liquidMi * alfaQ_I + gasMi * (1.0 - alfaQ_I);
							}

							faceAlfaQ = 1.0;
							faceAlfaP = 0.0;
						}
						else
							totalDP = dP;


						_h_q = _H * faceAlfaQ;
						_h_p = _H * faceAlfaP;
						_ro_q = ro_Q_Avg;
						_ro_p = ro_P_Avg;
						/* ***************************************************************************** */



						/* COMPUTE FLUXES ************************************************************** */
						if (totalDP == 0.0)
						{
							volFluxQ = 0.0;
							volFluxP = 0.0;
						}
						else
						{
							switch (flowRegime)
							{
								case liquid_only:
									volFluxQ = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * liquidMi * _L ) );
									volFluxP = 0.0;

									break;
								case gas_only:
									volFluxQ = 0.0;
									volFluxP = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * gasMi * _L ) );

									break;
								case capillary:
									volFluxQ = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * _mieff * _L ) );
									volFluxP = 0.0;

									break;
								case multiphase:
									_q_q = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * liquidMi * _L ) );
									_q_p = -( ( pow(_H, 3.0) * totalDP ) / ( 12.0 * gasMi * _L ) );
									_m = liquidMi / gasMi;
									_n = _h_q / _h_p;


									if (totalDP == 0.0)
									{
										volFluxQ = 0.0;
										volFluxP = 0.0;

										_uqs = 0.0;
										_ups = 0.0;
									}
									else
									{
										_q = _q_q / _q_p;
										_h = _h_q / _H;
										_Ups = _q_p / _H;
										_a2 = (_m - pow(_n, 2.0)) / (pow(_n, 2.0) + _n);
										_a1 = _a2 / _m;
										_b1 = -(_m + _n) / ( (pow(_n, 2.0) + _n) * _m);
										_b2 = -(_m + _n) / (pow(_n, 2.0) + _n);

										_P_dimless = (3.0 * _m * _q * pow( (1.0 - _h), 2.0 ) - 4.0 * _m * _h * (1.0 - _h) - pow(_h, 2.0) ) /
											(4.0 * _h * pow( (1.0 - _h), 2.0 ) * ((1.0 + 2.0 * _h) * _m + (1.0 - _m) * _h * (4.0 - _h) - 3.0 * _h));

										_P_dimless = -1.0;

										_ufi = 6.0 * _h * (1.0 - _h) * (-_P_dimless) / (_m * (1.0 - _h) + _h);
										_ui = _ufi * _Ups;

										_uq_avg = _ui * ( (_n - _a1 * pow(_n, 2.0) / 2.0 + _b1 * pow(_n, 3.0) / 3.0) / _n );
										_up_avg = _ui * ( (1.0 + _a2 * 1.0 / 2.0 + _b2 * 1.0 / 3.0) / 1.0 );

										volFluxQ = _uq_avg * _h_q;
										volFluxP = _up_avg * _h_p;

										_uqs = volFluxQ / _h_q;
										_ups = volFluxP / _h_p;
									}

									break;
							}
						}

						if (!is_fictitious_duct)
						{
							increasedVolFlux = ftools.increaseFlux(currDuct, volFluxQ, volFluxP);
							volFluxQ = increasedVolFlux.first;
							volFluxP = increasedVolFlux.second;
						}
						else
						{
							if (por_on_main_flow_path)
							{
								increasedVolFlux = ftools.increaseFlux(volFluxQ, volFluxP);
								volFluxQ = increasedVolFlux.first;
								volFluxP = increasedVolFlux.second;
							}
						}

						massRateQ = _ro_q * volFluxQ;
						massRateP = _ro_p * volFluxP;

						sumMassRateQ += massRateQ;
						sumMassRateP += massRateP;
						sumVolRateQ += volFluxQ;
						sumVolRateP += volFluxP;
						/* ***************************************************************************** */




						/* COMPUTE ADVECTION FLOW RATE ************************************************* */
						if (!is_fictitious_duct && currDuct.ductBetween2Spheres)
						{
							if (massRateQ >= 0.0)
								sumEnergyRateQ += massRateQ * nPore.liquid_cp * (nPore.temperature_prev - fluidRefrenceTemperature);
							else
								sumEnergyRateQ += massRateQ * aPore.liquid_cp * (aPore.temperature_prev - fluidRefrenceTemperature);

							if (massRateP >= 0.0)
								sumEnergyRateP += massRateP * nPore.gas_cp * (nPore.temperature_prev - fluidRefrenceTemperature);
							else
								sumEnergyRateP += massRateP * aPore.gas_cp * (aPore.temperature_prev - fluidRefrenceTemperature);
						}
						/* ***************************************************************************** */




						/* COMPUTE DIFUSION FLOW RATE ************************************************** */
						if (!is_fictitious_duct && currDuct.ductBetween2Spheres)
						{
							dTemperature = aPore.temperature_prev - nPore.temperature_prev;
							lambda_eff = aPore.liquid_lambda * aPore.alfaQ_prev + aPore.gas_lambda * aPore.alfaP_prev;

							sumDifusionEnergyRate -= lambda_eff * (dTemperature / pow(_L, 2.0));
						}
						/* ***************************************************************************** */




						/* SHEAR STRESSES IN CHANNEL *************************************************** */
						if (!is_fictitious_duct && currDuct.avgShearStress_next == 0.0)
						{
							if (totalDP == 0.0)
								tau_avg = 0.0;
							else
							{
								switch (flowRegime)
								{
									case liquid_only:
										tau_q = 6.0 * liquidMi * volFluxQ / pow(_H, 2.0);
										tau_p = 0.0;
										tau_avg = (tau_q + tau_p) / 2.0;
										break;
									case gas_only:
										tau_q = 0.0;
										tau_p = 6.0 * gasMi * volFluxP / pow(_H, 2.0);
										tau_avg = (tau_q + tau_p) / 2.0;
										break;
									case capillary:
										tau_q = 6.0 * _mieff * volFluxQ / pow(_H, 2.0);
										tau_p = 0.0;
										tau_avg = (tau_q + tau_p) / 2.0;
										break;
									case multiphase:
										tau_p = ( _P_dimless * ( pow((1.0 - _h), 2.0) * (_m - 1.0) + 1.0) / (_m* (1.0 - _h) + _h) ) * (6.0 * gasMi * volFluxP / pow(_H, 2.0));
										tau_q = ( ( (1.0 - _h) * (_m * _P_dimless * (1.0 + _h)) + pow(_h, 2.0) * _P_dimless )
											/ (_q * _m * (_m * (1.0 - _h) +_h)) ) * (6.0 * liquidMi * volFluxQ / pow(_H, 2.0));
										tau_avg = (tau_q + tau_p) / 2.0;
										break;	
								}
							}

							if (currDuct.chUPconnect == aPore.pNumber)
							{
								if (totalDP < 0.0)
									tau_avg = -tau_avg;
							}
							else
							{
								if (totalDP > 0.0)
									tau_avg = -tau_avg;
							}

							porecracksys._poresysList[gridStatus::newGrid].setAvgShearStress_next(aPore.ductsList[i], tau_avg);
						}
						/* ***************************************************************************** */


						/* VELOCITIES OF PHASES ******************************************************** */
						switch (flowRegime)
						{
							case liquid_only:
								vel = volFluxQ / _H;
								vel_Q = fabs(vel);
								vel_P = 0.0;
								gasVel = 0.0;
								liquidVel = vel;
								ReNumber_Q = _ro_q * vel_Q * _H / liquidMi;
								ReNumber_P = 0.0;

								if (!is_fictitious_duct)
									porecracksys._poresysList[gridStatus::newGrid].setFluidPhase_next(aPore.ductsList[i], poreconnects::liquid);

								break;
							case gas_only:
								vel = volFluxP / _H;
								vel_Q = 0.0;
								vel_P = fabs(vel);
								gasVel = vel;
								liquidVel = 0.0;
								ReNumber_Q = 0.0;
								ReNumber_P = _ro_p * vel_P * _H / gasMi;

								if (!is_fictitious_duct)
									porecracksys._poresysList[gridStatus::newGrid].setFluidPhase_next(aPore.ductsList[i], poreconnects::gas);

								break;
							case capillary:
								vel = volFluxQ / _H;
								vel_Q = fabs(vel);
								vel_P = 0.0;
								gasVel = 0.0;
								liquidVel = vel;
								ReNumber_Q = _ro_q * vel_Q * _H / _mieff;
								ReNumber_P = 0.0;

								if (!is_fictitious_duct)
									porecracksys._poresysList[gridStatus::newGrid].setFluidPhase_next(aPore.ductsList[i], poreconnects::capillary);

								break;
							case multiphase:
								if ( fabs(_ups) > fabs(_uqs) )
									vel = _ups;
								else
									vel = _uqs;

								vel_Q = fabs(_uqs);
								vel_P = fabs(_ups);
								gasVel = _ups;
								liquidVel = _uqs;
								ReNumber_Q = _ro_q * vel_Q * _H * faceAlfaQ / liquidMi;
								ReNumber_P = _ro_p * vel_P * _H * faceAlfaP / gasMi;

								if (!is_fictitious_duct)
									porecracksys._poresysList[gridStatus::newGrid].setFluidPhase_next(aPore.ductsList[i], poreconnects::mixture);

								break;
						}

						
						
						
						if (!is_fictitious_duct)
						{
							porecracksys._poresysList[gridStatus::newGrid].setGasVelocity_next(aPore.ductsList[i], vel_P);
							porecracksys._poresysList[gridStatus::newGrid].setLiquidVelocity_next(aPore.ductsList[i], vel_Q);
							porecracksys._poresysList[gridStatus::newGrid].setGasNumbRe_next(aPore.ductsList[i], ReNumber_P);
							porecracksys._poresysList[gridStatus::newGrid].setLiquidNumbRe_next(aPore.ductsList[i], ReNumber_Q);
						}
						/* ***************************************************************************** */




						/* VELOCITY VECTORS ************************************************************ */
						density = avgAlfaQ * ro_Q_Avg + avgAlfaP * ro_P_Avg;

						// COMPUTING VELOCITY VECTOR IN PORE AND IN CHANNEL
						currVect.normalize();

						gasVelVect = currVect * gasVel;
						liquidVelVect = currVect * liquidVel;
						velocityVect = ( (avgAlfaQ * ro_Q_Avg / density) * liquidVel + (avgAlfaP * ro_P_Avg / density) * gasVel ) * currVect;

						gasVelPoreVect += gasVelVect;
						liquidVelPoreVect += liquidVelVect;
						velocityPoreVect += velocityVect;
						/* ***************************************************************************** */





						// *********************************************************
						// COMPUTING EFFECTIVE VELOCITY IN CHANNEL FOR HEAT TRANSFER
						chnCounter += 1;

						effVelocity = (massRateQ + massRateP) / (area * density);

						sumArea += area;
						sumEffVelocity += effVelocity * area;

						if (!is_fictitious_duct)
						{
							if (skipTransformation)
								porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_next(aPore.ductsList[i], fabs(effVelocity));
							else
							{
								porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_next(aPore.ductsList[i], fabs(effVelocity));
								porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_prev(aPore.ductsList[i], fabs(effVelocity));
							}
						}
						// *********************************************************



						ReNumber_Fluid = density * velocityVect.norm() * _H / (avgAlfaQ * liquidMi + avgAlfaP * gasMi);
						
						if (!is_fictitious_duct)
							porecracksys._poresysList[gridStatus::newGrid].setFluidNumbRe_next(aPore.ductsList[i], ReNumber_Fluid);


						if (!is_fictitious_duct)
						{
							if (_opMode == runModeType::debugMode)
								channelDEBUGinfo(_debugFile, currDuct.chNumber, i, flowRegime, _H, _L, totalDP, faceAlfaQ, massRateQ, massRateP, volFluxQ, volFluxP, tau_avg, capPressure, _P_dimless,
											_Ups, _ufi, _q_q, _q_p, _uqs, _ups, _uq_avg, _up_avg, velocityVect, effVelocity, area, true);
						}
						else
						{
							if (_opMode == runModeType::debugMode)
								channelDEBUGinfo(_debugFile, -1, i, flowRegime, _H, _L, totalDP, faceAlfaQ, massRateQ, massRateP, volFluxQ, volFluxP, tau_avg, capPressure, _P_dimless,
											_Ups, _ufi, _q_q, _q_p, _uqs, _ups, _uq_avg, _up_avg, velocityVect, effVelocity, area, true);
						}
					}

					if ( (chnCounter > 0) && (aPore.pBCtype != pore::free) && (aPore.pBCtype != pore::fluxBC) )
						sumEffVelocity = sumEffVelocity / sumArea;

					if (chnCounter > 0)
					{
						avg_Height = avg_Height / chnCounter;
						avg_gas_Height = avg_gas_Height / chnCounter;
						avg_liquid_Height = avg_liquid_Height / chnCounter;
						velocityPoreVect = velocityPoreVect / chnCounter;
						gasVelPoreVect = gasVelPoreVect / chnCounter;
						liquidVelPoreVect = liquidVelPoreVect / chnCounter;
					}
				}



				/* VELOCITY VECTORS IN PORE **************************************************** */
				{
					porecracksys._poresysList[gridStatus::newGrid].setGasVelVector(indxI, gasVelPoreVect);
					porecracksys._poresysList[gridStatus::newGrid].setLiquidVelVector(indxI, liquidVelPoreVect);
					porecracksys._poresysList[gridStatus::newGrid].setVelocityVector(indxI, velocityPoreVect);
				}
				/* ***************************************************************************** */



				/* ARCHIVE CAPILLARY PRESSURE **************************************************** */
				porecracksys._poresysList[gridStatus::newGrid].setCapillaryPressure_next(indxI, maxPoreCapPressure);
				
				if (maxCapillaryPressure < maxPoreCapPressure)
					maxCapillaryPressure = maxPoreCapPressure;
				/* ***************************************************************************** */



				/* CORRECTING FLUXES FOR free BOUNDARY CONDITIONS ******************************** */
				if (!isToSmooth)
				{
					if (aPore.pBCtype == pore::free)
					{
						freeBClength = sqrt(pow(aPore.ePointBoundEdge[0] - aPore.sPointBoundEdge[0], 2.0) + pow(aPore.ePointBoundEdge[1] - aPore.sPointBoundEdge[1], 2.0));
						_mieff = liquidMi * _psFillRate + gasMi * (1.0 - _psFillRate);
						freeVolFlux = -boundaryFreePermeability * (1.0 * freeBClength) * (aPore.pPressure_prev - _initialPressure) / (_mieff * (100.0 * maxSpecLength));

						if (fullEOSmodel)
							freeBCro = ftools.getLiquidPhaseDensity_RealGas_full(aPore.pPressure_prev, aPore.temperature_prev) * aPore.alfaQ_prev + ftools.getGasPhaseDensity_RealGas_full(aPore.pPressure_prev, aPore.temperature_prev) * aPore.alfaP_prev;
						else
							freeBCro = ftools.getLiquidPhaseDensity_RealGas(aPore.pPressure_prev, aPore.temperature_prev) * aPore.alfaQ_prev + ftools.getGasPhaseDensity_RealGas_full(aPore.pPressure_prev, aPore.temperature_prev) * aPore.alfaP_prev;


						sumMassRateQ += freeVolFlux * freeBCro * aPore.alfaQ_prev;
						sumMassRateP += freeVolFlux * freeBCro * aPore.alfaP_prev;

						if (maxFreeBCflux < fabs(freeVolFlux))
							maxFreeBCflux = fabs(freeVolFlux);

						if (chnCounter > 0)
						{
							sumArea += freeBClength;
							sumEffVelocity += freeVolFlux;
							sumEffVelocity = sumEffVelocity / sumArea;
						}
						else
							sumEffVelocity = freeVolFlux;
						
						
						/* CORRECT VELOCITY VECTORS IN PORE ******************************************** */
						Vector3r	boundaryFluxVect = ftools.getVectorNormalToBoundary(aPore);
						
						liquidVelPoreVect = 0.5 * (liquidVelPoreVect + freeVolFlux * boundaryFluxVect);
						velocityPoreVect = 0.5 * (velocityPoreVect + freeVolFlux * boundaryFluxVect);
						
						porecracksys._poresysList[gridStatus::newGrid].setLiquidVelVector(indxI, liquidVelPoreVect);
						porecracksys._poresysList[gridStatus::newGrid].setVelocityVector(indxI, velocityPoreVect);
						/* ***************************************************************************** */
					}


					/* ADD BC : FLUX *************************************************************** */
					if (aPore.pBCtype == pore::fluxBC)
					{
						fluxBClength = sqrt(pow(aPore.ePointBoundEdge[0] - aPore.sPointBoundEdge[0], 2.0) + pow(aPore.ePointBoundEdge[1] - aPore.sPointBoundEdge[1], 2.0));
						computeNewAlfaQ = false;
						newAlfaQ = 1.0;
						vectorAlfaQ[indxI] = newAlfaQ;
						
						fluxBC = roI_Q * aPore.pBCvalue * fluxBClength * _dTime;
						sumMassRateQ += fluxBC;
						sumMassRateP = 0.0;

						if (chnCounter > 0)
						{
							sumArea += fluxBClength;
							sumEffVelocity = (sumEffVelocity + aPore.pBCvalue*fluxBClength) / sumArea;
						}
						else
							sumEffVelocity = 0.0;
						
						/* CORRECT VELOCITY VECTORS IN PORE ******************************************** */
						Vector3r	boundaryFluxVect = ftools.getVectorNormalToBoundary(aPore);
						
						liquidVelPoreVect = 0.5 * (liquidVelPoreVect + aPore.pBCvalue * boundaryFluxVect);
						velocityPoreVect = 0.5 * (velocityPoreVect + aPore.pBCvalue * boundaryFluxVect);
						
						porecracksys._poresysList[gridStatus::newGrid].setLiquidVelVector(indxI, liquidVelPoreVect);
						porecracksys._poresysList[gridStatus::newGrid].setVelocityVector(indxI, velocityPoreVect);
						/* ***************************************************************************** */
					}



					/* IF THERE IS NO FLUID FLOW *************************************************** */
					if ( (sumMassRateQ == 0.0) && (sumMassRateP == 0.0) )
					{
						if (!updatePoreVolumes || (aPore.dVol == 0.0))
						{
							computeNewAlfaQ = false;
							computeNewPressure = false;

							newAlfaQ = alfaQ_I;
							vectorAlfaQ[indxI] = newAlfaQ;
							

							if (newAlfaQ > 0.0)
							{
								roI_P_next = aPore.ro_P_prev;
								roI_Q_next = aPore.ro_Q_prev;
							
								if (fullEOSmodel)
									vectorX[indxI] = ftools.computePressure_RealGas_full(flowTools::liquid, roI_Q_next, aPore.temperature_prev);
								else
									vectorX[indxI] = ftools.computePressure_RealGas(flowTools::liquid, roI_Q_next, aPore.temperature_prev);
							}
							else
							{
								roI_P_next = aPore.ro_P_prev;
								vectorX[indxI] = ftools.computePressure_RealGas_full(flowTools::gas, roI_P_next, aPore.temperature_prev);
								
								densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
								roI_Q_next = densities.second;
							}
						}
					}
					else if (!add_pressureBC_duct && use_SNAP_OFF_model && includeCapillaryPressure && pore_is_totaly_filled)
					{
						computeNewAlfaQ = false;
						computeNewPressure = false;
						newAlfaQ = 1.0;

						vectorX[indxI] = aPore.pPressure_prev;
						vectorAlfaQ[indxI] = newAlfaQ;

						roI_P_next = aPore.ro_P_prev;
						roI_Q_next = aPore.ro_Q_prev;
					}


					if ( (aPore.pBCtype == pore::pressureBC) && !add_pressureBC_duct)
					{
						computeNewAlfaQ = false;
						computeNewPressure = false;

						vectorX[indxI] = aPore.pBCvalue;
						
						newAlfaQ = 1.0;
						vectorAlfaQ[indxI] = newAlfaQ;


						densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
						roI_P_next = densities.first;
						roI_Q_next = densities.second;
					}



					/* NEW ALFA Q IN PORE ********************************************************** */
					/* NEW PHASE FRACTIONS : VOLUME CHANGE INCLUDED ******************************** */
					if (computeNewAlfaQ)
					{
						if ( (alfaQ_I >= fabs(1.0 - fractPrecision)) && (sumMassRateP == 0.0) )
							newAlfaQ = 1.0;
						else if ( (alfaP_I >= fabs(1.0 - fractPrecision)) && (sumMassRateQ == 0.0) )
							newAlfaQ = 0.0;
						else
						{
							if (fullEOSmodel)
								alfaRes = ftools.compAlfaQ_RealGas_full(flowTools::solvers, aPore, aPore.temperature_prev, roI_Q, roI_P, aPore.pVolume, aPore.pVolume+aPore.dVol, alfaQ_I, alfaP_I, sumMassRateQ, sumMassRateP, _dTime);
							else
								alfaRes = ftools.compAlfaQ_RealGas(flowTools::solvers, aPore, aPore.temperature_prev, roI_Q, roI_P, aPore.pVolume, aPore.pVolume+aPore.dVol, alfaQ_I, alfaP_I, sumMassRateQ, sumMassRateP, _dTime);

							if (!alfaRes.first)
							{
								newAlfaQ = alfaRes.second;
								
								if (skipTransformation && Runge_Kutta_correction)
								{
									Real	prev_Val = porecracksys._poresysList[gridStatus::oldGrid].getPoreAccess(j).alfaQ_prev;
									Real	curr_Val = aPore.alfaQ_prev;
									Real	next_Val = newAlfaQ;
									
									newAlfaQ = ftools.correctSolution_RungeKutta(prev_Val, curr_Val, next_Val, prev_dT, _dTime);
								}
							}
							else
								errRes = flowTools::solveNotConverged;
						}
					}
					/* ***************************************************************************** */



					/* NEW PRESSURE IN PORE ******************************************************** */
					if (computeNewPressure)
					{
						if (newAlfaQ > 0.0)
						{
							if (fullEOSmodel)
							{
								if (newAlfaQ >= 1.0)
								{
									roI_Q_next = ( (roI_Q * aPore.pVolume * alfaQ_I + _dTime * sumMassRateQ) / ( (aPore.pVolume + aPore.dVol) * newAlfaQ) );

									vectorX[indxI] = ftools.computePressure_RealGas_full(flowTools::liquid, roI_Q_next, aPore.temperature_prev);

									gradP = vectorX[indxI] - aPore.pPressure_prev;

									if (fabs(gradP) > (maxGradPressure * aPore.pPressure_prev))
									{
										if (gradP < 0.0)
											vectorX[indxI] = (1.0 - maxGradPressure/2.0) * aPore.pPressure_prev;
										else
											vectorX[indxI] = (1.0 + maxGradPressure/2.0) * aPore.pPressure_prev;
										
										densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
										roI_P_next = densities.first;
										roI_Q_next = densities.second;
									}
									else
									{
										densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
										roI_P_next = densities.first;
									}
								}
								else if ( (newAlfaQ >= 0.25) && (newAlfaQ < 1.0) )
								{
									roI_Q_next = ( (roI_Q * aPore.pVolume * alfaQ_I + _dTime * sumMassRateQ) / ( (aPore.pVolume + aPore.dVol) * newAlfaQ) );

									vectorX[indxI] = ftools.computePressure_RealGas_full(flowTools::liquid, roI_Q_next, aPore.temperature_prev);

									gradP = vectorX[indxI] - aPore.pPressure_prev;

									if (fabs(gradP) > (maxGradPressure * aPore.pPressure_prev))
									{
										if (gradP < 0.0)
											vectorX[indxI] = (1.0 - maxGradPressure/2.0) * aPore.pPressure_prev;
										else
											vectorX[indxI] = (1.0 + maxGradPressure/2.0) * aPore.pPressure_prev;
										
										densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
										roI_P_next = densities.first;
										roI_Q_next = densities.second;
									}
									else
										roI_P_next = ( (roI_P * aPore.pVolume * alfaP_I + _dTime * sumMassRateP) / ( (aPore.pVolume + aPore.dVol) * (1.0 - newAlfaQ)) );
								}
								else
								{
									roI_P_next = ( (roI_P * aPore.pVolume * alfaP_I + _dTime * sumMassRateP) / ( (aPore.pVolume + aPore.dVol) * (1.0 - newAlfaQ)) );
									
									vectorX[indxI] = ftools.computePressure_RealGas_full(flowTools::gas, roI_P_next, aPore.temperature_prev);

									gradP = vectorX[indxI] - aPore.pPressure_prev;

									if (fabs(gradP) > (maxGradPressure * aPore.pPressure_prev))
									{
										if (gradP < 0.0)
											vectorX[indxI] = (1.0 - maxGradPressure/2.0) * aPore.pPressure_prev;
										else
											vectorX[indxI] = (1.0 + maxGradPressure/2.0) * aPore.pPressure_prev;
										
										densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
										roI_P_next = densities.first;
										roI_Q_next = densities.second;
									}
									
									roI_Q_next = ( (roI_Q * aPore.pVolume * alfaQ_I + _dTime * sumMassRateQ) / ( (aPore.pVolume + aPore.dVol) * newAlfaQ) );
								}
							}
							else
							{
								if (newAlfaQ >= 0.25)
								{
									roI_Q_next = ( (roI_Q * aPore.pVolume * alfaQ_I + _dTime * sumMassRateQ) / ( (aPore.pVolume + aPore.dVol) * newAlfaQ) );
									
									vectorX[indxI] = ftools.computePressure_RealGas(flowTools::liquid, roI_Q_next, aPore.temperature_prev);

									gradP = vectorX[indxI] - aPore.pPressure_prev;

									if (fabs(gradP) > (maxGradPressure * aPore.pPressure_prev))
									{
										if (gradP < 0.0)
											vectorX[indxI] = (1.0 - maxGradPressure/2.0) * aPore.pPressure_prev;
										else
											vectorX[indxI] = (1.0 + maxGradPressure/2.0) * aPore.pPressure_prev;
										
										densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
										roI_P_next = densities.first;
										roI_Q_next = densities.second;
									}
									
									roI_P_next = ( (roI_P * aPore.pVolume * alfaP_I + _dTime * sumMassRateP) / ( (aPore.pVolume + aPore.dVol) * (1.0 - newAlfaQ)) );
								}
								else
								{
									roI_P_next = ( (roI_P * aPore.pVolume * alfaP_I + _dTime * sumMassRateP) / ( (aPore.pVolume + aPore.dVol) * (1.0 - newAlfaQ)) );
									
									vectorX[indxI] = ftools.computePressure_RealGas(flowTools::gas, roI_P_next, aPore.temperature_prev);

									gradP = vectorX[indxI] - aPore.pPressure_prev;

									if (fabs(gradP) > (maxGradPressure * aPore.pPressure_prev))
									{
										if (gradP < 0.0)
											vectorX[indxI] = (1.0 - maxGradPressure/2.0) * aPore.pPressure_prev;
										else
											vectorX[indxI] = (1.0 + maxGradPressure/2.0) * aPore.pPressure_prev;
										
										densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
										roI_P_next = densities.first;
										roI_Q_next = densities.second;
									}
									else
										roI_Q_next = ( (roI_Q * aPore.pVolume * alfaQ_I + _dTime * sumMassRateQ) / ( (aPore.pVolume + aPore.dVol) * newAlfaQ) );
								}
							}
						}
						else
						{
							roI_P_next = ( (roI_P * aPore.pVolume * alfaP_I + _dTime * sumMassRateP) / ( (aPore.pVolume + aPore.dVol) * (1.0-newAlfaQ)) );
							
							vectorX[indxI] = ftools.computePressure_RealGas_full(flowTools::gas, roI_P_next, aPore.temperature_prev);

							gradP = vectorX[indxI] - aPore.pPressure_prev;

							if (fabs(gradP) > (maxGradPressure * aPore.pPressure_prev))
							{
								if (gradP < 0.0)
									vectorX[indxI] = (1.0 - maxGradPressure/2.0) * aPore.pPressure_prev;
								else
									vectorX[indxI] = (1.0 + maxGradPressure/2.0) * aPore.pPressure_prev;
								
								densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
								roI_P_next = densities.first;
								roI_Q_next = densities.second;
							}
							else
							{
								densities = ftools.getFluidPhasesDensities(vectorX[indxI], aPore.temperature_prev);
								roI_Q_next = densities.second;
							}
						}
					}
					/* ***************************************************************************** */
					
					
					
					// *******************************************************************************
					/* NEW ALFA Q IN PORE ********************************************************** */
					if (computeNewAlfaQ)
						vectorAlfaQ[indxI] = ftools.roundAlfaQ(newAlfaQ);
					/* ***************************************************************************** */
					
					


					/* ENERGY TRANSFERRED IN PORE THROUGH CHANNELS S2S ***************************** */
					eSource = (sumEnergyRateQ + sumEnergyRateP) / aPore.pVolume_next;
					porecracksys._poresysList[gridStatus::newGrid].setEnergySource(indxI, eSource);
					porecracksys._poresysList[gridStatus::newGrid].setDeffusionEnergySource(indxI, sumDifusionEnergyRate);
					/* ***************************************************************************** */



					// *******************************************************************************
					// COMPUTING EFFECTIVE VELOCITY IN PORE FOR HEAT TRANSFER ************************
					tempVelVect = velocityPoreVect;

					tempVelVect.normalize();
					sumEffVelVect = fabs(sumEffVelocity)*tempVelVect;

					porecracksys._poresysList[gridStatus::newGrid].setEffVelocityVector(indxI, sumEffVelVect);
					
					if (maxPoreVelocity < sumEffVelVect.norm())
						maxPoreVelocity = sumEffVelVect.norm();
					// *******************************************************************************



					/* REYNOLDS NUMBER IN PORE ***************************************************** */
					if (computeNewPressure)
					{
						// Re for gas phase
						Renum = roI_P_next * gasVelPoreVect.norm() * avg_gas_Height / gasMi;
						porecracksys._poresysList[gridStatus::newGrid].setGasRe(indxI, Renum);

						// Re for liquid phase
						Renum = roI_Q_next * liquidVelPoreVect.norm() * avg_liquid_Height / liquidMi;
						porecracksys._poresysList[gridStatus::newGrid].setLiquidRe(indxI, Renum);


						// Re for fluid
						mi = gasMi * (1.0 - vectorAlfaQ[indxI]) + liquidMi * vectorAlfaQ[indxI];
						ro = roI_P_next * (1.0 - vectorAlfaQ[indxI]) + roI_Q_next * vectorAlfaQ[indxI];
						Renum = ro * velocityPoreVect.norm() * avg_Height / mi;

						porecracksys._poresysList[gridStatus::newGrid].setFluidRe(indxI, Renum);
					}
					else
					{
						// Re for gas phase
						Renum = roI_P * gasVelPoreVect.norm() * avg_gas_Height / gasMi;
						porecracksys._poresysList[gridStatus::newGrid].setGasRe(indxI, Renum);

						// Re for liquid phase
						Renum = roI_Q * liquidVelPoreVect.norm() * avg_liquid_Height / liquidMi;
						porecracksys._poresysList[gridStatus::newGrid].setLiquidRe(indxI, Renum);


						// Re for fluid
						mi = gasMi * (1.0 - vectorAlfaQ[indxI]) + liquidMi * vectorAlfaQ[indxI];
						ro = roI_P * (1.0 - vectorAlfaQ[indxI]) + roI_Q * vectorAlfaQ[indxI];
						Renum = ro * velocityPoreVect.norm() * avg_Height / mi;

						porecracksys._poresysList[gridStatus::newGrid].setFluidRe(indxI, Renum);
					}
					/* ***************************************************************************** */
				}
				
				
				
				/* UPDATE DENSITIES ************************************************************** */
				porecracksys._poresysList[gridStatus::newGrid].setPoreGasRo_next(indxI, roI_P_next);
				porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidRo_next(indxI, roI_Q_next);
				/* ******************************************************************************* */


				if (_opMode == runModeType::debugMode)
				{
					gasVect = porecracksys._poresysList[gridStatus::newGrid].getGasVelVector(indxI);
					liquidVect = porecracksys._poresysList[gridStatus::newGrid].getLiquidVelVector(indxI);

					poreDEBUGinfo(_debugFile, aPore, indxI, vectorX, newAlfaQ, alfaQ_I, sumMassRateQ, fluxBC,
								sumMassRateP, roI_Q, roI_Q_next, roI_P, roI_P_next, gasVect, liquidVect, freeVolFlux, sumEffVelVect, true);
				}
				

				break;
		}
	}
	
	
	maxminVelocities(porecracksys);
	
	
	return errRes;
}


} // end of namespace YADE
