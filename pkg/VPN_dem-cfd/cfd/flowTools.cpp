/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#include <pkg/VPN_dem-cfd/cfd/flowTools.hpp>

#include <vector>
#include <utility>
#include <string>
#include <time.h>

#include <lib/base/Math.hpp>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/LU>
#include <Eigen/QR>
#include <Eigen/SVD>
#include <Eigen/Sparse>
#include <Eigen/SparseLU>
#include <Eigen/IterativeLinearSolvers>
#include <unsupported/Eigen/Polynomials>
#include <CGAL/intersections.h>

#include <iostream>
#include <fstream>
#include <stdio.h>
#include <omp.h>

#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>
#include <pkg/VPN_dem-cfd/cfd/errmess.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/fluidflowsystem.hpp>
#include <pkg/VPN_dem-cfd/heat/heatPore.hpp>

#include <boost/algorithm/string/case_conv.hpp>
#include <CGAL/centroid.h>


namespace yade { // Cannot have #include directive inside.

YADE_PLUGIN((flowTools));
CREATE_LOGGER(flowTools);

using namespace std;
using namespace Eigen;

#define PI 3.14159265358979323846



flowTools::~flowTools()
{
}



/* ***************************************************************************** */
/* COMPUTING DENSITY *********************************************************** */

/*
 * Function computes density of liquid and gas phase:
 * press		- pressure,
 * temperature	- temperature.
 * 
 * Function returns densities.
*/
//        gas   liquid
std::pair<Real, Real> flowTools::getFluidPhasesDensities(Real pressure, Real temperature)
{
	Real	newLiquidRo = 0.0;
	Real	newGasRo = 0.0;
	
	
	// COMPUTE DENSITIES ********************************************
	if (includeEnegyEquation)
	{
		if (fullEOSmodel)
			newLiquidRo = getLiquidPhaseDensity_RealGas_full(pressure, temperature);
		else
			newLiquidRo = getLiquidPhaseDensity_RealGas(pressure, temperature);

		newGasRo = getGasPhaseDensity_RealGas_full(pressure, temperature);
	}
	else
	{
		if (gasEOS_IdealGas_model)
		{
			newGasRo = getGasPhaseDensity(pressure);
			newLiquidRo = getLiquidPhaseDensity(pressure);
		}
		else
		{
			newGasRo = getGasPhaseDensity_RealGas_full(pressure, temperature);
			newLiquidRo = getLiquidPhaseDensity_RealGas(pressure, temperature);
		}
	}
	// **************************************************************
	
	return std::pair<Real, Real>(newGasRo, newLiquidRo);
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes fluid phase (gas) density.
 * pressP - pressure.
 * 
 * Function returns density.
 */
Real flowTools::getGasPhaseDensity(Real r_pressP)
{
	long double pressP = (long double)r_pressP;
	long double	ro = 0.0;
	long double	ro_min = 1e-8;
	
	ro = pressP * (long double)gasMolecularWeight / ((long double)gasCompressFactor * (long double)gasConstant * (long double)operatingTemperature);
	if (ro < ro_min)
	{
		std::cerr << "\nCRITICAL ERROR:   In flow tools, computing density failed for ideal gas EOS (gas).\n";
		std::cerr << "                  Pressure = " << pressP << ",   Density = " << ro << "\n";
		exit(1);
	}

	return (Real)ro;
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function computes fluid phase (gas) density based on Real Gas EOS.
 * pressP		- pressure,
 * temperature	- temperature.
 * 
 * Function returns density.
 */
Real flowTools::getGasPhaseDensity_RealGas_full(Real r_pressure, Real r_temperature)
{
	long double pressure	= (long double)r_pressure;
	long double temperature = (long double)r_temperature;
	long double ro			= 0.0;
	long double ro_limit	= 1e-8;
	long double ro_max		= -1e20;
	long double ro_temp		= 0.0;
	long double bp			= 0.07780 * (long double)gasConstant * (long double)gasCriticalTemperature / (long double)gasCriticalPressure;
	long double ap0			= 0.457247 * pow((long double)gasConstant, 2.0) * pow((long double)gasCriticalTemperature, 2.0) / (long double)gasCriticalPressure;
	long double np			= 0.37464 + 1.54226 * (long double)gasAcentricCoefficient - 0.26992 * pow((long double)gasAcentricCoefficient, 2.0);
	long double ap			= ap0 * pow(1 + np * (1 - sqrt(temperature/(long double)gasCriticalTemperature)), 2.0);
	long double c1			= pressure;
	long double c2			= bp*pressure - (long double)gasConstant*temperature;
	long double c3			= ap - 2*bp*(long double)gasConstant*temperature - 3.0*pow(bp, 2.0)*pressure;
	long double c4			= pow(bp, 3.0)*pressure + pow(bp, 2.0)*(long double)gasConstant*temperature - bp*ap;
	

	Eigen::Matrix<long double,4,1>	polynomial;

	// fill A and b;
	polynomial[0] = c4;
	polynomial[1] = c3;
	polynomial[2] = c2;
	polynomial[3] = c1;

	
	/* Solving  equation */
	Eigen::PolynomialSolver<long double,3> psolve( polynomial );

	for (int i = 0; i < 3; ++i )
	{
		if (psolve.roots()[i].imag() == 0.0)
		{
			ro_temp = psolve.roots()[i].real();
			if (ro_max < ro_temp) ro_max = ro_temp;
		}
	}

	
	ro = (long double)gasMolecularWeight / ro_max;

	if (ro < ro_limit)
	{
		std::cerr << "\nCRITICAL ERROR:   In flow tools, computing density failed for Peng-Robinson EOS (gas).\n";
		std::cerr << "                  Pressure = " << pressure << ",   Temperature = " << temperature << ",   Density = " << ro << "\n";
		exit(1);
	}
	
	return (Real)ro;
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function computes fluid phase (liquid) density based on Real Gas EOS.
 * pressP		- pressure,
 * temperature	- temperature.
 * 
 * Function returns density.
 */
Real flowTools::getLiquidPhaseDensity_RealGas_full(Real r_pressure, Real r_temperature)
{
	long double pressure	= (long double)r_pressure;
	long double temperature = (long double)r_temperature;
	
	long double ro			= 0.0;
	long double ro_limit	= 1e-8;
	long double ro_min		= 1e20;
	long double ro_temp		= 0.0;
	long double bq			= 0.07780 * (long double)gasConstant * (long double)liquidCriticalTemperature / (long double)liquidCriticalPressure;
	long double aq0			= 0.457247 * pow((long double)gasConstant, 2.0) * pow((long double)liquidCriticalTemperature, 2.0) / (long double)liquidCriticalPressure;
	long double nq			= 0.37464 + 1.54226 * (long double)liquidAcentricCoefficient - 0.26992 * pow((long double)liquidAcentricCoefficient, 2.0);
	
	long double vq			= 0.0;
	long double vq_corr		= 0.0;
	long double s			= -3.4 * 1e-3;
	
	
	long double aq			= aq0 * pow(1 + nq * (1 - sqrt(temperature/(long double)liquidCriticalTemperature)), 2.0);
	long double c1			= pressure;
	long double c2			= bq*pressure - (long double)gasConstant*temperature;
	long double c3			= aq - 2*bq*(long double)gasConstant*temperature - 3.0*pow(bq, 2.0)*pressure;
	long double c4			= pow(bq, 3.0)*pressure + pow(bq, 2.0)*(long double)gasConstant*temperature - bq*aq;
	
	Eigen::Matrix<long double,4,1>		polynomial;

	// fill A and b;
	polynomial[0] = c4;
	polynomial[1] = c3;
	polynomial[2] = c2;
	polynomial[3] = c1;

	
	/* Solving  equation */
	Eigen::PolynomialSolver<long double,3> psolve( polynomial );

	for (int i = 0; i < 3; ++i )
	{
		if (psolve.roots()[i].imag() == 0.0)
		{
			ro_temp = psolve.roots()[i].real();
			if ( (ro_temp >= 0.0) && (ro_min > ro_temp) ) ro_min = ro_temp;
		}
	}
	
	vq = ro_min;
	vq_corr = vq + s;
	
	ro = (long double)liquidMolecularWeight / vq_corr;

	if (ro < ro_limit)
	{
		std::cerr << "\nCRITICAL ERROR:   In flow tools, computing density failed for Peng-Robinson EOS (liquid).\n";
		std::cerr << "                  Pressure = " << pressure << ",   Temperature = " << temperature << ",   Density = " << ro << "\n";
		exit(1);
	}
	
	return (Real)ro;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes fluid phase (liquid) density.
 * pressP - pressure.
 * 
 * Function returns density.
 */
Real flowTools::getLiquidPhaseDensity(Real r_pressP)
{
	long double pressP = (long double)r_pressP;
	long double	ro = 0.0;
	long double	ro_min = 1e-8;
	
	ro = ((pressP - P_ref)*liquidRo_ref + liquidKf*liquidRo_ref) / liquidKf;
	if (ro < ro_min)
	{
		std::cerr << "\nCRITICAL ERROR:   In flow tools, computing density failed for barotropic fluid EOS (liquid).\n";
		std::cerr << "                  Pressure = " << pressP << ",   Density = " << ro << "\n";
		exit(1);
	}
	
	return (Real)ro;
}


/*
 * MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function computes fluid phase (liquid) density based on Real Gas EOS.
 * pressP		- pressure,
 * temperature	- temperature.
 * 
 * Function returns density.
 */
Real flowTools::getLiquidPhaseDensity_RealGas(Real r_pressure, Real r_temperature)
{
	long double pressure = (long double)r_pressure;
	long double temperature = (long double)r_temperature;
	long double	ro = 0.0;
	long double	ro_min = 1e-8;
	
	ro = ((pressure - P_ref)*liquidRo_ref + liquidKf*liquidRo_ref) / liquidKf;
	if (ro < ro_min)
	{
		std::cerr << "\nCRITICAL ERROR:   In flow tools, computing density failed for barotropic fluid EOS (liquid).\n";
		std::cerr << "                  Pressure = " << pressure << ",   Temperature = " << temperature << ",   Density = " << ro << "\n";
		exit(1);
	}
	
	return (Real)ro;
}

/* END OF COMPUTING DENSITY **************************************************** */
/* ***************************************************************************** */




/* ***************************************************************************** */
/* COMPUTING PHASE FRACTIONS *************************************************** */

/*
 * MULTI ND SINGLE -PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function rounds phase fraction Q
 * oldAlfaQ	- alfaQ before rounding.
 * 
 * Function returns alfaQ after rounding.
 */
Real flowTools::roundAlfaQ(Real r_oldAlfaQ)
{
	long double oldAlfaQ = (long double)r_oldAlfaQ;
	long double	newAlfaQ = 0.0;
	long double	roundCoeff = 0.0;
	
	

	if (oldAlfaQ > (1.0 - fractPrecision))
		newAlfaQ = 1.0;
	else if (oldAlfaQ < fractPrecision)
		newAlfaQ = 0.0;
	else
	{
		if (fractRoundOrder == 1)
			newAlfaQ = oldAlfaQ;
		else
		{
			roundCoeff = (long double)fractRoundOrder;
			
			newAlfaQ = oldAlfaQ * roundCoeff;
			newAlfaQ = (Real)std::round(newAlfaQ);
			newAlfaQ = newAlfaQ / roundCoeff;
		}
	}
	
	return (Real)newAlfaQ;
}


/*
 * MULTIPHASE FLOW
 * EXPLICIT SOLVER
 * Function solves polynomial equation with bisection method
 * R			- individual gas constant,
 * temperature	- gas temperature,
 * ap			- gas coefficient,
 * op			- new pore volume,
 * bp			- gas coefficient,
 * P_astr		- reference pressure,
 * k			- coefficient,
 * alfaP		- first guess of alfa P.
 * 
 * Function returns new value of alfa P.
 */
long double flowTools::polynomialNewtonSolver_alfaQ(alfaQprocessType processType, long double op, long double F, long double J, long double G, long double ap, long double bp, long double alfaP)
{
	long double			alfa_P = 0.0;
	long double			delta_alfaP = 0.0;
	long double			alfaP_temp = 0.0;
	long double			delta_MIN = 1e20;
	long double			min_alfaP = 0.0;
	
	long double			c1 = -F*pow(op, 3.0);
	long double			c2 = F*pow(op, 3.0) - pow(op, 2.0)*G - pow(op, 2.0)*F*bp - pow(op, 3.0)*J;
	long double			c3 = pow(op, 2.0)*G + pow(op, 2.0)*F*bp - 2*op*bp*G + op*ap + 3*op*F*pow(bp, 2.0) - pow(op, 2.0)*J*bp;
	long double			c4 = 2*op*bp*G - op*ap - 3*op*F*pow(bp, 2.0) + G*pow(bp, 2.0) - ap*bp - F*pow(bp, 3.0) + 3*op*J*pow(bp, 2.0);
	long double			c5 = ap*bp - G*pow(bp, 2.0) + F*pow(bp, 3.0) - J*pow(bp, 3.0);

	Eigen::Matrix<long double,5,1>	polynomial;

	
	
	// fill coefficients;
	polynomial[0] = c5;
	polynomial[1] = c4;
	polynomial[2] = c3;
	polynomial[3] = c2;
	polynomial[4] = c1;

	
	
	/* Solving  equation */
	Eigen::PolynomialSolver<long double,4> psolve( polynomial );

	// Chosing the root
	for (int i = 0; i < 4; ++i )
	{
		if (psolve.roots()[i].imag() == 0.0)
		{
			alfaP_temp = psolve.roots()[i].real();
			delta_alfaP = fabs(alfaP_temp - alfaP);
			
			if ( (alfaP_temp >= 0.0) && (delta_alfaP < delta_MIN) )
			{
				delta_MIN = delta_alfaP;
				min_alfaP = alfaP_temp;
			}
		}
	}


	alfa_P = min_alfaP;

	
	if (alfa_P < 0.0)
		alfa_P = 0.0;
	else if (alfa_P > 1.0)
		alfa_P = 1.0;
	
	
	
	return alfa_P;
}


/*
 * MULTIPHASE FLOW
 * EXPLICIT SOLVER
 * Function solves polynomial equation with bisection method
 * R			- individual gas constant,
 * temperature	- gas temperature,
 * ap			- gas coefficient,
 * op			- new pore volume,
 * bp			- gas coefficient,
 * P_astr		- reference pressure,
 * k			- coefficient,
 * alfaP		- first guess of alfa P,
 * aq			- liquid coefficient,
 * bp			- liquid coefficient,
 * s			- liquid density correction factor.
 * 
 * Function returns new value of alfa P.
 */
long double flowTools::polynomialNewtonSolver_alfaQ_full(alfaQprocessType processType, long double op, long double oq, long double J, long double ap, long double bp, long double alfaP, long double aq, long double bq, long double s)
{
	long double	alfa_Q = 0.0;
	long double	delta_alfaQ = 0.0;
	long double	alfaQ_temp = 0.0;
	long double	delta_MIN = 1e20;
	long double	min_alfaQ = 0.0;
	



	long double	r1 = pow(op, 2.0);
	long double	r2 = -2.0 * pow(op, 2.0) - 2.0 * bp * op;
	long double	r3 = pow(op, 2.0) + 2.0 * bp * op - pow(bp, 2.0);
	long double	r4 = oq;
	long double	r5 = -s - bq;
	long double	r6 = pow(oq, 2.0);
	long double	r7 = -2.0 * oq * s + 2.0 * bq * oq;
	long double	r8 = pow(s, 2.0) - 2.0 * bq * s - pow(bq, 2.0);
	
	long double	j5 = J * (r1 * r4 * r6);
	long double	j4 = J * (r1 * r5 * r6 + r2 * r4 * r6 + r1 * r4 * r7);
	long double	j3 = J * (r2 * r5 * r6 + r3 * r4 * r6 + r1 * r5 * r7 + r2 * r4 * r7 + r1 * r4 * r8);
	long double	j2 = J * (r3 * r5 * r6 + r2 * r5 * r7 + r3 * r4 * r7 + r1 * r5 * r8 + r2 * r4 * r8);
	long double	j1 = J * (r3 * r5 * r7 + r2 * r5 * r8 + r3 * r4 * r8);
	long double	j0 = J *(r3 * r5 * r8);
	
	
	
	long double	p1 = -op;
	long double	p2 = op - bp;
	long double	p3 = oq;
	long double	p4 = -s - bq;
	long double	p5 = pow(oq, 2.0);
	long double	p6 = -2.0 * oq * s + 2.0 * bq * oq;
	long double	p7 = pow(s, 2.0) - 2.0 * bq * s - pow(bq, 2.0);
	
	long double	k4 = ap * (p1 * p3 * p5);
	long double	k3 = ap * (p1 * p4 * p5 + p2 * p3 * p5 + p1 * p3 * p6);
	long double	k2 = ap * (p2 * p4 * p5 + p1 * p4 * p6 + p2 * p3 * p6 + p1 * p3 * p7);
	long double	k1 = ap * (p2 * p4 * p6 + p1 * p4 * p7 + p2 * p3 * p7);
	long double	k0 = ap * (p2 * p4 * p7);
	
	
	
	long double	q1 = pow(op, 2.0);
	long double	q2 = -2.0 * pow(op, 2.0) - 2.0 * bp * op;
	long double	q3 = pow(op, 2.0) + 2.0 * bp * op - pow(bp, 2.0);
	long double	q4 = -op;
	long double	q5 = op - bp;
	long double	q6 = pow(oq, 2.0);
	long double	q7 = -2.0 * oq * s + 2.0 * bq * oq;
	long double	q8 = pow(s, 2.0) - 2.0 * bq * s - pow(bq, 2.0);
	
	long double	l5 = J * (q1 * q4 * q6);
	long double	l4 = J * (q2 * q4 * q6 + q1 * q5 * q6 + q1 * q4 * q7);
	long double	l3 = J * (q3 * q4 * q6 + q2 * q5 * q6 + q2 * q4 * q7 + q1 * q5 * q7 + q1 * q4 * q8);
	long double	l2 = J * (q3 * q5 * q6 + q3 * q4 * q7 + q2 * q5 * q7 + q2 * q4 * q8 + q1 * q5 * q8);
	long double	l1 = J * (q3 * q5 * q7 + q3 * q4 * q8 + q2 * q5 * q8);
	long double	l0 = J * (q3 * q5 * q8);
	
	
	
	long double	v1 = pow(op, 2.0);
	long double	v2 = -2.0 * pow(op, 2.0) - 2.0 * bp * op;
	long double	v3 = pow(op, 2.0) + 2.0 * bp * op - pow(bp, 2.0);
	long double	v4 = oq;
	long double	v5 = -s - bq;
	long double	v6 = -op;
	long double	v7 = op - bp;
	
	long double	m4 = aq * (v1 * v4 * v6);
	long double	m3 = aq * (v2 * v4 * v6 + v1 * v5 * v6 + v1 * v4 * v7);
	long double	m2 = aq * (v3 * v4 * v6 + v2 * v5 * v6 + v2 * v4 * v7 + v1 * v5 * v7);
	long double	m1 = aq * (v3 * v5 * v6 + v3 * v4 * v7 + v2 * v5 * v7);
	long double	m0 = aq * (v3 * v5 * v7);
	
	
	
	long double	c5 = j5 - l5;
	long double	c4 = j4 - k4 - l4 + m4;
	long double	c3 = j3 - k3 - l3 + m3;
	long double	c2 = j2 - k2 - l2 + m2;
	long double	c1 = j1 - k1 - l1 + m1;
	long double	c0 = j0 - k0 - l0 + m0;
	
	
	Eigen::Matrix<long double,6,1>	polynomial;
		
	// fill coefficients;
	polynomial[0] = c0;
	polynomial[1] = c1;
	polynomial[2] = c2;
	polynomial[3] = c3;
	polynomial[4] = c4;
	polynomial[5] = c5;



	/* Solving  equation */
	Eigen::PolynomialSolver<long double,5> psolve( polynomial );

	
	// Chosing the root
	for (int i = 0; i < 5; ++i )
	{
		if (psolve.roots()[i].imag() == 0.0)
		{
			alfaQ_temp = psolve.roots()[i].real();
			delta_alfaQ = fabs(alfaQ_temp - (1.0 - alfaP));
			
			if ( (alfaQ_temp >= 0.0) && (delta_alfaQ < delta_MIN) )
			{
				delta_MIN = delta_alfaQ;
				min_alfaQ = alfaQ_temp;
			}
		}
	}


	alfa_Q = min_alfaQ;

	
	if (alfa_Q < 0.0)
		alfa_Q = 0.0;
	else if (alfa_Q > 1.0)
		alfa_Q = 1.0;
	
	return alfa_Q;
}


/*
 * MULTIPHASE FLOW
 * EXPLICIT SOLVER
 * Function computes max, min velocities
 * roIQ			- density of liquid phase,
 * roIP			- density of gas phase,
 * poreOldVol	- old pore volume,
 * poreNewVol	- new pore volume,
 * alfaQ		- old liquid phase fraction,
 * alfaP		- old gas phase fraction,
 * dt			- time step,
 * massRateQ	- mass flow rate of liquid phase,
 * massRateP	- mass flow rate of liquid phase,
 * 
 * Function returns pair of error status and new liquid phase fraction.
 */
std::pair<bool, Real> flowTools::compAlfaQ(int noPoreI, Real r_roIQ, Real r_roIP, Real r_poreOldVol, Real r_poreNewVol, Real r_alfaQ, Real r_alfaP, Real r_massRateQ, Real r_massRateP, std::ofstream& _errorFile, Real r_dTime)
{
	long double roIQ = (long double)r_roIQ;
	long double roIP = (long double)r_roIP;
	long double poreOldVol = (long double)r_poreOldVol;
	long double poreNewVol = (long double)r_poreNewVol;
	long double alfaQ = (long double)r_alfaQ;
	long double alfaP = (long double)r_alfaP;
	long double massRateQ = (long double)r_massRateQ;
	long double massRateP = (long double)r_massRateP;
	long double _dTime = (long double)r_dTime;
	
	long double					_s1 = 0.0;
	long double					_s2 = 0.0;
	long double					_a = 0.0;
	long double					_b = 0.0;
	long double					_c = 0.0;
	long double					_delta = 0.0;
	long double					_sol1 = 0.0;
	long double					_sol2 = 0.0;
	bool						err = false;
	long double					newAlfaQ = 0.0;
	std::pair< bool, Real >		returnRes;
	

	if ( (alfaQ == 0.0) && (massRateQ == 0.0) )
	{
		returnRes = std::pair< bool, Real >(err, 0.0);
		return returnRes;
	}
	
	_s1 = (liquidKf / liquidRo_ref) * (roIQ * poreOldVol * alfaQ + _dTime * massRateQ) / poreNewVol;
	_s2 = (roIP * poreOldVol * alfaP + _dTime * massRateP) * (gasCompressFactor * gasConstant * operatingTemperature / gasMolecularWeight) / poreNewVol;

	_a = liquidKf - P_ref;
	_b = P_ref - liquidKf - _s1 - _s2;
	_c = _s1;

	_delta = pow( _b, 2.0 ) - 4.0 * _a * _c;

	if ( (_a == 0.0) || (_delta < 0.0) )
	{
		snprintf(errBuffor, 240, "Can't solve equation in explicit solver (_a = 0.0) or (_delta < 0.0): _a = %15.6Lf   _delta = %15.6Lf.", _a, _delta);
		writeToErrorFile(errBuffor, _errorFile);

		if (!isQuietMode)
		{
			std::cerr << "\nWARNING: can't solve equation in explicit solver (_a = 0.0) or (_delta < 0.0). Coefficients are:  _a =" << _a << ",   _delta = " << _delta << "\n";
			std::cerr <<   "         Previous value of q phase fraction has been assumed!\n\n";
		}
		
		returnRes = std::pair< bool, Real >(err, alfaQ);
		return returnRes;
	}
	else
	{
		/* FIRST solution */
		_sol1 = (-_b - sqrt(_delta)) / (2.0*_a);
		/* SECOND solution */
		_sol2 = (-_b + sqrt(_delta)) / (2.0*_a);
		
		if ( (_sol1 < 1.0) && (_sol2 < 1.0) )
		{
			long double diff_1 = fabs(_sol1 - alfaQ);
			long double diff_2 = fabs(_sol2 - alfaQ);
			
			if (diff_1 < diff_2)
				newAlfaQ = _sol1;
			else
				newAlfaQ = _sol2;
		}
		else
			newAlfaQ = _sol1;
	}
	
	
	if (newAlfaQ > 1.0) newAlfaQ = 1.0;
	if (newAlfaQ < 0.0) newAlfaQ = 0.0;
	
	if ( (_sol2 < 1.0) || (_sol1 > 1.0000000001) || (_sol1 < 0.0) || (_sol2 < 0.0) )
	{
		snprintf(errBuffor, 240, "STRANGE VALUES IN SOLUTION:    Old alfa Q = %15.12Lf,   solution 1 = %20.18Lf,   solution 2 = %20.18Lf. New alfa Q = %20.18Lf.", alfaQ, _sol1, _sol2, newAlfaQ);
		writeToErrorFile(errBuffor, _errorFile);
	}


	returnRes = std::pair< bool, Real >(err, (Real)newAlfaQ);
	
	
	return returnRes;
}


/*
 * MULTIPHASE FLOW
 * EXPLICIT SOLVER
 * Function computes max, min velocities
 * roIQ			- density of liquid phase,
 * roIP			- density of gas phase,
 * poreOldVol	- old pore volume,
 * poreNewVol	- new pore volume,
 * alfaQ		- old liquid phase fraction,
 * alfaP		- old gas phase fraction,
 * dt			- time step,
 * massRateQ	- mass flow rate of liquid phase,
 * massRateP	- mass flow rate of liquid phase,
 * 
 * Function returns pair of error status and new liquid phase fraction.
 */
std::pair<bool, Real> flowTools::compTransAlfaQ(int noPoreI, Real r_avgAlfaQ, Real r_poreNewVol, Real r_massRateQ, Real r_massRateP, std::ofstream& _errorFile)
{
	long double avgAlfaQ		= (long double)r_avgAlfaQ;
	long double poreNewVol		= (long double)r_poreNewVol;
	long double massRateQ		= (long double)r_massRateQ;
	long double massRateP		= (long double)r_massRateP;
	
	long double					_s1 = 0.0;
	long double					_s2 = 0.0;
	long double					_a = 0.0;
	long double					_b = 0.0;
	long double					_c = 0.0;
	long double					_delta = 0.0;
	long double					_sol1 = 0.0;
	long double					_sol2 = 0.0;
	bool						err = false;
	long double					newAlfaQ = 0.0;
	std::pair< bool, Real >		returnRes;
	
	
	if ( (avgAlfaQ == 0.0) && (massRateQ == 0.0) )
	{
		returnRes = std::pair< bool, Real >(err, 0.0);
		return returnRes;
	}
	
	_s1 = ((long double)liquidKf / (long double)liquidRo_ref) * (massRateQ / poreNewVol);
	_s2 = (massRateP / poreNewVol) * ((long double)gasCompressFactor * (long double)gasConstant * (long double)operatingTemperature / (long double)gasMolecularWeight);

	_a = (long double)liquidKf - (long double)P_ref;
	_b = (long double)P_ref - (long double)liquidKf - _s1 - _s2;
	_c = _s1;

	_delta = pow( _b, 2.0 ) - 4.0 * _a * _c;

	if ( (_a == 0.0) || (_delta < 0.0) )
	{
		snprintf(errBuffor, 240, "Can't solve equation in explicit solver (_a = 0.0) or (_delta < 0.0): _a = %15.6Lf   _delta = %15.6Lf.", _a, _delta);
		writeToErrorFile(errBuffor, _errorFile);
		
		if (!isQuietMode)
		{
			std::cerr << "\nWARNING: can't solve equation in explicit solver (_a = 0.0) or (_delta < 0.0)\n";
			std::cerr <<   "         Previous value of average q phase fraction has been assumed!\n\n";
		}
		
		returnRes = std::pair< bool, Real >(err, avgAlfaQ);
		return returnRes;
	}
	else
	{
		/* FIRST solution */
		_sol1 = (-_b - sqrt(_delta)) / (2.0*_a);
		/* SECOND solution */
		_sol2 = (-_b + sqrt(_delta)) / (2.0*_a);

		if ( (_sol1 < 1.0) && (_sol2 < 1.0) )
		{
			long double diff_1 = fabs(_sol1 - avgAlfaQ);
			long double diff_2 = fabs(_sol2 - avgAlfaQ);
			
			if (diff_1 < diff_2)
				newAlfaQ = _sol1;
			else
				newAlfaQ = _sol2;
		}
		else
			newAlfaQ = _sol1;
	}
	
	
	if (newAlfaQ > 1.0) newAlfaQ = 1.0;
	if (newAlfaQ < 0.0) newAlfaQ = 0.0;
	
	
	if ( (_sol2 < 1.0) || (_sol1 > 1.0000000001) || (_sol1 < 0.0) || (_sol2 < 0.0) )
	{
		snprintf(errBuffor, 240, "STRANGE VALUES IN SOLUTION:    Old alfa Q = %15.12Lf,   solution 1 = %20.18Lf,   solution 2 = %20.18Lf. New alfa Q = %20.18Lf.", avgAlfaQ, _sol1, _sol2, newAlfaQ);
		writeToErrorFile(errBuffor, _errorFile);
	}
	
	
	returnRes = std::pair< bool, Real >(err, (Real)newAlfaQ);
	
	
	return returnRes;
}


/*
 * MULTIPHASE FLOW
 * EXPLICIT SOLVER
 * Function computes max, min velocities
 * roIQ			- density of liquid phase,
 * roIP			- density of gas phase,
 * poreOldVol	- old pore volume,
 * poreNewVol	- new pore volume,
 * alfaQ		- old liquid phase fraction,
 * alfaP		- old gas phase fraction,
 * dt			- time step,
 * massRateQ	- mass flow rate of liquid phase,
 * massRateP	- mass flow rate of liquid phase,
 * 
 * Function returns pair of error status and new liquid phase fraction.
 */
std::pair<bool, Real> flowTools::compAlfaQ_RealGas(alfaQprocessType processType, pore aPore, Real r_temperature, Real r_roIQ, Real r_roIP, Real r_poreOldVol, Real r_poreNewVol, Real r_alfaQ, Real r_alfaP, Real r_massRateQ, Real r_massRateP, Real r_dTime)
{
	long double temperature = (long double)r_temperature;
	long double roIQ = (long double)r_roIQ;
	long double roIP = (long double)r_roIP;
	long double poreOldVol = (long double)r_poreOldVol;
	long double poreNewVol = (long double)r_poreNewVol;
	long double alfaQ = (long double)r_alfaQ;
	long double alfaP = (long double)r_alfaP;
	long double massRateQ = (long double)r_massRateQ;
	long double massRateP = (long double)r_massRateP;
	long double _dTime = (long double)r_dTime;
	
	std::pair<bool, Real>	returnRes;
	bool					err = false;
	long double				newAlfaQ = 0.0;
	long double				op = 0.0;
	long double				oq = 0.0;
	long double				bp = 0.07780 * gasConstant * gasCriticalTemperature / gasCriticalPressure;
	long double				ap0	= 0.457247 * pow(gasConstant, 2.0) * pow(gasCriticalTemperature, 2.0) / gasCriticalPressure;
	long double				np = 0.37464 + 1.54226 * gasAcentricCoefficient - 0.26992 * pow(gasAcentricCoefficient, 2.0);
	long double				ap = ap0 * pow(1 + np * (1 - sqrt(temperature/gasCriticalTemperature)), 2.0);
	long double				J = 0.0;
	long double				F = 0.0;
	long double				G = 0.0;
	

	
	if (processType == flowTools::solvers)
	{
		if ( (alfaQ == 0.0) && (massRateQ == 0.0) )
		{
			err = false;
			returnRes = std::pair< bool, Real >(err, alfaQ);
			return returnRes;
		}
		
		op = (poreOldVol + (poreNewVol-poreOldVol)) * gasMolecularWeight / ( alfaP * roIP * poreOldVol + _dTime * massRateP );
		oq = ( alfaQ * roIQ * poreOldVol + _dTime * massRateQ ) / (poreOldVol + (poreNewVol-poreOldVol));
	}
	else if (processType == flowTools::transformation)
	{
		if ( (alfaQ == 0.0) && (massRateQ == 0.0) )
		{
			returnRes = std::pair< bool, Real >(err, alfaQ);
			return returnRes;
		}
		
		if (massRateP == 0.0)
			op = gasMolecularWeight / roIP;
		else
			op = gasMolecularWeight * poreNewVol / massRateP;
		
		if (massRateQ == 0.0)
			oq = roIQ;
		else
			oq = massRateQ / poreNewVol;
	}
	else
	{
		err = true;
		returnRes = std::pair< bool, Real >(err, 0.0);
		return returnRes;
	}
	
	J = liquidKf * oq / liquidRo_ref;
	F = liquidKf - P_ref;
	G = gasConstant * temperature;
	
	newAlfaQ = 1.0 - polynomialNewtonSolver_alfaQ(processType, op, F, J, G, ap, bp, alfaP);

	if (newAlfaQ > 1.0) newAlfaQ = 1.0;
	if (newAlfaQ < 0.0) newAlfaQ = 0.0;


	returnRes = std::pair< bool, Real >(err, (Real)newAlfaQ);
	
	
	return returnRes;
}



/*
 * MULTIPHASE FLOW
 * EXPLICIT SOLVER
 * Function computes max, min velocities
 * roIQ			- density of liquid phase,
 * roIP			- density of gas phase,
 * poreOldVol	- old pore volume,
 * poreNewVol	- new pore volume,
 * alfaQ		- old liquid phase fraction,
 * alfaP		- old gas phase fraction,
 * dt			- time step,
 * massRateQ	- mass flow rate of liquid phase,
 * massRateP	- mass flow rate of liquid phase,
 * 
 * Function returns pair of error status and new liquid phase fraction.
 */
std::pair<bool, Real> flowTools::compAlfaQ_RealGas_full(alfaQprocessType processType, pore aPore, Real r_temperature, Real r_roIQ, Real r_roIP, Real r_poreOldVol, Real r_poreNewVol, Real r_alfaQ, Real r_alfaP, Real r_massRateQ, Real r_massRateP, Real r_dTime)
{
	long double temperature = (long double)r_temperature;
	long double roIQ = (long double)r_roIQ;
	long double roIP = (long double)r_roIP;
	long double poreOldVol = (long double)r_poreOldVol;
	long double poreNewVol = (long double)r_poreNewVol;
	long double alfaQ = (long double)r_alfaQ;
	long double alfaP = (long double)r_alfaP;
	long double massRateQ = (long double)r_massRateQ;
	long double massRateP = (long double)r_massRateP;
	long double _dTime = (long double)r_dTime;
	
	std::pair<bool, Real>	returnRes;
	bool		err					= false;
	long double newAlfaQ			= 0.0;
	long double op					= 0.0;
	long double oq					= 0.0;
	
	// GAS PHASE FRACTION
	long double bp					= 0.07780 * gasConstant * gasCriticalTemperature / gasCriticalPressure;
	long double ap0					= 0.457247 * pow(gasConstant, 2.0) * pow(gasCriticalTemperature, 2.0) / gasCriticalPressure;
	long double np					= 0.37464 + 1.54226 * gasAcentricCoefficient - 0.26992 * pow(gasAcentricCoefficient, 2.0);
	long double ap					= ap0 * pow(1 + np * (1 - sqrt(temperature/gasCriticalTemperature)), 2.0);
	
	// LIQUID PHASE FRACTION
	long double bq					= (0.07780 * gasConstant * liquidCriticalTemperature) / liquidCriticalPressure;
	long double aq0					= 0.457247 * pow(gasConstant, 2.0) * (pow(liquidCriticalTemperature, 2.0) / liquidCriticalPressure);
	long double nq					= 0.37464 + 1.54226 * liquidAcentricCoefficient - 0.26992 * pow(liquidAcentricCoefficient, 2.0);
	long double aq					= aq0 * pow(1.0 + nq * (1.0 - sqrt(temperature/liquidCriticalTemperature)), 2.0);
	
	// PENG-ROBINSON CORRECTION
	long double s					= -3.4 * 1e-3;
	
	long double J					= gasConstant * temperature;

	
	if (processType == flowTools::solvers)
	{
		if ( (alfaQ == 0.0) && (massRateQ == 0.0) )
		{
			op = (poreOldVol + aPore.dVol) * gasMolecularWeight / ( alfaP * roIP * poreOldVol + _dTime * massRateP );
			oq = 0.0;
		}
		else if ( (alfaP == 0.0) && (massRateP == 0.0) )
		{
			op = 0.0;
			oq = (poreOldVol + aPore.dVol) * liquidMolecularWeight / ( alfaQ * roIQ * poreOldVol + _dTime * massRateQ );
		}
		else
		{
			op = (poreOldVol + aPore.dVol) * gasMolecularWeight / ( alfaP * roIP * poreOldVol + _dTime * massRateP );
			oq = (poreOldVol + aPore.dVol) * liquidMolecularWeight / ( alfaQ * roIQ * poreOldVol + _dTime * massRateQ );
		}
	}
	else if (processType == flowTools::transformation)
	{
		if (massRateP == 0.0)
			op = gasMolecularWeight / roIP;
		else
			op = gasMolecularWeight * poreNewVol / massRateP;
		
		if (massRateQ == 0.0)
			oq = liquidMolecularWeight / roIQ;
		else
			oq = liquidMolecularWeight * poreNewVol / massRateQ;
	}
	else
	{
		err = true;
		returnRes = std::pair< bool, long double >(err, 0.0);
		return returnRes;
	}
	
	
	newAlfaQ = polynomialNewtonSolver_alfaQ_full(processType, op, oq, J, ap, bp, alfaP, aq, bq, s);

	
	returnRes = std::pair< bool, Real >(err, (Real)newAlfaQ);

	return returnRes;
}

/* END OF COMPUTING PHASE FRACTIONS ******************************************** */
/* ***************************************************************************** */





/* ***************************************************************************** */
/* COMPUTING PRESSURE ********************************************************** */

Real flowTools::computePressure(fluidType fluid, Real ro, Real temperature)
{
	Real	pressure = 0.0;
	
	
	if (includeEnegyEquation)
	{
		if (fullEOSmodel)
			pressure = computePressure_RealGas_full(fluid, ro, temperature);
		else
			pressure = computePressure_RealGas(fluid, ro, temperature);
	}
	else
	{
		if (gasEOS_IdealGas_model)
			pressure = computePressure_IdealGas(fluid, ro, temperature);
		else
			pressure = computePressure_RealGas(fluid, ro, temperature);
	}
		
		
		
	return pressure;
}


Real flowTools::computePressure_IdealGas(fluidType fluid, Real r_ro, Real r_temperature)
{
	long double	pressure = 0.0;
	long double ro = (long double)r_ro;
	long double temperature = (long double)r_temperature;
	
	if (fluid == flowTools::gas)
		pressure = ro * gasCompressFactor * gasConstant * temperature / gasMolecularWeight;
	else if (fluid == flowTools::liquid)
		pressure = (liquidKf * ro) / liquidRo_ref - liquidKf + P_ref;
	
	return (Real)pressure;
}


Real flowTools::computePressure_RealGas(fluidType fluid, Real r_ro, Real r_temperature)
{
	long double	pressure = 0.0;
	long double ro = (long double)r_ro;
	long double temperature = (long double)r_temperature;
	
	if (fluid == flowTools::gas)
	{
		long double bp		= 0.07780 * gasConstant * gasCriticalTemperature / gasCriticalPressure;
		long double ap0		= 0.457247 * pow(gasConstant, 2.0) * pow(gasCriticalTemperature, 2.0) / gasCriticalPressure;
		long double np		= 0.37464 + 1.54226 * gasAcentricCoefficient - 0.26992 * pow(gasAcentricCoefficient, 2.0);
		long double ap		= ap0 * pow(1 + np * (1 - sqrt(temperature/gasCriticalTemperature)), 2.0);
		long double Vp		= gasMolecularWeight / ro;
		
		pressure = gasConstant * temperature / (Vp - bp) - ap / (pow(Vp, 2.0) + 2*bp*Vp - pow(bp, 2.0));
	}
	else if (fluid == flowTools::liquid)
	{
		pressure = liquidKf * (ro / liquidRo_ref - 1.0) + P_ref;
	}
	
	return (Real)pressure;
}


Real flowTools::computePressure_RealGas_full(fluidType fluid, Real r_ro, Real r_temperature)
{
	long double	pressure = 0.0;
	long double ro = (long double)r_ro;
	long double temperature = (long double)r_temperature;
	
	if (fluid == flowTools::gas)
	{
		long double bp		= 0.07780 * gasConstant * gasCriticalTemperature / gasCriticalPressure;
		long double ap0		= 0.457247 * pow(gasConstant, 2.0) * pow(gasCriticalTemperature, 2.0) / gasCriticalPressure;
		long double np		= 0.37464 + 1.54226 * gasAcentricCoefficient - 0.26992 * pow(gasAcentricCoefficient, 2.0);
		long double ap		= ap0 * pow(1 + np * (1.0 - sqrt(temperature/gasCriticalTemperature)), 2.0);
		long double Vp		= gasMolecularWeight / ro;
		
		
		
		pressure = gasConstant * temperature / (Vp - bp) - ap / (pow(Vp, 2.0) + 2*bp*Vp - pow(bp, 2.0));
	}
	else if (fluid == flowTools::liquid)
	{
		long double bq		= (0.07780 * gasConstant * liquidCriticalTemperature) / liquidCriticalPressure;
		long double aq0		= 0.457247 * pow(gasConstant, 2.0) * (pow(liquidCriticalTemperature, 2.0) / liquidCriticalPressure);	
		long double nq		= 0.37464 + 1.54226 * liquidAcentricCoefficient - 0.26992 * pow(liquidAcentricCoefficient, 2.0);
		long double aq		= aq0 * pow(1.0 + nq * (1.0 - sqrt(temperature/liquidCriticalTemperature)), 2.0);
		
		long double vq_corr	= liquidMolecularWeight / ro;
		long double s		= -3.4 * 1e-3;
		long double Vq		= vq_corr - s;
		
		
		pressure = gasConstant * temperature / (Vq - bq) - aq / (pow(Vq, 2.0) + 2*bq*Vq - pow(bq, 2.0));
	}
	
	return (Real)pressure;
}


/* END OF COMPUTING PRESSURE *************************************************** */
/* ***************************************************************************** */






/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function checks the ducts list (poreconnects) to identify ill ducts and ducts which connects 2 pores on boundary.
 * Ill duct is a duct poniting to 2 pores with the same number (the same pore).
 * ILL ducts are marked with IllDuctStatus = true.
 * 
 * Function returns error status
 */
bool flowTools::checkILLducts(gridStatus grid, fluidflowsystem& porecracksys)
{
	bool			err = false;
	poreconnects	currDuct;
	pore			poreI, poreJ;
	

	/* IDENTIFICATION */
	for (int i = 0; i < porecracksys._poresysList[grid].getConnectionsNo(); i++)
	{
		currDuct = porecracksys._poresysList[grid].getConnectionAccess(i);

		/* CHECK ILLNESS */
		if ( (currDuct.chBCtype == poreconnects::noBC) && (currDuct.chDOWNconnect == currDuct.chUPconnect) )
		{
			porecracksys._poresysList[grid].setIllDuctStatus(i, true);
			
			if (!isQuietMode)
				std::cerr << "WARNING: Refinnig ILL duct [" << i << "/" << currDuct.chNumber << "] connecting pore [" << currDuct.chDOWNconnect << "] with pore [" <<  currDuct.chUPconnect << "]\n";
		}
	}

	return err;
}


void flowTools::update_volumes_in_pores(fluidflowsystem& porecracksys)
{
	for (int i = 0; i < (int)porecracksys._poresysList[gridStatus::newGrid].getPoresNo(); i++)
	{
		pore currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		
		porecracksys._poresysList[gridStatus::newGrid].update_dVol(i, currPore.pVolume + currPore.dVol, currPore.dVol, currPore.vertexes);
	}
}


void flowTools::detectIllPores(fluidflowsystem& porecracksys, Real illTrianglesTreshold, Real illTrianglesVolumeTreshold, Real avgPoreVol, int _opMode, std::ofstream& _debugFile, int coreNumbers, int chunkNo)
{
	int					illCounter = 0;
	int					i = 0;
	pore				currPore;
	Point_2D			p1;
	Point_2D			p2;
	Point_2D			p3;
	Eigen::Vector3d		vect12;
	Eigen::Vector3d		vect23;
	Eigen::Vector3d		vect31;
	Real				angle1 = 0.0;
	Real				angle2 = 0.0;
	Real				angle3 = 0.0;
	Real				Qmax = 0.0;
	Real				Qmin = 0.0;
	Real				Qe = 60.0;
	Real				skewness = 0.0;
	int					size = (int)porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	
	
	if (_opMode == runModeType::debugMode)
		_debugFile << "\nPORE QUALITY:\n";
	
	
	
#pragma omp parallel for schedule(dynamic,chunkNo) num_threads(coresNumber > 0 ? min(coresNumber, omp_get_max_threads()) : omp_get_max_threads()) \
								private(currPore, p1, p2, p3, vect12, vect23, vect31, angle1, angle2, angle3, Qmax, Qmin, Qe, skewness) \
								reduction(+:illCounter) \
								shared( porecracksys, illTrianglesTreshold, illTrianglesVolumeTreshold, avgPoreVol, _opMode, _debugFile)
	
	
		
	for (i = 0; i < size; i++)
	{
		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		
		p1 = Point_2D(currPore.vertexes[0][0], currPore.vertexes[0][1]);
		p2 = Point_2D(currPore.vertexes[1][0], currPore.vertexes[1][1]);
		p3 = Point_2D(currPore.vertexes[2][0], currPore.vertexes[2][1]);
		vect12 = Eigen::Vector3d(p2.x() - p1.x(), p2.y() - p1.y(), 0.0);
		vect23 = Eigen::Vector3d(p3.x() - p2.x(), p3.y() - p2.y(), 0.0);
		vect31 = Eigen::Vector3d(p1.x() - p3.x(), p1.y() - p3.y(), 0.0);
		angle1 = 0.0;
		angle2 = 0.0;
		angle3 = 0.0;
		Qmax = 0.0;
		Qmin = 0.0;
		Qe = 60.0;
		skewness = 0.0;

		vect12.normalize();
		vect23.normalize();
		vect31.normalize();
		
		angle1 = (180/M_PI) * std::acos(vect12.dot(vect31*(-1)));
		angle2 = (180/M_PI) * std::acos(vect23.dot(vect12*(-1)));
		angle3 = (180/M_PI) * std::acos(vect31.dot(vect23*(-1)));
		
		Qmax = std::max(angle1, std::max(angle2, angle3));
		Qmin = std::min(angle1, std::min(angle2, angle3));;
		
		skewness = std::max( (Qmax-Qe)/(180.0-Qe), (Qe-Qmin)/Qe);
		
		
		
		if (skewness > illTrianglesTreshold)
		{
			porecracksys._poresysList[gridStatus::newGrid].setPoreSmoothingStatus(i, true);
			illCounter++;
		}
		
		if ( (currPore.pVolume / avgPoreVol) < illTrianglesVolumeTreshold )
		{
			porecracksys._poresysList[gridStatus::newGrid].setPoreSmoothingStatus(i, true);
			illCounter++;
		}
			
		
		if (_opMode == runModeType::debugMode)
			_debugFile << "     Pore [" << i << "] :   Skewness = " << skewness << "\n";
	}
	
	if (_opMode == runModeType::debugMode)
		_debugFile << "\n";
	
	if (!isQuietMode)
		std::cerr << "\nINFO: Total number of pores =  " << porecracksys._poresysList[gridStatus::newGrid].getPoresNo() << ",    Number of ILL pores detected = " << illCounter << "\n";
}


void flowTools::detectIllCells(fluidflowsystem& porecracksys, Real illTrianglesTreshold, Real illTrianglesVolumeTreshold, int _opMode, std::ofstream& _debugFile, int coreNumbers, int chunkNo)
{
	Real				avgCellVolume = 0.0;
	int					illCounter = 0;
	int					i =0;
	cell				currCell;
	Point_2D			p1;
	Point_2D			p2;
	Point_2D			p3;
	Eigen::Vector3d		vect12;
	Eigen::Vector3d		vect23;
	Eigen::Vector3d		vect31;
	Real				angle1 = 0.0;
	Real				angle2 = 0.0;
	Real				angle3 = 0.0;
	Real				Qmax = 0.0;
	Real				Qmin = 0.0;
	Real				Qe = 60.0;
	Real				skewness = 0.0;
	int					size = (int)porecracksys._spheresysList[gridStatus::newGrid].cellsList.size();
	
	
	for (int i = 0; i < (int)porecracksys._spheresysList[gridStatus::newGrid].cellsList.size(); i++)
		avgCellVolume += porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].cellVolume;
	
	avgCellVolume = avgCellVolume / porecracksys._spheresysList[gridStatus::newGrid].cellsList.size();
	
	
	if (_opMode == runModeType::debugMode)
		_debugFile << "\nCELL QUALITY:\n";
	
	
	
#pragma omp parallel for schedule(dynamic,chunkNo) num_threads(coresNumber > 0 ? min(coresNumber, omp_get_max_threads()) : omp_get_max_threads()) \
								private(currCell, p1, p2, p3, vect12, vect23, vect31, angle1, angle2, angle3, Qmax, Qmin, Qe, skewness) \
								reduction(+:illCounter) \
								shared(porecracksys, illTrianglesTreshold, illTrianglesVolumeTreshold, avgCellVolume, _opMode, _debugFile)
	
	
		
	for (i = 0; i < size; i++)
	{
		currCell = porecracksys._spheresysList[gridStatus::newGrid].cellsList[i];
		p1 = Point_2D(currCell.vertCoords[0][0], currCell.vertCoords[0][1]);
		p2 = Point_2D(currCell.vertCoords[1][0], currCell.vertCoords[1][1]);
		p3 = Point_2D(currCell.vertCoords[2][0], currCell.vertCoords[2][1]);
		vect12 = Eigen::Vector3d(p2.x() - p1.x(), p2.y() - p1.y(), 0.0);
		vect23 = Eigen::Vector3d(p3.x() - p2.x(), p3.y() - p2.y(), 0.0);
		vect31 = Eigen::Vector3d(p1.x() - p3.x(), p1.y() - p3.y(), 0.0);
		angle1 = 0.0;
		angle2 = 0.0;
		angle3 = 0.0;
		Qmax = 0.0;
		Qmin = 0.0;
		Qe = 60.0;
		skewness = 0.0;

		vect12.normalize();
		vect23.normalize();
		vect31.normalize();
		
		angle1 = (180/M_PI) * std::acos(vect12.dot(vect31*(-1)));
		angle2 = (180/M_PI) * std::acos(vect23.dot(vect12*(-1)));
		angle3 = (180/M_PI) * std::acos(vect31.dot(vect23*(-1)));
		
		Qmax = std::max(angle1, std::max(angle2, angle3));
		Qmin = std::min(angle1, std::min(angle2, angle3));;
		
		skewness = std::max( (Qmax-Qe)/(180.0-Qe), (Qe-Qmin)/Qe);
		
		
		
		if (skewness > illTrianglesTreshold)
		{
			porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].isToSmooth = true;
			illCounter++;
		}
		
		if ( (currCell.cellVolume / avgCellVolume) < illTrianglesVolumeTreshold )
		{
			porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].isToSmooth = true;
			illCounter++;
		}
			
		
		if (_opMode == runModeType::debugMode)
			_debugFile << "     CELL [" << i << "] :   Skewness = " << skewness << "\n";
	}
	
	if (_opMode == runModeType::debugMode)
		_debugFile << "\n";
	
	if (!isQuietMode)
		std::cerr << "\nINFO: Total number of cells =  " << porecracksys._spheresysList[gridStatus::newGrid].cellsList.size() << ",    Number of ILL cells detected = " << illCounter << "\n";
}


void flowTools::rewriteData_From_OLDGRID_Next_to_NEWGRID_Prev(fluidflowsystem& porecracksys)
{
	for (int i = 0; i < (int)porecracksys._poresysList[gridStatus::newGrid].getPoresNo(); i++)
	{
		pore oldPore = porecracksys._poresysList[gridStatus::oldGrid].getPoreAccess(i);
		

		// AVERAGE PRESSURE IN PORE COPY
		porecracksys._poresysList[gridStatus::newGrid].setPoreAvgPressure_prev(i, oldPore.pPressure_next);
		
		// MAX CAPILLARY PRESSURE COPY
		porecracksys._poresysList[gridStatus::newGrid].setCapillaryPressure_prev(i, oldPore.capilPressure_next);
		
		// SHEAR STRESSES
		porecracksys._poresysList[gridStatus::newGrid].setAvgShearStress_prev(i, 0.0);
		porecracksys._poresysList[gridStatus::newGrid].setAvgShearStress_next(i, 0.0);
		
		
		// DENSITY COPY
		porecracksys._poresysList[gridStatus::newGrid].setPoreGasRo_prev(i, oldPore.ro_P_next);
		porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidRo_prev(i, oldPore.ro_Q_next);
		
		
		// PHASES FRACTIONS COPY
		porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidFracture_prev(i, oldPore.alfaQ_next);
		

		if (includeEnegyEquation)
		{
			// ENERGY IN PORE COPY
			porecracksys._poresysList[gridStatus::newGrid].setPoreEnergy_prev(i, oldPore.next_Energy);
			
			// TEMPERATURE COPY
			porecracksys._poresysList[gridStatus::newGrid].setPoreTemperature_prev(i, oldPore.temperature_next);
		}
		else
		{
			// TEMPERATURE COPY
			porecracksys._poresysList[gridStatus::newGrid].setPoreTemperature_prev(i, operatingTemperature);
		}
	}

	
	if (includeEnegyEquation)
	{
		// REWRITE EFF_VELOCITY IN CHANNELS
		for (int i = 0; i < (int)porecracksys._poresysList[gridStatus::newGrid].getConnectionsNo(); i++)
		{
			poreconnects	duct = porecracksys._poresysList[gridStatus::oldGrid].getConnectionAccess(i);
			
			porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_prev(i, duct.fluidVelocity_next);
		}
		
		
		for (int i = 0; i < (int)porecracksys._spheresysList[gridStatus::newGrid].cellsList.size(); i++)
		{
			cell oldCell = porecracksys._spheresysList[gridStatus::oldGrid].cellsList[i];
			
			// TEMPERATURE AND ENERGY IN CELL COPY
			porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].prev_Temperature = oldCell.next_Temperature;
			porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].prev_Energy = oldCell.next_Energy;
			porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].prev_VelocityVect = oldCell.next_VelocityVect;
		}
	}
}


void flowTools::modify_dV_in_pores(int iterNo, fluidflowsystem& porecracksys)
{
	Real	new_dV = 0.0;
	pore	currPore;
	
	
	for (int i = 0; i < porecracksys._poresysList[gridStatus::newGrid].getPoresNo(); i++)
	{
		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		new_dV = currPore.dVol / iterNo;
		porecracksys._poresysList[gridStatus::newGrid].setPoreVolumeChange(i, new_dV);
	}
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes value of average fluid velocity in the system.
 * 
 * Function returns average velocity (m/s).
*/
Real flowTools::compAvgFluidVelocity(fluidflowsystem& porecracksys, Real liquidMi)
{
	pore	currPore;
	Real	vel = 0.0;
	Real	avgVel = 0.0;
	Real	sumVel = 0.0;
	Real	sumVol = 0.0;
	int		noPores = 0;
	

	noPores = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	
	for (int i = 0; i < noPores; i++)
	{
		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		
		if (currPore.pBCtype == pore::noBC)
		{
			vel = currPore.liquidVelVector.norm();
			sumVol += currPore.pVolume;
			sumVel += fabs(vel) * currPore.pVolume;
		}
	}
	
	avgVel = sumVel / sumVol;
	
	return avgVel;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes value of average pressure at time step n+1 in ducts (pore connections).
 * 
 * Function returns nothing.
*/
void flowTools::computeAvgPressure_In_Channels(int grid, int _opMode, fluidflowsystem& porecracksys, std::ofstream& _debugFile)
{
	poreconnects	currDuct;
	Real			avgPressure_next;
	int				poreI, poreJ;
	int				noConnect = 0;
	
	noConnect = porecracksys._poresysList[grid].getConnectionsNo();
	
	for ( int connect_ID = 0; connect_ID < noConnect; connect_ID++)
	{
		currDuct = porecracksys._poresysList[grid].getConnectionAccess(connect_ID);
		
		poreI = currDuct.chDOWNconnect;
		poreJ = currDuct.chUPconnect;

		avgPressure_next = ( porecracksys._poresysList[grid].getPoreAvgPressure_next(poreI) + porecracksys._poresysList[grid].getPoreAvgPressure_next(poreJ) ) / 2.0;
		porecracksys._poresysList[grid].setConnectAvgPressure_next( connect_ID, avgPressure_next );
		
		if (_opMode == runModeType::debugMode)
			_debugFile << "Duct [" << connect_ID << "] Avg Pressures:   next = " << avgPressure_next << " Pa\n";
	}
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVERS
 * Function updates flow conditions in pores defined as BC prescribed pressure on NEW GRID
 * 
 * Function returns error status
 */
bool flowTools::updateBoundCondInPoresAndCells(fluidflowsystem& porecracksys)
{
	bool err = false;
	
	
	/* Updating boundary conditions (time n) in pores system at PREV STEP in NEW GRID */
	for (int i = 0; i < porecracksys._poresysList[gridStatus::newGrid].getPoresNo(); i++)
	{
		pore	currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		Real	newTemperature = includeEnegyEquation ? currPore.temperature_prev : operatingTemperature;
		bool	correctBC = false;
		Real	newPressure = currPore.pPressure_prev;
		Real	newAlfaQ = currPore.alfaQ_prev;
		

		if ( (currPore.pBCtype == pore::pressureBC) && (!currPore.isBCconservative) )
		{
			newPressure = currPore.pBCvalue;
			newAlfaQ = currPore.pBCliquidFract;
			
			correctBC = true;
		}
		
		if (currPore.pBCtype == pore::fluxBC)
		{
			newAlfaQ = currPore.pBCliquidFract;
			
			correctBC = true;
		}
		
		if (includeEnegyEquation)
		{
			if (heatBCinPoreVolume && (currPore.thermBCtype == pore::temperatureBC))
			{
				newTemperature = currPore.pBCthermalvalue;
				
				correctBC = true;
			}
		}
		
		
		if (correctBC)
		{
			std::pair<Real, Real>	densities = getFluidPhasesDensities(newPressure, newTemperature);
			Real					newLiquidRo = densities.second;
			Real					newGasRo = densities.first;
			
			
			porecracksys._poresysList[gridStatus::newGrid].setPoreAvgPressure_prev(i, newPressure);	/* sets pore pressure equal to BC value */
			porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidFracture_prev(i, newAlfaQ);
			porecracksys._poresysList[gridStatus::newGrid].setPoreTemperature_prev(i, newTemperature);
			
			porecracksys._poresysList[gridStatus::newGrid].setPoreGasRo_prev(i, newGasRo);
			porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidRo_prev(i, newLiquidRo);
		}
	}
	
	
	/* Updating boundary conditions (time n) in cell system at PREV STEP in NEW GRID */
	if (includeEnegyEquation)
	{
		// NO ACTION IS NEEDED
	}
	

	return err;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVERS
 * Function updates material properties in pores defined as prescribed BC on NEW GRID
 * 
 * Function returns error status
 */
bool flowTools::updateMaterialProperties(fluidflowsystem& porecracksys, bool prev_temperature)
{
	bool err = false;

	
	/* Updating boundary conditions (time n) in pores system at PREV STEP in NEW GRID */
	for (int i = 0; i < porecracksys._poresysList[gridStatus::newGrid].getPoresNo(); i++)
	{
		pore	currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		Real	newGasRo = 0.0;
		Real	newLiquidRo = 0.0;
		Real	currTemperature = prev_temperature ? (includeEnegyEquation ? currPore.temperature_prev : operatingTemperature) : (includeEnegyEquation ? currPore.temperature_next : operatingTemperature);
			
		
		// COMPUTE DENSITIES ********************************************
		std::pair<Real, Real>	densities = getFluidPhasesDensities(currPore.pPressure_next, currTemperature);

		newGasRo = densities.first;
		newLiquidRo = densities.second;
		// **************************************************************


		porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidRo_next(i, newLiquidRo);
		porecracksys._poresysList[gridStatus::newGrid].setPoreGasRo_next(i, newGasRo);
	}
	

	return err;
}


/*
 * MULTIPHASE FLOW
 * EXPLICIT SOLVER
 * Function computes mass flow correction factor to reduce channel width:
 * poreNo			- pore number,
 * aPore			- pore object.
 * 
 * Function returns vcorrection factor.
 */
std::pair<bool, Real> flowTools::getMassFlowCorrectionFactor(pore aPore, poreconnects aDuct)
{
	std::pair<bool, Real>							returnRes;
	Real											corrFactor = 0.0;
	Point_2D										sPoint, ePoint;
	Polygon_2D										triangle;
	bool											err = false;
	int												crossedEdge = -1;
	Segment_2D										segDuct( Point_2D(aDuct.startPoint[0], aDuct.startPoint[1]), Point_2D(aDuct.endPoint[0], aDuct.endPoint[1]));
	Segment_2D										foundSeg;
	Vector3r										vectSeg, vectNormSeg, ductVect;
	Eigen::Transform <Real , 3, Eigen::Affine >		t = Eigen::Transform <Real , 3, Eigen::Affine >::Identity ();


	triangle.push_back(Point_2D(aPore.vertexes[0][0], aPore.vertexes[0][1]));
	triangle.push_back(Point_2D(aPore.vertexes[1][0], aPore.vertexes[1][1]));
	triangle.push_back(Point_2D(aPore.vertexes[2][0], aPore.vertexes[2][1]));
	
	ductVect[0] = aDuct.endPoint[0] - aDuct.startPoint[0];
	ductVect[1] = aDuct.endPoint[1] - aDuct.startPoint[1];
	ductVect[2] = 0.0;
	
	ductVect.normalize();
	
	t.rotate( Eigen::AngleAxisd ( -M_PI/2.0 , Vector3r::UnitZ () ) );

	if (!triangle.is_simple())
		err = true;
	else
	{
		/* Triangle is OK and can be processed */
		/* Check triangle orientation */
		if (!triangle.is_clockwise_oriented())
			triangle.reverse_orientation();
		
		/* Check which edge is crossed by channel */
		for (int i = 0; i < 3; i++)
		{
			if (CGAL::do_intersect(triangle.edge(i), segDuct))
			{
				crossedEdge = i;
				break;
			}
		}

		if (crossedEdge == -1)
			err = true;
		else
		{
			sPoint = triangle.edge(crossedEdge)[0];
			ePoint = triangle.edge(crossedEdge)[1];
			vectSeg[0] = ePoint.x() - sPoint.x();
			vectSeg[1] = ePoint.y() - sPoint.y();
			vectSeg[2] = 0.0;
			vectSeg.normalize();
			
			vectNormSeg = t * vectSeg;
			vectNormSeg.normalize();
			corrFactor = fabs( vectNormSeg.dot(ductVect) );
		}
	}
	
	returnRes = std::pair< bool, Real >(err, corrFactor);
	
	return returnRes;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function computes correction factor at time step n+1.
 * Correction factor changes hydraulic aperture of the channel:
 * dP		- pressure gradient,
 * cDuct		- channel,
 * mFlowVect	- main flow vetor,
 * aPore	- pore.
 * 
 * Function returns correction factor.
 */
Real flowTools::getCorrectionFactor(Real dP, poreconnects cDuct, pore aPore)
{
	Real					cFactor = 0.0;
	std::pair<bool, Real>	cRes;
	
	
	if (dP == 0.0)
		cFactor = 1.0;
	else
	{
		if (cDuct.ductBetween2Spheres)
			cFactor = 1.0;
		else
		{
			cRes = getMassFlowCorrectionFactor(aPore, cDuct);
			if (!cRes.first)
				cFactor = cRes.second;
			else
				cFactor = 1.0;
		}
	}
	
	return cFactor;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function updates pressures solved by solver of equation A*x=b  on NEW GRID to averaged values at time step n+1 (next):
 * matrixAsize	- matrix A and vector b size = number of pores.
 * 
 * Function returns error status
 */
bool flowTools::updatePressuresFromSolution(Real matrixAsize, fluidflowsystem& porecracksys, int _opMode, std::ofstream& _debugFile, Eigen::VectorXd& vectorX, Eigen::VectorXd& vectorAlfaQ)
{
	bool err = false;
	
	
	if (_opMode == runModeType::debugMode)
		_debugFile << "\nSOLVED pressures in pores system :\n";
	
	
	for (int i = 0; i < matrixAsize; i++)
	{
		pore currPore;
		
		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		
		/* Updating pressures in pores next (time n+1) in NEW GRID */
		porecracksys._poresysList[gridStatus::newGrid].setPoreAvgPressure_next(i, vectorX[i]);
		/* ********************************************************************************** */

		/* Updating phases fractions in pores next (time n+1) in NEW GRID ******************* */
		if ( ( (currPore.pBCtype == pore::pressureBC) && !currPore.isBCconservative ) || (currPore.pBCtype == pore::fluxBC) )
			porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidFracture_next(i, 1.0);
		else
			porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidFracture_next(i, vectorAlfaQ[i]);
		/* ********************************************************************************** */
		
		
		if (_opMode == runModeType::debugMode)
				_debugFile << "Time step n+1 P[" << i << "] = " << vectorX[i] << " Pa.\n";
	}
	
	if (_opMode == runModeType::debugMode)
		_debugFile << "\n";

	
	return err;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function updates temperatures and energy solved by solver of equation A*x=b  on NEW GRID to averaged values at time step n+1 (next):
 * matrixAsize	- matrix A and vector b size = number of pores.
 * 
 * Function returns error status
 */
bool flowTools::updateTemperatureAndEnergyFromSolution(fluidflowsystem& porecracksys, int _opMode, std::ofstream& _debugFile, Eigen::VectorXd& vectorT, Eigen::VectorXd& vectorE)
{
	bool	err = false;
	int		nopores = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	int		nocells = porecracksys._spheresysList[gridStatus::newGrid].cellsList.size();
	int		counter = -1;
	
	
	if (_opMode == runModeType::debugMode)
		_debugFile << "\nSOLVED temperatures and energy in pores and cells system :\n";
	
	
	// Update temperatures and energy in pores (fluid)
	for (int i = 0; i < nopores; i++)
	{
		counter++;
		
		porecracksys._poresysList[gridStatus::newGrid].setPoreTemperature_next(i, vectorT[counter]);
		porecracksys._poresysList[gridStatus::newGrid].setPoreEnergy_next(i, vectorE[counter]);
		
		if (_opMode == runModeType::debugMode)
		{
			_debugFile << "Time step n+1 T in pore [" << i << "] = " << vectorT[counter] << " K.\n";
			_debugFile << "Time step n+1 E in pore [" << i << "] = " << vectorE[counter] << " m2/s.\n";
		}
	}
	
	if (_opMode == runModeType::debugMode)
	{
		_debugFile << "\n";
		_debugFile.flush();
	}
	
	
	
	// Update temperatures and energy in pores (fluid)
	for (int i = 0; i < nocells; i++)
	{
		counter++;
		
		porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].next_Temperature = vectorT[counter];
		porecracksys._spheresysList[gridStatus::newGrid].cellsList[i].next_Energy = vectorE[counter];
		
		if (_opMode == runModeType::debugMode)
		{
			_debugFile << "Time step n+1 T in cell [" << i << "] = " << vectorT[counter] << " K.\n";
			_debugFile << "Time step n+1 E in cell [" << i << "] = " << vectorE[counter] << " m2/s.\n";
		}
	}
	
	
	if (_opMode == runModeType::debugMode)
	{
		_debugFile << "\n";
		_debugFile.flush();
	}

	
	return err;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes intersetion point of 2 segments:
 * sPoint1 - start point of segment 1,
 * ePoint1 - end point of segment 1,
 * sPoint2 - start point of segment 2,
 * ePoint2 - end point of segment 2.
 * 
 * Function returns intersetion point.
*/
std::pair< bool, Eigen::Vector3d > flowTools::getIntersecPoint_2_Segements(Eigen::Vector3d sPoint1, Eigen::Vector3d ePoint1, Eigen::Vector3d sPoint2, Eigen::Vector3d ePoint2)
{
	Point_2D																sPointSeg1(sPoint1[0], sPoint1[1]);
	Point_2D																ePointSeg1(ePoint1[0], ePoint1[1]);
	Segment_2D																seg1(sPointSeg1, ePointSeg1);
	Point_2D																sPointSeg2(sPoint2[0], sPoint2[1]);
	Point_2D																ePointSeg2(ePoint2[0], ePoint2[1]);
	Segment_2D																seg2(sPointSeg2, ePointSeg2);
	Eigen::Vector3d															intersecPoint(0,0,0);
	bool																	found = false;
	std::pair< bool, Eigen::Vector3d >										returnRes;
	CGAL::cpp11::result_of<K::Intersect_2(Segment_2D, Segment_2D)>::type	interPoint = intersection(seg1, seg2);


	if (interPoint)
	{
		const Segment_2D* s = boost::get<Segment_2D>(&*interPoint);
		
		if (s)
		{
			intersecPoint[0] = 0.0;
			intersecPoint[1] = 0.0;
			intersecPoint[2] = 0.0;
		}
		else
		{
			const Point_2D* p = boost::get<Point_2D >(&*interPoint);
			
			intersecPoint[0] = p->x();
			intersecPoint[1] = p->y();
			intersecPoint[2] = 0.0;

			found = true;
		}
	}
	else
	{
		intersecPoint[0] = 0.0;
		intersecPoint[1] = 0.0;
		intersecPoint[2] = 0.0;
	}
	

	returnRes = std::pair< bool, Eigen::Vector3d >(found, intersecPoint);
	
	return returnRes;
}


/*
 * FULL MULTIPHASE FLOW
 * EXPLICIT SOLVER
 * Function computes average AlfaQ from neighbors:
 * aPore	- current pore.
 * 
 * Function returns nothing.
 */
boost::tuple<int, Real, Real, Real, Real, Real> flowTools::getAvgVariables(pore newPore, fluidflowsystem& porecracksys)
{
	Real	chNo = 0.0;
	Real	sumPress = 0.0;
	Real	sumVol = 0.0;
	Real	sumAlfaQ = 0.0;
	bool	isNeighbourFilledWithLiquid = true;
	bool	isNeighbourFilledWithGas = true;
	pore	nPore;
	Real	nPress_prev = 0.0;
	Real	nVol_prev = 0.0;
	Real	avgPress = 0.0;
	Real	avgAlfaQ = 0.0;
	Real	newPress = 0.0;
	Real	newAlfaQ = 0.0;
	Real	sumGasRe = 0.0;
	Real	sumLiquidRe = 0.0;
	Real	sumTemper = 0.0;
	Real	avgGasRe = 0.0;
	Real	avgLiquidRe = 0.0;
	Real	avgTemper = 0.0;
	Real	newTemper = 0.0;
	int		chnCount = 0;
	
	
	chNo = newPore.ductsList.size();

	if (chNo > 0)
	{
		/* NEW PORE HAS NEIGHBOURS */
		for (int j = 0; j < chNo; j++)
		{
			poreconnects	duct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(newPore.ductsList[j]);
			int				nPoreNo = -1;
				
			
			if (duct.chDOWNconnect == newPore.pNumber)
				nPoreNo = duct.chUPconnect;
			else
				nPoreNo = duct.chDOWNconnect;
				
			nPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(nPoreNo);
			
			if (nPore.isNewPore) continue;
			//if (duct.ductBetween2Spheres) continue;

			chnCount += 1;
			
			nPress_prev = nPore.pPressure_prev;
			nVol_prev = nPore.pVolume;
			
			sumVol += nVol_prev;
			sumPress += nPress_prev * nVol_prev;
			sumAlfaQ += nPore.alfaQ_prev * nVol_prev;
			sumGasRe += nPore.gasRe * nVol_prev;
			sumLiquidRe += nPore.liquidRe * nVol_prev;
			
			if (includeEnegyEquation)
				sumTemper += nPore.temperature_prev * nVol_prev;

			if (nPore.alfaQ_prev < 1.0) isNeighbourFilledWithLiquid = false;
			if (nPore.alfaQ_prev > 0.0) isNeighbourFilledWithGas = false;
		}

		if (sumVol == 0.0)
		{
			avgPress = _initialPressure;
			avgAlfaQ = _psFillRate;
			avgGasRe = 0.0;
			avgLiquidRe = 0.0;
			
			if (includeEnegyEquation)
				avgTemper = initFluidTemperature;
			else
				avgTemper = operatingTemperature;
		}
		else
		{
			avgPress = sumPress / sumVol;
			avgAlfaQ = sumAlfaQ / sumVol;
			avgGasRe = sumGasRe / sumVol;
			avgLiquidRe = sumLiquidRe / sumVol;
			
			if (includeEnegyEquation)
				avgTemper = sumTemper / sumVol;
			else
				avgTemper = operatingTemperature;
		}

		
		
		if (avgPress >= _initialPressure)
			newPress = avgPress;
		else
			newPress = _initialPressure;

		if (isNeighbourFilledWithLiquid && (sumVol > 0.0))
			/* NEW PORE IS FILLED WITH WATER */
			newAlfaQ = 1.0;
		else if (isNeighbourFilledWithGas && (sumVol > 0.0))
			/* NEW PORE IS FILLED WITH GAS */
			newAlfaQ = 0.0;
		else
			/* NEW PORE IS PARTIALLY FILLED WITH WATER AND GAS */
			newAlfaQ = avgAlfaQ;
		
		newTemper = avgTemper;
	}
	else
	{
		/* NEW PORE HASN'T OLD NEIGHBOURS */
		newPress = _initialPressure;
		newAlfaQ = _psFillRate;
		avgGasRe = 0.0;
		avgLiquidRe = 0.0;
		
		if (includeEnegyEquation)
			newTemper = initFluidTemperature;
		else
			newTemper = operatingTemperature;
	}
	
	
	

	if ( (newPore.pBCtype == pore::pressureBC) && !newPore.isBCconservative )
	{
		newPress = newPore.pBCvalue;
		newAlfaQ = 1.0;
	}
	else if (newPore.pBCtype == pore::fluxBC)
		newAlfaQ = 1.0;
	
	
	if (includeEnegyEquation)
		newTemper = newPore.temperature_prev;
	
	
	
	if (newAlfaQ > 1.0)
		newAlfaQ = 1.0;
	else if (newAlfaQ < 0.0)
		newAlfaQ = 0.0;

	

	return boost::tuple<int, Real, Real, Real, Real, Real>( chnCount, newPress, newAlfaQ, avgGasRe, avgLiquidRe, newTemper);
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function computes increassed volumetric flux at time step n+1:
 * vFlux	- volumetric flux (m3/s).
 * 
 * Function returns inreassed flux.
 */
std::pair<Real, Real> flowTools::increaseFlux(poreconnects cDuct, Real vFluxQ, Real vFluxP)
{
	Real					incFluxQ = 0.0;
	Real					incFluxP = 0.0;
	std::pair<Real, Real>	incFlux;
	
	
	if (cDuct.ductBetween2Spheres && cDuct.isItPeakConncetion)
	{
		incFluxQ = vFluxQ * increasePeakFlowCoeff;
		incFluxP = vFluxP * increasePeakFlowCoeff;
	}
	else if (!cDuct.ductBetween2Spheres && cDuct.isItPeakConncetion)
	{
		incFluxQ = vFluxQ * increaseUpStreamFlowCoeff;
		incFluxP = vFluxP * increaseUpStreamFlowCoeff;
	}
	else
	{
		incFluxQ = vFluxQ;
		incFluxP = vFluxP;
	}
	
	incFlux = std::pair< Real, Real >(incFluxQ, incFluxP);
	
	return incFlux;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT SOLVER
 * Function computes increassed volumetric flux at time step n+1:
 * vFlux	- volumetric flux (m3/s).
 * 
 * Function returns inreassed flux.
 */
std::pair<Real, Real> flowTools::increaseFlux(Real vFluxQ, Real vFluxP)
{
	Real					incFluxQ = 0.0;
	Real					incFluxP = 0.0;
	std::pair<Real, Real>	incFlux;
	
	
	incFluxQ = vFluxQ * increaseUpStreamFlowCoeff;
	incFluxP = vFluxP * increaseUpStreamFlowCoeff;

	
	incFlux = std::pair< Real, Real >(incFluxQ, incFluxP);
	
	return incFlux;
}


/*
 * Function writes message to error file:
 * errStr	- string containing message to write.
 * 
 * Function returns nothing.
*/
void flowTools::writeToErrorFile(char errStr[], std::ofstream& _errorFile)
{
	if (_errorFile.is_open()) _errorFile.close();
	
	_errorFile.open(writeFilePath + "VPN_cfd_error_log.txt", std::ofstream::app);
	_errorFile << "ERROR: " << errStr << "\n";
	
	_errorFile.close();
}


/*
 * MULTI-PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function evolves pores in OLD GRID at time step n+1 into 1 pore in NEW GRID at time step n.
 * Depending on volume change, it can modify pore pressure in NEW GRID at time step n. 
 * poreRange	- pair list of old pore numbers in OLD GRID and new pore number in NEW GRID.
 * 
 * Function returns nothing.
 */
bool flowTools::transformOldPoresToNewPore(
		int newPore_ID,
		std::multimap< int, std::pair< int, Real> > poreRange,
		Real avgPoreVol,
		int _opMode,
		std::ofstream& _debugFile,
		fluidflowsystem& porecracksys,
		std::ofstream& _errorFile,
		Real avgPoreCircumference)
{
	int						newPoreNo;
	int						oldPoreNo;
	Real					newAvgPressure = 0.0;
	Real					newAvgTemperature = 0.0;
	Real					newAvgEnergy = 0.0;
	pore					newPore, oldPore;
	bool					isEvolved = true;
	Real					oldVol = 0.0;
	Real					avgOldPressure = 0.0;
	Real					avgOldTemperature = 0.0;
	Real					avgOldEnergy = 0.0;
	Real					sumPressure = 0.0;
	Real					sumTemperature = 0.0;
	Real					sumEnergy = 0.0;
	bool					err = false;
	bool					transFinished = false;
	int						ruleNo = 0;
	Real					_newAlfaQ = 0.0;
	Real					_newRoQ = 0.0;
	Real					_newRoP = 0.0;
	bool					isFullyFilledWithGas = true;
	bool					isFullyFilledWithLiquid = true;
	Real					sumOldAlfaQ = 0.0;
	Real					avgOldAlfaQ = 0.0;
	Real					newGasRo = 0.0;
	Real					newLiquidRo = 0.0;
	Real					rateVolChange = 0.0;
	bool					correctTransVol = false;
	Real					oldPoreVol = 0.0;
	Real					oldMass_Q = 0.0;
	Real					oldMass_P = 0.0;
	Real					sumOldMass_Q = 0.0;
	Real					sumOldMass_P = 0.0;
	int						noOldPores = 0;
	std::pair<bool, Real>	resAlfaQ;
	Real					cp_eff = 0.0;
	Vector3r				sumFlowVect(0.0, 0.0, 0.0);
	Vector3r				avgOldFlowVect(0.0, 0.0, 0.0);
	Vector3r				newFlowVect(0.0, 0.0, 0.0);
	std::pair<Real, Real>	densities;

	
	
	
	newPoreNo = newPore_ID;

	if (newPoreNo >= porecracksys._poresysList[gridStatus::newGrid].getPoresNo())
	{
		/* This is an ERROR */
		sprintf(errBuffor, "NEW GRID pore [%d] is out of range(0,%d).", newPoreNo, porecracksys._poresysList[gridStatus::newGrid].getPoresNo()-1); writeToErrorFile(errBuffor, _errorFile);
		std::cout << "ERROR: NEW GRID pore [" << newPoreNo << "] is out of range(0," << porecracksys._poresysList[gridStatus::newGrid].getPoresNo()-1 << ").\n";
		err = true;
		return err;
	}
	
	newPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(newPoreNo);
		
		
	/* *********************************************************** */
	/* PROCESSING TOPOLOGICAL RELATIONS ************************** */
	oldVol = 0.0;
	isEvolved = true;
	transFinished = false;
	noOldPores = 0;

	
	/* CHECKING VOLUME TRANSFORMATION ACCURACY ******************* */
	for (std::multimap< int, std::pair< int, Real> >::iterator it = poreRange.begin(); it != poreRange.end(); it++)
	{
		if (it->second.first == -1)
		{
			/* IT IS NEW PORE */
			isEvolved = false;
			break;
		}
		
		noOldPores += 1;
		oldVol += it->second.second;
	}
	/* *********************************************************** */

	
	
	/* TRANSFORMING DATA ***************************************** */
	if (isEvolved)
	{
		if (noOldPores == 1)
			correctTransVol = false;
		else
		{
			correctTransVol = true;
			rateVolChange = newPore.pVolume / oldVol;
		}
		
		
		if (!correctTransVol)
		// NEW PORE IS CREATED FROM 1 OLD PORE
		{
			std::multimap< int, std::pair< int, Real> >::iterator	it = poreRange.begin();
			
			oldPoreNo = it->second.first;
			oldPore = porecracksys._poresysList[gridStatus::oldGrid].getPoreAccess(oldPoreNo);
			porecracksys._poresysList[gridStatus::oldGrid].setPoreEvolStatus(oldPoreNo, true);

			porecracksys._poresysList[gridStatus::newGrid].setPoreVolumeChange(newPoreNo, 0.0);
			
			avgOldAlfaQ = oldPore.alfaQ_next;
			avgOldPressure = oldPore.pPressure_next;
			avgOldFlowVect = oldPore.velocityVector;
			

			if (includeEnegyEquation)
			{
				avgOldEnergy = oldPore.next_Energy;
				avgOldTemperature = oldPore.temperature_next;
			}
			else
				avgOldTemperature = operatingTemperature;

			if (oldPore.alfaQ_next < 1.0) isFullyFilledWithLiquid = false;
			if (oldPore.alfaP_next < 1.0) isFullyFilledWithGas = false;
			
			
			_newAlfaQ = avgOldAlfaQ;
			newAvgPressure = avgOldPressure;
			
			
			// CORRECT DATA BY BOUNDARY CONDITIONS
			newAvgTemperature = avgOldTemperature;
			if (includeEnegyEquation)
			{
				newAvgEnergy = avgOldEnergy;
				
				if (heatBCinPoreVolume && (newPore.thermBCtype == pore::temperatureBC))
					newAvgTemperature = newPore.pBCthermalvalue;
			}
			
			if ( (newPore.pBCtype == pore::pressureBC) && !newPore.isBCconservative )
			{
				newAvgPressure = newPore.pBCvalue;
				_newAlfaQ = newPore.pBCliquidFract;
			}
			
			newFlowVect = avgOldFlowVect;
			
			_newRoP = oldPore.ro_P_prev;
			_newRoQ = oldPore.ro_Q_prev;
			
			// _newAlfaQ
			// newAvgPressure
			// newAvgTemperature
			// newAvgEnergy
			// newFlowVect
			// _newRoQ
			// _newRoP
		}
		else
		// NEW PORE IS CREATED FROM SEVERAL OLD PORES
		{
			sumOldAlfaQ = 0.0;
			sumPressure = 0.0;
			sumTemperature = 0.0;
			sumEnergy = 0.0;
			oldVol = 0.0;
			sumOldMass_Q = 0.0;
			sumOldMass_P = 0.0;

			for (std::multimap< int, std::pair< int, Real> >::iterator it = poreRange.begin(); it != poreRange.end(); it++)
			{
				Vector3r	flowVect(0.0, 0.0, 0.0);
				
				
				/* PORE EVOLVED FROM PORES */
				oldPoreNo = it->second.first;
				oldPore = porecracksys._poresysList[gridStatus::oldGrid].getPoreAccess(oldPoreNo);

				porecracksys._poresysList[gridStatus::oldGrid].setPoreEvolStatus(oldPoreNo, true);

				oldPoreVol = it->second.second * rateVolChange;
				porecracksys._poresysList[gridStatus::oldGrid].addOldPoreVolumeTransf(oldPoreNo, oldPoreVol);

				oldVol += oldPoreVol;

				sumPressure += oldPore.pPressure_next * oldPoreVol;
				sumOldAlfaQ += oldPore.alfaQ_next * oldPoreVol;
				
				sumTemperature += oldPore.temperature_next * oldPoreVol;
				
				if (includeEnegyEquation)
					sumEnergy += oldPore.next_Energy * oldPoreVol;
				
				flowVect = oldPore.velocityVector;
				sumFlowVect += oldPoreVol * flowVect;

				oldMass_Q = oldPore.ro_Q_next * oldPoreVol * oldPore.alfaQ_next;
				oldMass_P = oldPore.ro_P_next * oldPoreVol * oldPore.alfaP_next;
				sumOldMass_Q += oldMass_Q;
				sumOldMass_P += oldMass_P;

				if (oldPore.alfaQ_next < 1.0) isFullyFilledWithLiquid = false;
				if (oldPore.alfaP_next < 1.0) isFullyFilledWithGas = false;
			}

			
			
			if ( ( (sumOldMass_P == 0.0) && (sumOldMass_Q == 0.0) ) || (oldVol <= 0.0) )
			{
				// THIS IS CRITICAL ERROR. SHOULDN'T HAPPEN
				std::cerr << "\nCRITICAL ERROR:   In results transformation, zero mass has been transferred to pore [" << newPoreNo << "] in new grid \n";
				exit(1);
			}
			
			

			// AVERAGE VALUES *************************************************
			avgOldAlfaQ = sumOldAlfaQ / oldVol;
			avgOldPressure = sumPressure / oldVol;
			avgOldFlowVect = sumFlowVect / oldVol;
			avgOldTemperature = sumTemperature / oldVol;
			// ****************************************************************
			
			
			// NEW VALUE OF TEMPERATURE ***************************************
			if (includeEnegyEquation)
			{
				avgOldEnergy = sumEnergy / oldVol;
				
				if (heatBCinPoreVolume && (newPore.thermBCtype == pore::temperatureBC))
					newAvgTemperature = newPore.pBCthermalvalue;
				else
					newAvgTemperature = avgOldTemperature;
			}
			else
				newAvgTemperature = operatingTemperature;
				
			
			// newAvgTemperature
			// ****************************************************************
			
			
			// NEW VALUE OF FLOW VECTOR ***************************************
			newFlowVect = avgOldFlowVect;
			// newFlowVect
			// ****************************************************************
			
			
			
			// COMPUTE NEW ALFA Q, PRESSURE, RO Q, and RO P *******************
			if ( (newPore.pBCtype == pore::pressureBC) && (!newPore.isBCconservative) )
			{
				newAvgPressure = newPore.pBCvalue;
				_newAlfaQ = newPore.pBCliquidFract;

				densities = getFluidPhasesDensities(newAvgPressure, newAvgTemperature);
				_newRoQ = densities.second;
				_newRoP = densities.first;
				
				// _newAlfaQ
				// newAvgPressure
				// _newRoQ
				// _newRoP
			}
			else if (isFullyFilledWithLiquid)
			{
				// FULLY FILLED WITH WATER ***************************
				_newAlfaQ = 1.0;
				_newRoQ = sumOldMass_Q / newPore.pVolume;

				if (includeEnegyEquation)
				{
					if (fullEOSmodel)
						newAvgPressure = computePressure_RealGas_full(flowTools::liquid, _newRoQ, newAvgTemperature);
					else
						newAvgPressure = computePressure_RealGas(flowTools::liquid, _newRoQ, newAvgTemperature);
				}
				else
				{
					if (gasEOS_IdealGas_model)
						newAvgPressure = computePressure_IdealGas(flowTools::liquid, _newRoQ, newAvgTemperature);
					else
						newAvgPressure = computePressure_RealGas(flowTools::liquid, _newRoQ, newAvgTemperature);
				}
				
				
				densities = getFluidPhasesDensities(newAvgPressure, newAvgTemperature);
				_newRoP = densities.first;
				
				// _newAlfaQ
				// newAvgPressure
				// _newRoQ
				// _newRoP
				// ***************************************************
			}
			else if (isFullyFilledWithGas)
			{
				// FULLY FILLED WITH GAS *****************************
				_newAlfaQ = 0.0;
				_newRoP = sumOldMass_P / newPore.pVolume;
				
				if (includeEnegyEquation)
				{
					if (fullEOSmodel)
						newAvgPressure = computePressure_RealGas_full(flowTools::gas, _newRoP, newAvgTemperature);
					else
						newAvgPressure = computePressure_RealGas(flowTools::gas, _newRoP, newAvgTemperature);
				}
				else
				{
					if (gasEOS_IdealGas_model)
						newAvgPressure = computePressure_IdealGas(flowTools::gas, _newRoP, newAvgTemperature);
					else
						newAvgPressure = computePressure_RealGas(flowTools::gas, _newRoP, newAvgTemperature);
				}
				
				
				densities = getFluidPhasesDensities(newAvgPressure, newAvgTemperature);
				_newRoQ = densities.second;
				
				// _newAlfaQ
				// newAvgPressure
				// _newRoQ
				// _newRoP
				// ***************************************************
			}
			else if ( !isFullyFilledWithLiquid && !isFullyFilledWithGas )
			{
				// PARTIALLY FILLED WITH WATER AND GAS ***************
				_newRoQ = sumOldMass_Q / (newPore.pVolume * avgOldAlfaQ);
				_newRoP = sumOldMass_P / (newPore.pVolume * (1.0 - avgOldAlfaQ) );
				
				// COMPUTE NEW ALFA Q **************************
				if (includeEnegyEquation)
				{
					if (fullEOSmodel)
						resAlfaQ = compAlfaQ_RealGas_full(flowTools::transformation, newPore, newAvgTemperature, _newRoQ, _newRoP, newPore.pVolume, newPore.pVolume, avgOldAlfaQ, 1-avgOldAlfaQ, sumOldMass_Q, sumOldMass_P, 0.0);
					else
						resAlfaQ = compAlfaQ_RealGas(flowTools::transformation, newPore, newAvgTemperature, _newRoQ, _newRoP, newPore.pVolume, newPore.pVolume, avgOldAlfaQ, 1-avgOldAlfaQ, sumOldMass_Q, sumOldMass_P, 0.0);
				}
				else
				{
					if (gasEOS_IdealGas_model)
						resAlfaQ = compTransAlfaQ(newPoreNo, avgOldAlfaQ, newPore.pVolume, sumOldMass_Q, sumOldMass_P, _errorFile);
					else
						resAlfaQ = compAlfaQ_RealGas(flowTools::transformation, newPore, newAvgTemperature, _newRoQ, _newRoP, newPore.pVolume, newPore.pVolume, avgOldAlfaQ, 1-avgOldAlfaQ, sumOldMass_Q, sumOldMass_P, 0.0);
				}
				
				
				// _newAlfaQ
				// *********************************************

				
				err = resAlfaQ.first;

				
				// COMPUTE NEW PRESSURE
				if (!err)
				{
					_newAlfaQ = roundAlfaQ(resAlfaQ.second);
					
					if (_newAlfaQ == 0.0)
					{
						// GAS ONLY ************************************
						_newRoP = sumOldMass_P / newPore.pVolume;
						
						if (includeEnegyEquation)
						{
							if (fullEOSmodel)
								newAvgPressure = computePressure_RealGas_full(flowTools::gas, _newRoP, newAvgTemperature);
							else
								newAvgPressure = computePressure_RealGas(flowTools::gas, _newRoP, newAvgTemperature);
						}
						else
						{
							if (gasEOS_IdealGas_model)
								newAvgPressure = computePressure_IdealGas(flowTools::gas, _newRoP, newAvgTemperature);
							else
								newAvgPressure = computePressure_RealGas(flowTools::gas, _newRoP, newAvgTemperature);
						}
						
						densities = getFluidPhasesDensities(newAvgPressure, newAvgTemperature);
						_newRoQ = densities.second;
						
						// newAvgPressure
						// _newRoQ
						// _newRoP
						// *********************************************
					}
					else if (_newAlfaQ == 1.0)
					{
						// WATER ONLY **********************************
						_newRoQ = sumOldMass_Q / newPore.pVolume;
						
						if (includeEnegyEquation)
						{
							if (fullEOSmodel)
								newAvgPressure = computePressure_RealGas_full(flowTools::liquid, _newRoQ, newAvgTemperature);
							else
								newAvgPressure = computePressure_RealGas(flowTools::liquid, _newRoQ, newAvgTemperature);
						}
						else
						{
							if (gasEOS_IdealGas_model)
								newAvgPressure = computePressure_IdealGas(flowTools::liquid, _newRoQ, newAvgTemperature);
							else
								newAvgPressure = computePressure_RealGas(flowTools::liquid, _newRoQ, newAvgTemperature);
						}
						
						densities = getFluidPhasesDensities(newAvgPressure, newAvgTemperature);
						_newRoP = densities.first;
						
						// newAvgPressure
						// _newRoQ
						// _newRoP
						// *********************************************
					}
					else
					{
						if (_newAlfaQ <= alfaQ_Limit)
						{
							// THERE IS GAS ENOUGH TO GET ACCURATE RESULTS *
							// PRESSURE IS COMPUTED USING EOS FOR GAS
							_newRoQ = sumOldMass_Q / (newPore.pVolume * avgOldAlfaQ);
							_newRoP = sumOldMass_P / (newPore.pVolume * (1.0 - _newAlfaQ));
							
							if (includeEnegyEquation)
							{
								if (fullEOSmodel)
									newAvgPressure = computePressure_RealGas_full(flowTools::gas, _newRoP, newAvgTemperature);
								else if (includeEnegyEquation && !fullEOSmodel)
									newAvgPressure = computePressure_RealGas(flowTools::gas, _newRoP, newAvgTemperature);
							}
							else
							{
								if (gasEOS_IdealGas_model)
									newAvgPressure = computePressure_IdealGas(flowTools::gas, _newRoP, newAvgTemperature);
								else
									newAvgPressure = computePressure_RealGas(flowTools::gas, _newRoP, newAvgTemperature);
							}
							
							// newAvgPressure
							// _newRoQ
							// _newRoP
							// *********************************************
						}
						else
						{
							// THERE ISN'T GAS ENOUGH TO GET ACCURATE RESULTS
							// PRESSURE IS COMPUTED USING EOS FOR WATER
							_newRoQ = sumOldMass_Q / (newPore.pVolume * _newAlfaQ);
							_newRoP = sumOldMass_P / (newPore.pVolume * (1.0 - _newAlfaQ));
							
							if (includeEnegyEquation)
							{
								if (fullEOSmodel)
									newAvgPressure = computePressure_RealGas_full(flowTools::liquid, _newRoQ, newAvgTemperature);
								else if (includeEnegyEquation && !fullEOSmodel)
									newAvgPressure = computePressure_RealGas(flowTools::liquid, _newRoQ, newAvgTemperature);
							}
							else
							{
								if (gasEOS_IdealGas_model)
									newAvgPressure = computePressure_IdealGas(flowTools::liquid, _newRoQ, newAvgTemperature);
								else
									newAvgPressure = computePressure_RealGas(flowTools::liquid, _newRoQ, newAvgTemperature);
							}
							
							// newAvgPressure
							// _newRoQ
							// _newRoP
							// *********************************************
						}
					}
				}
				else
				{
					err = false;
					
					_newAlfaQ = roundAlfaQ(avgOldAlfaQ);
					newAvgPressure = avgOldPressure;
					
					densities = getFluidPhasesDensities(newAvgPressure, newAvgTemperature);
					_newRoQ = densities.second;
					_newRoP = densities.first;
					
					// newAvgPressure
					// _newRoQ
					// _newRoP
				}
				
				// _newAlfaQ
				// newAvgPressure
				// _newRoQ
				// _newRoP
				// ***************************************************
			}
			
			// _newAlfaQ
			// newAvgPressure
			// _newRoQ
			// _newRoP
			// ****************************************************************
			
			
			// COMPUTE NEW ENERGY *********************************************
			if (includeEnegyEquation)
			{
				// must be computed
				cp_eff = newPore.gas_cp * (1.0 - _newAlfaQ) + newPore.liquid_cp * _newAlfaQ;
				newAvgEnergy = cp_eff * (newAvgTemperature - fluidRefrenceTemperature);
				
				// newAvgEnergy
			}
			// ****************************************************************
			
			
			// FINALLY COMPUTED :
			// _newAlfaQ
			// newAvgPressure
			// newAvgTemperature
			// newAvgEnergy
			// newFlowVect
			// _newRoQ
			// _newRoP
		}
		
		porecracksys._poresysList[gridStatus::newGrid].setPoreVolumeChange(newPoreNo, 0.0);
		porecracksys._poresysList[gridStatus::newGrid].setVelocityVector(newPoreNo, newFlowVect);
	}
	/* *********************************************************** */

	/* END OF PROCESSING TOPOLOGICAL RELATIONS ******************* */
	/* *********************************************************** */
		
		
		
		
	
	
	
	/* ************************************************************************************* */
	/* RULES OF TRANSFORMATION ************************************************************* */
	/* NO VOLUME CHANGES ARE ASSUMED !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! */
	
	
	
	/* CHECKING NEW PORE IN NEW GRID (HASN'T EVOLVED FROM PORES IN OLD GRID) */
	/* THIS IS NEW PORE */
	if (!isEvolved)
	{
		/* THIS IS NEW PORE */
		newAvgTemperature = includeEnegyEquation ? initFluidTemperature : operatingTemperature;
		
		
		// COMPUTE TEMPERATURE AND ENERGY *******************************
		if (includeEnegyEquation)
		{
			porecracksys._poresysList[gridStatus::newGrid].setPoreTemperature_prev(newPoreNo, newAvgTemperature);
			
			// must be computed
			cp_eff = newPore.gas_cp * (1.0 - _psFillRate) + newPore.liquid_cp * _psFillRate;
			newAvgEnergy = cp_eff * (newAvgTemperature - fluidRefrenceTemperature);
			
			porecracksys._poresysList[gridStatus::newGrid].setPoreEnergy_prev(newPoreNo, newAvgEnergy);
		}
		// **************************************************************

		
		// COMPUTE DENSITIES ********************************************
		densities = getFluidPhasesDensities(_initialPressure, newAvgTemperature);
		
		newGasRo = densities.first;
		newLiquidRo = densities.second;
		
		porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidRo_prev(newPoreNo, newLiquidRo);
		porecracksys._poresysList[gridStatus::newGrid].setPoreGasRo_prev(newPoreNo, newGasRo);
		// **************************************************************

		
		// SET NEW ALFA Q AND P (INITIAL VALUES)
		porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidFracture_prev(newPoreNo, _psFillRate);
		
		// SET NEW PRESSURE (INITIAL VALUE)
		porecracksys._poresysList[gridStatus::newGrid].setPoreAvgPressure_prev(newPoreNo, _initialPressure);

		// SET PORE STATUS DATA
		porecracksys._poresysList[gridStatus::newGrid].setNewPoreInGridStatus(newPoreNo, true);
		porecracksys._poresysList[gridStatus::newGrid].setPoreSmoothingStatus(newPoreNo, false);
		
		
		// SET NEW ZERO VOLUME CHANGE
		porecracksys._poresysList[gridStatus::newGrid].setPoreVolumeChange(newPoreNo, 0.0);
		
		// SET NEW VELOCITY VECTOR
		porecracksys._poresysList[gridStatus::newGrid].setVelocityVector(newPoreNo, Vector3r(0.0, 0.0, 0.0));
		
		// SET NEW EFFECTIVE VELOCITY IN CHANNEL
		porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_next(newPoreNo, 0.0);
		porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_prev(newPoreNo, 0.0);
		
		
		if (_opMode == runModeType::debugMode)
			_debugFile << "WARNING: New pore ["<< newPoreNo << "] appeared in NEW GRID.\n\n";
		
		err = false;
		
		
		return err;
	}
	
	
	
	/* CORRECT NEW ALFA Q AND PRESSURE ************************************* */
	
	/* RULE Number I */
	if ( (newPore.pBCtype == pore::pressureBC) && (!newPore.isBCconservative) )
	{
		/* THIS PORE HAS PRESCRIBED PRESSURE BOUNDARY CONDITION */
		if (includeEnegyEquation)
		{
			// must be computed
			cp_eff = newPore.gas_cp * (1.0 - _newAlfaQ) + newPore.liquid_cp * _newAlfaQ;
			newAvgEnergy = cp_eff * (newAvgTemperature - fluidRefrenceTemperature);
		}

		transFinished = true;
		ruleNo = 1;
	}
	
	
	/* RULE Number II */
	if ( (newPore.pBCtype == pore::fluxBC) && (!transFinished) )
	{
		/* NEW PORE IS FULLY FILLED WITH LIQUID PHASE  OR */
		/* THIS PORE HAS PRESCRIBED VOLUMETRIC FLOW RATE BOUNDARY CONDITION */
		_newAlfaQ = 1.0;
		
		if (includeEnegyEquation)
		{
			// must be computed
			cp_eff = newPore.gas_cp * (1.0 - _newAlfaQ) + newPore.liquid_cp * _newAlfaQ;
			newAvgEnergy = cp_eff * (newAvgTemperature - fluidRefrenceTemperature);
		}
		
		transFinished = true;
		ruleNo = 2;
	}
	
	
	/* RULE Number III */
	if ( (isFullyFilledWithLiquid) && (!transFinished) )
	{
		/* NEW PORE IS FULLY FILLED WITH GAS PHASE */
		transFinished = true;
		ruleNo = 3;
	}
	
	
	/* RULE Number IV */
	if ( (isFullyFilledWithGas) && (!transFinished) )
	{
		/* NEW PORE IS FULLY FILLED WITH GAS PHASE */
		transFinished = true;
		ruleNo = 4;
	}

	
	/* RULE Number V */
	if (!transFinished)
	{
		/* NEW PORE IS PARTIALLY FILLED WITH WATER AND GAS PHASE */
		ruleNo = 5;
		transFinished = true;
	}
	/* ********************************************************************* */
	
	
	
	
	
	// SET FINALL DATA *************************************************************************
	if (includeEnegyEquation)
		// SET NEW ENERGY
		porecracksys._poresysList[gridStatus::newGrid].setPoreEnergy_prev(newPoreNo, newAvgEnergy);
	
	// SET NEW TEMPERATURE
	porecracksys._poresysList[gridStatus::newGrid].setPoreTemperature_prev(newPoreNo, newAvgTemperature);

	// SET NEW ALFA Q AND P
	porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidFracture_prev(newPoreNo, _newAlfaQ);

	// SET NEW PRESSURE
	porecracksys._poresysList[gridStatus::newGrid].setPoreAvgPressure_prev(newPoreNo, newAvgPressure);


	// SET NEW DENSITIES ********************************************
	if (!correctTransVol)
	{
		porecracksys._poresysList[gridStatus::newGrid].setPoreGasRo_next(newPoreNo, _newRoP);
		porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidRo_next(newPoreNo, _newRoQ);
	}
	porecracksys._poresysList[gridStatus::newGrid].setPoreLiquidRo_prev(newPoreNo, _newRoQ);
	porecracksys._poresysList[gridStatus::newGrid].setPoreGasRo_prev(newPoreNo, _newRoP);
		// **************************************************************

	// SET NEW ZERO VOLUME CHANGE
	porecracksys._poresysList[gridStatus::newGrid].setPoreVolumeChange(newPoreNo, 0.0);

	// SET PORE STATUS DATA
	porecracksys._poresysList[gridStatus::newGrid].setNewPoreInGridStatus(newPoreNo, false);
	porecracksys._poresysList[gridStatus::newGrid].setPoreSmoothingStatus(newPoreNo, false);
	
	// SET NEW VELOCITY VECTOR
	porecracksys._poresysList[gridStatus::newGrid].setVelocityVector(newPoreNo, newFlowVect);
	
	// SET NEW EFFECTIVE VELOCITY IN CHANNEL
	porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_next(newPoreNo, 0.0);
	porecracksys._poresysList[gridStatus::newGrid].setChenFluidVelocity_prev(newPoreNo, 0.0);
	// *****************************************************************************************
		
		


	if (_opMode == runModeType::debugMode)
	{
		char buffor[100];

		sprintf(buffor, "PRESSURE TEST: New pore no.  : %i :  P = %1.20e Pa\n", (int)newPoreNo, newAvgPressure); _debugFile << buffor;
		
		if (newPore.pBCtype == pore::pressureBC)
		{
			sprintf(buffor, "              This pore has fluid boundary condition: pressureBC\n"); _debugFile << buffor;
		}
		
		if (newPore.thermBCtype == pore::temperatureBC)
		{
			sprintf(buffor, "              This pore has thermal boundary condition: temperatureBC\n"); _debugFile << buffor;
		}
		
		sprintf(buffor, "              pressIncrease  : %1.20e Pa\n", newAvgPressure-avgOldPressure); _debugFile << buffor;
		sprintf(buffor, "              Old pressure   : %1.20e Pa\n", avgOldPressure); _debugFile << buffor;
		sprintf(buffor, "              New volume     : %1.20e m3\n", newPore.pVolume); _debugFile << buffor;
		sprintf(buffor, "              Old volume     : %1.20e m3\n", oldVol); _debugFile << buffor;
		sprintf(buffor, "              New alfa Q     : %1.20e [-]\n", _newAlfaQ); _debugFile << buffor;
		sprintf(buffor, "              Old alfa Q     : %1.20e [-]\n", avgOldAlfaQ); _debugFile << buffor;
		sprintf(buffor, "              Mass trans. Q  : %1.20e kg\n", sumOldMass_Q); _debugFile << buffor;
		sprintf(buffor, "              Mass trans. P  : %1.20e kg\n", sumOldMass_P); _debugFile << buffor;
		sprintf(buffor, "              New density P  : %1.20e kg\n", _newRoP); _debugFile << buffor;
		sprintf(buffor, "              New density Q  : %1.20e kg\n", _newRoQ); _debugFile << buffor;
		
		if (sumOldMass_Q == 0.0)
		{
			sprintf(buffor, "              Old density Q  : %1.20e kg\n", 0.0); _debugFile << buffor;
		}
		else
		{
			sprintf(buffor, "              Old density Q  : %1.20e kg\n", sumOldMass_Q / (oldVol * avgOldAlfaQ)); _debugFile << buffor;
		}
		
		if (sumOldMass_P == 0.0)
		{
			sprintf(buffor, "              Old density P  : %1.20e kg\n", 0.0); _debugFile << buffor;
		}
		else
		{
			sprintf(buffor, "              Old density P  : %1.20e kg\n", sumOldMass_P / (oldVol * (1.0 - avgOldAlfaQ))); _debugFile << buffor;
		}
		
		sprintf(buffor, "              Rule no.       : %i [-]\n", ruleNo); _debugFile << buffor;
		
		if (correctTransVol)
		{ sprintf(buffor, "              correctTransVol: YES\n"); _debugFile << buffor; }
		else
		{ sprintf(buffor, "              correctTransVol: NO\n"); _debugFile << buffor; }
		
		
		if (includeEnegyEquation)
		{
			sprintf(buffor, "              New temperature: %1.20e [K]\n", newAvgTemperature); _debugFile << buffor;
			sprintf(buffor, "              Old temperature: %1.20e [K]\n", avgOldTemperature); _debugFile << buffor;
			sprintf(buffor, "              New energy     : %1.20e [J/kg]\n", newAvgEnergy); _debugFile << buffor;
			sprintf(buffor, "              Old energy     : %1.20e [J/kg]\n", avgOldEnergy); _debugFile << buffor;
			sprintf(buffor, "              Effective cp   : %1.20e [J/kg]\n", cp_eff); _debugFile << buffor;
		}
		
		_debugFile.flush();
	}

	/* END OF TRANSFORMING PRESSURES ******************************************************* */
	/* ************************************************************************************* */


	return err;
}



/*
 * MULTI-PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function evolves cells in OLD GRID at time step n+1 into 1 cell in NEW GRID at time step n.
 * Depending on volume change, it can modify cell temperature in NEW GRID at time step n. 
 * poreRange	- pair list of old cell numbers in OLD GRID and new cell number in NEW GRID.
 * 
 * Function returns nothing.
 */
bool flowTools::transformOldCellsToNewCell(
		int newCell_ID,
		std::multimap< int, Real > cellRange,
		Real avgCellVol,
		int _opMode,
		std::ofstream& _debugFile,
		fluidflowsystem& porecracksys,
		std::ofstream& _errorFile)
{
	int		newCellNo;
	int		oldCellNo;
	Real	newAvgTemperature = 0.0;
	Real	newAvgEnergy = 0.0;
	cell	newCell, oldCell;
	bool	isEvolved = true;
	Real	oldVol = 0.0;
	Real	avgOldTemperature = 0.0;
	Real	sumTemperature = 0.0;
	Real	avgOldEnergy = 0.0;
	Real	sumEnergy = 0.0;
	bool	err = false;
	bool	transFinished = false;
	int		ruleNo = 0;
	Real	rateVolChange = 0.0;
	bool	correctTransVol = false;
	Real	oldCellVol = 0.0;
	int		noOldCells = 0;

	
	
	newCellNo = newCell_ID;
	newCell = porecracksys._spheresysList[gridStatus::newGrid].cellsList[newCellNo];
		
		
	/* *********************************************************** */
	/* PROCESSING TOPOLOGICAL RELATIONS ************************** */

	oldVol = 0.0;
	isEvolved = true;
	transFinished = false;
	noOldCells = 0;
	

	/* CHECKING VOLUME TRANSFORMATION ACCURACY ******************* */
	for (std::multimap< int, Real >::iterator it = cellRange.begin(); it != cellRange.end(); it++)
	{
		if (it->first == -1)
		{
			/* IT IS NEW CELL */
			isEvolved = false;
			break;
		}
		
		noOldCells += 1;
		oldVol += it->second;
	}
	
	if (isEvolved)
	{
		if (noOldCells == 1)
			correctTransVol = false;
		else
		{
			correctTransVol = true;
			rateVolChange = newCell.cellVolume / oldVol;
		}
	}
	/* *********************************************************** */
	
	
	if (isEvolved)
	{
		if (!correctTransVol)
		{
			std::multimap< int, Real>::iterator it = cellRange.begin();
			
			oldCellNo = it->first;
			oldCell = porecracksys._spheresysList[gridStatus::oldGrid].cellsList[oldCellNo];
			porecracksys._spheresysList[gridStatus::oldGrid].cellsList[oldCellNo].existInNextGrid = true;
			oldVol = newCell.cellVolume;
			
			avgOldTemperature = oldCell.next_Temperature;
			newAvgTemperature = oldCell.next_Temperature;

			avgOldEnergy = oldCell.next_Energy;
			newAvgEnergy = oldCell.next_Energy;
			
			// newAvgTemperature
			// newAvgEnergy
		}
		else
		{
			sumTemperature = 0.0;
			sumEnergy = 0.0;
			oldVol = 0.0;

			for (std::multimap< int, Real>::iterator it = cellRange.begin(); it != cellRange.end(); it++)
			{
				/* PORE EVOLVED FROM PORES */
				oldCellNo = it->first;
				oldCell = porecracksys._spheresysList[gridStatus::oldGrid].cellsList[oldCellNo];

				porecracksys._spheresysList[gridStatus::oldGrid].cellsList[oldCellNo].existInNextGrid = true;

				oldCellVol = it->second * rateVolChange;
				
				porecracksys._spheresysList[gridStatus::oldGrid].cellsList[oldCellNo].oldGridVolUsed += oldCellVol;
				
				if (porecracksys._spheresysList[gridStatus::oldGrid].cellsList[oldCellNo].oldGridVolUsed > 0.0)
					porecracksys._spheresysList[gridStatus::oldGrid].cellsList[oldCellNo].oldGridPercUsed = 
						porecracksys._spheresysList[gridStatus::oldGrid].cellsList[oldCellNo].oldGridVolUsed / porecracksys._spheresysList[gridStatus::oldGrid].cellsList[oldCellNo].cellVolume;
				else
					porecracksys._spheresysList[gridStatus::oldGrid].cellsList[oldCellNo].oldGridPercUsed = 0.0;

				oldVol += oldCellVol;

				sumTemperature += oldCell.next_Temperature * oldCellVol;
				sumEnergy += oldCell.next_Energy * oldCellVol;
			}

			
			if (oldVol > 0.0)
			{
				avgOldTemperature = sumTemperature / oldVol;
				newAvgTemperature = avgOldTemperature;

				avgOldEnergy = sumEnergy / oldVol;
				newAvgEnergy = avgOldEnergy;
				
				// newAvgTemperature
				// newAvgEnergy
			}
			else
				// THIS IS CRITICAL ERROR. SHOULDN'T HAPPEN
				isEvolved = false;
		}
		
		porecracksys._spheresysList[gridStatus::newGrid].cellsList[newCellNo].dVol = 0.0;
	}
	/* END OF PROCESSING TOPOLOGICAL RELATIONS ******************* */
	/* *********************************************************** */
	
	
	
	
	
	/* *********************************************************** */
	/* TRANSFORMING TEMPERATURES ********************************* */
	
	/* CHECKING NEW CELL IN NEW GRID (CELL HASN'T EVOLVED FROM CELLS IN OLD GRID) */
	/* THIS IS NEW CELL */
	if (!isEvolved)
	{
		/* THIS IS NEW CELL */
		newAvgEnergy = newCell.cp * (initSpheresTemperature - fluidRefrenceTemperature);
		
		porecracksys._spheresysList[gridStatus::newGrid].cellsList[newCellNo].prev_Temperature = initFluidTemperature;
		porecracksys._spheresysList[gridStatus::newGrid].cellsList[newCellNo].prev_Energy = newAvgEnergy;
		porecracksys._spheresysList[gridStatus::newGrid].cellsList[newCellNo].isNewCell = true;

		porecracksys._spheresysList[gridStatus::newGrid].cellsList[newCellNo].isToSmooth = false;
		
		porecracksys._spheresysList[gridStatus::newGrid].cellsList[newCellNo].dVol = 0.0;

		if (_opMode == runModeType::debugMode)
			_debugFile << "WARNING: New cell ["<< newCellNo << "] appeared in NEW GRID.\n\n";
		
		err = false;
		return err;
	}
	
	
	/* RULE Number I */
	if (!transFinished)
	{
		/* NO VOLUMETRIC TEMPERATURE CHANGES ARE ASSUMED */
		newAvgEnergy = newCell.cp * (newAvgTemperature - fluidRefrenceTemperature);
		
		ruleNo = 1;
		transFinished = true;
	}
	
	
	// SET NEW TEMPERATURE
	porecracksys._spheresysList[gridStatus::newGrid].cellsList[newCellNo].prev_Temperature = newAvgTemperature;
	
	// SET NEW ENERGY
	porecracksys._spheresysList[gridStatus::newGrid].cellsList[newCellNo].prev_Energy = newAvgEnergy;
	
	// SET NEW CELL DATA
	porecracksys._spheresysList[gridStatus::newGrid].cellsList[newCellNo].isNewCell = false;
	porecracksys._spheresysList[gridStatus::newGrid].cellsList[newCellNo].isToSmooth = false;

	// SET ZERO VOLUME INCREASE
	porecracksys._spheresysList[gridStatus::newGrid].cellsList[newCellNo].dVol = 0.0;
	
	
	
	if (_opMode == runModeType::debugMode)
	{
		char buffor[100];

		sprintf(buffor, "TEMPERATURE TEST: New cell no.  : %i :  T = %1.20e Pa\n", newCellNo, newAvgTemperature); _debugFile << buffor;
		sprintf(buffor, "              tempIncrease   : %1.20e Pa\n", newAvgTemperature-avgOldTemperature); _debugFile << buffor;
		sprintf(buffor, "              Old temperature: %1.20e Pa\n", avgOldTemperature); _debugFile << buffor;
		sprintf(buffor, "              New energy     : %1.20e J/kg\n", newAvgEnergy); _debugFile << buffor;
		sprintf(buffor, "              Old energy     : %1.20e J/kg\n", avgOldEnergy); _debugFile << buffor;
		sprintf(buffor, "              New volume     : %1.20e m3\n", newCell.cellVolume); _debugFile << buffor;
		sprintf(buffor, "              Old volume     : %1.20e m3\n", oldVol); _debugFile << buffor;
		sprintf(buffor, "              Rule no.       : %i [-]\n", ruleNo); _debugFile << buffor;
		
		if (correctTransVol)
		{ sprintf(buffor, "              correctTransVol: YES\n"); _debugFile << buffor; }
		else
		{ sprintf(buffor, "              correctTransVol: NO\n"); _debugFile << buffor; }
	}

	/* END OF TRANSFORMING PRESSURES ***************************** */
	/* *********************************************************** */
	
	

	return err;
}





/******************************************************************************/
/******************************************************************************/
/* DETERMINING STREAM PATTERN *************************************************/

/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function determines ducts of leading channel of the fracture and forces an increase of flow flux in this channel.
 * 
 * Function returns error status.
*/
bool flowTools::generateFlowPaths(fluidflowsystem& porecracksys
									, std::vector< Eigen::Vector3d >& firstIterStartPoint
									, std::vector< std::vector< std::pair< int, int >  > >& copy_allStreamPaths
									, int _opMode
									, std::ofstream& _debugFile
									, long int _incNumber
									, std::ofstream& _errorFile
									, Real lengthWeightValue
									, std::vector<Vector3r> startPointsBC
									, std::vector<Vector3r> endPointsBC
									, std::vector<std::string> isMainFlowPath
									, std::set<int>& channelsOnPath
									, Real specimenMaxSize)
{
	static std::vector< Eigen::Vector3d >		firstIterFlowVect;
	bool										err = false;
	bool										foundPath = false;
	bool										foundStartPosition = false;
	std::pair< int, int >						startPos;
	bool										foundFirst = false;
	int											noPaths = 0;
	int											count = 0;
	pore										currPore;
	
	
	/* THIS IS FIRST ITERATION ************************ */
	/* Find on boundary not ILL pore */
	if (_incNumber == 1)
	{
		firstIterStartPoint.clear();
		firstIterFlowVect.clear();
		
		foundFirst = findBoundaryPores(porecracksys, firstIterStartPoint, startPointsBC, endPointsBC, isMainFlowPath, firstIterFlowVect);

		if (!foundFirst)
		{
			/* ERROR: Can't find any start point */
			char buffor[100];
			
			sprintf(buffor, "Can't find any PRINCIPLE FLOW VECTOR."); writeToErrorFile(buffor, _errorFile);
			return true;
		}
		
		if (_opMode == runModeType::debugMode)
		{
			count = 0;
			for (std::vector< Eigen::Vector3d >::iterator it=firstIterFlowVect.begin(); it!=firstIterFlowVect.end(); it++, count++)
				_debugFile << "Principle flow vector[" << count << "]: " << *it << "\n";

			count = 0;
			for (std::vector< Eigen::Vector3d >::iterator it=firstIterStartPoint.begin(); it!=firstIterStartPoint.end(); it++, count++)
				_debugFile << "Flow path start point[" << count << "]: " << *it << "\n";
			
			_debugFile.flush();
		}
	}
	/* ************************************************ */

	
	
	
	/* FIND FLOW PATHS ********************************* */
	noPaths = firstIterStartPoint.size();
	
	if (noPaths == 0) return true;
	
	
	
	/* LOOP OVER START POINTS */
	bool	foundAtLeastOnePath = false;
	int		poresNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	int		channelsNo = porecracksys._poresysList[gridStatus::newGrid].getConnectionsNo();
	
	copy_allStreamPaths.clear();
	channelsOnPath.clear();

	for (int i = 0; i < noPaths; i++)
	{
		startPos = getStartChannel(i, porecracksys, firstIterStartPoint, firstIterFlowVect);
		
		/* FIND FLOW PATH ********************************* */
		if ( (startPos.first != -1) && (startPos.second != -1) && (startPos.first < channelsNo) && (startPos.second < poresNo) )
		{
			if (!isQuietMode)
				std::cerr << "\nINFO: Path no. " << i << ": start pore no. = " << startPos.second << ",   start path channel no. = " << startPos.first << "\n";

			foundStartPosition = true;

			foundPath = pathFinder(i, _incNumber, startPos, copy_allStreamPaths, porecracksys, lengthWeightValue , channelsOnPath, specimenMaxSize, firstIterFlowVect);
			
			if (foundPath)
				foundAtLeastOnePath = true;
		}
		else
		{
			if (!isQuietMode)
				std::cerr << "INFO: Start channel haven't been found. Flow path no. = " << i << "  can't be generated.\n";
		}
		/* ************************************************ */
		
		if (_opMode == runModeType::debugMode)
		{
			if (foundPath)
			{
				int	j = 0;
				
				_debugFile << "GENERATED PRINCIPAL STREAM PATH no. " << i << " :   Start pore no. = " << copy_allStreamPaths[i].at(0).second << "\n";
				
				for (std::vector< std::pair< int, int >  >::iterator it = copy_allStreamPaths[i].begin(); it != copy_allStreamPaths[i].end(); it++, j++)
					_debugFile << "        Segment no. " << j << " :   Pore no. = " << it->second << "   Channel no. = " << it->second << "\n";
				
				_debugFile << "\n";
			}
			else
			{
				if (foundStartPosition)
					_debugFile << "\nTHE PRINCIPAL STREAM PATH no. " << i << " HASN'T BEEN FOUND\n\n";
				else
					_debugFile << "\nTHE START POSITION OF PRINCIPAL STREAM PATH no. " << i << " HASN'T BEEN FOUND\n\n";
			}
			
			_debugFile.flush();
		}
	}

	if (!foundAtLeastOnePath)
		err = true;
	
	
	return err;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function searches for pore with BC on boundary:
 * searchPore - found pore if any.
 * 
 * Function returns true if found at least one BC pore on boundary, false - if not found.
*/
bool flowTools::findBoundaryPores(fluidflowsystem& porecracksys,
									std::vector< Eigen::Vector3d >& firstIterStartPoint,
									std::vector<Vector3r> startPointsBC,
									std::vector<Vector3r> endPointsBC,
									std::vector<std::string> isMainFlowPath,
									std::vector< Eigen::Vector3d >& firstIterFlowVect)
{
	bool	foundPore = false;
	pore	currPore;
	int		noPores = 0;
	bool	foundAtLeastOneBCpore = false;
	int		noBC = 0;
	
	
	noPores = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	noBC = startPointsBC.size();

	for (int i = 0; i < noPores; i++ )
	{
		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);

		if ( ( (currPore.pBCtype == pore::pressureBC) || (currPore.pBCtype == pore::fluxBC) ) && currPore.isOnEdge)
		{
			for (int j = 0; j < noBC; j++)
			{
				if (boost::to_upper_copy(isMainFlowPath[j]) == "YES")
				{
					foundPore = findPrincipleFlowVector(j, currPore, firstIterStartPoint, startPointsBC, endPointsBC, firstIterFlowVect);

					if (foundPore)
					{
						porecracksys._poresysList[gridStatus::newGrid].setStartPore(i, true);

						if (!foundAtLeastOneBCpore)
							foundAtLeastOneBCpore = true;
					}
				}
			}
		}
	}

	return foundAtLeastOneBCpore;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes principle flow vector:
 * startPore - start pore on boundary.
 * 
 * Function returns true if found, false - if not found.
*/
bool flowTools::findPrincipleFlowVector(int no_path, pore startPore, std::vector< Eigen::Vector3d >& firstIterStartPoint,
										std::vector<Vector3r> startPointsBC,
										std::vector<Vector3r> endPointsBC,
										std::vector< Eigen::Vector3d >& firstIterFlowVect)
{
	Eigen::Vector3d						firstStartPoint, firstFlowVector;
	std::pair< bool, Eigen::Vector3d >	intersecCheck;
	bool								found = false;
	Face_handle_2D						face = startPore.poreFace;
	K::Triangle_2						triangle( face->vertex(0)->point(), face->vertex(1)->point(), face->vertex(2)->point() );	
	Point_2D							testPoint;
	Point_2D							ctr = CGAL::centroid(triangle);
	Eigen::Vector3d						edgeLength;
	
	
	/* START POINT *********************************************** */
	intersecCheck = getIntersecPoint_2_Segements(startPore.sPointBoundEdge, startPore.ePointBoundEdge, startPointsBC[no_path], endPointsBC[no_path]);

	if (intersecCheck.first)
		found = true;


	if (found)
	{
		Eigen::Transform <Real , 3, Eigen::Affine >	t = Eigen::Transform <Real , 3, Eigen::Affine >::Identity ();
		Vector3r									segBound(startPore.sPointBoundEdge[0] - startPore.ePointBoundEdge[0], startPore.sPointBoundEdge[1] - startPore.ePointBoundEdge[1], 0.0);

		
		t.rotate( Eigen::AngleAxisd ( -M_PI/2.0 , Vector3r::UnitZ () ) );
		firstFlowVector = t * segBound;
		
		
		firstStartPoint = intersecCheck.second;
		
		edgeLength = Eigen::Vector3d( ctr.x() - firstStartPoint[0], ctr.y() - firstStartPoint[1], 0.0 );
		testPoint = Point_2D( firstStartPoint[0] + edgeLength[0]*0.005, firstStartPoint[1] + edgeLength[1]*0.005 );

		if (!triangle.has_on_bounded_side(testPoint))
			firstFlowVector = (-1.0) * firstFlowVector;
		
		
		firstFlowVector.normalize();
		firstIterStartPoint.push_back(firstStartPoint);
		firstIterFlowVect.push_back(firstFlowVector);
	}


	return found;
}



/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes intersetion point between given segment and perpendicular segment crossing a given point:
 * sPoint1 - start point of segment 1,
 * ePoint1 - end point of segment 1,
 * cPoint - point to cross.
 * 
 * Function returns intersetion point.
*/
std::pair< bool, Eigen::Vector3d > flowTools::getIntersecPoint_1_Segement_Point(Eigen::Vector3d sPoint1, Eigen::Vector3d ePoint1, Eigen::Vector3d cPoint)
{
	std::pair< bool, Eigen::Vector3d >				returnRes;
	Eigen::Vector3d									intersecPoint(0,0,0);
	bool											found = false;
	Vector3r										segDuct;
	Eigen::Transform <double , 3, Eigen::Affine >	t = Eigen::Transform <double , 3, Eigen::Affine >::Identity ();
	Vector_2D										vectNorm;
	Vector3r										vectTempNorm;
	Line_2D											lineNorm;
	Point_2D										cg(cPoint[0], cPoint[1]);
	Segment_2D										segNorm;
	Segment_2D										segment_to_check = Segment_2D( Point_2D(sPoint1[0], sPoint1[1]), Point_2D(ePoint1[0], ePoint1[1]) );
	
	
	
	segDuct = ePoint1 - sPoint1;
	t.rotate( Eigen::AngleAxisd ( -M_PI/2.0 , Vector3r::UnitZ () ) );
	vectTempNorm = t * segDuct;
	
	segNorm = Segment_2D(Point_2D(0.0, 0.0), Point_2D(vectTempNorm[0], vectTempNorm[1]));
	vectNorm = Vector_2D(segNorm);
	lineNorm = Line_2D(cg, vectNorm);
	
	
	
	CGAL::cpp11::result_of<K::Intersect_2(Segment_2D, Line_2D)>::type interPoint = CGAL::intersection(segment_to_check, lineNorm);

	if (interPoint)
	{
		const Segment_2D* s = boost::get<Segment_2D>(&*interPoint);
		
		if (s)
		{
			intersecPoint[0] = 0.0;
			intersecPoint[1] = 0.0;
			intersecPoint[2] = 0.0;
		}
		else
		{
			const Point_2D* p = boost::get<Point_2D >(&*interPoint);

			intersecPoint[0] = p->x();
			intersecPoint[1] = p->y();
			intersecPoint[2] = 0.0;

			found = true;
		}
	}
	else
	{
		intersecPoint[0] = 0.0;
		intersecPoint[1] = 0.0;
		intersecPoint[2] = 0.0;
	}

	
	returnRes = std::pair< bool, Eigen::Vector3d >(found, intersecPoint);
	
	return returnRes;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function determines start channel for PathFiner() function.
 * 
 * Function returns number of the start channel or -1 if not found.
*/
std::pair< int, int > flowTools::getStartChannel(int pathNo, fluidflowsystem& porecracksys, std::vector< Eigen::Vector3d >& firstIterStartPoint, const std::vector< Eigen::Vector3d >& firstIterFlowVect)
{
	std::pair< int, int >	ret = std::pair< int, int >(-1, -1);
	int						startChannelNo = -1;
	int						startPoreNo = -1;
	pore					currPore, startPore;
	poreconnects			currDuct;
	int						chNo = 0;
	Real					dist = 0.0;
	Real					minDist = 1e20;
	bool					foundNearest = false;
	bool					foundChannel = false;
	Real					maxAngleCos = -1e20;
	Real					angleCos = 0.0;
	int						poresNo = 0;
	Eigen::Vector3d			checkPoint(0.0, 0.0, 0.0);
	
	
	/* FIND HEALTHY  AND WITH BC START PORE, NEAREST TO FIRST START POINT */
	poresNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	checkPoint = firstIterStartPoint[pathNo];
	
	for (int i = 0; i < poresNo; i++ )
	{
		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		
		if ( ((currPore.pBCtype == pore::fluxBC) || (currPore.pBCtype == pore::pressureBC)) )
		{
			dist = sqrt( pow( currPore.gravityCenter[0] - checkPoint[0], 2.0 ) +
						pow( currPore.gravityCenter[1] - checkPoint[1], 2.0 ) +
						pow( currPore.gravityCenter[2] - checkPoint[2], 2.0 ) );
			
			if (minDist > dist)
			{
				minDist = dist;
				startPore = currPore;
				startPoreNo = i;
				foundNearest = true;
			}
		}
	}
		
		
	/* FIND START DUCT */
	if (foundNearest)
	{
		/* CURRENT PORE IS HEALTHY AND NEAREST TO START POINT */
		chNo = startPore.ductsList.size();
		
		if (chNo > 0)
		{
			for (int j = 0; j < chNo; j++)
			{
				currDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(startPore.ductsList[j]);
				
				if (currDuct.isILLduct)																	continue;
				if (currDuct.ductBetween2Spheres)														continue;

				/* COMPARE WITH PRINCIPLE FLOW DIRECTION ********* */
				angleCos = getDuctAngle(pathNo, currDuct, startPore.pNumber, firstIterFlowVect);

				if (angleCos > maxAngleCos)
				{
					/* DUCT HAS BEEN FOUND. IT CAN BE NEXT MOVE */
					foundChannel = true;
					maxAngleCos = angleCos;
					startChannelNo = currDuct.chNumber;
				}
			}
		}
	}
	
	
	if (foundNearest && foundChannel)
		ret = std::pair< int, int >(startChannelNo, startPoreNo);
	

	return ret;
}



/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes and a cosinus of angle between duct vetor and primary flow path vector:
 * cDuct		- duct to compute,
 * startPoreNo	- start pore number of duct.
 * 
 * Function returns cosinus of angle between duct vetor and primary flow path vector.
*/
Real flowTools::getDuctAngle(int noPath, poreconnects cDuct, int startPoreNo, const std::vector< Eigen::Vector3d >& firstIterFlowVect)
{
	Real ductAngle = 0.0;
	Eigen::Vector3d currVect;
	
	
	if (cDuct.chUPconnect == startPoreNo)
	{
		currVect[0] = cDuct.endPoint[0] - cDuct.startPoint[0];
		currVect[1] = cDuct.endPoint[1] - cDuct.startPoint[1];
		currVect[2] = cDuct.endPoint[2] - cDuct.startPoint[2];
	}
	else
	{
		currVect[0] = cDuct.startPoint[0] - cDuct.endPoint[0];
		currVect[1] = cDuct.startPoint[1] - cDuct.endPoint[1];
		currVect[2] = cDuct.startPoint[2] - cDuct.endPoint[2];
	}

	if (currVect.norm() == 0.0) return -1.0;
	
	currVect.normalize();
	ductAngle = firstIterFlowVect[noPath].dot(currVect);
	
	return ductAngle;
}



/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function searches the flow path.
 * 
 * 
 *        -
 *      -   -       Duct
 *    -  Pore  - ------------  
 *      -   -
 *        -
 * 
 *    startDuctNo, startPoreNo
 * std::pair< int, int > startPair
 * 
 * Function returns found info (true - if found, false - if didn't found.
*/
bool flowTools::pathFinder(int noPath, long int incNumber, std::pair< int, int > startPair
							, std::vector< std::vector< std::pair< int, int >  > >& copy_allStreamPaths
							, fluidflowsystem& porecracksys
							, Real lengthWeightValue
							, std::set<int>& channelsOnPath
							, Real specimenMaxSize
							, const std::vector< Eigen::Vector3d > firstIterFlowVect)
{
	std::vector< std::pair< int, int >  >	streamPath;				/* vector containing chain of ducts representing fluid flow path: vector of flow paths: first - channel no., second - pore no. */
	std::pair< int, int >					pair_to_search = startPair;
	bool									pathIsFound = false;
	bool									pathIsNotFound = false;
	int										counter = 0;
	bool									foundTopPeakchannel = false;
	std::set<int>							streamPathChecked;
	
	
	streamPath.clear();
	streamPathChecked.clear();
	
	
	// Open debug file **************************
	if (writeMainPathTrackerToFile)
	{
		if (debugPathFiner.is_open()) debugPathFiner.close();
		debugPathFiner.open(writeFilePath + "VPN_cfd_pathFiner-" + std::to_string(noPath) + ".txt", std::ofstream::trunc);
		
		debugPathFiner << "\n\nRUN PATHFINDER:   path no. = " << noPath << ",   iteration no. = " << incNumber << "\n";
	}
	// ******************************************

	
	
	
	/* ADD START PAIR TO STREAM PATH streamPath */
	streamPath.push_back(pair_to_search);
	streamPathChecked.insert(pair_to_search.first);
	
	if (writeMainPathTrackerToFile)
	{
		poreconnects	cduct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(pair_to_search.first); 
		
		if (cduct.ductBetween2Spheres)
			debugPathFiner << "   Path Finder found starting duct:   S2S channel = " << pair_to_search.first << "\n";
		else
			debugPathFiner << "   Path Finder found starting duct:   T2T channel = " << pair_to_search.first << "\n";

		debugPathFiner.flush();
	}
	/* **************************************** */
	
	
	
	/* SNIFF THE FLOW PATH ******************** */
	counter = 0;
	pathIsNotFound = false;
	pathIsFound = false;
	foundTopPeakchannel = false;
	do
	{
		counter++;
		sniffer(noPath, pair_to_search, counter, porecracksys, lengthWeightValue, streamPath, pathIsNotFound, specimenMaxSize, firstIterFlowVect, foundTopPeakchannel, streamPathChecked);
	} while ( (pair_to_search.first >= 0) && (pair_to_search.second >= 0) );
	/* **************************************** */

	
	
	/* CHECK WHETHER PATH HAS BEEN FOUND */
	if ( (!pathIsNotFound) && foundTopPeakchannel)
	{
		pathIsFound = true;
		setPeakConnection(porecracksys , channelsOnPath, streamPath);
		copy_allStreamPaths.push_back(streamPath);
	}
	else
	{
		pathIsFound = false;
		
		if (pathIsNotFound)
			std::cerr << "WARNING: Main flow path hasn't been found.\n";
		
		if (!foundTopPeakchannel)
			std::cerr << "WARNING: Top peak duct han't been found and in consequence, main flow path hasn't been found as well.\n";
	}
	/* **************************************** */
	
	if (writeMainPathTrackerToFile)
	{
		if (debugPathFiner.is_open())
		{
			debugPathFiner << "END OF RUN SNIFFER IN PATHFINDER\n\n";
			debugPathFiner.close();
		}
	}
	
	streamPath.clear();
	
	return pathIsFound;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes global vector and length of the flow path:
 * porecracksys
 * 
 * Function returns a pair of length and vector of the flow path.
*/
std::pair<Real, Eigen::Vector3d> flowTools::getRealPathData(fluidflowsystem& porecracksys, std::vector<std::pair<int, int>>& streamPath)
{
	std::pair<Real, Eigen::Vector3d>	ret;
	Eigen::Vector3d						pathVect(0.0, 0.0, 0.0);
	Real								length = 0.0;
	
	
	
	if (streamPath.size() > 0)
	{
		for (std::vector< std::pair< int, int >  >::iterator it = streamPath.begin(); it != streamPath.end(); it++)
		{
			Eigen::Vector3d		cVector;
			poreconnects		currDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(it->first); 
			
			cVector = getDuctVector( currDuct, it->second );
			pathVect += cVector;
			length += cVector.norm();
		}
	}
	
	ret = std::pair<Real, Eigen::Vector3d>(length, pathVect);
	
	
	return ret;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function searches duct in streamPath:
 * ductNo		- chennel number,
 * streamPath	- list of channels in the path.
 * 
 * Function returns true if channel is in the path and false if not.
*/
bool flowTools::exist_in_streamPath(int ductNo, std::vector<std::pair<int, int>>& streamPath)
{
	bool	found = false;
	
	
	for (std::vector<std::pair<int, int>>::iterator it = streamPath.begin(); it != streamPath.end(); it++)
	{
		if (ductNo == it->first)
		{
			found = true;
			break;
		}
	}
	
	
	return found;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function sniffing recursively for the flow path.
 * 
 * Function returns nothing.
*/
void flowTools::sniffer(int noPath, std::pair< int, int >& startFrom, int counter, fluidflowsystem& porecracksys, Real lengthWeightValue, std::vector<std::pair<int, int>>& streamPath,
						bool& pathnotfound, Real specimenMaxSize, const std::vector< Eigen::Vector3d > firstIterFlowVect, bool& foundTopPeakChannel, std::set<int>& streamPathChecked)
{
	pore					startPore, newStartPore;
	poreconnects			startDuct, newStartDuct;
	int						chNo = 0;
	bool					foundT2Tduct = false;
	bool					foundS2Sduct = false;
	bool					foundPoreLyingOnBoundary = false;
	bool					foundNOTHING = true;
	int						newStartPoreNo = -1;
	int						newS2SductNo = -1;
	int						newS2SPoreNo = -1;
	int						newT2TductNo = -1;
	int						newT2TPoreNo = -1;
	Real					angleCos = 0.0;
	bool					checkNextRule = true;
	bool					checkNextCase = true;
	Real					angleWeight = 1.0 - lengthWeightValue;
	int						poresNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	int						channelNo = porecracksys._poresysList[gridStatus::newGrid].getConnectionsNo();
	std::set<int>			checkedDucts;
	
	
		
	
	/* CHECK INPUT DATA ******************************************************** */
	if ( (startFrom.second >= poresNo) || (startFrom.first >= channelNo) ||
		(startFrom.second < -1) || (startFrom.first < -1) )
	{
		pathnotfound = true;
		foundTopPeakChannel = false;
		startFrom = std::pair<int, int>( -1, -1);
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "   Sniffer STOP:   path has been found due to channel number or pore number exceeds the max. number.\n";
			debugPathFiner.flush();
		}
		
		return;
	}
	
	if (counter > maxPathSniffer)
	{
		startFrom = std::pair<int, int>( -1, -1);
		foundTopPeakChannel = true;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "   Sniffer STOP:   counter = " << counter << "   is greater than   max. counter = " << maxPathSniffer << "\n";
			debugPathFiner.flush();
		}
		
		return;
	}
	
	
	
	/* SETTING CONTRL VARIABLES TO INITIAL VALUES */
	foundT2Tduct = false;
	foundS2Sduct = false;
	foundPoreLyingOnBoundary = false;
	foundNOTHING = true;
	checkNextRule = true;
	checkNextCase = true;
	

	
	/* START DUCT: START POINT TO MOVE */
	startPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(startFrom.second);
	startDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(startFrom.first);


	if (writeMainPathTrackerToFile)
	{
		if (counter == 1)
		{
			debugPathFiner << "PATH FINDER START CHANNEL:   start duct no = " << startDuct.chNumber << ",   start pore no = " << startPore.pNumber << "\n";
			debugPathFiner.flush();
		}
	}
	/* ************************************************************************* */
	


	
	
	/* ************************************************************************* */
	/* 1 MOVE FORWARD ********************************************************** */
	/* DETERMINE NEW START PORE (FOR NEXT MOVE) ******************************** */
	if (startDuct.chUPconnect == startPore.pNumber)
		newStartPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(startDuct.chDOWNconnect);
	else
		newStartPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(startDuct.chUPconnect);
	
	newStartPoreNo = newStartPore.pNumber;
	
	/* CHECK NEW PORE ********************************************************** */
	if (newStartPoreNo >= poresNo)
	{
		pathnotfound = true;
		foundTopPeakChannel = false;
		startFrom = std::pair<int, int>( -1, -1);
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "   Sniffer STOP:   path has been found due to new pore number exceeds the max. number.\n";
			debugPathFiner.flush();
		}
		
		return;
	}
	/* ************************************************************************* */
	

	/* ************************************************************************* */
	/* CHOOSE NEXT CHANNEL ***************************************************** */
	chNo = newStartPore.ductsList.size();
	

	/* CASE 1: */
	/* CHECK SIMPLE CASE: 1 CHANNEL, LONG PATH, THIS IS BOUNDARY PORE ********** */
	if ( checkNextCase && (chNo == 1) )
	{
		/* THIS IS PORE PROBABLY LYING ON BOUNDARY. STOP SNIFFING */
		if (newStartPore.isOnEdge)
		{
			foundPoreLyingOnBoundary = true;
			foundNOTHING = false;
		}
		else
		{
			foundPoreLyingOnBoundary = false;
			foundNOTHING = true;
		}
		
		checkNextCase = false;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "   Sniffer found CASE 1:   boundary channel. THIS IS THE AND OF PATH.\n";
			debugPathFiner.flush();
		}
	}
	/* ************************************************************************* */
	

	/* CASE 2: */
	/* CHECK SIMPLE CASE: 2 CHANNELS, LONG PATH, NEXT CHANNEL IS S2S OR T2T **** */
	if ( checkNextCase && (chNo == 2) )
	{
		/* CHECK NEW DUCT ********************************************************** */
		if ( (newStartPore.ductsList[0] >= channelNo) || (newStartPore.ductsList[1] >= channelNo) )
		{
			pathnotfound = true;
			foundTopPeakChannel = false;
			startFrom = std::pair<int, int>( -1, -1);
			
			return;
		}
		/* ************************************************************************* */
	
	
		newStartDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(newStartPore.ductsList[0]);
		
		if (newStartDuct.chNumber == startDuct.chNumber)
			newStartDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(newStartPore.ductsList[1]);
		

		if (newStartDuct.ductBetween2Spheres)
		{
			/* S2S channel THIS IS THE END OF THE PATH */
			foundNOTHING = false;
			foundS2Sduct = true;
			newS2SductNo = newStartDuct.chNumber;
			newS2SPoreNo = newStartPoreNo;
		}
		else
		{
			/* T2T channel THIS IS NEXT MOVE */
			foundNOTHING = false;
			foundT2Tduct = true;
			newT2TductNo = newStartDuct.chNumber;
			newT2TPoreNo = newStartPoreNo;
		}

		checkNextCase = false;
		
		if (writeMainPathTrackerToFile)
		{
			if (foundS2Sduct)
				debugPathFiner << "   Sniffer found CASE 2:   S2S channel,   new S2S duct no = " << newS2SductNo << ",   new S2S pore no = " << newS2SPoreNo << "\n";
			else
				debugPathFiner << "   Sniffer found CASE 2:   T2T channel,   new T2T duct no = " << newT2TductNo << ",   new T2T pore no = " << newT2TPoreNo << "\n";
			
			debugPathFiner.flush();
		}
	}
	/* ************************************************************************* */
	
	

	/* CASE 3: */
	/* MORE CHANNELS: CHECK POSSIBLE PATHS FOR NEW START PORE ****************** */
	if (checkNextCase && (chNo > 2) )
	{
		/* LOOP OVER CHANNELS IN NEW START PORE ******************************** */
		//   vector of      length, angle, duct no
		std::vector<std::tuple<Real, Real, int>>			searchRes;
		
		//     length, angle, duct no. 
		std::tuple<Real, Real, int>							searchPair;
		
		Real												testAngle = 0.0;
		std::pair<Real, Eigen::Vector3d>					realPathData;
		Real												checkedLengthTotal = 0.0;
		Eigen::Vector3d										checkedVectorTotal(0.0, 0.0, 0.0);
		Eigen::Vector3d										testFlowVect(0.0, 0.0, 0.0);
		Real												testLength = 0.0;
		Eigen::Vector3d										tempVector(0.0, 0.0, 0.0);
		Real												maxLength = -1e20;
		Real												minLength = 1e20;
		Real												maxAngle = -1e20;
		Real												minAngle = 1e20;
		Point_2D											startPoint( newStartPore.gravityCenter[0], newStartPore.gravityCenter[1] );
		int													checkDuctNo = 0;
		int													checkPoreNo = 0;

		
		searchRes.clear();
		
		if (pathfinderCriterion_global_local)
		{
			realPathData = getRealPathData(porecracksys, streamPath);
			checkedLengthTotal = realPathData.first;
			checkedVectorTotal = realPathData.second;
		}
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "   Sniffer found CASE 3:   cross of channels to analyze:\n";
			debugPathFiner.flush();
		}
		
		
		/* CHECKING EACH CHANNEL *********************************************** */
		for (int i = 0; i < chNo; i++)
		{
			bool	notfoundpath = true;
			
			
			/* CHECK NEW DUCT ********************************************************** */
			if (newStartPore.ductsList[i] >= channelNo)
			{
				pathnotfound = true;
				foundTopPeakChannel = false;
				startFrom = std::pair<int, int>( -1, -1);
				
				return;
			}
			/* ************************************************************************* */
		
		
			newStartDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(newStartPore.ductsList[i]);
			testFlowVect.setZero();
			

			/* ***************************************************************** */
			/* BASIC VALIDATION OF NEW DUCT newStartDuct FOR NEXT MOVE ********* */
			if (newStartDuct.chNumber == startDuct.chNumber)	continue;	/* THIS IS PREVIOUS DUCT. DON'T TRY IT */
			
			
			if (!newStartDuct.ductBetween2Spheres)
			{
				/* THIS IS T2T CHANNEL ***************************************** */
				testFlowVect = checkedVectorTotal + getDuctVector( newStartDuct, newStartPoreNo );
				testLength = checkedLengthTotal + newStartDuct.chLength;
				
				
				if (writeMainPathTrackerToFile)
				{
					debugPathFiner << "       Sniffer inputs data to check path: new start duct no = " << newStartDuct.chNumber << ",   new start pore no = " << newStartPoreNo << "\n";
					debugPathFiner.flush();
				}

				
				// FIND PARAMETERS OF THE BEST SUITED PATH ALONG THIS CHANNEL **
				checkPoreNo = newStartPoreNo;
				checkDuctNo = newStartDuct.chNumber;
				
				
				notfoundpath = false;

				checkedDucts.clear();
				do
				{
					checkPath(1, noPath, checkDuctNo, checkPoreNo, porecracksys, testFlowVect, testLength, lengthWeightValue, notfoundpath, specimenMaxSize, startPoint, checkedDucts, firstIterFlowVect, streamPathChecked);
				} while ( (checkDuctNo >= 0) && (checkPoreNo >= 0) );
				checkedDucts.clear();
				

				if (notfoundpath) continue;
				
				tempVector = testFlowVect;

				testFlowVect.normalize();
				testAngle = firstIterFlowVect[noPath].dot(testFlowVect);
				
				if (writeMainPathTrackerToFile)
				{
					debugPathFiner << "           analyzed channel T2T (or S2S) = " << newStartDuct.chNumber << ",   test flow vect = " << tempVector << ",   test length = " << testLength << ",   found cross of channels = false"  << ",   angle cosinus = " << testAngle << "\n";
					debugPathFiner.flush();
				}
			}
			else
			{
				/* THIS IS S2S CHANNEL ***************************************** */
				testFlowVect = checkedVectorTotal + getDuctVector( newStartDuct, newStartPoreNo );
				testLength = checkedLengthTotal + newStartDuct.chLength;
				
				tempVector = testFlowVect;
				testFlowVect.normalize();
				testAngle = firstIterFlowVect[noPath].dot(testFlowVect);
				
				notfoundpath = false;

				if (writeMainPathTrackerToFile)
				{
					debugPathFiner << "           analyzed channel S2S = " << newStartDuct.chNumber << ",   test flow vect = " << tempVector << ",   test length = " << testLength << ",   angle cosinus = " << testAngle << "\n";
					debugPathFiner.flush();
				}
			}
			
			
			if ( maxLength < testLength)
				maxLength = testLength;

			if ( minLength > testLength)
				minLength = testLength;

			if (maxAngle < testAngle)
				maxAngle = testAngle;

			if (minAngle > testAngle)
				minAngle = testAngle;

			searchPair = std::make_tuple(testLength, testAngle, newStartDuct.chNumber);
			searchRes.push_back(searchPair);
		}
		/* ************************************************************************* */
		

		
		
		if ((searchRes.size() > 0) && (maxLength > 0.0))
			foundNOTHING = false;
		else
			foundNOTHING = true;
			
		
		/* ANALIZING RESULTS OF CHECKING CHANNELS ****************************** */
		if (!foundNOTHING)
		{
			if (writeMainPathTrackerToFile)
			{
				debugPathFiner << "   Sniffer is processing results for CASE 3:  vector normal to boundary is : " << firstIterFlowVect[noPath] << "\n";
				debugPathFiner.flush();
			}


			/* COMPUTE PARAMETERS AND FIND THE BEST PATH *********************** */
			Real	normLength = 0.0;
			Real	testAngle = 0.0;
			Real	maxAngleCosT2T = -1e20;
			Real	maxAngleCosS2S = -1e20;


			//                       length, angle, duct no
			for ( std::vector<std::tuple<Real, Real, int>>::iterator it = searchRes.begin(); it != searchRes.end(); it++ )
			{
				poreconnects	checkDuct;
				Real			length = std::get<0>(*it);
				int				ductNo = std::get<2>(*it);
				Real			resAngle  = std::get<1>(*it);
				Real			normAngle = 0.0;


				if (ductNo >= channelNo) continue;
				
				checkDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(ductNo);

				normLength = length / maxLength;

				testAngle = resAngle;
				normAngle = resAngle;
				
				angleCos = lengthWeightValue * normLength + angleWeight * normAngle;

				
				if (writeMainPathTrackerToFile)
				{
					debugPathFiner << "        Sniffer is checking results for channel " << ductNo << ":   real cos = " << testAngle << ",   weighted cos = " << angleCos << ",   normalized length = " << 
						(lengthWeightValue * normLength) << ",   normalized cosinus = " << (angleWeight * normAngle) << "\n";
					debugPathFiner.flush();
				}
				

				if (checkDuct.ductBetween2Spheres)
				{
					foundS2Sduct = true;

					if (angleCos > maxAngleCosS2S)
					{
						/* DUCT HAS BEEN FOUND. IT CAN BE THE END OF THE PATH */
						maxAngleCosS2S = angleCos;
						newS2SductNo = ductNo;
						newS2SPoreNo = newStartPoreNo;
					}
				}
				else if (!checkDuct.ductBetween2Spheres)
				{
					foundT2Tduct = true;

					if (angleCos > maxAngleCosT2T)
					{
						/* DUCT HAS BEEN FOUND. IT CAN BE NEXT MOVE */
						maxAngleCosT2T = angleCos;
						newT2TductNo = ductNo;
						newT2TPoreNo = newStartPoreNo;
					}
				}
			}


			if (writeMainPathTrackerToFile)
			{
				if (foundS2Sduct && (!foundT2Tduct))
					debugPathFiner << "   Sniffer's final choice is S2S channel,   newS2SductNo = " << newS2SductNo << ",   newS2SPoreNo =" << newS2SPoreNo << "\n";
				else if (foundT2Tduct)
					debugPathFiner << "   Sniffer's final choice is T2T channel,   newT2TductNo = " << newT2TductNo << ",   newT2TPoreNo =" << newT2TPoreNo << "\n";
				else
					debugPathFiner << "   Sniffer hasn't found any channel for CASE 3.\n";

				debugPathFiner.flush();
			}
		}
		else
		{
			if (writeMainPathTrackerToFile)
			{
				debugPathFiner << "   ERROR: Sniffer has found nothing for CASE 3.\n";
				debugPathFiner.flush();
			}
		}
	}
	/* END OF CHOOSE NEXT CHANNEL ********************************************** */
	/* ************************************************************************* */
	
	

	
	/* ************************************************************************* */
	/* TAKE FINAL DECISION: WHAT TO DO NEXT ************************************ */
	
	/* RULE 0 */
	if ( checkNextRule && (!foundNOTHING) && foundPoreLyingOnBoundary)
	{
		/* SUCCESS: THIS IS PORE LYING ON BOUNDARY */
		
		/* NO MORE MOVE. THIS IS THE END OF UPSTREAM PATH. */
		/* THERE IS NO CHANNEL TO ADD !!!*/
		foundTopPeakChannel = true;
		pathnotfound = false;
		
		startFrom = std::pair< int, int >(-1, -1);
		
		checkNextRule = false;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "THIS IS THE END OF PATH.\n";
			debugPathFiner.flush();
		}
	}
	
	/* RULE III */
	if (checkNextRule && (!foundNOTHING) && (!foundT2Tduct) && foundS2Sduct)
	{
		/* SUCCESS: UPSTREAM PATH HAS REACHED PEAK CHANNEL S2S */
		
		/* NO MORE MOVE. THIS IS THE END OF UPSTREAM PATH.     */
		foundTopPeakChannel = true;
		pathnotfound = false;
		
		startFrom = std::pair< int, int >(newS2SductNo, newS2SPoreNo);
		
		streamPath.push_back(startFrom);
		streamPathChecked.insert(startFrom.first);
		
		startFrom = std::pair< int, int >(-1, -1);
		checkNextRule = false;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "THIS IS THE END OF PATH.\n";
			debugPathFiner.flush();
		}
	}
	
	/* RULE IV */
	if (checkNextRule && (!foundNOTHING) && foundT2Tduct)
	{
		/* NEXT T2T DUCT HAS BEEN FOUND. THE NEXT MOVE MUST BE DONE. */
		foundTopPeakChannel = false;
		pathnotfound = false;
		
		startFrom = std::pair< int, int >(newT2TductNo, newT2TPoreNo);

		streamPath.push_back(startFrom);
		streamPathChecked.insert(startFrom.first);
		
		checkNextRule = false;
	}
	

	/* RULE VII */
	if (checkNextRule)
	{
		/* PATH HAS NOT BEEN FOUND */
		/* NO VALID DUCT HAS BEEN FOUND. NO MORE MOVE. THIS IS THE END OF SNIFFING */
		foundTopPeakChannel = false;
		pathnotfound = true;
		
		startFrom = std::pair< int, int >(-1, -1);

		checkNextRule = false;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "THE PATH HASN'T BEEN FOUND.\n";
			debugPathFiner.flush();
		}
	}
	/* ************************************************************************* */
	/* ************************************************************************* */


	return;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes duct vector oriented from gravity center to outside of the triangle (pore):
 * cDuct		- duct to compute,
 * startPoreNo	- start pore number of duct.
 * 
 * Function returns properly oriented vector.
*/
Eigen::Vector3d flowTools::getDuctVector(poreconnects cDuct, int startPoreNo)
{
	Eigen::Vector3d currVect;
	
	
	if (cDuct.chUPconnect == startPoreNo)
	{
		currVect[0] = cDuct.endPoint[0] - cDuct.startPoint[0];
		currVect[1] = cDuct.endPoint[1] - cDuct.startPoint[1];
		currVect[2] = cDuct.endPoint[2] - cDuct.startPoint[2];
	}
	else
	{
		currVect[0] = cDuct.startPoint[0] - cDuct.endPoint[0];
		currVect[1] = cDuct.startPoint[1] - cDuct.endPoint[1];
		currVect[2] = cDuct.startPoint[2] - cDuct.endPoint[2];
	}
	
	return currVect;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function checks whether duct's start point or endpoint are inside the test bounding box:
 * cDuct		- duct to compute,
 * startPoint	- gravity center of bounding box.
 * 
 * Function returns true if it is inside bounding box or false if it is outside bounding box.
*/
bool flowTools::is_inside_bounding_box(poreconnects cDuct, Point_2D startPoint, Real specimenMaxSize)
{
	bool	inBox = false;
	Real	bx_min = startPoint.x() - specimenMaxSize * pathFinder_circle_coeff;
	Real	bx_max = startPoint.x() + specimenMaxSize * pathFinder_circle_coeff;
	Real	by_min = startPoint.y() - specimenMaxSize * pathFinder_circle_coeff;
	Real	by_max = startPoint.y() + specimenMaxSize * pathFinder_circle_coeff;
	
	
	if ( ((cDuct.startPoint[0] >= bx_min) && (cDuct.startPoint[0] <= bx_max)) &&
		((cDuct.startPoint[1] >= by_min) && (cDuct.startPoint[1] <= by_max)) )
	{
		if ( ((cDuct.endPoint[0] >= bx_min) && (cDuct.endPoint[0] <= bx_max)) &&
			((cDuct.endPoint[1] >= by_min) && (cDuct.endPoint[1] <= by_max)) )
			inBox = true;
	}
	
	
	return inBox;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function searching and testing the potential flow path.
 * 
 * Function returns nothing.
*/
void flowTools::checkPath(int counter, int noPath, int& searchDuctNo, int& searchPoreNo, fluidflowsystem& porecracksys, Eigen::Vector3d& flowPathVect, Real& flowPathLength,
						Real lengthweight, bool& pathnotfound, Real specimenMaxSize, Point_2D startPoint, std::set<int>& checkedDucts, const std::vector< Eigen::Vector3d > firstIterFlowVect, std::set<int>& streamPathChecked)
{
	pore					startPore, newStartPore;
	poreconnects			startDuct, newStartDuct;
	Eigen::Vector3d			checkedVect(0.0, 0.0, 0.0);
	int						chNo = 0;
	bool					foundT2Tduct = false;
	bool					foundS2Sduct = false;
	bool					foundPoreLyingOnBoundary = false;
	bool					foundNOTHING = true;
	bool					checkNextRule = true;
	bool					checkNextCase = true;
	int						newStartPoreNo = -1;
	int						newS2SductNo = -1;
	int						newS2SPoreNo = -1;
	int						newT2TductNo = -1;
	int						newT2TPoreNo = -1;
	Eigen::Vector3d			ductVect(0.0, 0.0, 0.0);
	Eigen::Vector3d			flowVect_S2S(0.0, 0.0, 0.0);
	Eigen::Vector3d			flowVect_T2T(0.0, 0.0, 0.0);
	Real					flowLength_S2S = 0.0;
	Real					flowLength_T2T = 0.0;
	Real					angleweight = 1.0 - lengthweight;
	int						poresNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	int						channelsNo = porecracksys._poresysList[gridStatus::newGrid].getConnectionsNo();
	


	counter++;
	
	
	
	/* ************************************************************************** */
	/* CHECK WHETHER NUMBERS ARE IN THE RANGE *********************************** */
	if ( (searchPoreNo >= poresNo) || (searchDuctNo >= channelsNo) ||
		(searchPoreNo < -1) || (searchDuctNo < -1) ) 
	{
		searchDuctNo = -1;
		searchPoreNo = -1;
		
		pathnotfound = true;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "                 checkPath error:   numbers out of range\n";
			debugPathFiner.flush();
		}
		
		return;
	}
	/* ************************************************************************** */
	
	/* CHECK WHETHER DUCT HAS ALREADY BEEN IN THE STREAMPATH LIST *************** */
	if (streamPathChecked.find(searchDuctNo) != streamPathChecked.end())
	{
		searchDuctNo = -1;
		searchPoreNo = -1;
		
		pathnotfound = true;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "                 checkPath warning: duct has been already inserted into the stream path list. Thus path hasn't been found\n";
			debugPathFiner.flush();
		}
		
		return;
	}
	/* ************************************************************************** */
	
	/* ************************************************************************** */
	/* CHECK WHETHER MAX COUNTER IS EXCEEDED ************************************ */
	if (counter > maxCheckPath)
	{
		searchDuctNo = -1;
		searchPoreNo = -1;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "                 checkPath counter error:   counter = " << counter << "\n";
			debugPathFiner.flush();
		}
		
		return;
	}
	/* ************************************************************************** */
	
	/* CHECK WHETHER DUCT HAS ALREADY BEEN PROCESSED **************************** */
	if (checkedDucts.find(searchDuctNo) != checkedDucts.end())
	{
		searchDuctNo = -1;
		searchPoreNo = -1;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "                 checkPath warning: duct has been already checked. Thus path hasn't been found\n";
			debugPathFiner.flush();
		}
		
		return;
	}
	/* ************************************************************************** */

	
	

	/* START DUCT: START POINT TO MOVE ****************************************** */
	startPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(searchPoreNo);
	startDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(searchDuctNo);
	
	/* ************************************************************************** */
	/* CHECK WHETHER DUCT STARTPOINT AND ENDPOINT ARE IN THE ALLOWED BOUNDING BOX */
	if (!is_inside_bounding_box(startDuct, startPoint, specimenMaxSize))
	{
		// If channel is out of the boundig box don't do next move
		searchDuctNo = -1;
		searchPoreNo = -1;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "                 checkPath : duct is out of bounding box.   Start point x() = " << startPoint.x() << ",   Start point y() = " << startPoint.y() << ",   Specimen max. size = " << specimenMaxSize << "\n";
			debugPathFiner.flush();
		}
		
		return;
	}
	/* ************************************************************************** */
	
	
	
	/* ************************************************************************** */
	/* INSERT THIS CHANNEL INTO LIST OF CHECKED CHANNELS ************************ */
	checkedDucts.insert(searchDuctNo);
	/* ************************************************************************** */
	/* ************************************************************************** */
	
	
	
	/* ************************************************************************** */
	/* SETTING INITIAL VALUES OF CONTROL VARIABLES ****************************** */
	foundT2Tduct = false;
	foundS2Sduct = false;
	foundPoreLyingOnBoundary = false;
	foundNOTHING = true;
	checkNextRule = true;
	checkNextCase = true;
	/* ************************************************************************** */
	/* ************************************************************************** */
	
	
	
	
	/* ************************************************************************** */
	/* 1 MOVE FORWARD *********************************************************** */
	/* DETERMINE NEW START PORE (FOR NEXT MOVE) ********************************* */
	if (startDuct.chUPconnect == searchPoreNo)
		newStartPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(startDuct.chDOWNconnect);
	else
		newStartPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(startDuct.chUPconnect);
	
	newStartPoreNo = newStartPore.pNumber;
	
	if (newStartPoreNo >= poresNo)
	{
		searchDuctNo = -1;
		searchPoreNo = -1;
		
		pathnotfound = true;
		
		return;
	}
	/* ************************************************************************** */
	/* ************************************************************************** */
	
	
	
	
	/* ************************************************************************** */
	/* CHOOSE NEXT CHANNEL ****************************************************** */
	chNo = (int)newStartPore.ductsList.size();

	
	
	/* CASE 1: */
	/* IF newStartPore IS BOUNDARY PORE */
	if (checkNextCase && (chNo == 1))
	{
		/* FOUND BOUNDARY PORE - NO NEXT MOVE - FRACTURE PROBABLY REACHED BOUNDARY */
		if (newStartPore.isOnEdge)
		{
			foundPoreLyingOnBoundary = true;
			foundNOTHING = false;
		}
		else
		{
			foundPoreLyingOnBoundary = false;
			foundNOTHING = true;
		}
		
		checkNextCase = false;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "                 chackPath found CASE 3-1 (counter = " << counter << "):   found boundary pore: " << newStartPoreNo << "\n";
			debugPathFiner.flush();
		}
	}

	/* CASE 2: */
	/* CHECK SIMPLE CASE: 2 CHANNELS, LONG PATH, NEXT CHANNEL IS NOT S2S */
	if ( checkNextCase && (chNo == 2) )
	{
		if ( (newStartPore.ductsList[0] >= channelsNo) ||
			(newStartPore.ductsList[1] >= channelsNo) )
		{
			searchDuctNo = -1;
			searchPoreNo = -1;

			pathnotfound = true;
			
			return;
		}
			
		newStartDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(newStartPore.ductsList[0]);
		
		if (newStartDuct.chNumber == searchDuctNo)
			newStartDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(newStartPore.ductsList[1]);

		
			
		if (newStartDuct.ductBetween2Spheres)
		{
			/* THIS IS THE END OF THE LONG PATH */
			foundNOTHING = false;
			
			foundS2Sduct = true;
			newS2SductNo = newStartDuct.chNumber;
			newS2SPoreNo = newStartPoreNo;
			
			flowVect_S2S = flowPathVect + getDuctVector( newStartDuct, newStartPoreNo );
			flowLength_S2S = flowPathLength + newStartDuct.chLength;
		}
		else
		{
			foundNOTHING = false;
			
			foundT2Tduct = true;
			newT2TductNo = newStartDuct.chNumber;
			newT2TPoreNo = newStartPoreNo;
			
			flowVect_T2T = flowPathVect + getDuctVector( newStartDuct, newStartPoreNo );
			flowLength_T2T = flowPathLength + newStartDuct.chLength;
		}
		
		if (writeMainPathTrackerToFile)
		{
			if (foundS2Sduct)
				debugPathFiner << "                 chackPath found channel S2S CASE 3-2 (counter = " << counter << "):   S2S duct no = " << newS2SductNo << ",  new start pore no = " << newS2SPoreNo << "\n";
			else
				debugPathFiner << "                 chackPath found channel T2T CASE 3-2 (counter = " << counter << "):   T2T duct no = " << newT2TductNo << ",   new start pore no = " << newT2TPoreNo << "\n";
			
			debugPathFiner.flush();
		}
			
		checkNextCase = false;
	}

	/* CASE 3: */
	/* MORE CHANNELS: CHECK POSSIBLE PATHS FOR NEW START PORE */
	if (checkNextCase && (chNo > 2))
	{
		/* LOOP OVER CHANNELS IN NEW START PORE */
		Real																testAngle = 0.0;
		//   vector of      length,     vector,    angle, duct no
		std::vector<std::tuple<Real, Eigen::Vector3d, Real, int>>			searchRes;
		
		//       length,     vector,    angle, duct no, is chqannels cross
		std::tuple<Real, Eigen::Vector3d, Real, int>						searchPair;
		
		Real																checkedLengthTotal = 0.0;
		Eigen::Vector3d														checkedVectorTotal(0.0, 0.0, 0.0);
		Eigen::Vector3d														testFlowVect(0.0, 0.0, 0.0);
		Real																testLength = 0.0;
		Eigen::Vector3d														tempVector(0.0, 0.0, 0.0);
		Real																maxLength = -1e20;
		Real																minLength = 1e20;
		Real																maxAngle = -1e20;
		Real																minAngle = 1e20;
		bool																noPathFound = true;
		int																	checkDuctNo = 0;
		int																	checkPoreNo = 0;

		
		searchRes.clear();
		
		checkedLengthTotal = flowPathLength;
		checkedVectorTotal = flowPathVect;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "                 checkPath found CASE 3 (counter = " << counter << "):   cross of channels to analyze:\n";
			debugPathFiner.flush();
		}
		
		
		/* CHECKING EACH CHANNEL */
		for (int i = 0; i < chNo; i++)
		{
			if ( (newStartPore.ductsList[i] >= channelsNo) || (newStartPore.ductsList[i] < 0) )
			{
				searchDuctNo = -1;
				searchPoreNo = -1;

				pathnotfound = true;
				
				return;
			}
			
			
			noPathFound = true;
			
			newStartDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(newStartPore.ductsList[i]);
			testFlowVect.setZero();
			

			/* *********************************************** */
			/* BASIC VALIDATION OF NEW DUCT newStartDuct FOR NEXT MOVE **** */
			if (newStartDuct.chNumber == searchDuctNo)	continue;	/* THIS IS PREVIOUS DUCT. DON'T TRY IT */
			
			
			if (!newStartDuct.ductBetween2Spheres)
			{
				/* THIS IS T2T CHANNEL */
				testFlowVect = checkedVectorTotal + getDuctVector( newStartDuct, newStartPoreNo );
				testLength = checkedLengthTotal + newStartDuct.chLength;
				
				if (writeMainPathTrackerToFile)
				{
					debugPathFiner << "                   checkPath inputs data to checkPath (counter = " << counter << "): new start duct no = " << newStartDuct.chNumber << ",   new start pore no = " << newStartPoreNo << "\n";
					debugPathFiner.flush();
				}

				
				// FIND PARAMETERS OF THE BEST SUITED PATH ALONG THIS CHANNEL
				checkPoreNo = newStartPoreNo;
				checkDuctNo = newStartDuct.chNumber;
				
				noPathFound = false;
				
				do
				{
					checkPath(counter, noPath, checkDuctNo, checkPoreNo, porecracksys, testFlowVect, testLength, lengthweight, noPathFound, specimenMaxSize, startPoint, checkedDucts, firstIterFlowVect, streamPathChecked);
				} while ( (checkDuctNo >= 0) && (checkPoreNo >= 0) );
				// **********************************************************
				
				
				/* PATH NOT FOUND */
				if (noPathFound)
					continue;
				
				tempVector = testFlowVect;
				testFlowVect.normalize();
				testAngle = firstIterFlowVect[noPath].dot(testFlowVect);
				
				
				if (writeMainPathTrackerToFile)
				{
					debugPathFiner << "                     analyzed channel T2T (or S2S) (counter = " << counter << ") = " << newStartDuct.chNumber <<
						",   test flow vect = " << tempVector << ",   test length = " << testLength << ",   found cross of channels = false"  << ",   angle cosinus = " << testAngle << "\n";
					debugPathFiner.flush();
				}
			}
			else
			{
				/* THIS IS S2S CHANNEL */
				testFlowVect = checkedVectorTotal + getDuctVector( newStartDuct, newStartPoreNo );
				testLength = checkedLengthTotal + newStartDuct.chLength;
				
				tempVector = testFlowVect;
				testFlowVect.normalize();
				testAngle = firstIterFlowVect[noPath].dot(testFlowVect);
				
				noPathFound = false;
				
				
				if (writeMainPathTrackerToFile)
				{
					debugPathFiner << "                     analyzed channel S2S (counter = " << counter << ") = " << newStartDuct.chNumber << ",   test flow vect = " <<
						tempVector << ",   test length = " << testLength << ",   angle cosinus = " << testAngle << "\n";
					debugPathFiner.flush();
				}
			}
			
			if ( maxLength < testLength)
				maxLength = testLength;

			if ( minLength > testLength)
				minLength = testLength;

			if (maxAngle < testAngle)
				maxAngle = testAngle;

			if (minAngle > testAngle)
				minAngle = testAngle;

			searchPair = std::make_tuple(testLength, tempVector, testAngle, newStartDuct.chNumber);
			searchRes.push_back(searchPair);
			/* *********************************************** */
		}
		
		
		// DECISION: FOUND PATH OR NOT FOUND PATH
		if (((int)searchRes.size() > 0) && (maxLength > 0.0))
			foundNOTHING = false;
		else
			foundNOTHING = true;
		
		
		/* ANALIZING RESULTS OF CHECKING CHANNELS */
		if (!foundNOTHING)
		{
			/* COMPUTE PARAMETERS AND FIND THE BEST PATH*/
			Real			normLength = 0.0;
			Real			maxAngleCosT2T = -1e20;
			Real			maxAngleCosS2S = -1e20;
			
			
			if (writeMainPathTrackerToFile)
			{
				debugPathFiner << "                     checkPath is processing results for CASE 3 (counter = " << counter << "):  vector normal to boundary is : " << firstIterFlowVect[noPath] << "\n";
				debugPathFiner.flush();
			}


			//                          length,     vector,    angle, duct no
			for ( std::vector<std::tuple<Real, Eigen::Vector3d, Real, int>>::iterator it = searchRes.begin(); it != searchRes.end(); it++ )
			{
				poreconnects	checkDuct;
				Real			length = std::get<0>(*it);
				int				ductNo = std::get<3>(*it);
				Real			resAngle  = std::get<2>(*it);
				Eigen::Vector3d	pathVector = std::get<1>(*it);
				Real			angleCos = 0.0;
				Real			normAngle = 0.0;


				if (ductNo >= channelsNo) continue;
				
				checkDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(ductNo);
				
				normLength = length / maxLength;
				normAngle = resAngle;
				
				angleCos = lengthweight * normLength + angleweight * normAngle;

				
				if (writeMainPathTrackerToFile)
				{
					debugPathFiner << "                       checkPath is checking results for channel (counter = " << counter << ") " << ductNo << ":   real cos = " << normAngle << ",   weighted cos = " << angleCos << ",   normalized length = " << 
						(lengthweight * normLength) << ",   normalized cosinus = " << (angleweight * normAngle) << "\n";
					debugPathFiner.flush();
				}
				

				if (checkDuct.ductBetween2Spheres)
				{
					foundS2Sduct = true;

					if (angleCos > maxAngleCosS2S)
					{
						/* DUCT HAS BEEN FOUND. IT CAN BE THE END OF THE PATH */
						maxAngleCosS2S = angleCos;
						newS2SductNo = ductNo;
						newS2SPoreNo = newStartPoreNo;
						
						flowVect_S2S = pathVector;
						flowLength_S2S = length;
					}
				}
				else if (!checkDuct.ductBetween2Spheres)
				{
					foundT2Tduct = true;

					if (angleCos > maxAngleCosT2T)
					{
						/* DUCT HAS BEEN FOUND. IT CAN BE NEXT MOVE */
						maxAngleCosT2T = angleCos;
						newT2TductNo = ductNo;
						newT2TPoreNo = newStartPoreNo;
						
						flowVect_T2T = pathVector;
						flowLength_T2T = length;
					}
				}
			}
			
			
			if (writeMainPathTrackerToFile)
			{
				if (foundS2Sduct && (!foundT2Tduct))
					debugPathFiner << "                     Second stage: Final choice is S2S channel (counter = " << counter << "),   newS2SductNo = " << newS2SductNo << ",   newS2SPoreNo =" << newS2SPoreNo << "\n";
				else if (foundT2Tduct)
					debugPathFiner << "                     Second stage: Final choice is T2T channel (counter = " << counter << "),   newT2TductNo = " << newT2TductNo << ",   newT2TPoreNo =" << newT2TPoreNo << "\n";
				else
					debugPathFiner << "                     Second stage: Final choice - path hasn't been found (counter = " << counter << ")\n";

				debugPathFiner.flush();
			}
		}
		else
		{
			if (writeMainPathTrackerToFile)
			{
				debugPathFiner << "                 INFO: checkPath (second stage) has found nothing for CASE 3 (counter = " << counter << ").\n";
				debugPathFiner.flush();
			}
		}
	}
	/* END OF CHOOSE NEXT CHANNEL *********************************************** */
	/* ************************************************************************** */
	
	

	
	
	/* ************************************************************************** */
	/* TAKE FINAL DECISION: WHAT TO DO NEXT ************************************* */
	/* RULE I */
	if (checkNextRule && (!foundNOTHING) && foundPoreLyingOnBoundary)
	{
		/* SUCCESS: UPSTREAM PATH HAS REACHED BOUNDARY PORE */
		/* NO MORE MOVE. THIS IS THE END UPSTREAM PATH. */;
		pathnotfound = false; 

		searchDuctNo = -1;
		searchPoreNo = -1;
		
		checkNextRule = false;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "                          (rule I) length to check is (counter = " << counter << ")   " << flowPathLength << ",   vector to check is   " << flowPathVect << "\n";
			debugPathFiner.flush();
		}
	}
	
	/* RULE II */
	if (checkNextRule && (!foundNOTHING) && (!foundT2Tduct) && foundS2Sduct)
	{
		/* THIS IS S2S CHANNEL !!! */
		
		/* SUCCESS: UPSTREAM PATH HAS REACHED PEAK CHANNEL */
		/* NO MORE MOVE. THIS IS THE END UPSTREAM PATH. */
		pathnotfound = false;

		flowPathVect = flowVect_S2S;
		flowPathLength = flowLength_S2S;

		searchDuctNo = -1;
		searchPoreNo = -1;
		
		checkNextRule = false;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "                          (rule II) length to check is (counter = " << counter << ")   " << flowPathLength << ",   vector to check is   " << flowPathVect << "\n";
			debugPathFiner.flush();
		}
	}
	
	/* RULE III */
	if (checkNextRule && (!foundNOTHING) && foundT2Tduct)
	{
		/* THIS IS T2T CHANNEL !!! */
		
		/* NEXT MOVE REQUIRED */
		/* NEXT DUCT T2T HAS BEEN FOUND. */
		pathnotfound = false;

		flowPathVect = flowVect_T2T;
		flowPathLength = flowLength_T2T;
		
		searchDuctNo = newT2TductNo;
		searchPoreNo = newT2TPoreNo;
		
		checkNextRule = false;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "                          (rule III) length to check is (counter = " << counter << ")   " << flowPathLength << ",   vector to check is   " << flowPathVect << "\n";
			debugPathFiner.flush();
		}
	}
	
	/* RULE IV */
	if (checkNextRule)
	{
		pathnotfound = true;
		
		searchDuctNo = -1;
		searchPoreNo = -1;
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "                          checkPath (rule V) (counter = " << counter << "):  ERROR  path hasn't been found.\n";
			debugPathFiner.flush();
		}
	}
	/* ************************************************************************** */
	/* ************************************************************************** */
	
	
	return;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function sets peak leading channel in fracture as preivilaged.
 * 
 * Function returns nothing.
*/
void flowTools::setPeakConnection(fluidflowsystem& porecracksys , std::set<int>& channelsOnPath, std::vector<std::pair<int, int>>& streamPath)
{
	int peakDuctNo = 0;
	int peakPoreNo = 0;

	

	
	/* SET PEAK CHANNEL */
	peakDuctNo = streamPath[streamPath.size()-1].first;
	peakPoreNo = streamPath[streamPath.size()-1].second;

	if (!isQuietMode)
	{
		std::cerr <<   "INFO: Peak channel of flow path have been found: DUCT number        = " << peakDuctNo << "\n";
		std::cerr <<   "                                                 PORE number        = " << peakPoreNo << "\n";
		std::cerr <<   "                                                 Number of segments = " << streamPath.size() << "\n";
	}
	
	if (writeMainPathTrackerToFile)
	{
		debugPathFiner <<   "INFO: Peak channel of flow path have been found: DUCT number        = " << peakDuctNo << "\n";
		debugPathFiner <<   "                                                 PORE number        = " << peakPoreNo << "\n";
		debugPathFiner <<   "                                                 Number of segments = " << streamPath.size() << "\n";
	}

	/* SET DOWNSTREAM PATH OF T2T CHANNELS TO SPEED UP FLUID FLOW (CLOSER TO REALITY) */
	for (std::vector< std::pair< int, int > >::iterator it = streamPath.begin(); it != streamPath.end(); it++)
	{
		porecracksys._poresysList[gridStatus::newGrid].setIsItPeakConncetion(it->first, true);
		channelsOnPath.insert(it->first);
	}
}


/* END OF DETERMINING STREAM PATTERN ******************************************/
/******************************************************************************/
/******************************************************************************/



/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * !!! ONLY FOR 2D PROBLEMS. MUST BE MODIFIED FOR 3D PROBLEMS. !!!
 * Function computes normal vector to the pore edge being the boundary:
 * currPore	- pore.
 * 
 * Function returns normal vector.
*/
Eigen::Vector3d flowTools::getNormVectToEdge(pore currPore, int boundNo, std::vector<Vector3r> startPointsBC, std::vector<Vector3r> endPointsBC)
{
	Eigen::Vector3d						nVector(0, 0, 0);
	std::pair< bool, Eigen::Vector3d >	resIntersec;


	resIntersec = getIntersecPoint_1_Segement_Point(startPointsBC[boundNo], endPointsBC[boundNo], currPore.gravityCenter);
	
	if (resIntersec.first)
	{
		nVector[0] = currPore.gravityCenter[0] - resIntersec.second[0];
		nVector[1] = currPore.gravityCenter[1] - resIntersec.second[1];
		nVector[2] = 0.0;

		nVector.normalize();
	}
	
	return nVector;
}



/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * !!! ONLY FOR 2D PROBLEMS. MUST BE MODIFIED FOR 3D PROBLEMS. !!!
 * Function computes normal vector to the pore edge being crossed by channel, but oriented into the gravity center of the pore:
 * cPore	- pore,
 * currVect	- vector representing the channel.
 * 
 * Function returns normal vector oriented into the gravity center of the pore.
*/
Vector3r flowTools::getVectorOpositNormalToCrossedEdge(pore cPore, Vector3r currVect)
{
	Vector3r		normVect(0.0, 0.0, 0.0);
	Face_handle_2D	face_c0 = cPore.poreFace;
	Point_2D		sp_channel(cPore.gravityCenter[0] - currVect[0], cPore.gravityCenter[1] - currVect[1]);
	Point_2D		ep_channel(cPore.gravityCenter[0], cPore.gravityCenter[1]);
	Segment_2D		channel = Segment_2D(sp_channel, ep_channel);
	
	
	for (int i = 0; i < 3; i++)
	{
		Point_2D	sp_edge = face_c0->vertex( face_c0->ccw(i) )->point();
		Point_2D	ep_edge = face_c0->vertex( face_c0->cw(i) )->point();
		Segment_2D	edge = Segment_2D(sp_edge, ep_edge);
		
		
		if (CGAL::do_intersect(channel, edge))
		{
			Point_2D									opositPoint = face_c0->vertex(i)->point();
			K::Triangle_2								triangle = K::Triangle_2(opositPoint, sp_edge, ep_edge);
			Vector3r									edgeVector(ep_edge.x() - sp_edge.x(), ep_edge.y() - sp_edge.y(), 0.0);
			Eigen::Transform <Real , 3, Eigen::Affine >	t = Eigen::Transform <Real, 3, Eigen::Affine>::Identity();
			Point_2D									edgeCenter = Point_2D( (ep_edge.x() + sp_edge.x())/2.0, (ep_edge.y() + sp_edge.y())/2.0 );
			Point_2D									testPoint;
			Vector3r									edgeNormalVector(0.0, 0.0, 0.0);
			
			
			t.rotate(Eigen::AngleAxisd( M_PI/2.0 , Vector3r::UnitZ () ));
			edgeNormalVector = t * edgeVector;
			
			testPoint = Point_2D(edgeCenter.x() + 0.0001*edgeNormalVector[0], edgeCenter.y() + 0.0001*edgeNormalVector[1]);
			
			if (triangle.has_on_unbounded_side(testPoint))
				edgeNormalVector = -1 * edgeNormalVector;
			
			Vector3r	edgeNormNormalized = edgeNormalVector;

			edgeNormNormalized.normalize();


			normVect = currVect.norm() * edgeNormNormalized;
			normVect.normalize();
			
			break;
		}
	}
	
	
	
	return normVect;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * !!! ONLY FOR 2D PROBLEMS. MUST BE MODIFIED FOR 3D PROBLEMS. !!!
 * Function computes normal vector to the pore edge being crossed by channel, but oriented into the gravity center of the pore:
 * cPore	- pore,
 * currVect	- vector representing the channel.
 * 
 * Function returns normal vector oriented into the gravity center of the pore.
*/
Vector3r flowTools::getVectorNormalToBoundary(pore cPore)
{
	Vector3r		normVect(0.0, 0.0, 0.0);
	Face_handle_2D	face_c0 = cPore.poreFace;
	Point_2D		sp_bound(cPore.sPointBoundEdge[0], cPore.sPointBoundEdge[1]);
	Point_2D		ep_bound(cPore.ePointBoundEdge[0], cPore.ePointBoundEdge[1]);


	K::Triangle_2								triangle = K::Triangle_2(face_c0->vertex(0)->point(), face_c0->vertex(1)->point(), face_c0->vertex(2)->point());
	Vector3r									edgeVector(ep_bound.x() - sp_bound.x(), ep_bound.y() - sp_bound.y(), 0.0);
	Eigen::Transform <Real , 3, Eigen::Affine >	t = Eigen::Transform <Real, 3, Eigen::Affine>::Identity();
	Point_2D									edgeCenter = Point_2D( (sp_bound.x() + ep_bound.x())/2.0, (sp_bound.y() + ep_bound.y())/2.0 );
	Point_2D									testPoint;
	Vector3r									boundaryNormalVector(0.0, 0.0, 0.0);


	t.rotate(Eigen::AngleAxisd( M_PI/2.0 , Vector3r::UnitZ () ));
	boundaryNormalVector = t * edgeVector;

	testPoint = Point_2D(edgeCenter.x() + 0.0001*boundaryNormalVector[0], edgeCenter.y() + 0.0001*boundaryNormalVector[1]);

	if (triangle.has_on_unbounded_side(testPoint))
		boundaryNormalVector = -1 * boundaryNormalVector;


	normVect = boundaryNormalVector;
	normVect.normalize();
	
	
	
	return normVect;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * !!! ONLY FOR 2D PROBLEMS. MUST BE MODIFIED FOR 3D PROBLEMS. !!!
 * Function updates pore neighbors (connections) list with pores connected by S2S channels:
 * 
 * porecracksys	- pore system.
 * 
 * Function returns error status.
*/
bool flowTools::updatePoreNeighbores(fluidflowsystem& porecracksys)
{
	bool err = false;
	
	
	for (int i = 0; i < porecracksys._poresysList[gridStatus::newGrid].getPoresNo(); i++)
	{
		pore	cPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		int		chNo = cPore.ductsList.size();
		
		
		if (chNo > 0)
		{
			for (int j = 0; j < chNo; j++)
			{
				poreconnects	cDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess( cPore.ductsList[j] );
				
				if (cDuct.ductBetween2Spheres)
				{
					int		neighPoreNo = -1;
					
					if (cDuct.chDOWNconnect == i)
						neighPoreNo = cDuct.chUPconnect;
					else if (cDuct.chUPconnect == i)
						neighPoreNo = cDuct.chDOWNconnect;
					else
					{
						err = true;
						break;
					}
					
					porecracksys._poresysList[gridStatus::newGrid].addPoreNeighbor(i, std::pair<int, pore::connectType>(neighPoreNo, pore::toPore_S2S));
				}
			}
		}
		
		if (err)
		{
			std::cerr << "\nCRITICAL ERROR:   In object flowTools, channel S2S doesn't connects 2 pores.\n";
			exit(1);
		}
	}
	
	return err;
}



void flowTools::checkNeighbors(fluidflowsystem& porecracksys, std::ofstream& debugFile)
{
	int		poreNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();

	
	debugFile << "\n\nCHECKING PORE NEIGHBORS\n";
	
	for (int i = 0; i < poreNo; i++)
	{
		pore	cpore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		
		debugFile << "\n       Pore no [" << cpore.pNumber << "] :\n";
		
		for (int j = 0; j < (int)cpore.neighbors.size(); j++)
		{
			if (cpore.neighbors[j].second == pore::toPore)
				debugFile << "           Neighbor no " << j << " of type 'toPore' connects pore no = " << cpore.neighbors[j].first << "\n";
			else if (cpore.neighbors[j].second == pore::toCell)
				debugFile << "           Neighbor no " << j << " of type 'toCell' connects cell no = " << cpore.neighbors[j].first << "\n";
			else if (cpore.neighbors[j].second == pore::toPore_S2S)
				debugFile << "           Neighbor no " << j << " of type 'toPore_S2S' connects pore no = " << cpore.neighbors[j].first << "\n";
			else if (cpore.neighbors[j].second == pore::toBoundary)
				debugFile << "           Neighbor no " << j << " of type 'toBoundary'\n";
			else if (cpore.neighbors[j].second == pore::toConservativeBoundary)
				debugFile << "           Neighbor no " << j << " of type 'toConservativeBoundary'\n";
		}
	}
	
	debugFile.flush();
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * !!! ONLY FOR 2D PROBLEMS. MUST BE MODIFIED FOR 3D PROBLEMS. !!!
 * Function updates a list of heatpores (modified pores):
 * 
 * porecracksys	- pore system,
 * heatpores	- list of heatPores (modified pores).
 * 
 * Function returns error status.
*/
bool flowTools::updateHeatPores(fluidflowsystem& porecracksys, std::vector<heatPore>& heatpores, int coreNumber, int chunkNo)
{
	bool		err = false;
	int			size = (int)porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	pore		currPore;
	heatPore	currHeatPore;

	
	heatpores.clear();

	
	for (int i = 0; i < size; i++)
	{
		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);

		currHeatPore.modifyPore(currPore, porecracksys);
		heatpores.push_back(currHeatPore);
	}
	
	
	return err;
}


void flowTools::updateVelocitiesInHeatPores(fluidflowsystem& porecracksys, std::vector<heatPore>& heatpores, bool oldVelocity)
{
	for (int i = 0; i < porecracksys._poresysList[gridStatus::newGrid].getPoresNo(); i++)
		heatpores[i].generate_velocities_S2S(porecracksys, oldVelocity);
}



Real flowTools::getSaturationTemperature(Real pressure)
{
	Real	Ts = 0.0;
	Real	n3 = 0.10192970039326e-2;
	Real	n4 = 0.57254459862746e3;
	Real	n5 = 0.13918839778870e2;
	Real	pi = pressure / 1e6;
	
	
	Ts = n4 + sqrt( (pi - n5) / n3 );
	
	
	
	return Ts;
}



Real flowTools::getAreaCorossedByChannel(pore c0, pore c1, poreconnects duct, Real& aCos, Vector3r& effDuctVect)
{
	Real	area = 0.0;
	
	
	if (duct.ductBetween2Spheres)
	{
		area = duct.chWidth;
		aCos = 1.0;
		
		if (duct.chUPconnect == c1.pNumber)
			effDuctVect = Vector3r(duct.endPoint[0] - duct.startPoint[0], duct.endPoint[1] - duct.startPoint[1], 0.0);
		else
			effDuctVect = Vector3r(duct.startPoint[0] - duct.endPoint[0], duct.startPoint[1] - duct.endPoint[1], 0.0);
		
		return area;
	}
	
	
	
	Face_handle_2D	face_c0 = c0.poreFace;
	Face_handle_2D	face_c1 = c1.poreFace;
	int				indx = -1;
	
	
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

	

	Point_2D		ce_sp = face_c0->vertex( face_c0->ccw(indx) )->point();
	Point_2D		ce_ep = face_c0->vertex( face_c0->cw(indx) )->point();
	Vector3r		commonEdgeVector( ce_ep.x() - ce_sp.x(), ce_ep.y() - ce_sp.y(), 0.0 );
	Real			edgeLength = commonEdgeVector.norm();
	
	
	Point_2D		ce_center_point( (ce_sp.x() + ce_ep.x()) / 2.0, (ce_sp.y() + ce_ep.y()) / 2.0 );
	Vector3r		ductVector(duct.endPoint[0] - duct.startPoint[0], duct.endPoint[1] - duct.startPoint[1], 0.0);
	Vector3r		normToCommonEdge(0.0, 0.0, 0.0);
	Vector3r		normalizedNormToCommonEdge(0.0, 0.0, 0.0);
	Vector3r		normalizedDuctVector(0.0, 0.0, 0.0);
	Point_2D		testPoint;
	
	K::Triangle_2	triangle( face_c0 ->vertex(0)->point() , face_c0 ->vertex(1)->point() , face_c0 ->vertex(2)->point());

	Eigen::Transform <Real , 3, Eigen::Affine > t = Eigen::Transform <Real, 3, Eigen::Affine>::Identity();

	
	t.rotate(Eigen::AngleAxisd( M_PI/2.0 , Vector3r::UnitZ () ));
	normToCommonEdge = t * commonEdgeVector;

	testPoint = Point_2D(ce_center_point.x() + (0.005 * edgeLength) * normToCommonEdge[0], ce_center_point.y() + (0.005 * edgeLength) * normToCommonEdge[1]);

	if (triangle.has_on_bounded_side(testPoint))
		normToCommonEdge = (-1.0) * normToCommonEdge;


	normalizedNormToCommonEdge = normToCommonEdge;
	normalizedDuctVector = ductVector;
	normalizedNormToCommonEdge.normalize();
	normalizedDuctVector.normalize();

	aCos = fabs(normalizedNormToCommonEdge.dot(normalizedDuctVector));

	area = edgeLength;
	
	effDuctVect = (-1.0) * normalizedNormToCommonEdge;

	
	
	return area;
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
std::pair<Real, std::pair<Real, Vector3r>> flowTools::getBoundaryChannelData(pore poreI, Real& area, Real& aCos, Vector3r& effDuctVect)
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
	

	Real			sinus_kata_pomiedzy_kanalem_a_wspolnym_bokiem_trojkatow	= (boundVector.cross(chVector)).norm()/(boundVector.norm() * chVector.norm() );
	Real			_H														= edgeLength * sinus_kata_pomiedzy_kanalem_a_wspolnym_bokiem_trojkatow ;
	
	
	_L = chVector.norm();
	
	Vector3r		normalizedNormToBoundVector = normToBound;
	Vector3r		normalizedchVector = chVector;
	
	normalizedNormToBoundVector.normalize();
	normalizedchVector.normalize();
	
	aCos = fabs(normalizedNormToBoundVector.dot(normalizedchVector));
	
	area = edgeLength;
	
	effDuctVect = (-1.0) * normalizedNormToBoundVector;

	
	
	//                                                _H,                           _L,  channel's vector
	return std::pair<Real, std::pair<Real, Vector3r>>(_H, std::pair<Real, Vector3r>(_L, chVector));
}


} // end of namespace YADE
