/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#ifndef FLOWSOLVERS_HPP
#define FLOWSOLVERS_HPP



#include <lib/serialization/Serializable.hpp>
#include <vector>
#include <boost/smart_ptr/shared_ptr.hpp>
#include <boost/tuple/tuple_comparison.hpp>

#include <fstream>
#include <iostream>

#include <Eigen/Sparse>
#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>

#include <pkg/VPN_dem-cfd/cfd/errmess.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/fluidflowsystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/flowTools.hpp>



namespace yade { // Cannot have #include directive inside.


class flowSolvers: public Serializable
{
public:

	virtual ~flowSolvers();
	
	
	/* PUBLIC MEMBERS *************************************************************************** */
	
	bool illTrianglesDetect;
	bool includeCapillaryPressure;
	bool use_SNAP_OFF_model;					/* is SNAP-OFF capillary model included? */
	bool gasEOS_IdealGas_model;					/* true - solver will use Equation of State for Ideal Gas, false - solver will use for gas Equation of State for Real Gas (Peng-Robinson) and baratropic fluid model for liquid */
	bool fullEOSmodel;							/* true - solver will use for gas Equation of State for Real Gas (Peng-Robinson) and baratropic fluid model for liquid, false - solver will use for gas Equation of State for Real Gas (Peng-Robinson) and baratropic fluid model for liquid */
	bool includeEnegyEquation;					/* variable sets whether include Energy Equation into the solution: true - include, false - don't include */
	
	
	Real liquidMinCapillaryAperture;
	Real liquidMaxCapillaryAperture;
	bool realGeomForCapillaryFlow;
	Real liquidInterfacialTension;
	Real liquidContactAngle;
	Real liquidCriticalTemperature;				/* critical temperature of liquid (K), (default value is for water) */
	Real liquidCriticalPressure;				/* critical pressure of liquid (MPa), (default value is for water) */
	Real liquidAcentricCoefficient;				/* acentric coefficient of liquid (-), (default value is for water) */
	Real liquidMolecularWeight;					/* Molecular weight of liquid  (kg/kmol). (Default is water) */
	
	Real fluidRefrenceTemperature;				/* Homogeneous fluid: reference temperature for enthalpy (K). */
	
	
	Real channelT2TapertureCoeff;
	Real liquidMi;
	Real gasMi;
	Real _psFillRate;
	Real _initialPressure;
	Real boundaryFreePermeability;
	bool updatePoreVolumes;
	Real liquidKf;
	Real liquidRo_ref;
	Real P_ref;
	Real gasCompressFactor;
	Real operatingTemperature;
	Real gasMolecularWeight;
	Real gasConstant;
	Real gasCriticalTemperature;				/* critical temperature of gas (K), (default value is for air) */
	Real gasCriticalPressure;					/* critical pressure of gas (MPa), (default value is for air) */
	Real gasAcentricCoefficient;				/* accentric coefficient of gas (-), (default value is for air) */

	Real maxVel_Qphase;
	Real maxVel_Pphase;
	Real maxVelS2S_Qphase;
	Real maxVelS2S_Pphase;
	Real maxVelT2T_Qphase;
	Real maxVelT2T_Pphase;
	Real maxReNumberQ;
	Real maxReNumberP;
	Real maxReNumberFluid;
	Real minChennelLength;
	
	Real initFluidTemperature;
	Real initSolidTemperature;
	
	Real avgDiameter;
	Real porosity;
	
	Real fractPrecision;						/* Precision value of computing liquid fraction */
	Real maxGradPressure;						/* Maximum pressure gradient */
	bool heatBCinPoreVolume;					/* boundary condition can be assigned to pore edge or to pore volume. If true BC is assigned to pore volume, if false BC is assigned to pore edge. */
	/* ******************************************************************************************** */
	
	
	
	/* PUBLIC METHODS ***************************************************************************** */
	
	flowTools::solMessageType					flow_solver(int, std::ofstream&, Eigen::VectorXd&, Eigen::VectorXd&, fluidflowsystem&, Real&, Real, Real, std::ofstream&,
																Real&, Real, Real&, flowTools&, bool, int, int);
	
	/* ******************************************************************************************** */
	
	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
	( // Class
		flowSolvers
		, // Base
		Serializable
		, // Doc
		"flowSolvers"
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora

		, // Py
	)

	DECLARE_LOGGER;
		
		
		
private:
	enum flowType
	{
		gas_only,
		liquid_only,
		multiphase,
		capillary
	};
	
	void channelDEBUGinfo(std::ofstream& _debugFile, int ductNo, int poreNo, flowSolvers::flowType flowRegime, Real _H, Real _L, Real totalDP, Real faceAlfaQ,
									Real massRateQ, Real massRateP, Real volFluxQ, Real volFluxP, Real tau_avg, Real capPressure, Real _P_dimless,
									Real _Ups, Real _ufi, Real _q_q, Real _q_p, Real _uqs, Real _ups, Real _uq_avg, Real _up_avg,
									Vector3r velocityVect, Real effVelocity, Real area, bool energysolver);
	
	void poreDEBUGinfo(std::ofstream& _debugFile, pore aPore, int indxI, Eigen::VectorXd& vectorX, Real newAlfaQ, Real alfaQ_I, Real sumMassRateQ, Real fluxBC,
								Real sumMassRateP, Real roI_Q, Real roI_Q_next, Real roI_P, Real roI_P_next, Vector3r gasVect, Vector3r liquidVect, Real freeVolFlux, Vector3r sumEffVelVect, bool energysolver, Real temperature);
	
	void									maxminVelocities(fluidflowsystem& porecracksys);
	Real									getAreaCorossedByChannel(Face_handle_2D, Face_handle_2D);
	Real									getThroatRadius(fluidflowsystem&, poreconnects, int);
	Real									dumpPressure(Real, Real);
	std::pair<bool, Real >					compNewAlfaQ(pore aPore, Real opTemperature, Real roI_Q, Real roI_P, Real pVolume_prev, Real pVolume_next,
															Real alfaQ_I, Real alfaP_I, Real sumMassRateQ, Real sumMassRateP, Real _dTime, flowTools& ftools, int indxI, std::ofstream& _errorFile);
	std::pair<Real, std::pair<Real, Real>>	compNewPressure(pore aPore, Real opTemperature, Real roI_Q, Real roI_P, Real pVolume_prev, Real pVolume_next,
														Real alfaQ_I, Real alfaP_I, Real sumMassRateQ, Real sumMassRateP, Real _dTime, flowTools& ftools, Real newAlfaQ);

};


REGISTER_SERIALIZABLE(flowSolvers);


} // end of namespace YADE

#endif /* FLOWSOLVERS_HPP */

