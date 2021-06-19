/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */

/* 
 * File:   energySolvers.hpp
 * Author: mkrzacze
 *
 * Created on June 19, 2020, 1:58 PM
 */

#ifndef ENERGYSOLVERS_HPP
#define ENERGYSOLVERS_HPP


#include <limits>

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
#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>
#include <pkg/VPN_dem-cfd/heat/heatPore.hpp>



namespace yade { // Cannot have #include directive inside.


class energySolvers: public Serializable
{
public:

	virtual ~energySolvers();
	
	
	/* PUBLIC MEMBERS *************************************************************************** */
	
	bool illTrianglesDetect;
	bool includeCapillaryPressure;
	
	
	/* EOS MODEL */
	bool gasEOS_IdealGas_model;					/* true - solver will use Equation of State for Ideal Gas, false - solver will use for gas Equation of State for Real Gas (Peng-Robinson) and baratropic fluid model for liquid */
	bool fullEOSmodel;							/* true - solver will use for gas Equation of State for Real Gas (Peng-Robinson) and baratropic fluid model for liquid, false - solver will use for gas Equation of State for Real Gas (Peng-Robinson) and baratropic fluid model for liquid */
	
	
	/* GAS PROPERTIES */
	Real gasMi;
	Real gasCompressFactor;
	Real operatingTemperature;
	Real gasMolecularWeight;
	Real gasConstant;
	Real gasCriticalTemperature;				/* critical temperature of gas (K), (default value is for air) */
	Real gasCriticalPressure;					/* critical pressure of gas (MPa), (default value is for air) */
	Real gasAcentricCoefficient;				/* accentric coefficient of gas (-), (default value is for air) */
	Real gasThemalCoefficient;					/* heat transfer coefficient of gas (W/(m K) */
	Real gasSpecificHeat;						/* specific heat if gas (constant pressure) (J/(kg K) */
	
	
	/* LIQUID PROPERTIES */
	Real liquidMi;
	Real liquidKf;
	Real liquidRo_ref;
	Real P_ref;
	Real liquidMinCapillaryAperture;
	Real liquidMaxCapillaryAperture;
	Real liquidInterfacialTension;
	Real liquidContactAngle;
	Real liquidCriticalTemperature;				/* critical temperature of liquid (K), (default value is for water) */
	Real liquidCriticalPressure;				/* critical pressure of liquid (MPa), (default value is for water) */
	Real liquidAcentricCoefficient;				/* acentric coefficient of liquid (-), (default value is for water) */
	Real liquidMolecularWeight;					/* Molecular weight of liquid  (kg/kmol). (Default is water) */
	Real liquidThemalCoefficient;				/* heat transfer coefficient of liquid (W/(m K) */
	Real liquidSpecificHeat;					/* specific heat if liquid (constant pressure) (J/(kg K) */
	
	Real fluidRefrenceTemperature;				/* Homogeneous fluid: reference temperature for enthalpy (K). */
	
	Real channelT2TapertureCoeff;
	
	
	Real _psFillRate;
	Real _initialPressure;
	Real boundaryFreePermeability;
	bool updatePoreVolumes;
	
	
	
	Real initFluidTemperature;
	Real initSolidTemperature;
	
	Real avgDiameter;
	Real porosity;
	bool Runge_Kutta_correction;				/* If true, computes variables at time step n+1 using Runge-Kutta fourth order algorithm. */
	Real heatCorrectCoeff;						/* correction coefficient (Volume of sphere/Volume of cylinder). Default value is 1.0 - no correction */
	bool heatBCinPoreVolume;					/* boundary condition can be assigned to pore edge or to pore volume. If true BC is assigned to pore volume, if false BC is assigned to pore edge. */
	bool heatEnergyMatPropCurrent;				/* Material properties in energy conservation equation for current time step. If true - material properties in energy cons. eq. for current phases fractions, if false - for previous time step. */
	/* ******************************************************************************************** */
	
	
	
	/* PUBLIC METHODS ***************************************************************************** */
	flowTools::solMessageType energySolver_in_fluid(int _opMode, std::ofstream& _debugFile, Eigen::VectorXd& vectorT,
								Eigen::VectorXd& vectorE, fluidflowsystem& porecracksys, Real prev_dT,
								Real _dTime, std::ofstream& _errorFile, flowTools& ftools, std::vector< heatPore >& heatpores, int coresNumber, int chunkNo, bool skipTransformation);
	
	flowTools::solMessageType energySolver_in_solid(int _opMode, std::ofstream& _debugFile, Eigen::VectorXd& vectorT,
								Eigen::VectorXd& vectorE, fluidflowsystem& porecracksys, Real prev_dT,
								Real _dTime, std::ofstream& _errorFile, flowTools& ftools, int coresNumber, int chunkNo, bool skipTransformation);
	
	/* ******************************************************************************************** */
	
	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
	( // Class
		energySolvers
		, // Base
		Serializable
		, // Doc
		"energySolvers"
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		floatPrec = std::numeric_limits<Real>::epsilon() * 1e-10;
		minVelocity = 1e-6;
		, // Py
	)

	DECLARE_LOGGER;
		
		
		
private:
	
	enum flowdirType
	{
		from_c0,
		to_c0
	};
	
	enum gradTtype
	{
		advection,
		diffusion
	};
	
	enum dataType
	{
		previous,
		current
	};
	
	dataType		type_of_data;
	
	Real			floatPrec;
	Real			minVelocity;
	
	
	void			halt_on_error(string);
	void			waitForKeyboard();

	
	Real			diffusiveFlux_pore_to_pore(pore, pore, fluidflowsystem&);
	Real			diffusiveFlux_pore_to_boundary(pore, fluidflowsystem&);
	Real			diffusiveFlux_pore_to_cell(pore, cell, fluidflowsystem&);
	
	Real			diffusiveFlux_cell_to_cell(cell, cell, fluidflowsystem&);
	Real			diffusiveFlux_cell_to_pore(cell, pore, fluidflowsystem&);
	Real			diffusiveFlux_cell_to_boundary(cell, fluidflowsystem&);
	
	Real			distance_between_pore_centers(pore, pore);
	Real			distance_between_cells_centers(cell, cell);
	
	Real			distance_between_pore_center_and_edge(pore, int);
	Real			distance_between_cell_center_and_edge(cell, int);

	
	Vector3r		getScalarGradient_of_T_in_center_of_pore_advection(pore, heatPore, fluidflowsystem&, std::ofstream&, int);
	Vector3r		getScalarGradient_of_T_in_center_of_pore_diffusion(pore, fluidflowsystem&);
	Vector3r		getScalarGradient_of_T_in_center_of_cell(cell, fluidflowsystem&);
	
	flowdirType		getDirection(pore, int);
	flowdirType		getFlowDirection(pore, pore);
	
	
	
	// GENERAL METHODS
	Vector3r		getAreaNormalVector(Face_handle_2D, int);
	int				getVertexNumberOpositToCommonEdge(Face_handle_2D, Face_handle_2D);
	int				getVertexNumberOpositToBoundaryEdge(Face_handle_2D, Eigen::Vector3d, Eigen::Vector3d);
	
	
	
	Vector3r											getVelocityVector_vf_T2T(pore, pore, fluidflowsystem&, int, heatPore, int);
	boost::tuple<Vector3r, flowdirType, poreconnects>	getVelocityVector_vf_S2S(pore, pore, fluidflowsystem&, heatPore, int, std::vector< heatPore >&);
	
	Real			get_hf_coefficient(pore);
	Real			get_Tf_on_boundary_pore(pore, int);
	Real			get_Tf_on_boundary_cell(cell, int);
	Real			get_Tf_in_Interface(pore, cell);
	Real			get_Tf_between_2_cells(cell, cell);
	Real			get_Tf_pore_to_pore_S2S(pore, pore);
	
	Real			getAdvectiveFlux(pore, heatPore& mod_c0, int, fluidflowsystem&, flowTools&, std::vector< heatPore >&, int, std::ofstream&);
	Real			getDiffusiveFlux_fluid(pore, int, fluidflowsystem&);
	Real			getDiffusiveFlux_solid(cell, int, fluidflowsystem&);
	
	Real			getAvgTemperature_cell(cell, fluidflowsystem&);
	Real			getAvgTemperature_pore(pore, fluidflowsystem&);
	
	Real			getConvHeatTransfCoeff(pore);
	
	Real			getGradientLimiter_pore_temperature(pore, fluidflowsystem&, Real, int, gradTtype);
	int				getNeighbor_pos(pore, pore, pore::connectType);
};


REGISTER_SERIALIZABLE(energySolvers);

} // end of namespace YADE

#endif /* ENERGYSOLVERS_HPP */

