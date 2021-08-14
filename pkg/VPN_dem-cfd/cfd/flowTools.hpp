/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#ifndef FLOWTOOLS_HPP
#define FLOWTOOLS_HPP

#include <lib/serialization/Serializable.hpp>
#include <vector>
#include <boost/smart_ptr/shared_ptr.hpp>
#include <boost/tuple/tuple_comparison.hpp>

#include <fstream>
#include <iostream>
#include <string>

#include <Eigen/Sparse>
#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>

#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>
#include <pkg/VPN_dem-cfd/cfd/errmess.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/fluidflowsystem.hpp>
#include <pkg/VPN_dem-cfd/heat/heatPore.hpp>



namespace yade { // Cannot have #include directive inside.

	
class flowTools: public Serializable
{
	
public:

	virtual ~flowTools();
	
	
	/* ******************************************************************************************** */
	/* PUBLIC MEMBERS *************************************************************************** */
	enum solutionResultType
	{
		solveSuccess,
		solveNotConverged,
		solveError
	};
	
	enum fluidType
	{
		gas,
		liquid
	};
	
	enum alfaQprocessType
	{
		transformation,
		solvers
	};
	
	typedef solutionResultType solMessageType;
	
	/* Fluid properties ************************************************************************* */
	bool gasEOS_IdealGas_model;					/* true - solver will use Equation of State for Ideal Gas, false - solver will use for gas Equation of State for Real Gas (Peng-Robinson) and baratropic fluid model for liquid */
	bool fullEOSmodel;							/* true - solver will use for gas Equation of State for Real Gas (Peng-Robinson) and baratropic fluid model for liquid, false - solver will use for gas Equation of State for Real Gas (Peng-Robinson) and baratropic fluid model for liquid */
	
    Real liquidKf;								/* Liquid bulk modulus = 2.2 GPa */
    Real liquidCf;								/* compressibility of liquid */
    Real liquidMi;								/* Liquid dynamic viscosity, Pa s */
    Real liquidRo_ref;							/* Liquid reference fluid density, kg/m3 */
	Real liquidInterfacialTension;				/* Liquid iterfacial tension (N/m) */
	Real liquidContactAngle;					/* Liquid contact angle  (deg) */
	Real liquidMaxCapillaryAperture;			/* Maximum value of aperture of capillary  (m) */
	Real liquidMinCapillaryAperture;			/* Minimum value of aperture of capillary  (m) */
    Real P_ref;									/* reference Pressure */
	Real liquidCriticalTemperature;				/* critical temperature of liquid (K), (default value is for water) */
	Real liquidCriticalPressure;				/* critical pressure of liquid (MPa), (default value is for water) */
	Real liquidAcentricCoefficient;				/* acentric coefficient of liquid (-), (default value is for water) */
	Real liquidMolecularWeight;					/* Molecular weight of liquid  (kg/kmol). (Default is water) */
	
	Real fluidRefrenceTemperature;				/* Homogeneous fluid: reference temperature for enthalpy (K). */
	
    Real gasMi;									/* gas dynamic viscosity, Pa s */
	Real gasMolecularWeight;					/* molecular weight of gas phase (kg/kmol) */
	Real gasConstant;							/* gas constant */
	Real operatingTemperature;					/* operating temperature (K) */
	Real gasCompressFactor;						/* gas compressibility factor */
	Real gasCriticalTemperature;				/* critical temperature of gas (K), (default value is for air) */
	Real gasCriticalPressure;					/* critical pressure of gas (MPa), (default value is for air) */
	Real gasAcentricCoefficient;				/* accentric coefficient of gas (-), (default value is for air) */
	
	/* Basic data ******************************************************************************* */
	Real _initialPressure;
	Real _psFillRate;
	Real increasePeakFlowCoeff;
	Real increaseUpStreamFlowCoeff;
	std::string writeFilePath;					/* Directory for results files */
	Real fractPrecision;						/* Precision value of computing liquid fraction */
	int  fractRoundOrder;						/* Precision order in rounding liquid fraction value */
	bool isQuietMode;
	bool writeMainPathTrackerToFile;			/* true - if you want to write to file how main flow path is generated */
	bool pathfinderCriterion_global_local;		/* true - length and main flow path vetor are computed for total current flow path, false - length and main flow path vetor are computed for cleared zero values of start point. */
	Real pathFinder_circle_coeff;				/* pathFinder_circle_coeff * max. specimen dimension = radius of circle in which pathFinder is to be searching the main flow path */
	
	int coresNumber;							/* Maximum number of cores in parallel mode */
	/* ******************************************************************************************** */
	
	
	/* Heat transfer ****************************************************************************** */
	bool includeEnegyEquation;					/* whether include energy equation */
	Real initFluidTemperature;					/* initial value of fluid temperature */
	Real initSpheresTemperature;				/* initial value of spheres temperature */
	bool heatBCinPoreVolume;					/* boundary condition can be assigned to pore edge or to pore volume. If true BC is assigned to pore volume, if false BC is assigned to pore edge. */
	/* ******************************************************************************************** */
	/* ******************************************************************************************** */
	
	
	
	/* PUBLIC METHODS ***************************************************************************** */
	
	bool										checkILLducts(gridStatus, fluidflowsystem&);
	void										update_volumes_in_pores(fluidflowsystem&);
	void										detectIllPores(fluidflowsystem&, Real, Real, Real, int, std::ofstream&, int, int);
	void										detectIllCells(fluidflowsystem&, Real, Real, int, std::ofstream&, int, int);
	Real										compAvgFluidVelocity(fluidflowsystem&, Real);
	void										computeAvgPressure_In_Channels(int, int, fluidflowsystem&, std::ofstream&);
	
	Real										getGasPhaseDensity(Real);
	Real										getLiquidPhaseDensity(Real);
	
	
	Real										getGasPhaseDensity_RealGas_full(Real, Real);
	Real										getLiquidPhaseDensity_RealGas_full(Real, Real);
	Real										getLiquidPhaseDensity_RealGas(Real, Real);
	std::pair<Real, Real>						getFluidPhasesDensities(Real, Real);
	
	
	void										rewriteData_From_OLDGRID_Next_to_NEWGRID_Prev(fluidflowsystem&);
	void										modify_dV_in_pores(int, fluidflowsystem&);
	
	bool										updateBoundCondInPoresAndCells(fluidflowsystem&);
	bool										updateMaterialProperties(fluidflowsystem&, bool);
	
	
	std::pair<bool, Real>						getMassFlowCorrectionFactor(pore, poreconnects);
	Real										getCorrectionFactor(Real, poreconnects, pore);
	
	bool										updatePressuresFromSolution(Real, fluidflowsystem&, int, std::ofstream&, Eigen::VectorXd&, Eigen::VectorXd&);
	bool										updateTemperatureAndEnergyFromSolution(fluidflowsystem&, int, std::ofstream&, Eigen::VectorXd&, Eigen::VectorXd&);
	
	std::pair< bool, Eigen::Vector3d >			getIntersecPoint_2_Segements(Eigen::Vector3d, Eigen::Vector3d, Eigen::Vector3d, Eigen::Vector3d);
	
	
	boost::tuple<int, Real, Real, Real, Real, Real> getAvgVariables(pore, fluidflowsystem&);
	
	
	std::pair<Real, Real>						increaseFlux(poreconnects, Real, Real);
	std::pair<Real, Real>						increaseFlux(Real, Real);
	void										writeToErrorFile(char [], std::ofstream&);
	
	
	std::pair<bool, Real>						compAlfaQ(int, Real, Real, Real, Real, Real, Real, Real, Real, std::ofstream&, Real);
	std::pair<bool, Real>						compTransAlfaQ(int, Real, Real, Real, Real, std::ofstream&);
	std::pair<bool, Real>						compAlfaQ_RealGas(alfaQprocessType, pore, Real, Real, Real, Real, Real, Real, Real, Real, Real, Real);
	std::pair<bool, Real>						compAlfaQ_RealGas_full(alfaQprocessType, pore, Real, Real, Real, Real, Real, Real, Real, Real, Real, Real);
	
	Real										roundAlfaQ(Real);
	
	
	bool										transformOldPoresToNewPore(int,
																std::multimap< int,
																std::pair< int, Real> >,
																Real,
																int,
																std::ofstream&,
																fluidflowsystem&,
																std::ofstream&,
																Real);
	
	bool										transformOldCellsToNewCell(
																int newCell_ID,
																std::multimap< int, Real > cellRange,
																Real avgCellVol,
																int _opMode,
																std::ofstream& _debugFile,
																fluidflowsystem& porecracksys,
																std::ofstream& _errorFile);
	
	
	
	bool										generateFlowPaths(fluidflowsystem&
																, std::vector< Eigen::Vector3d >&
																, std::vector< std::vector< std::pair< int, int >  > >&
																, int
																, std::ofstream&
																, long int
																, std::ofstream&
																, Real
																, std::vector<Vector3r> startPointsBC
																, std::vector<Vector3r> endPointsBC
																, std::vector<std::string> isMainFlowPath
																, std::set<int>& channelsOnPath
																, Real specimenMaxSize);
	
	std::pair< bool, Eigen::Vector3d >			getIntersecPoint_1_Segement_Point(Eigen::Vector3d, Eigen::Vector3d, Eigen::Vector3d);
	Eigen::Vector3d								getNormVectToEdge(pore, int, std::vector<Vector3r>, std::vector<Vector3r>);
	Vector3r									getVectorNormalToBoundary(pore);
	Vector3r									getVectorOpositNormalToCrossedEdge(pore, Vector3r);
	
	Real										computePressure(fluidType fluid, Real, Real);
	Real										computePressure_IdealGas(fluidType, Real, Real);
	Real										computePressure_RealGas(fluidType, Real, Real);
	Real										computePressure_RealGas_full(fluidType, Real, Real);
	
	
	
	bool										updatePoreNeighbores(fluidflowsystem& porecracksys);
	bool										updateHeatPores(fluidflowsystem&, std::vector<heatPore>&, int, int);
	void										updateVelocitiesInHeatPores(fluidflowsystem&, std::vector<heatPore>&, bool);
	void										checkNeighbors(fluidflowsystem& porecracksys, std::ofstream&);
	
	Real										getSaturationTemperature(Real);
	Real										getAreaCorossedByChannel(pore, pore, poreconnects, Real&, Vector3r&);
	std::pair<Real, std::pair<Real, Vector3r>>	getBoundaryChannelData(pore, Real&, Real&, Vector3r&);
	/* ******************************************************************************************** */
	
	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
	( // Class
		flowTools
		, // Base
		Serializable
		, // Doc
		"flowTools"
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
			maxPathSniffer = 10000;
			maxCheckPath = 40;
			alfaQ_Limit = 0.25;
		, // Py
	)

	DECLARE_LOGGER;
		
		
private:
	
	bool										findBoundaryPores(fluidflowsystem&, std::vector< Eigen::Vector3d >&, std::vector<Vector3r>, std::vector<Vector3r>, std::vector<std::string>, std::vector< Eigen::Vector3d >&);
	bool										findPrincipleFlowVector(int, pore, std::vector< Eigen::Vector3d >&, std::vector<Vector3r>, std::vector<Vector3r>, std::vector< Eigen::Vector3d >&);

	
	std::pair< int, int >						getStartChannel(int, fluidflowsystem&, std::vector< Eigen::Vector3d >&, const std::vector< Eigen::Vector3d >&);
	Real										getDuctAngle(int, poreconnects, int, const std::vector< Eigen::Vector3d >&);
	Eigen::Vector3d								getDuctVector(poreconnects, int);
	bool										is_inside_bounding_box(poreconnects, Point_2D, Real);
	bool										exist_in_streamPath(int, std::vector<std::pair<int, int>>&);
	
	bool										pathFinder(int, long int, std::pair< int, int >, std::vector< std::vector< std::pair< int, int >  > >&, fluidflowsystem&, Real,
															std::set<int>&, Real, const std::vector< Eigen::Vector3d >);
	void										sniffer(int, std::pair< int, int >&, int, fluidflowsystem&, Real, std::vector<std::pair<int, int>>&, bool&, Real, const std::vector< Eigen::Vector3d >, bool&, std::set<int>&);
	void										checkPath(int, int, int&, int&, fluidflowsystem&, Eigen::Vector3d&, Real&, Real, bool&, Real, Point_2D, std::set<int>&, const std::vector< Eigen::Vector3d >,std::set<int>&);

	void										setPeakConnection(fluidflowsystem& , std::set<int>&, std::vector<std::pair<int, int>>&);
	
	std::pair<Real, Eigen::Vector3d>			getRealPathData(fluidflowsystem&, std::vector<std::pair<int, int>>&);
	
	long double									polynomialNewtonSolver_alfaQ(alfaQprocessType, long double, long double, long double, long double, long double, long double, long double);
	long double									polynomialNewtonSolver_alfaQ_full(alfaQprocessType, long double, long double, long double, long double, long double, long double, long double, long double, long double);
	

	char										errBuffor[250];
	int											maxPathSniffer;
	int											maxCheckPath;
	std::ofstream								debugPathFiner;
	Real										alfaQ_Limit;
};


REGISTER_SERIALIZABLE(flowTools);

} // end of namespace YADE

#endif /* FLOWTOOLS_HPP */

