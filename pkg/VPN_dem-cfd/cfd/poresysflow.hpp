/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/


#ifndef PORESYSFLOW_H
#define PORESYSFLOW_H

#include <string>
#include <utility>
#include <ios>

#include <lib/serialization/Serializable.hpp>
#include <fstream>
#include <iostream>

#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/fluidflowsystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/errmess.hpp>
#include <pkg/VPN_dem-cfd/cfd/flowTools.hpp>
#include <pkg/VPN_dem-cfd/cfd/flowSolvers.hpp>
#include <pkg/VPN_dem-cfd/heat/energySolvers.hpp>
#include <pkg/VPN_dem-cfd/heat/heatPore.hpp>
#include <pkg/VPN_dem-cfd/crackfinder/crackFinder.hpp>


#include <boost/smart_ptr/shared_ptr.hpp>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Polygon_2_algorithms.h>
#include <CGAL/Polygon_2.h>
#include <CGAL/intersections.h>



namespace yade { // Cannot have #include directive inside.


class poresysflow: public Serializable
{

public:
    virtual ~poresysflow();

	
    /* FLUID FLOW PUBLIC MEMBERS ******************************************** */
    enum solverType
    {
            explicitSolver,
            implicitSolver,
            autoSolver
    };
	
    /* Fluid properties */
    Real liquidKf;								/* Liquid bulk modulus = 2.2 GPa */
    Real liquidCf;								/* compressibility of liquid */
    Real liquidMi;								/* Liquid dynamic viscosity, Pa s */
    Real liquidRo_ref;							/* Liquid reference fluid density, kg/m3 */
    Real liquidInterfacialTension;				/* Liquid iterfacial tension (N/m) */
    Real liquidContactAngle;					/* Liquid contact angle  (deg) */
    Real liquidMaxCapillaryAperture;            /* Maximum value of aperture of capillary  (m) */
    Real liquidMinCapillaryAperture;            /* Minimum value of aperture of capillary  (m) */
    Real P_ref;									/* reference Pressure */
    Real liquidCriticalTemperature;				/* critical temperature of liquid (K), (default value is for water) */
    Real liquidCriticalPressure;				/* critical pressure of liquid (MPa), (default value is for water) */
    Real liquidAcentricCoefficient;				/* acentric coefficient of liquid (-), (default value is for water) */
    Real liquidMolecularWeight;					/* Molecular weight of liquid  (kg/kmol). (Default is water) */
    Real fluidRefrenceTemperature;				/* Homogeneous fluid: reference temperature for enthalpy (K). */
    Real liquidThemalCoefficient;				/* heat transfer coefficient of liquid (W/(m K) */
    Real liquidSpecificHeat;					/* specific heat if liquid (constant pressure) (J/(kg K) */

    bool gasEOS_IdealGas_model;					/* true - solver will use Equation of State for Ideal Gas, false solver will use Equation of State for Real Gas (Peng-Robinson) for gas and barotropic fluid model*/
    bool fullEOSmodel;							/* apply full model of real gas for both phases (heat transfer)? false - for gas phase Real Gas model and for liquid phase barotropic fluid model, true - for gas and liquid phase Real Gas model. */
	
    Real gasMi;									/* Liquid dynamic viscosity, Pa s */
    int ND_ND;									/* Problem dimension */
    Real gasMolecularWeight;					/* molecular weight of gas (kg/kmol) */
    Real gasConstant;							/* gas constant */
    Real operatingTemperature;					/* operating temperature (K) */
    Real gasCompressFactor;						/* gas compressibility factor */
    Real gasCriticalTemperature;				/* critical temperature of gas (K), (default value is for air) */
    Real gasCriticalPressure;					/* critical pressure of gas (MPa), (default value is for air) */
    Real gasAcentricCoefficient;				/* accentric coefficient of gas (-), (default value is for air) */
    Real gasThemalCoefficient;					/* heat transfer coefficient of gas (W/(m K) */
    Real gasSpecificHeat;						/* specific heat if gas (constant pressure) (J/(kg K) */

    /* General data */
    bool includeCapillaryPressure;				/* Include capillary pressure? */
    bool use_SNAP_OFF_model;					/* is SNAP-OFF capillary model included? */
    bool isDebugToFile;							/* Does debug info write to file? */
    bool computePoreFluxes;						/* Pore fluxes on domain boundaries are to be computed: true - YES, false - NO */
    Real courantNumber;							/* Courant number */
    Real increasePeakFlowCoeff;					/* Inrease coefficient of flow intensity through the fracture leading (peak) channel S2S. */
    Real increaseUpStreamFlowCoeff;				/* Coefficient of flow intensity increase along the upstream path of channels T2T. */
    bool computeShearStresses;					/* true - compute shear stresses, false -do not compute shear stresses */
    Real velTimeDerivLimiter;					/* Max value of time derivative of max. velocity */
    bool updatePoreVolumes;						/* consider pore volumes increase at each time step */
    Real UpdatePoreVolLimit;					/* Limit of pore volume change at 1 time-step = volume change / pore vlolume */
    bool includeEnegyEquation;					/* variable sets whether include Energy Equation into the solution: true - include, false - don't include */
    Real channelT2TapertureCoeff;				/* Correction coefficient in equation of hydraulic aperture for the flow between 2 triangles, [-]. Its value shoud be calibrated. */
	Real heatCorrectCoeff;						/* correction coefficient (Volume of sphere/Volume of cylinder). Default value is 1.0 - no correction */
	bool heatBCinPoreVolume;					/* boundary condition can be assigned to pore edge or to pore volume. If true BC is assigned to pore volume, if false BC is assigned to pore edge. */
	bool heatEnergyMatPropCurrent;				/* Material properties in energy conservation equation for current time step. If true - material properties in energy cons. eq. for current phases fractions, if false - for previous time step. */

    /* WRITE RESULTS TO FILE */
    bool writeMultiResFiles;					/* The results must be written to one file per iteration. No - false, Yes - true. */
    bool writeFluxesResults;					/* What is to be written to file? All reesults - false, only fluxes (Darcy test) - true. */
    bool writeBasicResults;						/* Are the basic results to be written to file? */
    bool writePrincFlowPath;					/* Is the priciple flow path to be written to results file? Yes - true, No - false */
    std::string writeFilePath;					/* Directory for results files */
    bool writeResultsToVTUfile;					/* if YES write results to VTU file */
    bool writeMainPathTrackerToFile;			/* true - if you want to write to file how main flow path is generated */
	bool writeCrackPathFinderResultsTofile;		/* Do you want to write Crack PathFinder results to file? No - false, Yes - true. */
    int totalIncNumber;
    bool remeshingControlLogged;				/* write results only just after remeshing */


    // Support for fluxBC boundary conditions
    bool fluxBCcontrolled;						/* If prescribed fluid volumetric flux is defined as BC, it can be controlled
                                                 * that pressure can't exceed maximum value. true - controlled, false - do not control pressure */
    Real fluxBCmaxPressure;						/* Maximum value of pressure in pores with prescribed flux defined */
    Real fluxBCpressureHisteresis;				/* Value of pressure deviation in respect to maximum value */

    /* FLUID BOUNDARY CONDITIONS */
    std::vector<Vector3r> startPointsBC;		/* Coordinates of boundary start points */
    std::vector<Vector3r> endPointsBC;			/* Coordinates of boundary end points */
    std::vector<std::string> typesBC;			/* Types of boundary conditions */
    std::vector<std::string> isMainFlowPath;	/* Is boundary condition main flow path: yes - is main flow path, no - isn't mainflow path */

    /* HEAT BOUNDARY CONDITIONS */
    std::vector<Vector3r> startPointsHeatBC;	/* Coordinates of boundary start points */
    std::vector<Vector3r> endPointsHeatBC;		/* Coordinates of boundary end points */
    std::vector<std::string> BCthermalTypes;	/* Thermal boundary conditions type for each start-end line: noBC (adiabatic), temperatureBC, heatfluxBC, convectiveBC */
    std::vector<Real> BCthermalValue;			/* thermal boundary conditions value */
    std::vector<Real> BCthermalAirTemperature;	/* Convective boundary conditions - temperature of ambient air (K) */
    std::vector<Real> BCthermalConvectiveCoeff;	/* Convective boundary conditions - convective heat transfer coefficient (W/(m2K)) */


    std::set<int> channelsOnPath;				/* List of all channels on main flow paths */
    Real boundaryFreePermeability;				/* Rock permeability for free boundary conditions. */

    /* Main object of pores and cracks system */
    fluidflowsystem porecracksys;
	
    Real maxVel_Qphase;
    Real maxVel_Pphase;
    Real maxVelS2S_Qphase;
    Real maxVelS2S_Pphase;
    Real maxVelT2T_Qphase;
    Real maxVelT2T_Pphase;
    Real maxPoreVelocity;
    Real maxReNumberQ;
    Real maxReNumberP;
    Real maxReNumberFluid;
    Real minChennelLength;
    Real maxCapillaryPressure;					/* Maximum value of capillary pressure */
    Real fractPrecision;						/* Precision value of computing liquid fraction */
    int  fractRoundOrder;						/* Precision order in rounding liquid fraction value */
    Real maxFreeBCflux;
    bool isPerformanceProfilerON;

    // ILL triangles detection
    bool illTrianglesDetect;					/* detect ill triangles? true - detect, false - do not detect */
    Real illTrianglesTreshold;					/* skewness treshold to decide when triangle is ILL */
    Real illTrianglesVolumeTreshold;			/* volume treshold to decide when triangle is ILL */


    bool isQuietMode;
    Real avgDiameter;
    Real porosity;
    Real maxGradPressure;						/* Maximum pressure gradient */


    // PATH FINDER SETTINGS
    bool pathfinderCriterion_global_local;		/* true - length and main flow path vetor are computed for total current flow path, false - length and main flow path vetor are computed for cleared zero values of start point. */
    Real pathFinder_circle_coeff;				/* pathFinder_circle_coeff * max. specimen dimension = radius of circle in which pathFinder is to be searching the main flow path */
	Real pathFinder_bottom_circle_coeff;		/* CRACK PREDICTION MODE: pathFinder_bottom_circle_coeff * max. specimen dimension = radius of circle in which crack_pathFinder is to be searching the start points. */
	bool pathFinder_vertical_limits;				/* true - the crack search limits are vertical, false - the crack search limits are horizontal */
    Real lengthWeightValue;						/* Weigth of path distance in sniffer */
	bool run_in_DEM_THM_mode;


    // PARRALEL SETTINGS
    int coresNumber;							/* Maximum number of cores in parallel mode */
    int chunkNo;								/* Maximum number of chunks in parallel mode */
    /* ********************************************************************** */






    /* HEAT TRANSFER PUBLIC MEMBERS ***************************************** */
    Real initFluidTemperature;					/* initial value of fluid temperature */
    Real initSpheresTemperature;				/* initial value of spheres temperature */
    /* ********************************************************************** */

	
	
	
	
	
    /* FLUID FLOW PUBLIC METHODS ******************************************** */
    std::pair<bool, Real> runSimulation(Real, Real, Real, bool, Real, std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/> >&);
    bool initPoreSystem(Real, Real, Real);
    void setRunMode(int);
    void reopenDebugFile();
    void closeDebugFile();
    void initResultsFile();
    void closeResultsFile();
    void openFluxBCresultsFile();
    void closeFluxBCresultsFile();
    void setResToFile(bool);
    void setResToSkip(int);
    /* ********************************************************************** */





    /* HEAT TRANSFER PUBLIC METHODS ***************************************** */
    bool initCellSystem(Real);
    /* ********************************************************************** */
	
	

    YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
    ( // Class
        poresysflow
        , // Base
        Serializable
        , // Doc
        "poresysflow"
        , // Attrs
        //((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
        , // Init        ← incializator () : zmienna(wartość)
        , // Ctor        ← ciało konstruktora
        _isEnvInitiated = false;
        _dTime = 0.0;
        P_ref = 0.0;
        gasMi = 0.0;
        ND_ND = 2;
        _opMode = runMode;
        isDebugToFile = false;
        solutionResult = flowTools::solveSuccess;
        _simulTime = 0.0;
        _incNumber = 0;
        maxVel_Qphase = 0.0;
        maxVel_Pphase = 0.0;
        maxVelS2S_Qphase = 0.0;
        maxVelS2S_Pphase = 0.0;
        maxVelT2T_Qphase = 0.0;
        maxVelT2T_Pphase = 0.0;
        maxReNumberQ = 0.0;
        maxReNumberP = 0.0;
        maxReNumberFluid = 0.0;
        minChennelLength = 1e20;
        velTimeDeriv = 0.0;
        velTimeDerivLimiter = 1e8;
        prevMaxVelocity = 0.0;
        fluxBCdefined = false;
        maxCapillaryPressure = 0.0;
        isFreeBC = false;
        maxSpecLength = 0.0;
        avgPoreCircumference = 0.0;
        illTrianglesDetect = false;
        illTrianglesTreshold = 0.0;
        totalIncNumber = 0;
        avgPoreVolume = 0.0;
        isQuietMode = false;
        fullEOSmodel = false;
        , // Py
    )

    DECLARE_LOGGER;

private:

    /* FLUID FLOW PRIVATE MEMBERS ******************************************* */
    Real														_initialPressure;
    Real														_psFillRate;
    bool														_isEnvInitiated;
    Real														_dTime;					/* time step */
    long int													_incNumber;				/* increment number */
    errmess														errM;
    int															_opMode;
    flowTools::solMessageType									solutionResult;
    bool														_writeResultsToFile;	/* Are the computing results to be written to file */
    int															_writeResIterToSkip;	/* Number of iterations to skip writing results to file */
    Real														_simulTime;				/* Total time of simulation (s) */
    int															skippedIter = 0;
    Real														velTimeDeriv;			/* Time derivative of max. velocity */
    Real														prevMaxVelocity;		/* value of the previous maximum velocity */
    char														errBuffor[250];
    Real														maxSpecLength;
    bool														isFreeBC;
    Real														avgPoreCircumference;
    Real														avgPoreVolume;


    std::ofstream												_debugFile;
    std::ofstream												_fileToWriteResults;
    std::ofstream												_fileToWriteVTUresults;
    std::ofstream												_errorFile;
    std::ofstream												_fluxBCfile;
    std::vector< std::pair< int, Real > >						boundFluxesList;
    std::map< int, std::vector< int > >							pairsBoundPore;			/* vector of pairs: boundary number, vector of pore numbers in boundary */
	
    /* SOLVERS DEFINITIONS */
    Eigen::VectorXd												vectorX;				/* vector of new pressures in pores */
	Eigen::VectorXd												vectorAlfaQ;			/* vector of new alfa Q in pores */
	Eigen::VectorXd												vectorT;				/* vector of new temperatures in pores */
	Eigen::VectorXd												vectorE;				/* vector of new energies in pores */
	Eigen::VectorXd												arch_vectorX;			/* achive version (old values) of vector of new pressures in pores */
	Eigen::VectorXd												arch_vectorAlfaQ;		/* achive version (old values) of vector of new alfa Q in pores */
	Eigen::VectorXd												arch_vectorT;			/* achive version (old values) of vector of new temperatures in pores */
	Eigen::VectorXd												arch_vectorE;			/* achive version (old values) of vector of new energies in pores */

	
    std::vector<Real>											filledPoresVolumes;
    std::vector< std::multimap< int, std::pair< int, Real > > >	new_to_old_PoresMap;
    std::vector< std::multimap< int, Real > >					new_to_old_CellsMap;
    bool														fluxBCdefined;
	

    std::vector< std::vector< std::pair< int, int >  > >		copy_allStreamPaths;	/* copy of all stream paths */
    pore														originStartPathBCpore;

    std::vector< Eigen::Vector3d >								firstIterStartPoint;
    pore														firstIterStartPore;
    int															timeMarker_1;


    flowTools													ftools;
    flowSolvers													fsolvers;
    energySolvers												esolvers;
	crackFinder													cfinder;

    std::vector< heatPore >										heatpores;
    /* ********************************************************************** */
	
	
	
	
	
    /* FLUID FLOW PRIVATE METHODS ******************************************* */
    bool							checkFluidFlowSystem(Real);
    flowTools::solMessageType		solveFluidFlowEquations(bool, Real, Real);
    bool							transformResultsInPoresFromOldGridToNewGrid(fluidflowsystem& porecracksys, int, int);
    bool							transformResultsInSpheresFromOldGridToNewGrid(fluidflowsystem& porecracksys, int coresNumber, int chunkNo);
    bool							computePoreFluxesOnBoundaries(std::map< int, std::vector< int > >&, std::vector< std::pair< int, Real > >&);
    void							writeCompResultsToFile();
    void							writeControlFluxBClog();
    Real							computeAvgFlux(int, std::map< int, std::vector< int > >&);
    Real							computeFlux(pore);
    int								getEdgeNoParallelToBoundary(int, std::vector< Eigen::Vector3d >);
    void							initErrorFile();
    void							adjustFluxBC();
    int								perfomanceProfiler(std::string, int);
    bool							check_NEW_PoresInPoreSystem(fluidflowsystem&);
    void							check_NEW_SpheresInSphereSystem();

    /* SOLVERS */
    flowTools::solMessageType		runFluidFlowExplicitSolver(int, bool, Real, Real);
    flowTools::solMessageType		runEnergyExplicitSolver(int, Real, Real, bool);
    void							setMinMaxValuesToSolvers();
    void							getMinMaxValuesFromSolvers();
    void							computeAdditionalVariables();
    void							computeFluxesOnBoundaries(std::map< int, std::vector< int > >&, std::vector< std::pair< int, Real > >&);
    std::pair<bool, Real>			solveEquations(bool, Real, Real);
    std::pair<bool, Real>			setInitialValues(int);
    void							checkingPoresEvolution(int);
    std::pair<bool, Real>			transformResults(int, fluidflowsystem&, int, int);
	Real							getMAXtimestep(int);
	void							storecurrentSolverResults();
    /* ********************************************************************** */



    /* HEAT TRANSFER PRIVATE METHODS **************************************** */
    flowTools::solMessageType		solveEnergyEquation(Real, Real, bool);
    /* ********************************************************************** */
};

REGISTER_SERIALIZABLE(poresysflow);

} // end of namespace YADE

#endif	// PORESYSFLOW_H

