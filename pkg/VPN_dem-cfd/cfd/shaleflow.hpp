/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/


#ifndef SHALEFLOW_H
#define SHALEFLOW_H

#include <lib/serialization/Serializable.hpp>
#include <vector>
#include <boost/smart_ptr/shared_ptr.hpp>

#include <fstream>
#include <iostream>

#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/fluidflowsystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresysflow.hpp>
#include <pkg/VPN_dem-cfd/cfd/errmess.hpp>



namespace yade { // Cannot have #include directive inside.


class shaleflow: public Serializable
{
public:
    virtual ~shaleflow();

	
	poresysflow simFlowPoresys;

	/* PORES */
    bool setPoresNoInPoreSys(int, int);
    bool setPoreToPoreSys(int, int, Real, std::vector< Eigen::Vector3d >);
	bool setPoreToPoreSys(int, int, Face_handle_2D, Real, bool);
	bool setPoreToPoreSys(int, int, Face_handle_2D, Real, bool, Eigen::Vector3d, std::vector< Eigen::Vector3d >);
	bool setPoreToPoreSys(int, int, Face_handle_2D, Real, bool, int, Eigen::Vector3d, Eigen::Vector3d, Eigen::Vector3d, std::vector< Eigen::Vector3d >);
    bool setPoreToPoreSys(int, int, Face_handle_2D, Real, pore::pType, Real, std::vector< Eigen::Vector3d >);
	bool setPoreToPoreSys(int, int, Face_handle_2D, Real, pore::pType, Real, bool, std::vector< Eigen::Vector3d >);
	bool setPoreToPoreSys(int, int, Face_handle_2D, Real, pore::pType, Real, bool, int, Eigen::Vector3d, Eigen::Vector3d, Eigen::Vector3d, std::vector< Eigen::Vector3d >, Real, bool);
    bool isPoreFilled(int, int);
    Real getPoreAvgPressure_prev(int, int);
	Real getPoreAvgPressure_next(int, int);
    Real getPoreVolume(int, int);
	Real getPoreFilledVolume_prev(int, int);
	Real getPoreFilledVolume_next(int, int);
	Real getPoreFilledPercent_prev(int, int);
	Real getPoreFilledPercent_next(int, int);
    int getPoresNoInPoreSys(int);
	pore getPoreAccess(int, int);
	void setPrevPoresToPore(int, int, int, Real, pore::pEvolType);
	Real getOldPorePercVolumeTransf(int, int);
	Real getOldPoresVolumeInPore(int, int);
	Real getPoreLiqPhase_next(int, int);
	void updatePoreBC(int, int, Real, bool);
	void updatePoreThermalBC(int, int, pore::thermalBCtype, Real, Real, Real);
	
	void update_dVol(int, int, Real, Real, std::vector< Eigen::Vector3d >);
	pore::pType getPoreBC(int, int);
	Vector3r getGasVelVector(int, int);
	Vector3r getLiquidVelVector(int, int);
	Vector3r getVelocityVector(int, int);
	Vector3r getEffectiveVelocityVector(int, int);
	Real getGasRe(int, int);
	Real getLiquidRe(int, int);
	Real getCapillaryPressure_next(int, int);
	Real getFluidRe(int, int);
	void setPoreNeighbors(int, int, std::vector< std::pair<int, pore::connectType> >);
	void setPoreHeatProperties(int, int, Real, Real, Real, Real);
	
	Real getPoreTemperature(int, int);
	Real getPoreEnergy(int, int);
	Real getCellTemperature(int, int);
	Real getCellEnergy(int, int);
	
	void setGasEOS_model_Ideal(bool);
	
	void setLiquidCriticalTemperature(Real);
	void setLiquidCriticalPressure(Real);
	void setLiquidAcentricCoefficient(Real);
	void setGasCriticalTemperature(Real);
	void setGasCriticalPressure(Real);
	void setGasAcentricCoefficient(Real);
	void setLiquidMolecularWeight(Real);
	void setFluidReferenceTemperature(Real);
	void setLiquidSpecificHeat(Real);
	void setLiquidThemalCoefficient(Real);
	void setGasSpecificHeat(Real);
	void setGasThemalCoefficient(Real);
	Real getGasDensityInPore(int, int);
	Real getLiquidDensityInPore(int, int);
			
	
	/* DUCTS */
    bool setConnectionsNoInPoreSys(int, int);
    bool setPoreToPoreConnection(int, int, int, int, Real, Real, bool, Real, Real, Real);
	bool setPoreToPoreConnection(int, int, int, int, Real, Real, Eigen::Vector3d, Eigen::Vector3d, bool, Real, Real, Real);
	bool updatePoreToPoreConnection(int, int, Real, Real, Real, Real);
    int getConnectionsNoInPoresys(int);
	Real getConnectionAvgPressure_next(int, int);
	Real getConnectionAvgPressure_prev(int, int);
	Real getAvgShearStress_next(int, int);
	Real getAvgShearStress_prev(int, int);
	void setIncreasePeakFlowCoeff(Real);
	void setIncreaseUpStreamFlowCoeff(Real);
	void setVelocityWeightValue(Real);
	void setChannelT2TapertureCoeff(Real);
	std::set<int> getChannelsOnPaths();
	void setWriteMainPathTrackerToFile(bool);
	
	
    /* Members defining the model and its properties */
    void setModelDimension(int);
    int getModelDimension();
    void setTimeStep(Real);
    Real getTimeStep();
    void setLiquidProperties(Real, Real, Real, Real);
    void setLiquidBulkMod(Real);
    void setLiquidDynViscosity(Real);
    void setLiquidRefDensity(Real);
	void setLiquidInterfacialTension(Real);
	void setLiquidContactAngle(Real);
	void setLiquidMaxCapillaryAperture(Real);
	void setLiquidMinCapillaryAperture(Real);
	void setRefPressure(Real);
	void setLiquidCompress(Real);
    void setGasDynViscosity(Real);
	void setGasMolecularWeight(Real);
	void setGasConstant(Real);
	void setOperatingTemperature(Real);
	void setGasCompressFactor(Real);
	
    Real getLiquidBulkMod();
    Real getLiquidDynViscosity();
    Real getLiquidRefDensity();
	Real getRefPressurre();
	Real getLiquidCompress();
	Real getMAXtimestep(int);
	Real getLiquidCp(int, int);
	Real getGasCp(int, int);
	

    /* run simulation */
    bool initSimulation(Real, Real, Real);
    std::pair<bool, Real> runSimulation(Real, Real, Real, bool, Real,
											std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/> >& all_channels_by_checksum);
    void closeSimulation();
	bool isSimulInitiated();
	void setSimulUnInitiated();
	void setRunMode(int);
	void openDebugFile();
	void closeDebugFile();
	void setComputeFluxesOnBoundaries(bool);
	void setCourantNumber(Real);
	void setComputeShearStresses(bool);
	void setVelTimeDerivLimiter(Real);
	void setFluxBCcontrols(bool, Real, Real);
	void setIncludeCapillaryPressure(bool);
	Real getMaxCapillaryPressure();
	void setBoundaryFreePermeability(Real);
	void setFractPrecision(Real);
	void setFractRoundOrder(int);
	Real getMaxFreeBCflux();
	void updatePoreVolumes(bool);
	void UpdatePoreVolLimit(Real);
	void setPerformanceProfilerON(bool);
	void setRemeshingControlLogged(bool);
	void setEnergyEquationON(bool);
	void setFullEOSmodel(bool);
	void setQuietMode(bool);
	
	void setReData(Real, Real);
	void setCoresNumber(int, int);
	void setMaxGradPressure(Real);
	void setPathfinderCriterion_global_local(bool);
	void setPathFinder_circle_coeff(Real);
	void setUse_SNAP_OFF_model(bool);
	void setHeatCorrectCoeff(Real);
	void setHeatBCinPoreVolume(bool);
	void setHeatEnergyMatPropCurrent(bool);
	void setRun_in_DEM_THM_mode(bool);
	void setPathFinder_bottom_circle_coeff(Real);
	void setPathFinder_vertical_limits(bool);
	
	
	/* Write results to file */
	void setWriteResultsToFile(bool);
	void setWriteMultiResFiles(bool);
	void setWriteResIterToSkip(int);
	void setWriteBasicResults(bool);
	void setFluxesToWrite(bool);
	void setPrincFlowPathToWrite(bool);
	void setWriteFilePath(std::string);
	bool getWriteResultsToVTUfile();
	void setWriteCrackPathFinderResultsTofile(bool);
	int getIncNumber();
	
	void setInitResultsFile();
	void closeResultsFile();
	
	void openFluxBCresultsFile();
	void closeFluxBCresultsFile();
	



	/* BOUNDARY CONDITIONS */
	void setStartPointsBC(std::vector<Vector3r>);
	void setEndPointsBC(std::vector<Vector3r>);
	void setTypesBC(std::vector<std::string>);
	void setBCmainFlowPath(std::vector<std::string>);
	
	void setStartPointsHeatBC(std::vector<Vector3r>);
	void setEndPointsHeatBC(std::vector<Vector3r>);
	void setTypesHeatBC(std::vector<std::string>);
	void setValuesHeatBC(std::vector<Real>);
	void setAirTempHeatBC(std::vector<Real>);
	void setConvCoeffHeatBC(std::vector<Real>);
	
	
	/* TRIANGLES ELIMINATION */
	void setIllTrianglesDetect(bool);
	void setIllTrianglesTreshold(Real);
	void setIllTrianglesVolumeTreshold(Real);
	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
	( // Class
		shaleflow
		, // Base
		Serializable
		, // Doc
		"?????????????"
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		_isCrack = false;
		ND_ND = 2;  /* as default, problem is 2D */
		_liquidKf = 0.0;
		_liquidMi = 0.0;
		_liquidRo_ref = 0.0;
		_P_ref = 0.0;
		_liquidCf = 0.0;
		_gasKf = 0.0;
		_gasMi = 0.0;
		_gasRo_ref = 0.0;
		_gasCf = 0.0;
		_dTime = 0.0;
		_isSimulInitiated = false;
		_isCrack = false;
		_initConditions = 0.0;
		_maxCracksNo = 2;
		_maxPoresysNo = 2;
		_maxIter = 5;
		_maxIterMultiPhase = 10;
		_opMode = runMode;
		_isMultiphaseSimul = false;
		, // Py
	)

	DECLARE_LOGGER;

private:

	enum gridStatus
	{
		oldGrid,
		newGrid
	};
	
	enum runModeType
	{
		debugMode,
		runMode
	};

	errmess errM;

    /* Model dimensions: 2 or 3 */
    int ND_ND;

    /* Fluid properties */
    Real _liquidKf;				/* Liquid bulk modulus = 2.2 GPa */
	Real _liquidCf;				/* compressibility of liquid */
    Real _liquidMi;				/* Liquid dynamic viscosity, Pa s */
    Real _liquidRo_ref;			/* reference liquid density, kg/m3 */
	Real _P_ref;				/* reference liquid presure */
	Real _gasKf;				/* Liquid bulk modulus = 2.2 GPa */
	Real _gasCf;				/* compressibility of liquid */
    Real _gasMi;				/* Liquid dynamic viscosity, Pa s */
    Real _gasRo_ref;			/* reference liquid density, kg/m3 */

    Real _dTime;				/* time step */
    bool _isSimulInitiated;		/*number of time increment */
	Real _initConditions;		/* initial conditions */

	int _maxIter;				/* mximum number of iterations per 1 time step */
	int _maxIterMultiPhase;
	
	bool _isCrack;
	int _maxCracksNo;
	int _maxPoresysNo;
	
	int _opMode;
	bool _isDebugToFile;		/* Does debug info write to file? */
	Real _courantNumber;		/* Courant number */
	bool _isMultiphaseSimul;	/* is full multi-phase dlow model applied */
};

REGISTER_SERIALIZABLE(shaleflow);


} // end of namespace YADE

#endif /* SHALEFLOW_H */

