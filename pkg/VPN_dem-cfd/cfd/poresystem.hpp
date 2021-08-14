/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/



#ifndef PORESYSTEM_H
#define PORESYSTEM_H



#include <lib/serialization/Serializable.hpp>
#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>

#include <Eigen/Sparse>
#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>



namespace yade { // Cannot have #include directive inside.


class poresystem: public Serializable
{

public:
    virtual ~poresystem();


    /* PORES */
    int getPoresNo();
    bool setPoresNo(int);
    void setPoreData(int, Real, std::vector< Eigen::Vector3d >);
	void setPoreData(int, Face_handle_2D, Real, bool);
	void setPoreData(int, Face_handle_2D, Real, bool, Eigen::Vector3d, std::vector< Eigen::Vector3d >);
	void setPoreData(int, Face_handle_2D, Real, bool, int, Eigen::Vector3d, Eigen::Vector3d, Eigen::Vector3d, std::vector< Eigen::Vector3d >);
    void setPoreData(int, Face_handle_2D, Real, pore::pType, Real, std::vector< Eigen::Vector3d >);
	void setPoreData(int, Face_handle_2D, Real, pore::pType, Real, bool, std::vector< Eigen::Vector3d >);
	void setPoreData(int, Face_handle_2D, Real, pore::pType, Real, bool, int, Eigen::Vector3d, Eigen::Vector3d, Eigen::Vector3d, std::vector< Eigen::Vector3d >, Real, bool);
	void updatePoreToPoreConnectionData(int, Real, Real, Real, Real);
	void setPoreVertexes(int, std::vector< Eigen::Vector3d >);
	std::vector< Eigen::Vector3d > getPoreVertexes(int);
    pore getPoreAccess(int);
    void setPoreAvgPressure_prev(int, Real);
    Real getPoreAvgPressure_prev(int);
	void setPoreAvgPressure_next(int, Real);
    Real getPoreAvgPressure_next(int);
    Real getPoreVolume(int);
    void setFilledVolume_prev(int, Real);
    void addFilledVolume_prev(int, Real);
	void setFilledVolume_next(int, Real);
    void addFilledVolume_next(int, Real);
	Real getFilledVolume_next(int);
	Real getFilledVolume_prev(int);
	Real getFilledPercent_next(int);
	Real getFilledPercent_prev(int);
    bool isPoreFilled(int);
	bool isPoreFilled_next(int);
	int getNoPoresFilled_prev();
	int getNoPoresFilled_next();
	void setPoreEvolStatus(int, bool);
	bool getPoreEvolStatus(int);
	Real getOldPoresVolumeInPore(int);
	void addOldPoreVolumeTransf(int, Real);
	Real getOldPorePercVolumeTransf(int);
	void setDuctsToPore(int);
	bool setDuctsToPores();
	void setPrevPoresToPore(int, int, Real, pore::pEvolType);
	void setNewPoreInGridStatus(int, bool);
	bool getNewPoreInGridStatus(int);
	void setPoreSmoothingStatus(int, bool);
	bool getPoreSmoothingStatus(int);
	void setPoreVolumeChange(int, Real);
	void setDoNotSolvePore(int, bool);
	bool getDoNotSolvePore(int);
	void setAvgChannelWidth(int, Real);
	Real getAvgChannelWidth(int);
	void setStartPore(int, bool);
	bool getStartPore(int);
	void setPoreOnStartPath(int, bool);
	bool getPoreOnStartPath(int);
    void setPoreBoundaryCond(int, pore::pType);
	bool isNewPoreInGrid();
	void setGasPoreVelocity(int, Real);
	Real getGasPoreVelocity(int);
	void setLiquidPoreVelocity(int, Real);
	Real getLiquidPoreVelocity(int);
	pore::pType getPoreBCtype(int);
	void setPoreBCvalue(int, Real, bool);
	void setPoreThermalBCvaluea(int, pore::thermalBCtype tType, Real, Real, Real);
	void update_dVol(int, Real, Real, std::vector< Eigen::Vector3d >);
	void setGasVelVector(int, Vector3r);
	
	void setIsArtifDuct(int, bool);
	bool getIsArtifDuct(int);
	void setArtifDuctVector(int, Vector3r);
	Vector3r getArtifDuctVector(int);
	void setArtifGasVelocity(int, Real);
	Real getArtifGasVelocity(int);
	void setArtifLiquidVelocity(int, Real);
	Real getArtifLiquidVelocity(int);
	void setArtifFluidVelocity(int, Real);
	Real getArtifFluidVelocity(int);
	
	
	void setLiquidVelVector(int, Vector3r);
	void setVelocityVector(int, Vector3r);
	void setEffVelocityVector(int, Vector3r);
	Vector3r getGasVelVector(int);
	Vector3r getLiquidVelVector(int);
	Vector3r getVelocityVector(int);
	Vector3r getEffVelocityVector(int);
	void setGasRe(int, Real);
	void setLiquidRe(int, Real);
	Real getGasRe(int);
	Real getLiquidRe(int);
	void setFluidRe(int, Real);
	Real getFluidRe(int);
	void setPoreNeighbors(int, std::vector< std::pair<int, pore::connectType> >);
	void addPoreNeighbor(int, std::pair<int, pore::connectType>);
	Real getPoreTemperature_prev(int);
	Real getPoreTemperature_next(int);
	void setPoreTemperature_prev(int, Real);
	void setPoreTemperature_next(int, Real);
	Real getPoreEnergy_prev(int);
	Real getPoreEnergy_next(int);
	void setPoreEnergy_prev(int, Real);
	void setPoreEnergy_next(int, Real);
	void setPoreHeatProperties(int, Real, Real, Real, Real);
	void setEffLambda(int, Real);
	Real getEffLambda(int);
	void setNu_number(int, Real);
	Real getLiquidCp(int);
	Real getLiquidLambda(int);
	Real getGasCp(int);
	Real getGasLambda(int);
	void setEnergySource(int, Real);
	void setDeffusionEnergySource(int, Real);
	void setCapillaryPressure_prev(int, Real);
	void setCapillaryPressure_next(int, Real);
	Real getCapillaryPressure_prev(int);
	Real getCapillaryPressure_next(int);
	
	
	

	/* PORES: MULTI-PHASE */
	void setPoreLiquidFracture_prev(int, Real);
	void setPoreLiquidFracture_next(int, Real);
	void setPoreGasRo_prev(int, Real);
	void setPoreLiquidRo_prev(int, Real);
	void setPoreGasRo_next(int, Real);
	void setPoreLiquidRo_next(int, Real);

	Real getPoreGasFracture_prev(int);
	Real getPoreLiquidFracture_prev(int);
	Real getPoreGasFracture_next(int);
	Real getPoreLiquidFracture_next(int);
	Real getPoreGasRo_prev(int);
	Real getPoreLiquidRo_prev(int);
	Real getPoreGasRo_next(int);
	Real getPoreLiquidRo_next(int);
	
	
	
	/* CONNECTIONS (DUCTS) */
    bool setPoreConnectionsNo(int);
    void setPoreToPoreConnectionData(int, int, int, Real, Real, bool, Real, Real, Real);
	void setPoreToPoreConnectionData(int, int, int, Real, Real, Eigen::Vector3d, Eigen::Vector3d, bool, Real, Real, Real);
    poreconnects getConnectionAccess(int);
    int getConnectionsNo();
	void setIllDuctStatus(int, bool);
	bool getIllDuctStatus(int);
	Real getConnectAvgPressure_next(int);
	Real getConnectAvgPressure_prev(int);
	void setConnectAvgPressure_next(int, Real);
	void setConnectAvgPressure_prev(int, Real);
	void setAvgShearStress_next(int, Real);
	void setAvgShearStress_prev(int, Real);
	Real getAvgShearStress_next(int);
	Real getAvgShearStress_prev(int);
	
	void setIsDuctPathActive(int, bool);
	bool getIsDuctPathActive(int);
	void setIsUPconnActive(int, bool);
	bool getIsUPconnActive(int);
	void setIsDOWNconnActive(int, bool);
	bool getIsDOWNconnActive(int);
	void setIsConnectInPath(int, bool);
	bool getIsConnectInPath(int);
	void setIsItPeakConncetion(int, bool);
	bool getIsItPeakConncetion(int);
	void setConnectAperture(int, Real);
	void setApertureCorrected(int, bool);
	bool getApertureCorrected(int);
	
	Real getGasVelocity_prev(int);
	void setGasVelocity_prev(int, Real);
	Real getLiquidVelocity_prev(int);
	void setLiquidVelocity_prev(int, Real);
	Real getGasVelocity_next(int);
	void setGasVelocity_next(int, Real);
	Real getLiquidVelocity_next(int);
	void setLiquidVelocity_next(int, Real);
	
	Real getChenFluidVelocity_prev(int);
	void setChenFluidVelocity_prev(int, Real);
	Real getChenFluidVelocity_next(int);
	void setChenFluidVelocity_next(int, Real);
	
	Real getGasNumbRe_prev(int);
	void setGasNumbRe_prev(int, Real);
	Real getGasNumbRe_next(int);
	void setGasNumbRe_next(int, Real);
	Real getLiquidNumbRe_prev(int);
	void setLiquidNumbRe_prev(int, Real);
	Real getLiquidNumbRe_next(int);
	void setLiquidNumbRe_next(int, Real);
	Real getFluidNumbRe_prev(int);
	void setFluidNumbRe_prev(int, Real);
	Real getFluidNumbRe_next(int);
	void setFluidNumbRe_next(int, Real);
	
	poreconnects::chFluidType getFluidPhase_prev(int);
	void setFluidPhase_prev(int, poreconnects::chFluidType);
	poreconnects::chFluidType getFluidPhase_next(int);
	void setFluidPhase_next(int, poreconnects::chFluidType);
	
	void setIsChecked(int, bool);
	bool getIsChecked(int);
	
    
	/* GENERAL */
	void setProblemDim(int);
	Real totalAvgPressure;		/* Total average pore pressure in the system */


	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
	( // Class
		poresystem
		, // Base
		Serializable
		, // Doc
		"poresystem"
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		_poresNo   = 0;
		_poresConnNo = 0;
		totalAvgPressure = 0.0;
		_ND_ND = 2;
		_poreList.clear();
		_poreConnections.clear();
		, // Py
	)

	DECLARE_LOGGER;

private:

    // FLUID FLOW current pore system: time step n
    int _poresNo;
    int _poresConnNo;
    std::vector<pore> _poreList;
    std::vector<poreconnects> _poreConnections;

	
	int _ND_ND;
};


REGISTER_SERIALIZABLE(poresystem);

} // end of namespace YADE

#endif // PORESYSTEM_H

