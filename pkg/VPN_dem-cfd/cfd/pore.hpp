/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#ifndef PORE_H
#define PORE_H


#include <lib/serialization/Serializable.hpp>

#include <Eigen/Sparse>
#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>
#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>



namespace yade { // Cannot have #include directive inside.


class pore: public Serializable
{
	
public:
    virtual ~pore();


    enum pType
    {
        noBC,																		/* no prescribed BC in the pore */
        pressureBC,																	/* prescribed pressure magnitude, Pa */
        fluxBC,																		/* prescribed flux magnitude, m3/s */
        periodicBC,																	/* periodical, (pore - to - pore) */
		interface,																	/* inteface to other domain (pore system to crack) */
		free																		/* free boundary conditions */
    };
	
	enum thermalBCtype
	{
		nothermalBC,																/* no prescribed thermal BC in the pore */
		temperatureBC,																/* prescribed temperature magnitude, K */
		heatFlux,																	/* prescribed heat flux magnitude, W/(m2) */
		thermalfree,																/* free boundary conditions */
		convectiveBC																/* convective heat exchange */
	};
	
	enum connectType
	{
		toCell,
		toPore,
		toPore_S2S,
		toBoundary,
		toConservativeBoundary
	};
	
	enum pEvolType
	{
		fromPore,
		fromCell
	};


    void setPoreFilledVolume_prev(Real);
    void addPoreFilledVolume_prev(Real);
	void setPoreFilledVolume_next(Real);
    void addPoreFilledVolume_next(Real);
	Real getPoreFilledVolume_prev();
	Real getPoreFilledVolume_next();
	Real getPoreFilledPercent_prev();
	Real getPoreFilledPercent_next();


    /* General data */
    int pNumber;																	/* pore no */
    Real pVolume;																	/* pore volume */
    pType pBCtype;																	/* type of boundary condition (if any exists) */
    Real pBCvalue;																	/* value of boundary condition (if Any) */
	Real pBCliquidFract;															/* value of boundary condition (liquid phase fraction) */
	bool isBCconservative;                                                          /* Does fluid boundary conditions shoud be treated in conservating way? true - conservative (BC only on the boundary edge), false - nonconservative (BC in entire volume of Virtual Pore)*/
    std::vector< std::pair< int, std::pair<int, Real> > > prevPoreNumbers;			/* from what pore evolved: pEvolType (from pore or cell), previous pore number and volume from which the pore evolved */
    std::vector<int> ductsList;														/* list of poreconnects (chanels) */
	std::vector<int> poreDuctsList;													/* list of pore (or cell) numbers connected by poreconnects (chanels) */
	Real oldGridVolUsed;															/* Volume transformed into new grid */
	Real oldGridPercUsed;															/* Percent of volume transformed into new grid */
	bool isOnEdge;																	/* Is pore on domain's boundary */
	int edgeID;																		/* ID of boundary: 0 means no boundary assigned */
	Real normalFlux;																/* flux of fluid flowing though the domain boundary (normal to boundary), m3/s */
	bool isNewPore;																	/* It identifies whether the pore is new in the grid (true) */
	bool isToSmooth;																/* It identifies whether pressure in the pore is to be smoothed (true) */
	Real avgChannelWidth;															/* Average width of channels conncecting the pore */
	Face_handle_2D poreFace;														// pore face handle


	/* Previous time step n "prev" data */
	bool pIsFilled_prev;															/* indicates whether pore is fully filled with water or not */
	Real pPressure_prev;															/* average pressure value at time step n */
	
    /* Next time step n+1 "next" data */
	Real pVolume_next;
    Real pPressure_next;															/* average pressure value at time step n+1 */
    bool pIsFilled_next;															/* indicates whether pore is fully filled with water or not */
	bool existInNextGrid;															/* does pore exist in NEXT grid (n+1) */

	/* Two-phase flow data */
	Real alfaP_prev;																/* Fraction of primary phase - gas, at time step n */ 
	Real alfaQ_prev;																/* Fraction of cecondary phase - liquid, at time step n */
	Real alfaP_next;																/* Fraction of primary phase - gas, at time step n+1 */ 
	Real alfaQ_next;																/* Fraction of cecondary phase - liquid, at time step n+1 */
	Real ro_P_prev;																	/* Density of primary phase - gas, at time step n */
	Real ro_Q_prev;																	/* Density of secondary phase - liquid, at time step n */
	Real ro_P_next;																	/* Density of primary phase - gas, at time step n+1 */
	Real ro_Q_next;																	/* Density of secondary phase - liquid, at time step n+1 */
	
	Real dVol;																		/* Volume change at time step n+1 */
	bool doNotSolve;																/* Pore is very small. DO NOT SOLVE IT !!! */
	
	bool isStartPore;																/* flow path has been searched starting from this pore */
	bool isOnStartPath;																/* pore can be considered as start pore */
	
	Real gasVelocity;																/* Gas velocity in pore */
	Real liquidVelocity;															/* Liquid velocity in pore */
	Real gasRe;																		/* Reynolds number of gas phase */
	Real liquidRe;																	/* Reynolds number of liquid phase */
	Real fluidRe;																	/* Reynolds number of fluid */
	
	Real Nu_number;																	/* Nusselt number */
	
	// CAPILLARY PRESSURES
	Real capilPressure_prev;														/* capillary pressure value at time step n */
	Real capilPressure_next;														/* capillary pressure value at time step n+1 */
	
	/* GEOMETRIC DATA */
	Eigen::Vector3d sPointBoundEdge;												/* coordinates of start point of triangle edge parallel to boundary */
	Eigen::Vector3d ePointBoundEdge;												/* coordinates of end point of triangle edge parallel to boundary */
	Eigen::Vector3d gravityCenter;													/* center of gravity of pore */
	std::vector< Eigen::Vector3d > vertexes;										/* Coordinates of 3 vertexes of triangle VP */
	
	/* VELOCITY VECTORS */
	Vector3r	gasVelVector;
	Vector3r	liquidVelVector;
	Vector3r	velocityVector;
	Vector3r	eff_velocityVector;
	
	
	/* HEAT TRANSFER */
	Real gas_cp;																	/* specific heat of gas phase */
	Real gas_lambda;																/* heat transfer coefficient of gas phase */
	Real liquid_cp;																	/* specific heat of liquid phase */
	Real liquid_lambda;																/* heat transfer coefficient of liquid phase */
	Real eff_lambda;																/* heat transfer coefficient of liquid phase */
	Real temperature_prev;															/* temperature of fluid in gravity center of triangle at time step n (prev) */
	Real temperature_next;															/* temperature of fluid in gravity center of triangle at time step n+1 (next) */
	Real prev_Energy;																/* total energy of fluid of triangle at time step n (prev) */
	Real next_Energy;																/* total energy of fluid of triangle at time step n+1 (next) */
	std::vector<std::pair<int, connectType>> neighbors;								/* list of connections with adjacent pores and cells */
	thermalBCtype thermBCtype;														/* type of thermal boundary condition (if any exists) */
	Real pBCthermalvalue;															/* value of thermal boundary condition (if Any) */
	Real pBCthermalAirTemperature;													/* Convective boundary conditions - temperature of ambient air (K) */
	Real pBCthermalConvectiveCoeff;													/* Convective boundary conditions - convective heat transfer coefficient (W/(m2K)) */
	
	Real energySource_S2S;															/* amount of energy flowing through S2S channels */
	Real diffusionEnergySource_S2S;													/* amount of energy diffused through S2S channels */
	
	/* ARTIFICIAL CHANNEL FROM CONSERVATIVE BOUNDARY (only for pressureBC) to pore's Gravity Center */
	bool		isArtifDuct;														/* is in the pore a boundary of conservative pressureBC? */
	Vector3r	artifDuctVector;													/* vector of artificial duct */
	Real		artifGasVelocity;													/* velocity of gas phase in artificial channel */
	Real		artifLiquidVelocity;												/* velocity of liquid phase in artificial channel */
	Real		artifFluidVelocity;													/* velocity of fluid (averaged over phases) in artificial channel */
	

	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
	( // Class
		pore
		, // Base
		Serializable
		
		, // Doc
		"Pore description"
		
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		pNumber = 0;
		pVolume  = 0.0;
		pPressure_prev = 0.0;
		pBCvalue = 0.0;
		pBCtype = noBC;
		_pVolumeFilled = 0.0;
		_pVolFilledPercent = 0.0;
		pIsFilled_prev = false;

		pVolume_next = 0.0;
		pPressure_next = 0.0;
		pIsFilled_next = false;
		_pVolumeFilled_next = 0.0;
		_pVolFilledPercent_next = 0.0;
		existInNextGrid = false;
		oldGridVolUsed = 0.0;
		oldGridPercUsed = 0.0;
		isNewPore = false;
		isToSmooth = false;
		gasVelocity = 0.0;
		liquidVelocity = 0.0;
		prev_Energy = 0.0;
		next_Energy = 0.0;
		, // Py
	)

	DECLARE_LOGGER;

private:

    /* Current time step n data */
	Real _pVolumeFilled;
	Real _pVolFilledPercent;

    /* Next time step n+1 "next" data */
    Real _pVolumeFilled_next;
    Real _pVolFilledPercent_next;

};

REGISTER_SERIALIZABLE(pore);

} // end of namespace YADE

#endif // PORE_H

