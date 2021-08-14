/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/



#ifndef PORECONNECTS_H
#define PORECONNECTS_H

#include <lib/serialization/Serializable.hpp>

#include <Eigen/Sparse>
#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>



namespace yade { // Cannot have #include directive inside.


class poreconnects: public Serializable
{
public:
    virtual ~poreconnects();


    enum chType
    {
        noBC,					/* no prescribed BC in the connection ( it connects pores only) */
        pressureBC,				/* prescribed pressure magnitude, Pa, (it connects BC with pores) */
        fluxBC,					/* prescribed flux magnitude, m3/s, (it connects BC with pores) */
		interface				/* interface between two domains (pore system - crack system) */
    };

    chType chBCtype;			/* type of boundary condition (if any exists) */
    int chNumber;			/* duct number */
    Real chWidth;				/* duct width */
    Real chLength;				/* duct length */
    int chUPconnect;		/* Upwind connection to neighbour (pore number) */
    int chDOWNconnect;		/* Downwind connection to neighbour (pore number). If duct connects pore with cell the variable should get a cell number */
	Real valueBC;				/* value of boundary condition (if exist) */
    Eigen::Vector3d chCetroid;
	bool isILLduct;				/* Used for refinement to identify ducts connecting the same pore */
	
	Real avgPressure_next;		/* Average pressure in channel at time step n+1 */
	Real avgPressure_prev;		/* Average pressure in channel at time step n */
	
	Real avgShearStress_prev;	/* Average shear stres XY in channel at time step n */
	Real avgShearStress_next;	/* Average shear stres XY in channel at time step n */
	
	Real contStress;			/* Value of contact norlmal stress in S2S channel */
	Real contForce;				/* Value of contact norlmal force in S2S channel */
	Real contArea;				/* Value of contact area in S2S channel */

	
	Eigen::Vector3d startPoint;	/* Coordinates of channel's start point (of chUPconnect) */
	Eigen::Vector3d endPoint;	/* Coordinates of channel's end point (of chDOWNconnect) */
	bool ductBetween2Spheres;	/* True - connction (duct) between 2 spheres */
	
	/* Path finder definitions */
	bool isDuctPathActive;		/* is duct active in stream path searching */
	bool isUPconnActive;		/* is UP pore conncetion active in stream path searching */
	bool isDOWNconnActive;		/* is DOWN pore conncetion active in stream path searching */
	bool isConnectInPath;		/* is connection in stream pattern path */
	bool isItPeakConncetion;	/* is connection peak connection in stream pattern path */
	bool isApertureCorrected;	/* is the channel's aperture corrected */
	bool isChecked;				/* is the channel checked by path finder? */
	
	/* FLUID FLOW CHRACTERISTICS */
	Real gasVelocity_prev;		/* Gas flow velocity at n time step: always positive sign */
	Real gasVelocity_next;		/* Gas flow velocity at n+1 time step: always positive sign */
	Real liquidVelocity_prev;	/* Liquid flow velocity at n time step: always positive sign */
	Real liquidVelocity_next;	/* Liquid flow velocity at n+1 time step: always positive sign */
	Real fluidVelocity_prev;	/* fluid (mixture) flow velocity at n time step: with sign */
	Real fluidVelocity_next;	/* fluid (mixture) flow velocity at n+1 time step: sign sign */
	Real gasNumbRe_prev;		/* Reynolds number for gas phase at n time step */
	Real gasNumbRe_next;		/* Reynolds number for gas phase at n+1 time step */
	Real liquidNumbRe_prev;		/* Reynolds number for gas phase at n time step */
	Real liquidNumbRe_next;		/* Reynolds number for gas phase at n+1 time step */
	Real fluidNumbRe_prev;		/* Reynolds number for fluid at n time step */
	Real fluidNumbRe_next;		/* Reynolds number for fluid at n+1 time step */
	enum chFluidType
	{
		gas,
		liquid,
		mixture,
		capillary
	};
	chFluidType fluidPhase_prev;	/* What phase flows in channel at time step n */
	chFluidType fluidPhase_next;	/* What phase flows in channel at time step n */
	
	

	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
	( // Class
		poreconnects
		, // Base
		Serializable
		, // Doc
		"Pore connections - channels, but assigned to channel"
		, // Attrs
		// ((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		chNumber = -1;
		chWidth = 0.0;
		chLength = 0.0;
		chUPconnect = 0;
		chDOWNconnect = 0;
		valueBC = 0.0;
		chBCtype = noBC;
		isILLduct = false;
		isDuctPathActive = true;
		isUPconnActive = true;
		isDOWNconnActive = true;
		isConnectInPath = false;
		isItPeakConncetion = false;
		, // Py
	)

	DECLARE_LOGGER;

private:

};

REGISTER_SERIALIZABLE(poreconnects);

} // end of namespace YADE

#endif // PORECONNECTS_H


