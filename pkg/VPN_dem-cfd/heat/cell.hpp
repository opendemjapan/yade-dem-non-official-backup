/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#ifndef CELL_HPP
#define CELL_HPP



#include <lib/serialization/Serializable.hpp>
#include <lib/base/Math.hpp>

#include <Eigen/Sparse>
#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>

#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>


namespace yade { // Cannot have #include directive inside.


class cell: public Serializable
{
	
public:
	
	/* PUBLIC MEMBERS */

	enum cType
	{
		toCell,
		toPore,
		toBoundary
	};
	
	enum pType
    {
        noBC,																		/* no prescribed BC in the pore */
        temperatureBC,																/* prescribed pressure magnitude, Pa */
        heatfluxBC,																	/* prescribed flux magnitude, m3/s */
		free,																		/* free boundary conditions */
		convectiveBC																/* convective heat exchange */
    };
	
	std::vector< std::pair<int, Real> >							prevSphereNumbers;	// from what cell evolved: previous cell number and volume of previous cell
	int															cellNumb;			// Cell number
	int															bodyID;				// Sphere number to which the cell belongs
	std::vector< std::pair<int, cType> >						neighbors;			// Adjacent triangles numbers and type: cell, pore or boundary
	Face_handle_2D												cellFace;			// cell face
	bool														existInNextGrid;	/* does cell exist in NEXT grid (n+1) */
	Real														oldGridVolUsed;		/* Volume transformed into new grid */
	Real														oldGridPercUsed;	/* Percent of volume transformed into new grid */
	bool														isNewCell;			/* It identifies whether the cell is new in the grid (true) */
	bool														isToSmooth;			/* It identifies whether temperature in the cell is to be smoothed (true) */
	
	pType														cBCtype;			/* type of boundary condition (if any exists) */
    Real														cBCvalue;			/* value of boundary condition (if Any) */
	Real														cBCairTemperature;	/* Convective boundary conditions - temperature of ambient air (K) */
	Real														cBCconvectiveCoeff;	/* Convective boundary conditions - convective heat transfer coefficient (W/(m2K)) */
	
	bool														isOnEdge;			/* Is sphere on domain's boundary */
	int															edgeID;				/* ID of boundary: 0 means no boundary assigned */
	bool														isToAverage;		/* It identifies whether temeprature in the sphere is to be averaged (true) */
	
	/* Geometric data */
	Eigen::Vector3d												sPointBoundEdge;	/* coordinates of start point of triangle edge parallel to boundary */
	Eigen::Vector3d												ePointBoundEdge;	/* coordinates of end point of triangle edge parallel to boundary */
	Eigen::Vector3d												gravityCenter;		/* center of gravity of cell */
	std::vector< Vector3r >										vertCoords;			/* Coordinates of 3 (or 4) vertexes of triangle (or tetrahedron) VP */
	std::vector< int >											vertNumbs;			/* Numbers of 3 (or 4) vertexes of triangle (or tetrahedron) VP */
	Real														cellVolume;			/* Volume of cell */
	Real														dVol;				/* Volume change at time step n+1 */
	
	/* Material properties */
	Real														lambda;				// Coefficient of heat transfer W/(m K)
	Real														density;			// density kg/m3
	Real														cp;					// specific heat at constant pressure J/(kg K)
	Real														coeffThermExpansion;	// coefficient of thermal expansion
	
	/* Previous time step n "prev" data */
	Real														prev_Temperature;	// previous temperature at time step n
	Real														prev_Energy;		// previous enthalpy at time step n
	Vector3r													prev_VelocityVect;	// previous fluid velocity vector at time step n
	Real														prev_Pressure;		// previous fluid pressure at time step n
	
	/* Next time step n+1 "next" data */
	Real														next_Temperature;	// next temperature at time step n+1
	Real														next_Energy;		// next enthalpy at time step n+1
	Vector3r													next_VelocityVect;	// next fluid velocity vector at time step n+1
	Real														next_Pressure;		// next fluid pressure at time step n+1
	
	
	
	/* PUBLIC METHODS */
	
	virtual ~cell();
	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
	( // Class
		cell
		, // Base
		Serializable
		
		, // Doc
		"Cell object"
		
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		next_Energy = 0.0;
		prev_Energy = 0.0;
		, // Py
	)

	DECLARE_LOGGER;
		
		
private:

};


REGISTER_SERIALIZABLE(cell);

} // end of namespace YADE

#endif /* CELL_HPP */

