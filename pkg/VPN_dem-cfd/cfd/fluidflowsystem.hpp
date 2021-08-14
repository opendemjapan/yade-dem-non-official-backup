/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/


#ifndef FLUIDFLOWSYSTEM_H
#define FLUIDFLOWSYSTEM_H


#include <lib/serialization/Serializable.hpp>

#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>
#include <pkg/VPN_dem-cfd/heat/cellsystem.hpp>
#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>



namespace yade { // Cannot have #include directive inside.


class fluidflowsystem: public Serializable
{
public:

    virtual ~fluidflowsystem();
	
	
	/* PORES */
    bool setPoresNoInPoreSys(int, int);
    bool setPoreToPoreSys(int, int, Real, std::vector< Eigen::Vector3d >);
    bool setPoreToPoreSys(int, int, Face_handle_2D, Real, pore::pType, Real, std::vector< Eigen::Vector3d >);
    bool isPoreFilled(int, int);
    Real getPoreAvgPressure_prev(int, int);
    Real getPoreAvgPressure_next(int, int);
    Real getPoreVolume(int, int);
    Real getPoreFilledVolume(int, int);
    int getPoresNoInPoreSys(int);
    void setPrevPoresToPore(int, int, int, Real, pore::pEvolType);
	
	/* DUCTS */
    bool setConnectionsNoInPoreSys(int, int);
    bool setPoreToPoreConnection(int, int, int, int, Real, Real, bool, Real, Real, Real);
    int getConnectionsNoInPoresys(int);
	

    /* GENERAL DATA */
    void setProblemDim(int);
	
	/* vector _poresysList stores 2 copies of pore system:
     * no=0 -copy of pore system at n iteration
     * no=1 -copy of pore system at n+1 iteration
     */
    std::vector<poresystem> _poresysList;
	
	
	
	/* HEAT TRANSFER */
	
	/* vector _spheresysList stores 2 copies of spheres system:
     * no=0 -copy of spheres system at n iteration
     * no=1 -copy of spheres system at n+1 iteration
     */
	std::vector<cellsystem> _spheresysList;
	
	
	/* COPY PORES AND CELLS SYSTEMS FROM ONE GRID TO ANOTHER */
	void copy_poresystem(int fromSystem, int toSystem);
	void copy_cellsystem(int fromSystem, int toSystem);
	

    YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
    ( // Class
            fluidflowsystem
            , // Base
            Serializable
            , // Doc
            "Cell description in the crack"
            , // Attrs
            //((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
            , // Init        ← incializator () : zmienna(wartość)
            , // Ctor        ← ciało konstruktora
            _maxPoresysNo = 2;
			_poresysList.clear();
            _poresysList.resize(_maxPoresysNo);
			_spheresysList.clear();
			_spheresysList.resize(_maxPoresysNo);
            _ND_ND = 2;
            , // Py
    )

    DECLARE_LOGGER;
		
		
private:
	
    int _maxPoresysNo;
    int _ND_ND;
};

REGISTER_SERIALIZABLE(fluidflowsystem);

} // end of namespace YADE

#endif // FLUIDFLOWSYSTEM_H
