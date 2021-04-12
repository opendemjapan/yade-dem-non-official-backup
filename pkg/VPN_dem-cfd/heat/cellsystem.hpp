/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#ifndef MESH_HPP
#define MESH_HPP


#include <lib/serialization/Serializable.hpp>

#include <Eigen/Sparse>
#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>

#include <pkg/VPN_dem-cfd/heat/cell.hpp>
#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>




namespace yade { // Cannot have #include directive inside.

class cellsystem: public Serializable
{
	
public:


	/* PUBLIC METHODS */
	virtual ~cellsystem();
	
	void setCellsNo(int);
	void setCellsInitData(int, Real, bool);
	void setCellsBasicData(int, Real, bool, int, cell::pType, Real, Face_handle_2D, Real, Real, int, Eigen::Vector3d, Real,
							Eigen::Vector3d, Eigen::Vector3d, std::vector< Vector3r >);
	void updateCellBC(int, Real, Real, Real);
	void setPrevCellsToCell(int, int, Real);
	void setCellNeighbors(int, std::vector< std::pair<int, cell::cType> >);
	void setCellThermalProperties(int, Real, Real, Real, Real);
	
	/* PUBLIC MEMBERS */
	std::vector<cell>	cellsList;				// List of cells in the grid. Position in the vector denotes cell number.
	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
	( // Class
		cellsystem
		, // Base
		Serializable
		
		, // Doc
		"cellsystem object"
		
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		cellsList.clear();
		, // Py
	)

	DECLARE_LOGGER;
	
	
private:

};



REGISTER_SERIALIZABLE(cellsystem);

} // end of namespace YADE

#endif /* MESH_HPP */

