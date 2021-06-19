/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/






#ifndef HEATPORE_HPP
#define HEATPORE_HPP



#include <lib/serialization/Serializable.hpp>
#include <vector>
#include <boost/smart_ptr/shared_ptr.hpp>

#include <fstream>
#include <iostream>

#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/errmess.hpp>
#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/fluidflowsystem.hpp>



namespace yade { // Cannot have #include directive inside.


class heatPore: public Serializable
{
public:
	
	virtual ~heatPore();
	
	
	// MEMBERS

	// METHODS
	bool		modifyPore(pore newPore, fluidflowsystem& porecracksys);
	Vector3r	getAreaNormalVector(int indx);
	Vector3r	getVector_dr(int indx);
	Real		getVelocity_S2S(int indx);
	void		generate_velocities_S2S(fluidflowsystem&, bool);
	
	
	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
	( // Class
		heatPore
		, // Base
		Serializable
		, // Doc
		"heatPore"
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		coeffWidthReduction = 0.4;
		, // Py
	)

	DECLARE_LOGGER;
	
	
	
private:
	
	// MEMBERS ************************************************************
	enum vertexType
	{
		source,
		target
	};
	
	struct modPoreType
	{
		pore															orignalPore;
		std::vector<std::pair<int, pore::connectType>>					neighbors;
		Polygon_2D														porePolygon;
		
		// std::map< neoghbor number in the list of neighbors, edge number in the polygon >
		std::map<int, int>												neigbor_vs_polygon;
		
		// map of nieghbor position in the list of neighbors, pair of faces with common edge
		std::map<int, std::pair<Vertex_handle_2D, Vertex_handle_2D>>	neighbor_vs_edge_vertices;
		
		// std::map< neighbor number in the neighbors list, vector from pore gravity center to a center of the edge >
		std::map<int, Vector3r>											vectors_dr;
		
		// std::map< neighbor number in the neighbors list, area normal vector of the edge >
		std::map<int, Vector3r>											areaNormalVectors;
		
		// std::map< neighbor number in the neighbors list, area normal vector of the edge >
		std::map<int, Real>												velocities_S2S;
	};
	
	modPoreType		modPore;
	Real			coeffWidthReduction;
	// ********************************************************************

	
	
	
	
	// METHODS ************************************************************
	void														createBasicPolygon(fluidflowsystem&);
	int															getNeighborNumber(int);
	void														add_S2Sedge_to_polygon(int, fluidflowsystem&);
	Point_2D													getEdgeDuctIntersection(Segment_2D, poreconnects, fluidflowsystem&);
	std::pair<Point_2D, heatPore::vertexType>					getNewVertexPoint(Segment_2D, poreconnects, Point_2D, fluidflowsystem&, int);
	Vector3r													getPerpendicularVector_to_S2S_channel(poreconnects, Segment_2D);
	int															getNeighborNumberFromPolygonIndex(int);
	void														generate_AreaNormalVectors();
	void														generate_dr_Vectors();
	Vector3r													comp_AreaNormalVector(int);
	void														create_neighbor_vs_adjacent_edge_vertices(fluidflowsystem&);
	bool														isBoundary(pore, int);
	void														waitForKeyboard();
	// ********************************************************************

};


REGISTER_SERIALIZABLE(heatPore);

} // end of namespace YADE

#endif /* HEATPORE_HPP */

