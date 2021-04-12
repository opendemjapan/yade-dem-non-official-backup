/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#ifndef SNIFF_BOUND_HPP
#define SNIFF_BOUND_HPP


#include <string>
#include <utility>
#include <ios>

#include <lib/serialization/Serializable.hpp>
#include <core/Body.hpp>
#include <fstream>
#include <iostream>

#include <boost/smart_ptr/shared_ptr.hpp>
#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>



namespace yade { // Cannot have #include directive inside.

class sniff_bound: public Serializable
{
	
public:
	virtual ~sniff_bound();

	
	// MEMBERS *********************************************************************
	std::tuple< std::vector<Point_2D>, std::vector<Vertex_handle_2D>, bool > sniffBoundary(Triang_2D&, std::set<std::pair<Face_handle_2D, Body::id_t> >&);
	// *****************************************************************************
	
	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
    ( // Class
		sniff_bound
		, // Base
		Serializable
		, // Doc
		"sniff_bound"
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		maxSniffNo = 500000;
		check_first_body = false;
		minPoint = Point_2D(0.0, 0.0);
		maxPoint = Point_2D(0.0, 0.0);
		, // Py
    )

    DECLARE_LOGGER;
		
		
private:
	
	// VARIABLES *******************************************************************
	Point_2D											minPoint, maxPoint;
	std::vector<Vertex_handle_2D>						boundary;
	int													maxSniffNo;
	std::map<Face_handle_2D, Body::id_t>				faces_in_spheres;
	std::set<Face_handle_2D>							faces_outside_spheres;
	std::set<Body::id_t>								checked_spheres;
	bool												check_first_body;
	std::vector<Point_2D>								boundary_points;
	int													no_segments_found;
	// *****************************************************************************
	
	
	// METHODS *********************************************************************
	void					getDomain(Triang_2D&);
	Vertex_handle_2D		getStartPoint(Triang_2D&);
	bool					findBoundary(Vertex_handle_2D, int, Triang_2D&);
	Vertex_handle_2D		findNextVertex(Vertex_handle_2D, Triang_2D&);
	Body::id_t				getSphereID(Vertex_handle_2D, Triang_2D&);
	bool					isInSphere(Vertex_handle_2D, Triang_2D&);
	Vertex_handle_2D		nextVertex(std::set<Face_handle_2D>, Vertex_handle_2D, Triang_2D&);
	bool					isInPreviousSphere(Vertex_handle_2D, Triang_2D&);
	bool					isLegalFace(Face_handle_2D, Vertex_handle_2D, Triang_2D&);
	// *****************************************************************************

};


REGISTER_SERIALIZABLE(sniff_bound);

} // end of namespace YADE

#endif /* SNIFF_BOUND_HPP */

