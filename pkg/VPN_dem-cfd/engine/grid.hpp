/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

/* 
 * File:   grid.h
 * Author: Marek Krzaczek
 *
 * Created on May 14, 2019, 8:27 AM
 */

#ifndef GRID_H
#define GRID_H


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

class grid: public Serializable
{
	
public:
	virtual ~grid();
	
	
	/* PUBLIC VARIABLES *************************************************************************** */
	
	/* ******************************************************************************************** */
	
	
	/* PUBLIC METHODS ***************************************************************************** */
	bool initializeAfterRemeshing(std::map< Body::id_t, Point_2D >&, std::map<Vertex_handle_2D, Point_2D>&,
									std::vector< std::set<Face_handle_2D> >&,
									std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >&);
	
	bool updateVolumeIncrease(std::map< Body::id_t, Point_2D >&, Real, Real);
	Real retrieveVolumeIncrease(Face_handle_2D);
	Real retrieveNewVolume(Face_handle_2D);
	std::vector< Eigen::Vector3d > retrieveNewVertexes(Face_handle_2D);
	/* ******************************************************************************************** */
	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
    ( // Class
		grid
		, // Base
		Serializable
		, // Doc
		"grid"
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		isInitialized = false;
		virtPores.clear();
		prev_sphereGC.clear();
		curr_sphereGC.clear();
		disp_sphereGC.clear();
		prev_vertex.clear();
		curr_vertex.clear();
		faces_in_contact_with_spheres.clear();
		avgArea = 0.0;
		updatePoreVolLimit = 1e-8;
		dTime = 0.0;
		, // Py
    )

    DECLARE_LOGGER;
			
private:
	
	// VARIABLES *******************************************************************
	struct virtPore										/* Virtual pore description */
	{
		Face_handle_2D				face;
		std::vector<Point_2D>		prevVertices;
		std::vector<Point_2D>		currVertices;
		Real						prevVolume;
		Real						currVolume;
		Real						dVolume;
	};
	
	std::map<Face_handle_2D, virtPore>		virtPores;			/* List of virtual pores */
	bool									isInitialized;
	std::map< Body::id_t, Point_2D >		prev_sphereGC;
	std::map< Body::id_t, Point_2D >		curr_sphereGC;
	std::map< Body::id_t, Vector3r >		disp_sphereGC;
	std::map<Vertex_handle_2D, Point_2D>	prev_vertex;
	std::map<Vertex_handle_2D, Point_2D>	curr_vertex;
	Real									avgArea;
	Real									updatePoreVolLimit;
	Real									dTime;
	
	// std::map< wskaźnik do trójkąta (face) który styka się z kulką, std::pair< numer kulki z którą styka się trójkąt, numer sąsiada (trójkąta) leżącego w kulce > >
	std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >	faces_in_contact_with_spheres;
	std::vector< std::set<Face_handle_2D> >						pores_in_grid;
	
	
	// METHODS *********************************************************************
	bool initVirtualPores();
	boost::tuple< Point_2D, std::vector<Point_2D>, Real > findVirtualPore(std::vector<std::set<Face_handle_2D> >&, size_t);
	bool compDispSpheresGC();
	bool updateVertexes();
	bool updatePores();

};


REGISTER_SERIALIZABLE(grid);

} // end of namespace YADE

#endif /* GRID_H */

