/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#ifndef SHALETOOLS_HPP
#define SHALETOOLS_HPP


#include <limits>
#include <time.h>
#include <gmp.h>
#include <mpfr.h>
#include <thread>

#include <lib/serialization/Serializable.hpp>
#include <core/Body.hpp>

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polygon_2.h>

#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>



namespace yade { // Cannot have #include directive inside.


class shaleTools: public Serializable
{
	
	
public:

	virtual ~shaleTools();
	
	
	/* PUBLIC MEMBERS *************************************************************************** */
	Real		floatPrec;
	bool		isQuietMode;
	/* ******************************************************************************************** */
	
	
	/* PUBLIC METHODS ***************************************************************************** */
	
	void printMinArea(Triang_2D&, std::string);

	boost::tuple<Vector3r/*sBound*/ ,Vector3r/*eBound*/, Vector3r/*cGravity*/, Vector3r,Vector3r,Vector3r>
		znajdz_trojkat_o_ktorym_mowa(
			std::vector<std::set<Face_handle_2D> >&
			,size_t
			,std::map<int /* nr pora */, short int /* węzeł w środku próbki 0..2, pozostałe węzły to brzeg */>&);

	boost::tuple<Vector3r/*sBound*/ ,Vector3r/*eBound*/, Vector3r/*cGravity*/, Vector3r,Vector3r,Vector3r>
		find_cell_data(
			std::vector<Face_handle_2D>& cells
		   ,size_t cell_id
		   ,std::map<int /* nr pora */, short int /* węzeł w środku próbki 0..2, pozostałe węzły to brzeg */>& circumferenceCells
	);

	int get_line_intersection(Real, Real, Real, Real, Real, Real, Real, Real, Real&, Real&);

	std::pair<Point_2D,Point_2D> znajdz_dwa_wspolne_wierzcholki(Face_handle_2D, Face_handle_2D);

	std::set<Vertex_handle_2D> deleteSuspiciousVertexes(Triang_2D& TT, Real, Real);

	std::pair<Body::id_t, Body::id_t> findBodiesAroundT2Tchannel(int pore1,
																	int pore2,
																	std::vector<std::set<Face_handle_2D> >& pore_groups,
																	std::set<std::pair<Face_handle_2D, Body::id_t> >& facesInsideSpheres2d);
	
	/* ******************************************************************************************** */
	
	
	
	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
    ( // Class
		shaleTools
		, // Base
		Serializable
		, // Doc
		"shaleTools"
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		floatPrec = 0.0;
		isQuietMode = false;
		, // Py
    )

    DECLARE_LOGGER;
	
	
private:

	
};


REGISTER_SERIALIZABLE(shaleTools);


} // end of namespace YADE

#endif /* SHALETOOLS_HPP */

