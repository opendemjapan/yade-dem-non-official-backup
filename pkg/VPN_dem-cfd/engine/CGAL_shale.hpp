/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#ifndef CGAL_SHALE_HPP
#define CGAL_SHALE_HPP




#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polygon_2.h>
#include <CGAL/Polygon_2_algorithms.h>
#include <CGAL/Polygon_with_holes_2.h>
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/intersections.h>
#include <CGAL/Boolean_set_operations_2.h>


#include <CGAL/algorithm.h>
#include <CGAL/assertions.h>


#include <CGAL/Alpha_shape_2.h>
#include <CGAL/Alpha_shape_vertex_base_2.h>
#include <CGAL/Alpha_shape_face_base_2.h>



namespace yade { // Cannot have #include directive inside.


typedef CGAL::Exact_predicates_inexact_constructions_kernel		K;

typedef K::FT													FT;
typedef CGAL::Alpha_shape_vertex_base_2<K>						Vb;
typedef CGAL::Alpha_shape_face_base_2<K>						Fb;
typedef CGAL::Triangulation_data_structure_2<Vb,Fb>				Tds;
typedef CGAL::Delaunay_triangulation_2<K, Tds>					Triang_2D;

typedef CGAL::Alpha_shape_2<Triang_2D>							Alpha_shape_2;
typedef Alpha_shape_2::Alpha_shape_edges_iterator				Alpha_shape_edges_iterator;
typedef Alpha_shape_2::All_vertices_iterator					All_vertices_iterator;
typedef Alpha_shape_2::All_faces_iterator						All_faces_iterator;
typedef Alpha_shape_2::Alpha_iterator							Alpha_iterator;

typedef Triang_2D::Face_handle									Face_handle_2D;
typedef Triang_2D::Face_circulator								Face_circulator_2D;
typedef Triang_2D::Line_face_circulator							Line_face_circulator_2D;
typedef Triang_2D::Edge											Edge_2D;
typedef Triang_2D::Edge_iterator								Edge_iterator_2D;
typedef Triang_2D::Vertex_handle								Vertex_handle_2D;
typedef Triang_2D::Vertex_circulator							Vertex_circulator_2D;
typedef Triang_2D::Locate_type									Locate_type_2D;
typedef Triang_2D::Point										Point_2D;
typedef Triang_2D::Segment										Segment_2D;
typedef CGAL::Line_2<K>											Line_2D;
typedef CGAL::Polygon_2<K>										Polygon_2D;
typedef CGAL::Vector_2<K>										Vector_2D;
typedef K::Triangle_2											Triangle_2D;

typedef CGAL::Exact_predicates_exact_constructions_kernel		Kexact;
typedef CGAL::Cartesian_converter<K,Kexact>                     IK_to_EK;
typedef CGAL::Cartesian_converter<Kexact,K>                     EK_to_IK;
typedef CGAL::Delaunay_triangulation_2<Kexact>					Triang_2D_Exact;

typedef Triang_2D_Exact::Point									Point_2D_Exact;
typedef CGAL::Polygon_2<Kexact>									Polygon_2D_Exact;
typedef CGAL::Polygon_with_holes_2<Kexact>						Polygon_with_holes_2;
typedef std::list<Polygon_with_holes_2>							Pwh_list_2;


typedef enum DrawType
{
	Pressure,
	GasPhaseFraction,
	LiquidPhaseFraction,
	Temperature,
	Energy
}																Draw_Type;


} // end of namespace YADE

#endif /* CGAL_SHALE_HPP */

