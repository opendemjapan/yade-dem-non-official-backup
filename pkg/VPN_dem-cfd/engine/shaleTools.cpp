/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#include <pkg/VPN_dem-cfd/engine/shaleTools.hpp>

#include <string>
#include <utility>
#include <ios>

#include <lib/serialization/Serializable.hpp>
#include <lib/high-precision/Constants.hpp>
#include <fstream>
#include <iostream>

#include <boost/smart_ptr/shared_ptr.hpp>
#include <boost/tuple/tuple_comparison.hpp>
#include <boost/filesystem.hpp>
#include <boost/graph/named_function_params.hpp>



namespace yade { // Cannot have #include directive inside.

	
YADE_PLUGIN((shaleTools));
CREATE_LOGGER(shaleTools);

using namespace std;


shaleTools::~shaleTools()
{
}


void shaleTools::printMinArea(Triang_2D& TT, std::string str)
{
	Real minArea = 1e20;
	
	
	for (Triang_2D::Finite_faces_iterator it = TT.finite_faces_begin(); it != TT.finite_faces_end(); it++ )
	{
		K::Triangle_2 triangle(it->vertex(0)->point(),it->vertex(1)->point(),it->vertex(2)->point());
		Real area = std::fabs(triangle.area());

		minArea = std::min(minArea, area);
	}
	
	if (!isQuietMode)
		std::cerr << "      " << str << " = " << minArea << " m2\n";
}




// Funkcja zwraca:
// bok trójkąta będący na BRZEGU próbki: sBound i eBound - współrzędne dwóch węzłów.
// środek cięzkości trójkąta
// wierzchołki trójkąta: vert1, vert2, vert3
boost::tuple<Vector3r/*sBound*/ ,Vector3r/*eBound*/, Vector3r/*cGravity*/, Vector3r,Vector3r,Vector3r>
	shaleTools::znajdz_trojkat_o_ktorym_mowa(
		 std::vector<std::set<Face_handle_2D> >& por
		,size_t pore_id
		,std::map<int /* nr pora */, short int /* węzeł w środku próbki 0..2, pozostałe węzły to brzeg */>& circumferencePores
	)
{
	Face_handle_2D face = *por[pore_id].begin();
	K::Triangle_2 triangle(face ->vertex(0)->point() ,    face ->vertex(1)->point() ,    face ->vertex(2)->point());
	Point_2D ctr = CGAL::centroid(triangle);
	Vector3r vert1(0,0,0), vert2(0,0,0), vert3(0,0,0);
	
	
	vert1[0] = face->vertex(0)->point().x();
	vert1[1] = face->vertex(0)->point().y();
	vert1[2] = 0.0;
	vert2[0] = face->vertex(1)->point().x();
	vert2[1] = face->vertex(1)->point().y();
	vert2[2] = 0.0;
	vert3[0] = face->vertex(2)->point().x();
	vert3[1] = face->vertex(2)->point().y();
	vert3[2] = 0.0;
	
	
	// teraz muszę ustalić który z tych trzech punktów nie jest brzegiem próbki
	if( circumferencePores.find(pore_id) == circumferencePores.end() )
	{
		Vector3r sBound      ( -1000                                                    , -1000                                                    , -1000 );
		Vector3r eBound      ( -1000                                                    , -1000                                                    , -1000 );
		Vector3r cGravity    ( ctr.x()                                                  , ctr.y()                                                  , 0 );


		return boost::make_tuple(sBound,eBound,cGravity,vert1,vert2,vert3);
	}
	else
	{
		short int numerek_wezla_w_srodku = circumferencePores.find(pore_id)->second; // FIXME: jeśli trójkąt nie jest na brzegu próbki, to to jest LOSOWA liczba.
		
		Vector3r sBound      ( face ->vertex(face->ccw(numerek_wezla_w_srodku))->point().x() , face ->vertex(face->ccw(numerek_wezla_w_srodku))->point().y() , 0 );
		Vector3r eBound      ( face ->vertex(face->cw(numerek_wezla_w_srodku))->point().x()  , face ->vertex(face->cw(numerek_wezla_w_srodku))->point().y()  , 0 );
		Vector3r cGravity    ( ctr.x()                                                       , ctr.y()                                                       , 0 );

		
		return boost::make_tuple(sBound,eBound,cGravity,vert1,vert2,vert3);
	}
}


// Funkcja zwraca:
// bok trójkąta będący na BRZEGU próbki: sBound i eBound - współrzędne dwóch węzłów.
// środek cięzkości trójkąta
// wierzchołki trójkąta: vert1, vert2, vert3
boost::tuple<Vector3r/*sBound*/ ,Vector3r/*eBound*/, Vector3r/*cGravity*/, Vector3r,Vector3r,Vector3r>
	shaleTools::find_cell_data(
		 std::vector<Face_handle_2D>& cells
		,size_t cell_id
		,std::map<int /* nr pora */, short int /* węzeł w środku próbki 0..2, pozostałe węzły to brzeg */>& circumferenceCells
	)
{
	Face_handle_2D face = cells[cell_id];
	K::Triangle_2 triangle(face ->vertex(0)->point() ,    face ->vertex(1)->point() ,    face ->vertex(2)->point());
	Point_2D ctr = CGAL::centroid(triangle);
	Vector3r vert1(0,0,0), vert2(0,0,0), vert3(0,0,0);
	
	
	vert1[0] = face->vertex(0)->point().x();
	vert1[1] = face->vertex(0)->point().y();
	vert1[2] = 0.0;
	vert2[0] = face->vertex(1)->point().x();
	vert2[1] = face->vertex(1)->point().y();
	vert2[2] = 0.0;
	vert3[0] = face->vertex(2)->point().x();
	vert3[1] = face->vertex(2)->point().y();
	vert3[2] = 0.0;
	
	
	// teraz muszę ustalić który z tych trzech punktów nie jest brzegiem próbki
	if( circumferenceCells.find(cell_id) == circumferenceCells.end() )
	{
		Vector3r sBound      ( -1000                                                    , -1000                                                    , -1000 );
		Vector3r eBound      ( -1000                                                    , -1000                                                    , -1000 );
		Vector3r cGravity    ( ctr.x()                                                  , ctr.y()                                                  , 0 );


		return boost::make_tuple(sBound,eBound,cGravity,vert1,vert2,vert3);
	}
	else
	{
		short int numerek_wezla_w_srodku = circumferenceCells[cell_id]; // FIXME: jeśli trójkąt nie jest na brzegu próbki, to to jest LOSOWA liczba.
		
		Vector3r sBound      ( face ->vertex(face->ccw(numerek_wezla_w_srodku))->point().x() , face ->vertex(face->ccw(numerek_wezla_w_srodku))->point().y() , 0 );
		Vector3r eBound      ( face ->vertex(face->cw(numerek_wezla_w_srodku))->point().x() , face ->vertex(face->cw(numerek_wezla_w_srodku))->point().y() , 0 );
		Vector3r cGravity    ( ctr.x()                                                  , ctr.y()                                                  , 0 );

		
		return boost::make_tuple(sBound,eBound,cGravity,vert1,vert2,vert3);
	}
}


// https://stackoverflow.com/questions/563198/how-do-you-detect-where-two-line-segments-intersect
// Returns 1 if the lines intersect, otherwise 0. In addition, if the lines 
// intersect the intersection point may be stored in the floats i_x and i_y.
int shaleTools::get_line_intersection(Real p0_x, Real p0_y, Real p1_x, Real p1_y, 
    Real p2_x, Real p2_y, Real p3_x, Real p3_y, Real& return_x, Real& return_y)
{
    Real s1_x, s1_y, s2_x, s2_y;
    s1_x = p1_x - p0_x;     s1_y = p1_y - p0_y;
    s2_x = p3_x - p2_x;     s2_y = p3_y - p2_y;

    Real s, t;
    s = (-s1_y * (p0_x - p2_x) + s1_x * (p0_y - p2_y)) / (-s2_x * s1_y + s1_x * s2_y);
    t = ( s2_x * (p0_y - p2_y) - s2_y * (p0_x - p2_x)) / (-s2_x * s1_y + s1_x * s2_y);

    if (s >= 0 && s <= 1 && t >= 0 && t <= 1)
    {
        // Collision detected
        return_x = p0_x + (t * s1_x);
        return_y = p0_y + (t * s1_y);
        return 1;
    }

    return 0; // No collision
}



std::pair<Point_2D,Point_2D> shaleTools::znajdz_dwa_wspolne_wierzcholki(Face_handle_2D insideFace, Face_handle_2D outsideFace)
{
	Point_2D v1(0.0, 0.0);
	Point_2D v2(0.0, 0.0);
	bool	 found = false;
	
	for (int i = 0; i < 3; i++)
	{
		Face_handle_2D neighbor = insideFace->neighbor(i);
		
		if (outsideFace == neighbor)
		{
			v1 = insideFace->vertex(insideFace->ccw(i))->point();
			v2 = insideFace->vertex(insideFace->cw(i))->point();
			
			found = true;
			break;
		}
	}
	
	
	if (!found)
	{
		std::cerr << "\nERROR 0051: can't find vertex\n";
		exit(1);
	}

	
	return std::make_pair(v1,v2);
}



std::set<Vertex_handle_2D> shaleTools::deleteSuspiciousVertexes(Triang_2D& TT, Real minRadius, Real angleInc)
{
	Real							minAreaTriangleCheckSq = Mathr::TWO_PI * std::pow( minRadius / 20.0 , 2.0);
	std::set<Face_handle_2D>		problematic_triangles;
	Real							minDistTriangleCheckSq = std::pow( angleInc * minRadius / 5.0 , 2.0);
	std::set<Vertex_handle_2D>		problematic_vertices;
	std::set<Vertex_handle_2D>		neighbors_stay;
	
	
	
	// remove vertices very close to each other
	// 1. first find all traignles with suspiciously small area and ILL (deformed) triangles

	for (Triang_2D::Finite_faces_iterator it = TT.finite_faces_begin(); it != TT.finite_faces_end(); it++ )
	{
		K::Triangle_2 triangle(it->vertex(0)->point(),it->vertex(1)->point(),it->vertex(2)->point());
		Real area = std::fabs(triangle.area());

		if (area < minAreaTriangleCheckSq )
			problematic_triangles.insert(it);
	}

	if (!isQuietMode)
		printMinArea(TT, "Minimum area of triangle befor deleting");

	// 2. then find vertices that are too close to them
	for (std::set<Face_handle_2D>::iterator it = problematic_triangles.begin() ; it != problematic_triangles.end() ; it++ )
	{
		for(int i_local = 0 ; i_local < 3 ; i_local++)
		{
			Vertex_handle_2D curr_vert = (*it)->vertex(i_local);
			if(neighbors_stay.find(curr_vert) != neighbors_stay.end()) { continue; };

			Vertex_circulator_2D cit   = TT.incident_vertices(curr_vert), cit_end = cit;

			do
			{
				Real distSq = std::pow(cit->point().x() - curr_vert->point().x() , 2.0) + std::pow(cit->point().y() - curr_vert->point().y() , 2.0);

				if(distSq < minDistTriangleCheckSq)
				{  // no need to search more, this vertex has to go
					problematic_vertices.insert((*it)->vertex(i_local));
					neighbors_stay.insert(cit);
					break;
				};
			} while( ++cit != cit_end );
		}
	}
	

	return problematic_vertices;
}




std::pair<Body::id_t, Body::id_t> shaleTools::findBodiesAroundT2Tchannel(int pore1,
																	int pore2,
																	std::vector<std::set<Face_handle_2D> >& pore_groups,
																	std::set<std::pair<Face_handle_2D, Body::id_t> >& facesInsideSpheres2d)
{
	std::pair<Body::id_t, Body::id_t> ret = std::pair<Body::id_t, Body::id_t>(-1, -1);
	Body::id_t sphere1 = -1;
	Body::id_t sphere2 = -1;
	
	
	for (std::set<Face_handle_2D>::iterator pit = pore_groups[pore1].begin(); pit != pore_groups[pore1].end(); pit++)
	{
		Face_handle_2D currFace = *pit;
		std::set<std::pair<Face_handle_2D, Body::id_t> >::iterator fInsideSphere = facesInsideSpheres2d.lower_bound(std::pair<Face_handle_2D, Body::id_t>(currFace, -1));
		
		if (fInsideSphere != facesInsideSpheres2d.end())
		{
			sphere1 = fInsideSphere->second;
			break;
		}
			
	}
	
	
	if (sphere1 >= 0)
	{
		for (std::set<Face_handle_2D>::iterator pit = pore_groups[pore2].begin(); pit != pore_groups[pore2].end(); pit++)
		{
			Face_handle_2D currFace = *pit;
			std::set<std::pair<Face_handle_2D, Body::id_t> >::iterator fInsideSphere = facesInsideSpheres2d.lower_bound(std::pair<Face_handle_2D, Body::id_t>(currFace, -1));

			if (fInsideSphere != facesInsideSpheres2d.end())
			{
				sphere2 = fInsideSphere->second;

				if (sphere2 != sphere1)
					break;
				else
					sphere2 = -1;
			}
		}
	}
	
	ret = std::pair<Body::id_t, Body::id_t>(sphere1, sphere2);
	
	return ret;
}


} // end of namespace YADE
