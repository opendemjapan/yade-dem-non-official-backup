/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/




#include "heatPore.hpp"
#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>
#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>

#include <CGAL/intersections.h>
#include <CGAL/centroid.h>


#include <Eigen/Core>
#include <Eigen/Geometry>

#include <iostream>
#include <pthread.h>
#include <thread>
#include <time.h>


namespace yade { // Cannot have #include directive inside.


YADE_PLUGIN((heatPore));
CREATE_LOGGER(heatPore);

using namespace std;




heatPore::~heatPore()
{
}


void heatPore::waitForKeyboard()
{
	cout << "\nPress any key to continue:";
	
	while (1) 
	{
		std::this_thread::sleep_for(std::chrono::milliseconds(500));
		if (std::cin.get() != '\n')
			break;
	};
	
	cout << "\n";
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function retrieves area normal vector of the face of "indx" position in the list of modified neighbors.
 * 
 * indx			- position in the list of modified neighbors.
 * 
 * Function returns area normal vector.
 */
Vector3r heatPore::getAreaNormalVector(int indx)
{
	std::map<int, Vector3r>::iterator	find_it = modPore.areaNormalVectors.find(indx);
	
	if (find_it != modPore.areaNormalVectors.end())
		return find_it->second;
	else
	{
		// ERROR
		std::cerr << "\nCRITICAL ERROR:   In object heatPore, area norma vector hasn't been found.\n";
		exit(1);
	}
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function retrieves vector dr (from pore gravity center to face center) of "indx" position in the list of modified neighbors.
 * 
 * indx			- position in the list of modified neighbors.
 * 
 * Function returns vector dr.
 */
Vector3r heatPore::getVector_dr(int indx)
{
	std::map<int, Vector3r>::iterator	find_it = modPore.vectors_dr.find(indx);
	
	if (find_it != modPore.vectors_dr.end())
		return find_it->second;
	else
	{
		// ERROR
		std::cerr << "\nCRITICAL ERROR:   In object heatPore, vector dr hasn't been found.\n";
		exit(1);
	}
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function retrieves velocity magnitude of channel S2S of "indx" position in the list of modified neighbors.
 * 
 * indx			- position in the list of modified neighbors.
 * 
 * Function returns velocity magnitude of channel S2S.
 */
Real heatPore::getVelocity_S2S(int indx)
{
	std::map<int, Real>::iterator	find_it = modPore.velocities_S2S.find(indx);
	
	if (find_it != modPore.velocities_S2S.end())
		return find_it->second;
	else
	{
		// ERROR
		std::cerr << "\nCRITICAL ERROR:   In object heatPore, velocity S2S hasn't been found.\n";
		std::cerr <<   "              Pore no      = " << modPore.orignalPore.pNumber << "\n";
		
		std::cerr <<   "              Connect type = " << (modPore.neighbors[indx].second == pore::toPore ? "pore-to-pore\n" : (modPore.neighbors[indx].second == pore::toCell ? "pore-to-cell\n" :
			(modPore.neighbors[indx].second == pore::toPore_S2S ? "pore-to-pore-S2S\n" : "pore-to-boundary\n")));
		
		std::cerr <<   "              Neighbors no = " << modPore.neighbors.size() << "\n";
		
		for (std::map<int, Real>::iterator it = modPore.velocities_S2S.begin(); it != modPore.velocities_S2S.end(); it++)
		{
			std::cerr <<   "                    Neighbor no = " << it->first << "\n";
			std::cerr <<   "                    Neighbor vel= " << it->second << "\n";
		}
		
		std::cerr <<   "              Searched no  = " << indx << "\n\n";
		
		waitForKeyboard();
		
		exit(1);
	}
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function creates a initial polygon from triangle face (pore, no S2S channels),
 * and complite list of "neigbor_vs_polygon".
 * 
 * porecracksys	- pore system.
 * 
 * Function returns nothing.
 */
void heatPore::createBasicPolygon(fluidflowsystem& porecracksys)
{
	Face_handle_2D	face_c0 = modPore.orignalPore.poreFace;
	
	
	for (int i = 0; i< 3; i++)
	{
		int		poreNeighborNo = getNeighborNumber(i);
		
		if (i == 0)
		{
			modPore.porePolygon.push_back( face_c0->vertex( face_c0->ccw(i) )->point() );
			modPore.porePolygon.push_back( face_c0->vertex( face_c0->cw(i) )->point() );
			modPore.neigbor_vs_polygon[poreNeighborNo] = i;
		}
		else if (i == 1)
		{
			modPore.porePolygon.push_back( face_c0->vertex( face_c0->cw(i) )->point() );
			modPore.neigbor_vs_polygon[poreNeighborNo] = i;
		}
		else if (i == 2)
			modPore.neigbor_vs_polygon[poreNeighborNo] = i;
	}
	
	
	// CHECK THE POLYGON
	if (!modPore.porePolygon.is_simple())
	{
		// ERROR
		std::cerr << "\nCRITICAL ERROR:   In object heatPore, polygon 2D isn't simple!   Number of plygon edges = " << modPore.neigbor_vs_polygon.size() << "\n";
		exit(1);
	}
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function retrieves a pore neighbor number in the list of pore neighbors.
 * 
 * edge_no		- index pointing to face edge to check.
 * 
 * Function returns pore neighbor number in the list of pore neighbors.
 */
int heatPore::getNeighborNumber(int edge_no)
{
	int					neighbor_no = -1;
	Face_handle_2D		face_c0 = modPore.orignalPore.poreFace;
	Vertex_handle_2D	edge_vertex_1 = face_c0->vertex( face_c0->ccw(edge_no) );
	Vertex_handle_2D	edge_vertex_2 = face_c0->vertex( face_c0->cw(edge_no) );
	
	
	for (std::map<int, std::pair<Vertex_handle_2D, Vertex_handle_2D>>::iterator it = modPore.neighbor_vs_edge_vertices.begin(); it != modPore.neighbor_vs_edge_vertices.end(); it++)
	{
		Vertex_handle_2D	check_vertex_1 = it->second.first;
		Vertex_handle_2D	check_vertex_2 = it->second.second;

		if ( ((edge_vertex_1 == check_vertex_1) && (edge_vertex_2 == check_vertex_2)) ||
			((edge_vertex_1 == check_vertex_2) && (edge_vertex_2 == check_vertex_1)) )
		{
			neighbor_no = it->first;
			break;
		}
	}
	
	
	
	if (neighbor_no == -1)
	{
		// ERROR
		std::cerr << "\nCRITICAL ERROR:   In object heatPore, neighbor number hasn't been found\n";
		
		if (modPore.orignalPore.isOnEdge)
		{
			std::cerr << "                 Pore " << modPore.orignalPore.pNumber << " is on boundary\n";
			std::cerr << "                        Start point : " << modPore.orignalPore.sPointBoundEdge << ",   End point : " << modPore.orignalPore.ePointBoundEdge << "\n\n";
			
			for (int i = 0; i < (int)modPore.neighbor_vs_edge_vertices.size(); i++)
			{
				Vertex_handle_2D	check_vertex_1 = modPore.neighbor_vs_edge_vertices[i].first;
				Vertex_handle_2D	check_vertex_2 = modPore.neighbor_vs_edge_vertices[i].second;
		
				std::cerr << "                        Neighbor edge vertex 1 : " << check_vertex_1->point() << ",   Neighbor edge vertex 2 : " << check_vertex_2->point() << "\n\n";
			}
		}
		else
			std::cerr << "                 Pore " << modPore.orignalPore.pNumber << " isn't on boundary\n";
		
		waitForKeyboard();
		
		exit(1);
	}
	
	
	return neighbor_no;
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function computes intersection point between channel (duct) and pore (triangle) edge:
 * 
 * edgeSegment	- polygon edge,
 * duct			- channel (duct),
 * porecracksys	- pore system.
 * 
 * Function returns intersection point.
 */
Point_2D heatPore::getEdgeDuctIntersection(Segment_2D edgeSegment, poreconnects duct, fluidflowsystem& porecracksys)
{
	Point_2D		ret;
	Point_2D		DApoint(-1.0, -1.0);
	Point_2D		spDuct(duct.startPoint[0], duct.startPoint[1]);
	Point_2D		epDuct(duct.endPoint[0], duct.endPoint[1]);
	Segment_2D		ductSegment(spDuct, epDuct);


	if (CGAL::do_intersect(ductSegment, edgeSegment))
	{
		CGAL::cpp11::result_of<Kexact::Intersect_2(Kexact::Segment_2, Kexact::Segment_2)>::type intersect_Exact;
		IK_to_EK				to_exact;
		EK_to_IK				to_inexact;
		Kexact::Segment_2		duct_exact;
		Kexact::Segment_2		edge_exact;


		duct_exact = to_exact(ductSegment);
		edge_exact = to_exact(edgeSegment);

		intersect_Exact = CGAL::intersection(duct_exact, edge_exact);

		if (intersect_Exact)
		{ 
			Kexact::Point_2*	point_intersect_Exact;

			point_intersect_Exact   = boost::get< Kexact::Point_2 >(&*intersect_Exact);

			if (bool(point_intersect_Exact))
			{
				Point_2D intersectPoint( to_inexact(*point_intersect_Exact) );

				DApoint = intersectPoint;
			}
		}
	}
	
	
	ret = DApoint;
	
	
	return ret;
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function gets vector perpendicular do channel S2S of length equal to channel's height:
 * 
 * duct			- channel,
 * edge_segment	- polygon edge segment.
 * 
 * Function returns vector perpendicular do channel S2S.
 */
Vector3r heatPore::getPerpendicularVector_to_S2S_channel(poreconnects duct, Segment_2D edge_segment)
{
	Vector3r									ret(0.0, 0.0, 0.0);
	
	Eigen::Transform <Real , 3, Eigen::Affine > t = Eigen::Transform <Real, 3, Eigen::Affine>::Identity();
	
	Vector3r									ductVector( duct.endPoint[0] - duct.startPoint[0], duct.endPoint[1] - duct.startPoint[1], 0.0 );
	Vector3r									perpVector(0.0, 0.0, 0.0);
	Point_2D									sp = edge_segment.source();
	Point_2D									ep = edge_segment.target();
	Vector3r									edge_vector( ep.x() - sp.x(), ep.y() - sp.y(), 0.0);
	Real										acos = 0.0;
	Real										edgeLen = sqrt(edge_segment.squared_length());
	Real										maxChannelWidth = edgeLen * coeffWidthReduction;
	Real										channelWidth = duct.chWidth;
	
	
	if (channelWidth > maxChannelWidth)
		channelWidth = maxChannelWidth;
	
	
	t.rotate(Eigen::AngleAxisd( M_PI/2.0 , Vector3r::UnitZ () ));
	perpVector = t * ductVector;
	
	perpVector.normalize();
	edge_vector.normalize();
	
	acos = edge_vector.dot(perpVector);
	
	if (acos >= 0.0)
		ret = channelWidth * perpVector;
	else
		ret = (-1.0) * channelWidth * perpVector;
	
	
	return ret;
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function computes new vertex point in polygon:
 * 
 * intersecSegment	- edge segment intersected by channel S2S,
 * duct				- channel S2S,
 * intersecPoint	- intersection point of edge segment by channel S2S,
 * porecracksys		- pore system.
 * 
 * Function returns new vertex point in polygon.
 */
std::pair<Point_2D, heatPore::vertexType> heatPore::getNewVertexPoint(Segment_2D intersecSegment, poreconnects duct, Point_2D intersecPoint, fluidflowsystem& porecracksys, int intersecIndex)
{
	vertexType					type_vertex;
	Point_2D					newVertex(-1.0, -1.0);
	Vector3r					perpendicularVector = getPerpendicularVector_to_S2S_channel(duct, intersecSegment);

								// start point of the edge segment
	Point_2D					sp_edge = intersecSegment.source();

								// end point of the edge segment
	Point_2D					ep_edge = intersecSegment.target();
	
	Real						sp_dist_neigh = 0.0;		// distance of intersection point from neighbor edge start point
	Real						ep_dist_neigh = 0.0;		// distance of intersection point from neighbor edge end point


	
	
	// FIND INTERSECTION POINT WITH EDGE OF ORIGINAL PORE ******************
	Face_handle_2D				face_c0 = modPore.orignalPore.poreFace;
	Point_2D					edge_c0_instersect(-1.0, -1.0);
	
	//							index of vertex oposite to the intersected edge
	int							intersec_index_no = 0;
	bool						found = false;
	
	for (int i = 0; i < 3; i++)
	{
		Segment_2D	c0_edge_Segment( face_c0->vertex(face_c0->ccw(i))->point(), face_c0->vertex(face_c0->cw(i))->point() );
		
		
		edge_c0_instersect = getEdgeDuctIntersection(c0_edge_Segment, duct, porecracksys);
		
		if (edge_c0_instersect != Point_2D(-1.0, -1.0))
		{
			// NEIGHBOR EDGE IS INTERSECTED
			found = true;
			intersec_index_no = i;
			break;
		}
	}
	
	if (!found)
	{
		// ERROR
		std::cerr << "\nCRITICAL ERROR:   In object heatPore, intesection point with edge of original pore haven't been found\n";
		exit(1);
	}
	// *********************************************************************
	
	
	
	
	// FIND INTERSECTION POINT WITH OTHER EDGE OF NEIGHBOR *****************
	Face_handle_2D				face_neigh = face_c0->neighbor(intersec_index_no);
	Point_2D					neigh_instersect(-1.0, -1.0);
	
	
	found = false;
	
	for (int i = 0; i < 3; i++)
	{
		Segment_2D	neigh_intersecSegment( face_neigh->vertex(face_neigh->ccw(i))->point(), face_neigh->vertex(face_neigh->cw(i))->point() );
		
		neigh_instersect = getEdgeDuctIntersection(neigh_intersecSegment, duct, porecracksys);
		
		if ( (neigh_instersect != Point_2D(-1.0, -1.0)) && (neigh_instersect != edge_c0_instersect) )
		{
			// NEIGHBOR EDGE IS INTERSECTED
			found = true;
			break;
		}
	}
	
	if (!found)
		neigh_instersect = edge_c0_instersect;
	// *********************************************************************
	
	
	
	
	// FIND FINAL INTERSECTION POINT ***************************************
	sp_dist_neigh = sqrt(pow(sp_edge.x() - neigh_instersect.x(), 2.0) + pow(sp_edge.y() - neigh_instersect.y(), 2.0));
	ep_dist_neigh = sqrt(pow(ep_edge.x() - neigh_instersect.x(), 2.0) + pow(ep_edge.y() - neigh_instersect.y(), 2.0));

	if (sp_dist_neigh < ep_dist_neigh)
	{
		newVertex = Point_2D( sp_edge.x() + perpendicularVector[0], sp_edge.y() + perpendicularVector[1] );
		type_vertex = heatPore::source;
	}
	else
	{
		newVertex = Point_2D( ep_edge.x() - perpendicularVector[0], ep_edge.y() - perpendicularVector[1] );
		type_vertex = heatPore::target;
	}
	// *********************************************************************

	
	
	return std::pair<Point_2D, vertexType>(newVertex, type_vertex);
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function retrieves neighbor index in the list of neighbors for the edge number in polygon.
 * 
 * edgeIndex	- edge number in polygon.
 * 
 * Function returns neighbor index.
 */
int heatPore::getNeighborNumberFromPolygonIndex(int edgeIndex)
{
	int		neighNo = -1;
	bool	found = false;
	
	
	for (int i = 0 ; i < (int)modPore.neigbor_vs_polygon.size(); i++)
	{
		std::map<int, int>::iterator	find_it = modPore.neigbor_vs_polygon.find(i);
		
		if (find_it != modPore.neigbor_vs_polygon.end())
		{
			int		currEdgeIndex = find_it->second;
		
			if (currEdgeIndex == edgeIndex)
			{
				neighNo = i;
				found = true;
				break;
			}
		}
	}
	
	
	if (!found)
	{
		// ERROR
		std::cerr << "\nCRITICAL ERROR:   In object heatPore, neighbor index hasn't been found for edge index = " << edgeIndex << "\n";
		std::cerr << "                List of neighbors:\n";
		
		for (int i = 0 ; i < (int)modPore.neigbor_vs_polygon.size(); i++)
			std::cerr << "                        neighbor : " << i << ",   edge : " << modPore.neigbor_vs_polygon.find(i)->second << "\n";
		
		waitForKeyboard();

		exit(1);
	}
	
	
	return neighNo;
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function adds to polygon edge representing S2S channel.
 * 
 * S2S_indx		- S2S channel index in the list of pore neighbors,
 * porecracksys	- pore system.
 * 
 * Function returns nothing.
 */
void heatPore::add_S2Sedge_to_polygon(int S2S_indx, fluidflowsystem& porecracksys)
{
	poreconnects	duct;
	pore			c0 = modPore.orignalPore;
	pore			c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(modPore.neighbors[S2S_indx].first);
	bool			found = false;
	
	
	// FIND DUCT IN THE DUCT LIST ********************************************
	for (int i = 0 ; i < (int)modPore.orignalPore.ductsList.size(); i++)
	{
		poreconnects	cduct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(modPore.orignalPore.ductsList[i]);
		
		if ( ( (cduct.chUPconnect == c0.pNumber) && (cduct.chDOWNconnect == c1.pNumber) ) ||
					( (cduct.chUPconnect == c1.pNumber) && (cduct.chDOWNconnect == c0.pNumber) ) )
		{
			duct = cduct;
			found = true;
			break;
		}
	}
	
	if (!found)
	{
		// ERROR
		std::cerr << "\nCRITICAL ERROR:   In object heatPore, duct hasn't been found!\n";
		exit(1);
	}
	// ***********************************************************************
	
	
	
	// FIND POLYGON EDGE INTERSECTED BY CHANNEL S2S **************************
	Point_2D		intersecPoint(0.0, 0.0);	// intersection point
	int				intersecIndex = -1;			// index in polygon of edge that is intersected by channel S2S
	Segment_2D		intersecSegment;			// polygon edge that is intersected by channel S2S
	
	found = false;
	
	for (int i = 0; i < (int)modPore.porePolygon.size(); i++)
	{
		Segment_2D	currEdge = modPore.porePolygon.edge(i);
		
		intersecPoint = getEdgeDuctIntersection(currEdge, duct, porecracksys);
		
		if (intersecPoint != Point_2D(-1.0, -1.0))
		{
			found = true;
			intersecIndex = i;
			intersecSegment = currEdge;
			break;
		}
	}
	
	if (!found)
	{
		// ERROR
		std::cerr << "\nCRITICAL ERROR:   In object heatPore, intersection point hasn't been found!\n";
		exit(1);
	}
	// ***********************************************************************
	
	
	
	// FIND NEW POINT OF POLYGON EDGE CREATED BY CHANNEL S2S *****************
	std::pair<Point_2D, vertexType>	newVertexData;
	Point_2D	newVertexPoint(-1.0, -1.0);
	vertexType	newVertexType;
	
	newVertexData = getNewVertexPoint(intersecSegment, duct, intersecPoint, porecracksys, intersecIndex);		// new vertex point in polygon
	
	newVertexPoint = newVertexData.first;
	newVertexType = newVertexData.second;
	
	if (newVertexPoint == Point_2D(-1.0, -1.0))
	{
		// ERROR
		std::cerr << "\nCRITICAL ERROR:   In object heatPore, new vertex point hasn't been found!\n";
		exit(1);
	}
	// ***********************************************************************
	
	
	
	// ADD NEW POINT TO POLYGON WHICH IS CREATED BY CHANNEL S2S **************
	// old edge index in polygon		- intersecIndex
	// new vertex point in polygon		- newVertexPoint
	//
	//                   2
	// newVertexPoint    *
	//		    x     *   *
	//		      *        *
	//		  *             *
	//	0 ******************** 1
	//  beforeVertIndex
	
	
	int							beforeVertIndex = -1;				// vertex index before which, "newVertexPoint" point must be inserted
	int							intersectedNeighborNumber = -1;		// index of old neighbor in the list of neighbors
	Polygon_2D::Vertex_iterator	beforeVertIndexIterator;	
	
	
	intersectedNeighborNumber = getNeighborNumberFromPolygonIndex(intersecIndex);

	
	if (intersecIndex == ((int)modPore.porePolygon.size()-1))
		beforeVertIndex = 0;
	else
		beforeVertIndex = intersecIndex + 1;
	
	if (beforeVertIndex > ((int)modPore.porePolygon.size()-1))
	{
		// ERROR
		std::cerr << "\nCRITICAL ERROR:   In object heatPore, beforeVertIndex exceeds the size of the plolygon!\n";
		exit(1);
	}
	
	beforeVertIndexIterator = modPore.porePolygon.vertices_begin() + beforeVertIndex;
	
	
	
	
	// RENUMBER NEXT OLD EDGES IN NEIGHBORS LIST *****************************
	for (int i = 0; i < (int)modPore.neigbor_vs_polygon.size(); i++)
	{
		std::map<int, int>::iterator	find_it = modPore.neigbor_vs_polygon.find(i);
		
		if (find_it != modPore.neigbor_vs_polygon.end())
		{
			int		currEdgeNo = find_it->second;

			if (beforeVertIndex == 0)
			{
				if (currEdgeNo != intersecIndex)
					modPore.neigbor_vs_polygon[i] = currEdgeNo + 1;
			}
			else
			{

				if (currEdgeNo != intersecIndex)
				{
					if ( (currEdgeNo > intersecIndex) && (currEdgeNo < (int)modPore.neigbor_vs_polygon.size() ) )
						modPore.neigbor_vs_polygon[i] = currEdgeNo + 1;
				}
			}
		}
		else
		{
			// ERROR
			std::cerr << "\nCRITICAL ERROR:   In object heatPore, current edge no in the plolygon hasn't been found!\n";
			exit(1);
		}
	}
	// ***********************************************************************
	
	
	

	// RENUMBER NEW EDGES IN NEIGHBORS LIST **********************************
	if ( (intersecIndex + 1) >= (int)modPore.neigbor_vs_polygon.size() )
	{
		// ERROR
		std::cerr << "\nCRITICAL ERROR:   In object heatPore, intersecIndex+1 = " << (intersecIndex+1) << " exceeds the size of the polygon!\n";
		std::cerr <<   "                                 Number of neighbors  = " << modPore.neighbors.size() << "\n";
		
		exit(1);
	}
	
	if (newVertexType == vertexType::source)
	{
		if (beforeVertIndex == 0)
		{
			// new edge number of S2S channel in polygon
			modPore.neigbor_vs_polygon[S2S_indx] = intersecIndex + 1;

			// new edge number of intersected neighbor in polygon
			modPore.neigbor_vs_polygon[intersectedNeighborNumber] = 0;
		}
		else
		{
			// new edge number of S2S channel in polygon
			modPore.neigbor_vs_polygon[S2S_indx] = intersecIndex;

			// new edge number of intersected neighbor in polygon
			modPore.neigbor_vs_polygon[intersectedNeighborNumber] = intersecIndex + 1;
		}
	}
	else if (newVertexType == vertexType::target)
	{
		if (beforeVertIndex == 0)
		{
			// new edge number of S2S channel in polygon
			modPore.neigbor_vs_polygon[S2S_indx] = 0;

			// new edge number of intersected neighbor in polygon
			modPore.neigbor_vs_polygon[intersectedNeighborNumber] = intersecIndex + 1;
		}
		else
		{
			// new edge number of S2S channel in polygon
			modPore.neigbor_vs_polygon[S2S_indx] = intersecIndex + 1;

			// new edge number of intersected neighbor in polygon
			modPore.neigbor_vs_polygon[intersectedNeighborNumber] = intersecIndex;
		}
	}
	
	modPore.porePolygon.insert(beforeVertIndexIterator, newVertexPoint);
	// ***********************************************************************
	
	
	return;
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function computes area normal vector to the edge.
 * 
 * edge		- position number of the edge in the list of polygon edges (should be in the same order as the list "modPoreNeighbors").
 * 
 * Function returns area normal vector.
 */
Vector3r heatPore::comp_AreaNormalVector(int edge_no)
{
	Point_2D									sp = modPore.porePolygon.edge(edge_no).source();
	Point_2D									ep = modPore.porePolygon.edge(edge_no).target();
	Vector3r									edge_vector(ep.x() - sp.x(), ep.y() - sp.y(), 0.0);							// vector of the current edge directed from source to target
	
	Eigen::Transform <Real , 3, Eigen::Affine > t = Eigen::Transform <Real, 3, Eigen::Affine>::Identity();
	
	Vector3r									edge_normal_vector(0.0, 0.0, 0.0);											// vector normal to the current edge vector
	Point_2D									edgeCenter = Point_2D( (ep.x() + sp.x())/2.0, (ep.y() + sp.y())/2.0 );		// center point of the edge
	Point_2D									testPoint;
	Real										edgeLength = 0.0;															// length of the current edge
	
	
	t.rotate(Eigen::AngleAxisd( M_PI/2.0 , Vector3r::UnitZ () ));
	edge_normal_vector = t * edge_vector;
	edgeLength = edge_normal_vector.norm();
	
	testPoint = Point_2D(edgeCenter.x() + (0.005 * edgeLength) * edge_normal_vector[0], edgeCenter.y() + (0.005 * edgeLength) * edge_normal_vector[1]);
	
	if (modPore.porePolygon.has_on_bounded_side(testPoint))
		edge_normal_vector = (-1.0) * edge_normal_vector;
	
	
	return edge_normal_vector;
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function generates area normal vectors for all neighbors in the list of neighbors.
 * 
 * 
 * Function returns nothing.
 */
void heatPore::generate_AreaNormalVectors()
{
	modPore.areaNormalVectors.clear();
	
	for (int i = 0; i < (int)modPore.neigbor_vs_polygon.size(); i++)
	{
		Vector3r						areaNormalVector(0.0, 0.0, 0.0);
		std::map<int, int>::iterator	find_it = modPore.neigbor_vs_polygon.find(i);
		
		
		if (find_it != modPore.neigbor_vs_polygon.end())
		{
			int	edge_no = find_it->second;
			
			areaNormalVector = comp_AreaNormalVector(edge_no);
			modPore.areaNormalVectors.insert( std::pair<int, Vector3r>(i, areaNormalVector) );
		}
		else
		{
			// ERROR
			std::cerr << "\nCRITICAL ERROR:   In object heatPore, edge number hasn't been found for neighbor " << i << " !\n";
			exit(1);
		}
	}
	
	
	
	return;
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function generates dr vectors for all neighbors in the list of neighbors.
 * 
 * 
 * Function returns nothing.
 */
void heatPore::generate_dr_Vectors()
{
	modPore.vectors_dr.clear();
	
	for (int i = 0; i < (int)modPore.neigbor_vs_polygon.size(); i++)
	{
		std::map<int, int>::iterator	find_it = modPore.neigbor_vs_polygon.find(i);
		
		
		if (find_it != modPore.neigbor_vs_polygon.end())
		{
			int	posId_in_polygon = find_it->second;
			
			
			Segment_2D	edge = modPore.porePolygon.edge(posId_in_polygon);
			Point_2D	face_center( (edge.source().x() + edge.target().x()) / 2.0, (edge.source().y() + edge.target().y()) / 2.0 );
			Vector3r	vector_dr( face_center.x() - modPore.orignalPore.gravityCenter[0], face_center.y() - modPore.orignalPore.gravityCenter[1], 0.0 );

			modPore.vectors_dr.insert( std::pair<int, Vector3r>(i, vector_dr) );
		}
		else
		{
			// ERROR
			std::cerr << "\nCRITICAL ERROR:   In object heatPore, edge number hasn't been found!\n";
			exit(1);
		}
	}
	
	
	
	return;
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function generates volocitios in channels S2S for S2S neighbors in the list of neighbors.
 * 
 * 
 * Function returns nothing.
 */
void heatPore::generate_velocities_S2S(fluidflowsystem& porecracksys, bool oldVelocity)
{
	pore		c0 = modPore.orignalPore;
	
	
	modPore.velocities_S2S.clear();
	
	for (int i = 0; i < (int)modPore.neighbors.size(); i++)
	{
		if (modPore.neighbors[i].second == pore::toPore_S2S)
		{
			std::map<int, Vector3r>::iterator		find_it = modPore.areaNormalVectors.find(i);

			if (find_it != modPore.areaNormalVectors.end())
			{
				pore								c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(modPore.neighbors[i].first);
				poreconnects						duct;
				Real								ductWidth = 0.0;
				Real								modDuctWidth = 0.0;
				Real								widthRatio = 0.0;
				Real								velocity = 0.0;
				bool								found = false;
				
				std::map<int, int>::iterator		find_edge = modPore.neigbor_vs_polygon.find(i);
				
				
				if (find_edge == modPore.neigbor_vs_polygon.end())
				{
					// ERROR
					std::cerr << "\nCRITICAL ERROR:   In object heatPore, edge hasn't been found.\n";
					std::cerr <<   "              Pore no     = " << c0.pNumber << "\n";
					std::cerr <<   "              Neighbor no = " << i << "\n";
					
					waitForKeyboard();
					
					exit(1);
				}
				
				
				int				edgeNo = find_edge->second;
				Segment_2D		edge = modPore.porePolygon.edge(edgeNo);


				// FIND DUCT IN THE DUCT LIST ********************************************
				for (int j = 0 ; j < (int)modPore.orignalPore.ductsList.size(); j++)
				{
					poreconnects	cduct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(modPore.orignalPore.ductsList[j]);

					if ( ( (cduct.chUPconnect == c0.pNumber) && (cduct.chDOWNconnect == c1.pNumber) ) ||
								( (cduct.chUPconnect == c1.pNumber) && (cduct.chDOWNconnect == c0.pNumber) ) )
					{
						duct = cduct;
						found = true;
						break;
					}
				}


				if (!found)
				{
					// ERROR
					std::cerr << "\nCRITICAL ERROR:   In object heatPore, channel hasn't been found.\n";
					std::cerr <<   "              Pore no = " << c0.pNumber << "\n";
					
					exit(1);
				}
				

				ductWidth = duct.chWidth;
				modDuctWidth = sqrt(edge.squared_length());
				widthRatio = ductWidth / modDuctWidth;

				if (oldVelocity)
					velocity = fabs(duct.fluidVelocity_prev);
				else
					velocity = fabs(duct.fluidVelocity_next);
				
				velocity = velocity * widthRatio;

				modPore.velocities_S2S.insert( std::pair<int, Real>(i, velocity) );
			}
			else
			{
				// ERROR
				std::cerr << "\nCRITICAL ERROR:   In object heatPore, area normal vector hasn't been found - case velocities in channels S2S.\n";
				std::cerr <<   "              Pore no     = " << c0.pNumber << "\n";
				std::cerr <<   "              Neighbor no = " << i << "\n";
				
				waitForKeyboard();
				
				exit(1);
			}
		}
	}
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function checks whether the polygon edge (pointed to by index_pointing_to_edge) is boundary edge:
 * 
 * index_pointing_to_edge	- index pointing to the edge.
 * 
 * 
 * Function returns true if edge is boundary or false if edge isn't boundary.
 */
bool heatPore::isBoundary(pore c0, int index_pointing_to_edge)
{
	Vector3r		boundary_vector(c0.ePointBoundEdge[0] - c0.sPointBoundEdge[0], c0.ePointBoundEdge[1] - c0.sPointBoundEdge[1], 0.0);
	Face_handle_2D	face_c0 = c0.poreFace;
	bool			is_bound = false;
	
	
	boundary_vector.normalize();
	
	Point_2D	sp = face_c0->vertex(face_c0->ccw(index_pointing_to_edge))->point();
	Point_2D	ep = face_c0->vertex(face_c0->cw(index_pointing_to_edge))->point();
	Vector3r	edge_vector(ep.x() - sp.x(), ep.y() - sp.y(), 0.0);
	Real		acos = -2.0;
	Real		minCos = 0.9999;


	edge_vector.normalize();
	acos = edge_vector.dot(boundary_vector);

	if (fabs(acos) >= minCos)
		is_bound = true;
	
	
	return is_bound;
}


/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Function generates generates a map of "eighbor_vs_adjacent_faces".
 * 
 * porecracksys	- pore system.
 * 
 * Function returns nothing.
 */
void heatPore::create_neighbor_vs_adjacent_edge_vertices(fluidflowsystem& porecracksys)
{
	pore				c0 = modPore.orignalPore;
	Face_handle_2D		face_c0 = c0.poreFace;
	Vertex_handle_2D	edge_vert_1;
	Vertex_handle_2D	edge_vert_2;
	Vertex_handle_2D	arch_edge_vert_1;
	Vertex_handle_2D	arch_edge_vert_2;
	
	for (int i = 0; i< (int)modPore.neighbors.size(); i++)
	{
		Face_handle_2D	face_c1;
		
		
		if (modPore.neighbors[i].second == pore::toPore_S2S) continue;
		
		
		
		if (modPore.neighbors[i].second == pore::toCell)
		{
			bool	found = false;
			
			face_c1 = porecracksys._spheresysList[gridStatus::newGrid].cellsList[modPore.neighbors[i].first].cellFace;
			
			for (int j = 0; j < 3; j++)
			{
				Face_handle_2D	neigh_face = face_c0->neighbor(j);
				
				if (neigh_face == face_c1)
				{
					edge_vert_1 = face_c0->vertex( face_c0->ccw(j) );
					edge_vert_2 = face_c0->vertex( face_c0->cw(j) );
					
					modPore.neighbor_vs_edge_vertices.insert(std::pair<int, std::pair<Vertex_handle_2D, Vertex_handle_2D>>(i, std::pair<Vertex_handle_2D, Vertex_handle_2D>(edge_vert_1, edge_vert_2)));
					found = true;
					break;
				}
			}
			
			
			if (!found)
			{
				// ERROR
				std::cerr << "\nCRITICAL ERROR:   In object heatPore, for declared to-cell connection, edge hasn't been found. Pore (" << c0.pNumber << ").\n";
				
				waitForKeyboard();
				exit(1);
			}
		}
		else if ( (modPore.neighbors[i].second == pore::toBoundary) || (modPore.neighbors[i].second == pore::toConservativeBoundary) )
		{
			if (c0.isOnEdge)
			{
				bool	is_boundary = false;
				bool	found = false;
				
				for (int j = 0; j < 3; j++)
				{
					is_boundary = isBoundary(c0, j);
					
					if (is_boundary)
					{
						edge_vert_1 = face_c0->vertex( face_c0->ccw(j) );
						edge_vert_2 = face_c0->vertex( face_c0->cw(j) );

						modPore.neighbor_vs_edge_vertices.insert(std::pair<int, std::pair<Vertex_handle_2D, Vertex_handle_2D>>(i, std::pair<Vertex_handle_2D, Vertex_handle_2D>(edge_vert_1, edge_vert_2)));
						found = true;
						break;
					}
				}
				
				if (!found)
				{
					// ERROR
					std::cerr << "\nCRITICAL ERROR:   In object heatPore, for declared to-boundary connection, boundary hasn't been found. Pore (" << c0.pNumber << ").\n";
					
					waitForKeyboard();
					exit(1);
				}
			}
			else
			{
				// ERROR
				std::cerr << "\nCRITICAL ERROR:   In object heatPore, for declared to-boundary connection, the current pore has no boundary!\n";
				
				waitForKeyboard();
				exit(1);
			}
		}
		else if (modPore.neighbors[i].second == pore::toPore)
		{
			bool	found = false;
			
			face_c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(modPore.neighbors[i].first).poreFace;
			
			for (int j = 0; j < 3; j++)
			{
				Face_handle_2D	neigh_face = face_c0->neighbor(j);
				
				if (neigh_face == face_c1)
				{
					edge_vert_1 = face_c0->vertex( face_c0->ccw(j) );
					edge_vert_2 = face_c0->vertex( face_c0->cw(j) );
					
					modPore.neighbor_vs_edge_vertices.insert(std::pair<int, std::pair<Vertex_handle_2D, Vertex_handle_2D>>(i, std::pair<Vertex_handle_2D, Vertex_handle_2D>(edge_vert_1, edge_vert_2)));
					found = true;
					break;
				}
			}
			
			
			if (!found)
			{
				// ERROR
				std::cerr << "\nCRITICAL ERROR:   In object heatPore, for declared to-pore connection, edge hasn't been found. Pore (" << c0.pNumber << ").\n";
				
				waitForKeyboard();
				exit(1);
			}
		}
		
		
		if (i == 0)
		{
			arch_edge_vert_1 = edge_vert_1;
			arch_edge_vert_2 = edge_vert_2;
		}
		else
		{
			if ( ( (arch_edge_vert_1 == edge_vert_1) && (arch_edge_vert_2 == edge_vert_2) ) ||
				( (arch_edge_vert_2 == edge_vert_1) && (arch_edge_vert_1 == edge_vert_2) ) )
			{
				// ERROR
				std::cerr << "\nCRITICAL ERROR:   In object heatPore, in function create_neighbor_vs_adjacent_edge_vertices, 2 edges have the same vertexes! Pore (" << c0.pNumber << ").\n";
				if (modPore.neighbors[i].second == pore::toPore)
					std::cerr << "                  Connection type is : pore-to-pore\n";
				else if (modPore.neighbors[i].second == pore::toCell)
					std::cerr << "                  Connection type is : pore-to-cell\n";
				else if (modPore.neighbors[i].second == pore::toBoundary)
					std::cerr << "                  Connection type is : pore-to-boundary\n";
				
				waitForKeyboard();
				exit(1);
			}
			else
			{
				arch_edge_vert_1 = edge_vert_1;
				arch_edge_vert_2 = edge_vert_2;
			}
		}
	}
}





/*
 * HOMOGENEOUS FLUID AND HEAT TRANSFER
 * Public function that creates pore modified by channels S2S.
 * 
 * newPore		- pore to modify,
 * porecracksys	- grid system.
 * 
 * Function returns error status.
 */
bool heatPore::modifyPore(pore newPore, fluidflowsystem& porecracksys)
{
	bool	err = false;
	
	
	// PREPARING DATA ***********************************
	modPore.orignalPore = newPore;
	modPore.neighbors = newPore.neighbors;
	
	modPore.areaNormalVectors.clear();
	modPore.vectors_dr.clear();
	modPore.neighbor_vs_edge_vertices.clear();
		
	modPore.neigbor_vs_polygon.clear();

	for (int i = 0; i < (int)modPore.neighbors.size(); i++)
		modPore.neigbor_vs_polygon.insert( std::pair<int, int>(i, -1) );
		
	modPore.porePolygon.clear();

	create_neighbor_vs_adjacent_edge_vertices(porecracksys);

	createBasicPolygon(porecracksys);
	// **************************************************

	
	
	// ADD S2S CHANNELS *********************************
	for (int i = 0; i < (int)modPore.neighbors.size(); i++)
	{
		if (modPore.neighbors[i].second == pore::toPore_S2S)
			add_S2Sedge_to_polygon(i, porecracksys);
	}
	// **************************************************
	
	

	// GENERATE AREA NORMAL VECTORS *********************
	generate_AreaNormalVectors();
	// **************************************************
	
	
	
	// GENERATE dr VECTORS ******************************
	generate_dr_Vectors();
	// **************************************************

	
	
//	std::cerr << "----------- DEBUG:  Modyfied pore [" << newPore.pNumber << "] :\n";
//	std::cerr << "                    List of neighbors :\n";
//	for (int i = 0; i < (int)modPore.neigbor_vs_polygon.size(); i++)
//	{
//		if (modPore.neighbors[i].second == pore::toPore)
//			std::cerr << "                         Neighbor is pore [" << modPore.neighbors[i].first << "],   Edge no. = " << modPore.neigbor_vs_polygon[i] << "\n";
//		else if (modPore.neighbors[i].second == pore::toCell)
//			std::cerr << "                         Neighbor is cell [" << modPore.neighbors[i].first << "],   Edge no. = " << modPore.neigbor_vs_polygon[i] << "\n";
//		else if (modPore.neighbors[i].second == pore::toPore_S2S)
//			std::cerr << "                         Neighbor is pore S2S [" << modPore.neighbors[i].first << "],   Edge no. = " << modPore.neigbor_vs_polygon[i] << "\n";
//		else if (modPore.neighbors[i].second == pore::toBoundary)
//			std::cerr << "                         Neighbor is boundary [" << modPore.neighbors[i].first << "],   Edge no. = " << modPore.neigbor_vs_polygon[i] << "\n";
//	}
//	std::cerr << "\n                    List of polygon edges :\n";
//	for (int i = 0; i < (int)modPore.porePolygon.size(); i++)
//		std::cerr << "                         Edge [" << i << "],   Source : " << modPore.porePolygon.edge(i).source() << ",   target : " << modPore.porePolygon.edge(i).target() << "\n";
//	std::cerr << "\n";

	
	return err;
}



} // end of namespace YADE
