/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/


#include <pkg/VPN_dem-cfd/engine/alphaShapeTools.hpp>


#include <string>
#include <utility>
#include <ios>

#include <lib/serialization/Serializable.hpp>
#include <fstream>
#include <iostream>

#include <boost/smart_ptr/shared_ptr.hpp>
#include <boost/tuple/tuple_comparison.hpp>
#include <boost/filesystem.hpp>
#include <boost/graph/named_function_params.hpp>

#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/engine/searchS2S.hpp>
#include <core/Scene.hpp>

#include <CGAL/intersections.h>
#include <CGAL/centroid.h>

#include <gmp.h>
#include <mpfr.h>
#include <thread>
#include <omp.h>



namespace yade { // Cannot have #include directive inside.


YADE_PLUGIN((alphaShapeTools));
CREATE_LOGGER(alphaShapeTools);

using namespace std;



alphaShapeTools::~alphaShapeTools()
{
}



void alphaShapeTools::searchFacesInsideSpheres(
						Alpha_shape_2& TT,
						Face_handle_2D search_face,
						Body::id_t sphereID,
						std::map<Body::id_t , std::vector<Point_2D> >& points_around_id,
						std::set<std::pair<Face_handle_2D, Body::id_t> >& ret,
						std::set<Face_handle_2D>& ret_faces
						)
{
	for (int search_i = 0 ; search_i < 3 ; search_i++)
	{
		Face_handle_2D neighbor_face = search_face->neighbor(search_i);
		K::Triangle_2	triangle_neigh(neighbor_face->vertex(0)->point(),neighbor_face->vertex(1)->point(),neighbor_face->vertex(2)->point());
		Point_2D		ctr_neigh = CGAL::centroid(triangle_neigh);

		
		if (ret_faces.find(neighbor_face) != ret_faces.end())			continue;
		if (TT.classify(neighbor_face, TT.get_alpha()) != TT.INTERIOR)	continue;
		
		if (CGAL::bounded_side_2(points_around_id[sphereID].begin() , points_around_id[sphereID].end() , ctr_neigh, K() ) == CGAL::ON_BOUNDED_SIDE)
		{
			// IS INSIDE !!!
			ret.insert(std::make_pair( neighbor_face , sphereID ));
			ret_faces.insert(neighbor_face);

			searchFacesInsideSpheres(TT, neighbor_face, sphereID, points_around_id, ret, ret_faces);
		}
	}
	
	return;
}



std::set<std::pair<Face_handle_2D, Body::id_t> > alphaShapeTools::findAllFacesInsideSpheres_alpha(
	  Alpha_shape_2& TT
	, std::map<Body::id_t , std::vector<Point_2D> >	& points_around_id
	, std::set<std::pair<Point_2D,Body::id_t> >		& centers_2d
	, int coresNumber
	, int chunkNo
)
{
	std::set<std::pair<Face_handle_2D, Body::id_t> >	ret;
	
	// PRIVATE
	Point_2D					p;
	Body::id_t					id = 0;
	std::set<Face_handle_2D>	faces_alread_visited;
	Vertex_handle_2D			vh;
	std::set<Face_handle_2D>	ret_faces;
	Face_circulator_2D			face_ci, face_end;
	Face_handle_2D				current_face;
	Face_handle_2D				neighbor_face;
	K::Triangle_2				triangle;
	Point_2D					ctr;
	int							curr_i = 0;
	
	
	for (std::set<std::pair<Point_2D,Body::id_t> >::iterator it=centers_2d.begin() ; it != centers_2d.end() ; it++ )
	{
		p = Point_2D(it->first.x(),it->first.y());
		id = it->second;
		vh = TT.nearest_vertex(p);
		

		if ( vh == NULL ) { std::cerr << "NULL Vertex_handle_2D !\n";exit(1); };

		face_ci = TT.incident_faces(vh);
		face_end = face_ci;
		
		faces_alread_visited.clear();
		ret_faces.clear();
		
		do
		{
			if (TT.classify(face_ci, TT.get_alpha()) != TT.INTERIOR) continue;
			
			ret.insert(std::make_pair(face_ci, id ));
			ret_faces.insert(face_ci);
			faces_alread_visited.insert(face_ci);
		} while ( ++face_ci != face_end );
		

		// All easiest triangles are inserted, now let's find the more difficult ones
		// jadę po tych odwiedzonych, ale sprawdzam ich sąsiadów

		
		// Przejazd po trójkątach będących sąsiadami trójkątów, które są w kulce id
		for (std::set<Face_handle_2D>::iterator visited_it = faces_alread_visited.begin() ; visited_it != faces_alread_visited.end() ; visited_it++ )
		{
			current_face = (*visited_it);
			

			for (curr_i = 0 ; curr_i < 3 ; curr_i++)
			{
				neighbor_face = current_face->neighbor(curr_i);

				if (ret_faces.find(neighbor_face) != ret_faces.end())			continue;
				if (TT.classify(neighbor_face, TT.get_alpha()) != TT.INTERIOR)	continue;

				
				triangle = K::Triangle_2(neighbor_face->vertex(0)->point(),neighbor_face->vertex(1)->point(),neighbor_face->vertex(2)->point());
				ctr = CGAL::centroid(triangle);
				
				if (CGAL::bounded_side_2(points_around_id[id].begin() , points_around_id[id].end() , ctr, K() ) == CGAL::ON_BOUNDED_SIDE)
				{
					// IS INSIDE !!!
					ret.insert(std::make_pair( neighbor_face , id ));
					ret_faces.insert(neighbor_face);

					searchFacesInsideSpheres(TT, neighbor_face, id, points_around_id, ret, ret_faces);
				}
			}
		}
	}
	
	
	return ret;
}



std::set<Point_2D> alphaShapeTools::improveMesh_alpha(
		Alpha_shape_2& TT,
		std::set<std::pair<Face_handle_2D, Body::id_t> >& fcsInsideSpheres2d,
		Real imprvSkewness
		)
{
	std::set<Point_2D>			ret_points;
	std::set<Face_handle_2D>	fcs_faces;
	
	
	for (std::set<std::pair<Face_handle_2D, Body::id_t> >::iterator it = fcsInsideSpheres2d.begin(); it != fcsInsideSpheres2d.end(); it++)
		fcs_faces.insert(it->first);
	
	
	for (Alpha_shape_2::Face_iterator it = TT.faces_begin(); it != TT.faces_end(); it++ )
	{
		Face_handle_2D face = it;

		
		if (TT.classify(face, TT.get_alpha()) != TT.INTERIOR) continue;		// this is face out of interior
		if (fcs_faces.find(face) != fcs_faces.end()) continue;				// this face is inside a sphere	
		
		

		Point_2D p1 = it->vertex(0)->point();
		Point_2D p2 = it->vertex(1)->point();
		Point_2D p3 = it->vertex(2)->point();
		Eigen::Vector3d vect12 = Eigen::Vector3d(p2.x() - p1.x(), p2.y() - p1.y(), 0.0);
		Eigen::Vector3d vect23 = Eigen::Vector3d(p3.x() - p2.x(), p3.y() - p2.y(), 0.0);
		Eigen::Vector3d vect31 = Eigen::Vector3d(p1.x() - p3.x(), p1.y() - p3.y(), 0.0);
		Real angle1 = 0.0;
		Real angle2 = 0.0;
		Real angle3 = 0.0;
		Real Qmax = 0.0;
		Real Qmin = 0.0;
		Real Qe = 60.0;
		Real skewness = 0.0;

		vect12.normalize();
		vect23.normalize();
		vect31.normalize();
		
		angle1 = (180/M_PI) * std::acos(vect12.dot(vect31*(-1)));
		angle2 = (180/M_PI) * std::acos(vect23.dot(vect12*(-1)));
		angle3 = (180/M_PI) * std::acos(vect31.dot(vect23*(-1)));
		
		Qmax = std::max(angle1, std::max(angle2, angle3));
		Qmin = std::min(angle1, std::min(angle2, angle3));
		
		skewness = std::max( (Qmax-Qe)/(180.0-Qe), (Qe-Qmin)/Qe);
		
		if (skewness > imprvSkewness)
		{
			K::Triangle_2 triangle(it->vertex(0)->point(),it->vertex(1)->point(),it->vertex(2)->point());
			Point_2D ctr = CGAL::centroid(triangle);
			
			ret_points.insert(ctr);
		}
	}
	
	
	return ret_points;
}




std::string alphaShapeTools::generateChecksum(Body::id_t sphere_1, Body::id_t sphere_2)
{
	return std::to_string(std::min(sphere_1, sphere_2)) + " " + std::to_string(std::max(sphere_1, sphere_2));
}


std::tuple<bool, Body::id_t, std::string, Face_handle_2D> alphaShapeTools::checkS2SconnectionViaNeighbours(
	Alpha_shape_2& mTT,
	Face_handle_2D current_face,
	Vertex_handle_2D testVertex,
	Body::id_t sphereID_1,
	std::multimap< std::string, Face_handle_2D >& registered_single_faces,
	std::map<Face_handle_2D, Body::id_t>& faces_in_spheres,
	bool test_one_neighbor)
{
	Body::id_t sphereID_2 = -1;
	std::string checksum = "";
	Face_handle_2D ins_face;
	
	
	
	// Objazd po krawędziach wokół trójkąta "bezposredni sąsiad" neighbour_face
	// Szukamy trójkąta, który leży w kulce (wtedy jest koniec szukania).
	for (int curr_i = 0; curr_i < 3; curr_i++)
	{
		// Szukamy sąsiedniego trójkąta, który nie leży w kulce
		Face_handle_2D neighbour_face = current_face->neighbor(curr_i);

		
		if ( faces_in_spheres.find(neighbour_face) == faces_in_spheres.end() )
		{
			// Rozważamy 2 tryby:
			//      - tylko jedna próba,
			//		- wiele prób, aż najdziemy trójkąt leżący w kulce.
			for (int neigh_i = 0; neigh_i < 3; neigh_i++)
			{
				Face_handle_2D neighbour_neighbour_face = neighbour_face->neighbor(neigh_i);
				std::map<Face_handle_2D, Body::id_t>::iterator itInSpheres = faces_in_spheres.find(neighbour_neighbour_face);
				
				if (current_face == neighbour_neighbour_face) continue;
				
				if (test_one_neighbor)
				{
					if ( itInSpheres != faces_in_spheres.end() )
					{
						// Znaleziono trójkąt neighbour_neighbour_face, który leży w kulce.
						// Trzeba sprawdzić czy jeden z wierzchołków krawędzi trójkąta, która styka się z kulką,
						// jest wspólny z wierzchołkiem testowym testVertex.
						if ( (neighbour_face->vertex(neighbour_face->cw(neigh_i)) == testVertex) || (neighbour_face->vertex(neighbour_face->ccw(neigh_i)) == testVertex) )
						{
							// PRAWDOPODOBNIE ZNALEZIONO WŁAŚCIWY TRÓJKĄT
							sphereID_2 = itInSpheres->second;
							checksum = generateChecksum(sphereID_1, sphereID_2);
							
							if (mTT.classify(neighbour_face, mTT.get_alpha()) == mTT.INTERIOR)
							{
								if ( ( (registered_single_faces.count(checksum) == 0) ||
									((registered_single_faces.count(checksum) == 1)
									&& (registered_single_faces.lower_bound(checksum)->second != current_face)
									&& (registered_single_faces.lower_bound(checksum)->second != neighbour_face)) ) && (sphereID_1 != sphereID_2) )
								{
									ins_face = neighbour_face;
									return std::tuple<bool, Body::id_t, std::string, Face_handle_2D>(true, sphereID_2, checksum, ins_face);
								}
							}
						}
					}
				}
				else
				{
					if ( itInSpheres != faces_in_spheres.end() )
					{
						// Znaleziono trójkąt neighbour_neighbour_face, który leży w kulce.
						// Trzeba sprawdzić czy jeden z wierzchołków krawędzi trójkąta, która styka się z kulką,
						// jest wspólny z wierzchołkiem testowym testVertex.
						if ( (neighbour_face->vertex(neighbour_face->cw(neigh_i)) == testVertex) || (neighbour_face->vertex(neighbour_face->ccw(neigh_i)) == testVertex) )
						{
							// PRAWDOPODOBNIE ZNALEZIONO WŁAŚCIWY TRÓJKĄT
							sphereID_2 = itInSpheres->second;
							checksum = generateChecksum(sphereID_1, sphereID_2);
							
							if (mTT.classify(neighbour_face, mTT.get_alpha()) == mTT.INTERIOR)
							{
								if ( ( (registered_single_faces.count(checksum) == 0) ||
									((registered_single_faces.count(checksum) == 1)
									&& (registered_single_faces.lower_bound(checksum)->second != current_face)
									&& (registered_single_faces.lower_bound(checksum)->second != neighbour_face)) ) && (sphereID_1 != sphereID_2) )
								{
									ins_face = neighbour_face;
									return std::tuple<bool, Body::id_t, std::string, Face_handle_2D>(true, sphereID_2, checksum, ins_face);
								}
							}
						}
					}
					else if ( itInSpheres == faces_in_spheres.end() )
					{
						// Znaleziono trójkąt neighbour_neighbour_face, który nie leży w kulce
						// Trzeba objechać krawędzie trójkąta neighbour_neighbour_face w poszukiwaniu trójkąta sąsiedniego
						// neighbour_neighbour_neighbour_face, który może mieć krawędź, której wierzchołek styka się
						// z wierzchołkiem testowym testVertex
						// Objazd po krawędziach wokół trójkąta "sąsiad" neighbour_neighbour_face
						for (int neigh_neigh_i = 0; neigh_neigh_i < 3; neigh_neigh_i++)
						{
							Face_handle_2D neighbour_neighbour_neighbour_face = neighbour_neighbour_face->neighbor(neigh_neigh_i);
							std::map<Face_handle_2D, Body::id_t>::iterator itr = faces_in_spheres.find(neighbour_neighbour_neighbour_face);

							if (neighbour_neighbour_neighbour_face == neighbour_neighbour_face) continue;

							if ( itr != faces_in_spheres.end() )
							{
								// Znaleziono trójkąt neighbour_neighbour_neighbour_face, który leży w kulce.
								// Trzeba sprawdzić czy jeden z wierzchołków krawędzi trójkąta, która styka się z kulką,
								// jest wspólny z wierzchołkiem testowym testVertex.
								if ( (neighbour_neighbour_face->vertex(neighbour_neighbour_face->cw(neigh_neigh_i)) == testVertex) ||
									(neighbour_neighbour_face->vertex(neighbour_neighbour_face->ccw(neigh_neigh_i)) == testVertex) )
								{
									// PRAWDOPODOBNIE ZNALEZIONO WŁAŚCIWY TRÓJKĄT
									sphereID_2 = itr->second;
									checksum = generateChecksum(sphereID_1, sphereID_2);
									
									if (mTT.classify(neighbour_neighbour_face, mTT.get_alpha()) == mTT.INTERIOR)
									{
										if ( ( (registered_single_faces.count(checksum) == 0) ||
											((registered_single_faces.count(checksum) == 1)
											&& (registered_single_faces.lower_bound(checksum)->second != current_face)
											&& (registered_single_faces.lower_bound(checksum)->second != neighbour_neighbour_face)) ) && (sphereID_1 != sphereID_2) )
										{
											ins_face = neighbour_neighbour_face;
											return std::tuple<bool, Body::id_t, std::string, Face_handle_2D>(true, sphereID_2, checksum, ins_face);
										}
									}
								}
							}
						}
					}
				}
			}
		}
	}

	
	ins_face = current_face;
	return std::tuple<bool, Body::id_t, std::string, Face_handle_2D>(false, -1, "", ins_face);
}


std::tuple<bool, Body::id_t, std::string, Face_handle_2D> alphaShapeTools::checkS2SconnectionOneEdgeTriangle(
	Alpha_shape_2& mTT,
	Face_handle_2D current_face,
	Vertex_handle_2D testVertex,
	Body::id_t sphereID_1,
	std::multimap< std::string, Face_handle_2D >& registered_single_faces,
	std::map<Face_handle_2D, Body::id_t>& faces_in_spheres)
{
	Body::id_t sphereID_2 = -1;
	std::string checksum = "";
	Face_handle_2D ins_face;
	

	
	Face_handle_2D nb_face = current_face->neighbor(current_face->ccw(current_face->index(testVertex)));
	std::map<Face_handle_2D, Body::id_t>::iterator itr_nb = faces_in_spheres.find(nb_face);
	
	//Trafił na ten sam face (curr_face)
	if (nb_face == current_face) return std::tuple<bool, Body::id_t, std::string, Face_handle_2D>(false, -1, "", ins_face);
	
	if ( itr_nb == faces_in_spheres.end() )
	{
		Face_handle_2D nb_nb_face = nb_face->neighbor(nb_face->ccw(nb_face->index(testVertex)));
		std::map<Face_handle_2D, Body::id_t>::iterator itr_nb_nb = faces_in_spheres.find(nb_nb_face);
		
		//Trafił na ten sam face (curr_face)
		if (nb_nb_face == current_face) return std::tuple<bool, Body::id_t, std::string, Face_handle_2D>(false, -1, "", ins_face);
		
		if ( itr_nb_nb != faces_in_spheres.end() )
		{
			// Znalazł trójkąt nb_nb_face w kulce. Koniec sprawdzania.
			sphereID_2 = itr_nb_nb->second;
			checksum = generateChecksum(sphereID_1, sphereID_2);
			
			if (mTT.classify(nb_face, mTT.get_alpha()) == mTT.INTERIOR)
			{
				if ( ( (registered_single_faces.count(checksum) == 0) ||
					((registered_single_faces.count(checksum) == 1)
					&& (registered_single_faces.find(checksum)->second != current_face)
					&& (registered_single_faces.lower_bound(checksum)->second != nb_face)) ) && (sphereID_1 != sphereID_2) )
				{
					ins_face = nb_face;
					return std::tuple<bool, Body::id_t, std::string, Face_handle_2D>(true, sphereID_2, checksum, ins_face);
				}
			}
		}
		else
		{
			// Trójkąt nb_nb_face nie leży w kulce. Sprawdzamy nastepny.
			Face_handle_2D nb_nb_nb_face = nb_nb_face->neighbor(nb_nb_face->ccw(nb_nb_face->index(testVertex)));
			std::map<Face_handle_2D, Body::id_t>::iterator itr_nb_nb_nb = faces_in_spheres.find(nb_nb_nb_face);
			
			if (nb_nb_nb_face == current_face) return std::tuple<bool, Body::id_t, std::string, Face_handle_2D>(false, -1, "", ins_face);
			
			if ( itr_nb_nb_nb != faces_in_spheres.end() )
			{
				// Znalazł trójkąt nb_nb_nb_face w kulce. Koniec sprawdzania.
				sphereID_2 = itr_nb_nb_nb->second;
				checksum = generateChecksum(sphereID_1, sphereID_2);
				
				if (mTT.classify(nb_nb_face, mTT.get_alpha()) == mTT.INTERIOR)
				{
					if ( ( (registered_single_faces.count(checksum) == 0) ||
						((registered_single_faces.count(checksum) == 1)
						&& (registered_single_faces.find(checksum)->second != current_face)
						&& (registered_single_faces.lower_bound(checksum)->second != nb_nb_face)) ) && (sphereID_1 != sphereID_2) )
					{
						ins_face = nb_nb_face;
						return std::tuple<bool, Body::id_t, std::string, Face_handle_2D>(true, sphereID_2, checksum, ins_face);
					}
				}
			}
			else
			{
				// Trójkąt nb_nb_nb_face nie leży w kulce. Sprawdzamy nastepny.
				Face_handle_2D nb_nb_nb_nb_face = nb_nb_nb_face->neighbor(nb_nb_nb_face->ccw(nb_nb_nb_face->index(testVertex)));
				std::map<Face_handle_2D, Body::id_t>::iterator itr_nb_nb_nb_nb = faces_in_spheres.find(nb_nb_nb_nb_face);
				
				if (nb_nb_nb_nb_face == current_face) return std::tuple<bool, Body::id_t, std::string, Face_handle_2D>(false, -1, "", ins_face);
				
				if ( itr_nb_nb_nb_nb != faces_in_spheres.end() )
				{
					// Znalazł trójkąt nb_nb_nb_nb_face w kulce. Koniec sprawdzania.
					sphereID_2 = itr_nb_nb_nb_nb->second;
					checksum = generateChecksum(sphereID_1, sphereID_2);
					
					if (mTT.classify(nb_nb_nb_face, mTT.get_alpha()) == mTT.INTERIOR)
					{
						if ( ( (registered_single_faces.count(checksum) == 0) ||
							((registered_single_faces.count(checksum) == 1)
							&& (registered_single_faces.find(checksum)->second != current_face)
							&& (registered_single_faces.lower_bound(checksum)->second != nb_nb_nb_face)) ) && (sphereID_1 != sphereID_2) )
						{
							ins_face = nb_nb_nb_face;
							return std::tuple<bool, Body::id_t, std::string, Face_handle_2D>(true, sphereID_2, checksum, ins_face);
						}
					}
				}
			}
		}
	}

	
	ins_face = current_face;
	return std::tuple<bool, Body::id_t, std::string, Face_handle_2D>(false, -1, "", ins_face);
}



std::pair<std::vector<std::set<Face_handle_2D> >,std::set<std::pair<int,int> > > alphaShapeTools::findAllPores_alpha(
	Alpha_shape_2& TT,
	std::set<std::pair<Face_handle_2D, Body::id_t> >& fcsInsideSpheres2d,
	std::vector< boost::tuple<int, int, Body::id_t, Body::id_t> >& channelsS2S,
	std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >& faces_in_contact_with_spheres,
	bool each_triangle_separate,
	std::ofstream& errFile)
{
	std::vector<std::set<Face_handle_2D> >	ret;
	std::set<Face_handle_2D>				faces_alread_visited;
	std::map<Face_handle_2D, Body::id_t>	faces_in_spheres;
	std::map<Face_handle_2D,int>			mapa_fejsa_do_numerka;
	std::set<std::pair<int,int> >			extra_channels;
	std::map<Face_handle_2D, int>			pores_IDs;
	

	faces_alread_visited.clear();
	ret.clear();
	pores_IDs.clear();
	faces_in_spheres.clear();

	
	for(std::set<std::pair<Face_handle_2D, Body::id_t> >::iterator it = fcsInsideSpheres2d.begin() ; it!=fcsInsideSpheres2d.end() ; it++ )
	{
		faces_alread_visited.insert(it->first);
		faces_in_spheres.insert( std::pair<Face_handle_2D, Body::id_t>(it->first, it->second) );
	}
	
	

	if (each_triangle_separate)
	{
		// teraz robię inaczej - nie szukam sąsiadów, tylko każdy trójkąt nie będący wewnątrz kulki będzie porem
		for (Triang_2D::Face_iterator it = TT.faces_begin(); it != TT.faces_end(); it++ )
		{
			if (TT.classify(it, TT.get_alpha()) != TT.INTERIOR) continue;
			if ( faces_alread_visited.find(it) != faces_alread_visited.end() ) continue; // skip faces inside spheres
			

			std::set<Face_handle_2D> current_pore;

			current_pore.insert(it);
			ret.push_back(current_pore);
			mapa_fejsa_do_numerka[it] = ret.size()-1;
		}
		
		// a teraz muszę wykryć wszystkie te kanały między trójkątami
		for (std::vector<std::set<Face_handle_2D> >::iterator itvec = ret.begin() ; itvec!=ret.end() ; itvec++)
		{
			for (std::set<Face_handle_2D>::iterator faceit = itvec->begin() ; faceit != itvec->end() ; faceit++) 
			{
				// mam face, muszę skanować jego sąsiadów:
				for (int neigh_i = 0 ; neigh_i < 3 ; neigh_i++)
				{   // check all neighbors of this face
					Face_handle_2D current_face = (*faceit)->neighbor(neigh_i);
					
					if (TT.classify(current_face, TT.get_alpha()) != TT.INTERIOR) continue;
					if ( faces_alread_visited.find(current_face) != faces_alread_visited.end() ) continue; // skip faces inside spheres
					

					int pore1 = mapa_fejsa_do_numerka[*faceit];
					int pore2 = mapa_fejsa_do_numerka[current_face];

					extra_channels.insert(std::make_pair(std::min(pore1,pore2),std::max(pore1,pore2)));
				}
			}
		}
	}
	else
	{
		std::multimap< std::string, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int> >			facesInContactWithSpheres;
		int																								poreNo = 0;
		std::multimap< std::string, Face_handle_2D >													registered_single_faces;
		std::vector<Body::id_t>																			spheresID;
		std::vector<int>																				vertexID;
		std::map<std::string, boost::tuple<int, int, Body::id_t, Body::id_t>>							checkChannelsS2S;

		
		checkChannelsS2S.clear();
		channelsS2S.clear();
		registered_single_faces.clear();


		// *****************************************************************************************************
		// Wyszukiwanie trójkątów nie leżących w kulkach i sprawdzenie czy trójkąt może łączyć się
		// poprzez kanał S2S
		// STEP I    !!!!!!!!
		poreNo = 0;
		
		for (Alpha_shape_2::Face_iterator it = TT.faces_begin(); it != TT.faces_end(); it++ )
		{
			std::set<Face_handle_2D>						current_pore;
			Face_handle_2D									current_face;
			Face_handle_2D									insert_face;
			std::string										checksum = "";		// unikalne ID dwóch kulek

			
			
			checksum = "";
			current_face = it;
			spheresID.clear();
			vertexID.clear();

			
			
			if (TT.classify(current_face, TT.get_alpha()) != TT.INTERIOR)			continue;	// to nie jest por
			if ( faces_in_spheres.find(current_face) != faces_in_spheres.end() )	continue;	// skip faces inside spheres
			

			
			
			current_pore.insert(current_face);
			pores_IDs.insert(std::pair<Face_handle_2D, int>(current_face, poreNo));


			// ************************************************************
			// Sprawdzanie sąsiadów ***************************************
			for (int curr_i = 0; curr_i < 3; curr_i++)
			{
				Face_handle_2D neighbour_face = current_face->neighbor(curr_i);
				Body::id_t sphereID = -1;


				if (TT.classify(neighbour_face, TT.get_alpha()) != TT.INTERIOR) continue;
				if ( faces_in_spheres.find(neighbour_face) == faces_in_spheres.end() ) continue;
				
				
				// SĄSIADEM JEST TRÓJKĄT LEŻĄCY W KULCE
					sphereID = (faces_in_spheres.find(neighbour_face))->second;

				//trójkąt, który jest porem pore_face i styka się z kulką sphereID
				faces_in_contact_with_spheres.insert(std::pair< Face_handle_2D, std::pair<Body::id_t, int> >(current_face, std::pair<Body::id_t, int>(sphereID, curr_i)));

				spheresID.push_back(sphereID);
				vertexID.push_back(curr_i);
				
				current_pore.insert(neighbour_face);
			}
			// ************************************************************

			ret.push_back(current_pore);



			// ************************************************************
			// Wyszukiwanie możliwych połączeń S2S ************************
			if (spheresID.size() == 2)
			{
				// To jest trójkąt, który może mieć co najmniej 1 sąsiada poprzez kanał S2S
				Body::id_t sphereID_1 = spheresID[0];
				Body::id_t sphereID_2 = spheresID[1];


				// Zakłada się, że trójkąt styka się dwoma bokami z 2 różnymi kulkami (sphereID_1 - sphereID_2).
				// Oznacza to, że może być to potencjalne połączenie tego trójkąta z innym poprzez kanał S2S.
				checksum = generateChecksum(sphereID_1, sphereID_2);

				if ( ( (registered_single_faces.count(checksum) == 0) ||
						((registered_single_faces.count(checksum) == 1) &&
						(registered_single_faces.lower_bound(checksum)->second != current_face)) ) && (sphereID_1 != sphereID_2) )
				{
					facesInContactWithSpheres.insert(std::pair<std::string, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>>
						(checksum, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>
						(current_face, std::min(sphereID_1, sphereID_2), std::max(sphereID_1, sphereID_2), poreNo)));

					registered_single_faces.insert(std::pair<std::string, Face_handle_2D>(checksum,current_face));
				}
			}
			else if (spheresID.size() == 3)
			{
				// To jest trójkąt, który może mieć 3 sąsiadów poprzez kanały S2S
				for (int i = 0; i < 3; i++)
				{
					int sNo_1 = -1;
					int sNo_2 = -1;

					if (i < 2)
					{
						sNo_1 = i;
						sNo_2 = i + 1;
					}
					else
					{
						sNo_1 = i;
						sNo_2 = 0;
					}

					checksum = generateChecksum(spheresID[sNo_1], spheresID[sNo_2]);

					if ( ( (registered_single_faces.count(checksum) == 0) ||
						((registered_single_faces.count(checksum) == 1) &&
						(registered_single_faces.lower_bound(checksum)->second != current_face)) ) && (spheresID[sNo_1] != spheresID[sNo_2]) )
					{
						facesInContactWithSpheres.insert(std::pair<std::string, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>>
							(checksum, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>
							(current_face, std::min(spheresID[sNo_1], spheresID[sNo_2]), std::max(spheresID[sNo_1], spheresID[sNo_2]), poreNo)));

						registered_single_faces.insert(std::pair<std::string, Face_handle_2D>(checksum,current_face));
					}
				}
			}
			// ************************************************************

			poreNo += 1;
		}
		// *****************************************************************************************************


		
		
		// *****************************************************************************************************
		// Wyszukiwanie trójkątów nie leżących w kulkach i sprawdzenie czy trójkąt może łączyć się
		// poprzez kanał S2S
		// STEP II    !!!!!!!!
		poreNo = 0;
		
		for (Alpha_shape_2::Face_iterator it = TT.faces_begin(); it != TT.faces_end(); it++)
		{
			Face_handle_2D									current_face;
			Face_handle_2D									insert_face;
			std::string										checksum = "";		// unikalne ID dwóch kulek


			if (TT.classify(it, TT.get_alpha()) != TT.INTERIOR)				continue;	// nie leży wewnątrz próbki
			if ( faces_in_spheres.find(it) != faces_in_spheres.end() )		continue;	// skip faces inside spheres

			checksum = "";
			current_face = it;
			spheresID.clear();
			vertexID.clear();



			// ************************************************************
			// Sprawdzanie sąsiadów ***************************************
			for (int curr_i = 0; curr_i < 3; curr_i++)
			{
				Face_handle_2D neighbour_face = current_face->neighbor(curr_i);

				if (TT.classify(neighbour_face, TT.get_alpha()) != TT.INTERIOR)					continue;	// to nie jest por
				if ( faces_in_spheres.find(neighbour_face) == faces_in_spheres.end() )			continue;	// skip faces inside spheres
				
				// SĄSIADEM JEST TRÓJKĄT LEŻĄCY W KULCE
				Body::id_t sphereID = (faces_in_spheres.find(neighbour_face))->second;
				
				spheresID.push_back(sphereID);
				vertexID.push_back(curr_i);
			}
			// ************************************************************



			// ************************************************************
			// Wyszukiwanie możliwych połączeń S2S ************************
			if (spheresID.size() == 1)
			{
				// To jest trójkąt, który styka się z jedną kulką (przez jeden bok),
				// ale trzeba sprawdzić czy nie styka się z trójkątem, który styka się z inną kulką też przez jeden bok,
				// a wierzchołek wspólny dwóch krawędzi leży na obwodzie kulki
				Vertex_handle_2D	testVertex_1 = current_face->vertex(current_face->ccw(vertexID[0]));
				Vertex_handle_2D	testVertex_2 = current_face->vertex(current_face->cw(vertexID[0]));
				bool				can_be_inserted = false;
				Body::id_t			sphereID_1 = spheresID[0];
				Body::id_t			sphereID_2 = -1;
				int					tempPoreNo = -1;

				

				// ***********************************************************************
				// SPRAWDZENIE PRZYPADKU SZCZEGÓLNEGO ************************************
				
				// Sprawdzanie pierwszego wierzchołka TESTVERTEX_1
				std::tie(can_be_inserted, sphereID_2, checksum, insert_face) = checkS2SconnectionViaNeighbours(TT, current_face, testVertex_1, sphereID_1, registered_single_faces, faces_in_spheres, false);

				if (can_be_inserted)
				{
					if (pores_IDs.find(insert_face) != pores_IDs.end())
					{
						tempPoreNo = pores_IDs.find(insert_face)->second;
						
						facesInContactWithSpheres.insert(std::pair<std::string, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>>
							(checksum, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>
							(insert_face, std::min(sphereID_1, sphereID_2), std::max(sphereID_1, sphereID_2), tempPoreNo)));

						registered_single_faces.insert(std::pair<std::string, Face_handle_2D>(checksum,insert_face));
					}
					else
					{
						can_be_inserted = false;
						errFile << "SUSPENDED CRITICAL ERROR: in function findAllPores_fast - case I (this is face in sphere)\n";
						errFile.flush();
					}
				}
				
				if (!can_be_inserted)
				{
					// Sprawdzanie pierwszego wierzchołka TESTVERTEX_2
					std::tie(can_be_inserted, sphereID_2, checksum, insert_face) = checkS2SconnectionViaNeighbours(TT, current_face, testVertex_2, sphereID_1, registered_single_faces, faces_in_spheres, false);

					if (can_be_inserted)
					{
						if (pores_IDs.find(insert_face) != pores_IDs.end())
						{
							tempPoreNo = pores_IDs.find(insert_face)->second;
							
							facesInContactWithSpheres.insert(std::pair<std::string, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>>
								(checksum, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>
								(insert_face, std::min(sphereID_1, sphereID_2), std::max(sphereID_1, sphereID_2), tempPoreNo)));

							registered_single_faces.insert(std::pair<std::string, Face_handle_2D>(checksum,insert_face));
						}
						else
						{
							can_be_inserted = false;
							errFile << "SUSPENDED CRITICAL ERROR: in function findAllPores_fast - case II (this is face in sphere)\n";
							errFile.flush();
						}
					}
				}
				// ***********************************************************************
				
				
				// ***********************************************************************
				// DODATKOWE SPRAWDZANIE WIERZCHOŁKÓW ************************************
				
				// Sprawdzanie pierwszego wierzchołka testVertex_1
				std::tie(can_be_inserted, sphereID_2, checksum, insert_face) = checkS2SconnectionViaNeighbours(TT, current_face, testVertex_1, sphereID_1, registered_single_faces, faces_in_spheres, false);

				if (can_be_inserted)
				{
					if (pores_IDs.find(insert_face) != pores_IDs.end())
					{
						tempPoreNo = pores_IDs.find(insert_face)->second;
						
						facesInContactWithSpheres.insert(std::pair<std::string, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>>
							(checksum, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>
							(insert_face, std::min(sphereID_1, sphereID_2), std::max(sphereID_1, sphereID_2), tempPoreNo)));

						registered_single_faces.insert(std::pair<std::string, Face_handle_2D>(checksum,insert_face));
					}
					else
					{
						can_be_inserted = false;
						errFile << "SUSPENDED CRITICAL ERROR: in function findAllPores_fast - case III (this is face in sphere)\n";
						errFile.flush();
					}
				}

				if (!can_be_inserted)
				{
					//Sprawdzanie drugiego wierzchołka testVertex_2
					std::tie(can_be_inserted, sphereID_2, checksum, insert_face) = checkS2SconnectionViaNeighbours(TT, current_face, testVertex_2, sphereID_1, registered_single_faces, faces_in_spheres, false);

					if (can_be_inserted)
					{
						if (pores_IDs.find(insert_face) != pores_IDs.end())
						{
							tempPoreNo = pores_IDs.find(insert_face)->second;
							
							facesInContactWithSpheres.insert(std::pair<std::string, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>>
								(checksum, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>
								(insert_face, std::min(sphereID_1, sphereID_2), std::max(sphereID_1, sphereID_2), tempPoreNo)));

							registered_single_faces.insert(std::pair<std::string, Face_handle_2D>(checksum,insert_face));
						}
						else
						{
							can_be_inserted = false;
							errFile << "SUSPENDED CRITICAL ERROR: in function findAllPores_fast - case IV (this is face in sphere)\n";
							errFile.flush();
						}
					}
				}
				// ***********************************************************************
			}
			else if (spheresID.size() == 2)
			{
				// To jest trójkąt, który może mieć co najmniej 1 sąsiada poprzez kanał S2S
				Vertex_handle_2D testVertex_1, testVertex_2;
				bool can_be_inserted = false;
				Body::id_t sphereID_3 = -1;
				Body::id_t test_sphereID_1 = -1;
				Body::id_t test_sphereID_2 = -1;
				int vertexNo = -1;
				int	tempPoreNo = -1;
				
				
				
				// Trzeba znaleźć wierzchołek trójkąta odpowiadającego sąsiadowi nie leżącemu w kulce
				for (int curr_i = 0; curr_i < 3; curr_i++)
				{
					if ( (curr_i != vertexID[0]) && (curr_i != vertexID[1]) )
					{
						vertexNo = curr_i;	
						break;
					}
				}
				
				testVertex_1 = current_face->vertex(current_face->ccw(vertexNo));
				testVertex_2 = current_face->vertex(current_face->cw(vertexNo));
				test_sphereID_1 = faces_in_spheres.find(current_face->neighbor(current_face->cw(vertexNo)))->second;
				test_sphereID_2 = faces_in_spheres.find(current_face->neighbor(current_face->ccw(vertexNo)))->second;
				
				
				
				
				// ***********************************************************************
				// Sprawdzenie przypadku szczególnego ************************************
				
				// Sprawdzanie pierwszego wierzchołka testVertex_1
				std::tie(can_be_inserted, sphereID_3, checksum, insert_face) = checkS2SconnectionOneEdgeTriangle(TT, current_face, testVertex_1, test_sphereID_1, registered_single_faces, faces_in_spheres);
				
				if (can_be_inserted)
				{
					if (pores_IDs.find(insert_face) != pores_IDs.end())
					{
						tempPoreNo = pores_IDs.find(insert_face)->second;
						
						facesInContactWithSpheres.insert(std::pair<std::string, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>>
							(checksum, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>
							(insert_face, std::min(test_sphereID_1, sphereID_3), std::max(test_sphereID_1, sphereID_3), tempPoreNo)));

						registered_single_faces.insert(std::pair<std::string, Face_handle_2D>(checksum,insert_face));
					}
					else
					{
						can_be_inserted = false;
						errFile << "SUSPENDED CRITICAL ERROR: in function findAllPores_fast - case V (this is face in sphere)\n";
						errFile.flush();
					}
				}
				
				if (!can_be_inserted)
				{
					// Sprawdzanie pierwszego wierzchołka testVertex_1
					std::tie(can_be_inserted, sphereID_3, checksum, insert_face) = checkS2SconnectionOneEdgeTriangle(TT, current_face, testVertex_2, test_sphereID_2, registered_single_faces, faces_in_spheres);

					if (can_be_inserted)
					{
						if (pores_IDs.find(insert_face) != pores_IDs.end())
						{
							tempPoreNo = pores_IDs.find(insert_face)->second;
							
							facesInContactWithSpheres.insert(std::pair<std::string, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>>
									(checksum, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>
									(insert_face, std::min(test_sphereID_2, sphereID_3), std::max(test_sphereID_2, sphereID_3), tempPoreNo)));

							registered_single_faces.insert(std::pair<std::string, Face_handle_2D>(checksum,insert_face));
						}
						else
						{
							can_be_inserted = false;
							errFile << "SUSPENDED CRITICAL ERROR: in function findAllPores_fast - case VI (this is face in sphere)\n";
							errFile.flush();
						}
					}
				}
				// ***********************************************************************
				
				

				// ***********************************************************************
				// DODATKOWE SPRAWDZANIE WIERZCHOŁKÓW ************************************
				if (!can_be_inserted)
				{
					// Sprawdzanie pierwszego wierzchołka
					std::tie(can_be_inserted, sphereID_3, checksum, insert_face) = checkS2SconnectionViaNeighbours(TT, current_face, testVertex_1, test_sphereID_1, registered_single_faces, faces_in_spheres, true);

					if (can_be_inserted)
					{
						if (pores_IDs.find(insert_face) != pores_IDs.end())
						{
							tempPoreNo = pores_IDs.find(insert_face)->second;
							
							facesInContactWithSpheres.insert(std::pair<std::string, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>>
								(checksum, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>
								(insert_face, std::min(test_sphereID_1, sphereID_3), std::max(test_sphereID_1, sphereID_3), tempPoreNo)));

							registered_single_faces.insert(std::pair<std::string, Face_handle_2D>(checksum,insert_face));
						}
						else
						{
							can_be_inserted = false;
							errFile << "SUSPENDED CRITICAL ERROR: in function findAllPores_fast - case VII (this is face in sphere)\n";
							errFile.flush();
						}
					}


					if (!can_be_inserted)
					{
						//Sprawdzanie drugiego wierzchołka
						std::tie(can_be_inserted, sphereID_3, checksum, insert_face) = checkS2SconnectionViaNeighbours(TT, current_face, testVertex_2, test_sphereID_2, registered_single_faces, faces_in_spheres, true);

						if (can_be_inserted)
						{
							if (pores_IDs.find(insert_face) != pores_IDs.end())
							{
								tempPoreNo = pores_IDs.find(insert_face)->second;
								
								facesInContactWithSpheres.insert(std::pair<std::string, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>>
									(checksum, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int>
									(insert_face, std::min(test_sphereID_2, sphereID_3), std::max(test_sphereID_2, sphereID_3), tempPoreNo)));

								registered_single_faces.insert(std::pair<std::string, Face_handle_2D>(checksum,insert_face));
							}
							else
							{
								can_be_inserted = false;
								errFile << "SUSPENDED CRITICAL ERROR: in function findAllPores_fast - case VIII (this is face in sphere)\n";
								errFile.flush();
							}
						}
					}
					// ***********************************************************************
				}
			}
			//************************************************************
			poreNo++;
		}
		// *****************************************************************************************************
		
		
		
		
		// ************************************************************
		// Dodanie sąsiadów stykających się poprzez kanał S2S *********
		if (facesInContactWithSpheres.size() > 0)
		{
			for (std::multimap< std::string, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int> >::iterator it = facesInContactWithSpheres.begin();
				it != facesInContactWithSpheres.end(); )
			{
				std::multimap< std::string, boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int> >::iterator curr_iter, next_iter, arch_iter;
				boost::tuple<Face_handle_2D, Body::id_t, Body::id_t, int> curr_tuple, next_tuple;
				std::string checksum_curr = "";
				std::string checksum_next = "";


				arch_iter = it;
				curr_iter = arch_iter;
				arch_iter++;
				next_iter = arch_iter;
				

				if (next_iter != facesInContactWithSpheres.end())
				{
					checksum_curr = curr_iter->first;
					checksum_next = next_iter->first;
					curr_tuple = curr_iter->second;
					next_tuple = next_iter->second;

					if (checksum_curr == checksum_next)
					{
						channelsS2S.push_back( boost::tuple<int, int, Body::id_t, Body::id_t>( std::min(boost::get<3>(curr_tuple), boost::get<3>(next_tuple)),
							std::max(boost::get<3>(curr_tuple), boost::get<3>(next_tuple)), std::min(boost::get<1>(curr_tuple), boost::get<2>(curr_tuple)), std::max(boost::get<1>(curr_tuple), boost::get<2>(curr_tuple)) ) );

						// Checking redundant channels definitions
						checkChannelsS2S.insert( std::pair<std::string, boost::tuple<int, int, Body::id_t, Body::id_t>>
							(checksum_curr, boost::tuple<int, int, Body::id_t, Body::id_t>( std::min(boost::get<3>(curr_tuple), boost::get<3>(next_tuple)),
							std::max(boost::get<3>(curr_tuple), boost::get<3>(next_tuple)), std::min(boost::get<1>(curr_tuple), boost::get<2>(curr_tuple)), std::max(boost::get<1>(curr_tuple), boost::get<2>(curr_tuple)) )));
						
						if (it != facesInContactWithSpheres.end())
							it++;
					}
				}
				

				if (it != facesInContactWithSpheres.end())
					it++;
			}
		}
		// ************************************************************
	}
	
	

	return std::make_pair(ret,extra_channels);
}


boost::tuple<std::vector<Real>, std::vector<Vector3r>,std::set<boost::tuple<Point_2D,int,Real, Point_2D,Point_2D,Point_2D,Face_handle_2D> > >
alphaShapeTools::calcPoreVolumesCenters_alpha(std::vector<std::set<Face_handle_2D> >& pors)
{
	std::vector<Real>     vols;  vols.resize(pors.size(),0);                 // fill it with zeros
	std::vector<Vector3r> cens;  cens.resize(pors.size(),Vector3r::Zero());
	std::set<boost::tuple<Point_2D,int,Real, Point_2D,Point_2D,Point_2D,Face_handle_2D> >  triangles_poreID_center_vol;

	
	for (size_t i = 0 ; i < pors.size() ; i++)
	{
		Vector3r centerSum(0,0,0);
		
		for (std::set<Face_handle_2D>::iterator it = pors[i].begin() ; it != pors[i].end() ; it++ )
		{
			Point_2D		p1((*it)->vertex(0)->point()), p2((*it)->vertex(1)->point()), p3((*it)->vertex(2)->point());
			K::Triangle_2	triangle(p1,p2,p3);
			Real			area = std::fabs(triangle.area());
			Point_2D		ctr = CGAL::centroid(triangle);
			// CGAL używa Point_2D, a yade uzywa Vector3r, więc konwertuję
			
			vols[i]       += area;
			centerSum.x() += ctr.x();
			centerSum.y() += ctr.y();
			triangles_poreID_center_vol.insert(boost::tuple<Point_2D,int,Real, Point_2D,Point_2D,Point_2D,Face_handle_2D>(ctr,i,area, p1,p2,p3, *it)/*%536870912*/ );
		}
		
		cens[i] = centerSum / ((Real)(pors[i].size()));
	}
	return boost::tuple<std::vector<Real>, std::vector<Vector3r>,std::set<boost::tuple<Point_2D,int,Real, Point_2D,Point_2D,Point_2D,Face_handle_2D> > >(vols,cens,triangles_poreID_center_vol);
};



boost::tuple<std::vector<Real>, std::vector<Vector3r>,std::set<boost::tuple<Point_2D,int,Real, Point_2D,Point_2D,Point_2D,Face_handle_2D> > >
alphaShapeTools::calcSphereVolumesCenters_alpha(std::vector<Face_handle_2D>& cellsInSpheres2d)
{
	std::vector<Real>																		vols;
	std::vector<Vector3r>																	cens;
	std::set<boost::tuple<Point_2D,int,Real, Point_2D,Point_2D,Point_2D,Face_handle_2D> >	triangles_cellID_center_vol;
	int																						cellNo = 0;
	
	vols.resize(cellsInSpheres2d.size(),0);
	cens.resize(cellsInSpheres2d.size(),Vector3r::Zero());
	
	for (std::vector<Face_handle_2D>::iterator it = cellsInSpheres2d.begin() ; it != cellsInSpheres2d.end() ; it++, cellNo++)
	{
		Face_handle_2D	face = *it;
		Vector3r		centerSum(0,0,0);
		Point_2D		p1(face->vertex(0)->point()), p2(face->vertex(1)->point()), p3(face->vertex(2)->point());
		K::Triangle_2	triangle(p1,p2,p3);
		Real			area = std::fabs(triangle.area());
		Point_2D		ctr = CGAL::centroid(triangle);


		vols[cellNo]	= area;
		
		centerSum.x()	= ctr.x();
		centerSum.y()	= ctr.y();
		centerSum.z()	= 0.0;
		
		triangles_cellID_center_vol.insert(boost::tuple<Point_2D,int,Real, Point_2D,Point_2D,Point_2D,Face_handle_2D>(ctr, cellNo, area, p1, p2, p3, face));
		
		cens[cellNo] = centerSum;
	}
	
	
	return boost::tuple<std::vector<Real>, std::vector<Vector3r>,std::set<boost::tuple<Point_2D,int,Real, Point_2D,Point_2D,Point_2D,Face_handle_2D> > >(vols, cens, triangles_cellID_center_vol);
};



std::map<Body::id_t,std::set<boost::tuple<Face_handle_2D,Face_handle_2D,int> > > alphaShapeTools::findAllSphereNeighbors_alpha(
	 Alpha_shape_2& TT
	,std::set<std::pair<Face_handle_2D, Body::id_t> >& fcsInsideSpheres2d
	,std::vector<std::set<Face_handle_2D> >& pors)
{
	std::map<Body::id_t,std::set<boost::tuple<Face_handle_2D,Face_handle_2D,int> > > ret_ID_FaceInside_FaceOutside_PoreId;

	
	for (size_t pore_id=0 ; pore_id<pors.size() ; pore_id++ )
	{
		for (std::set<Face_handle_2D>::iterator it = pors[pore_id].begin() ; it != pors[pore_id].end() ; it++)
		{
			Face_handle_2D outsideFace = (*it);
			
			for (int neigh_i = 0 ; neigh_i < 3 ; neigh_i++)
			{               // check all neighbors of this outside face
				Face_handle_2D currFace = outsideFace->neighbor(neigh_i);
				
				if (TT.classify(currFace, TT.get_alpha()) != TT.INTERIOR)	continue;             // skip outside faces
				
				std::set<std::pair<Face_handle_2D, Body::id_t> >
					::iterator found = fcsInsideSpheres2d.upper_bound(std::pair<Face_handle_2D, Body::id_t>(currFace,-1));
				
				if (found == fcsInsideSpheres2d.end()) {continue; };  // this face is not inside any sphere
				
				if (found->first == currFace)
				{
					// so now `found->first` is a triangle inside a sphere
					Face_handle_2D insideFace = found->first;
					Body::id_t     sphere_id         = found->second;
					
					ret_ID_FaceInside_FaceOutside_PoreId[sphere_id].insert(boost::make_tuple(insideFace,outsideFace,pore_id));
				}
			}
		}
	}

	return ret_ID_FaceInside_FaceOutside_PoreId;
};



std::map<int, short int> alphaShapeTools::findCircumferencePores_alpha(Alpha_shape_2& TT,std::vector<std::set<Face_handle_2D> >& pors)
{

	std::map<int,short int> ret;
	int por_id = 0;
	
	ret.clear();
	
	
	for (std::vector<std::set<Face_handle_2D> >::iterator por_it = pors.begin(); por_it != pors.end(); por_it++, por_id++)
	{
		Face_handle_2D face = *por_it->begin();
		
		for (short int i = 0; i < 3; i++)
		{
			Face_handle_2D neighbor_face = face->neighbor(i);
			
			if (TT.classify(neighbor_face, TT.get_alpha()) != TT.INTERIOR)
			{
				ret.insert(std::pair<int, short int>(por_id, i));
				break;
			}
		}
	}


	return ret;
}


std::map<int, short int> alphaShapeTools::findCircumferenceCells_alpha(Alpha_shape_2& TT, std::vector<Face_handle_2D>& facesInSpheres2d)
{

	std::map<int,short int> ret;
	int cell_id = 0;
	
	ret.clear();
	
	
	for (std::vector<Face_handle_2D>::iterator cell_it = facesInSpheres2d.begin(); cell_it != facesInSpheres2d.end(); cell_it++, cell_id++)
	{
		Face_handle_2D face = *cell_it;
		
		for (short int i = 0; i < 3; i++)
		{
			Face_handle_2D neighbor_face = face->neighbor(i);
			
			if (TT.classify(neighbor_face, TT.get_alpha()) != TT.INTERIOR)
			{
				ret.insert(std::pair<int, short int>(cell_id, i));
				break;
			}
		}
	}


	return ret;
}


std::vector< std::pair<int, cell::cType> > alphaShapeTools::findCellNeighbors(Face_handle_2D cellFace, Alpha_shape_2& TT, std::map<Face_handle_2D, int>& fast_cellsInSpheres2D, std::map<Face_handle_2D, int>& fast_pores)
{
	std::vector< std::pair<int, cell::cType> >	ret;

	
	ret.clear();

	for (int i_neigh = 0; i_neigh <  3; i_neigh++)
	{
		Face_handle_2D	neigh_Face = cellFace->neighbor(i_neigh);
		
		if (TT.classify(neigh_Face, TT.get_alpha()) != TT.INTERIOR)
			ret.push_back( std::pair<int, cell::cType>( -1, cell::toBoundary) );
		else if (fast_cellsInSpheres2D.find(neigh_Face) != fast_cellsInSpheres2D.end())
			ret.push_back( std::pair<int, cell::cType>( fast_cellsInSpheres2D.find(neigh_Face)->second, cell::toCell) );
		else if (fast_pores.find(neigh_Face) != fast_pores.end())
			ret.push_back( std::pair<int, cell::cType>( fast_pores.find(neigh_Face)->second, cell::toPore) );
	}
	
	return ret;
}



std::vector< std::pair<int, pore::connectType> > alphaShapeTools::findPoreNeighbors(Face_handle_2D poreFace, Alpha_shape_2& TT, std::map<Face_handle_2D, int>& fast_cellsInSpheres2D, std::map<Face_handle_2D, int>& fast_pores, bool isPressBC, bool isConservative)
{
	std::vector< std::pair<int, pore::connectType> >	ret;
	

	ret.clear();
	
	for (int i_neigh = 0; i_neigh <  3; i_neigh++)
	{
		Face_handle_2D	neigh_Face = poreFace->neighbor(i_neigh);
		
		if (TT.classify(neigh_Face, TT.get_alpha()) != TT.INTERIOR)
		{
			if (isPressBC && isConservative)
				ret.push_back( std::pair<int, pore::connectType>( -1, pore::toConservativeBoundary) );
			else
				ret.push_back( std::pair<int, pore::connectType>( -1, pore::toBoundary) );
		}
		else if (fast_cellsInSpheres2D.find(neigh_Face) != fast_cellsInSpheres2D.end())
			ret.push_back( std::pair<int, pore::connectType>( fast_cellsInSpheres2D.find(neigh_Face)->second, pore::toCell) );
		else if (fast_pores.find(neigh_Face) != fast_pores.end())
			ret.push_back( std::pair<int, pore::connectType>( fast_pores.find(neigh_Face)->second, pore::toPore) );
	}
	
	return ret;
}



// newCellId__oldCellIds_Vol[i] has a map[j-th old_pore]=volume_of j-th pore_in i-th new_pore 
std::vector< std::map<int, Real> >	alphaShapeTools::transform_Pores_From_OldGrid_to_NewGrid(
						Alpha_shape_2& newT
					  , Alpha_shape_2& oldT
					  , std::vector<std::set<Face_handle_2D> >& NEW_pores
					  , std::map<Face_handle_2D, int>& OLD_sortedPores
					  //    ↑ newId         ↑ oldId   ↑ vol from that oldId pore
					  , int coresNumber
					  , int chunkNo
			)
{
	// PARALLELIZATION : PRIVATE VARIABLES
	int										no_NEW_pores = 0.0;
	int										i = 0;
	int										j = 0;
	Face_handle_2D							NEW_pore;
	K::Triangle_2							new_triangle;
	Point_2D								ctr;
	Real									sumArea_OLD = 0.0;
	std::vector<Face_handle_2D>				faces_affected;
	std::vector<Point_2D>					points;
	std::map<int, Real>						relation_OLD_pores;
	Point_2D								checkPoint;
	Vertex_handle_2D						vh_nearest_vertex;
	Face_circulator_2D						pore_ci, pore_end;
	Face_handle_2D							affectedFace;
	Real									commonArea = 0.0;
	int										no_oldpore = 0;
	std::map<Face_handle_2D, int>::iterator	porit;
	std::vector<Point_2D>::iterator			it;
	std::vector<Face_handle_2D>::iterator	it_aff;

	
	// PARALLELIZATION : SHARED VARIABLES
	// ALL FUNCTION PARAMETERS
	std::vector< std::map<int, Real> >		ret;
	
	
	
	ret.clear();

	if (OLD_sortedPores.size() <= 0)
	{
		if (!isQuietMode)
			std::cerr << "\nINFO: Nothing to transform, returning ZEROS\n";
		
		return ret;
	}
	
	no_NEW_pores = (int)NEW_pores.size();
	ret.resize(no_NEW_pores);

	
	
#pragma omp parallel for schedule(dynamic,chunkNo) num_threads(coresNumber > 0 ? min(coresNumber, omp_get_max_threads()) : omp_get_max_threads()) \
								private(j, NEW_pore, new_triangle, ctr, sumArea_OLD, \
								faces_affected, points, relation_OLD_pores, checkPoint, \
								vh_nearest_vertex, pore_ci, pore_end, affectedFace, commonArea, no_oldpore, porit, it, it_aff) \
						shared(newT, oldT, NEW_pores, OLD_sortedPores, ret)
	
	for (i = 0; i < no_NEW_pores; i++)
	{	
		NEW_pore = *NEW_pores[i].begin();
		new_triangle = newT.triangle(NEW_pore);
		ctr = CGAL::centroid(new_triangle);
		sumArea_OLD = 0.0;
		
		
		
		// *****************************************************************************************************
		// GENEROWANIE ODCINKÓW, DLA KTÓRYCH BADANE BĘDZIE PRZECINANIE SIĘ Z TRÓJKĄTAMI (FACES) ZE STAREJ SIATKI
		points.clear();
		
		// Dodanie krawędzi trójkąta tworzącego NEW_pore (face)
		for (j = 0; j < 3; j++)
			points.push_back( NEW_pore->vertex(j)->point() );
		
		points.push_back( ctr );
		
		// Dodanie segmentów utworzonych przez środek ciężkości trójkąta i wierzchołki
		for (j = 0; j < 3; j++)
			points.push_back( Point_2D( (NEW_pore->vertex(j)->point().x() + ctr.x()) / 2.0, (NEW_pore->vertex(j)->point().y() + ctr.y()) / 2.0 ) );	
		
		// Dodanie segmentów utworzonych przez środek ciężkości trójkąta i środki krawędzi
//		for (int j = 0; j < 3; j++)
//		{
//			Point_2D edge_center_point( (newT.segment(NEW_pore, j).source().x() + newT.segment(NEW_pore, j).target().x()) / 2.0,
//										(newT.segment(NEW_pore, j).source().y() + newT.segment(NEW_pore, j).target().y()) / 2.0);
//			
//			segments.push_back( Segment_2D(ctr, edge_center_point) );
//		}
		// *****************************************************************************************************
		

		
		// *****************************************************************************************************
		// WYSZUKIWANIE PORÓW (FACES) W STAREJ SIATCE, KTÓRE PRZECINAJĄ SIE Z SEGMENTAMI
		faces_affected.clear();

		for (it = points.begin(); it != points.end(); it++)
		{
			checkPoint = *it;
			vh_nearest_vertex = oldT.nearest_vertex(checkPoint);

			
			if ( vh_nearest_vertex == NULL ) continue;

			pore_ci = oldT.incident_faces(vh_nearest_vertex);
			pore_end = pore_ci;  // scan all faces around nearest point in new mesh

			if (pore_ci == NULL) continue;
			
			// w CGALu wskazuję vertex i jadę po wszystkich trójkątach dookoła tego vertexu
			do
			{ 
				if (oldT.is_infinite(pore_ci)) continue;
				if (OLD_sortedPores.find(pore_ci) == OLD_sortedPores.end()) continue;

				faces_affected.push_back(pore_ci);
			} while( ++pore_ci != pore_end );
		}
		// *****************************************************************************************************
		

		
		// *****************************************************************************************************
		// TWORZENIE LISTY RELACJI POMIĘDZY NOWYM POREM A STARYMI PORAMI
		if (faces_affected.size() > 0)
		{
			sumArea_OLD = 0.0;
			relation_OLD_pores.clear();
		
			for (it_aff = faces_affected.begin(); it_aff != faces_affected.end(); it_aff++)
			{
				affectedFace = *it_aff;
				commonArea = 0.0;
				no_oldpore = -1;
				porit = OLD_sortedPores.find(affectedFace);
				
				
				if (porit != OLD_sortedPores.end())
					no_oldpore = porit->second;
				else
					continue;


				commonArea = getAreaOfCommonPart_of_two_triangles(newT, oldT, NEW_pore, affectedFace);

				if (commonArea > 0.0)
				{
					relation_OLD_pores.insert( std::pair<int, Real>( no_oldpore, commonArea) );
					sumArea_OLD += commonArea;
				}
			}
		}
		// *****************************************************************************************************

		
		ret[i] = relation_OLD_pores;
	}
	
	

	return ret;
}



Real alphaShapeTools::getAreaOfCommonPart_of_two_triangles(Alpha_shape_2& newTT, Alpha_shape_2& oldTT, Face_handle_2D newFace, Face_handle_2D oldFace)
{
	Real					ret = 0.0;
	K::Triangle_2			triangle_new = newTT.triangle(newFace);
	K::Triangle_2			triangle_old = oldTT.triangle(oldFace);
	bool					oldTr_intersect = false;
	bool					oldTr_is_inside = true;
	

	
	if (triangle_new.orientation() == CGAL::Orientation::CLOCKWISE)
		triangle_new = triangle_new.opposite();
	
	if (triangle_old.orientation() == CGAL::Orientation::CLOCKWISE)
		triangle_old = triangle_old.opposite();


	
	// Sprawdzenie czy trójkąty przecinają się
	oldTr_intersect = CGAL::do_intersect(triangle_new, triangle_old);
	
	
	// **************************************************************
	// Przypadki proste: cały stary por wewnątrz lub na zwewnątrz
	if (!oldTr_intersect)
	{
		// Jeżeli trójkąty nie przecinają się, to stary trójkąt leży poza nowym trójkątem
		ret = 0.0;
		return ret;
	}
	else
	{
		for (int i = 0; i < 3; i++)
		{
			Point_2D testPoint = triangle_old.vertex(i);

			if (triangle_new.has_on_unbounded_side(testPoint))
			{
				oldTr_is_inside = false;
				break;
			}
		}
		
		if (oldTr_is_inside)
		{
			ret = triangle_old.area();
			return ret;
		}
	}
	// **************************************************************
	

	
	// **************************************************************
	// Obliczenie pola części przecinającej się 2 trójkątów
	CGAL::cpp11::result_of<Kexact::Intersect_2(Kexact::Triangle_2, Kexact::Triangle_2)>::type intersect_Exact;
	IK_to_EK				to_exact;
	EK_to_IK				to_inexact;
	Kexact::Triangle_2		triangle_new_exact;
	Kexact::Triangle_2		triangle_old_exact;
		
		
	triangle_new_exact = to_exact(triangle_new);
	triangle_old_exact = to_exact(triangle_old);

	intersect_Exact = CGAL::intersection(triangle_new_exact, triangle_old_exact);

	if (intersect_Exact)
	{ 
		Kexact::Triangle_2*				triangle_intersect_Exact;
		std::vector<Kexact::Point_2>*	polygon__intersect_Exact;
		Real							overlap_area = 0;

		
		triangle_intersect_Exact   = boost::get< Kexact::Triangle_2           >(&*intersect_Exact);
		polygon__intersect_Exact   = boost::get< std::vector<Kexact::Point_2> >(&*intersect_Exact);

		if (bool(triangle_intersect_Exact))
		{
			K::Triangle_2 tri( to_inexact(*triangle_intersect_Exact) );

			overlap_area = std::fabs(tri.area());
		}
		else
		{
			if ( bool(polygon__intersect_Exact) )
			{
				std::vector<Point_2D>  polygon__intersect__inexact;

				polygon__intersect__inexact.clear();

				for (std::vector<Point_2D_Exact>::const_iterator it=polygon__intersect_Exact->begin() ; it!=polygon__intersect_Exact->end() ; it++)
					polygon__intersect__inexact.push_back(to_inexact(*it));

				
				Polygon_2D p(polygon__intersect__inexact.begin(), polygon__intersect__inexact.end());

				overlap_area = std::fabs(p.area());
			}
			else
				overlap_area = 0.0;
		}



		if (fabs(overlap_area) < floatPrec)
			ret = 0.0;
		else
			ret = fabs(overlap_area);
	}
	else
		ret = 0.0;
	// **************************************************************
	
	
	return ret;
}




// newPoreId__oldPoreIds_Vol[i] has a map[j-th old_pore]=volume_of j-th pore_in i-th new_pore
std::vector< std::map<int, Real> >	alphaShapeTools::transform_Cells_From_OldGrid_to_NewGrid(
										Alpha_shape_2& newT
									  , Alpha_shape_2& oldT
									  , std::vector<Face_handle_2D>& NEW_cells
									  , std::map<Face_handle_2D, int>& old_sortedCells
									  //   ↑ newId         ↑ oldId   ↑ vol from that oldId pore
									  , int coresNumber
									  , int chunkNo
		)
{
	std::vector< std::map<int, Real> >			ret;
	int											no_NEW_cells = 0.0;
	std::vector<Point_2D>						points;
	Face_handle_2D								NEW_cell;
	K::Triangle_2								new_triangle;
	Point_2D									ctr;
	Real										sumArea_OLD = 0.0;
	std::vector<Face_handle_2D>					cells_affected;
	std::map<int, Real>							relation_OLD_cells;
	Point_2D									checkPoint;
	Vertex_handle_2D							vh_nearest_vertex;
	Face_circulator_2D							cell_ci, cell_end;
	Face_handle_2D								affectedCell;
	Real										commonArea = 0.0;
	int											no_oldcell = 0;
	std::map<Face_handle_2D, int>::iterator		cellit;
	int											i = 0;
	int											j = 0;
	std::vector<Point_2D>::iterator				it;
	std::vector<Face_handle_2D>::iterator		it_aff;
	
	
	
	ret.clear();

	if (old_sortedCells.size() <= 0)
	{
		if (!isQuietMode)
			std::cerr << "\nINFO: Nothing to transform, returning ZEROS\n";
		
		return ret;
	}
	
	
	no_NEW_cells = NEW_cells.size();
	ret.resize(no_NEW_cells);
	
	
	
#pragma omp parallel for schedule(dynamic,chunkNo) num_threads(coresNumber > 0 ? min(coresNumber, omp_get_max_threads()) : omp_get_max_threads()) \
								private(j, NEW_cell, new_triangle, ctr, sumArea_OLD, \
								cells_affected, points, relation_OLD_cells, checkPoint, \
								vh_nearest_vertex, cell_ci, cell_end, affectedCell, commonArea, no_oldcell, cellit, it, it_aff) \
						shared(newT, oldT, NEW_cells, old_sortedCells, ret)

	
	for (i = 0; i < no_NEW_cells; i++)
	{
		NEW_cell = NEW_cells[i];
		new_triangle = newT.triangle(NEW_cell);
		ctr = CGAL::centroid(new_triangle);
		sumArea_OLD = 0.0;

		
		
		// *****************************************************************************************************
		// GENEROWANIE ODCINKÓW, DLA KTÓRYCH BADANE BĘDZIE PRZECINANIE SIĘ Z TRÓJKĄTAMI (FACES) ZE STAREJ SIATKI
		points.clear();

		// Dodanie krawędzi trójkąta tworzącego NEW_pore (face)
		for (j = 0; j < 3; j++)
			points.push_back( NEW_cell->vertex(j)->point() );

		points.push_back( ctr );

		// Dodanie segmentów utworzonych przez środek ciężkości trójkąta i wierzchołki
		for (j = 0; j < 3; j++)
			points.push_back( Point_2D( (NEW_cell->vertex(j)->point().x() + ctr.x()) / 2.0, (NEW_cell->vertex(j)->point().y() + ctr.y()) / 2.0 ) );
		// *****************************************************************************************************



		// *****************************************************************************************************
		// WYSZUKIWANIE CELLS (FACES) W STAREJ SIATCE, KTÓRE PRZECINAJĄ SIE Z SEGMENTAMI
		cells_affected.clear();

		for (it = points.begin(); it != points.end(); it++)
		{
			checkPoint = *it;
			vh_nearest_vertex = oldT.nearest_vertex(checkPoint);


			if ( vh_nearest_vertex == NULL )									continue;

			
			cell_ci = oldT.incident_faces(vh_nearest_vertex);
			cell_end = cell_ci;  // scan all faces around nearest point in new mesh

			
			if (cell_ci == NULL)												continue;


			// w CGALu wskazuję vertex i jadę po wszystkich trójkątach dookoła tego vertexu
			do
			{ 
				if (oldT.classify(cell_ci, oldT.get_alpha()) != oldT.INTERIOR)	continue;
				if (old_sortedCells.find(cell_ci) == old_sortedCells.end())		continue;

				cells_affected.push_back(cell_ci);
			} while( ++cell_ci != cell_end );
		}
		// *****************************************************************************************************



		// *****************************************************************************************************
		// TWORZENIE LISTY RELACJI POMIĘDZY NOWYM CELL A STARYMI CELLS
		sumArea_OLD = 0.0;
		relation_OLD_cells.clear();

		
		if (cells_affected.size() > 0)
		{
			for (it_aff = cells_affected.begin(); it_aff != cells_affected.end(); it_aff++)
			{
				affectedCell = *it_aff;
				commonArea = 0.0;
				no_oldcell = -1;
				cellit = old_sortedCells.find(affectedCell);


				if (cellit == old_sortedCells.end())							continue;
				
				
				no_oldcell = cellit->second;
				commonArea = getAreaOfCommonPart_of_two_triangles(newT, oldT, NEW_cell, affectedCell);

				if (commonArea > 0.0)
				{
					relation_OLD_cells.insert( std::pair<int, Real>( no_oldcell, commonArea) );
					sumArea_OLD += commonArea;
				}
			}
		}
		// *****************************************************************************************************


		ret[i] = relation_OLD_cells;
	}


	return ret;
}


} // end of namespace YADE
