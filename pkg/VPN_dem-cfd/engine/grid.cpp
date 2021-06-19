/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#include <pkg/VPN_dem-cfd/engine/grid.hpp>

#include <string>
#include <utility>
#include <ios>

#include <lib/serialization/Serializable.hpp>
#include <core/Body.hpp>
#include <fstream>
#include <iostream>

#include <boost/smart_ptr/shared_ptr.hpp>


namespace yade { // Cannot have #include directive inside.

YADE_PLUGIN((grid));
CREATE_LOGGER(grid);

using namespace std;


grid::~grid()
{
}


bool grid::initVirtualPores()
{
	bool err = false;
	int poreID = 0;
	std::vector<Point_2D> vertices;
	Point_2D gravCenter;
	Real volume = 0.0;
	
	
	virtPores.clear();
	avgArea = 0.0;
	
	for (std::vector< std::set<Face_handle_2D> >::iterator itPores = pores_in_grid.begin(); itPores != pores_in_grid.end(); itPores++, poreID++)
	{
		virtPore currPore;
		
		vertices.clear();
		currPore.face = *itPores->begin();

		boost::tie(gravCenter, vertices, volume) = findVirtualPore(pores_in_grid, poreID);
		
		currPore.prevVertices = vertices;
		currPore.currVertices = vertices;
		currPore.prevVolume = volume;
		currPore.currVolume = volume;
		currPore.dVolume = 0.0;
		
		virtPores.insert(std::pair<Face_handle_2D, virtPore>(currPore.face, currPore));
		
		avgArea += volume;
	}
	
	avgArea = avgArea / virtPores.size();
	
	if (pores_in_grid.size() != virtPores.size())
	{
		std::cerr << "ERROR: Virtual pores generation failed.\n";
		return true;
	}
	
	return err;
}


bool grid::compDispSpheresGC()
{
	bool err = false;
	

	if (prev_sphereGC.size() != curr_sphereGC.size()) return true;
	
	disp_sphereGC.clear();
	
	for (std::map< Body::id_t, Point_2D >::iterator prev_it = prev_sphereGC.begin(); prev_it != prev_sphereGC.end(); prev_it++)
	{
		Point_2D sPoint;
		Point_2D ePoint;
		Vector3r disp;
		
		sPoint = prev_it->second;
		
		if (curr_sphereGC.find(prev_it->first) != curr_sphereGC.end())
			ePoint = curr_sphereGC.find(prev_it->first)->second;
		else
		{
			std::cerr << "ERROR: Can't find vertex in compDispSpheresGC() function.\n";
			return true;
		}
			
		disp = 	Vector3r(ePoint.x() - sPoint.x(), ePoint.y() - sPoint.y(), 0.0);
		disp_sphereGC.insert( std::pair<Body::id_t, Vector3r>(prev_it->first, disp) );
	}
	
	return err;
}



bool grid::updateVertexes()
{
	bool err = false;
	
	
	if (prev_vertex.size() != curr_vertex.size()) return true;

	
	for ( std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >::iterator faceIt = faces_in_contact_with_spheres.begin(); faceIt != faces_in_contact_with_spheres.end(); faceIt++)
	{
		Face_handle_2D		curr_face = faceIt->first;
		Body::id_t			curr_body = faceIt->second.first;
		int					curr_neigh_i = faceIt->second.second;
		Vertex_handle_2D	curr_vert_1, curr_vert_2;
		Point_2D			curr_point_1, curr_point_2;
		Real				old_x = 0.0;
		Real				new_x = 0.0;
		Real				disp_x = 0.0;
		Real				old_y = 0.0;
		Real				new_y = 0.0;
		Real				disp_y = 0.0;
		
		


		// New location of vertexes after spheres movement
		curr_vert_1 = curr_face->vertex(curr_face->ccw(curr_neigh_i));
		if (prev_vertex.find(curr_vert_1) == prev_vertex.end())
		{
			std::cerr << "ERROR: Can't find vertex 1 in updateVertexes() function.\n";
			std::cerr << "       x = " << curr_vert_1->point().x() << ",   y = " << curr_vert_1->point().y() << "\n";
			return true;
		}

		curr_vert_2 = curr_face->vertex(curr_face->cw(curr_neigh_i));
		if (prev_vertex.find(curr_vert_2) == prev_vertex.end())
		{
			std::cerr << "ERROR: Can't find vertex 2 in updateVertexes() function.\n";
			std::cerr << "       x = " << curr_vert_2->point().x() << ",   y = " << curr_vert_2->point().y() << "\n";
			return true;
		}


		// New location of vertexe 1 after spheres movement
		old_x = prev_vertex.find(curr_vert_1)->second.x();
		disp_x = disp_sphereGC.find(curr_body)->second[0];
		new_x = old_x + disp_x;

		old_y = prev_vertex.find(curr_vert_1)->second.y();
		disp_y = disp_sphereGC.find(curr_body)->second[1];
		new_y = old_y + disp_y;

		curr_point_1 = Point_2D(new_x, new_y);

		// New location of vertexe 2 after spheres movement
		old_x = prev_vertex.find(curr_vert_2)->second.x();
		disp_x = disp_sphereGC.find(curr_body)->second[0];
		new_x = old_x + disp_x;

		old_y = prev_vertex.find(curr_vert_2)->second.y();
		disp_y = disp_sphereGC.find(curr_body)->second[1];
		new_y = old_y + disp_y;

		curr_point_2 = Point_2D(new_x, new_y);


		// Update vertex 1 in curr_vertex map
		if (curr_vertex.find(curr_vert_1) != curr_vertex.end())
			curr_vertex[curr_vert_1] = curr_point_1;
		else
		{
			err = true;
			std::cerr << "ERROR: Can't find vertex in updateVertexes() function.\n";
			return err;
		}

		// Update vertex 2 in curr_vertex map
		if (curr_vertex.find(curr_vert_2) != curr_vertex.end())
			curr_vertex[curr_vert_2] = curr_point_2;
		else
		{
			err = true;
			std::cerr << "ERROR: Can't find vertex in updateVertexes() function.\n";
			return err;
		}
	}
	
	// Now, list of current (new) vertexes is updated
	return err;
}



bool grid::updatePores()
{
	bool err = false;
	Real standard_Timestep = 1e-7;
	Real max_dVol = -1e20;
	Real min_dVol = 1e20;
	int  por_no = 0;
	
	
	for (std::map<Face_handle_2D, virtPore>::iterator vpIt = virtPores.begin(); vpIt != virtPores.end(); vpIt++)
	{
		virtPore				currPore = vpIt->second;
		Face_handle_2D			currFace = vpIt->first;
		std::vector<Point_2D>	currVertPoints;
		K::Triangle_2			triangle;
		Real					dVol = 0.0;
		
		
		currVertPoints.clear();
		
		for (int i = 0; i < 3; i++)
		{
			Vertex_handle_2D	currVertex = currFace->vertex(i);
			Point_2D			currPoint;
			
			if (curr_vertex.find(currVertex) != curr_vertex.end())
				currPoint = curr_vertex.find(currVertex)->second;
			else
				currPoint = currVertex->point();
			
			currVertPoints.push_back(currPoint);
		}
		
		currPore.prevVertices = currPore.currVertices;
		currPore.currVertices = currVertPoints;

		triangle = K::Triangle_2(currPore.currVertices[0], currPore.currVertices[1], currPore.currVertices[2]);
		
		currPore.prevVolume = currPore.currVolume;
		dVol = triangle.area() - currPore.prevVolume;
		
		if ( fabs(dVol/currPore.prevVolume) < (updatePoreVolLimit * dTime / standard_Timestep) )
		{
			currPore.currVolume = triangle.area();
			currPore.dVolume = dVol;
			por_no++;
		}
		else
		{
			currPore.currVolume = currPore.prevVolume;
			currPore.dVolume = 0.0;
		}

		max_dVol = std::max(max_dVol, currPore.dVolume);
		min_dVol = std::min(min_dVol, currPore.dVolume);
		
		virtPores.at(currFace) = currPore;
	}
	
	std::cerr << "INFO: Number of pores affected by volume change = " << por_no << " -\n";
	std::cerr << "INFO:        Max. volume change of virtual pore = " << max_dVol << " m3\n";
	std::cerr << "INFO:        Min. volume change of virtual pore = " << min_dVol << " m3\n";
	
	return err;
}



Real grid::retrieveVolumeIncrease(Face_handle_2D curr_face)
{
	if (virtPores.find(curr_face) != virtPores.end())
		return virtPores.find(curr_face)->second.dVolume;
	
	
	return 0.0;
}



Real grid::retrieveNewVolume(Face_handle_2D curr_face)
{
	if (virtPores.find(curr_face) != virtPores.end())
		return virtPores.find(curr_face)->second.currVolume;


	return 0.0;
}


std::vector< Eigen::Vector3d > grid::retrieveNewVertexes(Face_handle_2D curr_face)
{
	std::vector< Eigen::Vector3d > ret;
	
	ret.clear();
	
	if (virtPores.find(curr_face) != virtPores.end())
	{
		std::vector<Point_2D> vetexes = virtPores.find(curr_face)->second.currVertices;
		
		for (std::vector<Point_2D>::iterator it = vetexes.begin(); it != vetexes.end(); it++)
		{
			Eigen::Vector3d newpoint(0.0, 0.0, 0.0);
			
			newpoint[0] = it->x();
			newpoint[1] = it->y();
			newpoint[2] = 0.0;
			
			ret.push_back(newpoint);
		}
		
		return ret;
	}
	
	
	
	return ret;
}



bool grid::initializeAfterRemeshing(std::map< Body::id_t, Point_2D >& spheresGC, std::map<Vertex_handle_2D, Point_2D>& cVertexes,
									std::vector< std::set<Face_handle_2D> >& p_in_grid,
									std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >& f_in_cont_with_spheres)
{
	bool err = false;
	

	if (p_in_grid.size() <= 0)
	{
		std::cerr << "ERROR: Number of pores in the grid is equal to zero.\n";
		return true;
	}
	if (f_in_cont_with_spheres.size() <= 0)
	{
		std::cerr << "ERROR: Number of faces in contact with spheres is equal to zero.\n";
		return true;
	}
	if (spheresGC.size() <= 0)
	{
		std::cerr << "ERROR: Number of spheres is equal to zero.\n";
		return true;
	}
	if (cVertexes.size() <= 0)
	{
		std::cerr << "ERROR: Number of vertices is equal to zero.\n";
		return true;
	}


	avgArea = 0.0;
	isInitialized = false;
	pores_in_grid = p_in_grid;
	faces_in_contact_with_spheres = f_in_cont_with_spheres;
	
	
	curr_sphereGC = spheresGC;
	prev_sphereGC = spheresGC;
	
	prev_vertex = cVertexes;
	curr_vertex = cVertexes;
	
	err = initVirtualPores();
	if (!err) isInitialized = true;
	
	return err;
}



bool grid::updateVolumeIncrease(std::map< Body::id_t, Point_2D >& sGC, Real updateVolLimit, Real dT)
{
	bool err = false;
	
	
	if (isInitialized)
	{
		if (sGC.size() <= 0) return true;

		updatePoreVolLimit = updateVolLimit;
		dTime = dT;
		
		prev_sphereGC = curr_sphereGC;
		curr_sphereGC = sGC;
		prev_vertex = curr_vertex;
		
		err = compDispSpheresGC();

		if (!err) err = updateVertexes();
		if (!err) err = updatePores();
	}
	else
		err = true;
	
	return err;
}



// Funkcja zwraca:
// środek cięzkości trójkąta
// wierzchołki trójkąta
// objetosc
boost::tuple< Point_2D, std::vector<Point_2D>, Real > grid::findVirtualPore(std::vector<std::set<Face_handle_2D> >& por, size_t pore_id)
{
	std::set<Face_handle_2D>& this_pore = por[pore_id];
	
	
	if (this_pore.size() != 1)
	{
		std::cerr << "FATAL ERROR: can't find virtual pore.\n\n";
		exit(1);
	}
	
	
	Face_handle_2D face = *(this_pore.begin());
	K::Triangle_2 triangle(face ->vertex(0)->point(), face ->vertex(1)->point(), face ->vertex(2)->point());
	Point_2D ctr = CGAL::centroid(triangle);
	std::vector<Point_2D> vertices;
	Real volume = triangle.area() * 1.0;
	
	
	for (int i = 0; i < 3; i++)
		vertices.push_back( face->vertex(i)->point() );
	
	
	return boost::make_tuple(ctr, vertices, volume);
}


} // end of namespace YADE
