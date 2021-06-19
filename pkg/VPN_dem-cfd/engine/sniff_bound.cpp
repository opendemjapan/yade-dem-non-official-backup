/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#include <pkg/VPN_dem-cfd/engine/sniff_bound.hpp>


namespace yade { // Cannot have #include directive inside.


YADE_PLUGIN((sniff_bound));
CREATE_LOGGER(sniff_bound);


using namespace std;

sniff_bound::~sniff_bound()
{
}


void sniff_bound::getDomain(Triang_2D& TT)
{
	Real	minX = 1e20;
	Real	maxX = -1e20;
	Real	minY = 1e20;
	Real	maxY = -1e20;
	
	
	// Obliczenie średniej powierzchni trójkąta i  dziedziny probki
	for (Triang_2D::Finite_faces_iterator it = TT.finite_faces_begin(); it != TT.finite_faces_end(); it++ )
	{
		minX = std::min( minX, it->vertex(0)->point().x() );
		maxX = std::max( maxX, it->vertex(0)->point().x() );
		minY = std::min( minY, it->vertex(0)->point().y() );
		maxY = std::max( maxY, it->vertex(0)->point().y() );
	}

	minPoint = Point_2D(minX, minY);
	maxPoint = Point_2D(maxX, maxY);
}


Vertex_handle_2D sniff_bound::getStartPoint(Triang_2D& TT)
{
	Vertex_handle_2D	ret;
	Real				minDist = 1e20;
	Real				dist = 0.0;
	
	for (Triang_2D::Finite_faces_iterator it = TT.finite_faces_begin(); it != TT.finite_faces_end(); it++ )
	{
		Face_handle_2D curr_face = it;

		for (int i = 0; i < 3; i++)
		{
			Point_2D curr_point = curr_face->vertex(i)->point();
			Vertex_handle_2D curr_vetex = curr_face->vertex(i);

			dist = sqrt(pow(minPoint.x() - curr_point.x(), 2.0) + pow(minPoint.y() - curr_point.y(), 2.0));
			if (minDist > dist)
			{
				minDist = dist;
				ret = curr_vetex;
			}
		}
	}

	
	return ret;
}



Body::id_t sniff_bound::getSphereID(Vertex_handle_2D checkVert, Triang_2D& TT)
{
	Body::id_t retBody = -1;
	Face_circulator_2D faceCirc = TT.incident_faces(checkVert), done(faceCirc);
	
	
	// Go through all incident faces
	do
	{
		Face_handle_2D face_in_sphere = faceCirc;

		if ( faces_in_spheres.find(face_in_sphere) != faces_in_spheres.end())
		{
			// Face is in sphere
			retBody = faces_in_spheres.find(face_in_sphere)->second;
			return retBody;
		}
		
	} while(++faceCirc != done);
	
	
	return retBody;
}



/*
 * Function check whether Vertex is inside sphere:
 * checkVert	- vertex handle.
 * 
 * Function returns true if vertex is in sphere (not on circumference), otherwise false.
*/
bool sniff_bound::isInSphere(Vertex_handle_2D checkVert, Triang_2D& TT)
{
	bool checkResult = true;
	Face_circulator_2D faceCirc = TT.incident_faces(checkVert), done(faceCirc);
	int no_faces_in_sphere = 0;
	
	
	do
	{
		Face_handle_2D curr_face = faceCirc;
		
		if (TT.is_infinite(curr_face))
		{
			checkResult = false;
			return checkResult;
		}
		
		if (faces_in_spheres.find(curr_face) == faces_in_spheres.end())
		{
			checkResult = false;
			return checkResult;
		}
		
		no_faces_in_sphere++;
		
	} while (++faceCirc != done);
	
	if (no_faces_in_sphere == 2)
		checkResult = false;
	
	return checkResult;
}


/*
 * Function searches next Vertex to proceed:
 * checkVert	- vertex handle.
 * 
 * Function returns true if vertex is to be proceeded, otherwise false.
*/
Vertex_handle_2D sniff_bound::nextVertex(std::set<Face_handle_2D> checkFaces, Vertex_handle_2D checkVert, Triang_2D& TT)
{
	Vertex_handle_2D ret = NULL;
	
	
	if (checkFaces.size() == 0)
		ret = NULL;
	else if (checkFaces.size() == 1)
	{
		Face_handle_2D curr_face = *(checkFaces.begin());
		int curr_i = curr_face->index(checkVert);
		
		ret = curr_face->vertex(curr_face->ccw(curr_i));
	}
	else if (checkFaces.size() > 1)
	{
		bool isThisSearchedFace = false;
		
		for (std::set<Face_handle_2D>::iterator it = checkFaces.begin(); it != checkFaces.end(); it++)
		{
			Face_handle_2D curr_face = *it;
			
			if (TT.is_infinite(curr_face)) continue;
			
			int					curr_i = curr_face->index(checkVert);
			Vertex_handle_2D	cw_vert = curr_face->vertex(curr_face->ccw(curr_i));
			Vertex_handle_2D	ccw_vert = curr_face->vertex(curr_face->cw(curr_i));
			Body::id_t			body_1 = getSphereID(checkVert, TT);
			Body::id_t			body_2 = getSphereID(ccw_vert, TT);
			Body::id_t			body_3 = getSphereID(cw_vert, TT);

			if (body_1 == body_3)
			{
				if (!isThisSearchedFace)
					ret = curr_face->vertex(curr_face->ccw(curr_i)); 
			}
			else
			{
				if (body_2 == body_3)
				{
					isThisSearchedFace = true;
					ret = curr_face->vertex(curr_face->ccw(curr_i));
				}
			}
		}
	}
	
	return ret;
}


/*
 * Function checks whether any Vertex of Face is equal to last registerred body no:
 * cFace	- face to check,
 * cVertex	- vertex not to check,
 * TT		- triangulation
 * 
 * Function returns true if any Vertex of Face is equal to last registerred body no, otherwise false.
*/
bool sniff_bound::isInPreviousSphere(Vertex_handle_2D cVertex, Triang_2D& TT)
{
	bool		retVal = false;
	Body::id_t	body = getSphereID(cVertex, TT);
	Vertex_handle_2D vert = boundary[0];
	Body::id_t first_body = getSphereID(vert, TT);

	
	if (checked_spheres.find(body) != checked_spheres.end())
	{
		if (check_first_body)
		{
			if (body != first_body)
				retVal = true;
		}
		else
			retVal = true;
	}
	
	
	return retVal;
}


bool sniff_bound::isLegalFace(Face_handle_2D check_face, Vertex_handle_2D check_vertex, Triang_2D& TT)
{
	bool retVal = false;
	
	if (TT.is_infinite(check_face))
	{
		retVal = false;
		return retVal;
	}
			
	int			curr_i = check_face->index(check_vertex);
	Body::id_t	body_1 = getSphereID(check_vertex, TT);
	Body::id_t	body_2 = getSphereID(check_face->vertex(check_face->ccw(curr_i)), TT);
	Body::id_t	body_3 = getSphereID(check_face->vertex(check_face->cw(curr_i)), TT);
	
	
	if (body_1 == body_3)
		retVal = true;
	else
	{
		if (body_2 == body_3)
		{
			if ( (!isInPreviousSphere(check_face->vertex(check_face->cw(curr_i)), TT)) && (!isInPreviousSphere(check_face->vertex(check_face->ccw(curr_i)), TT)) )
				retVal = true;
		}
	}
	
	
	return retVal;
}



Vertex_handle_2D sniff_bound::findNextVertex(Vertex_handle_2D currVert, Triang_2D& TT)
{
	Vertex_handle_2D			retVert = NULL;
	bool						go_around_sphere = true;
	std::set<Face_handle_2D>	faces_to_visit;


	// ****************************************************************************
	// Check whether boundary goes around 1 sphere
	Face_circulator_2D faceCirc_around = TT.incident_faces(currVert), done_around(faceCirc_around);
	int no_incident = 0;
	
	do
	{
		Face_handle_2D		curr_face = faceCirc_around;
		int					currVert_id = curr_face->index(currVert);
		Vertex_handle_2D	vertex_in_sphere = curr_face->vertex(curr_face->cw(currVert_id));
		Vertex_handle_2D	vertex_on_circum = curr_face->vertex(curr_face->ccw(currVert_id));

		if (TT.is_infinite(curr_face)) continue;
		
		no_incident++;
		
		if (faces_in_spheres.find(curr_face) != faces_in_spheres.end())
		{
			if (isInSphere(vertex_in_sphere, TT) && !isInSphere(vertex_on_circum, TT))
			{
				// Face is realy in sphere
				if (go_around_sphere)
					retVert = vertex_on_circum;
			}
		}
		else
		{
			if (isLegalFace(curr_face, currVert, TT))
			{
				go_around_sphere = false;
				faces_to_visit.insert(curr_face);
			}
		}
		
	} while (++faceCirc_around != done_around);

	// ****************************************************************************
	// Check whether boundary goes between 2 spheres
	if (!go_around_sphere)
	{
		retVert = NULL;

		retVert = nextVertex(faces_to_visit, currVert, TT);
		
		if (retVert != NULL)
		{
			if (no_segments_found >= 2)
			{
				if ( !check_first_body )
					check_first_body = true;
			}
			else
				no_segments_found++;
		}
	}
	// ****************************************************************************

	
	return retVert;
}


bool sniff_bound::findBoundary(Vertex_handle_2D nextPoint, int sniffNo, Triang_2D& TT)
{
	bool err = false;
	
	
	// If number of attempts has been exceeded
	sniffNo++;

	if (sniffNo > maxSniffNo) 
	{
		err = true;
		return err;
	}
	
	
	if (nextPoint != NULL)
	{
		boundary.push_back(nextPoint);
		checked_spheres.insert(getSphereID(nextPoint, TT));

		if ( (boundary.size() > 1) && (boundary[0] == boundary[boundary.size()-1]) )
		{
			// Found all boundary. Success !!
			err = false;
			return err;
		}
	}
	else
	{
		// Sniffing boundary failed !!
		err = true;
		return err;
	}
	
	
	// Boundary hasn't been found yet. Make next step.
	Vertex_handle_2D nextVert = findNextVertex(nextPoint, TT);
	
	if (nextVert != NULL)
	{
		checked_spheres.insert(getSphereID(nextVert, TT));
		err = findBoundary(nextVert, sniffNo, TT);
	}
	else
		err = true;
	
	
	return err;
}


std::tuple< std::vector<Point_2D>, std::vector<Vertex_handle_2D>, bool > sniff_bound::sniffBoundary(Triang_2D& T, std::set<std::pair<Face_handle_2D, Body::id_t> >& f_inside_spheres)
{
	bool							err = false;
	Vertex_handle_2D				startPoint;
	
	
	maxSniffNo = 50000;
	check_first_body = false;
	no_segments_found = 0;
	
	if (boundary.size() > 0) boundary.clear();
	if (faces_in_spheres.size() > 0) faces_in_spheres.clear();
	if (faces_outside_spheres.size() > 0) faces_outside_spheres.clear();
	if (checked_spheres.size() > 0) checked_spheres.clear();
	if (boundary_points.size() > 0) boundary_points.clear();
	

	
	// Prepare data about faces
	for(std::set<std::pair<Face_handle_2D, Body::id_t> >::iterator it = f_inside_spheres.begin() ; it!=f_inside_spheres.end() ; it++ )
		faces_in_spheres.insert( std::pair<Face_handle_2D, Body::id_t>(it->first, it->second) );
	
	for ( Triang_2D::Finite_faces_iterator it = T.finite_faces_begin(); it != T.finite_faces_end(); it++ )
	{
		Face_handle_2D curr_face = it;

		if ( faces_in_spheres.find(curr_face) == faces_in_spheres.end() )
			faces_outside_spheres.insert(curr_face);
	}

	
	// Computing domain
	getDomain(T);

	// Compute start point for sniffer
	startPoint = getStartPoint(T);

	err = findBoundary(startPoint, 0, T);
	
	if (boundary.size() == 0)
		err = true;

	if (!err)
	{
		for (std::vector<Vertex_handle_2D>::iterator it = boundary.begin(); it != boundary.end(); it++)
			boundary_points.push_back((*it)->point());
		
		std::cerr << "\nINFO: Cricumerence of specimen has been generated\n\n";
	}
	else
	{
		std::cerr << "\nWARNING: Can't determine cricumerence of specimen!!!\n";
		std::cerr <<   "         No of found segments = " << boundary.size() << "\n";
		std::cerr <<   "         No of outside faces  = " << faces_outside_spheres.size() << "\n\n";
	}
	
	return std::tuple< std::vector<Point_2D>, std::vector<Vertex_handle_2D>, bool >(boundary_points, boundary, err);
}


} // end of namespace YADE
