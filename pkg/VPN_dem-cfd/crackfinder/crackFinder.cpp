/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */

/* 
 * File:   crackFinder.cpp
 * Author: mkrzacze
 * 
 * Created on May 11, 2021, 3:35 PM
 */

#include <pkg/VPN_dem-cfd/crackfinder/crackFinder.hpp>

#include <vector>
#include <utility>
#include <string>
#include <time.h>
#include <algorithm>                 // for std::for_each

#include <lib/base/Math.hpp>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/LU>
#include <Eigen/QR>
#include <Eigen/SVD>
#include <Eigen/Sparse>
#include <Eigen/SparseLU>
#include <Eigen/IterativeLinearSolvers>
#include <unsupported/Eigen/Polynomials>
#include <CGAL/intersections.h>

#include <iostream>
#include <fstream>
#include <stdio.h>
#include <omp.h>

#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>
#include <pkg/VPN_dem-cfd/cfd/errmess.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/fluidflowsystem.hpp>
#include <pkg/VPN_dem-cfd/heat/heatPore.hpp>

#include <boost/algorithm/string/case_conv.hpp>
#include <functional>
#include <boost/limits.hpp>
#include <boost/graph/named_function_params.hpp>
#include <boost/graph/breadth_first_search.hpp>
#include <boost/graph/relax.hpp>
#include <boost/pending/indirect_cmp.hpp>
#include <boost/graph/exception.hpp>
#include <boost/graph/overloading.hpp>
#include <boost/smart_ptr.hpp>
#include <boost/graph/detail/d_ary_heap.hpp>
#include <boost/graph/two_bit_color_map.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/property_map/vector_property_map.hpp>
#include <boost/type_traits.hpp>
#include <boost/concept/assert.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/dijkstra_shortest_paths_no_color_map.hpp>

#include <CGAL/centroid.h>



namespace yade { // Cannot have #include directive inside.


YADE_PLUGIN((crackFinder));
CREATE_LOGGER(crackFinder);

using namespace std;
using namespace Eigen;
using namespace boost;

#define PI 3.14159265358979323846






crackFinder::~crackFinder()
{
}




/******************************************************************************/
/******************************************************************************/
/* UTILITY FUNCTIONS **********************************************************/

/*
 * Function writes message to error file:
 * errStr	- string containing message to write.
 * 
 * Function returns nothing.
*/
void crackFinder::writeToErrorFile(char errStr[], std::ofstream& _errorFile)
{
	if (_errorFile.is_open()) _errorFile.close();
	
	_errorFile.open(writeFilePath + "VPN_cfd_error_log.txt", std::ofstream::app);
	_errorFile << "ERROR: " << errStr << "\n";
	
	_errorFile.close();
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes and a cosinus of angle between duct vetor and primary flow path vector:
 * cDuct		- duct to compute,
 * startPoreNo	- start pore number of duct.
 * 
 * Function returns cosinus of angle between duct vetor and primary flow path vector.
*/
Real crackFinder::getDuctAngle(poreconnects cDuct, int startPoreNo, const std::vector< Eigen::Vector3d >& firstIterFlowVect)
{
	Real ductAngle = 0.0;
	Eigen::Vector3d currVect;
	
	
	if (cDuct.chUPconnect == startPoreNo)
	{
		currVect[0] = cDuct.endPoint[0] - cDuct.startPoint[0];
		currVect[1] = cDuct.endPoint[1] - cDuct.startPoint[1];
		currVect[2] = cDuct.endPoint[2] - cDuct.startPoint[2];
	}
	else
	{
		currVect[0] = cDuct.startPoint[0] - cDuct.endPoint[0];
		currVect[1] = cDuct.startPoint[1] - cDuct.endPoint[1];
		currVect[2] = cDuct.startPoint[2] - cDuct.endPoint[2];
	}

	if (currVect.norm() == 0.0) return -1.0;
	
	currVect.normalize();
	ductAngle = firstIterFlowVect[0].dot(currVect);
	
	return ductAngle;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes intersetion point of 2 segments:
 * sPoint1 - start point of segment 1,
 * ePoint1 - end point of segment 1,
 * sPoint2 - start point of segment 2,
 * ePoint2 - end point of segment 2.
 * 
 * Function returns intersetion point.
*/
std::pair< bool, Eigen::Vector3d > crackFinder::getIntersecPoint_2_Segements(Eigen::Vector3d sPoint1, Eigen::Vector3d ePoint1, Eigen::Vector3d sPoint2, Eigen::Vector3d ePoint2)
{
	Point_2D																sPointSeg1(sPoint1[0], sPoint1[1]);
	Point_2D																ePointSeg1(ePoint1[0], ePoint1[1]);
	Segment_2D																seg1(sPointSeg1, ePointSeg1);
	Point_2D																sPointSeg2(sPoint2[0], sPoint2[1]);
	Point_2D																ePointSeg2(ePoint2[0], ePoint2[1]);
	Segment_2D																seg2(sPointSeg2, ePointSeg2);
	Eigen::Vector3d															intersecPoint(0,0,0);
	bool																	found = false;
	std::pair< bool, Eigen::Vector3d >										returnRes;
	CGAL::cpp11::result_of<K::Intersect_2(Segment_2D, Segment_2D)>::type	interPoint = intersection(seg1, seg2);


	if (interPoint)
	{
		const Segment_2D* s = boost::get<Segment_2D>(&*interPoint);
		
		if (s)
		{
			intersecPoint[0] = 0.0;
			intersecPoint[1] = 0.0;
			intersecPoint[2] = 0.0;
		}
		else
		{
			const Point_2D* p = boost::get<Point_2D >(&*interPoint);
			
			intersecPoint[0] = p->x();
			intersecPoint[1] = p->y();
			intersecPoint[2] = 0.0;

			found = true;
		}
	}
	else
	{
		intersecPoint[0] = 0.0;
		intersecPoint[1] = 0.0;
		intersecPoint[2] = 0.0;
	}
	

	returnRes = std::pair< bool, Eigen::Vector3d >(found, intersecPoint);
	
	return returnRes;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function searches for pore with BC on boundary:
 * searchPore - found pore if any.
 * 
 * Function returns true if found at least one BC pore on boundary, false - if not found.
*/
bool crackFinder::findBoundaryPores(fluidflowsystem& porecracksys,
									std::vector< Eigen::Vector3d >& firstIterStartPoint,
									std::vector<Vector3r> startPointsBC,
									std::vector<Vector3r> endPointsBC,
									std::vector<std::string> isMainFlowPath,
									std::vector< Eigen::Vector3d >& firstIterFlowVect)
{
	bool	foundPore = false;
	pore	currPore;
	int		noPores = 0;
	bool	foundAtLeastOneBCpore = false;
	int		noBC = 0;
	
	
	noPores = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	noBC = startPointsBC.size();

	for (int i = 0; i < noPores; i++ )
	{
		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);

		if ( ( (currPore.pBCtype == pore::pressureBC) || (currPore.pBCtype == pore::fluxBC) ) && currPore.isOnEdge)
		{
			for (int j = 0; j < noBC; j++)
			{
				if (boost::to_upper_copy(isMainFlowPath[j]) == "YES")
				{
					foundPore = findPrincipleFlowVector(j, currPore, firstIterStartPoint, startPointsBC, endPointsBC, firstIterFlowVect);

					if (foundPore)
					{
						porecracksys._poresysList[gridStatus::newGrid].setStartPore(i, true);

						if (!foundAtLeastOneBCpore)
							foundAtLeastOneBCpore = true;
					}
				}
			}
		}
	}

	return foundAtLeastOneBCpore;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function computes principle flow vector:
 * startPore - start pore on boundary.
 * 
 * Function returns true if found, false - if not found.
*/
bool crackFinder::findPrincipleFlowVector(int no_path, pore startPore, std::vector< Eigen::Vector3d >& firstIterStartPoint,
										std::vector<Vector3r> startPointsBC,
										std::vector<Vector3r> endPointsBC,
										std::vector< Eigen::Vector3d >& firstIterFlowVect)
{
	Eigen::Vector3d						firstStartPoint, firstFlowVector;
	std::pair< bool, Eigen::Vector3d >	intersecCheck;
	bool								found = false;
	Face_handle_2D						face = startPore.poreFace;
	K::Triangle_2						triangle( face->vertex(0)->point(), face->vertex(1)->point(), face->vertex(2)->point() );	
	Point_2D							testPoint;
	Point_2D							ctr = CGAL::centroid(triangle);
	Eigen::Vector3d						edgeLength;
	
	
	/* START POINT *********************************************** */
	intersecCheck = getIntersecPoint_2_Segements(startPore.sPointBoundEdge, startPore.ePointBoundEdge, startPointsBC[no_path], endPointsBC[no_path]);

	if (intersecCheck.first)
		found = true;


	if (found)
	{
		Eigen::Transform <Real , 3, Eigen::Affine >	t = Eigen::Transform <Real , 3, Eigen::Affine >::Identity ();
		Vector3r									segBound(startPore.sPointBoundEdge[0] - startPore.ePointBoundEdge[0], startPore.sPointBoundEdge[1] - startPore.ePointBoundEdge[1], 0.0);

		
		t.rotate( Eigen::AngleAxisd ( -M_PI/2.0 , Vector3r::UnitZ () ) );
		firstFlowVector = t * segBound;
		
		
		firstStartPoint = intersecCheck.second;
		
		edgeLength = Eigen::Vector3d( ctr.x() - firstStartPoint[0], ctr.y() - firstStartPoint[1], 0.0 );
		testPoint = Point_2D( firstStartPoint[0] + edgeLength[0]*0.005, firstStartPoint[1] + edgeLength[1]*0.005 );

		if (!triangle.has_on_bounded_side(testPoint))
			firstFlowVector = (-1.0) * firstFlowVector;
		
		
		// FIND GRAPH DIRECTION
		{
			Eigen::Vector3d		vert_UP(0.0, 1.0, 0.0);
			Eigen::Vector3d		vert_DOWN(0.0, -1.0, 0.0);
			Eigen::Vector3d		horiz_RIGHT(1.0, 0.0, 0.0);
			Eigen::Vector3d		horiz_LEFT(-1.0, 0.0, 0.0);
			Real				cos_dir[4];
			Real				maxCos = -1e20;
			int					pos = -1;
			
			
			cos_dir[0] = firstFlowVector.dot(vert_UP);
			cos_dir[1] = firstFlowVector.dot(vert_DOWN);
			cos_dir[2] = firstFlowVector.dot(horiz_RIGHT);
			cos_dir[3] = firstFlowVector.dot(horiz_LEFT);
			
			for (int i = 0; i < 4; i++)
			{
				if (cos_dir[i] > maxCos)
				{
					maxCos = cos_dir[i];
					pos = i;
				}
			}
			
			if (pos > -1)
			{
				switch (pos)
				{
					case 0:
						if (pathFinder_vertical_limits)
							graphDirection = graphDirectionType::vertical_UP;
						else
						{
							std::cerr << "ERROR: Wrong graph direction (is not vert_UP direction\n";
							if (writeMainPathTrackerToFile)
								debugPathFiner << "ERROR: Wrong graph direction (is not vert_UP direction\n";
							exit(1);
						}
						break;
					case 1:
						if (pathFinder_vertical_limits)
							graphDirection = graphDirectionType::vertical_DOWN;
						else
						{
							std::cerr << "ERROR: Wrong graph direction (is not vert_DOWN direction\n";
							if (writeMainPathTrackerToFile)
								debugPathFiner << "ERROR: Wrong graph direction (is not vert_DOWN direction\n";
							exit(1);
						}
						break;
					case 2:
						if (!pathFinder_vertical_limits)
							graphDirection = graphDirectionType::horizontal_RIGHT;
						else
						{
							std::cerr << "ERROR: Wrong graph direction (is not horiz_RIGHT direction\n";
							if (writeMainPathTrackerToFile)
								debugPathFiner << "ERROR: Wrong graph direction (is not horiz_RIGHT direction\n";
							exit(1);
						}
						break;
					case 3:
						if (!pathFinder_vertical_limits)
							graphDirection = graphDirectionType::horizontal_LEFT;
						else
						{
							std::cerr << "ERROR: Wrong graph direction (is not horiz_LEFT direction\n";
							if (writeMainPathTrackerToFile)
								debugPathFiner << "ERROR: Wrong graph direction (is not horiz_LEFT direction\n";
							exit(1);
						}
						break;
					default:
						graphDirection = graphDirectionType::vertical_UP;
						break;
				}
			}
			else
				graphDirection = graphDirectionType::vertical_UP;
		}
		
		
		firstFlowVector.normalize();
		firstIterStartPoint.push_back(firstStartPoint);
		firstIterFlowVect.push_back(firstFlowVector);
	}


	return found;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function determines start channel for PathFiner() function:
 * 
 * porecracksys			- pores system,
 * firstIterStartPoint	- first start point for path no. 0,
 * firstIterFlowVect	- first vector normal to boundary for path no. 0.
 * 
 * Function returns a pair of number of the start channel and start pore.
*/
std::pair< int, int > crackFinder::getStartChannel(fluidflowsystem& porecracksys, std::vector< Eigen::Vector3d >& firstIterStartPoint, const std::vector< Eigen::Vector3d >& firstIterFlowVect)
{
	std::pair< int, int >	ret = std::pair< int, int >(-1, -1);
	int						startChannelNo = -1;
	int						startPoreNo = -1;
	pore					currPore, startPore;
	poreconnects			currDuct;
	int						chNo = 0;
	Real					dist = 0.0;
	Real					minDist = 1e20;
	bool					foundNearest = false;
	bool					foundChannel = false;
	Real					maxAngleCos = -1e20;
	Real					angleCos = 0.0;
	int						poresNo = 0;
	Eigen::Vector3d			checkPoint(0.0, 0.0, 0.0);
	
	
	/* FIND HEALTHY  AND WITH BC START PORE, NEAREST TO FIRST START POINT */
	poresNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	checkPoint = firstIterStartPoint[0];
	
	for (int i = 0; i < poresNo; i++ )
	{
		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		
		if (currPore.isOnEdge)
		{
			if ((currPore.pBCtype == pore::fluxBC) || (currPore.pBCtype == pore::pressureBC))
			{
				dist = sqrt( pow( currPore.gravityCenter[0] - checkPoint[0], 2.0 ) +
							pow( currPore.gravityCenter[1] - checkPoint[1], 2.0 ));

				if (minDist > dist)
				{
					minDist = dist;
					startPore = currPore;
					startPoreNo = i;
					foundNearest = true;
				}
			}
		}
	}
		
		
	/* FIND START DUCT */
	if (foundNearest)
	{
		/* CURRENT PORE IS HEALTHY AND NEAREST TO START POINT */
		chNo = startPore.ductsList.size();
		
		if (chNo > 0)
		{
			for (int j = 0; j < chNo; j++)
			{
				currDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(startPore.ductsList[j]);
				
				if (currDuct.ductBetween2Spheres)														continue;

				/* COMPARE WITH PRINCIPLE FLOW DIRECTION ********* */
				angleCos = getDuctAngle(currDuct, startPore.pNumber, firstIterFlowVect);

				if (angleCos > maxAngleCos)
				{
					/* DUCT HAS BEEN FOUND. IT CAN BE NEXT MOVE */
					foundChannel = true;
					maxAngleCos = angleCos;
					startChannelNo = currDuct.chNumber;
				}
			}
		}
	}
	
	
	if (foundNearest && foundChannel)
		ret = std::pair< int, int >(startChannelNo, startPoreNo);
	

	return ret;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function generates the list of pores, which are in the assumed limits:
 * 
 * porecracksys		- pores system,
 * specimenMaxSize	- max size of the domain,
 * startPoint		- start point for analysis.
 * 
 * Function returns list of pores ID numbers.
*/
// new list pore no., pore no. in old list
std::set<int> crackFinder::generatePoresList(fluidflowsystem& porecracksys, Real specimenMaxSize, Eigen::Vector3d startPoint)
{
	// new list pore no., pore no. in old list
	std::set<int>		retList;
	
	
	retList.clear();
	
	for (int i = 0; i < porecracksys._poresysList[gridStatus::newGrid].getPoresNo(); i++)
	{
		pore		cPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		Point_2D	poreGC(cPore.gravityCenter[0], cPore.gravityCenter[1]);
		bool		channelExist = false;
		
		
		if (is_pore_inside_bounding_box(poreGC, specimenMaxSize, startPoint))
		{
			for (int j = 0; j < (int)cPore.ductsList.size(); j++)
			{
				poreconnects	cDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(cPore.ductsList[j]);

				if (cDuct.chUPconnect != i)
				{
					pore		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(cDuct.chUPconnect);
					
					poreGC = Point_2D(currPore.gravityCenter[0], currPore.gravityCenter[1]);
					
					if (is_pore_inside_bounding_box(poreGC, specimenMaxSize, startPoint))
					{
						channelExist = true;
						break;
					}
				}
				else if (cDuct.chDOWNconnect != i)
				{
					pore		currPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(cDuct.chDOWNconnect);
					
					poreGC = Point_2D(currPore.gravityCenter[0], currPore.gravityCenter[1]);
					
					if (is_pore_inside_bounding_box(poreGC, specimenMaxSize, startPoint))
					{
						channelExist = true;
						break;
					}
				}
			}
			
			if (channelExist)
				retList.insert(i);
		}
	}
	
	
	
	return retList;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function generates the list of pores, which are in the assumed limits:
 * 
 * porecracksys		- pores system,
 * specimenMaxSize	- max size of the domain,
 * startPoint		- start point for analysis,
 * poresList		- list of pores to be analyzed,
 * channelsList		- list of channels forming the tree.
 * 
 * Function returns list of pores ID numbers.
*/
// new list pore no., pore no. in old list
std::vector<int> crackFinder::generateGolePoresList(fluidflowsystem& porecracksys, Real specimenMaxSize, Eigen::Vector3d endPoint, std::set<int>& poresList, std::map<int, std::pair<int, int>>& channelsList)
{
	// new list pore no., pore no. in old list
	std::vector<int>		retList;
	Real					bx_min = 0.0;
	Real					bx_max = 0.0;
	Real					by_min = 0.0;
	Real					by_max = 0.0;
	
	
	retList.clear();
	
	for (std::set<int>::iterator it = poresList.begin(); it != poresList.end(); it ++)
	{
		pore		cPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(*it);
		Point_2D	poreGC(cPore.gravityCenter[0], cPore.gravityCenter[1]);
		bool		channelExist = false;
		
		
		if (cPore.isOnEdge)
		{
			for (int j = 0; j < (int)cPore.ductsList.size(); j++)
			{
				poreconnects	cDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(cPore.ductsList[j]);

				if (channelsList.find(cDuct.chNumber) != channelsList.end())
				{
					channelExist = true;
					break;
				}
			}


			if (channelExist)
			{
				switch (graphDirection)
				{
					case graphDirectionType::vertical_UP:
						if ( poreGC.y() > (endPoint.y() - specimenMaxSize*0.05) )
						{
							bx_min = endPoint.x() - specimenMaxSize * pathFinder_circle_coeff;
							bx_max = endPoint.x() + specimenMaxSize * pathFinder_circle_coeff;


							if ((poreGC.x() >= bx_min) && (poreGC.x() <= bx_max))
								retList.push_back(*it);
						}

						break;
					case graphDirectionType::vertical_DOWN:
						if ( poreGC.y() < (endPoint.y() + specimenMaxSize*0.05) )
						{
							bx_min = endPoint.x() - specimenMaxSize * pathFinder_circle_coeff;
							bx_max = endPoint.x() + specimenMaxSize * pathFinder_circle_coeff;


							if ((poreGC.x() >= bx_min) && (poreGC.x() <= bx_max))
								retList.push_back(*it);
						}

						break;
					case graphDirectionType::horizontal_RIGHT:
						if ( poreGC.x() > (endPoint.x() - specimenMaxSize*0.05) )
						{
							by_min = endPoint.y() - specimenMaxSize * pathFinder_circle_coeff;
							by_max = endPoint.y() + specimenMaxSize * pathFinder_circle_coeff;


							if ((poreGC.y() >= by_min) && (poreGC.y() <= by_max))
								retList.push_back(*it);
						}

						break;
					case graphDirectionType::horizontal_LEFT:
						if ( poreGC.x() < (endPoint.x() + specimenMaxSize*0.05) )
						{
							by_min = endPoint.y() - specimenMaxSize * pathFinder_circle_coeff;
							by_max = endPoint.y() + specimenMaxSize * pathFinder_circle_coeff;


							if ((poreGC.y() >= by_min) && (poreGC.y() <= by_max))
								retList.push_back(*it);
						}

						break;
				}
			}
		}
	}
	
	
	
	return retList;
}



Eigen::Vector3d crackFinder::getEndPoint(fluidflowsystem& porecracksys, Eigen::Vector3d startPoint, std::set<int>& poresList, Real specimenMaxSize)
{
	Eigen::Vector3d		ret(0.0, 0.0, 0.0);
	Point_2D			sp(startPoint[0], startPoint[1]);
	Point_2D			ep;
	Segment_2D			testSeg;
	
	
	switch (graphDirection)
	{
		case graphDirectionType::horizontal_RIGHT:
			ep = Point_2D(startPoint[0]+specimenMaxSize, startPoint[1]);
			break;
		case graphDirectionType::horizontal_LEFT:
			ep = Point_2D(startPoint[0]-specimenMaxSize, startPoint[1]);
			break;
		case graphDirectionType::vertical_UP:
			ep = Point_2D(startPoint[0], startPoint[1]+specimenMaxSize);
			break;
		case graphDirectionType::vertical_DOWN:
			ep = Point_2D(startPoint[0], startPoint[1]-specimenMaxSize);
			break;
	}
	
	testSeg = Segment_2D(sp, ep);
	
	
	for (std::set<int>::iterator it = poresList.begin(); it != poresList.end(); it ++)
	{
		pore			cPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(*it);
		
		if (cPore.isOnEdge)
		{
			Polygon_2D		triangle;
			bool			found = false;

			triangle.push_back(Point_2D(cPore.vertexes[0][0], cPore.vertexes[0][1]));
			triangle.push_back(Point_2D(cPore.vertexes[1][0], cPore.vertexes[1][1]));
			triangle.push_back(Point_2D(cPore.vertexes[2][0], cPore.vertexes[2][1]));


			/* Check which edge is crossed by channel */
			for (int i = 0; i < 3; i++)
			{
				if (CGAL::do_intersect(triangle.edge(i), testSeg))
				{
					Real	dist = sqrt( pow((cPore.gravityCenter[0] - startPoint[0]), 2.0) + pow((cPore.gravityCenter[1] - startPoint[1]), 2.0) );
					
					
					if (dist > (specimenMaxSize*0.05))
					{
						ret = cPore.gravityCenter;
						found = true;
						break;
					}
				}
			}
			
			if (found)
				break;
		}
	}
	
	return ret;
}



/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function generates the list of source pores, which are in the sourece limits:
 * 
 * porecracksys		- pores system,
 * specimenMaxSize	- max size of the domain,
 * startPoint		- start point for analysis,
 * poresList		- list of pores to be analyzed,
 * channelsList		- list of channels forming the tree.
 * 
 * Function returns list of source pores ID numbers.
*/
// new list pore no., pore no. in old list
std::vector<int> crackFinder::generateSourcePoresList(fluidflowsystem& porecracksys, Real specimenMaxSize, Eigen::Vector3d startPoint, std::set<int>& poresList, std::map<int, std::pair<int, int>>& channelsList)
{
	// new list pore no., pore no. in old list
	std::vector<int>		retList;
	Real					bx_min = 0.0;
	Real					bx_max = 0.0;
	Real					by_min = 0.0;
	Real					by_max = 0.0;
	
	
	retList.clear();
	
	if ( (pathFinder_bottom_circle_coeff > 0.0) && (pathFinder_bottom_circle_coeff < pathFinder_circle_coeff) )
	{
		for (std::set<int>::iterator it = poresList.begin(); it != poresList.end(); it ++)
		{
			pore		cPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(*it);
			Point_2D	poreGC(cPore.gravityCenter[0], cPore.gravityCenter[1]);
			bool		channelExist = false;
		
		
			if (cPore.isOnEdge)
			{
				for (int j = 0; j < (int)cPore.ductsList.size(); j++)
				{
					poreconnects	cDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(cPore.ductsList[j]);

					if ( (channelsList.find(cDuct.chNumber) != channelsList.end()) && !cDuct.ductBetween2Spheres )
					{
						channelExist = true;
						break;
					}
				}


				if (channelExist)
				{
					switch (graphDirection)
					{
						case graphDirectionType::vertical_UP:
							if ( poreGC.y() < (startPoint.y() + specimenMaxSize*0.05) )
							{
								bx_min = startPoint.x() - specimenMaxSize * pathFinder_bottom_circle_coeff;
								bx_max = startPoint.x() + specimenMaxSize * pathFinder_bottom_circle_coeff;


								if ((poreGC.x() >= bx_min) && (poreGC.x() <= bx_max))
									retList.push_back(*it);
							}
							
							break;
						case graphDirectionType::vertical_DOWN:
							if ( poreGC.y() > (startPoint.y() - specimenMaxSize*0.05) )
							{
								bx_min = startPoint.x() - specimenMaxSize * pathFinder_bottom_circle_coeff;
								bx_max = startPoint.x() + specimenMaxSize * pathFinder_bottom_circle_coeff;


								if ((poreGC.x() >= bx_min) && (poreGC.x() <= bx_max))
									retList.push_back(*it);
							}
							
							break;
						case graphDirectionType::horizontal_RIGHT:
							if ( poreGC.x() < (startPoint.x() + specimenMaxSize*0.05) )
							{
								by_min = startPoint.y() - specimenMaxSize * pathFinder_bottom_circle_coeff;
								by_max = startPoint.y() + specimenMaxSize * pathFinder_bottom_circle_coeff;


								if ((poreGC.y() >= by_min) && (poreGC.y() <= by_max))
									retList.push_back(*it);
							}
							
							break;
						case graphDirectionType::horizontal_LEFT:
							if ( poreGC.x() > (startPoint.x() - specimenMaxSize*0.05) )
							{
								by_min = startPoint.y() - specimenMaxSize * pathFinder_bottom_circle_coeff;
								by_max = startPoint.y() + specimenMaxSize * pathFinder_bottom_circle_coeff;


								if ((poreGC.y() >= by_min) && (poreGC.y() <= by_max))
									retList.push_back(*it);
							}
							
							break;
					}
				}
			}
		}
	}
	
	
	
	return retList;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function generates the list of channels, which are in the assumed limits:
 * 
 * porecracksys		- pores system,
 * poresList		- list of pores to be analyzed,
 * specimenMaxSize	- max size of the domain,
 * startPoint		- start point for analysis,
 * 
 * Function returns list of channels ID numbers.
*/
//  <old duct no. <start pore. no., end pore no.>>
std::map<int, std::pair<int, int>> crackFinder::generateChannelsList(fluidflowsystem& porecracksys, std::set<int>& poresList, Real specimenMaxSize, Eigen::Vector3d startPoint)
{
	//   <duct no. <start pore. no., end pore no.>>
	std::map<int, std::pair<int, int>>		retList;
	
	
	retList.clear();
	
	//          pore no.
	for (std::set<int>::iterator it = poresList.begin(); it != poresList.end(); it++)
	{
		pore	cPore = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(*it);
		
		
		for (int i = 0; i < (int)cPore.ductsList.size(); i++)
		{
			poreconnects							sDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(cPore.ductsList[i]); 
			// <  duct no. <start pore. no., end pore no.>>
			std::pair<int, std::pair<int, int>>		insertPair;


			if (sDuct.chDOWNconnect != *it)
			{
				if (poresList.find(sDuct.chDOWNconnect) == poresList.end()) continue;
				
				insertPair = std::pair<int, std::pair<int, int>>(sDuct.chNumber, std::pair< int, int>(min(sDuct.chUPconnect, sDuct.chDOWNconnect), max(sDuct.chUPconnect, sDuct.chDOWNconnect)));
				retList.insert(insertPair);
			}
			else if (sDuct.chUPconnect != *it)
			{
				if (poresList.find(sDuct.chUPconnect) == poresList.end()) continue;

				insertPair = std::pair<int, std::pair<int, int>>(sDuct.chNumber, std::pair<int, int>(min(sDuct.chDOWNconnect, sDuct.chUPconnect), max(sDuct.chDOWNconnect, sDuct.chUPconnect)));
				retList.insert(insertPair);
			}
		}
	}
	
	
	return retList;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function checks whether duct's start point or endpoint are inside the test bounding box:
 * 
 * poreGC			- gravity center of pore,
 * specimenMaxSize	- max. size of domain,
 * startPoint		- start point for analysis.
 * 
 * Function returns true if it is inside bounding box or false if it is outside bounding box.
*/
bool crackFinder::is_pore_inside_bounding_box(Point_2D poreGC, Real specimenMaxSize, Eigen::Vector3d startPoint)
{
	bool	inBox = false;
	
	
	if (pathFinder_vertical_limits)
	{
		Real	bx_min = startPoint.x() - specimenMaxSize * pathFinder_circle_coeff;
		Real	bx_max = startPoint.x() + specimenMaxSize * pathFinder_circle_coeff;

		if ((poreGC.x() > bx_min) && (poreGC.x() < bx_max))
			inBox = true;
	}
	else
	{
		Real	by_min = startPoint.y() - specimenMaxSize * pathFinder_circle_coeff;
		Real	by_max = startPoint.y() + specimenMaxSize * pathFinder_circle_coeff;

		if ((poreGC.y() > by_min) && (poreGC.y() < by_max))
			inBox = true;
	}
	
	
	return inBox;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function finds a number of the channel for atrt and end pore no.:
 * 
 * channelsList		- list of channels forming the tree,
 * sPoreNo			- start pore no.,
 * ePoreNo			- end pore no.
 * 
 * Function returns channel number.
*/
int crackFinder::findChannel(std::map<int, std::pair<int, int>>& channelsList, int sPoreNo, int ePoreNo)
{
	int		ret = -1;
	
	
	
	for (std::map<int, std::pair<int, int>>::iterator it = channelsList.begin(); it != channelsList.end(); it++)
	{
		int		currStartPoreNo = it->second.first;
		int		currEndPoreNo = it->second.second;
		
		
		if ( ( (currStartPoreNo == sPoreNo) && (currEndPoreNo == ePoreNo) ) || ( (currStartPoreNo == ePoreNo) && (currEndPoreNo == sPoreNo) ) )
		{
			ret = it->first;
			
			break;
		}
	}
	
	
	return ret;
}

/* END OF UTILITY FUNCTIONS ***************************************************/
/******************************************************************************/
/******************************************************************************/




/******************************************************************************/
/******************************************************************************/
/* PREDICTING CRACK PATTERN ***************************************************/

/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function predicts crack path:
 * 
 * porecracksys			- pores system,
 * firstIterStartPoint	- first start point for path no. 0,
 * _opMode				- run mode,
 * _debugFile			- pointer to debug stream,
 * _incNumber			- increment no.,
 * _errorFile			- pointer to error stream,
 * startPointsBC		- start point of boundary condition,
 * endPointsBC			- end point of boundary condition,
 * isMainFlowPath		- is it main flow path,
 * channelsOnPath		- set of channels on crack path,
 * specimenMaxSize		- max. size of domain.
 * 
 * Function returns error status.
*/
bool crackFinder::crack_generateCrackPaths(fluidflowsystem& porecracksys
											, std::vector< Eigen::Vector3d >& firstIterStartPoint
											, int _opMode
											, std::ofstream& _debugFile
											, long int _incNumber
											, std::ofstream& _errorFile
											, std::vector<Vector3r> startPointsBC
											, std::vector<Vector3r> endPointsBC
											, std::vector<std::string> isMainFlowPath
											, std::set<int>& channelsOnPath
											, Real specimenMaxSize
											, std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool,Real, Real, Vector3r, Vector3r, bool> >& all_channels_by_checksum
											, int coresNumber
											, int chunkNo)
{
	static std::vector< Eigen::Vector3d >		firstIterFlowVect;
	bool										foundPath = false;
	bool										foundStartPosition = false;
	std::pair< int, int >						startPos;
	bool										foundFirst = false;
	int											noPaths = 0;
	int											count = 0;
	std::set<string>							checked_channels_S2S;
	
	
	/* THIS IS FIRST ITERATION ************************ */
	/* Find on boundary not ILL pore */
	if (_incNumber == 1)
	{
		firstIterStartPoint.clear();
		firstIterFlowVect.clear();
		
		graphDirection = vertical_UP;
		
		foundFirst = findBoundaryPores(porecracksys, firstIterStartPoint, startPointsBC, endPointsBC, isMainFlowPath, firstIterFlowVect);

		if (!foundFirst)
		{
			/* ERROR: Can't find any start point */
			char buffor[100];
			
			sprintf(buffor, "ERROR: In Crack Prediction, Can't find any PRINCIPLE FLOW VECTOR."); writeToErrorFile(buffor, _errorFile);
			return true;
		}
		
		if (_opMode == runModeType::debugMode)
		{
			count = 0;
			for (std::vector< Eigen::Vector3d >::iterator it=firstIterFlowVect.begin(); it!=firstIterFlowVect.end(); it++, count++)
				_debugFile << "Principle flow vector[" << count << "]: " << *it << "\n";

			count = 0;
			for (std::vector< Eigen::Vector3d >::iterator it=firstIterStartPoint.begin(); it!=firstIterStartPoint.end(); it++, count++)
				_debugFile << "Flow path start point[" << count << "]: " << *it << "\n";
			
			_debugFile.flush();
		}
		
		runInteration += 1;
	}
	/* ************************************************ */

	
	
	
	/* FIND FLOW PATHS ********************************* */
	noPaths = 1;
	
	
	/* LOOP OVER START POINTS */
	int		poresNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	int		channelsNo = porecracksys._poresysList[gridStatus::newGrid].getConnectionsNo();
	
	channelsOnPath.clear();

	startPos = getStartChannel(porecracksys, firstIterStartPoint, firstIterFlowVect);

	/* FIND FLOW PATH ********************************* */
	if ( (startPos.first != -1) && (startPos.second != -1) && (startPos.first < channelsNo) && (startPos.second < poresNo) )
	{
		if (!isQuietMode)
			std::cerr << "\nINFO: Crack path searching start point: start pore no. = " << startPos.second << ",   start channel no. = " << startPos.first << "\n";

		foundStartPosition = true;

		foundPath = crack_pathFinder(_incNumber, startPos, porecracksys , channelsOnPath, specimenMaxSize, firstIterStartPoint[0], all_channels_by_checksum, coresNumber, chunkNo);
	}
	else
	{
		if (!isQuietMode)
			std::cerr << "ERROR: In Crack Prediction, Start channel hasn't been found. Crack path prediction can't start.\n";
	}
	/* ************************************************ */

	if (_opMode == runModeType::debugMode)
	{
		if (foundPath)
		{
			int	j = 0;

			_debugFile << "TREE GENERATION HAS STARTED:   Start pore no. = " << startPos.second << "\n";

			for (std::set<int>::iterator it = channelsOnPath.begin(); it != channelsOnPath.end(); it++, j++)
				_debugFile << "        Segment no. = " << j << ",   Channel no. = " << *it << "\n";

			_debugFile << "\n";
		}
		else
		{
			if (foundStartPosition)
				_debugFile << "\nTHE CRACK TREE HASN'T BEEN FOUND\n\n";
			else
				_debugFile << "\nTHE START POSITION OF MAIN ROOT OF TREE HASN'T BEEN FOUND\n\n";
		}

		_debugFile.flush();
	}


	
	
	return !foundPath;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function searches the flow path.
 * 
 * 
 *        -
 *      -   -       Duct
 *    -  Pore  - ------------  
 *      -   -
 *        -
 * 
 *    
 * incNumber			- increment number,
 * startPair			- start pair of channel no. and pore no.,
 * porecracksys			- pores system,
 * channelsOnPath		- set of channels on crack path,
 * specimenMaxSize		- max. size of domain,
 * startPoint			- start point for analysis.
 * 
 * Function returns found info (true - if found, false - if didn't found.
*/
bool crackFinder::crack_pathFinder(long int incNumber, std::pair< int, int > startPair
							, fluidflowsystem& porecracksys
							, std::set<int>& channelsOnPath
							, Real specimenMaxSize
							, Eigen::Vector3d startPoint
							, std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool,Real, Real, Vector3r, Vector3r, bool> >& all_channels_by_checksum
							, int coresNumber
							, int chunkNo)
{
	std::pair< int, int >					pair_to_search = startPair;
	bool									isTreeGenerated = false;
	bool									isCrackPathFound = false;
	
	
	
	
	// Open debug file **************************
	if (writeMainPathTrackerToFile)
	{
		if (debugPathFiner.is_open()) debugPathFiner.close();
		debugPathFiner.open(writeFilePath + "VPN_cfd_pathFiner" + ".txt", std::ofstream::trunc);
		
		debugPathFiner << "\n\nRUN CRACKFINDER:   iteration no. = " << incNumber << "\n";
	}
	// ******************************************

	
	
	if (writeMainPathTrackerToFile)
	{
		poreconnects	cduct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(pair_to_search.first); 
		
		if (cduct.ductBetween2Spheres)
			debugPathFiner << "   Crack Finder found starting duct:   S2S channel = " << pair_to_search.first << "\n";
		else
			debugPathFiner << "   Crack Finder found starting duct:   T2T channel = " << pair_to_search.first << "\n";

		debugPathFiner.flush();
	}
	/* **************************************** */
	
	
	
	/* GENERATE CRACK TREE ******************** */
	isTreeGenerated = crack_treeGenerator(pair_to_search, porecracksys, specimenMaxSize, startPoint, channelsOnPath, all_channels_by_checksum, coresNumber, chunkNo);
	/* **************************************** */

	
	
	
	/* FIND CRACK IN CRACK TREE */
	if ( isTreeGenerated)
	{
		// FLOW TREE HAS BEEN GENERATED
		isCrackPathFound = true;
	}
	else
	{
		// FLOW TREE HASN'T BEEN GENERATED
		isCrackPathFound = false;
		std::cerr << "ERROR: In Crack Prodiction, Crack tree hasn't been found.\n";
	}
	/* **************************************** */
	
	
	
	if (writeMainPathTrackerToFile)
	{
		if (debugPathFiner.is_open())
		{
			debugPathFiner << "END OF RUN OF CRACK_PATHFINDER\n\n";
			debugPathFiner.close();
		}
	}
	
	
	
	return isCrackPathFound;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function determines predicted crack path:
 * 
 * startFrom			- start channel no. and pore no.,
 * porecracksys			- pores system,
 * specimenMaxSize		- max. size of domain,
 * startPoint			- start point for analysis,
 * channelsOnPath		- set of channels on crack path.
 * 
 * Function returns true if ssucceded and false otherwise.
*/
bool crackFinder::crack_treeGenerator(std::pair< int, int >& startFrom, fluidflowsystem& porecracksys, Real specimenMaxSize, Eigen::Vector3d startPoint, std::set<int>& channelsOnPath,
										std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool,Real, Real, Vector3r, Vector3r, bool> >& all_channels_by_checksum, int coresNumber, int chunkNo)
{
	bool									isCrackTreeGenerated = false;
	Eigen::Vector3d							endPoint(0.0, 0.0, 0.0);
	
	//    pore no.
	std::set<int>							poresList;
	
	//  <duct no. <start pore. no., end pore no.>>
	std::map<int, std::pair<int, int>>		channelsList;
	
	//    pore no.
	std::vector<int>						golePoresList;
	
	//    pore no.
	std::vector<int>						sourcePoresList;
	
	
	poresList.clear();
	channelsList.clear();
	golePoresList.clear();
	sourcePoresList.clear();
	
	// GENERATE PORES LIST, WHICH ARE INSIDE THE LIMITS
	poresList = generatePoresList(porecracksys, specimenMaxSize, startPoint);
	
	// FIND endPoint ON OPOSITE SPECIMEN SIDE TO startPoint
	endPoint = getEndPoint(porecracksys, startPoint, poresList, specimenMaxSize);
	
	// GENERATE CHANNELS LIST, WHICH ARE INSIDE THE LIMITS
	channelsList = generateChannelsList(porecracksys, poresList, specimenMaxSize, startPoint);
	
	// GENERATE LIST OF GOLES, WHICH ARE INSIDE THE LIMITS AND AT THE TOP BOUNDARY
	golePoresList = generateGolePoresList(porecracksys, specimenMaxSize, endPoint, poresList, channelsList);
	
	// GENERATE LIST OF SOURCES, WHICH ARE INSIDE THE LIMITS AND AT THE BOTTOM BOUNDARY
	sourcePoresList = generateSourcePoresList(porecracksys, specimenMaxSize, startPoint, poresList, channelsList);
	
	// GENERATE CRACK TREE
	isCrackTreeGenerated = generateCrackTree(startFrom, porecracksys, poresList, channelsList, channelsOnPath, golePoresList, sourcePoresList, all_channels_by_checksum, specimenMaxSize, coresNumber, chunkNo);
	


	return isCrackTreeGenerated;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function writes crack path to file:
 * 

 * porecracksys			- pores system,
 * selectedPath			- crack path.
.
 * 
 * Function returns nothing.
*/
void crackFinder::writeCrackPathToFile(fluidflowsystem& porecracksys, std::list<int>& selectedPath)
{
	if (resultsCrackFile.is_open()) resultsCrackFile.close();
		resultsCrackFile.open(writeFilePath + "VPN_crack_predict_" + std::to_string(runInteration) + ".txt", std::ofstream::trunc);
		
	resultsCrackFile << "\nCRACKFINDER:   run no. = " << runInteration << "\n";

}


std::map<string, int>	crackFinder::getChannelS2Ssegments(std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool,Real, Real, Vector3r, Vector3r, bool> >& all_channels_by_checksum)
{
	//         checksum, number of channel S2S
	std::map<string, int>			ret;
	bool							found = false;
	string							checked_checksum = "";
	
	
	
	ret.clear();
	
	for (std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool,Real, Real, Vector3r, Vector3r, bool> >::iterator it = all_channels_by_checksum.begin(); it != all_channels_by_checksum.end(); )
	{
		string		checksum = it->first;
		auto		arch_it_lower = all_channels_by_checksum.lower_bound(checksum);
		auto		arch_it_upper = all_channels_by_checksum.upper_bound(checksum);
		int			counter = 0;
		
		for (auto ait = arch_it_lower; ait != arch_it_upper; ait++)
		{
			bool	is_T2T = ait->second.get<4>();
			
			if (!is_T2T)
				counter += 1;
		}
		
		if (counter > 0)
			ret.insert( std::pair<string, int>(checksum, counter) );
		
		it = arch_it_upper;
	}
	
	
	
	return ret;
}


/*
 * SINGLE & MULTI PHASE FLOW
 * EXPLICIT & IMPLICIT SOLVER
 * Function generates flow tree:
 * 
 * startFrom			- pair of channel no. and pore no. of tree root start point,
 * porecracksys			- pores system,
 * firstIterFlowVect	- vector normal to start boundary,
 * crack_tree			- flow tree (contains already start root),
 * poresList			- list of pores in domain,
 * channelsList			- list of channels in domain,
 * channelsOnPath		- set of channels on crack path,
 * golePoresList		- list of goal pores,
 * sourcePoresList		- list of source pores.
 * 
 * Function returns true if crack tree has been generated successfuly, otherwise false.
*/
bool crackFinder::generateCrackTree(std::pair< int, int >& startFrom, fluidflowsystem& porecracksys, std::set<int>& poresList, std::map<int, std::pair<int, int>>& channelsList,
									std::set<int>& channelsOnPath, std::vector<int>& golePoresList, std::vector<int>& sourcePoresList,
									std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool,Real, Real, Vector3r, Vector3r, bool> >& all_channels_by_checksum, Real specimenMaxSize, int coresNumber, int chunkNo)
{
	bool											is_success = false;
	int												num_edges = (int)channelsList.size();
	int												num_nodes = (int)poresList.size();
	int												num_arcs = 0;
	Edge											edge_array[num_edges];
	Real											weights[num_edges];
	int												counter = -1;
	int												startPoreNo = startFrom.second;
	std::vector<std::pair<Real, std::vector<int>>>	paths;
	std::map<string, int>							channelS2Ssegments;
	

	
	
	paths.clear();
	channelsOnPath.clear();
	channelS2Ssegments.clear();
	
	if ((int)sourcePoresList.size() == 0)
		sourcePoresList.push_back(startPoreNo);
	
	
	
	// MESSAGES TO DISPLAY ************************************************
	std::cerr << "\nINFO:    Graph tree generation starts:\n";
	std::cerr <<   "         Number of vertices to analyze = " << poresList.size() << "\n";
	std::cerr <<   "         Number of edges to analyze    = " << channelsList.size() << "\n";
	std::cerr <<   "         Number of goal vertices       = " << golePoresList.size() << "\n";
	std::cerr <<   "         Number of source vertices     = " << sourcePoresList.size() << "\n\n";
	
	if (writeMainPathTrackerToFile)
	{
		debugPathFiner << "\nINFO:    Cracks tree generation starts:\n";
		debugPathFiner <<   "         Number of vertices to analyze = " << poresList.size() << "\n";
		debugPathFiner <<   "         Number of edges to analyze    = " << channelsList.size() << "\n";
		debugPathFiner <<   "         Number of goal vertices       = " << golePoresList.size() << "\n";
		debugPathFiner <<   "         Number of source vertices     = " << sourcePoresList.size() << "\n\n";
		
		debugPathFiner.flush();
	}
	// ********************************************************************
	
	
	
	channelS2Ssegments = getChannelS2Ssegments(all_channels_by_checksum);
	
	

	// ********************************************************************
	// CREATE A LIST OF EDGES AND WEIGHTS OF THE TREE *********************
	counter = -1;
	//           duct no. <old start pore. no., old end pore no.>>
	for (std::map<int, std::pair<int, int>>::iterator it = channelsList.begin(); it != channelsList.end(); it++)
	{
		int							startVertex = it->second.first;
		int							endVertex = it->second.second;
		Edge						cEdge = std::pair<int, int>(startVertex, endVertex);
		poreconnects				cDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(it->first);

		counter += 1;

		edge_array[counter] = cEdge;
		
		if (cDuct.ductBetween2Spheres)
		{
			int		noSegments = 0;
			string	checkSum = "";
			bool	found = false;
			
			
			for (std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool,Real, Real, Vector3r, Vector3r, bool> >::iterator sum_it = all_channels_by_checksum.begin(); sum_it != all_channels_by_checksum.end(); sum_it++)
			{
				int		pore1 = sum_it->second.get<0>();
				int		pore2 = sum_it->second.get<1>();
				
				if ( ((startVertex == pore1) && (endVertex == pore2)) || ((startVertex == pore2) && (endVertex == pore1)) )
				{
					checkSum = sum_it->first;
					found = true;
					break;
				}
			}
			
			if (found)
			{
				noSegments = channelS2Ssegments.find(checkSum)->second;
				weights[counter] = cDuct.contArea / noSegments;
			}
			else
			{
				weights[counter] = 0.0;
				std::cerr << "\nWARNING:   Wrong weight of S2S channel = " << weights[counter] << ",   channel no. = " << cDuct.chNumber << "\n\n";
			}
		}
		else
			weights[counter] = cDuct.contArea;
	}
	
	channelS2Ssegments.clear();
	num_arcs = sizeof(edge_array) / sizeof(Edge);
	// END OF CREATING A LIST OF EDGES AND WEIGHTS OF THE TREE ************
	// ********************************************************************

	
	
	
	// ********************************************************************
	// GENERATE A WEIGHTED AND DIRECTED GRAPH *****************************
	graph_t								g(edge_array, edge_array + num_arcs, weights, num_nodes);
	std::vector< vertex_descriptor >	p(num_vertices(g));
	std::vector< Real >					d(num_vertices(g));
	vertex_descriptor					s;
	// END OF GENERATING A WEIGHTED AND DIRECTED GRAPH ********************
	// ********************************************************************

	
	
	
	// MESSAGES TO DISPLAY ************************************************
	std::cerr << "\nINFO:    Graph has been generated\n\n";
	std::cerr << "INFO:    Searching for the shortest crack starts:\n\n";
	
	if (writeMainPathTrackerToFile)
	{
		debugPathFiner << "INFO:    Cracks tree has been generated\n\n";
		debugPathFiner << "INFO:    Searching for the shortest crack starts:\n";
		
		debugPathFiner.flush();
	}
	// ********************************************************************
	
	
	
	
	// ********************************************************************
	// FIND CRACKS PATH IN THE TREE ***************************************

	for (std::vector<int>::iterator source_it = sourcePoresList.begin(); source_it != sourcePoresList.end(); source_it++)
	{
		// MESSAGES TO DISPLAY ************************************************
		std::cerr << "\n         Starting search from vertex no. = " << *source_it << "\n";
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "\n         Starting search from vertex no. = " << *source_it << "\n";
			debugPathFiner.flush();
		}
		// ********************************************************************
		
		
		
		// ********************************************************************
		// RUN DIJKSTRA ALGORITHM *********************************************
		s = vertex(*source_it, g);
		
		dijkstra_shortest_paths_no_color_map(g, s, predecessor_map(boost::make_iterator_property_map(p.begin(), get(boost::vertex_index, g))).distance_map(boost::make_iterator_property_map(d.begin(), get(boost::vertex_index, g))));
		// END OF RUN DIJKSTRA ALGORITHM **************************************
		// ********************************************************************



		// ********************************************************************
		// FIND SHORTEST PATHS IN THE TREE ************************************
		Real								distance = 0.0;
		int									i = 0;
		int									golePoresSize = (int)golePoresList.size();
		vertex_descriptor					goal;
		vertex_descriptor					current;
		std::vector<int>					pathChannels;
		std::vector< vertex_descriptor >	path;
		int									paralCounter = 0;
		int									graphCoreNumber = 0;

		

		std::cerr << "\n              Map of shotest paths has been generated\n";
		
		graphCoreNumber = (int)((golePoresSize + 1) / 2);
		if (graphCoreNumber > coresNumber) graphCoreNumber = coresNumber;
		

		

// ***********************************************************************************************************************************************************		
// PARALLELIZATION *******************************************************************************************************************************************
#pragma omp parallel for schedule(dynamic,chunkNo) num_threads(graphCoreNumber > 0 ? min(graphCoreNumber, omp_get_max_threads()) : omp_get_max_threads()) \
		private(goal, current, distance, pathChannels, path, paralCounter ) \
		shared( g, d, s, p, channelsList, paths, golePoresList )
		
		

		for (i = 0; i < golePoresSize; i++)
		{
			goal = vertex(golePoresList[i], g);
			current = goal;
			
			
			path.clear();
			pathChannels.clear();
			
			
			// MESSAGES TO DISPLAY ************************************************
			std::cerr << "\n              Searching for shortest path to vertex no. = " << golePoresList[i] << "\n";
			
			if (writeMainPathTrackerToFile)
			{
				debugPathFiner << "\n             Searching for shortests path to goal vertex no. = " << golePoresList[i] << "\n";
				debugPathFiner.flush();
			}
			// ********************************************************************
		

			distance = d[goal];
			
			if (fabs(distance) > 1e20)
			{
				path.clear();
				pathChannels.clear();
				
				continue;
			}

			while (current != s)
			{
				path.push_back(current);
				current = p[current];
			}
			path.push_back(s);
			

			std::cerr << "              Found shortest path of segments no. = " << path.size() << "   and total weight = " << distance << "\n";
			
			// MESSAGES TO DISPLAY ************************************************
			if (writeMainPathTrackerToFile)
			{
				debugPathFiner << "             The shortest path of  " << path.size() << "  vertices has been found :\n";
				debugPathFiner.flush();
			}
			// ********************************************************************


			paralCounter = -1;
			
			for (std::vector< vertex_descriptor >::reverse_iterator it = path.rbegin(); it != path.rend(); it++)
			{
				std::vector< vertex_descriptor >::reverse_iterator	next_it = it;
				int													channelNo = -1;

				next_it++;
				if (next_it == path.rend()) break;
				
				channelNo = findChannel(channelsList, *it, *next_it);

				if (channelNo != -1)
				{
					paralCounter++;
					pathChannels.push_back(channelNo);
					
					// MESSAGES TO DISPLAY ************************************************
					if (writeMainPathTrackerToFile)
					{
						debugPathFiner << "                  Pos. = " << paralCounter << ",   channel no. = " << channelNo << ",   source pore no. = " << *it << ",   target pore no. = " << *next_it << "\n";
						debugPathFiner.flush();
					}
					// ********************************************************************
				}
				else
				{
					std::cerr << "\nCRITICAL ERROR:     Channel hasn't been found.\n\n";
					exit(1);
				}
			}
			
			paths.push_back(std::pair<Real, std::vector<int>>(distance, pathChannels));
		}
		
		path.clear();
		pathChannels.clear();
		// END OF FINDING SHORTEST PATHS IN THE TREE **************************
		// ********************************************************************
	}		
// END OF PARALLELIZATION ************************************************************************************************************************************
// ***********************************************************************************************************************************************************
	

	// END OF FIND CRACKS PATH IN THE TREE ********************************
	// ********************************************************************
	
	

	
	// ********************************************************************
	// CHOOSE CRACK *******************************************************
	Real	minDistance = 1e20;
	int		pos = -1;
	
	
	// MESSAGES TO DISPLAY ************************************************
	std::cerr << "\n         Starting to choose the shortest path :\n";
	
	if (writeMainPathTrackerToFile)
	{
		debugPathFiner << "\n         Start choosing the shortest path :\n";
		debugPathFiner.flush();
	}
	// ********************************************************************
	
	
	counter = -1;
	for (std::vector<std::pair<Real, std::vector<int>>>::iterator it = paths.begin(); it != paths.end(); it++)
	{
		Real	dist = it->first;
		
		counter++;
		
		
		// MESSAGES TO DISPLAY ************************************************
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "             Analyzing path no. = " << counter << "  of length = " << dist << "\n";
			debugPathFiner.flush();
		}
		// ********************************************************************
		

		if ( (dist < minDistance) && (dist > 0.0) )
		{
			minDistance = dist;
			pos = counter;
		}
	}

	
	std::list<int>		selectedPath;
	
	if (pos > -1)
	{
		int					end_to_delete = 0;
		int					begine_to_delete = 0;
		
		
		selectedPath.clear();
		for (std::vector<int>::iterator it = paths[pos].second.begin(); it != paths[pos].second.end(); it++)
			selectedPath.push_back(*it);
		
		paths.clear();
		
		
		// DELETE FIRST AND LAST T2T CHANNELS *********************************
		if (pathFinder_delete_crack_ends)
		{
			// DELETE LAST T2T CHANNELS
			for (std::list<int>::reverse_iterator rit = selectedPath.rbegin(); rit != selectedPath.rend(); rit++)
			{
				poreconnects	currDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(*rit);

				if (currDuct.ductBetween2Spheres)
					break;
				else
					end_to_delete += 1;
			}

			// DELETE FIRST T2T CHANNELS
			for (std::list<int>::iterator it = selectedPath.begin(); it != selectedPath.end(); it++, pos++)
			{
				poreconnects	currDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(*it);

				if (currDuct.ductBetween2Spheres)
					break;
				else
					begine_to_delete += 1;
			}


			// DELETE CHANNELS AT THE END
			if (end_to_delete > 0)
				for (int i = 0; i < end_to_delete; i++) selectedPath.pop_back();

			// DELETE CHANNELS AT THE BEGINING
			if (begine_to_delete > 0)
				for (int i = 0; i < begine_to_delete; i++) selectedPath.pop_front();
		}
		// ********************************************************************
		
		
		
		
		
		// REWRITE PATH TO THE LIST OF CHANNELS
		for (std::list<int>::iterator it = selectedPath.begin(); it != selectedPath.end(); it++)
			channelsOnPath.insert(*it);
		
		selectedPath.clear();
		
		if ((int)channelsOnPath.size() > 0)
			is_success = true;
		
		
		if (is_success)
		{
			// MESSAGES TO DISPLAY ************************************************
			std::cerr << "\nINFO:   Crack  " << pos << "  has been found.   Crack total weight = " << minDistance << ".   Number of edges = " << channelsOnPath.size() << "\n\n";

			if (writeMainPathTrackerToFile)
			{
				debugPathFiner << "\nINFO:   Crack  " << pos << "  has been found. Number of edges = " << channelsOnPath.size() << "\n";
				debugPathFiner.flush();
			}
			// ********************************************************************
		}
		else
		{
			// MESSAGES TO DISPLAY ************************************************
			std::cerr << "\nERROR:   Crack hasn't been found.\n\n";

			if (writeMainPathTrackerToFile)
			{
				debugPathFiner << "\nWARNING:   Crack hasn't been found.\n";
				debugPathFiner.flush();
			}
			// ********************************************************************
		}
	}
	else
	{
		is_success = false;
		
		// MESSAGES TO DISPLAY ************************************************
		std::cerr << "\nERROR:   Crack hasn't been found.\n\n";
		
		if (writeMainPathTrackerToFile)
		{
			debugPathFiner << "\nWARNING:   Crack hasn't been found.\n";
			debugPathFiner.flush();
		}
		// ********************************************************************
	}
	// END OF CHOOSE CRACK ************************************************
	// ********************************************************************
	

	
	
	// ********************************************************************
	// WRITE RESULTS TO FILE ***********************************************
	if (writeCrackPathFinderResultsTofile && is_success)
		writeCrackPathToFile(porecracksys, selectedPath);
	// END OF WRITE RESULTS TO FILE ***************************************
	// ********************************************************************
	
	
	
	
	return is_success;
}


/* END OF PREDICTING CRACK PATTERN ********************************************/
/******************************************************************************/
/******************************************************************************/


} // end of namespace YADE
