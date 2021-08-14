/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */

/* 
 * File:   energySolvers.cpp
 * Author: mkrzacze
 * 
 * Created on June 19, 2020, 1:58 PM
 */

#include <pkg/VPN_dem-cfd/heat/energySolvers.hpp>

#include <vector>
#include <utility>
#include <string>
#include <time.h>

#include <pthread.h>
#include <thread>

#include <lib/base/Math.hpp>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/LU>
#include <Eigen/QR>
#include <Eigen/SVD>
#include "Eigen/Sparse"

#include <iostream>
#include <fstream>
#include <stdio.h>
#include <omp.h>

#include <pkg/VPN_dem-cfd/cfd/errmess.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/fluidflowsystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/flowTools.hpp>
#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>
#include <pkg/VPN_dem-cfd/heat/heatPore.hpp>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <CGAL/intersections.h>
#include <CGAL/centroid.h>



namespace yade { // Cannot have #include directive inside.

YADE_PLUGIN((energySolvers));
CREATE_LOGGER(energySolvers);

using namespace std;

#define PI 3.14159265



energySolvers::~energySolvers()
{
}


void energySolvers::waitForKeyboard()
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


void energySolvers::halt_on_error(string error)
{
	std::cerr << "\nCRITICAL ERROR:   In energy solver, " << error << ".\n";
	
	waitForKeyboard();
	exit(1);
}



/* **********************************************************************************************/
/* FUNCTIONS FOR GENERAL PURPOSES ***************************************************************/

/*
 * HOMOGENEOUS FLUID
 * Function computes area normal vector
 * 
 * c0			- current pore,
 * index_to_c1	- number of vertex oposite to face (area).
 * 
 * Function returns area normal vector.
 */
Vector3r energySolvers::getAreaNormalVector(Face_handle_2D face_c0, int index_to_c1)
{
	Point_2D									startPoint = face_c0->vertex(face_c0->ccw(index_to_c1))->point();
	Point_2D									endPoint = face_c0->vertex(face_c0->cw(index_to_c1))->point();
	Point_2D									opositPoint = face_c0->vertex(index_to_c1)->point();
	K::Triangle_2								triangle = K::Triangle_2(opositPoint, startPoint, endPoint);
	Vector3r									normalAreaVector(0.0, 0.0, 0.0);
	Eigen::Transform <Real , 3, Eigen::Affine > t = Eigen::Transform <Real, 3, Eigen::Affine>::Identity();
	Vector3r									areaVector(endPoint.x() - startPoint.x(), endPoint.y() - startPoint.y(), 0.0);
	Point_2D									faceCenter = Point_2D( (endPoint.x() + startPoint.x())/2.0, (endPoint.y() + startPoint.y())/2.0 );
	Point_2D									testPoint;
	Real										edgeLength = 0.0;


	t.rotate(Eigen::AngleAxisd( M_PI/2.0 , Vector3r::UnitZ () ));
	normalAreaVector = t * areaVector;
	edgeLength = normalAreaVector.norm();
	
	testPoint = Point_2D(faceCenter.x() + (0.005 * edgeLength) * normalAreaVector[0], faceCenter.y() + (0.005 * edgeLength) * normalAreaVector[1]);
	
	if (!triangle.has_on_unbounded_side(testPoint))
		normalAreaVector = -1 * normalAreaVector;

	
	
	return normalAreaVector;
}


/*
 * HOMOGENEOUS FLUID
 * Function determines the pore neighbor's position in the list of neighbors of the adjacent pore:
 * 
 * c0			- current pore,
 * c1			- adjacent pore.
 * 
 * Function returns the pore neighbor's position in the list of neighbors of the adjacent pore.
 */
int energySolvers::getNeighbor_pos(pore c0, pore c1, pore::connectType conType)
{
	int		neigh_c1 = -1;
	int		c0_no = c0.pNumber;
	bool	found = false;
	
	
	for (int i = 0; i < (int)c1.neighbors.size(); i++)
	{
		std::pair<int, pore::connectType>		neighbor = c1.neighbors[i];
		int										c1_no = neighbor.first;
		
		if ( (c0_no == c1_no) && (conType == neighbor.second) )
		{
			neigh_c1 = i;
			found = true;
			break;
		}
	}
	
	if (!found)
		halt_on_error("neighbor position in adjucent pore hasn't been found");
	
	
	return neigh_c1;
}


/*
 * HOMOGENEOUS FLUID
 * Function gets number of vertex of face c0, that is oposit to the common edge with face c1.
 * 
 * c0			- face handle to check,
 * c1			- face handle to adjacent face c1.
 * 
 * Function returns number of vertex of face c0, that is oposit to the common edge with face c1.
 */
int energySolvers::getVertexNumberOpositToCommonEdge(Face_handle_2D face_c0, Face_handle_2D face_c1)
{
	int		indx = -1;
	bool	found = false;
	
	for (int i = 0; i < 3; i++)
	{
		Face_handle_2D face_neigh = face_c0->neighbor(i);
		
		if (face_neigh == face_c1)
		{
			indx = i;
			found = true;
			break;
		}
	}
	
	
	if (!found)
		halt_on_error("Vertex Number Oposit To Common Edge hasn't been found");
	
	
	
	return indx;
}


/*
 * HOMOGENEOUS FLUID
 * Function gets number of vertex of pore c0, that is oposit to the boundary edge.
 * 
 * c0			- pore to check,
 * 
 * Function returns number of vertex of pore c0, that is oposit to the boundary edge.
 */
int energySolvers::getVertexNumberOpositToBoundaryEdge(Face_handle_2D face_c0, Eigen::Vector3d sPoint, Eigen::Vector3d ePoint)
{
	int					indx = -1;
	Eigen::Vector3d		edgeVector(ePoint[0] - sPoint[0], ePoint[1] - sPoint[1], 0.0);
	bool				found = false;
	
	edgeVector.normalize();


	for (int i = 0; i < 3; i++)
	{
		Eigen::Vector3d	checkVector( face_c0->vertex(face_c0->cw(i))->point().x() - face_c0->vertex(face_c0->ccw(i))->point().x(), face_c0->vertex(face_c0->cw(i))->point().y() - face_c0->vertex(face_c0->ccw(i))->point().y(), 0.0);
		
		checkVector.normalize();
		
		Real	cosDir = edgeVector.dot(checkVector);
		Real	minCos = 0.9995;


		if (fabs(cosDir) >= minCos)
		{
			indx = i;
			found = true;
			break;
		}
	}
	
	
	if (!found)
		halt_on_error("Vertex Number Oposit To Boundary Edge hasn't been found");

	
	return indx;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes upstream pore
 * 
 * c0			- current pore,
 * c1			- adjucent pore.
 * 
 * Function returns a pair: upstreem pore and down stream por.
 */
energySolvers::flowdirType energySolvers::getFlowDirection(pore c0, pore c1)
{
	flowdirType			ret;
	Face_handle_2D		face_c0 = c0.poreFace;
	Face_handle_2D		face_c1 = c1.poreFace;
	int					indx = getVertexNumberOpositToCommonEdge(face_c0, face_c1);
	
	
	if (indx == -1)
		halt_on_error("neighbor position in pore hasn't been found");
	
	//ret = getDirection(c0, indx);
	
	if (c0.pPressure_prev >= c1.pPressure_prev)
		ret = flowdirType::from_c0;
	else
		ret = flowdirType::to_c0;
	
	
	return ret;
}


/*
 * HOMOGENEOUS FLUID
 * Function indicates upstream pore
 * 
 * c0			- current pore,
 * indx			- index pointing to the test edge.
 * 
 * Function returns flow direction.
 */
energySolvers::flowdirType energySolvers::getDirection(pore c0, int indx)
{
	flowdirType									ret;
	

	if (c0.isArtifDuct)
		ret = energySolvers::from_c0;
	else
	{
		Vector3r									velocity = c0.eff_velocityVector;
		Face_handle_2D								face_c0 = c0.poreFace;
		Point_2D									startPoint = face_c0->vertex(face_c0->ccw(indx))->point();
		Point_2D									endPoint = face_c0->vertex(face_c0->cw(indx))->point();
		Point_2D									opositPoint = face_c0->vertex(indx)->point();
		K::Triangle_2								triangle = K::Triangle_2(opositPoint, startPoint, endPoint);

		Eigen::Transform <Real , 3, Eigen::Affine >	t = Eigen::Transform <Real , 3, Eigen::Affine >::Identity ();

		Vector3r									edgeVector = Vector3r(endPoint.x() - startPoint.x(), endPoint.y() - startPoint.y(), 0.0);
		Vector3r									normEdgeVector = Vector3r(0.0, 0.0, 0.0);
		Point_2D									faceCenter = Point_2D( (endPoint.x() + startPoint.x())/2.0, (endPoint.y() + startPoint.y())/2.0 );
		Point_2D									testPoint;
		Real										cosVectors = 0.0;
		Real										edgeLength = 0.0;
	
		t.rotate( Eigen::AngleAxisd ( M_PI/2.0 , Vector3r::UnitZ () ) );
		normEdgeVector = t * edgeVector;
		edgeLength = normEdgeVector.norm();

		testPoint = Point_2D(faceCenter.x() + (0.005 * edgeLength) * normEdgeVector[0], faceCenter.y() + (0.005 * edgeLength) * normEdgeVector[1]);

		if (!triangle.has_on_unbounded_side(testPoint))
			normEdgeVector = -1 * normEdgeVector;

		normEdgeVector.normalize();
		velocity.normalize();

		cosVectors = normEdgeVector.dot(velocity);

		if (cosVectors >= 0.0)
			ret = energySolvers::from_c0;
		else
			ret = energySolvers::to_c0;
	}
	
	
	return ret;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes velocity vector vf.
 * 
 * c0			- current pore,
 * c1			- adjacent pore,
 * porecracksys	- pore system,
 * indx			- index of the edge between pore c0 and c1,
 * mod_c0		- modified pore object,
 * neigh_pos	- position of the pore c0 neighbor.
 * 
 * Function returns velocity vector vf.
 */
Vector3r energySolvers::getVelocityVector_vf_T2T(pore c0, pore c1, fluidflowsystem& porecracksys, int indx, heatPore mod_c0, int neigh_pos)
{
	Vector3r		vector_vf(0.0, 0.0, 0.0);
	Real			dP = c0.pPressure_prev - c1.pPressure_prev;
	poreconnects	duct;
	Real			fluidVelocity_prev = 0.0;
	Vector3r		areaNormVector(0.0, 0.0, 0.0);
	Vector3r		ductVector(0.0, 0.0, 0.0);
	bool			found = false;
	Real			acos = 0.0;
	Real			area_mod = 0.0;
	Real			area = 0.0;
	
	
			
	for (int j = 0; j < (int)c0.ductsList.size(); j++)
	{
		poreconnects	cDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(c0.ductsList[j]);

		if ( ( (cDuct.chUPconnect == c0.pNumber) && (cDuct.chDOWNconnect == c1.pNumber) ) ||
			( (cDuct.chUPconnect == c1.pNumber) && (cDuct.chDOWNconnect == c0.pNumber) ) )
		{
			duct = cDuct;
			found = true;
			break;
		}
	}
	
	
	if (!found)
		halt_on_error("duct T2T hasn't been found");
	
	
	if (duct.chUPconnect == c0.pNumber)
		ductVector = Vector3r( duct.endPoint[0] - duct.startPoint[0], duct.endPoint[1] - duct.startPoint[1], 0.0);
	else
		ductVector = Vector3r( duct.startPoint[0] - duct.endPoint[0], duct.startPoint[1] - duct.endPoint[1], 0.0);

	
	if (dP > 0.0)
		fluidVelocity_prev = fabs(duct.fluidVelocity_prev);
	else if (dP < 0.0)
		fluidVelocity_prev = -fabs(duct.fluidVelocity_prev);
	else
		fluidVelocity_prev = 0.0;

	
	areaNormVector = mod_c0.getAreaNormalVector(neigh_pos);
	area_mod = fabs(areaNormVector.norm());
	area = fabs(getAreaNormalVector(c0.poreFace, indx).norm());

	areaNormVector.normalize();
	ductVector.normalize();
	
	acos = areaNormVector.dot(ductVector);
	
	if (acos != 0.0)
		vector_vf = ( (fluidVelocity_prev / fabs(acos)) * (area / area_mod) ) * ductVector;
	else
		vector_vf = ( fluidVelocity_prev * (area / area_mod) ) * ductVector;


	
	return vector_vf;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes velocity vector vf for virtual T2T channel (conservative pressureBC).
 * 
 * c0			- current pore,
 * porecracksys	- pore system,
 * indx			- index of the edge between pore c0 and c1,
 * mod_c0		- modified pore object.
 * 
 * Function returns velocity vector vf.
 */
Vector3r energySolvers::getVelocityVector_vf_Virtual_T2T(pore c0, fluidflowsystem& porecracksys, int indx, heatPore mod_c0, flowTools& ftools, int neigh_pos)
{
	Vector3r		vector_vf(0.0, 0.0, 0.0);
	Real			fluidVelocity_prev = 0.0;
	Vector3r		areaNormVector(0.0, 0.0, 0.0);
	Vector3r		ductVector(0.0, 0.0, 0.0);
	bool			found = false;
	Real			acos = 0.0;
	Real			area_mod = 0.0;
	Real			area = 0.0;
	Real			dP = c0.pPressure_prev - c0.pBCvalue;
	

	ductVector = c0.artifDuctVector;
	
	if (dP > 0.0)
		fluidVelocity_prev = fabs(c0.artifFluidVelocity);
	else if (dP < 0.0)
		fluidVelocity_prev = -fabs(c0.artifFluidVelocity);
	else
		fluidVelocity_prev = 0.0;
	
	

	areaNormVector = mod_c0.getAreaNormalVector(neigh_pos);
	area_mod = fabs(areaNormVector.norm());
	area = fabs(getAreaNormalVector(c0.poreFace, indx).norm());

	areaNormVector.normalize();
	ductVector.normalize();
	
	acos = areaNormVector.dot(ductVector);
	
	if (acos != 0.0)
		vector_vf = ( (fluidVelocity_prev / fabs(acos)) * (area / area_mod) ) * ductVector;
	else
		vector_vf = ( fluidVelocity_prev * (area / area_mod) ) * ductVector;

	
	
	return vector_vf;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes velocity vector vf in channel S2S.
 * 
 * c0			- current pore,
 * c1			- adjacent pore,
 * porecracksys	- pore system,
 * mod_c0		- modified pore object,
 * neigh_pos	- position of the pore c0 neighbor,
 * heatpores	- list of modified pores objects.
 * 
 * Function returns velocity vector vf, flow direction and channel connecting pore c0 and c1.
 */
boost::tuple<Vector3r, energySolvers::flowdirType, poreconnects> energySolvers::getVelocityVector_vf_S2S(pore c0, pore c1, fluidflowsystem& porecracksys, heatPore mod_c0, int neigh_pos, std::vector< heatPore >& heatpores)
{
	boost::tuple<Vector3r, energySolvers::flowdirType, poreconnects>	ret;
	Vector3r															vector_vf(0.0, 0.0, 0.0);
	Real																dP = c0.pPressure_next - c1.pPressure_next;
	poreconnects														duct;
	Vector3r															areaNormalVector(0.0, 0.0, 0.0);
	energySolvers::flowdirType											flowDir;
	Real																velocity = 0.0;
	bool																found = false;
	
	

	for (int j = 0; j < (int)c0.ductsList.size(); j++)
	{
		poreconnects	cDuct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(c0.ductsList[j]);

		if ( ( (cDuct.chUPconnect == c0.pNumber) && (cDuct.chDOWNconnect == c1.pNumber) ) ||
			( (cDuct.chUPconnect == c1.pNumber) && (cDuct.chDOWNconnect == c0.pNumber) ) )
		{
			duct = cDuct;
			found = true;
			break;
		}
	}
	
	if (!found)
		halt_on_error("duct S2S hasn't been found");


	if (c0.isArtifDuct)
		flowDir = energySolvers::flowdirType::from_c0;
	else
	{
		if (dP >= 0.0)
			flowDir = energySolvers::flowdirType::from_c0;
		else
			flowDir = energySolvers::flowdirType::to_c0;
	}
	
	
	
	if (flowDir == energySolvers::flowdirType::from_c0)
	{
		areaNormalVector = mod_c0.getAreaNormalVector(neigh_pos);
		areaNormalVector.normalize();
		
		velocity = mod_c0.getVelocity_S2S(neigh_pos);
		vector_vf = fabs(velocity) * areaNormalVector;
	}
	else
	{
		int			neigh_pos_c1 = -1;
		heatPore	mod_c1;
		
		
		mod_c1 = heatpores[c1.pNumber];
		neigh_pos_c1 = getNeighbor_pos(c0, c1, pore::toPore_S2S);
		
		if (neigh_pos_c1 == -1)
			halt_on_error("neighbor position in pore hasn't been found");
		
		if (c1.neighbors[neigh_pos_c1].second != pore::toPore_S2S)
		{
			// ERROR !!!
			if (c1.neighbors[neigh_pos_c1].second == pore::toPore)
				std::cerr << "\nCRITICAL ERROR:   In object energy solver, in getVelocityVector_vf_S2S wrong connection " << neigh_pos_c1 << " in pore c1 " << c1.pNumber << ",   pointing to pore " << c1.neighbors[neigh_pos_c1].first << "\n";
			else if (c1.neighbors[neigh_pos_c1].second == pore::toCell)
				std::cerr << "\nCRITICAL ERROR:   In object energy solver, in getVelocityVector_vf_S2S wrong connection " << neigh_pos_c1 << " in pore c1 " << c1.pNumber << ",   pointing to cell " << c1.neighbors[neigh_pos_c1].first << "\n";
			else if (c1.neighbors[neigh_pos_c1].second == pore::toBoundary)
				std::cerr << "\nCRITICAL ERROR:   In object energy solver, in getVelocityVector_vf_S2S wrong connection " << neigh_pos_c1 << " in pore c1 " << c1.pNumber << ",   pointing to boundary\n";
			else if (c1.neighbors[neigh_pos_c1].second == pore::toConservativeBoundary)
				std::cerr << "\nCRITICAL ERROR:   In object energy solver, in getVelocityVector_vf_S2S wrong connection " << neigh_pos_c1 << " in pore c1 " << c1.pNumber << ",   pointing to toConservativeBoundary\n";
			
			waitForKeyboard();
			exit(1);
		}
		
		
		
		areaNormalVector = mod_c1.getAreaNormalVector(neigh_pos_c1);
		areaNormalVector.normalize();
		
		velocity = mod_c1.getVelocity_S2S(neigh_pos_c1);
		vector_vf = fabs(velocity) * areaNormalVector;
	}
	

	
	ret = boost::tuple<Vector3r, energySolvers::flowdirType, poreconnects>(vector_vf, flowDir, duct);
	
	
	
	return ret;
}

/* END OF FUNCTIONS FOR GENERAL PURPOSES ********************************************************/
/* **********************************************************************************************/







/* **********************************************************************************************/
/* FUNCTIONS TO COMPUTE DISTANCES ***************************************************************/

/*
 * HOMOGENEOUS FLUID
 * Function computes distance between cells centers of cells c0 and c1
 * 
 * c0			- current cell,
 * c1			- adjucent cell.
 * 
 * Function returns distance between gravity centers of adjacent cells.
 */
Real energySolvers::distance_between_cells_centers(cell c0, cell c1)
{
	Real dist = 0.0;
	
	
	dist = sqrt( pow(c0.gravityCenter[0] - c1.gravityCenter[0], 2.0) + pow(c0.gravityCenter[1] - c1.gravityCenter[1], 2.0) );
	
	return dist;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes distance between pore centers of pores c0 and c1
 * 
 * c0			- current pore,
 * c1			- adjucent pore.
 * 
 * Function returns distance between gravity centers of adjacent pores.
 */
Real energySolvers::distance_between_pore_centers(pore c0, pore c1)
{
	Real dist = 0.0;
	
	
	dist = sqrt( pow(c0.gravityCenter[0] - c1.gravityCenter[0], 2.0) + pow(c0.gravityCenter[1] - c1.gravityCenter[1], 2.0) );
	
	return dist;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes distance between pore c0 center and center of boundary edge
 * 
 * c0			- current pore,
 * indx			- index of vertex oposite to boundary edge.
 * 
 * Function returns distance.
 */
Real energySolvers::distance_between_pore_center_and_edge(pore c0, int indx)
{
	Real				dist = 0.0;
	Face_handle_2D		face_c0 = c0.poreFace;
	Real				x = 0.0;
	Real				y = 0.0;
	
	
	x = (face_c0->vertex(face_c0->ccw(indx))->point().x() + face_c0->vertex(face_c0->cw(indx))->point().x()) / 2.0;
	y = (face_c0->vertex(face_c0->ccw(indx))->point().y() + face_c0->vertex(face_c0->cw(indx))->point().y()) / 2.0;

	dist = sqrt( pow(c0.gravityCenter[0] - x, 2.0) + pow(c0.gravityCenter[1] - y, 2.0) );
	
	return dist;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes distance between cell c0 center and center of boundary edge
 * 
 * c0			- current cell,
 * indx			- index of vertex oposite to boundary edge.
 * 
 * Function returns distance.
 */
Real energySolvers::distance_between_cell_center_and_edge(cell c0, int indx)
{
	Real				dist = 0.0;
	Face_handle_2D		face_c0 = c0.cellFace;
	Real				x = 0.0;
	Real				y = 0.0;
	
	
	x = (face_c0->vertex(face_c0->ccw(indx))->point().x() + face_c0->vertex(face_c0->cw(indx))->point().x()) / 2.0;
	y = (face_c0->vertex(face_c0->ccw(indx))->point().y() + face_c0->vertex(face_c0->cw(indx))->point().y()) / 2.0;

	dist = sqrt( pow(c0.gravityCenter[0] - x, 2.0) + pow(c0.gravityCenter[1] - y, 2.0) );
	
	return dist;
}

/* END OF FUNCTIONS TO COMPUTE DISTANCES ********************************************************/
/* **********************************************************************************************/




/* **********************************************************************************************/
/* FUNCTIONS TO COMPUTE SCALAR AT THE FACE ******************************************************/

Real energySolvers::get_hf_coefficient(pore c0)
{
	Real		hf = 0.0;
	Vector3r	eff_flowVect(0.0, 0.0, 0.0);
	Real		eLambda = (type_of_data == dataType::current) ? (c0.alfaP_next * c0.gas_lambda + c0.alfaQ_next * c0.liquid_lambda) : (c0.alfaP_prev * c0.gas_lambda + c0.alfaQ_prev * c0.liquid_lambda);
	Real		Re_number = 0.0;
	Real		Pr_number = 0.0;
	Real		Nu_number = 0.0;
	Real		eff_cp = (type_of_data == dataType::current) ? (c0.alfaP_next * c0.gas_cp + c0.alfaQ_next * c0.liquid_cp) : (c0.alfaP_prev * c0.gas_cp + c0.alfaQ_prev * c0.liquid_cp);
	Real		eff_mi = (type_of_data == dataType::current) ? (c0.alfaP_next * gasMi + c0.alfaQ_next * liquidMi) : c0.alfaP_prev * gasMi + c0.alfaQ_prev * liquidMi;
	
	
	eff_flowVect = c0.eff_velocityVector;

	if (fabs(eff_flowVect.norm()) <= minVelocity)
		Re_number = 0.0;
	else
		Re_number = c0.fluidRe;


	Pr_number = eff_cp * eff_mi / eLambda;

	// NUSSELT NUMBER ONLY FOR Re < 100   !!!!!!!!!!
	if (Re_number <= 100)
		Nu_number = (7.0 - 10.0*porosity + 5.0*pow(porosity, 2.0)) * (1.0 + 0.1*pow(Re_number, 0.2)*pow(Pr_number, 0.333333333)) +
					(1.33 - 2.19*porosity + 1.15*pow(porosity, 2.0)) * pow(Re_number, 0.7) * pow(Pr_number, 0.333333333);
	else
		Nu_number = 0.683 * pow(Re_number, 0.466) * pow(Pr_number, 0.333333333);


	hf = Nu_number * eLambda / avgDiameter;
	
	
	return hf;
}


Real energySolvers::get_Tf_pore_to_pore(pore c0, pore c1)
{
	return (c0.temperature_prev + c1.temperature_prev) / 2.0;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes temperature in the face center of pore c0, on boundary
 * 
 * c0			- current pore,
 * indx			- index of vertex oposite to boundary edge.
 * 
 * Function returns temperature in the center of the boundary face.
 */
Real energySolvers::get_Tf_on_boundary_pore(pore c0, int indx)
{
	Real		Tf = 0.0;
	Real		dr = distance_between_pore_center_and_edge(c0, indx);
	
	
	switch (c0.thermBCtype)
	{
		case pore::thermalBCtype::temperatureBC:
			Tf = c0.pBCthermalvalue;
			
			break;
		case pore::thermalBCtype::nothermalBC:
			Tf = c0.temperature_prev;
			
			break;
		case pore::thermalBCtype::heatFlux:
			Tf = c0.temperature_prev + dr*c0.pBCthermalvalue/c0.eff_lambda;
			
			break;
		case pore::thermalBCtype::convectiveBC:
			Tf = (dr*c0.pBCthermalConvectiveCoeff*c0.pBCthermalAirTemperature/c0.eff_lambda - c0.temperature_prev) / (dr*c0.pBCthermalConvectiveCoeff/c0.eff_lambda - 1.0);
			
			break;
		case pore::thermalBCtype::thermalfree:
			// Na razie nie obsługiwany !!!!!!
			Tf = c0.temperature_prev;
			
			break;
		default :
			// ERROR !!!!!
			Tf = c0.temperature_prev;
			
			break;
	}
	
	
	return Tf;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes temperature in the face center of pore c0, on boundary
 * 
 * c0			- current pore,
 * indx			- index of vertex oposite to boundary edge.
 * 
 * Function returns temperature in the center of the boundary face.
 */
Real energySolvers::get_Tf_on_boundary_cell(cell c0, int indx)
{
	Real		Tf = 0.0;
	Real		dr = distance_between_cell_center_and_edge(c0, indx);
	
	
	switch (c0.cBCtype)
	{
		case cell::temperatureBC:
			Tf = c0.cBCvalue;
			
			break;
		case cell::noBC:
			Tf = c0.prev_Temperature;
			
			break;
		case cell::heatfluxBC:
			Tf = c0.prev_Temperature + dr*c0.cBCvalue/c0.lambda;
			
			break;
		case cell::convectiveBC:
			Tf = (dr*c0.cBCconvectiveCoeff*c0.cBCairTemperature/c0.lambda - c0.prev_Temperature) / (dr*c0.cBCconvectiveCoeff/c0.lambda - 1.0);
			
			break;
		case cell::free:
			// Na razie nie obsługiwany !!!!!!
			Tf = c0.prev_Temperature;
			
			break;
		default :
			// ERROR   !!!
			Tf = c0.prev_Temperature;
			
			break;
	}
	
	
	return Tf;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes temperature in the face center in interface between pore and solid cell
 * 
 * c0			- pore,
 * c1			- cell.
 * 
 * Function returns temperature in the center of the interface face.
 */
Real energySolvers::get_Tf_in_Interface(pore c0, cell c1)
{
	Real		Tf = 0.0;
	int			indx = getVertexNumberOpositToCommonEdge(c1.cellFace, c0.poreFace);
	Real		drc = distance_between_cell_center_and_edge(c1, indx);
	Real		hf = get_hf_coefficient(c0);
	Real		Tc1 = c1.prev_Temperature;
	Real		Tc0 = c0.temperature_prev;
	Real		lambda = c1.lambda;

	
	if (Tc0 == Tc1)
		Tf = Tc0;
	else
		Tf = (drc*hf*Tc0 + lambda*Tc1) / (lambda + drc*hf);

	
	return Tf;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes temperature in the face center between cell c0 and cell c1
 * 
 * c0			- cell,
 * c1			- cell.
 * 
 * Function returns temperature in the face center between cell c0 and cell c1.
 */
Real energySolvers::get_Tf_between_2_cells(cell c0, cell c1)
{
	Real		Tf = 0.0;
	int			indx_c0 = getVertexNumberOpositToCommonEdge(c0.cellFace, c1.cellFace);
	int			indx_c1 = getVertexNumberOpositToCommonEdge(c1.cellFace, c0.cellFace);
	Real		dr_c0 = distance_between_cell_center_and_edge(c0, indx_c0);
	Real		dr_c1 = distance_between_cell_center_and_edge(c1, indx_c1);
	Real		Tc1 = c1.prev_Temperature;
	Real		Tc0 = c0.prev_Temperature;
	Real		lambda_c1 = c1.lambda;
	Real		lambda_c0 = c0.lambda;

	
	if (Tc0 == Tc1)
		Tf = Tc0;
	else
		Tf = (lambda_c1*dr_c0*Tc1 + lambda_c0*dr_c1*Tc0) / (lambda_c1*dr_c0 + lambda_c0*dr_c1);

	
	return Tf;
}

/* END OF FUNCTIONS TO COMPUTE SCALAR AT THE FACE ***********************************************/
/* **********************************************************************************************/






/* **********************************************************************************************/
/* FUNCTIONS TO COMPUTE SCALAR GRADIENT *********************************************************/

/*
 * HOMOGENEOUS FLUID
 * Function computes gradient limiter of scalar variable (energy) in the center of pore c0
 * 
 * c0				- current pore,
 * porecracksys		- grid system.
 * 
 * Function returns gradient limiter.
 */
Real energySolvers::getGradientLimiter_pore_temperature(pore c0, fluidflowsystem& porecracksys, Real Tf_check, int neighNo, gradTtype gradientType)
{
	Real						limiter = 1.0;
	Real						Tmax = -1e20;
	Real						Tmin = 1e20;
	std::vector<Real>			limiters;
	std::vector<Real>			faceVal;
	

	
	limiters.clear();
	faceVal.clear();
	
	
	// ************************************************************************
	// SCALAR VALUES IN TRIANGLES CENTERS *************************************
	if (c0.temperature_prev > Tmax) Tmax = c0.temperature_prev;
	if (c0.temperature_prev < Tmin) Tmin = c0.temperature_prev;
	
	for (int i = 0; i < (int)c0.neighbors.size(); i++)
	{
		std::pair<int, pore::connectType>	neighbor = c0.neighbors[i];
		
		if (neighbor.second == pore::toPore)
		{
			pore c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);
			
			if (c1.temperature_prev > Tmax) Tmax = c1.temperature_prev;
			if (c1.temperature_prev < Tmin) Tmin = c1.temperature_prev;
		}
		else if ( (neighbor.second == pore::toPore_S2S) && (gradientType == gradTtype::advection) )
		{
			pore c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);
			
			if (c1.temperature_prev > Tmax) Tmax = c1.temperature_prev;
			if (c1.temperature_prev < Tmin) Tmin = c1.temperature_prev;
		}
		else if (neighbor.second == pore::toCell)
		{
			cell c1 = porecracksys._spheresysList[gridStatus::newGrid].cellsList[neighbor.first];
			
			if (c1.prev_Temperature > Tmax) Tmax = c1.prev_Temperature;
			if (c1.prev_Temperature < Tmin) Tmin = c1.prev_Temperature;
		}
		else if ( (neighbor.second == pore::toBoundary) || (neighbor.second == pore::toConservativeBoundary) )
		{
			if (c0.pBCthermalvalue > Tmax) Tmax = c0.pBCthermalvalue;
			if (c0.pBCthermalvalue < Tmin) Tmin = c0.pBCthermalvalue;
		}
	}
	// ************************************************************************
		
		
	
	
	// ************************************************************************
	// SCALAR VALUES IN VERTEXES OF TRIANGLE C0 *******************************
	Real	Tf = 0.0;
	
	for (int i = 0; i < (int)c0.neighbors.size(); i++)
	{
		std::pair<int, pore::connectType>	neighbor = c0.neighbors[i];
		int									indx = -1;

		
		if (i == neighNo)
		{
			Tf = Tf_check;
			faceVal.push_back(Tf);
			continue;
		}
		
		
		
		if (neighbor.second == pore::toPore)
		{
			pore	c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);
			
			Tf = (c0.temperature_prev + c1.temperature_prev) / 2.0;		
			faceVal.push_back(Tf);
		}
		else if ( (neighbor.second == pore::toPore_S2S) && (gradientType == gradTtype::advection) )
		{
			pore	c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);
			
			Tf = get_Tf_pore_to_pore(c0, c1);
			faceVal.push_back(Tf);
		}
		else if (neighbor.second == pore::toCell)
		{
			cell	c1 = porecracksys._spheresysList[gridStatus::newGrid].cellsList[neighbor.first];

			Tf = get_Tf_in_Interface(c0, c1);
			faceVal.push_back(Tf);
		}
		else if ( (neighbor.second == pore::toBoundary) || (neighbor.second == pore::toConservativeBoundary) )
		{
			indx = getVertexNumberOpositToBoundaryEdge(c0.poreFace, c0.sPointBoundEdge, c0.ePointBoundEdge);
			
			Tf = get_Tf_on_boundary_pore(c0, indx);
			faceVal.push_back(Tf);
		}
	}
	// ************************************************************************

	
	

	// ************************************************************************
	// COMPUTING GRADIENT LIMITER *********************************************
	for (std::vector<Real>::iterator it = faceVal.begin(); it != faceVal.end(); it++)
	{
		Real Tvalue = *it;
		Real val = 0.0;
		
		if ( (Tvalue - c0.temperature_prev) > 0.0)
		{
			val = (Tmax - c0.temperature_prev) / (Tvalue - c0.temperature_prev);
			limiters.push_back(std::min(1.0, val));
		}
		else if ( (Tvalue - c0.temperature_prev) < 0.0)
		{
			val = (Tmin - c0.temperature_prev) / (Tvalue - c0.temperature_prev);
			limiters.push_back(std::min(1.0, val));
		}
		else
			limiters.push_back(1.0);
	}

	if ((int)limiters.size() > 0)
		limiter = *(std::min_element(limiters.begin(), limiters.end()));
	else
		limiter = 1.0;
	// ************************************************************************
	
	
	return limiter;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes gradient of scalar variable (temperature) in the center of pore c0
 * 
 * c0			- current pore,
 * mod_c0		- modified pore object,
 * porecracksys	- pore system,
 * _debugFile	- debug file,
 * _opMode		- run mode: run or debug.
 * 
 * Function returns temperature gradient.
 */
Vector3r energySolvers::getScalarGradient_of_T_in_center_of_pore_advection(pore c0, heatPore mod_c0, fluidflowsystem& porecracksys, std::ofstream& _debugFile, int _opMode)
{
	Vector3r		grad(0.0, 0.0, 0.0);
	Real			poreVoume = c0.pVolume;


	

	if (_opMode == runModeType::debugMode)
		_debugFile << "              DEBUG:  Gradient in Pore [" << c0.pNumber << "]\n";
	
	for (int i = 0; i < (int)c0.neighbors.size(); i++)
	{
		std::pair<int, pore::connectType>	neighbor = c0.neighbors[i];
		Real								Tf = 0.0;
		int									indx = -1;
		Vector3r							Af(0.0, 0.0, 0.0);
		Vector3r							faceGrad(0.0, 0.0, 0.0);
		
	
		if (neighbor.second == pore::toPore)
		{
			pore	c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);
			
			// COMPUTE AREA NORMAL VECTOR ***********************************
			Af = mod_c0.getAreaNormalVector(i);
			// **************************************************************
			
			Tf = (c0.temperature_prev + c1.temperature_prev) / 2.0;
			faceGrad = Tf * Af;
			grad += faceGrad;
			
			
			if (_opMode == runModeType::debugMode)
				_debugFile << "                         Face : pore-to-pore : no " << c1.pNumber << "\n";
		}
		else if (neighbor.second == pore::toPore_S2S)
		{
			pore	c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);
			
			// COMPUTE AREA NORMAL VECTOR ***********************************
			Af = mod_c0.getAreaNormalVector(i);
			
			{
				poreconnects	duct;
				Vector3r		ductVector(0.0, 0.0, 0.0);
				
				for (int j = 0; j < (int)c0.ductsList.size(); j++)
				{
					duct = porecracksys._poresysList[gridStatus::newGrid].getConnectionAccess(c0.ductsList[j]);
					
					if ( ((duct.chUPconnect == c0.pNumber) && (duct.chDOWNconnect == c1.pNumber)) ||
						((duct.chDOWNconnect == c0.pNumber) && (duct.chUPconnect == c1.pNumber)) )
						break;
				}
				
				if ( (duct.chUPconnect == c0.pNumber) && (duct.chDOWNconnect == c1.pNumber) )
					ductVector = Vector3r(c1.gravityCenter[0] - c0.gravityCenter[0], c1.gravityCenter[1] - c0.gravityCenter[1], 0.0);
				else
					ductVector = Vector3r(c0.gravityCenter[0] - c1.gravityCenter[0], c0.gravityCenter[1] - c1.gravityCenter[1], 0.0);
				
				ductVector.normalize();
				
				Af = fabs(Af.norm()) * ductVector;
			}
			// **************************************************************
			
			Tf = get_Tf_pore_to_pore(c0, c1);
			faceGrad = Tf * Af;
			grad += faceGrad;

			
			if (_opMode == runModeType::debugMode)
				_debugFile << "                         Face : pore-to-pore-S2S : no " << c1.pNumber << "\n";
		}
		else if (neighbor.second == pore::toCell)
		{
			cell	c1 = porecracksys._spheresysList[gridStatus::newGrid].cellsList[neighbor.first];
			
			// COMPUTEE AREA NORMAL VECTOR ***********************************
			Af = mod_c0.getAreaNormalVector(i);
			// **************************************************************
				
			Tf = get_Tf_in_Interface(c0, c1);
			faceGrad = Tf * Af;
			grad += faceGrad;
			
			
			if (_opMode == runModeType::debugMode)
				_debugFile << "                         Face : pore-to-cell : no " << c1.cellNumb << "\n";
		}
		else if ( (neighbor.second == pore::toBoundary) || (neighbor.second == pore::toConservativeBoundary) )
		{
			if (c0.isOnEdge)
				indx = getVertexNumberOpositToBoundaryEdge(c0.poreFace, c0.sPointBoundEdge, c0.ePointBoundEdge);

			if (indx == -1)
				halt_on_error("neighbor position (boundary) in the pore hasn't been found");

			
			// COMPUTEE AREA NORMAL VECTOR ***********************************
			Af = mod_c0.getAreaNormalVector(i);
			// **************************************************************
			
			Tf = get_Tf_on_boundary_pore(c0, indx);
			faceGrad = Tf * Af;
			grad += faceGrad;

			
			if (_opMode == runModeType::debugMode)
			{
				if (neighbor.second == pore::toBoundary)
					_debugFile << "                         Face : pore-to-boundary\n";
				else
					_debugFile << "                         Face : pore-to-toConservativeBoundary\n";
			}
		}
		
		
		if (_opMode == runModeType::debugMode)
		{
			_debugFile << "                         Af(x)             = " << Af[0] << ",   Af(y) = " << Af[1] << "\n";
			_debugFile << "                         Tf                = " << Tf << "\n";
			_debugFile << "                         Grad on face (x)  = " << faceGrad[0] << ",     (y) = " << faceGrad[1] << "\n";
			_debugFile << "                         -----------------------------------------------------\n";
		}
	}

	
	
	if (_opMode == runModeType::debugMode)
		_debugFile << "                         Sum of grads (x)  = " << grad[0] << ",     (y) = " << grad[1] << "\n";

	
	grad = (1.0/poreVoume) * grad;
	
	
	if (_opMode == runModeType::debugMode)
		_debugFile << "                         Grad in pore (x)  = " << grad[0] << ",     (y) = " << grad[1] << "\n\n";

	
	return grad;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes gradient of scalar variable (temperature) in the center of pore c0
 * 
 * c0			- current pore,
 * porecracksys	- pore system.
 * 
 * Function returns temperature gradient.
 */
Vector3r energySolvers::getScalarGradient_of_T_in_center_of_pore_diffusion(pore c0, fluidflowsystem& porecracksys)
{
	Vector3r			grad(0.0, 0.0, 0.0);
	Real				poreVoume = c0.pVolume;
	Face_handle_2D		face_c0 = c0.poreFace;



	for (int i = 0; i < (int)c0.neighbors.size(); i++)
	{
		std::pair<int, pore::connectType>	neighbor = c0.neighbors[i];
		Real								Tf = 0.0;
		int									indx = -1;
		Vector3r							Af(0.0, 0.0, 0.0);
		Vector3r							faceGrad(0.0, 0.0, 0.0);
		

		if (neighbor.second == pore::toPore_S2S) continue;
		
		if (neighbor.second == pore::toPore)
		{
			pore				c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);
			Face_handle_2D		face_c1 = c1.poreFace;


			indx = getVertexNumberOpositToCommonEdge(face_c0, face_c1);

			if (indx == -1)
			{
				std::cerr << "\nCRITICAL ERROR:   In object Heat Transfer solver, for declared to-pore connection, index pointing to edge hasn't been found. Pore (" << c0.pNumber << ").\n";
				
				waitForKeyboard();
				exit(1);
			}
			
			// COMPUTEE AREA NORMAL VECTOR ***********************************
			Af = getAreaNormalVector(c0.poreFace, indx);
			// **************************************************************
			
			Tf = (c0.temperature_prev + c1.temperature_prev) / 2.0;
			faceGrad = Tf * Af;
			grad += faceGrad;
		}
		else if (neighbor.second == pore::toCell)
		{
			cell				c1 = porecracksys._spheresysList[gridStatus::newGrid].cellsList[neighbor.first];
			Face_handle_2D		face_c1 = c1.cellFace;

			indx = getVertexNumberOpositToCommonEdge(face_c0, face_c1);

			if (indx == -1)
			{
				std::cerr << "\nCRITICAL ERROR:   In object Heat Transfer solver, for declared to-cell connection, index pointing to edge hasn't been found. Pore (" << c0.pNumber << ").\n";
				
				waitForKeyboard();
				exit(1);
			}
			
			// COMPUTEE AREA NORMAL VECTOR ***********************************
			Af = getAreaNormalVector(c0.poreFace, indx);
			// **************************************************************
				
			Tf = get_Tf_in_Interface(c0, c1);
			faceGrad = Tf * Af;
			grad += faceGrad;
		}
		else if ( (neighbor.second == pore::toBoundary) || (neighbor.second == pore::toConservativeBoundary) )
		{
			if (c0.isOnEdge)
				indx = getVertexNumberOpositToBoundaryEdge(c0.poreFace, c0.sPointBoundEdge, c0.ePointBoundEdge);

			if (indx == -1)
			{
				std::cerr << "\nCRITICAL ERROR:   In object Heat Transfer solver, for declared to-boundary (or toConservativeBoundary) connection, boundary hasn't been found. Pore (" << c0.pNumber << ").\n";
				
				waitForKeyboard();
				exit(1);
			}
			
			// COMPUTEE AREA NORMAL VECTOR ***********************************
			Af = getAreaNormalVector(c0.poreFace, indx);
			// **************************************************************
			
			Tf = get_Tf_on_boundary_pore(c0, indx);
			faceGrad = Tf * Af;
			grad += faceGrad;
		}
	}

	grad = (1.0/poreVoume) * grad;
	
	
	return grad;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes gradient of scalar variable (temperature) in the center of pore c0
 * 
 * c0			- current pore,
 * porecracksys	- cell system.
 * 
 * Function returns temperature gradianet.
 */
Vector3r energySolvers::getScalarGradient_of_T_in_center_of_cell(cell c0, fluidflowsystem& porecracksys)
{
	Vector3r		grad(0.0, 0.0, 0.0);
	Face_handle_2D	face_c0 = c0.cellFace;

	
	
	for (int i = 0; (int)c0.neighbors.size() < 3; i++)
	{
		std::pair<int, cell::cType>		neighbor = c0.neighbors[i];
		Vector3r						Af(0.0, 0.0, 0.0);
		Real							Tf = 0.0;
		int								indx = -1;
		

		if (neighbor.second == cell::toCell)
		{
			cell				c1 = porecracksys._spheresysList[gridStatus::newGrid].cellsList[neighbor.first];
			Face_handle_2D		face_c1 = c1.cellFace;

			
			indx = getVertexNumberOpositToCommonEdge(face_c0, face_c1);
			
			if (indx == -1)
				halt_on_error("neighbor position in the cell hasn't been found");

			
			// COMPUTEE AREA NORMAL VECTOR ***********************************
			Af = getAreaNormalVector(face_c0, indx);
			// **************************************************************
			
			Tf = get_Tf_between_2_cells(c0, c1);
			grad += Tf * Af;
		}
		else if (neighbor.second == cell::toPore)
		{
			pore c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);
			Face_handle_2D		face_c1 = c1.poreFace;

			indx = getVertexNumberOpositToCommonEdge(face_c0, face_c1);
			
			if (indx == -1)
				halt_on_error("neighbor position in the cell hasn't been found");

			
			// COMPUTEE AREA NORMAL VECTOR ***********************************
			Af = getAreaNormalVector(face_c0, indx);
			// **************************************************************
				
			Tf = get_Tf_in_Interface(c1, c0);
			grad += Tf * Af;
		}
		else if (neighbor.second == cell::toBoundary)
		{
			if (c0.isOnEdge)
				indx = getVertexNumberOpositToBoundaryEdge(face_c0, c0.sPointBoundEdge, c0.ePointBoundEdge);
			
			if (indx == -1)
				halt_on_error("neighbor position (boundary) in the cell hasn't been found");

			
			// COMPUTEE AREA NORMAL VECTOR ***********************************
			Af = getAreaNormalVector(face_c0, indx);
			// **************************************************************
			
			Tf = get_Tf_on_boundary_cell(c0, indx);
			grad += Tf * Af;
		}
	}
	

	grad = (1.0/c0.cellVolume) * grad;
	
	
	return grad;
}

/* END OF FUNCTIONS TO COMPUTE SCALAR GRADIENT **************************************************/
/* **********************************************************************************************/





/* **********************************************************************************************/
/* FUNCTIONS TO COMPUTE DIFFUSIVE FLUX AT FACE **************************************************/

/*
 * HOMOGENEOUS FLUID
 * Function computes diffusive Flux between cell c0 and cell c1
 * 
 * c0			- current cell,
 * c1			- adjucent cell,
 * porecracksys	- grid.
 * 
 * Function returns diffusive Flux.
 */
Real energySolvers::diffusiveFlux_cell_to_cell(cell c0, cell c1, fluidflowsystem& porecracksys)
{
	Real				diffFlux = 0.0;
	Real				T0 = c0.prev_Temperature;
	Real				ds = distance_between_cells_centers(c0, c1);
	Vector3r			Af(0.0, 0.0, 0.0);
	Vector3r			es_vector(0.0, 0.0, 0.0);
	Vector3r			avgGrad_T(0.0, 0.0, 0.0);
	Real				dT = 0.0;
	Face_handle_2D		face_c0 = c0.cellFace;
	Face_handle_2D		face_c1 = c1.cellFace;
	int					indx = getVertexNumberOpositToCommonEdge(face_c0, face_c1);
	Real				T1 = c1.prev_Temperature;
	
	
	if (indx == -1)
		halt_on_error("neighbor position in the cell hasn't been found");
	

	Af = getAreaNormalVector(c0.cellFace, indx);
	
	es_vector[0] = c1.gravityCenter[0] - c0.gravityCenter[0];
	es_vector[1] = c1.gravityCenter[1] - c0.gravityCenter[1];
	es_vector[2] = 0.0;

	es_vector.normalize();
	avgGrad_T = 0.5 * (getScalarGradient_of_T_in_center_of_cell(c0, porecracksys) + getScalarGradient_of_T_in_center_of_cell(c1, porecracksys));
	

	dT = T1 - T0;
	
	if (Af.dot(es_vector) == 0.0)
		diffFlux = c0.lambda * avgGrad_T.dot(Af);
	else
		diffFlux = c0.lambda * (dT / ds) * ( Af.dot(Af)/Af.dot(es_vector) ) + c0.lambda * ( avgGrad_T.dot(Af) - avgGrad_T.dot(es_vector) * (Af.dot(Af)/Af.dot(es_vector)) );

	
	return diffFlux;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes diffusive Flux between pore c0 and pore c1
 * 
 * c0			- current pore,
 * c1			- adjucent pore,
 * porecracksys	- grid.
 * 
 * Function returns diffusive Flux.
 */
Real energySolvers::diffusiveFlux_pore_to_pore(pore c0, pore c1, fluidflowsystem& porecracksys)
{
	Face_handle_2D		face_c0 = c0.poreFace;
	Face_handle_2D		face_c1 = c1.poreFace;
	int					indx = getVertexNumberOpositToCommonEdge(face_c0, face_c1);

	if (indx == -1)
		halt_on_error("neighbor position in the pore hasn't been found");


	Real				diffFlux = 0.0;
	Real				T0 = c0.temperature_prev;
	Real				T1 = c1.temperature_prev;
	Real				ds = distance_between_pore_centers(c0, c1);
	Vector3r			Af(0.0, 0.0, 0.0);
	Vector3r			es_vector(0.0, 0.0, 0.0);
	Vector3r			avgGrad_T(0.0, 0.0, 0.0);
	Vector3r			grad_T_c0(0.0, 0.0, 0.0);
	Vector3r			grad_T_c1(0.0, 0.0, 0.0);
	Real				dT = 0.0;


	
	Af = getAreaNormalVector(c0.poreFace, indx);
	
	es_vector[0] = c1.gravityCenter[0] - c0.gravityCenter[0];
	es_vector[1] = c1.gravityCenter[1] - c0.gravityCenter[1];
	es_vector[2] = 0.0;

	es_vector.normalize();
	
	grad_T_c0 = getScalarGradient_of_T_in_center_of_pore_diffusion(c0, porecracksys);
	grad_T_c1 = getScalarGradient_of_T_in_center_of_pore_diffusion(c1, porecracksys);
	avgGrad_T = 0.5 * (grad_T_c0 + grad_T_c1);
	
	dT = T1 - T0;
	
	if (Af.dot(es_vector) == 0.0)
		diffFlux = c0.eff_lambda * avgGrad_T.dot(Af);
	else
		diffFlux = c0.eff_lambda * (dT / ds) * ( Af.dot(Af)/Af.dot(es_vector) ) + c0.eff_lambda * ( avgGrad_T.dot(Af) - avgGrad_T.dot(es_vector) * (Af.dot(Af)/Af.dot(es_vector)) );
	

	return diffFlux;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes diffusive Flux between pore c0 and boundary
 * 
 * c0			- current pore,
 * porecracksys	- grid.
 * 
 * Function returns diffusive Flux.
 */
Real energySolvers::diffusiveFlux_pore_to_boundary(pore c0, fluidflowsystem& porecracksys)
{
	int					indx = -1;
	Face_handle_2D		face_c0 = c0.poreFace;
	
	if (c0.isOnEdge)
		indx = getVertexNumberOpositToBoundaryEdge(c0.poreFace, c0.sPointBoundEdge, c0.ePointBoundEdge);
	
	if (indx == -1)
		halt_on_error("neighbor position (boundary or toConservativeBoundary) in the pore hasn't been found");

	
	Real				diffFlux = 0.0;
	Real				T0 = c0.temperature_prev;
	Real				Tf = get_Tf_on_boundary_pore(c0, indx);
	Real				ds = 0.0;
	Vector3r			Af(0.0, 0.0, 0.0);
	Vector3r			es_vector(0.0, 0.0, 0.0);
	Vector3r			avgGrad_T(0.0, 0.0, 0.0);
	Vector3r			bound_ctr(0.0, 0.0, 0.0);
	Real				dT = 0.0;
	Point_2D			sp = face_c0->vertex(face_c0->ccw(indx))->point();
	Point_2D			ep = face_c0->vertex(face_c0->cw(indx))->point();
	
	

	bound_ctr[0] = (sp.x() + ep.x()) / 2.0;
	bound_ctr[1] = (sp.y() + ep.y()) / 2.0;
	bound_ctr[2] = 0.0;
	
	Af = getAreaNormalVector(c0.poreFace, indx);
	ds = distance_between_pore_center_and_edge(c0, indx);
	
	es_vector[0] = bound_ctr[0] - c0.gravityCenter[0];
	es_vector[1] = bound_ctr[1] - c0.gravityCenter[1];
	es_vector[2] = 0.0;

	es_vector.normalize();
	
	avgGrad_T = getScalarGradient_of_T_in_center_of_pore_diffusion(c0, porecracksys);
	
	dT = Tf - T0; 
	
	
	if (Af.dot(es_vector) == 0.0)
		diffFlux = c0.eff_lambda * avgGrad_T.dot(Af);
	else
		diffFlux = c0.eff_lambda * (dT / ds) * ( Af.dot(Af)/Af.dot(es_vector) ) + c0.eff_lambda * ( avgGrad_T.dot(Af) - avgGrad_T.dot(es_vector) * (Af.dot(Af)/Af.dot(es_vector)) );
	
	
	return diffFlux;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes diffusive Flux between cell c0 and boundary
 * 
 * c0			- current cell,
 * porecracksys	- grid.
 * 
 * Function returns diffusive Flux.
 */
Real energySolvers::diffusiveFlux_cell_to_boundary(cell c0, fluidflowsystem& porecracksys)
{
	Real				diffFlux = 0.0;
	Real				T0 = c0.prev_Temperature;
	int					indx = -1;
	Face_handle_2D		face_c0 = c0.cellFace;
	
	if (c0.isOnEdge)
		indx = getVertexNumberOpositToBoundaryEdge(c0.cellFace, c0.sPointBoundEdge, c0.ePointBoundEdge);
	
	if (indx == -1)
		halt_on_error("neighbor position (boundary) in the cell hasn't been found");

	
	Real				Tf = get_Tf_on_boundary_cell(c0, indx);
	Real				ds = 0.0;
	Vector3r			Af(0.0, 0.0, 0.0);
	Vector3r			es_vector(0.0, 0.0, 0.0);
	Vector3r			avgGrad_T(0.0, 0.0, 0.0);
	Vector3r			bound_ctr(0.0, 0.0, 0.0);
	Real				dT = 0.0;
	Point_2D			sp = face_c0->vertex(face_c0->ccw(indx))->point();
	Point_2D			ep = face_c0->vertex(face_c0->cw(indx))->point();
	
	

	bound_ctr[0] = (sp.x() + ep.x()) / 2.0;
	bound_ctr[1] = (sp.y() + ep.y()) / 2.0;
	bound_ctr[2] = 0.0;
	
	Af = getAreaNormalVector(c0.cellFace, indx);
	ds = distance_between_cell_center_and_edge(c0, indx);
	
	es_vector[0] = bound_ctr[0] - c0.gravityCenter[0];
	es_vector[1] = bound_ctr[1] - c0.gravityCenter[1];
	es_vector[2] = 0.0;

	es_vector.normalize();
	
	avgGrad_T = getScalarGradient_of_T_in_center_of_cell(c0, porecracksys);
	
	dT = Tf - T0;
	
	
	if (Af.dot(es_vector) == 0.0)
		diffFlux = c0.lambda * avgGrad_T.dot(Af);
	else
		diffFlux = c0.lambda * (dT / ds) * ( Af.dot(Af)/Af.dot(es_vector) ) + c0.lambda * ( avgGrad_T.dot(Af) - avgGrad_T.dot(es_vector) * (Af.dot(Af)/Af.dot(es_vector)) );
	

	return diffFlux;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes diffusive Flux between pore c0 and solid cell
 * 
 * c0			- current pore,
 * c1			- adjacent cell in solid,
 * porecracksys	- grid.
 * 
 * Function returns diffusive Flux.
 */
Real energySolvers::diffusiveFlux_pore_to_cell(pore c0, cell c1, fluidflowsystem& porecracksys)
{
	Face_handle_2D		face_c0 = c0.poreFace;
	Face_handle_2D		face_c1 = c1.cellFace;
	int					indx = getVertexNumberOpositToCommonEdge(face_c0, face_c1);
	
	if (indx == -1)
		halt_on_error("neighbor position in the pore hasn't been found");

	
	Real				diffFlux = 0.0;
	Real				T0 = c0.temperature_prev;
	Real				Tf = get_Tf_in_Interface(c0, c1);
	Real				ds = 0.0;
	Vector3r			Af(0.0, 0.0, 0.0);
	Vector3r			es_vector(0.0, 0.0, 0.0);
	Vector3r			avgGrad_T(0.0, 0.0, 0.0);
	Vector3r			bound_ctr(0.0, 0.0, 0.0);
	Real				dT  = 0.0;
	Point_2D			sp = face_c0->vertex(face_c0->ccw(indx))->point();
	Point_2D			ep = face_c0->vertex(face_c0->cw(indx))->point();
	
	

	bound_ctr[0] = (sp.x() + ep.x()) / 2.0;
	bound_ctr[1] = (sp.y() + ep.y()) / 2.0;
	bound_ctr[2] = 0.0;
	
	Af = getAreaNormalVector(c0.poreFace, indx);
	ds = distance_between_pore_center_and_edge(c0, indx);
	
	es_vector[0] = bound_ctr[0] - c0.gravityCenter[0];
	es_vector[1] = bound_ctr[1] - c0.gravityCenter[1];
	es_vector[2] = 0.0;

	es_vector.normalize();
	
	avgGrad_T = getScalarGradient_of_T_in_center_of_pore_diffusion(c0, porecracksys);
	
	dT = Tf - T0;
	
	
	if (Af.dot(es_vector) == 0.0)
		diffFlux = c0.eff_lambda * avgGrad_T.dot(Af);
	else
		diffFlux = c0.eff_lambda * (dT / ds) * ( Af.dot(Af)/Af.dot(es_vector) ) + c0.eff_lambda * ( avgGrad_T.dot(Af) - avgGrad_T.dot(es_vector) * (Af.dot(Af)/Af.dot(es_vector)) );
	
	
	return diffFlux;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes diffusive Flux between solid cell c0 and pore
 * 
 * c0			- current cell,
 * c1			- adjacent pore,
 * porecracksys	- grid.
 * 
 * Function returns diffusive Flux.
 */
Real energySolvers::diffusiveFlux_cell_to_pore(cell c0, pore c1, fluidflowsystem& porecracksys)
{
	Real				diffFlux = 0.0;
	Real				T0 = c0.prev_Temperature;
	Face_handle_2D		face_c0 = c0.cellFace;
	Face_handle_2D		face_c1 = c1.poreFace;
	int					indx = getVertexNumberOpositToCommonEdge(face_c0, face_c1);
	
	if (indx == -1)
		halt_on_error("neighbor position in the cell hasn't been found");

	
	Real				Tf = get_Tf_in_Interface(c1, c0);
	Real				ds = 0.0;
	Vector3r			Af(0.0, 0.0, 0.0);
	Vector3r			es_vector(0.0, 0.0, 0.0);
	Vector3r			avgGrad_T(0.0, 0.0, 0.0);
	Vector3r			bound_ctr(0.0, 0.0, 0.0);
	Real				dT  = 0.0;
	Point_2D			sp = face_c0->vertex(face_c0->ccw(indx))->point();
	Point_2D			ep = face_c0->vertex(face_c0->cw(indx))->point();
	
	

	bound_ctr[0] = (sp.x() + ep.x()) / 2.0;
	bound_ctr[1] = (sp.y() + ep.y()) / 2.0;
	bound_ctr[2] = 0.0;
	
	Af = getAreaNormalVector(c0.cellFace, indx);
	ds = distance_between_cell_center_and_edge(c0, indx);
	
	es_vector[0] = bound_ctr[0] - c0.gravityCenter[0];
	es_vector[1] = bound_ctr[1] - c0.gravityCenter[1];
	es_vector[2] = 0.0;

	es_vector.normalize();
	
	
	avgGrad_T = getScalarGradient_of_T_in_center_of_cell(c0, porecracksys);

	dT = Tf - T0;
	
	if (Af.dot(es_vector) == 0.0)
		diffFlux = c0.lambda * avgGrad_T.dot(Af);
	else
		diffFlux = c0.lambda * (dT / ds) * ( Af.dot(Af)/Af.dot(es_vector) ) + c0.lambda * ( avgGrad_T.dot(Af) - avgGrad_T.dot(es_vector) * (Af.dot(Af)/Af.dot(es_vector)) );
	
	
	return diffFlux;
}

/* END OF FUNCTIONS TO COMPUTE DIFFUSIVE FLUX AT FACE *******************************************/
/* **********************************************************************************************/






/* **********************************************************************************************/
/* FUNCTIONS TO COMPUTE ADVECTIVE FLUX AT FACE **************************************************/

/*
 * HOMOGENEOUS FLUID
 * Function computes advective flux through the face pointed by indx (Advective term of energy equation).
 * 
 * c0			- current pore,
 * neigh_pos	- index of neighbor in the list,
 * porecracksys	- grid,
 * ftools		- object with different tools,
 * heatpores	- list of modified pores objects,
 * _opMode		- run mode: run or debug.
 * _debugFile	- debug file.
 * 
 * 
 * Function returns advective flux.
 */
Real energySolvers::getAdvectiveFlux(pore c0, heatPore& mod_c0, int neigh_pos, fluidflowsystem& porecracksys, flowTools& ftools, std::vector< heatPore >& heatpores, int _opMode, std::ofstream& _debugFile)
{
	Vector3r							areaNormVect(0.0, 0.0, 0.0);
	std::pair<int, pore::connectType>	neighbor = c0.neighbors[neigh_pos];
	energySolvers::flowdirType			flowDirection = energySolvers::from_c0;
	Real								ro_f_c0 = c0.alfaP_prev * c0.ro_P_prev + c0.alfaQ_prev * c0.ro_Q_prev;
	Real								cp_eff_c0 = c0.alfaP_prev * c0.gas_cp + c0.alfaQ_prev * c0.liquid_cp;
	Real								ro_f = 0.0;
	Real								Tf = 0.0;
	Real								Tf_first = 0.0;
	Vector3r							vf(0.0, 0.0, 0.0);
	Vector3r							gradTf(0.0, 0.0, 0.0);
	Vector3r							vector_dr(0.0, 0.0, 0.0);
	Real								flux = 0.0;
	Vector3r							fluxVector_vf(0.0, 0.0, 0.0);
	Face_handle_2D						face_c0 = c0.poreFace;
	int									indx_c0 = -1;
	int									indx_c1 = -1;
	Real								gradLimiter = 1.0;
	int									reversed_neigh_pos = -1;


	
	// COMPUTE VELOCITY VECTOR THROUGH FACE *************************
	if (neighbor.second == pore::toPore)
	{
		pore			c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);
		Face_handle_2D	face_c1 = c1.poreFace;
		Real			cp_eff_c1 = c1.alfaP_prev * c1.gas_cp + c1.alfaQ_prev * c1.liquid_cp;
		Real			cp_f = (cp_eff_c0 + cp_eff_c1) / 2.0;
		

		
		flowDirection = getFlowDirection(c0, c1);
		
		indx_c0 = getVertexNumberOpositToCommonEdge(face_c0, face_c1);
		if (indx_c0 == -1)
			halt_on_error("neighbor position in the pore hasn't been found");

		
		indx_c1 = getVertexNumberOpositToCommonEdge(face_c1, face_c0);
		if (indx_c1 == -1)
			halt_on_error("neighbor position in the pore hasn't been found");
		

		
		if (flowDirection == energySolvers::from_c0)
		{
			vf = getVelocityVector_vf_T2T(c0, c1, porecracksys, indx_c0, mod_c0, neigh_pos);
			
			// OBLICZANIE TEMPERATURY face W OPARCIU O GRADIENT TEMPERATURY W KOMÓRCE c0 ***********************************
			gradTf = getScalarGradient_of_T_in_center_of_pore_advection(c0, mod_c0, porecracksys, _debugFile, _opMode);
			vector_dr = mod_c0.getVector_dr(neigh_pos);
			
			Tf_first = c0.temperature_prev + gradTf.dot(vector_dr);
			gradLimiter = getGradientLimiter_pore_temperature(c0, porecracksys, Tf_first, neigh_pos, gradTtype::advection);
			
			Tf = c0.temperature_prev + gradLimiter * gradTf.dot(vector_dr);
			// *************************************************************************************************************
			// lub
			// OBLICZANIE TEMPERATURY face WPROST JAKO ŚREDNIA ARYTMETYCZNA W KOMÓRCE c0 i c1 ******************************
			//Tf = get_Tf_pore_to_pore(c0, c1);
			// *************************************************************************************************************
			
			
			std::pair<Real, Real>	ret = ftools.getFluidPhasesDensities(c0.pPressure_prev, Tf);
			Real					newGasRo = 0.0;
			Real					newLiquidRo = 0.0;

			newGasRo = ret.first;
			newLiquidRo = ret.second;
			
			ro_f = c0.alfaP_prev * newGasRo + c0.alfaQ_prev * newLiquidRo;
		}
		else if (flowDirection == energySolvers::to_c0)
		{
			heatPore mod_c1;
			
			reversed_neigh_pos = getNeighbor_pos(c0, c1, pore::toPore);
			if (reversed_neigh_pos == -1)
				halt_on_error("neighbor position in the adjacent pore hasn't been found");

			
			mod_c1 = heatpores[c1.pNumber];
			
			vf = getVelocityVector_vf_T2T(c1, c0, porecracksys, indx_c1, mod_c1, reversed_neigh_pos);
			
			// OBLICZANIE TEMPERATURY face W OPARCIU O GRADIENT TEMPERATURY W KOMÓRCE c1 ***********************************
			gradTf = getScalarGradient_of_T_in_center_of_pore_advection(c1, mod_c1, porecracksys, _debugFile, _opMode);
			vector_dr = mod_c1.getVector_dr(reversed_neigh_pos);
			
			Tf_first = c1.temperature_prev + gradTf.dot(vector_dr);
			
			gradLimiter = getGradientLimiter_pore_temperature(c1, porecracksys, Tf_first, reversed_neigh_pos, gradTtype::advection);
			
			Tf = c1.temperature_prev + gradLimiter * gradTf.dot(vector_dr);
			// *************************************************************************************************************
			// lub
			// OBLICZANIE TEMPERATURY face WPROST JAKO ŚREDNIA ARYTMETYCZNA W KOMÓRCE c0 i c1 ******************************
			//Tf = get_Tf_pore_to_pore(c0, c1);
			// *************************************************************************************************************
			
			
			std::pair<Real, Real>	ret = ftools.getFluidPhasesDensities(c1.pPressure_prev, Tf);
			Real					newGasRo = 0.0;
			Real					newLiquidRo = 0.0;

			newGasRo = ret.first;
			newLiquidRo = ret.second;
			
			ro_f = c1.alfaP_prev * newGasRo + c1.alfaQ_prev * newLiquidRo;
		}
		
		
		areaNormVect = mod_c0.getAreaNormalVector(neigh_pos);

		
		fluxVector_vf = ro_f * vf * cp_f * (Tf - fluidRefrenceTemperature);
		flux = fluxVector_vf.dot(areaNormVect);
		
		if (_opMode == runModeType::debugMode)
		{
			_debugFile << "                    Connect. type :   pore-to-pore " << c1.pNumber << "\n";
			_debugFile << "                    flow direct. : " << ((flowDirection == energySolvers::from_c0) ? "from c0" : "to c0") << ",   Tf = " << Tf << " K\n";
			_debugFile << "                    Tf_fir  " << Tf_first << " K\n";
			_debugFile << "                    vf(x) = " << vf[0] << ",   vf(y) = " << vf[1] << "\n";
			_debugFile << "                    dr(x) = " << vector_dr[0] << ",   dr(y) = " << vector_dr[1] << "\n";
			_debugFile << "                    af(x) = " << areaNormVect[0] << ",   af(y) = " << areaNormVect[1] << "\n";
			_debugFile << "                    gLim  = " << gradLimiter << "\n";
			_debugFile << "                    gradT = " << gradTf[0] << ",   gradT(y) = " << gradTf[1] << "\n";
			_debugFile << "             flux vect(x) = " << fluxVector_vf[0] << ",   flux vect(y) = " << fluxVector_vf[1] << "\n";
			_debugFile << "                    flux  = " << flux << "\n\n";
		}
	}
	else if (neighbor.second == pore::toPore_S2S)
	{
		pore								c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);
		energySolvers::flowdirType			flowDir;
		poreconnects						duct;
		Real								cp_eff_c1 = c1.alfaP_prev * c1.gas_cp + c1.alfaQ_prev * c1.liquid_cp;
		Real								cp_f = (cp_eff_c0 + cp_eff_c1) / 2.0;
		
		
		boost::tie(vf, flowDir, duct) = getVelocityVector_vf_S2S(c0, c1, porecracksys, mod_c0, neigh_pos, heatpores);
		
		if (flowDir == energySolvers::from_c0)
		{
			// OBLICZANIE TEMPERATURY face W OPARCIU O GRADIENT TEMPERATURY W KOMÓRCE c0 ***********************************
			gradTf = getScalarGradient_of_T_in_center_of_pore_advection(c0, mod_c0, porecracksys, _debugFile, _opMode);
			vector_dr = mod_c0.getVector_dr(neigh_pos);
			
			Tf_first = c0.temperature_prev + gradTf.dot(vector_dr);
			gradLimiter = getGradientLimiter_pore_temperature(c0, porecracksys, Tf_first, neigh_pos, gradTtype::advection);
			
			Tf = c0.temperature_prev + gradLimiter * gradTf.dot(vector_dr);
			// lub
			// OBLICZANIE TEMPERATURY face WPROST JAKO ŚREDNIA ARYTMETYCZNA W KOMÓRCE c0 i c1 ******************************
			//Tf = get_Tf_pore_to_pore(c0, c1);
			// *************************************************************************************************************
			
			
			std::pair<Real, Real>	ret = ftools.getFluidPhasesDensities(c0.pPressure_prev, Tf);
			Real					newGasRo = 0.0;
			Real					newLiquidRo = 0.0;

			newGasRo = ret.first;
			newLiquidRo = ret.second;
			
			ro_f = c0.alfaP_prev * newGasRo + c0.alfaQ_prev * newLiquidRo;
		}
		else if (flowDir == energySolvers::to_c0)
		{
			// OBLICZANIE TEMPERATURY face W OPARCIU O GRADIENT TEMPERATURY W KOMÓRCE c1 ***********************************
			heatPore mod_c1;
			
			reversed_neigh_pos = getNeighbor_pos(c0, c1, pore::toPore_S2S);
			
			
			if (reversed_neigh_pos == -1)
				halt_on_error("neighbor position in the adjacent pore hasn't been found");

			if (c1.neighbors[reversed_neigh_pos].second != pore::toPore_S2S)
				halt_on_error("neighbor position in the adjacent pore is wrong (connection type mismatch)");

			if (c1.neighbors[reversed_neigh_pos].first != c0.pNumber)
				halt_on_error("neighbor position in the adjacent pore is wrong (pore numbers do not correspond)");

			
			mod_c1 = heatpores[c1.pNumber];
			
			gradTf = getScalarGradient_of_T_in_center_of_pore_advection(c1, mod_c1, porecracksys, _debugFile, _opMode);
			vector_dr = mod_c1.getVector_dr(reversed_neigh_pos);
			
			Tf_first = c1.temperature_prev + gradTf.dot(vector_dr);

			gradLimiter = getGradientLimiter_pore_temperature(c1, porecracksys, Tf_first, reversed_neigh_pos, gradTtype::advection);
			
			Tf = c1.temperature_prev + gradLimiter * gradTf.dot(vector_dr);
			// lub
			// OBLICZANIE TEMPERATURY face WPROST JAKO ŚREDNIA ARYTMETYCZNA W KOMÓRCE c0 i c1 ******************************
			//Tf = get_Tf_pore_to_pore(c0, c1);
			// *************************************************************************************************************
			
			
			std::pair<Real, Real>	ret = ftools.getFluidPhasesDensities(c1.pPressure_prev, Tf);
			Real					newGasRo = 0.0;
			Real					newLiquidRo = 0.0;

			newGasRo = ret.first;
			newLiquidRo = ret.second;
			
			ro_f = c1.alfaP_prev * newGasRo + c1.alfaQ_prev * newLiquidRo;
		}

		
		areaNormVect = mod_c0.getAreaNormalVector(neigh_pos);

		fluxVector_vf = ro_f * vf * cp_f * (Tf - fluidRefrenceTemperature);
		flux = fluxVector_vf.dot(areaNormVect);
		
		if (_opMode == runModeType::debugMode)
		{
			_debugFile << "                    Connect. type :   pore-to-pore-S2S " << c1.pNumber << "\n";
			_debugFile << "                    flow direct. : " << ((flowDir == energySolvers::from_c0) ? "from c0" : "to c0") << ",   Tf = " << Tf << " K\n";
			_debugFile << "                    Tf_fir  " << Tf_first << " K\n";
			_debugFile << "                    vf(x) = " << vf[0] << ",   vf(y) = " << vf[1] << "\n";
			_debugFile << "                    dr(x) = " << vector_dr[0] << ",   dr(y) = " << vector_dr[1] << "\n";
			_debugFile << "                    af(x) = " << areaNormVect[0] << ",   af(y) = " << areaNormVect[1] << "\n";
			_debugFile << "                    gLim  = " << gradLimiter << "\n";
			_debugFile << "                    gradT = " << gradTf[0] << ",   gradT(y) = " << gradTf[1] << "\n";
			_debugFile << "             flux vect(x) = " << fluxVector_vf[0] << ",   flux vect(y) = " << fluxVector_vf[1] << "\n";
			_debugFile << "                    flux  = " << flux << "\n\n";
		}
	}
	else if (neighbor.second == pore::toCell)
	{
		cell			c1 = porecracksys._spheresysList[gridStatus::newGrid].cellsList[neighbor.first];
		Face_handle_2D	face_c1 = c1.cellFace;
		Real			hf = get_hf_coefficient(c0);
		
		
		indx_c0 = getVertexNumberOpositToCommonEdge(face_c0, face_c1);
		
		if (indx_c0 == -1)
			halt_on_error("neighbor position in the cell hasn't been found");

		
		Tf = get_Tf_in_Interface(c0, c1);
		
		areaNormVect = mod_c0.getAreaNormalVector(neigh_pos);
		
		flux = hf * (c0.temperature_prev - Tf) * areaNormVect.norm();
		
		if (_opMode == runModeType::debugMode)
		{
			_debugFile << "                    Connect. type :   pore-to-cell " << c1.cellNumb << "\n";
			_debugFile << "                    Tf    = " << Tf << "\n";
			_debugFile << "                    hf    = " << hf << "\n";
			_debugFile << "                    af(x) = " << areaNormVect[0] << ",   af(y) = " << areaNormVect[1] << "\n";
			_debugFile << "                    flux  = " << flux << "\n\n";
		}
	}
	else if ( (neighbor.second == pore::toBoundary) || (neighbor.second == pore::toConservativeBoundary) )
	{
		Real	cp_eff = c0.alfaP_prev * c0.gas_cp + c0.alfaQ_prev * c0.liquid_cp;
		
		
		if (c0.isOnEdge)
			indx_c0 = getVertexNumberOpositToBoundaryEdge(face_c0, c0.sPointBoundEdge, c0.ePointBoundEdge);
		
		if (indx_c0 == -1)
			halt_on_error("neighbor position in the pore hasn't been found");

		
		if ( (c0.thermBCtype == pore::convectiveBC) || (c0.thermBCtype == pore::temperatureBC) )
			Tf = get_Tf_on_boundary_pore(c0, indx_c0);
		else
		{
			gradTf = getScalarGradient_of_T_in_center_of_pore_advection(c0, mod_c0, porecracksys, _debugFile, _opMode);

			vector_dr = mod_c0.getVector_dr(neigh_pos);

			Tf_first = c0.temperature_prev + gradTf.dot(vector_dr);
			gradLimiter = getGradientLimiter_pore_temperature(c0, porecracksys, Tf_first, neigh_pos, gradTtype::advection);

			Tf = c0.temperature_prev + gradLimiter * gradTf.dot(vector_dr);
		}
		
		
		areaNormVect = mod_c0.getAreaNormalVector(neigh_pos);
		
		if (c0.isArtifDuct)
			vf = getVelocityVector_vf_Virtual_T2T(c0, porecracksys, indx_c0, mod_c0, ftools, neigh_pos);
		else
			//vf = c0.eff_velocityVector;
			vf = Vector3r(0.0, 0.0, 0.0);
		
		ro_f = ro_f_c0;
		
		fluxVector_vf = ro_f * vf * cp_eff * (Tf - fluidRefrenceTemperature);
		flux = fluxVector_vf.dot(areaNormVect);
		
		
		if (_opMode == runModeType::debugMode)
		{
			if (neighbor.second == pore::toBoundary)
				_debugFile << "                    Connect. type :   pore-to-boundary\n";
			else
				_debugFile << "                    Connect. type :   pore-to-toConservativeBoundary\n";
			
			_debugFile << "                    Tf    = " << Tf << " K\n";
			_debugFile << "                    Tf_fir  " << Tf_first << " K\n";
			_debugFile << "                    vf(x) = " << vf[0] << ",   vf(y) = " << vf[1] << "\n";
			_debugFile << "                    dr(x) = " << vector_dr[0] << ",   dr(y) = " << vector_dr[1] << "\n";
			_debugFile << "                    af(x) = " << areaNormVect[0] << ",   af(y) = " << areaNormVect[1] << "\n";
			_debugFile << "                    gLim  = " << gradLimiter << "\n";
			_debugFile << "                    gradT = " << gradTf[0] << ",   af(y) = " << gradTf[1] << "\n";
			_debugFile << "             flux vect(x) = " << fluxVector_vf[0] << ",   flux vect(y) = " << fluxVector_vf[1] << "\n";
			_debugFile << "                    flux  = " << flux << "\n\n";
		}
	}
	// **************************************************************

	
	
	return flux;
}

/* **********************************************************************************************/
/* END OF FUNCTIONS TO COMPUTE ADVECTIVE FLUX AT FACE *******************************************/







/* **********************************************************************************************/
/* FUNCTIONS TO COMPUTE DIFFUSIVE FLUX IN PORE/CELL *********************************************/

/*
 * HOMOGENEOUS FLUID
 * Function computes diffusive flux in fluid through the face pointed by indx (Diffusive term of energy equation).
 * 
 * c0			- current pore,
 * indx			- index of neighbor in the list,
 * porecracksys	- grid.
 * 
 * Function returns diffusive flux.
 */
Real energySolvers::getDiffusiveFlux_fluid(pore c0, int indx, fluidflowsystem& porecracksys)
{
	Real								flux = 0.0;
	std::pair<int, pore::connectType>	neighbor = c0.neighbors[indx];


	if (neighbor.second == pore::toPore)
	{
		pore c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);

		flux = diffusiveFlux_pore_to_pore(c0, c1, porecracksys);
	}
	else if (neighbor.second == pore::toCell)
	{
		cell cell_c1 = porecracksys._spheresysList[gridStatus::newGrid].cellsList[neighbor.first];

		flux = diffusiveFlux_pore_to_cell(c0, cell_c1, porecracksys);
	}
	else if ( (neighbor.second == pore::toBoundary) || (neighbor.second == pore::toConservativeBoundary) )
		flux = diffusiveFlux_pore_to_boundary(c0, porecracksys);


	
	return flux;
}


/*
 * HOMOGENEOUS FLUID
 * Function computes diffusive flux in solid cell through the face pointed to by indx (to pore).
 * 
 * c0			- current cell,
 * indx			- index of neighbor in the list,
 * porecracksys	- grid.
 * 
 * Function returns diffusive flux.
 */
Real energySolvers::getDiffusiveFlux_solid(cell c0, int indx, fluidflowsystem& porecracksys)
{
	Real								flux = 0.0;
	std::pair<int, cell::cType>			neighbor = c0.neighbors[indx];


	if (neighbor.second == cell::toCell)
	{
		cell cell_c1 = porecracksys._spheresysList[gridStatus::newGrid].cellsList[neighbor.first];

		flux = diffusiveFlux_cell_to_cell(c0, cell_c1, porecracksys);
	}
	else if (neighbor.second == cell::toPore)
	{
		pore pore_c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);

		flux = diffusiveFlux_cell_to_pore(c0, pore_c1, porecracksys);
	}
	else if (neighbor.second == cell::toBoundary)
	{
		flux = diffusiveFlux_cell_to_boundary(c0, porecracksys);
	}
	
	
	return flux;
}

/* END OF FUNCTIONS TO COMPUTE DIFFUSIVE FLUX IN PORE/CELL **************************************/
/* **********************************************************************************************/







/* **********************************************************************************************/
/* FUNCTIONS TO SMOOTH VALUE OF SCALAR IN CELL/PORE *********************************************/

Real energySolvers::getAvgTemperature_cell(cell c0, fluidflowsystem& porecracksys)
{
	Real	avgTemperature = 0.0;
	Real	sumTemperature = 0.0;
	Real	sumVolume = 0.0;
	
	
	for (int i = 0; i < (int)c0.neighbors.size(); i++)
	{
		std::pair<int, cell::cType>	neighbor = c0.neighbors[i];
		Real						temperature = 0.0;
		Real						volume = 0.0;
		
		if (neighbor.second == cell::toCell)
		{
			cell	c1 = porecracksys._spheresysList[gridStatus::newGrid].cellsList[neighbor.first];

			temperature = c1.prev_Temperature;
			volume = c1.cellVolume;
			
			sumTemperature += temperature * volume;
			sumVolume += volume;
		}
	}
	
	if (sumVolume > 0.0)
		avgTemperature = sumTemperature / sumVolume;
	else
		avgTemperature = initSolidTemperature;
	
	
	return avgTemperature;
}


Real energySolvers::getAvgTemperature_pore(pore c0, fluidflowsystem& porecracksys)
{
	Real	avgTemperature = 0.0;
	Real	sumTemperature = 0.0;
	Real	sumVolume = 0.0;
	
	
	for (int i = 0; i < (int)c0.neighbors.size(); i++)
	{
		std::pair<int, pore::connectType>	neighbor = c0.neighbors[i];
		Real								temperature = 0.0;
		Real								volume = 0.0;
		
		if (neighbor.second == pore::toPore)
		{
			pore	c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);

			temperature = c1.temperature_prev;
			volume = c1.pVolume;
			
			sumTemperature += temperature * volume;
			sumVolume += volume;
		}
		else if (neighbor.second == pore::toPore_S2S)
		{
			pore	c1 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(neighbor.first);

			temperature = c1.temperature_prev;
			volume = c1.pVolume;
			
			sumTemperature += temperature * volume;
			sumVolume += volume;
		}
	}
	
	if (sumVolume > 0.0)
		avgTemperature = sumTemperature / sumVolume;
	else
		avgTemperature = initFluidTemperature;
	
	
	return avgTemperature;
}
/* END OF FUNCTIONS TO SMOOTH VALUE OF SCALAR IN CELL/PORE **************************************/
/* **********************************************************************************************/






/* **********************************************************************************************/
/* MAIN SOLVER IN FLUID *************************************************************************/

/*
 * HOMOGENEOUS FLUID
 * EXPLICIT ENERGY EQUATION SOLVER
 * Function computes energy and temperature in pore at time step n+1 and inserts it to vectorE (energy) and vectorT (temperature)
 * using Equation of State for Ideal Gas, in NON-ISOTHERMAL CONDITIONS:
 * 
 * _opMode		- run mode: run or debug,
 * _debugFile	- debug file,
 * vectorT		- vector with results of temperature computation,
 * vectorE		- vector with results of energy computation,
 * porecracksys	- grid system,
 * _dTime		- current time step,
 * _errorFile	- error file,
 * ftools		- object with different tools,
 * heatpores	- list of modified pores objects,
 * coresNumber	- number of cores,
 * chunkNo		- number of chanks.
 * 
 * 
 * Function returns error status.
 */
flowTools::solMessageType energySolvers::energySolver_in_fluid(int _opMode, std::ofstream& _debugFile, Eigen::VectorXd& vectorT,
								Eigen::VectorXd& vectorE, fluidflowsystem& porecracksys, Real prev_dT,
								Real _dTime, std::ofstream& _errorFile, flowTools& ftools, std::vector< heatPore >& heatpores, int coresNumber, int chunkNo, bool skipTransformation)
{
	flowTools::solMessageType	errRes = flowTools::solveSuccess;
	Real						T_next = 0.0;
	Real						T_prev = 0.0;
	Real						eff_ro_prev = 0.0;
	Real						eff_ro_next = 0.0;
	Real						eff_cp_prev = 0.0;
	Real						eff_cp_next = 0.0;
	Vector3r					eff_flowVect(0.0, 0.0, 0.0);
	Real						eff_mi = 0.0;
	Real						coeff_term_zero = 0.0;
	Real						coeff_term = 0.0;
	Real						coeff_source = 0.0;
	Real						diffusiveFlux = 0.0;
	Real						advectiveFlux = 0.0;
	Real						diffusionSource = 0.0;
	Real						Pr_number = 0.0;
	Real						Re_number = 0.0;
	bool						compAdvectiveTerm = true;
	Real						eff_lambda = 0.0;
	Real						Nu_number = 0.0;
	int							path = -1;
	Real						first_term = 0.0;
	Real						second_term = 0.0;
	Real						third_term = 0.0;
	Real						fourth_term = 0.0;
	Real						fifth_term = 0.0;
	heatPore					mod_pore_c0;
	Real						avgTemperature = 0.0;
	char						buffor[100];
	int							i = 0;
	int							j = 0;
	int							poresNo = 0.0;
	pore						pore_c0;
	

	
	poresNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	
	if (heatEnergyMatPropCurrent)
		type_of_data = dataType::current;
	else
		type_of_data = dataType::previous;
	
	
	
	
	#pragma omp parallel for schedule(dynamic,chunkNo) num_threads(coresNumber > 0 ? min(coresNumber, omp_get_max_threads()) : omp_get_max_threads()) \
								private(j, T_next, T_prev, eff_ro_prev, eff_ro_next, eff_cp_prev, eff_cp_next, eff_flowVect, eff_mi, coeff_term, coeff_source, diffusiveFlux, \
								advectiveFlux, diffusionSource, Pr_number, Re_number, compAdvectiveTerm, eff_lambda, Nu_number, path, coeff_term_zero, \
								first_term, second_term, third_term, fourth_term, fifth_term, mod_pore_c0, avgTemperature, buffor, pore_c0) \
								shared(errRes, _opMode, _debugFile, vectorT, vectorE, porecracksys, prev_dT, _dTime, _errorFile, ftools, heatpores, skipTransformation)
	
	
	for (i = 0; i < poresNo; i++)
	{
		// INIT LOOP VARIABLES ******************************************
		pore_c0 = porecracksys._poresysList[gridStatus::newGrid].getPoreAccess(i);
		errRes = flowTools::solveSuccess;
		T_next = 0.0;
		T_prev = pore_c0.temperature_prev;
		
		if (type_of_data == dataType::previous)
		{
			eff_ro_prev = pore_c0.alfaP_prev * pore_c0.ro_P_prev + pore_c0.alfaQ_prev * pore_c0.ro_Q_prev;
			eff_ro_next = pore_c0.alfaP_prev * pore_c0.ro_P_prev + pore_c0.alfaQ_prev * pore_c0.ro_Q_prev;
			eff_cp_prev = pore_c0.alfaP_prev * pore_c0.gas_cp + pore_c0.alfaQ_prev * pore_c0.liquid_cp;
			eff_cp_next = pore_c0.alfaP_prev * pore_c0.gas_cp + pore_c0.alfaQ_prev * pore_c0.liquid_cp;
			eff_mi = pore_c0.alfaP_prev * gasMi + pore_c0.alfaQ_prev * liquidMi;
		}
		else
		{
			eff_ro_prev = pore_c0.alfaP_prev * pore_c0.ro_P_prev + pore_c0.alfaQ_prev * pore_c0.ro_Q_prev;
			eff_ro_next = pore_c0.alfaP_next * pore_c0.ro_P_next + pore_c0.alfaQ_next * pore_c0.ro_Q_next;
			eff_cp_prev = pore_c0.alfaP_prev * pore_c0.gas_cp + pore_c0.alfaQ_prev * pore_c0.liquid_cp;
			eff_cp_next = pore_c0.alfaP_next * pore_c0.gas_cp + pore_c0.alfaQ_next * pore_c0.liquid_cp;
			eff_mi = pore_c0.alfaP_next * gasMi + pore_c0.alfaQ_next * liquidMi;
		}
		
		eff_lambda = pore_c0.alfaP_prev * pore_c0.gas_lambda + pore_c0.alfaQ_prev * pore_c0.liquid_lambda;
		
		coeff_term_zero = eff_cp_prev * eff_ro_prev / (eff_cp_next * eff_ro_next);
		coeff_term = _dTime / ( (pore_c0.pVolume + pore_c0.dVol) * eff_ro_next * eff_cp_next);
		eff_flowVect = Vector3r(0.0, 0.0, 0.0);
		coeff_source = _dTime / ( eff_ro_next * eff_cp_next);
		diffusiveFlux = 0.0;
		advectiveFlux = 0.0;
		diffusionSource = 0.0;
		Pr_number = 0.0;
		Re_number = 0.0;
		compAdvectiveTerm = true;
		Nu_number = 0.0;
		path = -1;
		first_term = 0.0;
		second_term = 0.0;
		third_term = 0.0;
		fourth_term = 0.0;
		fifth_term = 0.0;
		avgTemperature = 0.0;
		j = 0;
		// **************************************************************


		
		
		// COMPUTE NEXT TIME STEP (n+1) IN PORE ************************
		if (pore_c0.isToSmooth)
		{
			// PORE MUST BE SMOOTHED ***************************************
			if (heatBCinPoreVolume && (pore_c0.thermBCtype == pore::temperatureBC))
				avgTemperature = pore_c0.pBCthermalvalue;
			else
				avgTemperature = getAvgTemperature_pore(pore_c0, porecracksys);

			vectorT[i] = avgTemperature;
			vectorE[i] = eff_cp_next * (avgTemperature - fluidRefrenceTemperature);

			path = 1;
			// **************************************************************
		}
		else
		{
			if (heatBCinPoreVolume && (pore_c0.thermBCtype == pore::temperatureBC))
			{
				T_next = pore_c0.pBCthermalvalue;
					
				vectorT[i] = T_next;
				vectorE[i] = eff_cp_next * (vectorT[i] - fluidRefrenceTemperature);
				
				path = 2;
			}
			else
			{
				// PREPARING DATA **********************************************
				eff_flowVect = pore_c0.eff_velocityVector;

				porecracksys._poresysList[gridStatus::newGrid].setEffLambda(i, eff_lambda);
				pore_c0.eff_lambda = eff_lambda;

				if (fabs(eff_flowVect.norm()) <= minVelocity)
				{
					compAdvectiveTerm = false;
					eff_flowVect = Vector3r(0.0, 0.0, 0.0);
					Re_number = 0.0;
				}
				else
					Re_number = pore_c0.fluidRe;


				Pr_number = eff_cp_next * eff_mi / eff_lambda;


				if (Re_number <= 100)
					// NUSSELT NUMBER ONLY FOR Re <= 100   !!!!!!!!!!
					Nu_number = (7.0 - 10.0*porosity + 5.0*pow(porosity, 2.0)) * (1.0 + 0.1*pow(Re_number, 0.2)*pow(Pr_number, 0.333333333)) +
								(1.33 - 2.19*porosity + 1.15*pow(porosity, 2.0)) * pow(Re_number, 0.7) * pow(Pr_number, 0.333333333);
				else
					// NUSSELT NUMBER ONLY FOR Re > 100   !!!!!!!!!!
					Nu_number = 0.683 * pow(Re_number, 0.466) * pow(Pr_number, 0.333333333);

				porecracksys._poresysList[gridStatus::newGrid].setNu_number(i, Nu_number);
				pore_c0.Nu_number = Nu_number;
				// **************************************************************



				// FIRST TERM IN ENERGY EQUATION ********************************
				first_term = fluidRefrenceTemperature;
				T_next = first_term;
				// **************************************************************



				// SECOND TERM IN ENERGY EQUATION ********************************
				second_term = coeff_term_zero * (T_prev - fluidRefrenceTemperature);
				T_next += second_term;
				// **************************************************************





				// THIRD, DIFFUSIVE TERM IN ENERGY EQUATION ********************
				diffusiveFlux = 0.0;

				// Loop over the faces
				for (j = 0; j < (int)pore_c0.neighbors.size(); j++)
				{
					if (pore_c0.neighbors[j].second != pore::toPore_S2S)
						diffusiveFlux += getDiffusiveFlux_fluid(pore_c0, j, porecracksys);
				}

				third_term = coeff_term * diffusiveFlux;

				T_next += third_term;
				// **************************************************************



				// FOURTH TERM, ENERGY SOURCE OF DIFFUSION ***********************
				diffusionSource = pore_c0.diffusionEnergySource_S2S;
				fourth_term = coeff_source * diffusionSource;

				T_next += fourth_term;
				// **************************************************************



				// FIFTH, ADVECTIVE TERM IN ENERGY EQUATION *********************
				if (compAdvectiveTerm)
				{
					mod_pore_c0 = heatpores[i];
					advectiveFlux = 0.0;

					// Loop over the faces
					if (_opMode == runModeType::debugMode)
						_debugFile << "\n********* DEBUG:       Pore [" << pore_c0.pNumber << "]\n";


					for (j = 0; j < (int)pore_c0.neighbors.size(); j++)
						advectiveFlux += getAdvectiveFlux(pore_c0, mod_pore_c0, j, porecracksys, ftools, heatpores, _opMode, _debugFile);


					if (_opMode == runModeType::debugMode)
					{
						_debugFile << "                    AdFlux= " << advectiveFlux << "\n";
						_debugFile << "********* END DEBUG:   Pore [" << pore_c0.pNumber << "]\n\n";
					}

					fifth_term = coeff_term * advectiveFlux;
					T_next -= fifth_term;
				}
				// **************************************************************



				vectorT[i] = T_next;
				vectorE[i] = eff_cp_next * (vectorT[i] - fluidRefrenceTemperature);


				path = 3;
			}
		}
		// **************************************************************



		// WRITE DEBUG INFO ********************************************
		if (_opMode == runModeType::debugMode)
		{
			sprintf(buffor, "HEAT TRANSFER IN FLUID: pore no.  : %i\n", i); _debugFile << buffor;
			sprintf(buffor, "              New temperature    : %1.20e K\n", vectorT[i]); _debugFile << buffor;
			sprintf(buffor, "              Old temperature    : %1.20e K\n", pore_c0.temperature_prev); _debugFile << buffor;
			sprintf(buffor, "              New energy         : %1.20e J/kg\n", vectorE[i]); _debugFile << buffor;
			sprintf(buffor, "              Old energy         : %1.20e J/kg\n", pore_c0.prev_Energy); _debugFile << buffor;
			sprintf(buffor, "              Eff. pore velocity : %1.20e [m/s]\n", eff_flowVect.norm()); _debugFile << buffor;

			if (path != 1)
			{
				sprintf(buffor, "              Coeff. temp. zero  : %1.20e [s/kg]\n", coeff_term_zero); _debugFile << buffor;
				sprintf(buffor, "              Coeff. diff. term  : %1.20e [s/kg]\n", coeff_term); _debugFile << buffor;
				sprintf(buffor, "              First term         : %1.20e [J/kg]\n", first_term); _debugFile << buffor;
				sprintf(buffor, "              Second term        : %1.20e [J/kg]\n", second_term); _debugFile << buffor;
				sprintf(buffor, "              Third term         : %1.20e [J/kg]\n", third_term); _debugFile << buffor;
				sprintf(buffor, "              Fourth term        : %1.20e [J/kg]\n", fourth_term); _debugFile << buffor;
				sprintf(buffor, "              Fifth term         : %1.20e [J/kg]\n", fifth_term); _debugFile << buffor;
				sprintf(buffor, "              Prandtl number     : %1.20e [-]\n", Pr_number); _debugFile << buffor;
				sprintf(buffor, "              Reynolds number    : %1.20e [-]\n", Re_number); _debugFile << buffor;
				sprintf(buffor, "              Nusselt number     : %1.20e [-]\n", Nu_number); _debugFile << buffor;
				sprintf(buffor, "              Effective cp (new) : %1.20e [-]\n", eff_cp_next); _debugFile << buffor;
				sprintf(buffor, "              Effective ro (new) : %1.20e [-]\n", eff_ro_next); _debugFile << buffor;
				sprintf(buffor, "              Effective lambda   : %1.20e [-]\n", eff_lambda); _debugFile << buffor;
			}

			sprintf(buffor, "              Path               : %s\n", (path == 1 ? "To smooth" : (path == 2 ? "Temperature BC" : "General"))); _debugFile << buffor;
			sprintf(buffor, "              Neighbors          : \n"); _debugFile << buffor;

			for (j = 0; j < (int)pore_c0.neighbors.size(); j++)
			{
				sprintf(buffor, "                                 : no. = %i,   type = %s,   neighnor no. = %i\n", j, 
					(pore_c0.neighbors[j].second == pore::toPore ? "to pore" : (pore_c0.neighbors[j].second == pore::toCell ? "to cell" :
						(pore_c0.neighbors[j].second == pore::toBoundary ? "to boundary" : pore_c0.neighbors[j].second == pore::toPore_S2S ? "pore-to-pore-S2S" : ""))),
						pore_c0.neighbors[j].first);

				_debugFile << buffor;
			}

			_debugFile.flush();
		}
		// **************************************************************
	}
	
	
	return errRes;
}
/* END OF MAIN SOLVER IN FLUID ******************************************************************/
/* **********************************************************************************************/





/* **********************************************************************************************/
/* MAIN SOLVER IN SOLID *************************************************************************/
/*
 * SOLID
 * EXPLICIT ENERGY EQUATION SOLVER
 * Function computes energy and temperature in cell at time step n+1 and inserts it to vectorE (energy) and vectorT (temperature)
 * using Equation of State for Ideal Gas, in NON-ISOTHERMAL CONDITIONS:
 * 
 * _opMode		- run mode: run or debug,
 * _debugFile	- debug file,
 * vectorT		- vector with results of temperature computation,
 * vectorE		- vector with results of energy computation,
 * porecracksys	- grid system,
 * _dTime		- current time step,
 * _errorFile	- error file,
 * ftools		- object with different tools,
 * coresNumber	- number of cores,
 * chunkNo		- number of chanks.
 * 
 * 
 * Function returns error status.
 */
flowTools::solMessageType energySolvers::energySolver_in_solid(int _opMode, std::ofstream& _debugFile, Eigen::VectorXd& vectorT,
								Eigen::VectorXd& vectorE, fluidflowsystem& porecracksys, Real prev_dT,
								Real _dTime, std::ofstream& _errorFile, flowTools& ftools, int coresNumber, int chunkNo, bool skipTransformation)
{
	flowTools::solMessageType	errRes = flowTools::solveSuccess;
	Real						T_next = 0.0;
	Real						T_prev = 0.0;
	Real						ro = 0.0;
	Real						cp = 0.0;
	Real						coeff_diffusive_term = 0.0;
	Real						diffusiveFlux = 0.0;
	Real						avgTemperature = 0.0;
	char						buffor[100];
	int							i = 0;
	int							j = 0;
	int							poresNo = 0;
	int							cellsNo = 0;
	cell						cell_c0;
	int							counter = 0;
	
	
	poresNo = porecracksys._poresysList[gridStatus::newGrid].getPoresNo();
	cellsNo = porecracksys._spheresysList[gridStatus::newGrid].cellsList.size();

	
	
#pragma omp parallel for schedule(dynamic,chunkNo) num_threads(coresNumber > 0 ? min(coresNumber, omp_get_max_threads()) : omp_get_max_threads()) \
								private(j, T_next, T_prev, ro, cp, coeff_diffusive_term, diffusiveFlux, avgTemperature, buffor, counter, cell_c0) \
								shared(errRes, _opMode, _debugFile, vectorT, vectorE, porecracksys, prev_dT, _dTime, _errorFile, ftools, poresNo, skipTransformation)
	
	
	
	for (i = 0; i < cellsNo; i++)
	{
		counter = poresNo + i;
		
		
		// INIT LOOP VARIABLES ******************************************
		cell_c0 = porecracksys._spheresysList[gridStatus::newGrid].cellsList[i];
		errRes = flowTools::solveSuccess;
		T_next = 0.0;
		T_prev = cell_c0.prev_Temperature;
		ro = cell_c0.density;
		cp = cell_c0.cp;
		coeff_diffusive_term = _dTime / ( (cell_c0.cellVolume + cell_c0.dVol) * ro * cp);
		diffusiveFlux = 0.0;
		avgTemperature = 0.0;
		j = 0;
		// **************************************************************


		
		
		if (cell_c0.isToSmooth)
		{
			avgTemperature = getAvgTemperature_cell(cell_c0, porecracksys);

			vectorT[counter] = avgTemperature;
			vectorE[counter] = cp * (avgTemperature - fluidRefrenceTemperature);
		}
		else
		{
			// FIRST TERM IN ENERGY EQUATION ********************************
			T_next = T_prev;
			// **************************************************************



			// SECOND, DIFFUSIVE TERM IN ENERGY EQUATION ********************
			diffusiveFlux = 0.0;

			// Loop over the faces
			for (j = 0; j < (int)cell_c0.neighbors.size(); j++)
				diffusiveFlux += getDiffusiveFlux_solid(cell_c0, j, porecracksys);

			T_next += heatCorrectCoeff * coeff_diffusive_term * diffusiveFlux;
			// **************************************************************


			vectorT[counter] = T_next;
			vectorE[counter] = cp * (vectorT[counter] - fluidRefrenceTemperature);
		}



		if (_opMode == runModeType::debugMode)
		{
			sprintf(buffor, "HEAT TRANSFER IN SOLID: cell no.  : %i\n", i); _debugFile << buffor;
			sprintf(buffor, "              New temperature : %1.20e K\n", vectorT[counter]); _debugFile << buffor;
			sprintf(buffor, "              Old temperature : %1.20e K\n", cell_c0.prev_Temperature); _debugFile << buffor;
			sprintf(buffor, "              New energy      : %1.20e J/kg\n", vectorE[counter]); _debugFile << buffor;
			sprintf(buffor, "              Old energy      : %1.20e J/kg\n", cell_c0.prev_Energy); _debugFile << buffor;
			sprintf(buffor, "              Coeff. term     : %1.20e [s/kg]\n", coeff_diffusive_term); _debugFile << buffor;
			sprintf(buffor, "              Diffusive flux  : %1.20e [J/s]\n", diffusiveFlux); _debugFile << buffor;
			sprintf(buffor, "              Neighbors       : \n"); _debugFile << buffor;

			for (j = 0; j < (int)cell_c0.neighbors.size(); j++)
			{
				sprintf(buffor, "                              : no. = %i,   type = %s,   neighnor no. = %i\n", j, 
					(cell_c0.neighbors[j].second == cell::toCell ? "to cell" : (cell_c0.neighbors[j].second == cell::toPore ? "to pore" : (cell_c0.neighbors[j].second == cell::toBoundary ? "to boundary" : ""))),
					cell_c0.neighbors[j].first); _debugFile << buffor;
			}

			_debugFile.flush();
		}
	}
	
	
	return errRes;
}
/* END OF MAIN SOLVER IN SOLID ******************************************************************/
/* **********************************************************************************************/


} // end of namespace YADE
