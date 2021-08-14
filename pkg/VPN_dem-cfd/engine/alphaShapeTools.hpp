/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/


#ifndef ALPHASHAPETOOLS_HPP
#define ALPHASHAPETOOLS_HPP


#include <limits>
#include <time.h>
#include <gmp.h>
#include <mpfr.h>
#include <thread>
#include <list>

#include <lib/serialization/Serializable.hpp>
#include <core/Body.hpp>

#include <CGAL/Boolean_set_operations_2.h>

#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>
#include <pkg/VPN_dem-cfd/heat/cell.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/engine/searchS2S.hpp>



namespace yade { // Cannot have #include directive inside.


class alphaShapeTools: public Serializable
{
public:
	
	virtual ~alphaShapeTools();
	
	/* PUBLIC MEMBERS *************************************************************************** */
	Real		floatPrec;
	bool		isQuietMode;
	/* ******************************************************************************************** */
	
	
	/* PUBLIC METHODS ***************************************************************************** */
	
	std::set<Point_2D> improveMesh_alpha(
			Alpha_shape_2& TT,
			std::set<std::pair<Face_handle_2D, Body::id_t> >& fcsInsideSpheres2d,
			Real imprvSkewness
			);
	
	std::set<std::pair<Face_handle_2D, Body::id_t> > findAllFacesInsideSpheres_alpha(
			Alpha_shape_2& TT
		  , std::map<Body::id_t , std::vector<Point_2D> >	& points_around_id
		  , std::set<std::pair<Point_2D,Body::id_t> >		& centers_2d
		  , int coresNumber
		  , int chunkNo
		);
	
	std::pair<std::vector<std::set<Face_handle_2D> >,std::set<std::pair<int,int> > > findAllPores_alpha(
		Alpha_shape_2&,
		std::set<std::pair<Face_handle_2D, Body::id_t> >&,
		std::vector< boost::tuple<int, int, Body::id_t, Body::id_t> >&,
		std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >&,
		bool,
		std::ofstream&);
	
	
	boost::tuple<std::vector<Real>, std::vector<Vector3r>,std::set<boost::tuple<Point_2D,int,Real, Point_2D,Point_2D,Point_2D,Face_handle_2D> > >
		calcPoreVolumesCenters_alpha(std::vector<std::set<Face_handle_2D> >&);
	
	boost::tuple<std::vector<Real>, std::vector<Vector3r>,std::set<boost::tuple<Point_2D,int,Real, Point_2D,Point_2D,Point_2D,Face_handle_2D> > >
				calcSphereVolumesCenters_alpha(std::vector<Face_handle_2D>& facesInsideSpheres2d);
	
	std::map<Body::id_t,std::set<boost::tuple<Face_handle_2D,Face_handle_2D,int> > > findAllSphereNeighbors_alpha(
		Alpha_shape_2&
		,std::set<std::pair<Face_handle_2D, Body::id_t> >&
		,std::vector<std::set<Face_handle_2D> >&);

	std::map<int, short int> findCircumferencePores_alpha(Alpha_shape_2&, std::vector<std::set<Face_handle_2D> >&);
	
	std::map<int, short int> findCircumferenceCells_alpha(Alpha_shape_2& TT, std::vector<Face_handle_2D>& facesInSpheres2d);
	
	std::vector< std::pair<int, cell::cType> > findCellNeighbors(Face_handle_2D, Alpha_shape_2& TT, std::map<Face_handle_2D, int>&, std::map<Face_handle_2D, int>&);
	std::vector< std::pair<int, pore::connectType> > findPoreNeighbors(Face_handle_2D, Alpha_shape_2& TT, std::map<Face_handle_2D, int>&, std::map<Face_handle_2D, int>&, bool, bool);
	
	
	

	std::vector< std::map<int, Real> > 	transform_Pores_From_OldGrid_to_NewGrid(
												Alpha_shape_2&
											  , Alpha_shape_2&
											  , std::vector<std::set<Face_handle_2D> >&
											  , std::map<Face_handle_2D, int>&
											  //    ↑ newId         ↑ oldId   ↑ vol from that oldId pore
											  , int coresNumber
											  , int chunkNo
			);
	
	 
	//    ↑ newId         ↑ oldId   ↑ vol from that oldId pore
	std::vector< std::map<int, Real> >	transform_Cells_From_OldGrid_to_NewGrid(
						Alpha_shape_2& newT
					  , Alpha_shape_2& oldT
					  , std::vector<Face_handle_2D>& NEW_cells
					  , std::map<Face_handle_2D, int>& old_sortedCells
					  , int coresNumber
					  , int chunkNo
			);
	
	std::string	generateChecksum(Body::id_t, Body::id_t);
	/* ******************************************************************************************** */
	
	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
    ( // Class
		alphaShapeTools
		, // Base
		Serializable
		, // Doc
		"alphaShapeTools"
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		floatPrec = std::numeric_limits<Real>::epsilon() * 1e-10;
		isQuietMode = false;
		, // Py
    )

    DECLARE_LOGGER;
	
	
private:
	
	
	void searchFacesInsideSpheres(
						Alpha_shape_2& TT,
						Face_handle_2D search_face,
						Body::id_t sphereID,
						std::map<Body::id_t , std::vector<Point_2D> >& points_around_id,
						std::set<std::pair<Face_handle_2D, Body::id_t> >& ret,
						std::set<Face_handle_2D>& ret_faces
						);
	
	std::tuple<bool, Body::id_t, std::string, Face_handle_2D>	checkS2SconnectionViaNeighbours(
																			Alpha_shape_2& mTT,
																			Face_handle_2D,
																			Vertex_handle_2D,
																			Body::id_t, std::multimap< std::string, Face_handle_2D >&,
																			std::map<Face_handle_2D, Body::id_t>&,
																			bool);
	
	std::tuple<bool, Body::id_t, std::string, Face_handle_2D>	checkS2SconnectionOneEdgeTriangle(
																			Alpha_shape_2& mTT,
																			Face_handle_2D,
																			Vertex_handle_2D,
																			Body::id_t,
																			std::multimap< std::string, Face_handle_2D >&,
																			std::map<Face_handle_2D, Body::id_t>&);
	
	Real getAreaOfCommonPart_of_two_triangles(Alpha_shape_2&, Alpha_shape_2&, Face_handle_2D, Face_handle_2D);

};


REGISTER_SERIALIZABLE(alphaShapeTools);

} // end of namespace YADE

#endif /* ALPHASHAPETOOLS_HPP */

