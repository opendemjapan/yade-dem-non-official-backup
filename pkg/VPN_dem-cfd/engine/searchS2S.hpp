/*************************************************************************
*  Copyright (C) 2021 by Marek Krzaczek                                   *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#ifndef SEARCHS2S_HPP
#define SEARCHS2S_HPP



#include <limits>
#include <time.h>
#include <gmp.h>
#include <mpfr.h>
#include <thread>

#include <core/Engine.hpp>
#include <core/Body.hpp>
#include <core/Scene.hpp>
#include <lib/base/Math.hpp>
#include <pkg/common/Sphere.hpp>
#include <pkg/common/Wall.hpp>
#include <pkg/common/Box.hpp>
#include <pkg/dem/DemXDofGeom.hpp>
#include <pkg/common/NormShearPhys.hpp>
#include <pkg/common/ElastMat.hpp>
#include <lib/high-precision/Constants.hpp>

#include <pthread.h>

#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>
#include <pkg/VPN_dem-cfd/engine/writeVTU.hpp>
#include <pkg/VPN_dem-cfd/engine/shaleTools.hpp>





namespace yade { // Cannot have #include directive inside.
	


class searchS2S : public Serializable
{
	public:

		virtual ~searchS2S();

		
		std::pair<Real, Vector3r >		findEdgeLengthBetweenTwoFaces_and_vector(Face_handle_2D insideFace, Face_handle_2D outsideFace, shaleTools& stools);
		std::pair<Real,Vector3r>		findDistanceBetweenCentersOfTwoPoreTriangles_and_vector(int pore1, int pore2, std::vector<std::set<Face_handle_2D> >& porss);

		boost::tuple<
					std::vector<boost::tuple<int/*pore1*/,int/*pore2*/,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/, bool /* pseudo S2S */> >
				  , std::vector<Vector3r>
				  , std::vector<bool>>
										findPoreConnections(
											Alpha_shape_2&														TT
											, Scene*															scene
											, std::set<std::pair<Face_handle_2D, Body::id_t> >&					faces_InsideSpheres2d_sphereId
											, bool																check_extra_channels
											, std::set<std::pair<int,int> >&									extra_chan
											, std::vector<std::set<Face_handle_2D> /* maybe add color */ >&		pores_individual_triangles
											, std::vector<std::set<Face_handle_2D> /* maybe add color */ >&		pore_groups // porrr
											, std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >&	faces_in_cont_with_spheres
											, std::vector< boost::tuple<int, int, Body::id_t, Body::id_t> >&	chnS2S
											, std::vector<Vector3r>&											boundaryConditionsPointsStart
											, std::vector<Vector3r>&											boundaryConditionsPointsEnd
											, string															nameOfDiffPermMaterial
											, bool																changeHydrApertBetweenDifferentMaterials
											, std::vector< std::pair<bool, std::string> >&						channelsMaterials
											, int																opMode
											, std::ofstream&													debugFile
											, std::ofstream&													errorFile
											, shaleTools&														stools
											, bool																addMissedChannelsS2SonBoundaries
											, std::multimap<string, boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real, Real, Vector3r, Vector3r, bool>>& all_channels_by_checksum);
		
		void							modify_T2T_channels_by_lostConnections(
											Alpha_shape_2& TT
											, Scene* scene
											, std::vector<std::set<Face_handle_2D>>& pores
											, std::map<string, boost::tuple<Point_2D, Real /* r1 */, Real /* r2*/, Real /* d */, Body::id_t /* id1 */, Body::id_t /* id2 */ > >& lost_contacts
											, std::vector<boost::tuple<int, int,
												Body::id_t		/* numer kulki 1 */, 
												Body::id_t		/* numer kulki 2 */,
												bool			/* true - kanał T2T, false - kanał S2S */,
												Real			/* pcWidth */,
												Real			/* pcLen */,
												Vector3r		/* współrzędne początku */,
												Vector3r		/* współrzędne końca */,
												bool			/* pseudo S2S */
											>>& channels
											, std::multimap<string, boost::tuple<int, int, Body::id_t, Body::id_t, bool/* między trójkątami */, Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/, bool /* pseudo S2S */>>&
											  all_channels_by_checksum);



		YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
		(
			// Class
			searchS2S
			, // Base
			Serializable
			, // Doc
			"An engine to generate grid of Virtual Pores in rock and to run CFD simulation (ShaleFlow)"
			, // Attrs

			// GENERAL SETTINGS


			, // Init
			, // Ctor

			, // Py
		);

		DECLARE_LOGGER;



	private:
		
		enum runModeType
        {
                debugMode = 0,
                runMode = 1
        };
		
		std::string				generateChecksum(Body::id_t, Body::id_t);
		
		bool					is_BC_circumference_pore(Alpha_shape_2&, Face_handle_2D, std::vector<Vector3r>&, std::vector<Vector3r>&);
		bool					is_circumference_pore(Alpha_shape_2&, Face_handle_2D);
		bool					pointInSphere(Vector3r, Real, Vector3r);
		std::set<Body::id_t>	spheres_in_corners(Scene*, Real, Real, Real, Real);
		
		
		bool					findAditionalPoreConnections_S2S(Alpha_shape_2& TT
									, Scene* scene
									, std::vector<std::set<Face_handle_2D>>& pores_individual_triangles
									, std::vector<boost::tuple<int,int,Body::id_t,Body::id_t,bool
									, Real, Real , Vector3r , Vector3r, bool >>& ret_channels
									, std::vector<Vector3r>& ret_centers
									, std::vector< std::pair<bool, std::string>>& retChannelsMaterials
									, std::vector<Vector3r>& boundaryConditionsPointsStart
									, std::vector<Vector3r>& boundaryConditionsPointsEnd
									, string nameOfDiffPermMaterial
									, bool changeHydrApertBetweenDifferentMaterials
									, std::vector< std::pair<bool, std::string> >& channelsMaterials
									, bool startS2S
									, std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/, bool> >&
													all_channels_by_checksum /* pore_id , pore_id ; sphere_id , sphere_id */);
		
		bool					findAditionalPoreConnections_S2S_on_boundaries(Alpha_shape_2& TT
									, Scene* scene
									, std::vector<std::set<Face_handle_2D>>& pores_individual_triangles
									, std::vector<boost::tuple<int,int,Body::id_t,Body::id_t,bool
									, Real, Real , Vector3r , Vector3r, bool >>& ret_channels
									, std::vector<Vector3r>& ret_centers
									, std::vector< std::pair<bool, std::string>>& retChannelsMaterials
									, std::vector<Vector3r>& boundaryConditionsPointsStart
									, std::vector<Vector3r>& boundaryConditionsPointsEnd
									, string nameOfDiffPermMaterial
									, bool changeHydrApertBetweenDifferentMaterials
									, std::vector< std::pair<bool, std::string> >& channelsMaterials);
		
			bool				canProcessContact(std::multimap<string, boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real, Real, Vector3r, Vector3r, bool>>&
									all_channels_by_checksum
									, string checkSum);
		
		
};


REGISTER_SERIALIZABLE(searchS2S);


} // end of namespace YADE


#endif /* SEARCHS2S_HPP */

