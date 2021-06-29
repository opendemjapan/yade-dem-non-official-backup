/*************************************************************************
*  Copyright (C) 2021 by Marek Krzaczek                                   *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#ifndef MESHGENERATOR_HPP
#define MESHGENERATOR_HPP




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
	
	

class meshGenerator : public Serializable
{
public:

	virtual ~meshGenerator();
	
	
	
	void	determineContacts_part_I(
										Scene*																										scene
										, std::set<std::pair<Body::id_t,Body::id_t> >&																cracksSetOfAllInteractionsEver
										, std::set<std::pair<Body::id_t,Body::id_t> >&																cracksSetOfCurrentInteractions);
	
	void	determineContacts_part_II(
										Scene*																										scene
										, std::set<std::pair<Body::id_t,Body::id_t> >&																cracksSetOfAllInteractionsEver
										, std::set<std::pair<Body::id_t,Body::id_t> >&																cracksSetOfCurrentInteractions
										, std::vector<Vector3r>&																					contacts
										, std::map<Body::id_t, std::set< boost::tuple<Point_2D, Real /* r1 */, Real /* r2*/, Real /* d */, Body::id_t /* id2 */ > > >&	all_contacts_for_some_sphere_id
										, std::multimap< Body::id_t, Body::id_t>&																	contactsList
										, bool																										first
										, bool																										writeSpheresContacts);
	
	void	drawCircles(
										Scene*																										scene
										, std::map<Body::id_t, std::tuple<Real, Real, Real, Real>>&													cellMaterials
										, bool																										first
										, bool																										writeSpheresContacts
										, Real&																										maxSphereRadius
										, std::map< Body::id_t, std::pair< Vector3r, Real > >&														spheresList
										, Real&																										avgDiameter
										, int&																										countSpheres
										, Real&																										minRadius
										, std::map<Body::id_t, std::set< boost::tuple<Point_2D, Real /* r1 */, Real /* r2*/, Real /* d */, Body::id_t /* id2 */ > > >&	all_contacts_for_some_sphere_id
										, std::vector<Point_2D>&																					points_2d
										, std::map<Body::id_t , std::vector<Point_2D> >&															all_points_around_some_sphere_id
										, int&																										noOutOfBox
										, std::set<std::pair<Point_2D, Body::id_t > >&																centers_2d
										, Real																										angleInc
										, Real																										BB_x_min
										, Real																										BB_x_max
										, Real																										BB_y_min
										, Real																										BB_y_max);
	
	
	void	drawCircles_v1(
										Scene*																										scene
										, std::map<Body::id_t, std::tuple<Real, Real, Real, Real>>&													cellMaterials
										, bool																										first
										, bool																										writeSpheresContacts
										, Real&																										maxSphereRadius
										, std::map< Body::id_t, std::pair< Vector3r, Real > >&														spheresList
										, Real&																										avgDiameter
										, int&																										countSpheres
										, Real&																										minRadius
										, std::map<Body::id_t, std::set< boost::tuple<Point_2D, Real /* r1 */, Real /* r2*/, Real /* d */, Body::id_t /* id2 */ > > >&	all_contacts_for_some_sphere_id
										, std::vector<Point_2D>&																					points_2d
										, std::map<Body::id_t , std::vector<Point_2D> >&															all_points_around_some_sphere_id
										, int&																										noOutOfBox
										, std::set<std::pair<Point_2D, Body::id_t > >&																centers_2d
										, Real																										angleInc
										, Real																										BB_x_min
										, Real																										BB_x_max
										, Real																										BB_y_min
										, Real																										BB_y_max);
	
	
	void	addContactPoints(
										std::vector<Vector3r>&																						contacts
										, std::vector<Point_2D>																						points_2d
										, int&																										noOutOfBox
										, Real																										BB_x_min
										, Real																										BB_x_max
										, Real																										BB_y_min
										, Real																										BB_y_max
										, Real																										minRadius
										, Real																										angleInc);
	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
	(
		// Class
		meshGenerator
		, // Base
		Serializable
		, // Doc
		"A 2D mesh generator for VPN model"
		, // Attrs

		// GENERAL SETTINGS


		, // Init
		, // Ctor

		, // Py
	);

	DECLARE_LOGGER;
	
	
private:
	
	
	bool	pointInSphere(Vector3r spherePos, Real sphereRad, Vector3r point);
	


};

REGISTER_SERIALIZABLE(meshGenerator);


} // end of namespace YADE

#endif /* MESHGENERATOR_HPP */

