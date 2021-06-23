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
	
	
	
	void	determineContacts(Scene* scene, std::set<std::pair<Body::id_t,Body::id_t> >& cracksSetOfAllInteractionsEver,
								std::set<std::pair<Body::id_t,Body::id_t> >& cracksSetOfCurrentInteractions);
	
	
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
	
	
	
	


};

REGISTER_SERIALIZABLE(meshGenerator);


} // end of namespace YADE

#endif /* MESHGENERATOR_HPP */

