/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */

/* 
 * File:   meshGenerator.cpp
 * Author: mkrzacze
 * 
 * Created on June 23, 2021, 7:10 AM
 */

#include <pkg/VPN_dem-cfd/engine/meshGenerator.hpp>

#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>
#include <pkg/VPN_dem-cfd/engine/shaleTools.hpp>
#include <boost/tuple/tuple_comparison.hpp>
#include <core/Engine.hpp>
#include <core/Scene.hpp>
#include <lib/base/Math.hpp>
#include <pkg/common/Sphere.hpp>
#include <pkg/common/Wall.hpp>
#include <pkg/common/Box.hpp>
#include <pkg/dem/DemXDofGeom.hpp>
#include <pkg/common/NormShearPhys.hpp>
#include <pkg/common/ElastMat.hpp>
#include <lib/high-precision/Constants.hpp>
#include <algorithm>
#include <time.h>
#include <fstream>
#include <iostream>
#include <boost/filesystem.hpp>
#include <gmp.h>
#include <mpfr.h>
#include <omp.h>

#include <pthread.h>

#include <CGAL/minkowski_sum_2.h>
#include <CGAL/Small_side_angle_bisector_decomposition_2.h>
#include <CGAL/IO/io.h>

#include <pkg/dem/ScGeom.hpp>
#include <pkg/dem/FrictPhys.hpp>
#include <pkg/dem/CohesiveFrictionalContactLaw.hpp>
#include <lib/base/Logging.hpp>


namespace yade { // Cannot have #include directive inside.

	
YADE_PLUGIN((meshGenerator));
CREATE_LOGGER(meshGenerator);



meshGenerator::~meshGenerator()
{
}



void meshGenerator::determineContacts(
										Scene*											scene
										, std::set<std::pair<Body::id_t,Body::id_t> >&	cracksSetOfAllInteractionsEver
										, std::set<std::pair<Body::id_t,Body::id_t> >&	cracksSetOfCurrentInteractions)
{
	// Determine contacts between spheres: PART I
	for (const auto& I : *scene->interactions)
	{
		//if (!I->isReal()) continue;

		const Body::id_t& id1 = I->getId1();
		const Body::id_t& id2 = I->getId2();
		const Sphere* s1 = dynamic_cast<Sphere*>(((*(scene->bodies))[id1])->shape.get());
		const Sphere* s2 = dynamic_cast<Sphere*>(((*(scene->bodies))[id2])->shape.get());

		if (s1 and s2)
		{
			// cracks allowed only between spheres
			cracksSetOfAllInteractionsEver.insert(std::make_pair(std::min(id1,id2),std::max(id1,id2)));
			cracksSetOfCurrentInteractions.insert(std::make_pair(std::min(id1,id2),std::max(id1,id2)));
		}
	}
}



} // end of namespace YADE