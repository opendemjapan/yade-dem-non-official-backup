/*************************************************************************
*  Copyright (C) 2021 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/



#include <pkg/mech_tools/tools_engine.hpp>

#include <boost/tuple/tuple_comparison.hpp>
#include <core/Scene.hpp>
#include <lib/base/Math.hpp>

#include <pkg/common/Sphere.hpp>
#include <pkg/common/Wall.hpp>
#include <pkg/common/Box.hpp>
#include <pkg/dem/DemXDofGeom.hpp>
#include <pkg/common/NormShearPhys.hpp>
#include <pkg/common/ElastMat.hpp>
#include <pkg/common/NormShearPhys.hpp>
#include <pkg/dem/ScGeom.hpp>
#include <pkg/dem/Shop.hpp>

#include <algorithm>
#include <time.h>
#include <fstream>
#include <iostream>
#include <boost/filesystem.hpp>
#include <gmp.h>
#include <mpfr.h>
#include <omp.h>

#include <pthread.h>



namespace yade { // Cannot have #include directive inside.

/*
 * Destructor 
 */
tools_engine::~tools_engine()
{
}


/*
 * This is function which is run automatically in Python script after calling 'tools_engine' engine.
 * WARNING:
 *      This is the only function to run automatically in Python script. So, this function is equivalent
 *      to 'main' function in standalone program (but engine can be called as many times you want).
 * 
 *		This engine runs in the same way as other engines.
 * 
 *      To control algorithm in'action' function the global variables (defined in GENERAL SETTINGS in 'tools_engine.hpp')
 *      can be used.
*/
void tools_engine::action()
{
	long int	iter = scene->iter;		// iteration number
	Real		dTime = scene->dt;		// time increment
	
	
	
    // EXAMPLE OF PROCESSING IN A LOOP OVER THE BODIES
    {
        long                size = scene->bodies->size();		// number of the bodies in the scene
        long                bid = 0;							// body position in the bodies list
        Body::id_t			id = 0;								// body ID
        Vector3r			pos(0.0, 0.0, 0.0);					// position of body
        const Sphere*		s;									// sphere object
        const ElastMat*		e;									// material of the sphere


        // LOOP OVER THE BODIES IN THE SCENE
        for (bid = 0; bid < size; bid++)
        {
            const shared_ptr<Body>&		b(scene->bodies->operator [](bid));

            if (!b) continue;   // if body is NULL skip it


            id = b->getId();
            pos = b->state->pos;
            s = dynamic_cast<Sphere*>(b->shape.get());
            
			
            if (!s) continue;	// if there is no sphere skip it

			// IF THE SPHERE EXISTS DO WHAT YOU WANT TO DO
			e = dynamic_cast<ElastMat*>(((*(scene->bodies))[id])->material.get());

			if (!e) continue;	// if there is no material definition skip it
			
			
        }
    }
    
    
    // EXAMPLE OF PROCESSING IN A LOOP OVER THE INTERACTIONS
    // LOOP OVER THE INTERACTIONS IN THE SCENE
    for (const auto& I : *scene->interactions)
    {
        if (!I->isReal()) continue;		// Interaction checking. If it isn't real skip it. USE IT IF IT IS REASONABLE !!!.

        const Body::id_t&		id1 = I->getId1();
        const Body::id_t&		id2 = I->getId2();
        const Sphere*			s1 = dynamic_cast<Sphere*>(((*(scene->bodies))[id1])->shape.get());			// sphere object 1
        const Sphere*			s2 = dynamic_cast<Sphere*>(((*(scene->bodies))[id2])->shape.get());			// sphere object 2
        
		
		if (!s1 || !s2) continue;
		

		// IF THE SPHERES EXIST DO WHAT YOU WANT TO DO
		const ElastMat*			e1 = dynamic_cast<ElastMat*>(((*(scene->bodies))[id1])->material.get());	// material of sphere 1
		const ElastMat*			e2 = dynamic_cast<ElastMat*>(((*(scene->bodies))[id2])->material.get());	// material of sphere 2
		const NormShearPhys*	phys = dynamic_cast<NormShearPhys*>(I->phys.get());
			

    }
	
	
	return;
}


} // end of namespace YADE
