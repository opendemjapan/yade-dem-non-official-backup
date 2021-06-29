/*************************************************************************
*  Copyright (C) 2021 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#pragma once

#ifndef TOOLS_ENGINE_HPP
#define TOOLS_ENGINE_HPP


#include <limits>
#include <time.h>
#include <gmp.h>
#include <mpfr.h>
#include <thread>

#include <core/Engine.hpp>
#include <core/Body.hpp>

#include <pthread.h>


namespace yade { // Cannot have #include directive inside.

class tools_engine : public Engine
{
    
    private:
        // VARIABLES
		Real	forTestOnly;
        
        // METHODS
    
    public:

        virtual         ~tools_engine();
        virtual void    action();



        YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
        (
                // Class
                tools_engine
                , // Base
                Engine
                , // Doc
                "An engine with a set of usefull tools"
                , // Attrs

                // GENERAL SETTINGS
                ((Real,testProperty,6.0,,"This is property only for tests (an example)."))      // An example
                
                , // Init
				, // Ctor : konstruktor
				forTestOnly = 0.0;
                , // Py
        )
        DECLARE_LOGGER;

};

REGISTER_SERIALIZABLE(tools_engine);

} // end of namespace YADE

#endif /* TOOLS_ENGINE_HPP */

