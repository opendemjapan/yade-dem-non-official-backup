/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#ifndef ERRMESS_H
#define ERRMESS_H


#include <lib/serialization/Serializable.hpp>
#include <utility>



namespace yade { // Cannot have #include directive inside.

class errmess: public Serializable
{
public:

    virtual ~errmess();
	

    enum errType
    {
            error,
            warning,
            info
    };

    bool raport(errType, const char []);
    bool raport(errType, int);

public:
    YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
    ( // Class
            errmess
            , // Base
            Serializable
            , // Doc
            "Errors and messages raporting"
            , // Attrs
            //((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
            , // Init        ← incializator () : zmienna(wartość)
            , // Ctor        ← ciało konstruktora

            , // Py
    )

    DECLARE_LOGGER;
			
private:
	
};

REGISTER_SERIALIZABLE(errmess);

} // end of namespace YADE

#endif // ERRMESS
