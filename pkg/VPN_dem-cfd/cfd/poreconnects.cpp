/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/


#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>



namespace yade { // Cannot have #include directive inside.


YADE_PLUGIN((poreconnects));
CREATE_LOGGER(poreconnects);

using namespace std;


poreconnects::~poreconnects()
{
}

} // end of namespace YADE
