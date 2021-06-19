/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/


#include <pkg/VPN_dem-cfd/cfd/errmess.hpp>



namespace yade { // Cannot have #include directive inside.

YADE_PLUGIN((errmess));
CREATE_LOGGER(errmess);

using namespace std;

errmess::~errmess()
{

};

bool errmess::raport(errmess::errType errT, const char errText[])
{
	bool err = false;
	
	switch (errT)
	{
		case errmess::error:
			std::cerr << "ERROR: " << errText << "\n";
			return true;
			
			break;
		case errmess::warning:
			std::cerr << "WARNING: " << errText << "\n";
			
			break;
		case errmess::info:
			std::cerr << "INFO: " << errText << "\n";
			
			break;
	}
	
	return err;
}


bool errmess::raport(errmess::errType errT, int errNo)
{
	bool err = false;
	
	switch (errT)
	{
		case errmess::error:
			std::cerr << "ERROR: no. " << errNo << "\n";
			return true;
			
			break;
		case errmess::warning:
			std::cerr << "WARNING: no. " << errNo << "\n";
			
			break;
		case errmess::info:
			std::cerr << "INFO: no. " << errNo << "\n";
			
			break;
	}
	
	return err;
}

} // end of namespace YADE

