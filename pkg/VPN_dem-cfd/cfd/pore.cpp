/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/



#include <pkg/VPN_dem-cfd/cfd/pore.hpp>



namespace yade { // Cannot have #include directive inside.


YADE_PLUGIN((pore));
CREATE_LOGGER(pore);

using namespace std;


pore::~pore()
{
}


void pore::setPoreFilledVolume_prev(Real pVolFilled)
{
	_pVolumeFilled = pVolFilled;
	if (_pVolumeFilled > pVolume)
		_pVolumeFilled = pVolume;
	else if (_pVolumeFilled < 0.0)
		_pVolumeFilled = 0.0;
	
	_pVolFilledPercent = _pVolumeFilled / pVolume;
	if (_pVolFilledPercent >= 1.0)
	{
		pIsFilled_prev = true;
		_pVolFilledPercent = 1.0;
	}
	else if (_pVolFilledPercent < 0.0)
	{
		pIsFilled_prev = false;
		_pVolFilledPercent = 0.0;
	}
	else
		pIsFilled_prev = false;
}


void pore::addPoreFilledVolume_prev(Real pVolFilled)
{
	_pVolumeFilled += pVolFilled;
	if (_pVolumeFilled > pVolume)
		_pVolumeFilled = pVolume;
	else if (_pVolumeFilled < 0.0)
		_pVolumeFilled = 0.0;
	
	_pVolFilledPercent = _pVolumeFilled / pVolume;
	if (_pVolFilledPercent >= 1.0)
	{
		pIsFilled_prev = true;
		_pVolFilledPercent = 1.0;
	}
	else if (_pVolFilledPercent < 0.0)
	{
		pIsFilled_prev = false;
		_pVolFilledPercent = 0.0;
	}
	else
		pIsFilled_prev = false;
}


void pore::setPoreFilledVolume_next(Real pVolFilled)
{
	_pVolumeFilled_next = pVolFilled;
	if (_pVolumeFilled_next > pVolume)
		_pVolumeFilled_next = pVolume;
	else if (_pVolumeFilled_next < 0.0)
		_pVolumeFilled_next = 0.0;
	
	_pVolFilledPercent_next = _pVolumeFilled_next / pVolume;
	if (_pVolFilledPercent_next >= 1.0)
	{
		pIsFilled_next = true;
		_pVolFilledPercent_next = 1.0;
	}
	else if (_pVolFilledPercent_next < 0.0)
	{
		pIsFilled_next = false;
		_pVolFilledPercent_next = 0.0;
	}
	else
		pIsFilled_next = false;
}


void pore::addPoreFilledVolume_next(Real pVolFilled)
{
	_pVolumeFilled_next += pVolFilled;
	if (_pVolumeFilled_next > pVolume)
		_pVolumeFilled_next = pVolume;
	else if (_pVolumeFilled_next < 0.0)
		_pVolumeFilled_next = 0.0;
	
	_pVolFilledPercent_next = _pVolumeFilled_next / pVolume;
	if (_pVolFilledPercent_next >= 1.0)
	{
		pIsFilled_next = true;
		_pVolFilledPercent_next = 1.0;
	}
	else if (_pVolFilledPercent_next < 0.0)
	{
		pIsFilled_next = false;
		_pVolFilledPercent_next = 0.0;
	}
	else
		pIsFilled_next = false;
}


Real pore::getPoreFilledVolume_prev()
{
	return _pVolumeFilled;
}


Real pore::getPoreFilledVolume_next()
{
	return _pVolumeFilled_next;
}


Real pore::getPoreFilledPercent_prev()
{
	return _pVolFilledPercent;
}


Real pore::getPoreFilledPercent_next()
{
	return _pVolFilledPercent_next;
}


} // end of namespace YADE
