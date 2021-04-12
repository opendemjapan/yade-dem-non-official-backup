/*************************************************************************
*  Copyright (C) 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/


#pragma once

#if !defined(nullptr)
#define nullptr NULL
#endif

enum gridStatus
{
	oldGrid,
	newGrid
};

enum tStep
{
	prev,
	next
};	

enum runModeType
{
	debugMode,
	runMode
};


enum flowModelType
{
	singlephase,
	full_multiphase
};
	
	