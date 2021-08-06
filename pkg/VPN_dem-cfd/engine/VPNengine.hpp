/*************************************************************************
*  Copyright (C) 2017 by Janek Kozicki                                   *
*              & 2019 by Marek Krzaczek
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#pragma once



#include <limits>
#include <time.h>
#include <gmp.h>
#include <mpfr.h>
#include <thread>

#include <core/Engine.hpp>
#include <core/Body.hpp>

#include <pthread.h>

#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>
#include <pkg/VPN_dem-cfd/engine/shaleTools.hpp>
#include <pkg/VPN_dem-cfd/engine/alphaShapeTools.hpp>
#include <pkg/VPN_dem-cfd/engine/grid.hpp>
#include <pkg/VPN_dem-cfd/engine/sniff_bound.hpp>
#include <pkg/VPN_dem-cfd/cfd/shaleflow.hpp>
#include <pkg/VPN_dem-cfd/engine/writeVTU.hpp>
#include <pkg/VPN_dem-cfd/engine/searchS2S.hpp>
#include <pkg/VPN_dem-cfd/engine/meshGenerator.hpp>

#include <pkg/VPN_dem-cfd/engine/exprtk.hpp>


namespace yade { // Cannot have #include directive inside.

class VPNengine : public Engine
{
    private:

    void stopRunningOnError();
	
	
		
    public:
        // FIXME : to wszystko do PoresAndChannelsTopology.hpp
        //         robię boost::shared_ptr< >, następnie do draw wrzucam ten wskaźnik gdy można. A bieżącego shared_ptr< > ciągle FIXME(wytwarzam) nowego.

        // FIXME - nagrałem na komórce trzy poważne refactoring ideas:
        //	   1. żeby używać klasę Shape do tych kółek angleInc
        //	   2. żeby przesiatkowywać na zasadzie interakcji między trójkątami dwóch różnych siatek: starej i nowej - używam wtedy SAP collider
        //	   3. żeby przesiatkowywać tylko w obszarach gdzie faktycznie nastapiła miana siatki: np. zerwanie kontaktu - muszę je oznaczać jakoś, żeby wykrywanie interakcji między dwoma siatkami działało tylko tam
        //	   4. oddziaływanie między wodą i kulkami to jest ta siatka Delauney'a, i te wszystkie moje insideFace, outsideFace to są przecież interakcje poszczególne, które trzeba wyszukać
        //	   5. kryterium na remeshing siatki" gdy pole jakiegoś trójkąta spadnie poniżej połowy, lub zmieni znak. A tak to siatka używa współrzędne punktów z (1.) a nie z Delauney'a

        //
        // FIXME FIXME FIXME FIXME FIXME FIXME
        //
        //         1. wykrywać cracki - pęknięcie mam wtedy gdy jest zerwana kohezja między dwiema kulkami, oraz powstała pora styka się z brzegiem.
        //         2. ulepszyć wykrywanie kanałów, gdy jest więcej niż jedna krawędź trójkąta
        //
        // FIXME FIXME FIXME FIXME FIXME FIXME
        //
        Real															floatPrec;
        std::map<std::string, Real>										ineractionsOverlaps;
        std::map<Body::id_t, Vector3r>									spheresPositions;
        Real															maxSphereMoveCoeff;
        Real															maxInteractMoveCoeff;
		
		
		struct valueType
		{
			Real		minRadius;
			Real		maxRadius;
			Real		normalForce;
			Real		shearForce;
			Real		normalStress;
			Real		shearStress;
			Real		contactArea;
			Real		normalCohesion;
			Real		shearCohesion;
			Real		kn;
			Real		ks;
			Vector3r	normalVect;
			Vector3r	contactPoint;
			Real		penetrationDepth;
			Real		normalAdhesion;
			Real		shearAdhesion;
			Vector3r	normalForceVector;
			Vector3r	shearForceVector;
			Real		tangensOfFrictionAngle;
			bool		isCohesive;
			bool		isReal;
		};


        std::vector<pore::pType>										boundaryConditionsTypesConverted;
        std::vector<pore::thermalBCtype>								thermal_boundaryConditionsTypesConverted;
        std::vector<cell::pType>										BCthermalTypesConverted;


        Triang_2D														T;
        Alpha_shape_2													mT, oldmT;



        std::vector< std::set<Face_handle_2D> >	
																		pores
																		,poresDraw
																		,poreGroups
																		,poreGroupsDraw;

        std::map<Face_handle_2D, int>									sortedPores, old_sortedPores,
																		sortedCells, old_sortedCells;

        std::set<std::pair<Point_2D, Body::id_t > >	centers_2dDraw;

        std::set<std::pair<int,int> >									extraChannels
																		,extraChannelsDraw;

        std::vector<Real>												porePressure			// ←←←←← porePressure[pNum]  to ciśnienie pory o numerku 'pNum'
																		,porePressureDraw
																		,porePressureTrans
																		,liquidFractionTrans
																		,poreTemperature
																		,cellTemperature
																		,poreEnergy
																		,cellEnergy;

        std::vector<Vector3r>											velocityVectors
																		,gasVelVectors
																		,liquidVelVectors;

        std::map<int, int>                                              boundaryPoresDRAW;
        std::map<int,short int>                                         cPoresDRAW;

        std::vector<Real>                                               gasReynoldsNo,
                                                                        liquidReynoldsNo,
                                                                        capillaryPresure,
                                                                        gasDensity,
                                                                        liquidDensity;

        std::vector< boost::tuple<Body::id_t,Body::id_t,Real,int> >     channelPressure
                                                                        ,channelPressure_DRAW;

        std::map<Body::id_t, Real>                                      avgTemperatures_in_Bodies;

        void															applyPoreTemperature(std::map<Body::id_t, Real>& avgTemperatures);

        std::vector< std::pair<bool, std::string> >                     channelsMaterials;

        std::vector< boost::tuple   <
                                        Real			// ciśnienie w kanale
                                        , Vector3r		// wektor kanału (zawiera jego długość)
                                        , bool			// true==między trójkątami , false==połączenie wciśnięte między kulki
                                        , int			// nr. trójkąta startowego
                                        , int			// nr. trójkąta końcowego
                                        , Real			// ułamek kanału leżący w startowym trójkącie
                                    > >                                 channel_shear
                                                                        ,channel_shear_DRAW;

        std::vector<Real>                                               poreVolumes					// ←←←←← poreVolumes[pNum]  to Objętość pory o numerku 'pNum'
                                                                        ,poreVolumesDraw			// ←     to samo, ale rysowane na ekranie
                                                                        ,sphereVolumes;

        std::vector<Real>                                               poreVolumes_DEBUG			// ←←←←← poreVolumes[pNum]  to Objętość pory o numerku 'pNum'
                                                                        ,poreVolumesDraw_DEBUG;		// ←     to samo, ale rysowane na ekranie

        std::vector<Vector3r>                                           poreColorDraw,
                                                                        poreColor;					// ← poreColorDraw[id] to kolor pory o numerku 'id'

        std::vector<Vector3r>                                           poreCenters
                                                                        ,poreCentersDraw
                                                                        ,sphereCenters;
        std::vector<Vector3r>                                           contactsToDraw;

        //////////////////////////////////////////////////////// ↓↓↓↓↓↓↓↓ ↓↓↓↓↓↓↓↓ ↓↓↓↓↓↓↓↓ FIXME - uwaga -
        // pamiętam współrzędne wierzchołków trójkąta z poprzedniej siatki. Przydałaby się sensowniejsza metoda żeby to zrobić.
        std::set<boost::tuple<Point_2D,int,Real, Point_2D,Point_2D,Point_2D,Face_handle_2D> >
																		trianglesCenterPoreIdVol_p1_p2_p3
																		,trianglesCenterSphereIdVol_p1_p2_p3
																		,trianglesCenterPoreIdVolDraw_p1_p2_p3;

        std::vector<std::map<int,Real> >								newPoreId_oldPoreId_Vol
																		,newSphereId_oldSphereId_Vol;


        std::vector<boost::tuple<int, int,
									Body::id_t		/* numer kulki 1 */, 
									Body::id_t		/* numer kulki 2 */,
									bool			/* true - kanał T2T, false - kanał S2S */,
									Real			/* pcWidth */,
									Real			/* pcLen */,
									Vector3r		/* współrzędne początku */,
									Vector3r		/* współrzędne końca */,
									bool			/* pseudo S2S kanał*/
								>>										channelConnectionsDraw,
																		refinedChannelConnections;

        std::vector< boost::tuple<int, int, Body::id_t, Body::id_t> >	/* no. pore 1, no. pore 2, no. sphere 1, no. sphere 2 */
																		channelsS2S;

        std::vector<Vector3r>											channelCenters
																		,channelCentersDraw;
        std::vector<bool>												channelProblems
																		,channelProblemsDraw;
		
		int																noSkippedDucts;

        std::set<std::pair<Face_handle_2D, Body::id_t> >				facesInsideSpheres2d;

        std::vector<Face_handle_2D>										facesInsideSpheres;

        std::map<Body::id_t,std::set<boost::tuple<Face_handle_2D,Face_handle_2D,int> > >
																		sphereNeighborsInsideOutside
																		,sphereNeighborsInsideOutside__GROUPS;
		
		std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/, bool /* pseudo S2S */> >
																		all_channels_by_checksum /* pore_id , pore_id ; sphere_id , sphere_id */;

        std::mutex														draw_mutex;



        /* VARIABLES TO DRAW ********************************************** */
		std::vector<Vector3r>											poreCentrDraw;
        std::vector<Vector3r>											cellCentrDraw;
        std::map<Face_handle_2D, Body::id_t>							facesInSpheresDraw;
        std::vector<Face_handle_2D>										poreFacesDraw;
        std::vector<Vector3r>											sphereContactsDraw;
        std::vector<Real>												porVolDraw;
        std::vector<Real>												porVolDraw_DEBUG;
        std::set<Face_handle_2D>										trianDraw;
        std::set<boost::tuple<Point_2D, int, Face_handle_2D> >			triangleCentersDraw;
        std::set<Body::id_t>											centersDraw;
        std::vector<boost::tuple<int, int, Body::id_t,Body::id_t, bool, Real, Real, Vector3r, Vector3r, bool> >
																		chanConectionsDraw;
        std::vector<bool>												chanProblemDraw;
        std::vector<Vector3r>											chanCentersDraw;
        std::map<int, short int>										chnPoresDraw;

        /* **************************************************************** */





        /* VPN CFD DEFINITIONS ******************************************** */
        shaleflow														_dataExcCALC;
        grid															_dataGrid;
        bool															_firstShaleFlowRunCALC;

        enum runType
        {
                debugMode = 0,
                runMode = 1
        };

        std::ofstream													debugFile;
        std::ofstream													regFile;
		std::ofstream													errorFile;
		int																iterationNo;
		int																opMode;
		Real															maxDiameter;
		int																currTime;
		int																prevDemTime;
		int																prevShaleTime;
		Real															dT_CFD;
		Real															simulTime;
		
		bool															first;
		std::set<int>													allChannelsOnPaths;
		
		std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >	faces_in_contact_with_spheres;
		std::map<Face_handle_2D, int>									materialsInSphereTriangles;

		sniff_bound														sniffer;
		shaleTools														stools;
		writeVTU														writeResultsVTU;
		alphaShapeTools													atools;
		searchS2S														searchs2s;
		meshGenerator													meshgener;

		// Bounding box of spheres
		Real															BB_x_min;
		Real															BB_x_max;
		Real															BB_y_min;
		Real															BB_y_max;
		
		Real															maxSphereRadius;
		
		std::set<std::pair<Face_handle_2D, Body::id_t> >				findAllFacesInsideSpheres(Triang_2D& TT
																							, std::map<Body::id_t , std::vector<Point_2D> >& points_around_id
																							, std::set<std::pair<Point_2D,Body::id_t> >    & centers_2d);
		Real															getMinEdgeLengthInTriang(Triang_2D& TT, std::set<Point_2D>& alphaPoints);
		void															initErrorFile();
		std::map<Vertex_handle_2D, Point_2D>							generateGridVertexes(std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >&);
		std::map< Body::id_t, Point_2D >								generateSpheresGCs();
		long int														perfomanceProfiler(std::string str, long int);
		void															computeBoundingBox(Real&, Real&, Real&, Real&);
		void															generateMaterialsInSphereTriangles(std::map<Face_handle_2D, int>&, std::set<std::pair<Face_handle_2D, Body::id_t> >&);
		Real															compPorosity(Alpha_shape_2&, std::set<std::pair<Face_handle_2D, Body::id_t> >&);
		Real															equation_process(string equation, valueType vals);

		/* END OF SHALEFLOW DEFINITIONS *********************************** */
		
		
		
		std::map<Body::id_t,std::set<boost::tuple<Face_handle_2D,Face_handle_2D,int> > >
																		findAllSphereNeighbors(Triang_2D& T,  std::set<std::pair<Face_handle_2D, Body::id_t> > facesInsideSpheres2d
																			,std::vector<std::set<Face_handle_2D> >& pores);

		boost::tuple<
				  std::vector<boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/> >
				, std::vector<Vector3r>
				, std::vector<bool> >									findPoreConnections(
																			Alpha_shape_2&														TT
																			, std::set<std::pair<Face_handle_2D, Body::id_t> >&					faces_InsideSpheres2d_sphereId
																			, bool																check_extra_channels
																			, std::set<std::pair<int,int> >&									extra_chan
																			, std::vector<std::set<Face_handle_2D> /* maybe add color */ >&		pores_individual_triangles
																			, std::vector<std::set<Face_handle_2D> /* maybe add color */ >&		pore_groups
																			, std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >&	faces_in_cont_with_spheres
																			, std::vector< boost::tuple<int, int, Body::id_t, Body::id_t> >&	chnS2S
																			);


		void															setColors_for_PoresAndCells(std::vector<Vector3r>& colors , shaleflow& SHAL, Draw_Type whatToDraw);
		
		
		boost::tuple<std::vector<Real>,std::vector<Real>,std::vector<boost::tuple<Body::id_t,Body::id_t,Real,int> > , std::vector<boost::tuple<Real,Vector3r,bool,int,int,Real> >, std::map<Body::id_t, Real> >
																		solveTransportEquations(
																			Alpha_shape_2&	mTT
																		   ,shaleflow& _dataExc
																		   ,bool& _firstShaleFlowRun
																		   ,std::vector<Real>& por_vol
																		   ,std::vector<std::set<Face_handle_2D> >& por
																		   ,std::vector<boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start */, Vector3r /* ch_end */, bool> >& ch_con
																		   ,std::vector<std::map<int,Real> >&
																		   ,std::map<int, int>& boundaryPores
																		   ,std::map<int, int>& thermal_boundaryPores
																		   ,std::map<int /* numerek pora */, short int /* numerek węzła w środku próbki 0..2, pozostałe węzły to brzeg */>& circumferencePores
																		   ,bool skipTransformation
																		   ,std::vector< std::pair<bool, std::string> >& ch_mat
																		   ,std::map<Face_handle_2D, int>& sphereMat
																		   ,std::set<std::pair<Face_handle_2D, Body::id_t> >& facesInSpheres2d
																		   ,std::vector<std::map<int,Real> >& newSphId_oldSphId_Vol
																		   ,std::vector<Face_handle_2D>& cellsInSpheres
																		   ,std::map<int,short int>& circumferenceCells
																		   ,std::map<int, int >& boundaryCells
																		   ,std::map<Body::id_t, std::tuple<Real, Real, Real, Real>>& cMaterials
																		   ,Real avgSphereDiam
																		   ,Real specPorosity
																		   ,long int& timeMarker_1
																		   ,std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool,Real, Real, Vector3r, Vector3r, bool> >& all_channels_by_checksum);


		std::map<int, int>			findPoresAlongLine_alpha(Alpha_shape_2& TT, std::vector<std::set<Face_handle_2D> >& pors);
		std::map<int, int>			thermal_findPoresAlongLine_alpha(Alpha_shape_2& TT, std::vector<std::set<Face_handle_2D> >& pors);
		std::map<int, int>			findCellsAlongLine_alpha(Alpha_shape_2& TT, std::map<Face_handle_2D, int>& sCells);
		std::set<int>				findPoresAlongLineForOnePoint_alpha(Alpha_shape_2& TT,std::vector<std::set<Face_handle_2D> >& pors, Vector3r boundaryPressureOnePointStart, Vector3r boundaryPressureOnePointEnd );
		std::set<int>				thermal_findPoresAlongLineForOnePoint_alpha(Alpha_shape_2& TT,std::vector<std::set<Face_handle_2D> >& pors, Vector3r thermal_boundaryPointStart, Vector3r thermal_boundaryPointEnd );
		std::set<int>				findCellsAlongLineForOnePoint_alpha(Alpha_shape_2& TT, std::map<Face_handle_2D, int>& sortCells, Vector3r BCthermalPointsStart, Vector3r BCthermalPointsEnd, int boundNo );
		bool						isEdgeParallelToThermalBC(Face_handle_2D face, Vector3r BCthermalPointsStart, Vector3r BCthermalPointsEnd);

		std::pair<Real,Vector3r>	findEdgeLengthBetweenTwoFaces_and_vector(Face_handle_2D insideFace,Face_handle_2D outsideFace);
		std::pair<Real,Vector3r>	findDistanceBetweenCentersOfTwoPoreTriangles_and_vector(int pore1, int pore2, std::vector<std::set<Face_handle_2D> >& pors);
		void						applyPorePressure(
												Alpha_shape_2& mTT
												, std::vector<Real>& por_pres
												, std::map<Body::id_t,std::set<boost::tuple<Face_handle_2D,Face_handle_2D,int> > >&
												, std::vector<boost::tuple<Body::id_t,Body::id_t,Real,int> >&
												, std::vector<boost::tuple <
																	Real		// ciśnienie w kanale
																	, Vector3r	// wektor kanału (zawiera jego długość)
																	, bool		// true==między trójkątami , false==połączenie wciśnięte między kulki
																	, int		// nr. trójkąta startowego
																	, int		// nr. trójkąta końcowego
																	, Real		// ułamek kanału leżący w startowym trójkącie
															> >& channelShear	// ponumerowane po kanałach
												, bool);


		virtual void                                    action();
		virtual						~VPNengine();
                
		bool						isPerformRemeshing_by_interactions(bool);
		
		void						waitForKeyboard();

		/////////////////////////////////////////////////////////////////////////////////
		//////////////////////////// CRACKS start ///////////////////////////////////////

		std::set<std::pair<Body::id_t,Body::id_t> >	 cracksSetOfAllInteractionsEver
													,cracksSetOfCurrentInteractions
													,cracksSetOfDeletedInteractions;


		std::set<int>								poreCanditateIDsForCracks
													,poreCanditateIDsForCracks_DRAW;

		//////////////////////////// CRACKS  end  ///////////////////////////////////////
		/////////////////////////////////////////////////////////////////////////////////
		
		
		

		// *************************************************************************************************
		// Definition to omit extra computations
		std::map<int, int >							boundaryPores;
		std::map<int, int >							thermal_boundaryPores;
		std::map<int, int >							boundaryCells;
		std::map<int,short int>						cPores;
		std::map<int,short int>						cCells;
		std::vector<Vector3r>						contacts;
		std::set<std::pair<Point_2D, Body::id_t > >	centers_2d;
		std::vector<Point_2D>						points_2d;

		std::map<Body::id_t, std::set< boost::tuple<Point_2D, Real /* r1 */, Real /* r2*/, Real /* d */, Body::id_t /* id2 */ > > >	all_contacts_for_some_sphere_id;
		std::map<Body::id_t , std::vector<Point_2D> >															all_points_around_some_sphere_id;
		boost::tuple<std::vector<boost::tuple<int/*pore1*/,int/*pore2*/,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/, bool> >
					, std::vector<Vector3r>
					, std::vector<bool> >																		findPoreConnect;
		
		std::map<string, boost::tuple<Point_2D, Real /* r1 */, Real /* r2*/, Real /* d */, Body::id_t /* id1 */, Body::id_t /* id2 */ > >	lost_contacts;
		
		bool										is_running_in_DEM_THM_mode;
		// *************************************************************************************************
		
		
		
		/////////////////////////////////////////////////////////////////////////////////
		//////////////////////////// HEAT TRANSFER //////////////////////////////////////
		std::map<Body::id_t, std::tuple<Real, Real, Real, Real>>	cellMaterials;
		
		////////////////////////// HEAT TRANSFER END ////////////////////////////////////
		/////////////////////////////////////////////////////////////////////////////////
		
		
		/////////////////////////////////////////////////////////////////////////////////
		//////////////////////////// PARALLELIZATION ////////////////////////////////////
		int		coresNumber;
		
		////////////////////////// PARALLELIZATION END //////////////////////////////////
		/////////////////////////////////////////////////////////////////////////////////


		YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
		(
			// Class
			VPNengine
			, // Base
			Engine
			, // Doc
			"An engine to generate grid of Virtual Pores in rock and to run CFD simulation (ShaleFlow)"
			, // Attrs

			// GENERAL SETTINGS
			((Real,angleInc,6,,"Angle increment for circles in 2D"))
			((bool,isRemeshingControlLogged,					false,,"Remeshing process can be written into file. true - write log, false - don't write log."))
			((bool,isPerformanceProfilerON,						false,,"Switches performance profiler. true - profiler is ON, false - profiler is OFF."))
			((bool,addMissedChannelsS2SonBoundaries,			false,,"If true adds missed channels of type S2S laying on boundaries."))
			((long,maxIterBetweenRemeshing,						500,,"Maximum number of skipped grid remeshings. Default value is 500 iterations. If 0 is defined maximum number is set (depends on hardware and OS)."))
			((Real,alphaShape2DCoeff,							1.001,,"Min. value of alpha shape. According to this value, the boundary of the sample is generated."))
			((bool,run_in_DEM_THM_mode,							true,,"Switches program between DEM-THM mode and crack path finder mode. true - DEM-THM is ON, false - VPN_crack_engine is ON."))


			// LIQUID PROPERTIES
			((Real,liquidBulkModulus,							2.5e9,,"LIQUID: liquid phase bulk modulus  (Pa)"))
			((Real,liquidCompressibillity,						4.0e-10,,"LIQUID: liquid phase compressibility  (1/Pa)"))
			((Real,liquidDynamicViscosity,						4.06e-4,,"LIQUID: liquid phase dynamic viscosity (default value is 4.06e-4  (Pa * s) for water in temperature of 70 deg C)."))
			((Real,liquidReferenceDensity,						977.36,,"LIQUID: liquid phase reference density  (kg/m3)"))
			((Real,liquidInterfacialTension,					0.0728,,"LIQUID: liquid phase interfacial tension (N/m)"))
			((Real,liquidContactAngle,							45.0,,"LIQUID: liquid-solid contact angle (deg)"))
			((Real,liquidMaxCapillaryAperture,					2e-6,,"LIQUID: maximum value of aperture of capillary  (m)"))
			((Real,liquidMinCapillaryAperture,					1e-9,,"LIQUID: minimum value of aperture of capillary  (m)"))
			((Real,liquidSpecificHeat,							4187.0,,"LIQUID: specific heat if liquid (constant pressure) (J/(kg K)))"))
			((Real,liquidThemalCoefficient,						0.6,,"LIQUID: heat transfer coefficient of liquid (W/(m K)))"))
			((Real,liquidCriticalTemperature,					647.096,,"LIQUID: critical temperature of liquid (K), (default value is for water)))"))
			((Real,liquidCriticalPressure,						22064000.0,,"LIQUID: critical pressure of liquid (Pa), (default value is for water)))"))
			((Real,liquidAccentricCoefficient,					0.344,,"LIQUID: accentric coefficient of liquid (-), (default value is for water)))"))
			((Real,liquidMolecularWeight,						18.01528,,"LIQUID: Molecular weight of liquid  (kg/kmol). (Default is water)"))


			// GENERAL SETTINGS FOR EOS
			((Real,referencePressure,							0.1e6,,"LIQUID: Liquid reference pressure  (Pa) for EOS of barotropic fluid"))
			((Real,fluidRefrenceTemperature,					278.16,,"Homogeneous fluid: reference temperature for enthalpy (K)."))
			((bool,use_Gas_EOS_IdealGas_model,					true,,"FLUID: true - solver will use Equation of State for Ideal Gas, false - solver will use Equation of State for Real Gas"))


			// GAS PROPERTIES
			((Real,gasDynamicViscosity,							2.0507e-5,,"GAS: gas phase dynamic viscosity  (Pa * s)"))
			((Real,gasMolecularWeight,							28.9647,,"GAS: Molecular weight of gas  (kg/kmol). (Default is air)"))
			((Real,gasConstant,									8314.4598,,"GAS: Thermodynamic gas constant  (J/(kmol K))."))
			((Real,operatingTemperature,						343.0,,"GAS: Temperature of rock  (K)."))
			((Real,gasCompressFactor,							1.3015,,"GAS: Gas compressibility factor  (-) at operating temperature. (Default is air)"))
			((Real,gasSpecificHeat,								1006.0,,"GAS: specific heat if gas (constant pressure) (J/(kg K))), default is air"))
			((Real,gasThemalCoefficient,						0.0262,,"GAS: heat transfer coefficient of gas (W/(m K))), default is air"))
			((Real,gasCriticalTemperature,						132.63,,"GAS: critical temperature of gas (K), (default value is for air)))"))
			((Real,gasCriticalPressure,							3786000.0,,"GAS: critical pressure of gas (Pa), (default value is for air)))"))
			((Real,gasAcentricCoefficient,						0.035,,"GAS: acentric coefficient of gas (-), (default value is for air)))"))


			// INITIAL CONDITIONS
			((Real,initialPressure,								0.1e6/*2e6*/,,"FLUID: Initial conditions : pressure value"))
			((Real,initialSphereTemperature,					293.16,,"SPHERE: Initial conditions : temperature value"))
			((Real,initialFluidTemperature,						293.16,,"FLUID: Initial conditions : temperature value"))
			((Real,initialPoreFillRate,							1.0/*2e6*/,,"FLUID: Initial conditions : initial rate of pore water fill (from 0.0 to 1.0)"))


			// FLUID FLOW BOUNDARY CONDITIONS
			((std::vector<Vector3r>,boundaryConditionsPointsStart,		,,"FLUID: Boundary conditions start point"))
			((std::vector<Vector3r>,boundaryConditionsPointsEnd,		,,"FLUID: Boundary conditions end point"))
			((std::vector<std::string>,boundaryConditionsTypes,			,,"FLUID: Boundary conditions type for each start-end line: noBC, pressureBC, fluxBC, periodicBC, free"))
			((std::vector<Real>,boundaryConditionsStartValue,			,,"FLUID: Boundary conditions starting value"))
			((std::vector<Real>,boundaryConditionsEndValue,				,,"FLUID: Boundary conditions ending value"))
			((std::vector<Real>,boundaryConditionsLiquidPhaseFraction,	,,"FLUID: Boundary conditions: liquid phase fraction"))
			((std::vector<Real>,boundaryConditionsIncPerIteration,		,,"FLUID: Boundary conditions increment value per iteration"))
			((std::vector<Real>,boundaryConditionsIncPerSecond,			,,"FLUID: Boundary conditions increment value per second"))
			((std::vector<std::string>,isBCmainFlowPath,				,,"FLUID: Does boundary condition define main flow path?: yes - is main flow path, no - isn't mainflow path "))
			((std::vector<std::string>,isBCconservative,				,,"FLUID: Does fluid boundary conditions shoud be treated in conservating way? true - conservative (BC only on the boundary edge), false - nonconservative (BC in entire volume of Virtual Pore)"))


			// HEAT TRANSFER BOUNDARY CONDITIONS
			((std::vector<Vector3r>,BCthermalPointsStart,				,,"HEAT: Thermal boundary conditions start point"))
			((std::vector<Vector3r>,BCthermalPointsEnd,					,,"HEAT: Thermal boundary conditions end point"))
			((std::vector<std::string>,BCthermalTypes,					,,"HEAT: Thermal boundary conditions type for each start-end line: noBC (adiabatic), temperatureBC, heatfluxBC, convectiveBC"))
			((std::vector<Real>,BCstartValue,							,,"Heat: Thermal boundary conditions start value"))
			((std::vector<Real>,BCendValue,								,,"Heat: Thermal boundary conditions end value"))
			((std::vector<Real>,BCthermalIncPerIteration,				,,"HEAT: Boundary conditions increment value per iteration"))
			((std::vector<Real>,BCthermalIncPerSecond,					,,"HEAT: Boundary conditions increment value per second"))
			((std::vector<Real>,BCthermalConvectiveCoeff,				,,"Heat: Convective boundary conditions - convective heat transfer coefficient (W/(m2K))"))


			// SETTINGS FOR free BOUNDARY CONDITIONS
			((Real,boundaryFreePermeability,					5e-17,,"FLUID: Material permeability for free boundary conditions."))


			// HOW TO APPLY PRESSURE TO SPHERES
			((bool,thickness_2D_is_variable,					true,,"true: for 2D calculations diameter of each sphere is multiplied by max. diameter of spheres, and sample has different thickness for each sphere, false: the sample thickness is exactly max. diameter of spheres [meters]"))
			((bool,thicknessSynchronized,						true,,"FLUID: Synchronize methods of computing: forces from pressure and forces from cohesion: true - synchronize, false - don't synchronize (old method). ONLY FOR CHANNELS BETWEEN SPHERES IN CONTACT."))


			// FLUID: GENERAL SETTINGS
			((bool,applyShearStress,							false,,"FLUID: are shear stresses to be applied to spheres?"))
			((bool,applyRadiusExpansion,						false,,"SOLID: is sphere radius to be expaneded?"))


			// SETTINGS FOR fluxBC BOUNDARY CONDITIONS
			((bool,fluxBCcontrolled,							false,,"FLUID: If prescribed fluid volumetric flux is defined as BC, it can be controlled that pressure can't exceed maximum value. true - controlled, false - do not control pressure."))
			((Real,fluxBCmaxPressure,							0.0,,"FLUID: Maximum value of pressure in pores with prescribed flux defined."))
			((Real,fluxBCpressureHisteresis,					0.0,,"FLUID: Value of pressure deviation in respect to maximum value."))


			// CAPILLARY PRESSURE FLOW RUN DEFINITIONS
			((bool,svr_IncludeCapillaryPressure,				false,,"FLUID: is Capillary pressure included?"))
			((bool,svr_use_SNAP_OFF_model,						false,,"FLUID: is SNAP-OFF capillary model included?"))
			
			// FLUID FLOW SOLVER AND RUN DEFINITIONS
			((Real,svr_CourantNumber,							0.01,,"FLUID: Courant Number."))
			((Real,svr_MaxDEMtimestep,							2e-8,,"FLUID: Maximum timestep due to DEM."))
			((Real,svr_VelTimeDerivLimiter,						1e8,,"FLUID: Maximum value of velocity (max) time derivative."))
			((Real,svr_FractPrecision,							1e-5,,"FLUID: Precision treshold in computing liquid fraction (if it is close to upper or lower limit: 1.0 and 0.0)."))
			((int, svr_FractRoundOrder,							0,,"FLUID: Rounding order in computing liquid fraction (out of upper and lower limits: 1.0 and 0.0). Must be integer value in the range of <0, 14>. Default value is 0. 0 - means do not round value."))
			((bool,svr_CompBoundFluxes,							false,,"FLUID: Computestotal flux (m3/s) of fluid flowing through boundary (true)."))
			((bool,svr_UpdatePoreVolumes,						false,,"FLUID: Compute volume increase at each iteration and transfer data to CFD module. true - update volumes, false - do not update volumes."))
			((Real,svr_UpdatePoreVolLimit,						1e-8,,"FLUID: Limit of pore volume change at 1 time-step = volume change / pore vlolume."))
			((Real,svr_maxGradPressure,							0.1,,"FLUID: maximum pressure gradient (for pressure damping)."))
			
			// HEAT TRANSFER SOLVER AND RUN DEFINITIONS
			((bool,svr_IncludeEnergyEquation,					false,,"HEAT: is energy transport (heat transfer) included?"))
			((bool,svr_IncludeFullEOSmodel,						false,,"HEAT: apply full model of real gas for both phases (heat transfer)? false - for gas phase Real Gas model and for liquid phase barotropic fluid model, true - gas and liquid phase Real Gas model (Peng-Robinson)."))
			((Real,svr_heatCorrectCoeff,						1.5,,"HEAT: correction coefficient (Volume of sphere/Volume of cylinder). Default value is 1.0 - no correction."))
			((bool,svr_heatBCinPoreVolume,						false,,"HEAT: boundary condition can be assigned to pore edge or to pore volume. If true BC is assigned to pore volume, if false BC is assigned to pore edge."))
			((bool,svr_heatEnergyMatPropCurrent,				true,,"HEAT: Material properties in energy conservation equation for current time step. If true - material properties in energy cons. eq. for current time staep, if false - for previous time step."))


			// ILL TRIANGLES DETECTION AND MESH QUALITY IMPROVEMENT
			((bool,improveMeshQuality							,false,,"if true mesh density in pores can be increased. If false standard mesh density is used."))
			((bool,illTrianglesDetect							,false,,"FLUID: detect ill triangles and eliminate from calculations (true), else do not detect (false)."))
			((Real,illSkewnessTreshold							,0.95,,"FLUID: Treshold for triangles elimination: skewness (default value is 0.98)."))
			((Real,illTrianglesVolumeTreshold					,1e-5,,"FLUID: Treshold for triangles elimination: pore volume / average pore volume (default value is 1e-6)."))


			// HOW TO CALCULATE S2S CHANELS HEIGHT
			((Real,initE0Stress									,3.25e-6,,"FLUID: Hydraulic aperture for zero normal stress (m)"))
			((Real,initEInfStress								,1.25e-7,,"FLUID: Hydraulic aperture for inifite normal stress (m),"))
			((Real,initStressFactor								,-0.0045,,"FLUID: Stress factor in exponent (1/Pa)"))


			// HOW TO INCREASE/DECREASE S2S AND T2T CHANNELS HEIGHT (CALIBRATION)
			((Real,channelS2SapertureCoeff,						0.9,,"FLUID: Correction coefficient in equation of hydraulic aperture for the flow between 2 spheres being in contact, [-]. Its value shoud be calibrated."))
			((Real,channelT2TapertureCoeff,						0.011,,"FLUID: Correction coefficient in equation of hydraulic aperture for the flow between 2 triangles, [-]. Its value shoud be calibrated."))


			// CHANNELS HEIGHT INCREASE/DECREASE IN MATERIAL OF DIFFERENT PERMEABILITY
			((Real,flowIncreaseDiffPermMaterial_S2S,			1.0,,"FLUID: Correction coefficient in equation of hydraulic aperture for the flow between 2 spheres being in contact, [-], in material of different pereablity (only for channels S2S). Its value shoud be calibrated."))
			((Real,flowIncreaseDiffPermMaterial_T2T,			1.0,,"FLUID: Correction coefficient in equation of hydraulic aperture for the flow between 2 spheres being in contact, [-], in material of different pereablity (only for channels T2T). Its value shoud be calibrated."))
			((std::string,nameOfDiffPermMaterial,				"",,"FLUID: Label of material of different pereablity."))
			((bool,changeHydrApertBetweenDifferentMaterials,	false,,"FLUID: true - change hydr. apert. between different materials, false - do not change hydr. apert. between different materials."))


			// HOW TO CONTROL PATH FINDER (SNIFFER)
			((Real,increasePeakFlowCoeff,						1,,"FLUID: Inrease coefficient of flow intensity through the fracture leading channel S2S."))
			((Real,increaseUpStreamFlowCoeff,					1,,"FLUID: Coefficient of flow intensity increase along the upstream path of channels T2T."))
			
			((bool,use_pathFinder_Global_Criterion,				true,,"FLUID: true - length and main flow path vetor are computed for total current flow path, false - length and main flow path vetor are computed for cleared zero values of start point."))
			((Real,pathFinder_circle_coeff,						0.35,,"FLUID and CRACK PREDICTION MODE: pathFinder_circle_coeff * max. specimen dimension = radius of circle in which pathFinder is to be searching the main flow path."))
			((Real,lengthWeightValue,							0.4,,"FLUID: Weigth of path distance in sniffer."))
			
			
			// ONLY FOR run_in_DEM_THM_mode=false
			((Real,pathFinder_bottom_circle_coeff,				0.1,,"CRACK PREDICTION MODE: pathFinder_bottom_circle_coeff * max. specimen dimension = radius of circle in which crack_pathFinder is to be searching the start points."))
			((bool,pathFinder_vertical_limits,					true,,"CRACK PREDICTION MODE: true - the crack search limits are vertical, false - the crack search limits are horizontal."))
			((bool,pathFinder_delete_crack_ends,				false,,"CRACK PREDICTION MODE: true - delete crack ends (T2T channels up to first S2S channel), false - do not delete crack ends."))
			((std::string,pathFinder_weight,					"",,"CRACK PREDICTION MODE: string defining expression for computing graph weights."))
			


			// DEBUG DEFINITIONS
			((bool,isRunMode,									true,,"FLUID: Is it run mode?"))
			((bool,isQuietMode,									false,,"FLUID: Is it quiet mode (no messages are displayed)?"))


			// PARALLEL MODE DEFINITIONS
			((int,chunkNo,										1,,"FLUID: Number of chunks (default is 1)"))
			((int,parallelRemeshingCoresNo,						1,,"FLUID: Number of cores in parallel processing (default is 1) used for remeshing"))


			// WHAT AND HOW TO PLOT
			((int,drawMaxIterToSkip,							10,,"FLUID: Number of iterations of simulation to skip interface redrawing.(Value from 0 to 10000)"))
			((bool,drawPress,									true,,"FLUID: What to draw: if true, pressure is drawn"))
			((bool,drawLiquidFract,								false,,"FLUID: What to draw: if true, liquid phase fraction is drawn"))
			((bool,drawGasFract,								false,,"FLUID: What to draw: if true, gas phase fraction is drawn."))
			((bool,drawTemperature,								false,,"FLUID: What to draw: if true, temperature is drawn."))
			((bool,drawEnergy,									false,,"FLUID: What to draw: if true, total energy in fluid and internal energy in solids are drawn."))
			((bool,drawPaletteLimited,							false,,"FLUID: Is the pressure colors palette limited?"))
			((Real,drawPaletteLowerLimit,						0.0,,"FLUID: Lower limit of the pressure colors palette"))
			((Real,drawPaletteUpperLimit,						10000.0,,"FLUID: Upper limit of the pressure colors palette"))
			((Vector3r,drawInitValueColor,						Vector3r(0.0,0.0,0.0),,"Color of values equal or less than initial conditions. Must be from 0 to 1."))


			// CFD SIMULATION RESULTS SAVED IN FILES
			((bool,writeResults,								false,,"FLUID: Are the computing results to be written to file?"))
			((bool,writeMultiResFiles,							false,,"FLUID: The results must be written to one file per iteration. No - false, Yes - true."))
			((int,writeResIterStep,								1000,,"FLUID: Number of iterations to skip writing results to file."))
			((bool,writeBasicResults,							false,,"FLUID: What is to be written to file? All reesults - false, only fluxes (Darcy test) - true."))
			((bool,writeFluxesResults,							false,,"FLUID: What is to be written to file? All reesults - false, only fluxes (Darcy test) - true."))
			((bool,writePrincFlowPath,							false,,"FLUID: Is the principle flow path to be written to file? No - false, Yes - true."))
			((std::string,writeFilePath,						"",,"FLUID: Directory for results files. Must be empty or end with slash: e.g. data/"))
			((bool,writeSpheresContacts,						false,,"FLUID: Are spheres and contacts written to file? No - false, Yes - true."))
			((bool,writeResultsToVTUfile,						false,,"FLUID: Do you want to write results to file of VTU format? No - false, Yes - true."))
			((std::string,writeVTUfilePath,						"",,"FLUID: Directory for results VTU format files. Must be empty or end with slash: e.g. data/"))
			((bool,writeMainPathTrackerToFile,					false,,"FLUID: true - if you want to write to file how main flow path is generatud."))
			((bool,writeCrackPathFinderResultsTofile,			false,,"CRACK PREDICTION MODE: Do you want to write results to file of VTU format? No - false, Yes - true."))

			
			// DEBUG INFO ABOUT NORMAL FORCES BETWEEN SPHERES
			((bool,writeForcesToFile,							false,,"FLUID: Are the normal forces to be written to file?"))
			((Real,writeForcesOverStressValue,					0.0,,"FLUID: Min. limit of stress value to write to file."))

			, // Init
			, // Ctor
			_firstShaleFlowRunCALC	= true;
			iterationNo				= 0;
			dT_CFD					= 0.0;
			simulTime				= 0.0;
			first					= true;
			maxSphereRadius			= 0.0;
			floatPrec				= std::numeric_limits<Real>::epsilon() * 1e-10;
			coresNumber				= 0;
			maxSphereMoveCoeff		= 0.2;
			maxInteractMoveCoeff	= 0.1;
			, // Py
		);
	
		DECLARE_LOGGER;
};


REGISTER_SERIALIZABLE(VPNengine);

} // end of namespace YADE




#ifdef YADE_OPENGL

#include<pkg/common/OpenGLRenderer.hpp>


namespace yade { // Cannot have #include directive inside.

class GlExtra_VPNengine : public GlExtraDrawer
{
private:
	
	
public:
		
	typedef boost::shared_ptr<VPNengine>	ptr_to_VPNengine;

	
	virtual void							render();
	ptr_to_VPNengine						vpnDrawEngine;

	
	YADE_CLASS_BASE_DOC_ATTRS
	(
		// Class
		GlExtra_VPNengine
		,// Base
		GlExtraDrawer
		, // Doc
		"Find an instance of :yref:`VPNengine` and show visually its data."
		, // Attrs
		((Vector3r,color,							Vector3r(0,0,1),/* Attributes: hidden, readonly, etc */,"Triangle colors."))
		((Real,contactMarkingRadius,				0.01,,"Radius for drawing contacts"))
		((bool,drawLines,							false,,"Whether draw lines"))
		((bool,drawLines_PoresOnly,					false,,"Whether draw pores lines only"))
		((bool,drawPoreTriangles,					false,,"Whether draw each triangle and its pore"))
		((bool,drawPores_NO_LIGHT,					false,,"Whether draw each triangle and its pore"))
		((bool,drawContacts,						false,,"Whether draw interaction contacts"))
		((bool,drawPoreCenters,						false,,"Whether draw pore centers"))
		((bool,drawCellCenters,						false,,"Whether draw cell centers"))
		((int ,drawSphereIdSelected,				-1,,"Debug: draw only selected sphere id"))
		((bool,drawSphereId,						false,,"Debug: draw sphere id"))
		((bool,drawPoreId,							false,,"Debug: draw pore id"))
		((bool,drawCellId,							false,,"Debug: draw cell id"))
		((int ,drawSelectedPoreId,					-1,,"Debug: draw only selected pore id"))
		((int ,drawSelectedCellId,					-1,,"Debug: draw only selected cell id"))
		((bool,drawPoreOutsideId,					false,,"Debug: draw pore id outside sphere"))
		((bool,drawChannels,						false,,"Debug: draw pore connection channels"))
		((int ,drawChannelSelected,					-2,,"Debug: >= 0 - draw text for only selected channel, -1 - draw text for all channels, -2 - do not draw text for any channel"))
		((bool,drawChannelsFlowPath,				false,,"CFD: draw channels of primary flow path"))
		((bool,drawCicrcumfrence,					false,,"CFD: draw circumference of the specimen"))
		((bool,drawAlfaShapes,						false,,"CFD: draw Alpha_Shape_2D of the specimen"))
		((Vector3r,drawCircPoreColor,				Vector3r(1.0,0.0,0.0),/* Attributes: hidden, readonly, etc */,"Circumference pores colors."))
		((Vector3r,drawSphereColor,					Vector3r(0.1,0.1,0.1),/* Attributes: hidden, readonly, etc */,"Spheres colors."))
		((bool,drawSphereTriangles,					true,,"Whether draw trinagles in spheres"))
		((Real,lineThickness,						1.0,,"Thickness for drawing lines"))
		((Vector3r,crack_drawColor_T2T,				Vector3r(1.0,0.0,0.0),/* Attributes: hidden, readonly, etc */,"Circumference pores colors."))
		((Vector3r,crack_drawColor_S2S,				Vector3r(1.0,0.0,0.0),/* Attributes: hidden, readonly, etc */,"Circumference pores colors."))
		((Real,crack_lineThickness,					6.0,,"Thickness for drawing lines"))
	);
	
	
	DECLARE_LOGGER;
};

REGISTER_SERIALIZABLE(GlExtra_VPNengine);

} // end of namespace YADE

#endif


