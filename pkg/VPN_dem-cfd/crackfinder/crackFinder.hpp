/*************************************************************************
*  Copyright (C) 2021 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/



#ifndef CRACKFINDER_HPP
#define CRACKFINDER_HPP



#include <lib/serialization/Serializable.hpp>
#include <vector>
#include <boost/smart_ptr/shared_ptr.hpp>
#include <boost/tuple/tuple_comparison.hpp>

#include <core/Body.hpp>

#include <fstream>
#include <iostream>
#include <string>

#include <Eigen/Sparse>
#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>

#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>
#include <pkg/VPN_dem-cfd/cfd/errmess.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/poreconnects.hpp>
#include <pkg/VPN_dem-cfd/cfd/poresystem.hpp>
#include <pkg/VPN_dem-cfd/cfd/redefine.hpp>
#include <pkg/VPN_dem-cfd/cfd/fluidflowsystem.hpp>

#include <boost/graph/graph_traits.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/dijkstra_shortest_paths_no_color_map.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/property_map/vector_property_map.hpp>
#include <boost/type_traits.hpp>




namespace yade { // Cannot have #include directive inside.


using namespace boost;


class crackFinder: public Serializable
{
public:

	virtual ~crackFinder();
	

	bool		isQuietMode;
	std::string writeFilePath;							/* Directory for results files */
	bool		writeMainPathTrackerToFile;				/* true - if you want to write to file how main flow path is generated */
	Real		pathFinder_circle_coeff;				/* pathFinder_circle_coeff * max. specimen dimension = radius of circle in which pathFinder is to be searching the main flow path */
	Real		pathFinder_bottom_circle_coeff;			/* CRACK PREDICTION MODE: pathFinder_bottom_circle_coeff * max. specimen dimension = radius of circle in which crack_pathFinder is to be searching the start points. */
	bool		pathFinder_vertical_limits;				/* true - the crack search limits are vertical, false - the crack search limits are horizontal */
	bool		pathFinder_delete_crack_ends;			/* CRACK PREDICTION MODE: true - delete crack ends (T2T channels up to first S2S channel), false - do not delete crack ends. */
	bool		writeCrackPathFinderResultsTofile;		/* Do you want to write Crack PathFinder results to file? No - false, Yes - true. */
	
	
	bool		crack_generateCrackPaths(fluidflowsystem& porecracksys, std::vector< Eigen::Vector3d >& firstIterStartPoint
											, int _opMode
											, std::ofstream& _debugFile
											, long int _incNumber
											, std::ofstream& _errorFile
											, std::vector<Vector3r> startPointsBC
											, std::vector<Vector3r> endPointsBC
											, std::vector<std::string> isMainFlowPath
											, std::set<int>& channelsOnPath
											, Real specimenMaxSize
											, std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool,Real, Real, Vector3r, Vector3r, bool> >& all_channels_by_checksum
											, int coresNumber
											, int chunkNo);
	
	
	
	YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY
	( // Class
		crackFinder
		, // Base
		Serializable
		, // Doc
		"crackFinder"
		, // Attrs
		//((long int,cNumber,/* wartość domyślna */, /* atrybuty typu (Attr::noSave|Attr::readonly) */ ,"cell number"))
		, // Init        ← incializator () : zmienna(wartość)
		, // Ctor        ← ciało konstruktora
		runInteration = 0;
		, // Py
	)

	DECLARE_LOGGER;
	
	
private:
	

	enum graphDirectionType
	{
		vertical_UP,
		vertical_DOWN,
		horizontal_RIGHT,
		horizontal_LEFT
	};
	
	
	graphDirectionType																				graphDirection;
	
	
	
	// TREE DEFINITIONS ************************************************************
	typedef property<vertex_distance_t, Real , property<vertex_name_t, int> >						VertexProperty;
	typedef property<edge_weight_t, Real>															EdgeProperty;
	typedef adjacency_list< setS, vecS, undirectedS, VertexProperty, EdgeProperty >					graph_t;
    typedef graph_traits< graph_t >::vertex_descriptor												vertex_descriptor;
    typedef std::pair< int, int >																	Edge;

	
	std::ofstream																					debugPathFiner;
	std::ofstream																					resultsCrackFile;
	int																								runInteration;
	
	
	
	// TREE UTILITIES METHODS ******************************************************
	Real												getDuctAngle(poreconnects cDuct, int startPoreNo, const std::vector< Eigen::Vector3d >& firstIterFlowVect);
	
	bool												findBoundaryPores(fluidflowsystem& porecracksys,
																			std::vector< Eigen::Vector3d >& firstIterStartPoint,
																			std::vector<Vector3r> startPointsBC,
																			std::vector<Vector3r> endPointsBC,
																			std::vector<std::string> isMainFlowPath,
																			std::vector< Eigen::Vector3d >& firstIterFlowVect);
	
	bool												findPrincipleFlowVector(int no_path, pore startPore, std::vector< Eigen::Vector3d >& firstIterStartPoint,
																			std::vector<Vector3r> startPointsBC,
																			std::vector<Vector3r> endPointsBC,
																			std::vector< Eigen::Vector3d >& firstIterFlowVect);
	
	std::pair< int, int >								getStartChannel(fluidflowsystem& porecracksys, std::vector< Eigen::Vector3d >& firstIterStartPoint, const std::vector< Eigen::Vector3d >& firstIterFlowVect);
	
	void												writeToErrorFile(char errStr[], std::ofstream& _errorFile);

	std::pair< bool, Eigen::Vector3d >					getIntersecPoint_2_Segements(Eigen::Vector3d sPoint1, Eigen::Vector3d ePoint1, Eigen::Vector3d sPoint2, Eigen::Vector3d ePoint2);
	
	int													findChannel(std::map<int, std::pair<int, int>>& channelsList, int sPoreNo, int ePoreNo);
	
	Eigen::Vector3d										getEndPoint(fluidflowsystem& porecracksys, Eigen::Vector3d startPoint, std::set<int>& poresList, Real specimenMaxSize);
	// *****************************************************************************
	
	
	
	
	
	// TREE METHODS ****************************************************************
	bool												crack_pathFinder(long int incNumber, std::pair< int, int > startPair
																	, fluidflowsystem& porecracksys
																	, std::set<int>& channelsOnPath
																	, Real specimenMaxSize
																	, Eigen::Vector3d startPoint
																	, std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool,Real, Real, Vector3r, Vector3r, bool> >& all_channels_by_checksum
																	, int coresNumber
																	, int chunkNo);
	
	bool												crack_treeGenerator(std::pair< int, int >& startFrom, fluidflowsystem& porecracksys, Real specimenMaxSize, Eigen::Vector3d startPoint, std::set<int>& channelsOnPath,
																				std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool,Real, Real, Vector3r, Vector3r, bool> >& all_channels_by_checksum,
																				int coresNumber, int chunkNo);
	
	// new list pore no., pore no. in old list
	std::set<int>										generatePoresList(fluidflowsystem& porecracksys, Real specimenMaxSize, Eigen::Vector3d startPoint);
	
	std::vector<int>									generateGolePoresList(fluidflowsystem& porecracksys, Real specimenMaxSize, Eigen::Vector3d startPoint, std::set<int>& poresList, std::map<int, std::pair<int, int>>& channelsList);
	
	std::vector<int>									generateSourcePoresList(fluidflowsystem& porecracksys, Real specimenMaxSize, Eigen::Vector3d startPoint, std::set<int>& poresList, std::map<int, std::pair<int, int>>& channelsList);
	
	bool												is_pore_inside_bounding_box(Point_2D poreGC, Real specimenMaxSize, Eigen::Vector3d startPoint);
	
	std::map<int, std::pair<int, int>>					generateChannelsList(fluidflowsystem& porecracksys, std::set<int>& poresList, Real specimenMaxSize, Eigen::Vector3d startPoint);
	
	bool												generateCrackTree(std::pair< int, int >& startFrom, fluidflowsystem& porecracksys, std::set<int>& poresList, std::map<int, std::pair<int, int>>& channelsList,
																			std::set<int>& channelsOnPath, std::vector<int>& golePoresList, std::vector<int>& sourcePoresList,
																			std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool,Real, Real, Vector3r, Vector3r, bool> >& all_channels_by_checksum,
																			Real specimenMaxSize, int coresNumber, int chunkNo);
	
	void												writeCrackPathToFile(fluidflowsystem& porecracksys, std::list<int>& selectedPath);
	
	std::map<string, int>								getChannelS2Ssegments(std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool,Real, Real, Vector3r, Vector3r, bool> >& all_channels_by_checksum);
	// *****************************************************************************

};


} // end of namespace YADE

#endif /* CRACKFINDER_HPP */

