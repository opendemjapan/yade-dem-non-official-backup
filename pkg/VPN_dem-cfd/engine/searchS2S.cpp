/*************************************************************************
*  Copyright (C) 2021 by Marek Krzaczek                                   *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/



#include <pkg/VPN_dem-cfd/engine/searchS2S.hpp>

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
	
	
YADE_PLUGIN((searchS2S));
CREATE_LOGGER(searchS2S);
	
	
	

searchS2S::~searchS2S()
{
}



std::string searchS2S::generateChecksum(Body::id_t sphere_1, Body::id_t sphere_2)
{
	return std::to_string(std::min(sphere_1, sphere_2)) + " " + std::to_string(std::max(sphere_1, sphere_2));
}


bool searchS2S::is_BC_circumference_pore(Alpha_shape_2& TT, Face_handle_2D pore_face, std::vector<Vector3r>& BC_start_points, std::vector<Vector3r>& BC_end_points)
{
	bool			isOnBoundary = false;
	int				noBC = (int)BC_start_points.size();
	
	
	
	for (int i = 0; i < 3; i++)
	{
		Face_handle_2D	neighbor = pore_face->neighbor(i);
		
		if (TT.classify(neighbor, TT.get_alpha()) == TT.INTERIOR)
		{
			Point_2D		sEdge = pore_face->vertex(pore_face->ccw(i))->point();
			Point_2D		eEdge = pore_face->vertex(pore_face->cw(i))->point();
			Segment_2D		edge_seg(sEdge, eEdge);
			
			for (int j = 0; j < noBC; j++)
			{
				Point_2D	sBC(BC_start_points[j][0], BC_start_points[j][1]);
				Point_2D	eBC(BC_end_points[j][0], BC_end_points[j][1]);
				Segment_2D	BC_seg(sBC, eBC);


				if (CGAL::do_intersect(edge_seg, BC_seg))
				{
					CGAL::cpp11::result_of<Kexact::Intersect_2(Kexact::Segment_2, Kexact::Segment_2)>::type intersect_Exact;
					IK_to_EK				to_exact;
					EK_to_IK				to_inexact;
					Kexact::Segment_2		BC_exact;
					Kexact::Segment_2		edge_exact;


					BC_exact = to_exact(BC_seg);
					edge_exact = to_exact(edge_seg);

					intersect_Exact = CGAL::intersection(BC_exact, edge_exact);

					if (intersect_Exact)
					{ 
						Kexact::Point_2*	point_intersect_Exact;

						point_intersect_Exact   = boost::get< Kexact::Point_2 >(&*intersect_Exact);

						if (bool(point_intersect_Exact))
						{
							isOnBoundary = true;
							break;
						}
					}
				}
			}
		}
	}
	

	
	return isOnBoundary;
}



bool searchS2S::is_circumference_pore(Alpha_shape_2& TT, Face_handle_2D pore_face)
{
	bool			isOnBoundary = false;
	
	
	for (int i = 0; i < 3; i++)
	{
		Face_handle_2D	neighbor = pore_face->neighbor(i);
		
		if (TT.classify(neighbor, TT.get_alpha()) != TT.INTERIOR)
		{
			isOnBoundary = true;
			break;
		}
	}
	
	return isOnBoundary;
}


std::pair<Real, Vector3r > searchS2S::findEdgeLengthBetweenTwoFaces_and_vector(Face_handle_2D insideFace, Face_handle_2D outsideFace, shaleTools& stools)
{
	Point_2D v1(-1000,-1000),v2(-1000,-1000);
	boost::tie(v1,v2) = stools.znajdz_dwa_wspolne_wierzcholki(insideFace,outsideFace);
	Real dist = std::sqrt(std::pow(v1.x() - v2.x() ,2.0)+std::pow(v1.y() - v2.y() ,2.0));
	return std::make_pair( dist, Vector3r(v1.x() - v2.x() , v1.y() - v2.y() , 0 ) );
}


std::pair<Real,Vector3r> searchS2S::findDistanceBetweenCentersOfTwoPoreTriangles_and_vector(int pore1, int pore2, std::vector<std::set<Face_handle_2D> >& porss)
{
	Face_handle_2D f1 = *porss[pore1].begin();
	Face_handle_2D f2 = *porss[pore2].begin();

	K::Triangle_2 triangle1( f1 ->vertex(0)->point() , f1 ->vertex(1)->point() , f1 ->vertex(2)->point());
	K::Triangle_2 triangle2( f2 ->vertex(0)->point() , f2 ->vertex(1)->point() , f2 ->vertex(2)->point());

	Point_2D ctr1 = CGAL::centroid(triangle1);
	Point_2D ctr2 = CGAL::centroid(triangle2);

	return std::make_pair(std::sqrt(  (ctr1.x()-ctr2.x())*(ctr1.x()-ctr2.x())
	                                + (ctr1.y()-ctr2.y())*(ctr1.y()-ctr2.y()) )
		, Vector3r(  ctr1.x()-ctr2.x()  ,  ctr1.y()-ctr2.y() , 0  ) );
}




/// FIXME
/// FIXME   Uwaga, obecnie findPoreConnections nie znajdzie takich przesmyków pomiędzy kulkami które:
/// FIXME     - kulki są zbyt daleko od siebie żeby wykryć kontakt
/// FIXME     - nigdy się nie stykały
/// FIXME     - jednocześnie są zbyt blisko przez co trójkąty się stykają tylko czubkami, narożnikami. I nie ma przejścia
/// FIXME   mógłbym może to usunąć stosując radiusFactor żeby wykrywać interakcje na większą odległość, a może jakoś inaczej
/// FIXME

boost::tuple<
	  std::vector<boost::tuple<int/*pore1*/,int/*pore2*/,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/, bool /* pseudo S2S */> >
	, std::vector<Vector3r>
	, std::vector<bool>
	>
searchS2S::findPoreConnections(
								Alpha_shape_2&														TT
								, Scene*															scene
								, std::set<std::pair<Face_handle_2D, Body::id_t> >&					faces_InsideSpheres2d_sphereId
								, bool																check_extra_channels
								, std::set<std::pair<int,int> >&									extra_chan
								, std::vector<std::set<Face_handle_2D> /* maybe add color */ >&		pores_individual_triangles
								, std::vector<std::set<Face_handle_2D> /* maybe add color */ >&		pore_groups // porrr
								, std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >&	faces_in_cont_with_spheres
								, std::vector< boost::tuple<int, int, Body::id_t, Body::id_t> >&	chnS2S
								, std::vector<Vector3r>&											boundaryConditionsPointsStart
								, std::vector<Vector3r>&											boundaryConditionsPointsEnd
								, string															nameOfDiffPermMaterial
								, bool																changeHydrApertBetweenDifferentMaterials
								, std::vector< std::pair<bool, std::string> >&						channelsMaterials
								, int																opMode
								, std::ofstream&													debugFile
								, std::ofstream&													errorFile
								, shaleTools&														stools
								, bool																addMissedChannelsS2SonBoundaries
								, std::multimap<string, boost::tuple<int, int, Body::id_t, Body::id_t, bool/* między trójkątami */, Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/, bool /* pseudo S2S */>>&
													all_channels_by_checksum /* pore_id , pore_id ; sphere_id , sphere_id */)
{
	bool														err = false;
	std::vector<boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/, bool /* pseudo S2S */> > ret_channels; // pore_id , pore_id ; sphere_id , sphere_id
	std::vector<bool>											ret_problems; // FIXME - niepotrzebne
	std::vector<Vector3r>										ret_centers;  // środki_kanałów_x_y[channel_id]
	searchS2S													additionalChannels;

	// koncepcja algorytmu:
	// jeżeli dwie kulki się ze sobą stykają (są w all_interactions) to znaczy że musi być między nimi kanał.
	// więc sprawdzam wszystkie pory dookoła jednej oraz drugiej kulki.
	// biorę część wspólną obu zbiorów - kanał musi łączyć te dwie pory!


	///////////// XXX FIXME FIXME FIXME: /home/salomea/yade_16_10_baza/Uwaga-potrzebuje-CGAL-forced_triangulation-z-wymuszonymi-bokami.xcf
	// XXX FIXME - Uwaga, po wprowadzeniu eachTriangleIsAPore pojawił się problem taki, że 'część wspólna obu zbiorów' nie może już działać
	//             ponieważ w obu zbiorach mogą się trafić różne trójkąty, które poprzednio należały do tego samego 'starego dużego pora'
	//             Muszę jakoś tę sytuację wykryć.
	//             Mogę optymistycznie założyć że te dwa trójkąty będą miały wspólny bok, lecz to wcale nie musi być prawda.
	//             Za to na pewno będą miały wspólny jeden wierzchołek. I
	//             to będzie ten wierchołek najbliżej kontaktu. Może w ten
	//             sposób uda mi się to rozwiązać?
	//             Np. może zamiast brać część wspólną z numerów trójkątów brałbym część wspólną z ich wierzchołków?
	//             To ma szanse zadziałać. (a w 3D to by była część wspólna odcinków?)

	// FIXME (25) DODATEK: muszę zapamiętywać 'czubki' żeby wiedzieć który vertex trójkąta styka się z kanałem. Na razie tego nie robię, wykrywam je potem ponownie :(

	
	
	
	// SZUKANIE KANAŁÓW    S2S     **********************************************************************************
	int no_channels = 0;
	
	for (std::vector< boost::tuple<int, int, Body::id_t, Body::id_t> >::iterator ch_S2S = chnS2S.begin(); ch_S2S != chnS2S.end(); ch_S2S++)
	{
		Body::id_t sphere_1 = boost::get<2>(*ch_S2S);
		Body::id_t sphere_2 = boost::get<3>(*ch_S2S);

		const Sphere* s1 = dynamic_cast<Sphere*>(((*(scene->bodies))[sphere_1])->shape.get());
		const Sphere* s2 = dynamic_cast<Sphere*>(((*(scene->bodies))[sphere_2])->shape.get());
		const Material* m1 = dynamic_cast<Material*>(((*(scene->bodies))[sphere_1])->material.get());
		const Material* m2 = dynamic_cast<Material*>(((*(scene->bodies))[sphere_2])->material.get());
		
		if (not (s1 and s2))
		{
			std::cerr << "CRITICAL ERROR: There are no spheres!!\n";
			exit(1);
		}

		Real r1 = s1->radius;
		Real r2 = s2->radius;
		Vector3r& pos1 = ((*(scene->bodies))[sphere_1])->state->pos;
		Vector3r& pos2 = ((*(scene->bodies))[sphere_2])->state->pos;
		Vector3r diff    = pos2-pos1;
		Real     d       = diff.norm();
		Real     y1      = (d*d + r1*r1 - r2*r2)/(2*d);  // FIXME (22) trzy razy ten sam wzór !!
		Vector3r normal  = diff/d;
		Vector3r contact = pos1 + normal*y1;
		Point_2D ctr1zz(-100,-100);// = CGAL::centroid(triangle1);
		Point_2D ctr2zz(-100,-100);// = CGAL::centroid(triangle2);


		{
			bool nielegalny_trojkat = false;
			int pore1 = boost::get<0>(*ch_S2S);
			int pore2 = boost::get<1>(*ch_S2S);
			Face_handle_2D face1 = *(pores_individual_triangles[pore1].begin());
			Face_handle_2D face2 = *(pores_individual_triangles[pore2].begin());
			K::Triangle_2  triangle1(face1 ->vertex(0)->point(),face1->vertex(1)->point(),face1->vertex(2)->point());
			K::Triangle_2  triangle2(face2 ->vertex(0)->point(),face2->vertex(1)->point(),face2->vertex(2)->point());
			Point_2D ctr1 = CGAL::centroid(triangle1);
			Point_2D ctr2 = CGAL::centroid(triangle2);

			ctr1zz=ctr1;
			ctr2zz=ctr2;

			// długość kanału jest zdecydowanie większa niż suma promieni kulek
			Real dist_12 = std::sqrt(std::pow(ctr1.x()-ctr2.x(),2.0) + std::pow(ctr1.y()-ctr2.y(),2.0));

			if (dist_12 > 2.1*std::max(r1,r2) )
				nielegalny_trojkat = true;

			Vector3r kanal_vect(ctr1.x()-ctr2.x() , ctr1.y()-ctr2.y() , 0);

			// wektor będący kierunkiem kanału ma być prostopadły do wektora łączącego środki dwóch kulek
			if ( std::fabs( diff.dot(kanal_vect) ) > 0.15 )
				nielegalny_trojkat = true;

			// środek kanału jest w zupełnie innym miejscu niż punkt styku obu kulek
			Vector3r srodek_kanalu( (ctr1.x()+ctr2.x())*0.5 ,  (ctr1.y()+ctr2.y())*0.5 , 0);
			Vector3r srodek_kanalu__do__kontaktu = srodek_kanalu - contact;

			if ( srodek_kanalu__do__kontaktu.norm() > (r1+r2)*0.2 )
				nielegalny_trojkat = true;

			if (nielegalny_trojkat)
				continue;

			// teraz mam w pore_group[0]->second listę indywidualnych trójkątów posortowanych według odległości

			if (ctr1zz.x()==-100 and ctr1zz.y() == -100 and ctr2zz.x()==-100 and ctr2zz.y() == -100)
			{
				std::cerr << "\nCRITICAL ERROR: Can't continue remeshing.\n\n";
				exit(1);
			}


			// TO JEST KANAŁ    S2S     **********************************************************************************
			ret_channels.push_back(boost::make_tuple(
				  pore1
				, pore2
				, std::min(sphere_1, sphere_2)
				, std::max(sphere_1, sphere_2)
				//,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */
				, false                       , 0                , 0
				, Vector3r(ctr1zz.x(),ctr1zz.y(),0)
				, Vector3r(ctr2zz.x(),ctr2zz.y(),0)
				, false
				));
			
			if (opMode == debugMode )
			{
				debugFile << "S2S channel [" << no_channels << "] data:   pore 1 = " << pore1 << ",   pore 2 = " << pore2 << ",   sphere 1 = " << std::min(sphere_1, sphere_2)
					<< ",   sphere 2 = " << std::max(sphere_1, sphere_2) << ",   centrod 1 = " << Vector3r(ctr1zz.x(),ctr1zz.y(),0) << ",   centroid 2 = " << Vector3r(ctr2zz.x(),ctr2zz.y(),0) << "\n";
				debugFile.flush();
			}
			
			no_channels++;
			
			
			
			// Okreslenie czy kanal S2S lezy w materiale o innej przepuszczalnosci
			if (nameOfDiffPermMaterial != "")
			{
				if ( (changeHydrApertBetweenDifferentMaterials) && ( (m1->label == nameOfDiffPermMaterial) || (m2->label == nameOfDiffPermMaterial) ) )
					channelsMaterials.push_back( std::pair<bool, std::string>(true, nameOfDiffPermMaterial) );
				else if ( (!changeHydrApertBetweenDifferentMaterials) && ( (m1->label == nameOfDiffPermMaterial) && (m2->label == nameOfDiffPermMaterial) ) )
					channelsMaterials.push_back( std::pair<bool, std::string>(true, nameOfDiffPermMaterial) );
				else
					channelsMaterials.push_back( std::pair<bool, std::string>(false, "") );
			}
			else
				channelsMaterials.push_back( std::pair<bool, std::string>(false, "") );
			
			ret_centers.push_back(contact);
		}
	}
	// **************************************************************************************************************
	
	
	if (opMode == debugMode )
	{
		debugFile << "\nNumber of S2S   channels = " << ret_channels.size() << "\n";
		debugFile.flush();
	}
	
	
	if ((int)chnS2S.size() != no_channels)
	{
		int archChenS2Sno = chnS2S.size();

		errorFile << "WARNING: After channels refinement,  " << archChenS2Sno-no_channels << "  of ILL channel(s) has(have) been deleted\n";
		errorFile.flush();
	}

	
	
	
	no_channels = 0;
	
	// DODAWANIE KANAŁÓW   T2T     **********************************************************************************
	if (check_extra_channels)
	{
		// SZUKANIE KANAŁÓW    T2T     **********************************************************************************
		for (std::set<std::pair<int,int> >::iterator it_ex = extra_chan.begin() ; it_ex != extra_chan.end() ; it_ex++)
		{
			int pore1 = it_ex->first;
			int pore2 = it_ex->second;
			Body::id_t sphere1 = -1;
			Body::id_t sphere2 = -1;


			Face_handle_2D f1 = *pores_individual_triangles[pore1].begin();
			Face_handle_2D f2 = *pores_individual_triangles[pore2].begin();

			K::Triangle_2 triangle1( f1 ->vertex(0)->point() , f1 ->vertex(1)->point() , f1 ->vertex(2)->point());
			K::Triangle_2 triangle2( f2 ->vertex(0)->point() , f2 ->vertex(1)->point() , f2 ->vertex(2)->point());
			Point_2D ctr1 = CGAL::centroid(triangle1);
			Point_2D ctr2 = CGAL::centroid(triangle2);

			Real edgeLen = 0;
			Vector3r edgeVec(0,0,0);
			
			boost::tie(edgeLen,edgeVec) = findEdgeLengthBetweenTwoFaces_and_vector(f1, f2, stools);

			Real pcLen  = 0;
			Vector3r chanVec(0,0,0);
			
			boost::tie(pcLen,chanVec) = findDistanceBetweenCentersOfTwoPoreTriangles_and_vector(pore1,pore2,pores_individual_triangles);

			Real sinus_kata_pomiedzy_kanalem_a_wspolnym_bokiem_trojkatow =  (edgeVec.cross(chanVec)).norm()/(edgeVec.norm() * chanVec.norm() );
			Real pcWidth = edgeLen*sinus_kata_pomiedzy_kanalem_a_wspolnym_bokiem_trojkatow;
			
			Vector3r contact( (ctr1.x()+ctr2.x())*0.5,(ctr1.y()+ctr2.y())*0.5,0);
			
			

			// Find spheres in contact with pores
			if (faces_in_cont_with_spheres.size() > 0)
			{
				if (faces_in_cont_with_spheres.lower_bound(f1) != faces_in_cont_with_spheres.end())
					sphere1 = faces_in_cont_with_spheres.lower_bound(f1)->second.first;

				if (faces_in_cont_with_spheres.lower_bound(f2) != faces_in_cont_with_spheres.end())
					sphere2 = faces_in_cont_with_spheres.lower_bound(f2)->second.first;
			}

			
			// TO JEST KANAŁ   T2T
			ret_channels.push_back(boost::make_tuple(
				  pore1
				, pore2
				, std::min(sphere1, sphere2)
				, std::max(sphere1, sphere2)
				//,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */
				, true                       , pcWidth                , pcLen
				, Vector3r(ctr1.x(),ctr1.y(),0)
				, Vector3r(ctr2.x(),ctr2.y(),0)
				, false
				));

			ret_centers.push_back(contact);
			
			no_channels++;

			// To jest kanał T2T. Również sprawdza się w jakim materiale leży
			if (nameOfDiffPermMaterial != "")
			{
				std::pair<Body::id_t, Body::id_t> bodies = stools.findBodiesAroundT2Tchannel(pore1, pore2, pore_groups, faces_InsideSpheres2d_sphereId);

				if ( (bodies.first < 0) || (bodies.second < 0) )
					channelsMaterials.push_back( std::pair<bool, std::string>(false, "") );
				else
				{
					const Material* m1 = dynamic_cast<Material*>(((*(scene->bodies))[bodies.first])->material.get());
					const Material* m2 = dynamic_cast<Material*>(((*(scene->bodies))[bodies.second])->material.get());


					if ( (changeHydrApertBetweenDifferentMaterials) && ( (m1->label == nameOfDiffPermMaterial) || (m2->label == nameOfDiffPermMaterial) ) )
						channelsMaterials.push_back( std::pair<bool, std::string>(true, nameOfDiffPermMaterial) );
					else if ( (!changeHydrApertBetweenDifferentMaterials) && ( (m1->label == nameOfDiffPermMaterial) && (m2->label == nameOfDiffPermMaterial) ) )
						channelsMaterials.push_back( std::pair<bool, std::string>(true, nameOfDiffPermMaterial) );
					else
						channelsMaterials.push_back( std::pair<bool, std::string>(false, "") );
				}
			}
			else
				channelsMaterials.push_back( std::pair<bool, std::string>(false, "") );
		}
	}
	// **************************************************************************************************************
	

	
	err = false;
	if (addMissedChannelsS2SonBoundaries)
		err = findAditionalPoreConnections_S2S_on_boundaries(TT, scene, pores_individual_triangles, ret_channels, ret_centers, channelsMaterials, boundaryConditionsPointsStart,
																	boundaryConditionsPointsEnd, nameOfDiffPermMaterial, changeHydrApertBetweenDifferentMaterials, channelsMaterials);
	
	
	
	
	// UZUPEŁNIANIE BRAKUJĄCYCH KANAŁÓW S2S *************************************************************************
	if (!err)
		err = findAditionalPoreConnections_S2S(TT, scene, pores_individual_triangles, ret_channels, ret_centers, channelsMaterials, boundaryConditionsPointsStart,
															boundaryConditionsPointsEnd, nameOfDiffPermMaterial, changeHydrApertBetweenDifferentMaterials, channelsMaterials, true, all_channels_by_checksum);

	if (!err)
		err = findAditionalPoreConnections_S2S(TT, scene, pores_individual_triangles, ret_channels, ret_centers, channelsMaterials, boundaryConditionsPointsStart,
																boundaryConditionsPointsEnd, nameOfDiffPermMaterial, changeHydrApertBetweenDifferentMaterials, channelsMaterials, false, all_channels_by_checksum);


	if (err)
	{
		std::cerr << "\nCRITICAL ERROR: Can't continue ading channels.\n\n";
		exit(1);
	}
	
	
	ret_problems.resize(ret_channels.size(),false); // FIXME - niepotrzebne
	// **************************************************************************************************************
	
	
	if (opMode == debugMode )
	{
		debugFile <<   "Number of T2T   channels = " << no_channels << "\n";
		debugFile <<   "Total number of channels = " << ret_channels.size() << "\n\n";
		debugFile.flush();
	}
	
	
	


	if (err || (ret_channels.size() != ret_centers.size()) or (ret_problems.size() != ret_channels.size()) or ( (nameOfDiffPermMaterial != "") && (channelsMaterials.size() != ret_channels.size()) ) )
	{
		std::cerr << "ERROR: (ret_channels.size() != ret_centers.size()) or (ret_problems.size() != ret_channels.size() or channelsMaterials.size() != ret_channels.size()\n";
		exit(1);
	};

	return boost::make_tuple(ret_channels,ret_centers,ret_problems);
};





bool searchS2S::findAditionalPoreConnections_S2S(
											Alpha_shape_2& TT
											, Scene* scene
											, std::vector<std::set<Face_handle_2D>>& pores_individual_triangles
											, std::vector<boost::tuple<int,int,Body::id_t,Body::id_t,bool
											, Real, Real , Vector3r , Vector3r, bool >>& ret_channels
											, std::vector<Vector3r>& ret_centers
											, std::vector< std::pair<bool, std::string>>& retChannelsMaterials
											, std::vector<Vector3r>& boundaryConditionsPointsStart
											, std::vector<Vector3r>& boundaryConditionsPointsEnd
											, string nameOfDiffPermMaterial
											, bool changeHydrApertBetweenDifferentMaterials
											, std::vector< std::pair<bool, std::string> >& channelsMaterials
											, bool startS2S
											, std::multimap<string, boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/, bool> >&
													all_channels_by_checksum /* pore_id , pore_id ; sphere_id , sphere_id */)
{
	bool		err = false;

	
	
	
	// UZUPEŁNIANIE BRAKUJĄCYCH KANAŁÓW S2S *************************************************************************
	std::multimap<int, boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/, bool> >
											all_channels_by_pore_no; // pore_id , pore_id ; sphere_id , sphere_id
	std::multimap<Body::id_t, boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/, bool> >
											all_channels_by_body_id; // pore_id , pore_id ; sphere_id , sphere_id
	std::map<int, Face_handle_2D>			pores_to_check;
	int										pore_id = 0;
	
	all_channels_by_pore_no.clear();
	all_channels_by_checksum.clear();
	pores_to_check.clear();
	all_channels_by_body_id.clear();
	
	
	// PRZEPISZ KONTENERY Z KANAŁAMI DO KONTENERÓW POSORTOWANYCH MULTIMAP
	// Kontener all_channels_by_pore_no zawiera:
	//		key		:	int			- numer pora
	//		argument:	int			- numer pora 1
	//					int			- numer pora 2
	//					Body::id_t	- numer kulki 1 (mniejszy)
	//					Body::id_t	- numer kulki 2 (mniejszy)
	//					bool		- czy to jest kanał T2T (true) czy kanał S2S (false)
	//					Real		- wysokość kanału (jeżeli S2S to 0.0)
	//					Real		- długość kanału (jeżeli S2S to 0.0)
	//					Vector3r	- punkt początkowy kanału
	//					Vector3r	- punkt końcowy kanału
	//
	// Kontener all_channels_by_checksum zawiera:
	//		key		:	string		- checksum generowany z numerów obu kulek w kontakcie
	//		argument:	int			- numer pora 1
	//					int			- numer pora 2
	//					Body::id_t	- numer kulki 1 (mniejszy)
	//					Body::id_t	- numer kulki 2 (mniejszy)
	//					bool		- czy to jest kanał T2T (true) czy kanał S2S (false)
	//					Real		- wysokość kanału (jeżeli S2S to 0.0)
	//					Real		- długość kanału (jeżeli S2S to 0.0)
	//					Vector3r	- punkt początkowy kanału
	//					Vector3r	- punkt końcowy kanału
	for (std::vector<boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real , Real , Vector3r , Vector3r, bool >>::iterator it = ret_channels.begin(); it != ret_channels.end(); it++)
	{
		Body::id_t		id_body_1 = it->get<2>();
		Body::id_t		id_body_2 = it->get<3>();
		string			checksum = generateChecksum(id_body_1, id_body_2);
		
		all_channels_by_pore_no.insert( std::pair<int, boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real , Real , Vector3r , Vector3r, bool >>(it->get<0>(), *it));
		all_channels_by_pore_no.insert( std::pair<int, boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real , Real , Vector3r , Vector3r, bool >>(it->get<1>(), *it));
		
		all_channels_by_checksum.insert( std::pair<string, boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real , Real , Vector3r , Vector3r, bool >>(checksum, *it));
		
		all_channels_by_body_id.insert(std::pair<Body::id_t, boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real , Real , Vector3r , Vector3r, bool >>(id_body_1, *it));
		all_channels_by_body_id.insert(std::pair<Body::id_t, boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real , Real , Vector3r , Vector3r, bool >>(id_body_2, *it));
	}
	
	
	
	// ZNAJDŹ PORY, KTÓRE MAJĄ TYLKO 1 KANAŁ LUB NIE MAJA ŻADNEGO KANAŁU I NIE LEŻĄ NA BRZEGU
	pore_id = -1;
	for (std::vector<std::set<Face_handle_2D>>::iterator pore_it = pores_individual_triangles.begin(); pore_it != pores_individual_triangles.end(); pore_it++)
	{
		pore_id += 1;
		
		if (all_channels_by_pore_no.count(pore_id) <= 1)
		{
			if ( !is_circumference_pore(TT, *(pore_it->begin())) )
				pores_to_check.insert( std::pair<int, Face_handle_2D>(pore_id, *(pore_it->begin())));
		}
	}
	
	

	if ((int)pores_to_check.size() > 0)
	{
		// SĄ PORY, KTÓRE TRZEBA SPRAWDZIĆ
		for (std::map<int, Face_handle_2D>::iterator it = pores_to_check.begin(); it != pores_to_check.end(); it++)
		{
			int							checkPoreNo = it->first;
			bool						found = false;
			Real						minDist = 1e20;
			int							foundPore = -1;
			Vector3r					contact(0.0, 0.0, 0.0);
			Body::id_t					id_body_1 = -1;
			Body::id_t					id_body_2 = -1;
			int							chNo = all_channels_by_pore_no.count(checkPoreNo);
			
			if (chNo >1)																	continue;
			if (all_channels_by_pore_no.find(checkPoreNo) == all_channels_by_pore_no.end()) continue;
			if ( startS2S && all_channels_by_pore_no.find(checkPoreNo)->second.get<4>() )	continue;

			
			id_body_1 = all_channels_by_pore_no.find(checkPoreNo)->second.get<2>();
			id_body_2 = all_channels_by_pore_no.find(checkPoreNo)->second.get<3>();

			
			string						check_checksum = generateChecksum(id_body_1, id_body_2);
			Real						checkRadius = 0.0;
			const shared_ptr<Body>&		b1(scene->bodies->operator [](id_body_1));
			const shared_ptr<Body>&		b2(scene->bodies->operator [](id_body_2));

			
			if (!b1)					continue;
			if (!b2)					continue;

			const Sphere*	s1 = dynamic_cast<Sphere*>(b1->shape.get());
			const Sphere*	s2 = dynamic_cast<Sphere*>(b2->shape.get());
					
			if (!s1)					continue;
			if (!s2)					continue;
			
			checkRadius = (s1->radius > s2->radius) ? (s2->radius * 1.0) : (s1->radius * 1.0);

			if (checkRadius == 0.0)		continue;

			
			
			

			
			// TRZEBA SPRAWDZIĆ WSZYSTKIE PORY STYKAJĄCE SIĘ BEZPOŚREDNIO Z OBOMA KULKAMI I ZAWIERAJĄCE TYLKO 1 KANAŁ T2T
			for (std::map<int, Face_handle_2D>::iterator ch_it = pores_to_check.begin(); ch_it != pores_to_check.end(); ch_it++)
			{
				int				control_pore_no = ch_it->first;
				
				if (checkPoreNo == control_pore_no)															continue;
				if (all_channels_by_pore_no.lower_bound(control_pore_no) == all_channels_by_pore_no.end())	continue;

				
				Body::id_t		id_b_1 = all_channels_by_pore_no.lower_bound(control_pore_no)->second.get<2>();
				Body::id_t		id_b_2 = all_channels_by_pore_no.lower_bound(control_pore_no)->second.get<3>();
				string			control_checksum = generateChecksum(id_b_1, id_b_2);
				
				
				Face_handle_2D	face11 = *(pores_individual_triangles[checkPoreNo].begin());
				Face_handle_2D	face21 = *(pores_individual_triangles[control_pore_no].begin());
				K::Triangle_2	triangle11(face11 ->vertex(0)->point(),face11->vertex(1)->point(),face11->vertex(2)->point());
				K::Triangle_2	triangle21(face21 ->vertex(0)->point(),face21->vertex(1)->point(),face21->vertex(2)->point());
				Point_2D		ctr11 = CGAL::centroid(triangle11);
				Point_2D		ctr21= CGAL::centroid(triangle21);
				Real			dist = sqrt( pow(ctr11.x() - ctr21.x(), 2.0) + pow(ctr11.y() - ctr21.y(), 2.0) );
				
				
				if ( (dist < minDist) && (dist <= checkRadius) )
				{
					minDist = dist;
					found = true;
					foundPore = control_pore_no;
					contact = Vector3r( (ctr11.x() + ctr21.x()) * 0.5, (ctr11.y() + ctr21.y()) * 0.5, 0.0 );
				}
			}
			
			
			if (!found)	continue;
			


			boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real, Real, Vector3r, Vector3r, bool>	ch_tuple;
			int			no_pore_1 = checkPoreNo;
			int			no_pore_2 = foundPore;
			bool		is_T2T = false;
			Real		pcWidth = 0.0;	/* pcWidth */
			Real		pcLen = 0.0;	/* pcLen */
			Vector3r	ch_start;		/*ch_start*/
			Vector3r	ch_end;			/*ch_end*/

			Face_handle_2D face1 = *(pores_individual_triangles[no_pore_1].begin());
			Face_handle_2D face2 = *(pores_individual_triangles[no_pore_2].begin());
			K::Triangle_2  triangle1(face1 ->vertex(0)->point(),face1->vertex(1)->point(),face1->vertex(2)->point());
			K::Triangle_2  triangle2(face2 ->vertex(0)->point(),face2->vertex(1)->point(),face2->vertex(2)->point());
			Point_2D ctr1 = CGAL::centroid(triangle1);
			Point_2D ctr2 = CGAL::centroid(triangle2);

			ch_start = Vector3r(ctr1.x(), ctr1.y(), 0.0);
			ch_end = Vector3r(ctr2.x(), ctr2.y(), 0.0);

			ch_tuple = boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real, Real, Vector3r, Vector3r, bool>(no_pore_1, no_pore_2, std::min(id_body_1, id_body_2), std::max(id_body_1, id_body_2), is_T2T, pcWidth, pcLen, ch_start, ch_end, false);

			all_channels_by_checksum.insert( std::pair<string, boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real , Real , Vector3r , Vector3r, bool >>(check_checksum, ch_tuple));
			ret_channels.emplace(ret_channels.begin(), ch_tuple);

			if (nameOfDiffPermMaterial != "")
			{
				const Material* m1 = dynamic_cast<Material*>(((*(scene->bodies))[no_pore_1])->material.get());
				const Material* m2 = dynamic_cast<Material*>(((*(scene->bodies))[no_pore_2])->material.get());


				if ( (changeHydrApertBetweenDifferentMaterials) && ( (m1->label == nameOfDiffPermMaterial) || (m2->label == nameOfDiffPermMaterial) ) )
					channelsMaterials.emplace( channelsMaterials.begin(), std::pair<bool, std::string>(true, nameOfDiffPermMaterial) );
				else if ( (!changeHydrApertBetweenDifferentMaterials) && ( (m1->label == nameOfDiffPermMaterial) && (m2->label == nameOfDiffPermMaterial) ) )
					channelsMaterials.emplace( channelsMaterials.begin(), std::pair<bool, std::string>(true, nameOfDiffPermMaterial) );
				else
					channelsMaterials.emplace( channelsMaterials.begin(), std::pair<bool, std::string>(false, "") );
			}
			else
				channelsMaterials.emplace( channelsMaterials.begin(), std::pair<bool, std::string>(false, "") );


			ret_centers.emplace(ret_centers.begin(), contact);
		}
	}
	// **************************************************************************************************************


	
	
	all_channels_by_pore_no.clear();
	pores_to_check.clear();
	all_channels_by_body_id.clear();
	
	
	
	return err;
}



bool searchS2S::pointInSphere(Vector3r spherePos, Real sphereRad, Vector3r point)
{
	bool		isInSphere = false;
	Vector3r	difference = spherePos - point;
	Real		distance = fabs(difference.norm())*0.9999999;
  
  
	if (distance <= sphereRad)
		isInSphere = true;
	
  return isInSphere;
}


std::set<Body::id_t> searchS2S::spheres_in_corners(Scene* scene, Real minDomX, Real maxDomX, Real minDomY, Real maxDomY)
{
	std::set<Body::id_t>	sCorners;
	long int				bodyNo = scene->bodies->size();
	Real					minLD = 1e20;
	Real					minLU = 1e20;
	Real					minRD = 1e20;
	Real					minRU = 1e20;
	Body::id_t				no_LD = -1;
	Body::id_t				no_LU = -1;
	Body::id_t				no_RD = -1;
	Body::id_t				no_RU = -1;
	
	
	sCorners.clear();
	
	
	for (long int bid = 0; bid < bodyNo; bid++)
	{
		const shared_ptr<Body>&		b(scene->bodies->operator [](bid));
		
		if (!b)	continue;
		
		const Sphere*				s = dynamic_cast<Sphere*>(b->shape.get());
		Vector3r					pos(b->state->pos[0], b->state->pos[1], 0.0);
		
		if (!s) continue;
		
		
		// Bottom left corner
		Real	dist_LD = sqrt(pow((pos[0] - minDomX), 2.0) + pow((pos[1] - minDomY), 2.0));

		// Top left corner
		Real	dist_LU = sqrt(pow((pos[0] - minDomX), 2.0) + pow((maxDomY - pos[1]), 2.0));

		// Bottom right corner
		Real	dist_RD = sqrt(pow((maxDomX - pos[0]), 2.0) + pow((pos[1] - minDomY), 2.0));

		// Top right corner
		Real	dist_RU = sqrt(pow((maxDomX - pos[0]), 2.0) + pow((maxDomY - pos[1]), 2.0));
		
		
		
		if (dist_LD < minLD)
		{
			minLD = dist_LD;
			no_LD = bid;
		}
		
		if (dist_LU < minLU)
		{
			minLU = dist_LU;
			no_LU = bid;
		}
		
		if (dist_RD < minRD)
		{
			minRD = dist_RD;
			no_RD = bid;
		}
		
		if (dist_RU < minRU)
		{
			minRU = dist_RU;
			no_RU = bid;
		}
	}
	
	
	sCorners.insert(no_LD);
	sCorners.insert(no_LU);
	sCorners.insert(no_RD);
	sCorners.insert(no_RU);
	
	
	
	return sCorners;
}




bool searchS2S::findAditionalPoreConnections_S2S_on_boundaries(
											Alpha_shape_2& TT
											, Scene* scene
											, std::vector<std::set<Face_handle_2D>>& pores_individual_triangles
											, std::vector<boost::tuple<int,int,Body::id_t,Body::id_t,bool
											, Real, Real , Vector3r , Vector3r, bool >>& ret_channels
											, std::vector<Vector3r>& ret_centers
											, std::vector< std::pair<bool, std::string>>& retChannelsMaterials
											, std::vector<Vector3r>& boundaryConditionsPointsStart
											, std::vector<Vector3r>& boundaryConditionsPointsEnd
											, string nameOfDiffPermMaterial
											, bool changeHydrApertBetweenDifferentMaterials
											, std::vector< std::pair<bool, std::string> >& channelsMaterials)
{
	bool												err = false;
	int													por_ID = 0;
	std::map<Body::id_t, Real>							bodyList;
	long int											bodyNo = scene->bodies->size();
	std::multimap<string, std::pair<int, Body::id_t>>	pores_to_check;
	std::map<int, std::pair<Face_handle_2D, int>>		pores_on_boundaries;
	Real												minDomX = 1e20;
	Real												maxDomX = -1e20;
	Real												minDomY = 1e20;
	Real												maxDomY = -1e20;
	

	pores_to_check.clear();
	pores_on_boundaries.clear();
	
	// WYZNACZENIE MIN. MAX. DOMENY
	bodyList.clear();
	for (long int bid = 0; bid < bodyNo; bid++)
	{
		const shared_ptr<Body>&		b(scene->bodies->operator [](bid));

		if (b)
		{
			const Sphere*	s = dynamic_cast<Sphere*>(b->shape.get());
			Vector3r		pos(b->state->pos[0], b->state->pos[1], 0.0);

			if (s)
			{
				bodyList.insert(std::pair<Body::id_t, Real>(b->id, s->radius));
				
				if ( (pos[0]-s->radius) < minDomX )
					minDomX = pos[0]-s->radius;
				
				if ( (pos[0]+s->radius) > maxDomX )
					maxDomX = pos[0]+s->radius;
				
				if ( (pos[1]-s->radius) < minDomY )
					minDomY = pos[1]-s->radius;
				
				if ( (pos[1]+s->radius) > maxDomY )
					maxDomY = pos[1]+s->radius;
			}
		}
	}

	
	
	// ZNALEZNIENIE PORÓW LĘŻĄCYCH NA BRZEGACH UKŁADU I NIE MAJĄCYCH WARUNKU BRZEGOWEGO
	por_ID = 0;

	for (std::vector<std::set<Face_handle_2D>>::iterator por_it = pores_individual_triangles.begin(); por_it != pores_individual_triangles.end(); por_it++, por_ID++)
	{
		Face_handle_2D		currFace = *por_it->begin();
		bool				por_to_check = false;
		int					vertID = -1;
		
		for (int i = 0; i < 3; i++)
		{
			Face_handle_2D		neighbor = currFace->neighbor(i);
			
			if (TT.classify(neighbor, TT.get_alpha()) != TT.INTERIOR)
			{
				por_to_check = true;
				vertID = i;
				break;
			}
		}
		
		
		if (por_to_check)
		{
			// POR LEŻEY NA BRZEGU
			if (!is_BC_circumference_pore(TT, currFace, boundaryConditionsPointsStart, boundaryConditionsPointsEnd))
				// POR NIE MA ZADANEGO WARUNKU BRZEGOWEGO
				pores_on_boundaries.insert( std::pair<int, std::pair<Face_handle_2D, int>>(por_ID, std::pair<Face_handle_2D, int>(currFace, vertID)) );
		}
	}

	
	// PRZEJAZD PO WSZYSTKICH PORACH NA BRZEGU BEZ WARUNKU BRZEGOWEGO
	for (std::map<int, std::pair<Face_handle_2D, int>>::iterator por_it = pores_on_boundaries.begin(); por_it != pores_on_boundaries.end(); por_it++)
	{
		Face_handle_2D		currFace = por_it->second.first;
		int					porID = por_it->first;
		int					vertID = por_it->second.second;
		Vector3r			p1(currFace->vertex(currFace->ccw(vertID))->point().x(), currFace->vertex(currFace->ccw(vertID))->point().y(), 0.0);
		Vector3r			p2(currFace->vertex(currFace->cw(vertID))->point().x(), currFace->vertex(currFace->cw(vertID))->point().y(), 0.0);
		
		

		for (std::map<Body::id_t, Real>::iterator bit = bodyList.begin(); bit != bodyList.end(); bit++)
		{
			const shared_ptr<Body>&		b(scene->bodies->operator [](bit->first));

			if (!b) continue;
			
			const Sphere*				s = dynamic_cast<Sphere*>(b->shape.get());
			
			if (!s) continue;

			Body::id_t					bID = bit->first;
			Vector3r					pos(b->state->pos[0], b->state->pos[1], 0.0);
			Real						radius = bit->second;
			
			if (pointInSphere(pos, radius, p1))
			{
				pores_to_check.insert(std::pair<string, std::pair<int, Body::id_t>>(generateChecksum(bID, bID), std::pair<int, Body::id_t>(porID, bID)));
				break;
			}
		}
		

		
		for (std::map<Body::id_t, Real>::iterator bit = bodyList.begin(); bit != bodyList.end(); bit++)
		{
			const shared_ptr<Body>&		b(scene->bodies->operator [](bit->first));

			if (!b) continue;
			
			const Sphere*				s = dynamic_cast<Sphere*>(b->shape.get());
			
			if (!s) continue;

			Body::id_t					bID = bit->first;
			Vector3r					pos(b->state->pos[0], b->state->pos[1], 0.0);
			Real						radius = s->radius;

			if (pointInSphere(pos, radius, p2))
			{
				pores_to_check.insert(std::pair<string, std::pair<int, Body::id_t>>(generateChecksum(bID, bID), std::pair<int, Body::id_t>(porID, bID)));
				break;
			}
		}
	}
	

	
	// ************************************************************
	// Dodanie sąsiadów stykających się poprzez kanał S2S *********
	int						counter = 0;
	std::set<Body::id_t>	spheresInCorners;
	
	
	spheresInCorners = spheres_in_corners(scene, minDomX, maxDomX, minDomY, maxDomY);
	
	if ((int)pores_to_check.size() > 0)
	{
		for (std::multimap<string, std::pair<int, Body::id_t>>::iterator it = pores_to_check.begin(); it != pores_to_check.end(); )
		{
			std::multimap<string, std::pair<int, Body::id_t>>::iterator		curr_iter, next_iter, arch_iter;
			int																curr_pore_no = -1;
			int																next_pore_no = -1;
			Body::id_t														curr_body_no = -1;
			Body::id_t														next_body_no = -1;
			std::string checksum_curr = "";
			std::string checksum_next = "";


			arch_iter = it;
			curr_iter = arch_iter;
			arch_iter++;
			next_iter = arch_iter;

			if (next_iter != pores_to_check.end())
			{
				checksum_curr = curr_iter->first;
				checksum_next = next_iter->first;
				curr_pore_no = curr_iter->second.first;
				curr_body_no = curr_iter->second.second;
				next_pore_no = next_iter->second.first;
				next_body_no = next_iter->second.second;

				if (checksum_curr == checksum_next)
				{
					const Material* m1 = dynamic_cast<Material*>(((*(scene->bodies))[curr_body_no])->material.get());

					if (m1)
					{
						boost::tuple<int,int,Body::id_t,Body::id_t,bool, Real, Real , Vector3r , Vector3r, bool >	retDuct;
						Face_handle_2D				face1 = *(pores_individual_triangles[curr_pore_no].begin());
						Face_handle_2D				face2 = *(pores_individual_triangles[next_pore_no].begin());
						K::Triangle_2				triangle1(face1 ->vertex(0)->point(),face1->vertex(1)->point(),face1->vertex(2)->point());
						K::Triangle_2				triangle2(face2 ->vertex(0)->point(),face2->vertex(1)->point(),face2->vertex(2)->point());
						Point_2D					ctr1 = CGAL::centroid(triangle1);
						Point_2D					ctr2 = CGAL::centroid(triangle2);
						Vector3r					sPoint(ctr1.x(), ctr1.y(), 0.0);
						Vector3r					ePoint(ctr2.x(), ctr2.y(), 0.0);
						
						const shared_ptr<Body>&		b(scene->bodies->operator [](curr_body_no));
						
						if (!b) continue;
						
						const Sphere*				s = dynamic_cast<Sphere*>(b->shape.get());
						
						if (!s) continue;
						
						Vector3r					pos(b->state->pos[0], b->state->pos[1], 0.0);
						Real						radius = s->radius;
						
						
						if (spheresInCorners.find(curr_body_no) == spheresInCorners.end())
						{
							retDuct = boost::tuple<int,int,Body::id_t,Body::id_t,bool, Real, Real , Vector3r , Vector3r, bool >(curr_pore_no, next_pore_no, std::min(curr_body_no, next_body_no), std::max(curr_body_no, next_body_no), false,
															0.0, 0.0, sPoint, ePoint, false);


							ret_channels.emplace(ret_channels.begin(), retDuct);

							if (nameOfDiffPermMaterial != "")
							{
								if ( (changeHydrApertBetweenDifferentMaterials) && (m1->label == nameOfDiffPermMaterial) )
									channelsMaterials.emplace( channelsMaterials.begin(), std::pair<bool, std::string>(true, nameOfDiffPermMaterial) );
								else if ( (!changeHydrApertBetweenDifferentMaterials) && (m1->label == nameOfDiffPermMaterial) )
									channelsMaterials.emplace( channelsMaterials.begin(), std::pair<bool, std::string>(true, nameOfDiffPermMaterial) );
								else
									channelsMaterials.emplace( channelsMaterials.begin(), std::pair<bool, std::string>(false, "") );
							}
							else
								channelsMaterials.emplace( channelsMaterials.begin(), std::pair<bool, std::string>(false, "") );


							ret_centers.emplace(ret_centers.begin(), Vector3r( (ctr1.x() + ctr2.x()) * 0.5, (ctr1.y() + ctr2.y()) * 0.5, 0.0 ));
							counter += 1;
						}
						
						if (it != pores_to_check.end())
							it++;
					}
				}
			}


			if (it != pores_to_check.end())
				it++;
		}
	}
	// ************************************************************
	
	
	std::cerr << "\nINFO:   No. of added channels = " << counter << "\n";
	
	
	return err;
}


bool searchS2S::canProcessContact(std::multimap<string, boost::tuple<int, int, Body::id_t, Body::id_t, bool/* między trójkątami */, Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/, bool /* pseudo S2S */>>&
											  all_channels_by_checksum, string checkSum)
{
	bool	process = true;
	bool	isT2T = false;
	bool	pseudoT2T = false;
	
	
	
	if (all_channels_by_checksum.lower_bound(checkSum) != all_channels_by_checksum.end())
	{
		for (std::multimap<string, boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real, Real, Vector3r, Vector3r, bool>>::iterator all_it = all_channels_by_checksum.lower_bound(checkSum);
			all_it != all_channels_by_checksum.upper_bound(checkSum); all_it++)
		{
			isT2T = all_it->second.get<4>();

			if (!isT2T)
			{
				// S2S channel
				process = false;
				break;
			}
			else
			{
				// T2T channel
				pseudoT2T = all_it->second.get<9>();

				if (pseudoT2T)
				{
					process = false;
					break;
				}
			}
		}
	}
	else
		process = false;
	
	
	
	return process;
}


void searchS2S::modify_T2T_channels_by_lostConnections(
											Alpha_shape_2& TT
											, Scene* scene
											, std::vector<std::set<Face_handle_2D>>& pores
											, std::map<string, boost::tuple<Point_2D, Real /* r1 */, Real /* r2*/, Real /* d */, Body::id_t /* id1 */, Body::id_t /* id2 */ > >& lost_contacts
											, std::vector<boost::tuple<int, int,
												Body::id_t		/* numer kulki 1 */, 
												Body::id_t		/* numer kulki 2 */,
												bool			/* true - kanał T2T, false - kanał S2S */,
												Real			/* pcWidth */,
												Real			/* pcLen */,
												Vector3r		/* współrzędne początku */,
												Vector3r		/* współrzędne końca */,
												bool			/* pseudo S2S */
											>>& channels
											, std::multimap<string, boost::tuple<int, int, Body::id_t, Body::id_t, bool/* między trójkątami */, Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/, bool /* pseudo S2S */>>&
											  all_channels_by_checksum)
{
	int		counter = 0;
	
	
	
	// PĘTLA PO POMINIĘTYCH KONTAKTACH
	for (std::map<string, boost::tuple<Point_2D, Real /* r1 */, Real /* r2*/, Real /* d */, Body::id_t /* id1 */, Body::id_t /* id2 */ > >::iterator cit = lost_contacts.begin(); cit != lost_contacts.end(); cit++)
	{
		Body::id_t		id1 = cit->second.get<4>();
		Body::id_t		id2 = cit->second.get<5>();
		Point_2D		contactPoint = cit->second.get<0>();
		Real			r1 = cit->second.get<1>();
		Real			r2 = cit->second.get<2>();
		Real			minGap = (r1< r2) ? (r1/2.0) : (r2/2.0);
		Real			d = cit->second.get<3>();				// Odległość pomiędzy środkami kulek
		Real			minDist = 1e20;
		int				chanToModify = -1;
		int				chanId = 0;
		Real			pcWidth = 0.0;
		Real			pcHeight = 0.0;
		Vector3r		chStart(0.0, 0.0, 0.0);
		Vector3r		chEnd(0.0, 0.0, 0.0);
		int				porId1 = -1;
		int				porId2 = -1;
		string			checkSum = generateChecksum(id1, id2);
		string			checkSum1 = generateChecksum(-1, id2);
		string			checkSum2 = generateChecksum(-1, id1);
		string			checkSumToProcess = "";
		bool			isT2T = false;
		bool			pseudoT2T = false;
		
		std::multimap<string, boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real, Real, Vector3r, Vector3r, bool>>::iterator		delPos;
		
		
		
		
		if (canProcessContact(all_channels_by_checksum, checkSum))
			checkSumToProcess = checkSum;
		else
		{
			if (canProcessContact(all_channels_by_checksum, checkSum1))
				checkSumToProcess = checkSum1;
			else
			{
				if (canProcessContact(all_channels_by_checksum, checkSum2))
					checkSumToProcess = checkSum2;
				else
					continue;
			}
		}

		
		
		// PĘTLA PO KANAŁACH
		for (std::vector<boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real, Real, Vector3r, Vector3r, bool>>::iterator it = channels.begin(); it != channels.end(); it++, chanId++)
		{
			Body::id_t	bid1 = (*it).get<2>();
			Body::id_t	bid2 = (*it).get<3>();
			
			pseudoT2T = (*it).get<9>();
			isT2T = (*it).get<4>();
			
			if (isT2T && !pseudoT2T)
			{
				Vector3r	sp = (*it).get<7>();
				Vector3r	ep = (*it).get<8>();
				Point_2D	gcCennel( (ep[0]+sp[0])/2.0, (ep[1]+sp[1])/2.0);
				Real		distSqr = pow( (gcCennel.x() - contactPoint.x()), 2.0) + pow( (gcCennel.y() - contactPoint.y()), 2.0);


				if ( (distSqr < minDist) && (distSqr < minGap) )
				{
					minDist = distSqr;
					chanToModify = chanId;
					
					porId1 = (*it).get<0>();
					porId2 = (*it).get<1>();
					pcWidth = (*it).get<5>();
					pcHeight = (*it).get<6>();
					chStart = sp;
					chEnd = ep;
				}
			}
		}
		
		
		// ZMODYFIKUJ NUMERY KULEK W ZGUBIONYM KONTAKCIE PRZEZ KANAŁ T2T
		if (chanToModify != -1)
		{
			boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real, Real, Vector3r, Vector3r, bool>	mChan;
			bool																						found = false;
			
			
			mChan = boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real, Real, Vector3r, Vector3r, bool>(porId1, porId2, id1, id2, true, pcWidth, pcHeight, chStart, chEnd, true);
			channels[chanToModify] = mChan;
			
			
			// Usuń kanał z listy  all_channels_by_checksum
			for (std::multimap<string, boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real, Real, Vector3r, Vector3r, bool>>::iterator all_it = all_channels_by_checksum.lower_bound(checkSumToProcess);
				all_it != all_channels_by_checksum.upper_bound(checkSumToProcess); all_it++)
			{
				int		pore1 = all_it->second.get<0>();
				int		pore2 = all_it->second.get<1>();
				
				
				if ( ((pore1 == porId1) && (pore2 == porId2)) || ((pore1 == porId2) && (pore2 == porId1)) )
				{
					delPos = all_it;
					found = true;
					break;
				}
			}
			
			if (found)
				all_channels_by_checksum.erase(delPos);
			
			all_channels_by_checksum.insert( std::pair<string, boost::tuple<int, int, Body::id_t, Body::id_t, bool, Real, Real, Vector3r, Vector3r, bool>>(checkSum, mChan) );
			
			counter += 1;
		}
	}
	
	
	std::cerr << "\nINFO:   The weights of  " << counter << "  T2T channels have been updated.\n";
}



} // end of namespace YADE