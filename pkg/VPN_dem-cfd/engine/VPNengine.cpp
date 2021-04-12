/*************************************************************************
*  Copyright (C) 2017 by Janek Kozicki                                   *
*              & 2019 by Marek Krzaczek                                  *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#include <pkg/VPN_dem-cfd/engine/VPNengine.hpp>
#include <pkg/VPN_dem-cfd/cfd/pore.hpp>
#include <pkg/VPN_dem-cfd/cfd/shaleflow.hpp>
#include <pkg/VPN_dem-cfd/engine/grid.hpp>
#include <pkg/VPN_dem-cfd/engine/CGAL_shale.hpp>
#include <boost/tuple/tuple_comparison.hpp>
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
#include <mutex>

#include <CGAL/minkowski_sum_2.h>
#include <CGAL/Small_side_angle_bisector_decomposition_2.h>
#include <CGAL/IO/io.h>



namespace yade { // Cannot have #include directive inside.
	
	

YADE_PLUGIN((VPNengine)
	#ifdef YADE_OPENGL
		(GlExtra_VPNengine)
	#endif
);

CREATE_LOGGER (VPNengine);






VPNengine::~VPNengine()
{
	if (debugFile.is_open())
		debugFile.close();
}


void VPNengine::waitForKeyboard()
{
	char input;

	cout << "Press any key: ";
	std::cin >> input;
}


/// FIXME
/// FIXME   Uwaga, obecnie findPoreConnections nie znajdzie takich przesmyków pomiędzy kulkami które:
/// FIXME     - kulki są zbyt daleko od siebie żeby wykryć kontakt
/// FIXME     - nigdy się nie stykały
/// FIXME     - jednocześnie są zbyt blisko przez co trójkąty się stykają tylko czubkami, narożnikami. I nie ma przejścia
/// FIXME   mógłbym może to usunąć stosując radiusFactor żeby wykrywać interakcje na większą odległość, a może jakoś inaczej
/// FIXME

boost::tuple<
	  std::vector<boost::tuple<int/*pore1*/,int/*pore2*/,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/> >
	, std::vector<Vector3r>
	, std::vector<bool>
	>
VPNengine::findPoreConnections(
	std::set<std::pair<Face_handle_2D, Body::id_t> >& faces_InsideSpheres2d_sphereId
	, bool check_extra_channels
	, std::set<std::pair<int,int> >& extra_chan
	, std::vector<std::set<Face_handle_2D> /* maybe add color */ >& pores_individual_triangles
	, std::vector<std::set<Face_handle_2D> /* maybe add color */ >& pore_groups // porrr
	, std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >& faces_in_cont_with_spheres
	, std::vector< boost::tuple<int, int, Body::id_t, Body::id_t> >& chnS2S
	)
{
	std::vector<boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/> > ret_channels; // pore_id , pore_id ; sphere_id , sphere_id
	std::vector<bool>                                         ret_problems; // FIXME - niepotrzebne
	std::vector<Vector3r>                                     ret_centers;  // środki_kanałów_x_y[channel_id]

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
			Real dist_12 = std::sqrt(pow(ctr1.x()-ctr2.x(),2.0) + pow(ctr1.y()-ctr2.y(),2.0));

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
	
	
	if (opMode == debugMode )
	{
		debugFile << "\nNumber of S2S   channels = " << ret_channels.size() << "\n";
		debugFile.flush();
	}
	
	
	if ((int)chnS2S.size() != no_channels)
	{
		if (!isQuietMode)
		{
			int archChenS2Sno = chnS2S.size();
			
			errorFile << "WARNING: After channels refinement,  " << archChenS2Sno-no_channels << "  of ILL channel(s) has(have) been deleted\n";
			errorFile.flush();
		}
	}

	
	
	
	no_channels = 0;
	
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
			
			boost::tie(edgeLen,edgeVec) = findEdgeLengthBetweenTwoFaces_and_vector(f1,f2);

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

	
	
	if (opMode == debugMode )
	{
		debugFile <<   "Number of T2T   channels = " << no_channels << "\n";
		debugFile <<   "Total number of channels = " << ret_channels.size() << "\n\n";
		debugFile.flush();
	}
	
	
	
	
	ret_problems.resize(ret_channels.size(),false); // FIXME - niepotrzebne

	if ((ret_channels.size() != ret_centers.size()) or (ret_problems.size() != ret_channels.size()) or ( (nameOfDiffPermMaterial != "") && (channelsMaterials.size() != ret_channels.size()) ) )
	{
		std::cerr << "ERROR: (ret_channels.size() != ret_centers.size()) or (ret_problems.size() != ret_channels.size() or channelsMaterials.size() != ret_channels.size()\n";
		exit(1);
	};

	return boost::make_tuple(ret_channels,ret_centers,ret_problems);
};



// add more random colors, so that each pore will have some random color. Makes sure that colors.size() >= pores.size()
void VPNengine::setColors_for_PoresAndCells(std::vector<Vector3r>& colors , shaleflow& SHAL, Draw_Type whatToDraw, bool isLocked )
{
	Real maxDrawValue = -1e20;
	Real minDrawValue = 1e20;
	Real drawValue = 0.0;
	Real valueRange = 0.0;
	int maxCol = 43;
	int paletteRGB [maxCol][3];
	int overLimitColors [2][3];
	int blackColor [3];
	double _R = 0.0;
	double _G = 0.0;
	double _B = 0.0;
	bool isOverUPPERlimit = false;
	bool isBelowLOWERlimit = false;
	int counter = -1;
	int noPores = SHAL.getPoresNoInPoreSys(0);
	int noCells = svr_IncludeEnergyEquation ? SHAL.simFlowPoresys.porecracksys._spheresysList[0].cellsList.size() : 0;
	
	
	
	
	if (isLocked)
		std::cerr << "\nINFO: Interface has been refreshed\n\n";
	else
	{
		std::cerr << "\nINFO: Interface hasn't been refreshed because interface isn't locked\n\n";
		return;
	}

	
	
	
	colors.clear();
	
	
	/* DARK BLUE */
	paletteRGB[0][0] = (int)(drawInitValueColor[0] * 255.0);
	paletteRGB[0][1] = (int)(drawInitValueColor[1] * 255.0);
	paletteRGB[0][2] = (int)(drawInitValueColor[2] * 255.0);
	
	paletteRGB[1][0] = 0;
	paletteRGB[1][1] = 0;
	paletteRGB[1][2] = 255;
	
	paletteRGB[2][0] = 0;
	paletteRGB[2][1] = 32;
	paletteRGB[2][2] = 255;
	
	paletteRGB[3][0] = 0;
	paletteRGB[3][1] = 64;
	paletteRGB[3][2] = 255;
	
	paletteRGB[4][0] = 0;
	paletteRGB[4][1] = 102;
	paletteRGB[4][2] = 255;
	
	paletteRGB[5][0] = 0;
	paletteRGB[5][1] = 128;
	paletteRGB[5][2] = 255;
	
	paletteRGB[6][0] = 0;
	paletteRGB[6][1] = 149;
	paletteRGB[6][2] = 255;
	
	paletteRGB[7][0] = 0;
	paletteRGB[7][1] = 174;
	paletteRGB[7][2] = 255;
	
	paletteRGB[8][0] = 0;
	paletteRGB[8][1] = 192;
	paletteRGB[8][2] = 255;
	
	paletteRGB[9][0] = 0;
	paletteRGB[9][1] = 217;
	paletteRGB[9][2] = 255;
	
	paletteRGB[10][0] = 0;
	paletteRGB[10][1] = 235;
	paletteRGB[10][2] = 255;
	
	paletteRGB[11][0] = 0;
	paletteRGB[11][1] = 255;
	paletteRGB[11][2] = 255;
	
	paletteRGB[12][0] = 0;
	paletteRGB[12][1] = 255;
	paletteRGB[12][2] = 237;
	
	paletteRGB[13][0] = 0;
	paletteRGB[13][1] = 250;
	paletteRGB[13][2] = 218;
	
	paletteRGB[14][0] = 0;
	paletteRGB[14][1] = 255;
	paletteRGB[14][2] = 204;
	
	paletteRGB[15][0] = 0;
	paletteRGB[15][1] = 255;
	paletteRGB[15][2] = 187;
	
	paletteRGB[16][0] = 0;
	paletteRGB[16][1] = 255;
	paletteRGB[16][2] = 170;
	
	paletteRGB[17][0] = 0;
	paletteRGB[17][1] = 255;
	paletteRGB[17][2] = 156;
	
	paletteRGB[18][0] = 0;
	paletteRGB[18][1] = 255;
	paletteRGB[18][2] = 136;
	
	paletteRGB[19][0] = 0;
	paletteRGB[19][1] = 255;
	paletteRGB[19][2] = 102;
	
	paletteRGB[20][0] = 0;
	paletteRGB[20][1] = 255;
	paletteRGB[20][2] = 49;
	
	paletteRGB[21][0] = 0;
	paletteRGB[21][1] = 255;
	paletteRGB[21][2] = 0;
	
	paletteRGB[22][0] = 50;
	paletteRGB[22][1] = 255;
	paletteRGB[22][2] = 0;
	
	paletteRGB[23][0] = 95;
	paletteRGB[23][1] = 255;
	paletteRGB[23][2] = 0;
	
	paletteRGB[24][0] = 133;
	paletteRGB[24][1] = 255;
	paletteRGB[24][2] = 0;
	
	paletteRGB[25][0] = 148;
	paletteRGB[25][1] = 255;
	paletteRGB[25][2] = 0;
	
	paletteRGB[26][0] = 168;
	paletteRGB[26][1] = 255;
	paletteRGB[26][2] = 0;
	
	paletteRGB[27][0] = 186;
	paletteRGB[27][1] = 255;
	paletteRGB[27][2] = 0;
	
	paletteRGB[28][0] = 204;
	paletteRGB[28][1] = 255;
	paletteRGB[28][2] = 0;
	
	paletteRGB[29][0] = 219;
	paletteRGB[29][1] = 255;
	paletteRGB[29][2] = 0;
	
	paletteRGB[30][0] = 239;
	paletteRGB[30][1] = 255;
	paletteRGB[30][2] = 0;
	
	paletteRGB[31][0] = 255;
	paletteRGB[31][1] = 255;
	paletteRGB[31][2] = 0;
	
	paletteRGB[32][0] = 255;
	paletteRGB[32][1] = 231;
	paletteRGB[32][2] = 0;
	
	paletteRGB[33][0] = 255;
	paletteRGB[33][1] = 210;
	paletteRGB[33][2] = 0;
	
	paletteRGB[34][0] = 255;
	paletteRGB[34][1] = 192;
	paletteRGB[34][2] = 0;
	
	paletteRGB[35][0] = 255;
	paletteRGB[35][1] = 171;
	paletteRGB[35][2] = 0;
	
	paletteRGB[36][0] = 255;
	paletteRGB[36][1] = 146;
	paletteRGB[36][2] = 0;
	
	paletteRGB[37][0] = 255;
	paletteRGB[37][1] = 128;
	paletteRGB[37][2] = 0;
	
	paletteRGB[38][0] = 255;
	paletteRGB[38][1] = 96;
	paletteRGB[38][2] = 0;
	
	paletteRGB[39][0] = 255;
	paletteRGB[39][1] = 64;
	paletteRGB[39][2] = 0;
	
	paletteRGB[40][0] = 255;
	paletteRGB[40][1] = 32;
	paletteRGB[40][2] = 0;
	
	paletteRGB[41][0] = 255;
	paletteRGB[41][1] = 18;
	paletteRGB[41][2] = 0;
	
	/* INTENSIVE RED */
	paletteRGB[42][0] = 255;
	paletteRGB[42][1] = 0;
	paletteRGB[42][2] = 0;
	
	/* BLACK */
	overLimitColors[0][0] = (int)(drawInitValueColor[0] * 255.0);
	overLimitColors[0][1] = (int)(drawInitValueColor[1] * 255.0);
	overLimitColors[0][2] = (int)(drawInitValueColor[2] * 255.0);

	/* DRAK GREY */
	overLimitColors[1][0] = 168;
	overLimitColors[1][1] = 12;
	overLimitColors[1][2] = 0;
	
	blackColor[0] = 0;
	blackColor[1] = 0;
	blackColor[2] = 0;


	counter = 0;
	for (int i= 0 ; i < noPores ; i++)
	{
		switch (whatToDraw)
		{
			case Draw_Type::Pressure :
				drawValue  = SHAL.getPoreAvgPressure_next(0, i);
				maxDrawValue = std::max(maxDrawValue,drawValue);
				minDrawValue = std::min(minDrawValue,drawValue);
				counter++;
			
				break;
			case Draw_Type::LiquidPhaseFraction :
				drawValue = SHAL.getPoreLiqPhase_next(0, i);
				maxDrawValue = std::max(maxDrawValue,drawValue);
				minDrawValue = std::min(minDrawValue,drawValue);
				counter++;
			
				break;
			case Draw_Type::GasPhaseFraction :
				drawValue = 1.0 - SHAL.getPoreLiqPhase_next(0, i);
				maxDrawValue = std::max(maxDrawValue,drawValue);
				minDrawValue = std::min(minDrawValue,drawValue);
				counter++;
				
				break;
			case Draw_Type::Temperature :
				
				if (svr_IncludeEnergyEquation)
				{
					drawValue = SHAL.getPoreTemperature(0, i);
					maxDrawValue = std::max(maxDrawValue,drawValue);
					minDrawValue = std::min(minDrawValue,drawValue);
					counter++;
				}
				
				break;
			case Draw_Type::Energy :
				
				if (svr_IncludeEnergyEquation)
				{
					drawValue = SHAL.getPoreEnergy(0, i);
					maxDrawValue = std::max(maxDrawValue,drawValue);
					minDrawValue = std::min(minDrawValue,drawValue);
					counter++;
				}
				
				break;
				
			default :
				drawValue  = SHAL.getPoreAvgPressure_next(0, i);
				maxDrawValue = std::max(maxDrawValue,drawValue);
				minDrawValue = std::min(minDrawValue,drawValue);
				counter++;
				
				break;
		}
	}
	
	
	if (svr_IncludeEnergyEquation)
	{
		if ( (whatToDraw == Draw_Type::Temperature) || (whatToDraw == Draw_Type::Energy) )
		{
			for (int i= 0 ; i < noCells ; i++)
			{
				switch (whatToDraw)
				{
					case Draw_Type::Temperature :
							drawValue = SHAL.simFlowPoresys.porecracksys._spheresysList[0].cellsList[i].next_Temperature;
							maxDrawValue = std::max(maxDrawValue,drawValue);
							minDrawValue = std::min(minDrawValue,drawValue);
							counter++;

						break;
					case Draw_Type::Energy :
							drawValue = SHAL.simFlowPoresys.porecracksys._spheresysList[0].cellsList[i].next_Energy;
							maxDrawValue = std::max(maxDrawValue,drawValue);
							minDrawValue = std::min(minDrawValue,drawValue);
							counter++;

						break;
						
					default :
						/* DO NOTHING */
						break;
				}
			}
		}
	}


	if (drawPaletteLimited)
	{
		valueRange = drawPaletteUpperLimit - drawPaletteLowerLimit;
		maxDrawValue = drawPaletteUpperLimit;
		minDrawValue = drawPaletteLowerLimit;
	}
	else 
		valueRange = maxDrawValue - minDrawValue;


	Real interpolacja=0;

	for (int i = 0 ; i < counter; i++)
	{
		isBelowLOWERlimit = false;
		isOverUPPERlimit = false;
		
		
		if (i < noPores)
		{
			switch (whatToDraw)
			{
				case Draw_Type::Pressure :
					drawValue  = SHAL.getPoreAvgPressure_next(0,i);

					break;
				case Draw_Type::LiquidPhaseFraction :
					drawValue = SHAL.getPoreLiqPhase_next(0,i);

					break;
				case Draw_Type::GasPhaseFraction :
					drawValue = 1.0 - SHAL.getPoreLiqPhase_next(0,i);

					break;
				case Draw_Type::Temperature :
					if (svr_IncludeEnergyEquation)
						drawValue = SHAL.getPoreTemperature(0,i);
					else
						drawValue = 0.0;

					break;
				case Draw_Type::Energy :
					if (svr_IncludeEnergyEquation)
						drawValue = SHAL.getPoreEnergy(0,i);
					else
						drawValue = 0.0;

					break;
				default :
					drawValue = 0.0;
			}
		}
		
		
		if (svr_IncludeEnergyEquation)
		{
			if ( (whatToDraw == Draw_Type::Temperature) || (whatToDraw == Draw_Type::Energy) )
			{
				if ( (i >= noPores) && (i < counter) )
				{
					switch (whatToDraw)
					{
						case Draw_Type::Temperature :
							drawValue = SHAL.simFlowPoresys.porecracksys._spheresysList[0].cellsList[i - noPores].next_Temperature;

							break;
						case Draw_Type::Energy :
							drawValue = SHAL.simFlowPoresys.porecracksys._spheresysList[0].cellsList[i - noPores].next_Energy;

							break;
						default :
							drawValue = 0.0;
					}
				}
			}
		}
		
		
		
		
		if (valueRange <= 0.0)
			interpolacja = 0;
		else
			interpolacja = ((double)(maxCol-1) * (drawValue - minDrawValue) / valueRange);
		

		int interpolacja_low  = std::max( (int) std::floor ( interpolacja) , 0       );
		int interpolacja_high = std::min( (int) std::ceil ( interpolacja) , maxCol-1);
		
		
		if (drawPaletteLimited)
		{
			if (interpolacja < 0) isBelowLOWERlimit = true;
			if (interpolacja > (maxCol-1)) isOverUPPERlimit = true;
			
			if (interpolacja_low >= maxCol) interpolacja_low = maxCol - 1;	
			if (interpolacja_high < 0) interpolacja_high = 0;
		}

		
		
		typedef Real (*func)(Real,Real,Real,Real,Real);
		func interpoluj = [](Real targetMin, Real targetMax, Real min, Real max, Real val)->Real
		{
			if (max == min) return targetMax;
			
			Real t = (val-min)/(max-min);  // 0..1
			
			if (t<0) t=0;
			if (t>1) t=1;
			
			return (1.0-t)*targetMin + t*targetMax;
		};


		if ( drawPaletteLimited && (isBelowLOWERlimit || isOverUPPERlimit) )
		{
			if (isBelowLOWERlimit)
			{
				_R = overLimitColors[0][0] / 255.0;
				_G = overLimitColors[0][1] / 255.0;
				_B = overLimitColors[0][2] / 255.0;
			}
			else if (isOverUPPERlimit)
			{
				_R = overLimitColors[1][0] / 255.0;
				_G = overLimitColors[1][1] / 255.0;
				_B = overLimitColors[1][2] / 255.0;
			}
		}
		else if (drawValue <= 0.0)
		{
			_R = (Real)(blackColor[0] / 255.0);
			_G = (Real)(blackColor[1] / 255.0);
			_B = (Real)(blackColor[2] / 255.0);
		}
		else
		{
			_R = ( interpoluj( paletteRGB[interpolacja_low][0],paletteRGB[interpolacja_high][0] ,interpolacja_low, interpolacja_high, interpolacja )  /255.0);
			_G = ( interpoluj( paletteRGB[interpolacja_low][1],paletteRGB[interpolacja_high][1] ,interpolacja_low, interpolacja_high, interpolacja )  /255.0);
			_B = ( interpoluj( paletteRGB[interpolacja_low][2],paletteRGB[interpolacja_high][2] ,interpolacja_low, interpolacja_high, interpolacja )  /255.0);
		}

		colors.push_back(Vector3r(_R, _G, _B));
	}
}





void VPNengine::stopRunningOnError()
{
	if ( debugFile.is_open() )
		debugFile.close();
	
	exit(1);
}


boost::tuple<std::vector<Real>,std::vector<Real>, std::vector<boost::tuple<Body::id_t,Body::id_t,Real,int> > 
	, std::vector<boost::tuple <
		   Real     // ciśnienie w kanale
		 , Vector3r // wektor kanału (zawiera jego długość)
		 , bool     // true==między trójkątami , false==połączenie wciśnięte między kulki
		 , int      // nr. trójkąta startowego
		 , int      // nr. trójkąta końcowego
		 , Real     // ułamek kanału leżący w startowym trójkącie
		> >
	, std::map<Body::id_t, Real>
	>
	VPNengine::solveTransportEquations(
		  Alpha_shape_2&											mTT
		, shaleflow&												_dataExc
		,bool&														_firstShaleFlowRun
		,std::vector<Real>&											por_vol
		,std::vector<std::set<Face_handle_2D> >&					por
		//                           0                 1            2          3     4                          5                    6                 7                               8
		,std::vector<boost::tuple<int/*pore1*/,int/*pore2*/,Body::id_t,Body::id_t,bool/*między trójkąt.*/,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start */, Vector3r /* ch_end */> >& ch_con

		/* tablica indeksowana numerkami nowych id por */
		,std::vector< std::map<int,Real> /* stary numer pory , stara powierzchnia starej pory - ale tylko ta nakrywająca się z nową */ >&	newPoreId__oldPoreIds_Vol

		,std::map<int, int>&										boundaryPores
		,std::map<int, int>&										thermal_boundaryPores
		,std::map<int /* numerek pora */, short int /* numerek węzła w środku próbki 0..2, pozostałe węzły to brzeg */>& circumferencePores
		,bool														skipTransformation
		,std::vector< std::pair<bool, std::string> >&				ch_mat
		,std::map<Face_handle_2D, int>&								sphereMat
		,std::set<std::pair<Face_handle_2D, Body::id_t> >&			facesInSpheres2d
		,std::vector<std::map<int,Real> >&							newSphId_oldSphId_Vol
		,std::vector<Face_handle_2D>&								cellsInSpheres
		,std::map<int,short int>&									circumferenceCells
		,std::map<int, int >&										boundaryCells
		,std::map<Body::id_t, std::tuple<Real, Real, Real, Real>>&	cMaterials
		,Real														avgSphereDiam
		,Real														specPorosity
		,long int&													timeMarker_1
	)
{
	enum simStep
	{
		init,		/* initialization of simulation (initial conditions) */
		simul		/* simulation (transient problem) */
	};
	enum activeGrid
	{
		oldGrid,
		newGrid
	};
	enum typeSolver
	{
		explicitSolverRun = 0,
		implicitSolverRun = 1
	};
	enum Typ_Pora
	{
		  por_lezy_na_brzegu_i_ma_warunek_brzegowy		= 1
		, por_lezy_na_brzegu_ale_nie_ma_warunku_brzegowego	= 2
		, por_nie_lezy_na_brzegu_ale_ma_warunek_brzegowy	= 3
		, por_nie_lezy_na_brzegu_i_nie_ma_warunku_brzegowego	= 4
	};
	int										simMode;
	bool									poreError = false;
	std::pair<bool, Real>					errCode;
	activeGrid								gridType;
	Real									oldPoresVolume = 0.0;
	Real									newPoresVolumeMK = 0.0;
	long int								runDemTime = 0.0;
	long int								runShaleTime = 0.0;
	Real									currTimeStep = 0.0;
	static Real								prevTimeStep = 0.0;
	size_t									pore_id = 0;
	static bool								isFreeBC = false;
	Real									maxCoordX = -1e-20;
	Real									minCoordX = 1e20;
	Real									maxCoordY = -1e-20;
	Real									minCoordY = 1e20;
	std::vector< std::pair<int, int > >		boundList;
	std::vector< std::pair<int, int > >		thermal_boundList;
	Vector3r								sBound(0,0,0),eBound(0,0,0),cGravity(0,0,0);
	Vector3r								vert1(0,0,0), vert2(0,0,0), vert3(0,0,0);
	std::vector< Eigen::Vector3d >			poreVertexes;
	std::vector<Real>						zanotowane_na_boku_pcLen;
	static bool								isInitBCfinished = false;
	std::map<int, int>::iterator			boundary_pore_iterator;
	std::map<int, int>::iterator			thermal_boundary_pore_iterator;
	std::map<int, short int>::iterator		circumference_pore_iterator;
	Typ_Pora								typ_pora = Typ_Pora::por_nie_lezy_na_brzegu_i_nie_ma_warunku_brzegowego;
	Typ_Pora								thermal_typ_pora = Typ_Pora::por_nie_lezy_na_brzegu_i_nie_ma_warunku_brzegowego;
	
	
	// HEAT definitions
	std::map<int, int>::iterator			boundary_cell_iterator;
	std::map<int, short int>::iterator		circumference_cell_iterator;
	Typ_Pora								cell_type;
	std::map<Face_handle_2D, int>			fast_cellsInSpheres2D;
	std::map<Face_handle_2D, int>			fast_pores;

	


	if (isPerformanceProfilerON)
		timeMarker_1 = perfomanceProfiler("Calling solveTransportEquations function took", timeMarker_1);
	
	
	/* ****************************************************** */
	/* CREATING SHALEFLOW OBJECT ************************** */
	if (_firstShaleFlowRun)
	{
		/* PROCEDURE STARTS */
		std::cerr << "\n\nINFO: Fluid flow sumilation has just started.\n";
		if (svr_IncludeEnergyEquation)
			std::cerr << "      Energy conservation equation will be solved.\n\n";
		else
			std::cerr << "\n";
		
		/* THIS IS FIRST RUN */
		_firstShaleFlowRun = false;

		currTime = clock();
		prevDemTime = currTime;
		prevShaleTime = currTime;
		prevTimeStep = 0.0;
		
		iterationNo = 0;
		simulTime = 0.0;
	}
	/* END OF CREATING SHALEFLOW OBJECT ********************* */
	/* ****************************************************** */
	
	
	
	
	/* ****************************************************** */
	/* CHECKING the limits of interface redrawing *********** */
	if (drawMaxIterToSkip < 1)
		drawMaxIterToSkip = 1;
	/* END OF CHECKING the limits of interface redrawing **** */
	/* ****************************************************** */
	
	
	
	
	/* ****************************************************** */
	/* SETTING THE RUN MODE *********************************
	 * print out test info to the console:			testMode
	 * don't print out test info to the console:	runMode
	*/
	if (isRunMode)
	{
		opMode = runMode;
		_dataExc.setRunMode(opMode);
		_dataExc.closeDebugFile();
	}
	else
	{
		opMode = debugMode;
		_dataExc.setRunMode(opMode);
		_dataExc.openDebugFile();
	}
	/* END OF SETTING THE RUN MODE ************************** */
	/* ****************************************************** */


	
	
	/* ****************************************************** */
	/* SETTING RUN MODE ************************************* */
	if (!_dataExc.isSimulInitiated())
	{
		/* SIMULATION INITIALIZATION MODE */
		simMode = init;
		gridType = oldGrid;
		std::cerr << "INFO: Initializing Vitual Pores system.\n";
	}
	else
	{
		simMode = simul;
		gridType = newGrid;
		
		if (!isQuietMode)
		{
			std::cerr << "\n--------------------------------------------------------------\n";
			std::cerr << "START OF CFD ITERATION no. = " << iterationNo << "\n\n";
		}

		currTime = (long int)clock();
		prevShaleTime = currTime;
		runDemTime = currTime - prevDemTime;
	}
	/* END OF SETTING RUN MODE ****************************** */
	/* ****************************************************** */
	
	

	/* *********************************************************************** */
	/* PROBLEM DEFINITION **************************************************** */
	{
		/* DEFINITIONS WHICH CAN BE CHANGED DURING INITIATION ONLY !!! */
		if (simMode == init)
		{
			_dataExc.setModelDimension(2);
			maxDiameter = 0.0;

			if ( (initialPoreFillRate < 1e-10) || (initialPoreFillRate > 1.0) )
			{
				std::cerr << "\nCRITICAL ERROR: Incorrect initial liquid fraction value (alfa q): must be (temporarily)  1e-10 <= aq <= 1.0.\n";
				stopRunningOnError();
			}

			/* Fluid (liquid and gas phases) properties ************* */
			_dataExc.setLiquidBulkMod				(liquidBulkModulus);
			_dataExc.setLiquidCompress				(liquidCompressibillity);
			_dataExc.setLiquidDynViscosity			(liquidDynamicViscosity);
			_dataExc.setLiquidRefDensity			(liquidReferenceDensity);
			_dataExc.setLiquidInterfacialTension	(liquidInterfacialTension);
			_dataExc.setLiquidContactAngle			(liquidContactAngle);
			_dataExc.setLiquidMaxCapillaryAperture	(liquidMaxCapillaryAperture);
			_dataExc.setLiquidMinCapillaryAperture	(liquidMinCapillaryAperture);
			_dataExc.setRefPressure					(referencePressure);
			_dataExc.setLiquidCriticalTemperature	(liquidCriticalTemperature);
			_dataExc.setLiquidCriticalPressure		(liquidCriticalPressure);
			_dataExc.setLiquidAcentricCoefficient	(liquidAccentricCoefficient);
			_dataExc.setLiquidMolecularWeight		(liquidMolecularWeight);
			_dataExc.setLiquidSpecificHeat			(liquidSpecificHeat);
			_dataExc.setLiquidThemalCoefficient		(liquidThemalCoefficient);
			_dataExc.setFluidReferenceTemperature	(fluidRefrenceTemperature);


			if (svr_IncludeEnergyEquation)
				_dataExc.setGasEOS_model_Ideal		(false);
			else
				_dataExc.setGasEOS_model_Ideal		(use_Gas_EOS_IdealGas_model);

			_dataExc.setFullEOSmodel				(svr_IncludeFullEOSmodel);


			_dataExc.setGasDynViscosity				(gasDynamicViscosity);
			_dataExc.setGasCompressFactor			(gasCompressFactor);
			_dataExc.setOperatingTemperature		(operatingTemperature);
			_dataExc.setGasMolecularWeight			(gasMolecularWeight);
			_dataExc.setGasConstant					(gasConstant);
			_dataExc.setGasCriticalTemperature		(gasCriticalTemperature);
			_dataExc.setGasCriticalPressure			(gasCriticalPressure);
			_dataExc.setGasAcentricCoefficient		(gasAcentricCoefficient);
			_dataExc.setGasSpecificHeat				(gasSpecificHeat);
			_dataExc.setGasThemalCoefficient		(gasThemalCoefficient);

			_dataExc.setChannelT2TapertureCoeff		(channelT2TapertureCoeff);

			_dataExc.setComputeShearStresses		(applyShearStress);
			_dataExc.setPerformanceProfilerON		(isPerformanceProfilerON);
			_dataExc.setQuietMode					(isQuietMode);

			/* FLUID BOUNDARY CONDITIONS **************************** */
			_dataExc.setStartPointsBC				(boundaryConditionsPointsStart);
			_dataExc.setEndPointsBC					(boundaryConditionsPointsEnd);
			_dataExc.setTypesBC						(boundaryConditionsTypes);
			_dataExc.setBoundaryFreePermeability	(boundaryFreePermeability);

			if (fluxBCcontrolled)
			{
				if (fluxBCmaxPressure <= 0.0)
				{
					std::cerr << "\nCRITICAL ERROR: Max value of volumetric flow rate in boundary condition is equel or less than zero. Value mast be positive.\n";
					stopRunningOnError();
				}

				if (fluxBCpressureHisteresis <= 0.0)
				{
					std::cerr << "\nCRITICAL ERROR: Max value of control histeresis of volumetric flow rate in boundary condition is equel or less than zero. Value mast be positive.\n";
					stopRunningOnError();
				}
			}
			_dataExc.setFluxBCcontrols				(fluxBCcontrolled, fluxBCmaxPressure, fluxBCpressureHisteresis);
			/* ****************************************************** */
			
			
			/* PATH FINDER SETTINGS ********************************* */
			_dataExc.setBCmainFlowPath						(isBCmainFlowPath);
			_dataExc.setPathfinderCriterion_global_local	(use_pathFinder_Global_Criterion);
			_dataExc.setIncreasePeakFlowCoeff				(increasePeakFlowCoeff);
			_dataExc.setIncreaseUpStreamFlowCoeff			(increaseUpStreamFlowCoeff);
			_dataExc.setVelocityWeightValue					(lengthWeightValue);
			_dataExc.setPathFinder_circle_coeff				(pathFinder_circle_coeff);
			/* ****************************************************** */


			/* ****************************************************** */
			/* SETTING RESULTS TO FILE ****************************** */
			_dataExc.setWriteResultsToFile			(writeResults);
			_dataExc.setWriteMultiResFiles			(writeMultiResFiles);
			_dataExc.setWriteResIterToSkip			(writeResIterStep);
			_dataExc.setWriteBasicResults			(writeBasicResults);
			_dataExc.setFluxesToWrite				(writeFluxesResults);
			_dataExc.setPrincFlowPathToWrite		(writePrincFlowPath);
			_dataExc.setWriteFilePath				(writeFilePath);
			_dataExc.setWriteMainPathTrackerToFile	(writeMainPathTrackerToFile);
			_dataExc.setRemeshingControlLogged		(isRemeshingControlLogged);

			if (writeResults && !writeMultiResFiles)
				_dataExc.setInitResultsFile();
			else if (!writeResults)
				_dataExc.closeResultsFile();

			if ( writeResults && fluxBCcontrolled)
				_dataExc.openFluxBCresultsFile();
			else if (!writeResults)
				_dataExc.closeFluxBCresultsFile();

			/* END OF SETTING RESULTS TO FILE *********************** */
			/* ****************************************************** */


			/* ******************* */
			/* SOLVER DFEFINITIONS */
			_dataExc.setIncludeCapillaryPressure	(svr_IncludeCapillaryPressure);
			_dataExc.setUse_SNAP_OFF_model			(svr_use_SNAP_OFF_model);

			if (svr_CourantNumber > 1.0)
			{
				std::cerr << "\nWARNING: Courant number can't be greater than  1. Value of 0.1 is recommended, thus it is set 0.1.\n";
				svr_CourantNumber = 0.1;
			}
			_dataExc.setCourantNumber				(svr_CourantNumber);
			_dataExc.setVelTimeDerivLimiter			(svr_VelTimeDerivLimiter);
			_dataExc.setFractPrecision				(svr_FractPrecision);
			
			/* ROUNDING ORDER **************************************** */
			if (svr_FractRoundOrder > 14)
				svr_FractRoundOrder = 14;
			
			if (svr_FractRoundOrder < 0)
				svr_FractRoundOrder = 0;
				
			Real	roundOrder = pow(10.0, (Real)svr_FractRoundOrder);
			
			_dataExc.setFractRoundOrder				( (int)roundOrder );
			/* ******************************************************* */
			
			_dataExc.setEnergyEquationON			(svr_IncludeEnergyEquation);
			_dataExc.setComputeFluxesOnBoundaries	(svr_CompBoundFluxes);
			_dataExc.updatePoreVolumes				(svr_UpdatePoreVolumes);
			_dataExc.setRealGeomForCapillaryFlow	(svr_RealGeomForCapillaryFlow);
			_dataExc.setMaxGradPressure				(svr_maxGradPressure);
			/* ******************* */



			/* HEAT BOUNDARY CONDITIONS ***************************** */
			if (svr_IncludeEnergyEquation)
			{
				_dataExc.setStartPointsHeatBC(BCthermalPointsStart);
				_dataExc.setEndPointsHeatBC(BCthermalPointsEnd);
				_dataExc.setTypesHeatBC(BCthermalTypes);
				_dataExc.setValuesHeatBC(BCthermalValue);
				_dataExc.setAirTempHeatBC(BCthermalAirTemperature);
				_dataExc.setConvCoeffHeatBC(BCthermalConvectiveCoeff);
			}
			/* ****************************************************** */



			/* ILL TRIANGLES DETECTION */
			_dataExc.setIllTrianglesDetect(illTrianglesDetect);
			_dataExc.setIllTrianglesTreshold(illSkewnessTreshold);
			_dataExc.setIllTrianglesVolumeTreshold(illTrianglesVolumeTreshold);

			_dataExc.setReData(avgSphereDiam, specPorosity);

			if (!isQuietMode)
			{
				std::cerr << "INFO: Average sphere diameter = " << avgSphereDiam << " m\n";
				std::cerr << "      Specimen porosity       = " << specPorosity*100.0 << "%\n\n";
			}

			
			/* PARALELLIZATION */
			_dataExc.setCoresNumber(coresNumber, chunkNo);

			timeStepNo = 0;
		}




		/* DEFINITIONS WHICH CAN BE CHANGED DURING SIMULATION */
		if (simMode == simul)
		{
			/* SETTING RESULTS TO FILE ****************************** */
			_dataExc.setWriteResultsToFile			(writeResults);
			_dataExc.setWriteMultiResFiles			(writeMultiResFiles);
			_dataExc.setWriteResIterToSkip			(writeResIterStep);
			_dataExc.setWriteBasicResults			(writeBasicResults);
			_dataExc.setFluxesToWrite				(writeFluxesResults);
			_dataExc.setPrincFlowPathToWrite		(writePrincFlowPath);
			_dataExc.setWriteFilePath				(writeFilePath);
			_dataExc.setWriteMainPathTrackerToFile	(writeMainPathTrackerToFile);

			if (writeResults && !writeMultiResFiles)
				_dataExc.setInitResultsFile();
			else if (!writeResults)
				_dataExc.closeResultsFile();

			if ( writeResults && fluxBCcontrolled)
				_dataExc.openFluxBCresultsFile();
			else if (!writeResults)
				_dataExc.closeFluxBCresultsFile();


			/* SOLVER DFEFINITIONS *********************************** */
			if (svr_CourantNumber > 0.1)
			{
				std::cerr << "\nWARNING: Courant number can't be greater than  1. Value of 0.1 is recommended, thus it is set 0.1.\n";
				svr_CourantNumber = 0.1;
			}
			_dataExc.setCourantNumber(svr_CourantNumber);
			_dataExc.setFractPrecision(svr_FractPrecision);

			_dataExc.setPerformanceProfilerON(isPerformanceProfilerON);
			_dataExc.setRemeshingControlLogged(isRemeshingControlLogged);
			_dataExc.setQuietMode(isQuietMode);
		}




		/* PREPARING FAST MAPS */
		if (svr_IncludeEnergyEquation)
		{
			if (!skipTransformation)
			{
				// Prepare fast_pores map
				fast_cellsInSpheres2D.clear();
				for (int i = 0; i < (int)cellsInSpheres.size(); i++)
					fast_cellsInSpheres2D.insert( std::pair<Face_handle_2D, int>(cellsInSpheres[i], i) );

				// Prepare fast_cellsInSpheres2D map
				fast_pores.clear();
				for (int i = 0; i < (int)por.size(); i++)
					fast_pores.insert( std::pair<Face_handle_2D, int>(*por[i].begin(), i) );
			}
		}
	}
	/* END OF PROBLEM definition ********************************************* */
	/* *********************************************************************** */
	
	
	
	if (isPerformanceProfilerON)
		timeMarker_1 = perfomanceProfiler("Initiating data in solveTransportEquations function took", timeMarker_1);
	
	
	
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* PORES SYSTEM DEFINITION ****************************************************************************************** */
	{
		/* ****************************************************************************************************************** */
		/* PORES DEFINITION ************************************************************************************************* */
		{
			/* NUMBER OF PORES IN THE SYSTEM */
			if (!skipTransformation)
			{
				poreError = _dataExc.setPoresNoInPoreSys(gridType,por.size());
				if(poreError) { std::cerr << "\nCRITICAL ERROR: Inserting pores failed.\n\n"; stopRunningOnError(); };
			}

			if (opMode == debugMode)
				debugFile << "\nPORES DATA TRANSFERRED TO ShaleFLow:\n\n";

			/* LIST OF PORES IN THE SYSTEM */
			bool							reachedAllBC = true;
			int								pos = 0;
			Real							sumPoresVolume = 0.0;
			

			pore_id = 0;
			isFreeBC = false;
			maxCoordX = -1e-20;
			minCoordX = 1e20;
			maxCoordY = -1e-20;
			minCoordY = 1e20;
			

			for(std::vector<Real>::iterator vol_it = por_vol.begin() ; vol_it != por_vol.end() ; vol_it++ , pore_id++)
			{
				boundary_pore_iterator = boundaryPores.find(pore_id);
				circumference_pore_iterator	= circumferencePores.find(pore_id);
				
				if (svr_IncludeEnergyEquation)
					thermal_boundary_pore_iterator = thermal_boundaryPores.find(pore_id);


				/* CHECKING PORES VOLUMES IN NEW GRID */
				if (!skipTransformation)
				{
					if (*vol_it <= floatPrec )
					{
						if (opMode == debugMode)
						{
							debugFile << "   Pore [" << pore_id << "]:   Vol = " << *vol_it << " m3\n";
							debugFile.flush();
						}

						if (opMode == debugMode) debugFile.flush();

						std::cout << "\nCRITICAL ERROR: Volume of pore no. " << pore_id << " in new grid is equal or less than ZERO, V = " << std::setprecision(std::numeric_limits<Real>::digits10+1) << *vol_it << " m3.\n";
						stopRunningOnError();
					}
				}



				if (simMode == simul)
				{
					if (!skipTransformation || !isInitBCfinished)
					{
						if ( svr_CompBoundFluxes )
						{
							// Jeżeli zmienna svr_CompBoundFluxes = true, oblicz średnią wartość strumienia płynu na brzegach, na których zdefiniowano warunki brzegowe,
							// to warunek brzegowy pressureBC jest przypisywany wyłącznie porom, które mają co najmniej 1 krawędź na brzegu próbki (przypadek 1).
							// Pozostałe, które technicznie powinny mieć warunek brzegowy pressureBC, są pomijane (nie mają warunku brzegowego, przypadek 3).

							//   ↓↓ CZY por znajduje się na obwodzie próbki?                      AND  ↓↓ CZY por ma określony warunek brzegowy ?
							if( (circumference_pore_iterator != circumferencePores.end() /*TAK*/) and (boundary_pore_iterator != boundaryPores.end() /*TAK*/) ) { typ_pora = por_lezy_na_brzegu_i_ma_warunek_brzegowy;           };	// przypadek 1
							if( (circumference_pore_iterator != circumferencePores.end() /*TAK*/) and (boundary_pore_iterator == boundaryPores.end() /*NIE*/) ) { typ_pora = por_lezy_na_brzegu_ale_nie_ma_warunku_brzegowego;   }; // przypadek 2
							if( (circumference_pore_iterator == circumferencePores.end() /*NIE*/) and (boundary_pore_iterator != boundaryPores.end() /*TAK*/) ) { typ_pora = por_nie_lezy_na_brzegu_i_nie_ma_warunku_brzegowego; }; // przypadek 3
							if( (circumference_pore_iterator == circumferencePores.end() /*NIE*/) and (boundary_pore_iterator == boundaryPores.end() /*NIE*/) ) { typ_pora = por_nie_lezy_na_brzegu_i_nie_ma_warunku_brzegowego; }; // przypadek 4
						}
						else
						{
							//   ↓↓ CZY por znajduje się na obwodzie próbki?                      AND  ↓↓ CZY por ma określony warunek brzegowy ?
							if( (circumference_pore_iterator != circumferencePores.end() /*TAK*/) and (boundary_pore_iterator != boundaryPores.end() /*TAK*/) ) { typ_pora = por_lezy_na_brzegu_i_ma_warunek_brzegowy;           };
							if( (circumference_pore_iterator != circumferencePores.end() /*TAK*/) and (boundary_pore_iterator == boundaryPores.end() /*NIE*/) ) { typ_pora = por_lezy_na_brzegu_ale_nie_ma_warunku_brzegowego;   };
							if( (circumference_pore_iterator == circumferencePores.end() /*NIE*/) and (boundary_pore_iterator != boundaryPores.end() /*TAK*/) ) { typ_pora = por_nie_lezy_na_brzegu_ale_ma_warunek_brzegowy;     };
							if( (circumference_pore_iterator == circumferencePores.end() /*NIE*/) and (boundary_pore_iterator == boundaryPores.end() /*NIE*/) ) { typ_pora = por_nie_lezy_na_brzegu_i_nie_ma_warunku_brzegowego; };
						}


						// Uwaga: to jest numer warunku brzegowego dla FLUID FLOW liczony od zera, po prostu numerek w tablicy `boundaryConditionsPointsStart`, `boundaryConditionsPointsEnd` itp
						int fluid_flow_BC = -1; // gdy ten por nie ma warunku brzegowego to jest -1
						// Uwaga: to jest numer warunku brzegowego dla HEAT TRANSFER liczony od zera, po prostu numerek w tablicy `BCthermalPointsStart`, `BCthermalPointsEnd` itp
						int thermal_BC = -1; // gdy ten por nie ma warunku brzegowego to jest -1


						if (boundary_pore_iterator != boundaryPores.end())
							fluid_flow_BC = boundary_pore_iterator->second; // a gdy ma warunek brzegowy, to tutaj siedzi jego numer, liczony od zera.
						
						if (svr_IncludeEnergyEquation)
						{
							if (thermal_boundary_pore_iterator != thermal_boundaryPores.end())
								thermal_BC = thermal_boundary_pore_iterator->second; // a gdy ma warunek brzegowy, to tutaj siedzi jego numer, liczony od zera.
						}


						
						boost::tie(sBound,eBound,cGravity,vert1,vert2,vert3) = stools.znajdz_trojkat_o_ktorym_mowa(por,pore_id,circumferencePores);
						
						Real BCvalue = 0.0;
						Real BCliquidphasefraction = 0.0;
						Real pBCthermalvalue = 0.0;
						Real pBCthermalAirTemperature = 0.0;
						Real pBCthermalConvectiveCoeff = 0.0;
						int eID = fluid_flow_BC;
						int thermal_eID = thermal_BC;
						
						{
							// znajdźmy trójkąt od tego pora i jego dane - to jest potrzebne we wszystkich czterech przypadkach
							poreVertexes.clear();
							poreVertexes.push_back(vert1);
							poreVertexes.push_back(vert2);
							poreVertexes.push_back(vert3);


							/* CHECKING SPECIMEN DIMENSIONS (left bottom corner and right top corner) */
							maxCoordX = std::max(maxCoordX, vert1[0]);
							maxCoordX = std::max(maxCoordX, vert2[0]);
							maxCoordX = std::max(maxCoordX, vert3[0]);

							maxCoordY = std::max(maxCoordY, vert1[1]);
							maxCoordY = std::max(maxCoordY, vert2[1]);
							maxCoordY = std::max(maxCoordY, vert3[1]);

							minCoordX = std::min(minCoordX, vert1[0]);
							minCoordX = std::min(minCoordX, vert2[0]);
							minCoordX = std::min(minCoordX, vert3[0]);

							minCoordY = std::min(minCoordY, vert1[1]);
							minCoordY = std::min(minCoordY, vert2[1]);
							minCoordY = std::min(minCoordY, vert3[1]);
						}

						
						
						
						/* CHECKING AVAILABLE TYPES OF BOUNDARY CONDITIONS */
						if ( ( boundaryConditionsTypesConverted[boundary_pore_iterator->second] != pore::noBC) &&
							( boundaryConditionsTypesConverted[boundary_pore_iterator->second] != pore::fluxBC) &&
							( boundaryConditionsTypesConverted[boundary_pore_iterator->second] != pore::pressureBC) &&
							( boundaryConditionsTypesConverted[boundary_pore_iterator->second] != pore::free) )
						{
							std::cerr << "\nCRITICAL ERROR: This type of boundary condition is not supported for now\n";
							stopRunningOnError();
						}

						
						
						
						/* CHECKING FLUID FLOW BOUNDARY CONDITIONS IF ANY */
						switch(typ_pora)
						{
							case por_lezy_na_brzegu_i_ma_warunek_brzegowy :
							case por_nie_lezy_na_brzegu_ale_ma_warunek_brzegowy :

								if ( boundaryConditionsTypesConverted[boundary_pore_iterator->second] == pore::free)
								{
									BCvalue = 0.0;
									BCliquidphasefraction = 0.0;
								}
								else
								{
									if (boundaryConditionsStartValue[boundary_pore_iterator->second] < boundaryConditionsEndValue[boundary_pore_iterator->second])
									{
										if ( (boundaryConditionsIncPerIteration[boundary_pore_iterator->second] >= 0) && (boundaryConditionsIncPerSecond[boundary_pore_iterator->second] >=0) )
										{
											BCvalue = std::min(
														boundaryConditionsStartValue     [boundary_pore_iterator->second]
													  + boundaryConditionsIncPerIteration[boundary_pore_iterator->second] * iterationNo
													  + boundaryConditionsIncPerSecond   [boundary_pore_iterator->second] * scene->time
													, boundaryConditionsEndValue[boundary_pore_iterator->second] );
											
											if (boundaryConditionsLiquidPhaseFraction.size() == boundaryConditionsStartValue.size())
												BCliquidphasefraction = boundaryConditionsLiquidPhaseFraction[boundary_pore_iterator->second];
											else
												BCliquidphasefraction = 1.0;

											if (!isInitBCfinished && reachedAllBC)
											{
												if (BCvalue < boundaryConditionsEndValue[boundary_pore_iterator->second])
													reachedAllBC = false;
											}
										}
										else
										{
											std::cerr << "\nCRITICAL ERROR: start_value < end_value BUT increment is negative !!!\n\n";
											stopRunningOnError();
										}
									}
									else
									{
										if ( (boundaryConditionsIncPerIteration[boundary_pore_iterator->second] <= 0) && (boundaryConditionsIncPerSecond[boundary_pore_iterator->second] <=0) )
										{
											BCvalue = std::max(
														boundaryConditionsStartValue     [boundary_pore_iterator->second]
													  + boundaryConditionsIncPerIteration[boundary_pore_iterator->second] * iterationNo
													  + boundaryConditionsIncPerSecond   [boundary_pore_iterator->second] * scene->time
													, boundaryConditionsEndValue[boundary_pore_iterator->second] );
											
											if (boundaryConditionsLiquidPhaseFraction.size() == boundaryConditionsStartValue.size())
												BCliquidphasefraction = boundaryConditionsLiquidPhaseFraction[boundary_pore_iterator->second];
											else
												BCliquidphasefraction = 1.0;

											if (!isInitBCfinished && reachedAllBC)
											{
												if (BCvalue > boundaryConditionsEndValue[boundary_pore_iterator->second])
													reachedAllBC = false;
											}
										}
										else
										{
											std::cerr << "\nCRITICAL ERROR: start_value > end_value BUT increment is positive !!!\n\n";
											stopRunningOnError();
										}
									}
								}


								break;

							default :
								BCvalue = 0.0;
								BCliquidphasefraction = 1.0;
								break;	
						}
						
						
						
						
						/* CHECKING HEAT TRANSFER BOUNDARY CONDITIONS IF ANY ************************************************************ */
						if (svr_IncludeEnergyEquation)
						{
							//   ↓↓ CZY por znajduje się na obwodzie próbki?                      AND  ↓↓ CZY por ma określony warunek brzegowy ?
							if( (circumference_pore_iterator != circumferencePores.end() /*TAK*/) and (thermal_boundary_pore_iterator != thermal_boundaryPores.end() /*TAK*/) ) { thermal_typ_pora = por_lezy_na_brzegu_i_ma_warunek_brzegowy;           };
							if( (circumference_pore_iterator != circumferencePores.end() /*TAK*/) and (thermal_boundary_pore_iterator == thermal_boundaryPores.end() /*NIE*/) ) { thermal_typ_pora = por_lezy_na_brzegu_ale_nie_ma_warunku_brzegowego;   };
							if( (circumference_pore_iterator == circumferencePores.end() /*NIE*/) and (thermal_boundary_pore_iterator != thermal_boundaryPores.end() /*TAK*/) ) { thermal_typ_pora = por_nie_lezy_na_brzegu_ale_ma_warunek_brzegowy;     };
							if( (circumference_pore_iterator == circumferencePores.end() /*NIE*/) and (thermal_boundary_pore_iterator == thermal_boundaryPores.end() /*NIE*/) ) { thermal_typ_pora = por_nie_lezy_na_brzegu_i_nie_ma_warunku_brzegowego; };
							
							
							/* CHECKING AVAILABLE TYPES OF BOUNDARY CONDITIONS */
							if ( ( thermal_boundaryConditionsTypesConverted[thermal_boundary_pore_iterator->second] != pore::thermalBCtype::nothermalBC) &&
								( thermal_boundaryConditionsTypesConverted[thermal_boundary_pore_iterator->second] != pore::thermalBCtype::heatFlux) &&
								( thermal_boundaryConditionsTypesConverted[thermal_boundary_pore_iterator->second] != pore::thermalBCtype::temperatureBC) &&
								( thermal_boundaryConditionsTypesConverted[thermal_boundary_pore_iterator->second] != pore::thermalBCtype::thermalfree) &&
								( thermal_boundaryConditionsTypesConverted[thermal_boundary_pore_iterator->second] != pore::thermalBCtype::convectiveBC) )
							{
								std::cerr << "\nCRITICAL ERROR: This type of boundary condition is not supported for now\n";
								stopRunningOnError();
							}

							switch(thermal_typ_pora)
							{
								case por_lezy_na_brzegu_i_ma_warunek_brzegowy :
								case por_nie_lezy_na_brzegu_ale_ma_warunek_brzegowy :

									/* CHECKING DEFINITION OF BOUNDARY CONDITIONS */

									if ( thermal_boundaryConditionsTypesConverted[thermal_boundary_pore_iterator->second] == pore::thermalBCtype::thermalfree)
									{
										pBCthermalvalue = 0.0;
										pBCthermalAirTemperature = 0.0;
										pBCthermalConvectiveCoeff = 0.0;
									}
									else if ( thermal_boundaryConditionsTypesConverted[thermal_boundary_pore_iterator->second] == pore::thermalBCtype::convectiveBC)
									{
										if ( (BCthermalAirTemperature.size() == 0) || (BCthermalConvectiveCoeff.size() == 0) )
										{
											std::cerr << "\nCRITICAL ERROR: Value of thermal boundary condition for this type is not defined.\n";
											stopRunningOnError();
										}

										pBCthermalvalue = 0.0;
										pBCthermalAirTemperature = BCthermalAirTemperature[thermal_boundary_pore_iterator->second];
										pBCthermalConvectiveCoeff = BCthermalConvectiveCoeff[thermal_boundary_pore_iterator->second];
									}
									else
									{
										pBCthermalvalue = BCthermalValue[thermal_boundary_pore_iterator->second];
										pBCthermalAirTemperature = 0.0;
										pBCthermalConvectiveCoeff = 0.0;
									}

									break;

								default :
									pBCthermalvalue = 0.0;
									pBCthermalAirTemperature = 0.0;
									pBCthermalConvectiveCoeff = 0.0;
									
									break;	
							}
						}
						/* ************************************************************************************************************** */


						

						std::set<Face_handle_2D>& this_pore = por[pore_id];
						Face_handle_2D face = *(this_pore.begin());
						
						switch(typ_pora)
						{
							case por_lezy_na_brzegu_i_ma_warunek_brzegowy :

								if (!skipTransformation)
									_dataExc.setPoreToPoreSys(gridType, pore_id, face, *vol_it, boundaryConditionsTypesConverted[boundary_pore_iterator->second], BCvalue,
											true, eID, sBound, eBound, cGravity, poreVertexes, BCliquidphasefraction);
								else
									_dataExc.updatePoreBC(gridType, pore_id, BCvalue);
								

								if (boundaryConditionsTypesConverted[boundary_pore_iterator->second] == pore::free)
									isFreeBC = true;

								if (eID > -1)
								{
									if (boundList.size() == 0)
										boundList.push_back( std::pair< int, int >(eID, 1) );
									else
									{
										bool isInList = false;

										pos = 0;
										for (int j = 0; j < (int)boundList.size(); j++)
											if (eID == boundList[j].first)
											{
												isInList = true;
												pos = j;
												break;
											}

										if (!isInList)
											boundList.push_back( std::pair< int, int >(eID, 1) );
										else
											boundList[pos] = std::pair< int, int>(boundList[pos].first, boundList[pos].second + 1);
									}
								}

								if ( (opMode == debugMode) && (!skipTransformation) )
								{
									debugFile << "   Pore [" << pore_id << "]:   IS ON BOUNDARY AND HAS BC,   Vol = " << *vol_it << " m3,   BC Type = " <<
										boundaryConditionsTypesConverted[boundary_pore_iterator->second] << ",   BC Value = " << BCvalue <<
										" Pa,   Bound. no. = " << eID << ",   Start coord. = " << sBound <<
										",   End coord. = " << eBound << ",   C. of Grav. coord. = " << cGravity << "\n";
									
									debugFile.flush();
								}
								
								sumPoresVolume += *vol_it;

							break;
							case por_lezy_na_brzegu_ale_nie_ma_warunku_brzegowego :

								if (!skipTransformation)
									_dataExc.setPoreToPoreSys(gridType, pore_id, face, *vol_it , true, -1, sBound, eBound, cGravity, poreVertexes);

								if ( (opMode == debugMode) && (!skipTransformation) )
								{
									debugFile << "   Pore [" << pore_id << "]:   IS ON BOUNDARY BUT HAS NO BC,   Vol = " << *vol_it << " m3,   Bound. no. = " << eID << 
											",   Start coord. = " << sBound << ",   End coord. = " << eBound << ",   C. of Grav. coord. = " << cGravity << "\n";
									
									debugFile.flush();
								}
								
								sumPoresVolume += *vol_it;

							break;
							case por_nie_lezy_na_brzegu_ale_ma_warunek_brzegowy :

								if (!skipTransformation)
									_dataExc.setPoreToPoreSys(gridType, pore_id, face, *vol_it, boundaryConditionsTypesConverted[boundary_pore_iterator->second], BCvalue,
										false, eID, sBound, eBound, cGravity, poreVertexes, BCliquidphasefraction);
								else
									_dataExc.updatePoreBC(gridType, pore_id, BCvalue);
								

								if (eID > -1)
								{
									if (boundList.size() == 0)
										boundList.push_back( std::pair< int, int >(eID, 1) );
									else
									{
										bool isInList = false;

										pos = 0;
										for (int j = 0; j < (int)boundList.size(); j++)
											if (eID == boundList[j].first)
											{
												isInList = true;
												pos = j;
												break;
											}

										if (!isInList)
											boundList.push_back( std::pair< int, int >(eID, 1) );
										else
											boundList[pos] = std::pair< int, int>(boundList[pos].first, boundList[pos].second + 1);
									}
								}

								if ( (opMode == debugMode) && (!skipTransformation) )
								{
									debugFile << "   Pore [" << pore_id << "]:   IS NOT ON BOUNDARY AND HAS BC,   Vol = " << *vol_it << " m3,   BC Type = " <<
											boundaryConditionsTypesConverted[boundary_pore_iterator->second] << ",   BC Value = " << BCvalue <<
											" Pa,   Bound. no. = " << eID << ",   Start coord. = " << sBound <<
											",   End coord. = " << eBound << ",   C. of Grav. coord. = " << cGravity << "\n";
									
									debugFile.flush();
								}
								
								sumPoresVolume += *vol_it;

							break;
							case por_nie_lezy_na_brzegu_i_nie_ma_warunku_brzegowego :

								if (!skipTransformation)
									_dataExc.setPoreToPoreSys(gridType, pore_id, face, *vol_it , false, cGravity, poreVertexes);

								if ( (opMode == debugMode) && (!skipTransformation) )
								{
									debugFile << "   Pore [" << pore_id << "]:   IS NOT ON BOUNDARY AND HAS NO BC,   Vol = " << *vol_it << " m3\n";
									debugFile.flush();
								}
								
								sumPoresVolume += *vol_it;

							break;

							default :
								std::cerr << "\nCRITICAL ERROR: I don't know what to do with this pore = "<<pore_id<<"\n";
								exit(1);
						}
						
						
						
						
						/* UPDATING HEAT TRANSFER BOUNDARY CONDITIONS IF ANY ************************************************************* */
						if (svr_IncludeEnergyEquation)
						{
							switch(thermal_typ_pora)
							{
								case por_lezy_na_brzegu_i_ma_warunek_brzegowy :

									_dataExc.updatePoreThermalBC(gridType, pore_id, thermal_boundaryConditionsTypesConverted[thermal_boundary_pore_iterator->second], pBCthermalvalue, pBCthermalAirTemperature, pBCthermalConvectiveCoeff);


									if (thermal_eID > -1)
									{
										if (thermal_boundList.size() == 0)
											thermal_boundList.push_back( std::pair< int, int >(thermal_eID, 1) );
										else
										{
											bool isInList = false;

											pos = 0;
											for (int j = 0; j < (int)thermal_boundList.size(); j++)
												if (thermal_eID == thermal_boundList[j].first)
												{
													isInList = true;
													pos = j;
													break;
												}

											if (!isInList)
												thermal_boundList.push_back( std::pair< int, int >(thermal_eID, 1) );
											else
												thermal_boundList[pos] = std::pair< int, int>(thermal_boundList[pos].first, thermal_boundList[pos].second + 1);
										}
									}

									if (opMode == debugMode)
									{
										debugFile << "   Pore [" << pore_id << "]:   IS ON THERMAL BOUNDARY AND HAS BC,   Vol = " << *vol_it << " m3,   BC Type = " <<
											thermal_boundaryConditionsTypesConverted[thermal_boundary_pore_iterator->second] << ",   BC Value = " << pBCthermalvalue <<
											" Pa,   Bound. no. = " << thermal_eID << ",   Start coord. = " << sBound <<
											",   End coord. = " << eBound << ",   C. of Grav. coord. = " << cGravity << "\n";

										debugFile.flush();
									}

								break;
								case por_lezy_na_brzegu_ale_nie_ma_warunku_brzegowego :

									_dataExc.updatePoreThermalBC(gridType, pore_id, pore::thermalBCtype::nothermalBC, 0.0, 0.0, 0.0);

									if (opMode == debugMode)
									{
										debugFile << "   Pore [" << pore_id << "]:   IS ON THERMAL BOUNDARY BUT HAS NO BC,   Vol = " << *vol_it << " m3,   Bound. no. = " << thermal_eID << 
												",   Start coord. = " << sBound << ",   End coord. = " << eBound << ",   C. of Grav. coord. = " << cGravity << "\n";

										debugFile.flush();
									}

								break;
								case por_nie_lezy_na_brzegu_ale_ma_warunek_brzegowy :

									_dataExc.updatePoreThermalBC(gridType, pore_id, thermal_boundaryConditionsTypesConverted[thermal_boundary_pore_iterator->second], pBCthermalvalue, pBCthermalAirTemperature, pBCthermalConvectiveCoeff);


									if (thermal_eID > -1)
									{
										if (thermal_boundList.size() == 0)
											thermal_boundList.push_back( std::pair< int, int >(thermal_eID, 1) );
										else
										{
											bool isInList = false;

											pos = 0;
											for (int j = 0; j < (int)thermal_boundList.size(); j++)
												if (thermal_eID == thermal_boundList[j].first)
												{
													isInList = true;
													pos = j;
													break;
												}

											if (!isInList)
												thermal_boundList.push_back( std::pair< int, int >(thermal_eID, 1) );
											else
												thermal_boundList[pos] = std::pair< int, int>(thermal_boundList[pos].first, thermal_boundList[pos].second + 1);
										}
									}

									if (opMode == debugMode)
									{
										debugFile << "   Pore [" << pore_id << "]:   IS NOT ON BOUNDARY AND HAS BC,   Vol = " << *vol_it << " m3,   BC Type = " <<
												thermal_boundaryConditionsTypesConverted[thermal_boundary_pore_iterator->second] << ",   BC Value = " << pBCthermalvalue <<
												" Pa,   Bound. no. = " << thermal_eID << ",   Start coord. = " << sBound <<
												",   End coord. = " << eBound << ",   C. of Grav. coord. = " << cGravity << "\n";

										debugFile.flush();
									}

								break;
								case por_nie_lezy_na_brzegu_i_nie_ma_warunku_brzegowego :

									_dataExc.updatePoreThermalBC(gridType, pore_id, pore::thermalBCtype::nothermalBC, 0.0, 0.0, 0.0);

									if (opMode == debugMode)
									{
										debugFile << "   Pore [" << pore_id << "]:   IS NOT ON BOUNDARY AND HAS NO BC,   Vol = " << *vol_it << " m3\n";
										debugFile.flush();
									}

								break;

								default :
									std::cerr << "\nCRITICAL ERROR: I don't know what to do with this pore = "<<pore_id<<"\n";
									exit(1);
							}
						}
						/* ************************************************************************************************************** */
						
						
						
						/* PORE NEIGHBORS GENERATION AND THERMAL PROPERTIES ***************************************************************** */
						if (svr_IncludeEnergyEquation && !skipTransformation)
						{
							Face_handle_2D										currFace = *por[pore_id].begin();
							std::vector< std::pair<int, pore::connectType> >	poreNeighbors = atools.findPoreNeighbors( currFace, mTT, fast_cellsInSpheres2D, fast_pores );

							_dataExc.setPoreNeighbors(gridType, pore_id, poreNeighbors);
							_dataExc.setPoreHeatProperties(gridType, pore_id, gasSpecificHeat, gasThemalCoefficient, liquidSpecificHeat, liquidThemalCoefficient);
						}
						/* ****************************************************************************************************************** */
					}


					if (skipTransformation && isInitBCfinished && svr_UpdatePoreVolumes)
					{
						Face_handle_2D					curr_face = *(por[pore_id].begin());
						Real							newVol = _dataGrid.retrieveNewVolume(curr_face);
						Real							dVol = _dataGrid.retrieveVolumeIncrease(curr_face);
						std::vector< Eigen::Vector3d >	vertexes = _dataGrid.retrieveNewVertexes(curr_face);

						// UPDATE VOLUME CHANGES
						_dataExc.update_dVol(gridType, pore_id, newVol, dVol, vertexes);
					}
				}
				else if (simMode == init)
				{
					/* INITIAL CONDITIONS */
					if (opMode == debugMode)
					{
						debugFile << "   Pore [" << pore_id << "]:   Vol = " << *vol_it << " m3\n";
						debugFile.flush();
					}

					_dataExc.setPoreToPoreSys(gridType, pore_id, *vol_it , false);
					
					if (svr_IncludeEnergyEquation)
						_dataExc.setPoreHeatProperties(gridType, pore_id, gasSpecificHeat, gasThemalCoefficient, liquidSpecificHeat, liquidThemalCoefficient);
				}
			}
			
			
			
			if (opMode == debugMode)
			{
				debugFile << "\n   Total volume of fluid in pores = " << sumPoresVolume << " m3\n\n";
				debugFile.flush();	
			}
			

			
			
			/* CHECK WHETHER BOUNDARY CONDITIONS REACHED THEIR FINAL VALUES ***************************************************** */
			if (!isInitBCfinished && reachedAllBC && (simMode == simul))
				isInitBCfinished = true;
			/* ****************************************************************************************************************** */


			
			/* PROCESSING AND SENDING MESSAGES ********************************************************************************** */
			if (!skipTransformation)
			{
				if ( (simMode == simul) && (iterationNo == 0) )
				{
					if (!isQuietMode)
					{
						std::cerr << "INFO: Specimen dimensions:\n";
						std::cerr << "      Min. coord.:  x = " << minCoordX << " [m],   y = " << minCoordY << " [m]\n";
						std::cerr << "      Max. coord.:  x = " << maxCoordX << " [m],   y = " << maxCoordY << " [m]\n\n";
					}
				}


				if (boundList.size() > 0)
				{
					if (!isQuietMode)
					{
						for (int i = 0; i < (int)boundList.size(); i++)
							std::cerr << "INFO: Found boundary no. " << boundList[i].first << "   of " << boundList[i].second << " triangles.\n";

						std::cerr << "\n";
					}
				}
				else if ( (boundList.size() == 0) && (simMode == simul) )
				{
					if (!isQuietMode)
						std::cerr << "WARNING: No boundary has been found!\n\n";
				}
				
				
				if (svr_IncludeEnergyEquation)
				{
					if (thermal_boundList.size() > 0)
					{
						if (!isQuietMode)
						{
							for (int i = 0; i < (int)thermal_boundList.size(); i++)
								std::cerr << "INFO: Found thermal boundary no. " << thermal_boundList[i].first << "   of " << thermal_boundList[i].second << " triangles.\n";

							std::cerr << "\n";
						}
					}
					else if ( (thermal_boundList.size() == 0) && (simMode == simul) )
					{
						if (!isQuietMode)
							std::cerr << "WARNING: No thermal boundary has been found!\n\n";
					}
				}
			}
			/* ****************************************************************************************************************** */
			


			/* ****************************************************************************************************************** */
			/* PORES EVOLUTION FROM OLD GRID TO NEW GRID ***************************** */
			if (!skipTransformation)
			{
				if (simMode == simul)
				{
					Real oldVol = 0.0;
					Real newVol = 0.0;
					Real maxVol = -1e20;
					Real minVol = 1e20;
					Real avgVol = 0.0;


					if (opMode == debugMode)
						debugFile << "\nDEM: Checking pores evolution from OLD GRID to NEW GRID\n";

					pore_id=0;
					for (std::vector< std::map<int,Real> >::iterator newPore_it = newPoreId__oldPoreIds_Vol.begin() ; newPore_it != newPoreId__oldPoreIds_Vol.end() ; newPore_it++, pore_id++)
					{
						newVol = _dataExc.getPoreVolume(newGrid, pore_id);
						oldVol = 0.0;

						avgVol += newVol;
						if (maxVol < newVol) maxVol = newVol;
						if (minVol > newVol) minVol = newVol;

						for ( std::map<int,Real>::iterator oldPore_it = newPore_it->begin(); oldPore_it != newPore_it->end(); oldPore_it++)
						{
							_dataExc.setPrevPoresToPore(gridType, pore_id, oldPore_it->first, oldPore_it->second, pore::fromPore);
							oldVol += oldPore_it->second;

							if (oldPore_it->second <= 0.0)
							{
								if (opMode == debugMode) debugFile.flush();
								std::cerr << "\nCRITICAL ERROR: The transfered volume of old pore is less or equal than zero\n";
								stopRunningOnError();
							}
						}

						if (oldVol == 0.0)
							oldVol = -newVol;

						if (opMode == debugMode)
						{
							if (newVol / oldVol != 1.0)
							{
								debugFile << "Pore [" << pore_id << "]: factor of changed volume (new/old) = " << newVol/oldVol << " [-]\n";	
								debugFile.flush();
							}
						}
					}

					if (opMode == debugMode)
						debugFile << "\n";

					avgVol = avgVol / por.size();

					if (!isQuietMode)
					{
						std::cerr << "INFO: Average pore volume = " << avgVol << " m3\n";
						std::cerr << "      Minimum pore volume = " << minVol << " m3\n";
						std::cerr << "      Maximum pore volume = " << maxVol << " m3\n";
						std::cerr << "      ILL pore ratio      = " << minVol/avgVol << " -\n\n";
					}

					/* VOLUMETRIC TEST : Comparison of total pores volume in OLD and NEW GRID */
					if (opMode == debugMode)
					{
						oldPoresVolume = 0.0;
						for (int i = 0; i < _dataExc.getPoresNoInPoreSys(oldGrid); i++)
							oldPoresVolume += _dataExc.getPoreVolume(oldGrid, i);

						newPoresVolumeMK = 0.0;
						for (int i = 0; i < _dataExc.getPoresNoInPoreSys(newGrid); i++)
							newPoresVolumeMK += _dataExc.getPoreVolume(newGrid, i);

						debugFile << "Total grid volume change = " << newPoresVolumeMK/oldPoresVolume << "[-].\n";
						debugFile.flush();
					}

					if (opMode == debugMode) debugFile.flush();
				}
			}
			/* END OF PORES EVOLUTION CHECK ************************************************************************************* */
			/* ****************************************************************************************************************** */
		}
		/* END OF PORES DEFINITION ****************************************************************************************** */
		/* ****************************************************************************************************************** */


		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Transfering pores data in solveTransportEquations function took", timeMarker_1);


		
		/* ****************************************************************************************************************** */
		/* CHANNELS DEFINITION ********************************************************************************************** */
		{
			/* NUMBER OF CHANNELS IN THE SYSTEM ********************************************************************************* */
			if (!skipTransformation)
				_dataExc.setConnectionsNoInPoreSys(gridType,ch_con.size());
			/* ****************************************************************************************************************** */
			
			

			/* LIST OF CHANNELS IN THE SYSTEM *********************************************************************************** */
			int ch_id=0;
			Real			stress = 0.0;
			Real			corrStress = 0.0;
			bool			foundITZ = false;
			std::string		strITZ = "";
			std::ofstream	ioforces;
			Real			channVolume = 0.0;

			zanotowane_na_boku_pcLen.clear();
			zanotowane_na_boku_pcLen.resize(ch_con.size() , 0);


			if (!skipTransformation)
			{
				if (writeForcesToFile && (iterationNo == 0))
				{
					time_t timer;
					struct tm * timeinfo;
					std::string fpath = writeFilePath + "VPN_debug_forces_0.txt";

					time(&timer);
					timeinfo = localtime(&timer);

					if (ioforces.is_open()) ioforces.close();

					ioforces.open(fpath, std::ofstream::trunc);
					ioforces << "FORCES IN CONTACTS:   Iteration no. = " << iterationNo << ",   Time = " << asctime(timeinfo) << "\n\n";
				}
				else if (writeForcesToFile && (iterationNo > 0))
				{
					time_t timer;
					struct tm * timeinfo;
					std::string fpath = writeFilePath + "VPN_debug_forces_current.txt";

					time(&timer);
					timeinfo = localtime(&timer);

					if (ioforces.is_open()) ioforces.close();

					ioforces.open(fpath, std::ofstream::trunc);
					ioforces << "FORCES IN CONTACTS:   Iteration no. = " << iterationNo << ",   Time = " << asctime(timeinfo) << "\n\n";
				}
			}


			
			/* LOOP OVER LIST OF CHANNELS ************************************************************************************** */
			ch_id = 0;
			//       channel_id           0   1      2          3        4                                  5                     6          7                    8
			for(std::vector<boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start*/, Vector3r /*ch_end*/> >::iterator por_it = ch_con.begin()
				; por_it != ch_con.end()
				; por_it++, ch_id++)
			{
				if (por_it->get<4>() == false)
				{
					/* THIS IS CHANNEL S2S ********************************************************************************************** */
					Body::id_t id1		= por_it->get<2>();
					Body::id_t id2		= por_it->get<3>();
					Real F				= -1.0;
					Real F1				= -1.0;
					Real pcWidth		= 0;
					const Sphere* s1	= dynamic_cast<Sphere*>(((*(scene->bodies))[id1])->shape.get());
					const Sphere* s2	= dynamic_cast<Sphere*>(((*(scene->bodies))[id2])->shape.get());
					


					if (not s1 or not s2)
					{
						std::cerr << "\nCRITICAL ERROR: Only spheres are supported at the moment.\n";
						stopRunningOnError();
					}
					

					Real	r1 = s1->radius;
					Real	r2 = s2->radius;
					Real	pcLen = por_it->get<6>();
					Real	contactArea = pow((r1 + r2)/ 2.0, 2.0);
					int		pore1 = por_it->get<0>();
					int		pore2 = por_it->get<1>();


					if (simMode == init)
					{
						if (maxDiameter < 2*r1) maxDiameter = 2*r1;
						if (maxDiameter < 2*r2) maxDiameter = 2*r2;
					}


					// This new approach to relate hydraulic aperture to sphere radius
					pcLen  = findDistanceBetweenCentersOfTwoPoreTriangles_and_vector(pore1,pore2,por).first;

					
					const boost::shared_ptr<Interaction>& I = scene->interactions->find(id1,id2);

					if ( (not I) || (not I->isReal()) )
					{
						//  There is no contact or contact is not real. F = 0 is assumed.
						F = 0.0;
						F1 = 0.0;
					}
					else
					{
						const GenericSpheresContact*	geom = dynamic_cast<GenericSpheresContact*>(I->geom.get());
						const NormShearPhys*			phys = dynamic_cast<NormShearPhys*>(I->phys.get());

						if (not geom or not phys)
						{
							std::cerr << "\nCRITICAL ERROR: Only GenericSpheresContact and NormShearPhys are supported at the moment.\n";
							stopRunningOnError();
						}

						Vector3r&						pos1 = ((*(scene->bodies))[id1])->state->pos;
						Vector3r&						pos2 = ((*(scene->bodies))[id2])->state->pos;
						Vector3r						diff = pos2-pos1;
						Real							len = diff.norm();
						const Vector3r&					n = geom->normal;      // normalny wektor kontaktu pomiędzy kulkami
						const Vector3r&					f = phys->normalForce; // sila normalna miedzy kulkami
						Real							kn = phys->kn;
						
						
						F=f.dot(n);
						F1 = (r1 + r2 - len) * kn;
					}


					stress = F1 / contactArea;
					
					if (stress < 0.0)
						corrStress = 0.0;
					else
						corrStress = stress;

					if ( (nameOfDiffPermMaterial != "") && ch_mat[ch_id].first && !foundITZ )
					{
						foundITZ = true;
						strITZ = ch_mat[ch_id].second;
					}


					Real pcWidth_max = 0.0;
					Real pcWidth_min = 0.0;


					if (F1 == 0.0)
					{
						/* Kulki straciły kontakt ale ciągle jest kanal S2S */
						if (nameOfDiffPermMaterial != "")
						{
							if (ch_mat[ch_id].first)
							{
								pcWidth = flowIncreaseDiffPermMaterial_S2S * channelS2SapertureCoeff * initE0Stress;
								
								pcWidth_max = flowIncreaseDiffPermMaterial_S2S * channelS2SapertureCoeff * initE0Stress;
								pcWidth_min = flowIncreaseDiffPermMaterial_S2S * channelS2SapertureCoeff * initEInfStress;
							}
							else
							{
								pcWidth = channelS2SapertureCoeff * initE0Stress;
								
								pcWidth_max = channelS2SapertureCoeff * initE0Stress;
								pcWidth_min = channelS2SapertureCoeff * initEInfStress;
							}
						}
						else
						{
							pcWidth = channelS2SapertureCoeff * initE0Stress;
							
							pcWidth_max = channelS2SapertureCoeff * initE0Stress;
							pcWidth_min = channelS2SapertureCoeff * initEInfStress;
						}
					}
					else
					{
						pcWidth = channelS2SapertureCoeff * ( initEInfStress + (initE0Stress - initEInfStress) * std::exp(initStressFactor*(corrStress)/1000000.0) );
						
						if (nameOfDiffPermMaterial != "")
						{
							if (ch_mat[ch_id].first)
								pcWidth *= flowIncreaseDiffPermMaterial_S2S;
						}


						if (nameOfDiffPermMaterial != "")
						{
							if (ch_mat[ch_id].first)
							{
								if (pcWidth > (flowIncreaseDiffPermMaterial_S2S * channelS2SapertureCoeff * initE0Stress))
									pcWidth = flowIncreaseDiffPermMaterial_S2S * channelS2SapertureCoeff * initE0Stress;

								if (pcWidth < (flowIncreaseDiffPermMaterial_S2S * channelS2SapertureCoeff * initEInfStress))
									pcWidth = flowIncreaseDiffPermMaterial_S2S * channelS2SapertureCoeff * initEInfStress;
								
								pcWidth_max = flowIncreaseDiffPermMaterial_S2S * channelS2SapertureCoeff * initE0Stress;
								pcWidth_min = flowIncreaseDiffPermMaterial_S2S * channelS2SapertureCoeff * initEInfStress;
							}
							else
							{
								if (pcWidth > (channelS2SapertureCoeff * initE0Stress))
									pcWidth = channelS2SapertureCoeff * initE0Stress;

								if (pcWidth < (channelS2SapertureCoeff * initEInfStress))
									pcWidth = channelS2SapertureCoeff * initEInfStress;
								
								pcWidth_max = channelS2SapertureCoeff * initE0Stress;
								pcWidth_min = channelS2SapertureCoeff * initEInfStress;
							}
						}
						else
						{
							if (pcWidth > (channelS2SapertureCoeff * initE0Stress))
								pcWidth = channelS2SapertureCoeff * initE0Stress;

							if (pcWidth < (channelS2SapertureCoeff * initEInfStress))
								pcWidth = channelS2SapertureCoeff * initEInfStress;
							
							pcWidth_max = channelS2SapertureCoeff * initE0Stress;
							pcWidth_min = channelS2SapertureCoeff * initEInfStress;
						}
					}

					if (!skipTransformation)
					{
						if (writeForcesToFile && (corrStress >= writeForcesOverStressValue))
						{
							if (F1 >= 0.0)
							{
								ioforces << "Channel S2S [" << ch_id << "] connecting pores:   pore 1 = " << por_it->get<0>() << " and pore 2 = " << por_it->get<1>() << "\n";
								ioforces << "    ***Hydraulic aperture (final)   = " << pcWidth << " m\n";
								ioforces << "       Hydraulic aperture (MAX)     = " << pcWidth_max << " m\n";
								ioforces << "       Hydraulic aperture (MIN)     = " << pcWidth_min << " m\n";
								ioforces << "       Force F                      = " << F << " N\n";
								ioforces << "       Force F1                     = " << F1 << " N\n";
								ioforces << "       Normal stress                = " << corrStress << " N/m2\n";
								
								//ioforces << "       Coefficient wCoeff           = " << wCoeff << " 1/m\n";
								
								ioforces << "       Coefficient channelS2S       = " << channelS2SapertureCoeff << " -\n";
								ioforces << "       Pore 1 radius                = " << r1 << " -\n";
								ioforces << "       Pore 2 radius                = " << r2 << " -\n\n";
							}
						}
					}


					if (!skipTransformation)
					{
						if (opMode == debugMode )
						{
							if (nameOfDiffPermMaterial != "")
							{
								if (ch_mat[ch_id].first)
									debugFile << "Channel between spheres: " << ch_id << " pore 1 = " << por_it->get<0>() << " pore 2 = "
											<< por_it->get<1>() << " start = " << por_it->get<7>() << " end = " << por_it->get<8>() << "   Diff. permeability in mat.: " << ch_mat[ch_id].second << "\n";
								else
									debugFile << "Channel between spheres: " << ch_id << " pore 1 = " << por_it->get<0>() << " pore 2 = "
											<< por_it->get<1>() << " start = " << por_it->get<7>() << " end = " << por_it->get<8>() << "\n";

								debugFile.flush();
							}
						}
					}


					if (!skipTransformation)
						poreError = _dataExc.setPoreToPoreConnection(gridType,ch_id,por_it->get<0>(),por_it->get<1>(),pcWidth,pcLen,por_it->get<7>(), por_it->get<8>(), true, F1, corrStress);
					else
						poreError = _dataExc.updatePoreToPoreConnection(gridType, ch_id, pcWidth, F1, corrStress);

					//gdzie:
					//    sPoint[3]  - wspolrzedne poczatku kanalu,
					//    ePoint[3]  - wspolrzedne konca kanalu.
					//
					// Nalezy przyjac zalozenie, ze wektor kierunkowy kanalu zorientowany jest:
					//       od  pora (chUPconnect)   : por_it->get<0>(),  co odpowiada sPoint[3]
					//       do  pora (chDOWNconnect) : por_it->get<1>(),  co odpowiada ePoint[3]


					if (opMode == debugMode)
					{
						debugFile << "      S2S transferred to ShaleFlow [" << ch_id << "]:  Length = " << pcLen << " [m],   Width = " << pcWidth << " [m]\n";
						debugFile << "          Length = " << pcLen << " [m],   Width = " << pcWidth << " [m],   Force = " << F << " [N],   Stress = " << stress << " [Pa]\n";
						
						debugFile.flush();
					}


					zanotowane_na_boku_pcLen[ch_id] = pcLen;
					channVolume =+ pcLen * pcWidth;

					if (poreError) { std::cerr << "\nCRITICAL ERROR: Inserting pores connections failed.\n"; stopRunningOnError();};
					/* ****************************************************************************************************************** */
				} 
				else
				{
					/* THIS IS CHANNEL T2T ********************************************************************************************** */
					Real pcWidth = channelT2TapertureCoeff * por_it->get<5>();


					if (nameOfDiffPermMaterial != "")
					{
						if (ch_mat[ch_id].first)
							pcWidth = flowIncreaseDiffPermMaterial_T2T * pcWidth;
					}

					if (opMode == debugMode )
					{
						debugFile << "Channel between triangles: " << ch_id << " pore 1 = " << por_it->get<0>()
								<< " pore2 = " << por_it->get<1>() << " start = " << por_it->get<7>() << " end = " << por_it->get<8>() << "\n";
						
						debugFile.flush();
					}


					if (!skipTransformation)
						poreError = _dataExc.setPoreToPoreConnection(gridType,ch_id,por_it->get<0>(),por_it->get<1>(),pcWidth,por_it->get<6>(),por_it->get<7>(), por_it->get<8>(), false, 0.0, 0.0);
					else
						poreError = _dataExc.updatePoreToPoreConnection(gridType, ch_id, pcWidth, 0.0, 0.0);

					//gdzie:
					//    sPoint[3]  - wspolrzedne poczatku kanalu,
					//    ePoint[3]  - wspolrzedne konca kanalu.
					//
					//    Wektor kierunkowy kanalu zorientowany jest:
					//       od  pora : por_it->get<0>(),  co odpowiada sPoint[3]
					//       do  pora : p or_it->get<1>(),  co odpowiada ePoint[3]

					if (opMode == debugMode)
					{
						debugFile << "DUCT transferred to ShaleFlow [" << ch_id << "]:  Length = " << por_it->get<6>() << " m,   Width = " << pcWidth << " m\n";
						debugFile.flush();
					}
					
					channVolume =+ por_it->get<6>() * pcWidth;

					if (poreError) { std::cerr << "\nCRITICAL ERROR: Inserting pores connections failed.\n"; stopRunningOnError();}
					/* ****************************************************************************************************************** */
				}
			}
			/* ****************************************************************************************************************** */
			/* ****************************************************************************************************************** */
			
			
			
			/* MESSAGES ********************************************************************************************************* */
			{
				if (!skipTransformation && !isQuietMode)
					std::cerr << "INFO: Fluid volume in fluid flow network = " << channVolume << " m3\n";


				if (writeForcesToFile && !skipTransformation)
					ioforces.close();

				if (foundITZ)
				{
					if (!isQuietMode)
						std::cerr << "INFO: Material of different permeability has been found : " << strITZ << ".\n";
				}

				if ( (nameOfDiffPermMaterial != "") && !foundITZ )
				{
					if (!isQuietMode)
						std::cerr << "WARNING: Material of different permeability was defined but has not been found : " << nameOfDiffPermMaterial << ".\n";
				}
			}
			/* ****************************************************************************************************************** */
		}
		/* END OF CHANNELS DEFINITION *************************************************************************************** */
		/* ****************************************************************************************************************** */
			
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Transfering channels data in solveTransportEquations function took", timeMarker_1);
	}
	/* END OF PORES SYSTEM DEFINITION *********************************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	
	
	

	
	
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* CELLS SYSTEM (HEAT TRANSFER) DEFINITIONS ************************************************************************* */
	if (svr_IncludeEnergyEquation)
	{
		/* ****************************************************************************************************************** */
		/* CELLS DEFINITION ************************************************************************************************* */
		// DEFINE number of cells
		if (!skipTransformation)
		{
			_dataExc.simFlowPoresys.porecracksys._spheresysList[gridType].setCellsNo(cellsInSpheres.size());
			
			if (simMode == init)
				_dataExc.simFlowPoresys.porecracksys._spheresysList[activeGrid::newGrid].setCellsNo(cellsInSpheres.size());
		}


		// DEFINE EACH CELL **************************************************************************************************
		int cell_ID = 0;
		Real cBCairTemperature = 0.0;
		Real cBCconvectiveCoeff = 0.0;

		for (std::vector<Face_handle_2D>::iterator cit = cellsInSpheres.begin(); cit != cellsInSpheres.end(); cit++, cell_ID++)
		{
			Face_handle_2D face = *cit;;
			Real newCellVol = mTT.triangle(face).area();
			
			
			if (simMode == init)
			{
				_dataExc.simFlowPoresys.porecracksys._spheresysList[gridType].setCellsInitData(cell_ID, newCellVol, false);
				
				Face_handle_2D face = *cit;
				auto search = facesInSpheres2d.lower_bound(std::pair<Face_handle_2D, Body::id_t>(face, -1));
				Body::id_t sphere_id = search->second;
				std::tuple<Real, Real, Real, Real> properties = cMaterials.find(sphere_id)->second;
				Real cp = std::get<0>(properties);
				Real lambda = std::get<1>(properties);
				Real density = std::get<2>(properties);
				Real expcoeff = std::get<3>(properties);

				_dataExc.simFlowPoresys.porecracksys._spheresysList[gridType].setCellThermalProperties(cell_ID, cp, lambda, density, expcoeff);
			}
			else if (simMode == simul)
			{
				if (!skipTransformation)
				{
					// Uwaga: to jest numer warunku brzegowego liczony od zera, po prostu numerek w tablicy `boundaryConditionsPointsStart`, `boundaryConditionsPointsEnd` itp
					int numer_warunku_brzegowego_liczony_od_zera = -1; // gdy ten por nie ma warunku brzegowego to jest -1
					Real BCvalue = 0;
					int eID = -1;


					circumference_cell_iterator	= circumferenceCells.find(cell_ID);
					boundary_cell_iterator = boundaryCells.find(cell_ID);

					if (boundary_cell_iterator != boundaryCells.end())
						numer_warunku_brzegowego_liczony_od_zera = boundary_cell_iterator->second; // a gdy ma warunek brzegowy, to tutaj siedzi jego numer, liczony od zera.

					eID = numer_warunku_brzegowego_liczony_od_zera;

					// znajdźmy trójkąt od tego pora i jego dane - to jest potrzebne we wszystkich czterech przypadkach
					boost::tie(sBound,eBound,cGravity,vert1,vert2,vert3) = stools.find_cell_data(cellsInSpheres, cell_ID, circumferenceCells);

					poreVertexes.clear();
					poreVertexes.push_back(vert1);
					poreVertexes.push_back(vert2);
					poreVertexes.push_back(vert3);

					//   ↓↓ CZY cell znajduje się na obwodzie próbki?                     AND  ↓↓ CZY cell ma określony warunek brzegowy ?
					if( (circumference_cell_iterator != circumferenceCells.end() /*TAK*/) and (boundary_cell_iterator != boundaryCells.end() /*TAK*/) ) { cell_type = por_lezy_na_brzegu_i_ma_warunek_brzegowy;           };
					if( (circumference_cell_iterator != circumferenceCells.end() /*TAK*/) and (boundary_cell_iterator == boundaryCells.end() /*NIE*/) ) { cell_type = por_lezy_na_brzegu_ale_nie_ma_warunku_brzegowego;   };
					
					// cells, które nie leżą na brzegu próbki nie mogą mieć zadanego warunku brzegowego !!!
					if( (circumference_cell_iterator == circumferenceCells.end() /*NIE*/) and (boundary_cell_iterator != boundaryCells.end() /*TAK*/) ) { cell_type = por_nie_lezy_na_brzegu_i_nie_ma_warunku_brzegowego; };
					if( (circumference_cell_iterator == circumferenceCells.end() /*NIE*/) and (boundary_cell_iterator == boundaryCells.end() /*NIE*/) ) { cell_type = por_nie_lezy_na_brzegu_i_nie_ma_warunku_brzegowego; };
					
					
					/* CHECKING AVAILABLE TYPES OF BOUNDARY CONDITIONS */
					if ( ( BCthermalTypesConverted[boundary_cell_iterator->second] != cell::noBC) &&
						( BCthermalTypesConverted[boundary_cell_iterator->second] != cell::heatfluxBC) &&
						( BCthermalTypesConverted[boundary_cell_iterator->second] != cell::temperatureBC) &&
						( BCthermalTypesConverted[boundary_cell_iterator->second] != cell::free) &&\
						( BCthermalTypesConverted[boundary_cell_iterator->second] != cell::convectiveBC) )
					{
						std::cerr << "\nCRITICAL ERROR: This type of thermal boundary condition is not supported for now\n";
						stopRunningOnError();
					}


					/* CHECKING BOUNDARY CONDITIONS IF ANY */
					switch (cell_type)
					{
						case por_lezy_na_brzegu_i_ma_warunek_brzegowy :
						case por_nie_lezy_na_brzegu_ale_ma_warunek_brzegowy :
							/* CHECKING DEFINITION OF BOUNDARY CONDITIONS */
							if ( ( BCthermalTypesConverted[boundary_cell_iterator->second] == cell::heatfluxBC) || ( BCthermalTypesConverted[boundary_cell_iterator->second] == cell::temperatureBC) )
							{
								BCvalue = BCthermalValue[boundary_cell_iterator->second];
								cBCairTemperature = 0.0;
								cBCconvectiveCoeff = 0.0;
							}
							else if ( BCthermalTypesConverted[boundary_cell_iterator->second] == cell::free)
							{
								BCvalue = 0.0;
								cBCairTemperature = 0.0;
								cBCconvectiveCoeff = 0.0;
							}
							else if ( BCthermalTypesConverted[boundary_cell_iterator->second] != cell::convectiveBC)
							{
								BCvalue = 0.0;
								cBCairTemperature = BCthermalAirTemperature[boundary_cell_iterator->second];
								cBCconvectiveCoeff = BCthermalConvectiveCoeff[boundary_cell_iterator->second];
							}

							break;
						case por_nie_lezy_na_brzegu_i_nie_ma_warunku_brzegowego:
						case por_lezy_na_brzegu_ale_nie_ma_warunku_brzegowego:
							BCvalue = 0.0;
							cBCairTemperature = 0.0;
							cBCconvectiveCoeff = 0.0;
							
							break;
						default :
							/* DON'T CHECK IT */
							break;	
					}


					/* INSERTING BASIC DATA TO CELL DEFINITION */
					switch (cell_type)
					{
						case por_lezy_na_brzegu_i_ma_warunek_brzegowy :

							_dataExc.simFlowPoresys.porecracksys._spheresysList[gridType].setCellsBasicData(cell_ID, newCellVol, true, /*bodyID*/ 0, BCthermalTypesConverted[boundary_cell_iterator->second], BCvalue,
															face, /*cp*/ 0.0, /*dens*/ 0.0, eID, cGravity, /*lambda*/ 0.0, sBound, eBound, poreVertexes);

							_dataExc.simFlowPoresys.porecracksys._spheresysList[gridType].updateCellBC(cell_ID, BCvalue, cBCairTemperature, cBCconvectiveCoeff);
							
							if (opMode == debugMode)
							{
								debugFile << "   Cell [" << cell_ID << "]:   IS ON BOUNDARY AND HAS BC,   Vol = " << newCellVol << " m3,   BC Type = " <<
									BCthermalTypesConverted[boundary_cell_iterator->second] << ",   BC Value = " << BCvalue <<
									" K,   Bound. no. = " << eID << ",   Start coord. = " << sBound <<
									",   End coord. = " << eBound << ",   C. of Grav. coord. = " << cGravity << "\n";

								debugFile.flush();
							}

							break;
						case por_lezy_na_brzegu_ale_nie_ma_warunku_brzegowego :

							_dataExc.simFlowPoresys.porecracksys._spheresysList[gridType].setCellsBasicData(cell_ID, newCellVol, true, /*bodyID*/ 0, cell::noBC, 0.0,
															face, /*cp*/ 0.0, /*dens*/ 0.0, eID, cGravity, /*lambda*/ 0.0, sBound, eBound, poreVertexes);
							
							_dataExc.simFlowPoresys.porecracksys._spheresysList[gridType].updateCellBC(cell_ID, 0.0, 0.0, 0.0);
							
							if (opMode == debugMode)
							{
								debugFile << "   Cell [" << cell_ID << "]:   IS ON BOUNDARY BUT HAS NO BC,   Vol = " << newCellVol << " m3,   Start coord. = " << sBound <<
									",   End coord. = " << eBound << ",   C. of Grav. coord. = " << cGravity << "\n";

								debugFile.flush();
							}

						break;
						case por_nie_lezy_na_brzegu_ale_ma_warunek_brzegowy :

							_dataExc.simFlowPoresys.porecracksys._spheresysList[gridType].setCellsBasicData(cell_ID, newCellVol, false, /*bodyID*/ 0, BCthermalTypesConverted[boundary_cell_iterator->second], BCvalue,
															face, /*cp*/ 0.0, /*dens*/ 0.0, eID, cGravity, /*lambda*/ 0.0, sBound, eBound, poreVertexes);

							_dataExc.simFlowPoresys.porecracksys._spheresysList[gridType].updateCellBC(cell_ID, BCvalue, cBCairTemperature, cBCconvectiveCoeff);
							
							if (opMode == debugMode)
							{
								debugFile << "   Cell [" << cell_ID << "]:   IS NOT ON BOUNDARY BUT HAS BC,   Vol = " << newCellVol << " m3,   BC Type = " <<
									BCthermalTypesConverted[boundary_cell_iterator->second] << ",   BC Value = " << BCvalue <<
									" K,   Bound. no. = " << eID << ",   C. of Grav. coord. = " << cGravity << "\n";

								debugFile.flush();
							}

							break;
						case por_nie_lezy_na_brzegu_i_nie_ma_warunku_brzegowego :

							_dataExc.simFlowPoresys.porecracksys._spheresysList[gridType].setCellsBasicData(cell_ID, newCellVol, false, /*bodyID*/ 0, cell::noBC, 0.0,
															face, /*cp*/ 0.0, /*dens*/ 0.0, eID, cGravity, /*lambda*/ 0.0, sBound, eBound, poreVertexes);
							
							_dataExc.simFlowPoresys.porecracksys._spheresysList[gridType].updateCellBC(cell_ID, 0.0, 0.0, 0.0);
							
							if (opMode == debugMode)
							{
								debugFile << "   Cell [" << cell_ID << "]:   IS NOT ON BOUNDARY AND HAS NO BC,   Vol = " << newCellVol << " m3,   C. of Grav. coord. = " << cGravity << "\n";

								debugFile.flush();
							}

						break;

						default :
							std::cerr << "\nCRITICAL ERROR: I don't know what to do with this pore = " << cell_ID <<"\n";
							exit(1);
					}
				}
				
				
				
				/* ****************************************************************************************************************** */
				/* CELL NEIGHBORS GENERATION **************************************************************************************** */
				if (!skipTransformation)
				{
					std::vector< std::pair<int, cell::cType> >	cellNeighbors = atools.findCellNeighbors( face, mTT, fast_cellsInSpheres2D, fast_pores );
					
					_dataExc.simFlowPoresys.porecracksys._spheresysList[gridType].setCellNeighbors( cell_ID, cellNeighbors );
				}
				/* END OF CELL NEIGHBORS GENERATION ********************************************************************************* */
				/* ****************************************************************************************************************** */
				
				
				
				/* ****************************************************************************************************************** */
				/* INSERTING THERMAL PROPERTIES TO CELL DEFINITION ****************************************************************** */
				if (( (simMode == simul) && !skipTransformation) || (simMode == init))
				{
					Face_handle_2D face = *cit;
					auto search = facesInSpheres2d.lower_bound(std::pair<Face_handle_2D, Body::id_t>(face, -1));
					Body::id_t sphere_id = search->second;
					std::tuple<Real, Real, Real, Real> properties = cMaterials.find(sphere_id)->second;
					Real cp = std::get<0>(properties);
					Real lambda = std::get<1>(properties);
					Real density = std::get<2>(properties);
					Real expcoeff = std::get<3>(properties);

					_dataExc.simFlowPoresys.porecracksys._spheresysList[gridType].setCellThermalProperties(cell_ID, cp, lambda, density, expcoeff);
				}
				/* END OF INSERTING THERMAL PROPERTIES TO CELL DEFINITION *********************************************************** */
				/* ****************************************************************************************************************** */
			}
			/* ****************************************************************************************************************** */
		}
		// *******************************************************************************************************************

		
		
		/* ****************************************************************************************************************** */
		/* CELLS EVOLUTION FROM OLD GRID TO NEW GRID ************************************************************************ */
		if (!skipTransformation)
		{
			if (simMode == simul)
			{
				Real oldVol = 0.0;
				Real newVol = 0.0;
				Real maxVol = -1e20;
				Real minVol = 1e20;
				Real avgVol = 0.0;


				cell_ID = 0;

				for (std::vector< std::map<int,Real> >::iterator newCell_it = newSphId_oldSphId_Vol.begin() ; newCell_it != newSphId_oldSphId_Vol.end() ; newCell_it++, cell_ID++)
				{
					newVol = _dataExc.simFlowPoresys.porecracksys._spheresysList[newGrid].cellsList[cell_ID].cellVolume;
					oldVol = 0.0;

					avgVol += newVol;
					
					if (maxVol < newVol) maxVol = newVol;
					if (minVol > newVol) minVol = newVol;

					for ( std::map<int,Real>::iterator oldCell_it = newCell_it->begin(); oldCell_it != newCell_it->end(); oldCell_it++)
					{
						_dataExc.simFlowPoresys.porecracksys._spheresysList[newGrid].setPrevCellsToCell(cell_ID, oldCell_it->first, oldCell_it->second);
						oldVol += oldCell_it->second;
					}


					if (opMode == debugMode)
					{
						if (oldVol > 0.0)
						{
							if (newVol / oldVol != 1.0)
								debugFile << "Cell [" << cell_ID << "]: factor of changed volume (new/old) = " << newVol/oldVol << " [-]\n";
						}
						else
							debugFile << "Cell [" << cell_ID << "]: factor of changed volume (new/old) = infinity [-]\n";
					}
				}

				if (opMode == debugMode)
					debugFile << "\n";

				avgVol = avgVol / newSphId_oldSphId_Vol.size();

				if (!isQuietMode)
				{
					std::cerr << "INFO: Average cell volume = " << avgVol << " m3\n";
					std::cerr << "      Minimum cell volume = " << minVol << " m3\n";
					std::cerr << "      Maximum cell volume = " << maxVol << " m3\n";
					std::cerr << "      ILL cell ratio      = " << minVol/avgVol << " -\n\n";
				}

				/* VOLUMETRIC TEST : Comparison of total pores volume in OLD and NEW GRID */
				if (opMode == debugMode)
				{
					Real oldCellsVolume = 0.0;
					Real newCellsVolumeMK = 0.0;

					for (int i = 0; i < (int)_dataExc.simFlowPoresys.porecracksys._spheresysList[oldGrid].cellsList.size(); i++)
						oldCellsVolume += _dataExc.simFlowPoresys.porecracksys._spheresysList[oldGrid].cellsList[i].cellVolume;

					for (int i = 0; i < (int)_dataExc.simFlowPoresys.porecracksys._spheresysList[newGrid].cellsList.size(); i++)
						newCellsVolumeMK += _dataExc.simFlowPoresys.porecracksys._spheresysList[newGrid].cellsList[i].cellVolume;

					debugFile << "Total grid volume change = " << newCellsVolumeMK/oldCellsVolume << "[-].\n";
				}

				if (opMode == debugMode) debugFile.flush();
			}
		}
		/* END OF PORES EVOLUTION CHECK ************************************************************************************* */
		/* ****************************************************************************************************************** */
		
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Transfering cells data in solveTransportEquations function took", timeMarker_1);
	}
	/* END OF CELLS SYSTEM (HEAT TRANSFER) DEFINITIONS ****************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	
	



	
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* RUTIME PROCEDURES ************************************************************************************************ */
	{
		/* *********************************************************************** */
		/* INITIALIZE SIMULATION ************************************************* */
		if (simMode == init)
		{
			bool cellError = false;
			
			/* *********************************************************************** */
			/* INITIATING SIMULATION (time step t=0) ********************************* */
			poreError = _dataExc.initSimulation(initialPressure, initialFluidTemperature, initialPoreFillRate);

			if (poreError) { std::cerr << "\nCRITICAL ERROR: Simulation initialization failed (pore system).\n"; stopRunningOnError(); }
			
			if (svr_IncludeEnergyEquation)
			{
				cellError = _dataExc.simFlowPoresys.initCellSystem(initialSphereTemperature);
				
				if (cellError) { std::cerr << "\nCRITICAL ERROR: Simulation initialization failed (cell system).\n"; stopRunningOnError(); }
			}

			if (!isQuietMode)
				std::cerr << "INFO: Simulation has been initialized.\n";

			/* END OF INITIATING SIMULATION (time step t=0) ************************** */
			/* *********************************************************************** */
		}
		
		


		/* *********************************************************************** */
		/* RUN SIMULATION ******************************************************** */
		/* *********************************************************************** */
		if (simMode == simul)
		{
			Real	specimenMaxSize = 0.0;
			
			
			/* CHECK SPECIMEN SIZE *************************************************** */
			if ( fabs(BB_x_max - BB_x_min) >= fabs(BB_y_max - BB_y_min) )
				specimenMaxSize = fabs(BB_x_max - BB_x_min);
			else
				specimenMaxSize = fabs(BB_y_max - BB_y_min);
			/* *********************************************************************** */
			
			
			if (isPerformanceProfilerON)
				timeMarker_1 = perfomanceProfiler("Preparing data to run CFD in solveTransportEquations function took", timeMarker_1);
			
			
			
			/* *********************************************************************** */
			/* RUNNING SIMULATION (time step n+1) ************************************ */
			errCode = _dataExc.runSimulation(scene->dt, dT_CFD, skipTransformation, specimenMaxSize);

			if (errCode.first) { std::cerr << "\nCRITICAL ERROR: Simulation failed.\n"; stopRunningOnError(); }

			simulTime += scene->dt;
			/* *********************************************************************** */
			
			
			
			if (isPerformanceProfilerON)
				timeMarker_1 = perfomanceProfiler("Running CFD solvers in solveTransportEquations function took", timeMarker_1);
		}
		/* END OF RUNNING SIMULATION (time step n+1) ***************************** */
		/* *********************************************************************** */

		
		/* *********************************************************************** */
		/* TIME STEP ADAPTING **************************************************** */
		if (simMode == simul)
		{
			/* MAX TIME STEP info */
			enum dtChange { dueToCFD, dueToDEM, UNKNOWN };
			int dtChangeRes = UNKNOWN;


			dT_CFD = _dataExc.getMAXtimestep(oldGrid);
			currTimeStep = scene->dt;

			if ( (timeStepNo > 2) || (currTimeStep > dT_CFD) || (dT_CFD > svr_MaxDEMtimestep) )
			{
				if (currTimeStep < dT_CFD)
				{
					if (dT_CFD > svr_MaxDEMtimestep)
					{
						currTimeStep = svr_MaxDEMtimestep;
						dtChangeRes = dueToDEM;
					}
					else
					{
						currTimeStep = dT_CFD;
						dtChangeRes = dueToCFD;
					}
				}
				else
				{
					currTimeStep = dT_CFD;
					dtChangeRes = dueToCFD;
				}

				timeStepNo = 0;
			}
			else
			{
				dtChangeRes = UNKNOWN;

				if (prevTimeStep > 0.0)
					currTimeStep = prevTimeStep;
				else
					currTimeStep = dT_CFD;

				timeStepNo += 1;
			}


			if ( (currTimeStep == 0.0) || (currTimeStep > 0.01) )
			{
				currTimeStep = svr_MaxDEMtimestep;
				dtChangeRes = UNKNOWN;
			}

			scene->dt = currTimeStep;
			prevTimeStep = currTimeStep;

			if (dtChangeRes == dueToCFD)
			{
				if (!isQuietMode)
					std::cerr << "INFO: Time step of  " << currTimeStep << " [s]  is applied for next iteration, due to CFD.\n";
			}
			else if (dtChangeRes == dueToDEM)
			{
				if (!isQuietMode)
					std::cerr << "INFO: Time step of  " << currTimeStep << " [s]  is applied for next iteration, due to DEM (CFD dt = " << dT_CFD << " s).\n";
			}
			else if (dtChangeRes == UNKNOWN)
			{
				if (!isQuietMode)
					std::cerr << "INFO: Time step of  " << currTimeStep << " [s]  is applied for next iteration, equal to previous time step (CFD dt = " << dT_CFD << " s).\n";
			}
		}
		/* END OF TIME STEP ADJUSTMENT ******************************************* */
		/* *********************************************************************** */


		/* *********************************************************************** */
		/* TEST OF SOLUTION RESULTS IN PORE SYSTEM ******************************* */
		if ( (simMode == simul) && (opMode == debugMode) )
		{
			pore currPore;

			debugFile << "\nSIMULATION RESULTS TESTS :\n\n";
			debugFile.flush();

			for (int i = 0; i < _dataExc.getPoresNoInPoreSys(oldGrid); i++)
			{
				/* TEST : PERCENT (VOLUMETRIC) OF PORE FILLING WATER */
				debugFile << "PORE FILL TEST: Liquid phase in pore no. " << i << " is  " << _dataExc.getPoreLiqPhase_next(oldGrid, i) * 100  << "%.\n";
				debugFile << "PORE FILL TEST: Gas phase in pore no.    " << i << " is  " << (1.0 - _dataExc.getPoreLiqPhase_next(oldGrid, i)) * 100  << "%.\n";
			}
			debugFile.flush();

			/* TEST : NON-ZERO PORE PRESSURE */
			for (int i = 0; i < _dataExc.getPoresNoInPoreSys(oldGrid); i++)
				if (_dataExc.getPoreAvgPressure_next(oldGrid,i) != initialPressure)
					debugFile << "PRESSURE TEST: Pressure P[" << i << "] = " <<  _dataExc.getPoreAvgPressure_next(oldGrid,i) << " Pa.\n";
			
			debugFile.flush();

			/* TEST : BOUNDARY CONDITION PRESSURE */
			for (int i = 0; i < _dataExc.getPoresNoInPoreSys(oldGrid); i++)
			{
				currPore = _dataExc.getPoreAccess(oldGrid, i);
				if (currPore.pBCtype == pore::pressureBC)
					debugFile << "PRESSURE BC TEST: Pressure P[" << i << "] = " <<  currPore.pPressure_next << " Pa,   BC pressure P[" << i << "] = " << currPore.pBCvalue << " Pa.\n";
			}
			
			
			if (svr_IncludeEnergyEquation)
			{
				/* TEST : TEMPERATURE IN PORES */
				for (int i = 0; i < (int)_dataExc.getPoresNoInPoreSys(oldGrid); i++)
				{
					currPore = _dataExc.getPoreAccess(oldGrid, i);
					
					debugFile << "TEMPERATURE IN PORE TEST: Temperature T[" << i << "] = " <<  currPore.temperature_next << " K,   Energy E[" << i << "] = " << currPore.next_Energy << " J/kg.\n";
				}
				
				cell currCell;
				
				/* TEST : TEMPERATURE IN CELLS */
				for (int i = 0; i < (int)_dataExc.simFlowPoresys.porecracksys._spheresysList[oldGrid].cellsList.size(); i++)
				{
					currCell = _dataExc.simFlowPoresys.porecracksys._spheresysList[oldGrid].cellsList[i];
					
					debugFile << "TEMPERATURE IN CELL TEST: Temperature T[" << i << "] = " <<  currCell.next_Temperature << " K,   Energy E[" << i << "] = " << currCell.next_Energy << " J/kg.\n";
				}
				
			}
			
			

			debugFile << "\nEND OF SIMULATION RESULTS TESTS.\n\n";
			
			
			
			if (opMode == debugMode) debugFile.flush();
		}
		/* *********************************************************************** */
	}
	/* END OF RUTIME PROCEDURES ***************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	
	

	


	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* TRANSFER OF FLUID FLOW RESULTS TO DEM **************************************************************************** */
	/* THE RESULTS AT TIME STEP n+1 ARE NOW IN OLD GRID ("next" suffix). NEW GRID OBJECT IS READY FOR NEXT TIME STEP CALCULATIONS */
	std::vector<Real> ret_pore_pressure;
	std::vector<Real> ret_vol_DEBUG;
	std::vector<boost::tuple<Body::id_t /* id1 */,Body::id_t/* id2 */,Real /* pressure*pcLen */, int /*nr kanału*/> > ret_channelPressure_all;
	std::vector<boost::tuple<Real,Vector3r,bool,int,int,Real> > naprezenie_styczne_w_kanalach(_dataExc.getConnectionsNoInPoresys(oldGrid));
		
	{
		/* ****************************************************************************************************************** */
		/* TRANSFER OF PRESSURES IN PORES *********************************************************************************** */
		Real maxPress = -1e20;
		Real minPress = 1e20;
		Real maxFractQ = 0.0;
		Real minFractQ = 1.0;
		Real fractQ = 0.0;

		ret_vol_DEBUG.resize( por.size() );
		ret_pore_pressure.resize( por.size() );
		
		porePressureTrans.clear();
		liquidFractionTrans.clear();
		velocityVectors.clear();
		gasVelVectors.clear();
		liquidVelVectors.clear();
		gasReynoldsNo.clear();
		liquidReynoldsNo.clear();
		capillaryPresure.clear();
		gasDensity.clear();
		liquidDensity.clear();


		for ( int pore_id = 0 ; pore_id < (int)ret_pore_pressure.size() ; pore_id++ )
		{
			ret_pore_pressure[pore_id]	= _dataExc.getPoreAvgPressure_next(oldGrid,pore_id);
			ret_vol_DEBUG[pore_id]		= _dataExc.getPoreVolume(oldGrid,pore_id);
			fractQ						= _dataExc.getPoreLiqPhase_next(oldGrid,pore_id);

			porePressureTrans.push_back(ret_pore_pressure[pore_id]);
			liquidFractionTrans.push_back(_dataExc.getPoreLiqPhase_next(oldGrid,pore_id));

			gasVelVectors.push_back( _dataExc.getGasVelVector(oldGrid,pore_id) );
			liquidVelVectors.push_back( _dataExc.getLiquidVelVector(oldGrid,pore_id) );
			velocityVectors.push_back( _dataExc.getVelocityVector(oldGrid,pore_id) );
			gasReynoldsNo.push_back( _dataExc.getGasRe(oldGrid,pore_id) );
			liquidReynoldsNo.push_back( _dataExc.getLiquidRe(oldGrid,pore_id) );
			capillaryPresure.push_back( _dataExc.getCapillaryPressure_next(oldGrid,pore_id) );
			gasDensity.push_back( _dataExc.getGasDensityInPore(oldGrid,pore_id) );
			liquidDensity.push_back( _dataExc.getLiquidDensityInPore(oldGrid,pore_id) );
			

			maxPress = std::max(maxPress, ret_pore_pressure[pore_id]);
			minPress = std::min(minPress, ret_pore_pressure[pore_id]);
			maxFractQ = std::max(maxFractQ, fractQ);
			minFractQ = std::min(minFractQ, fractQ);
		}

		if (!isQuietMode)
		{
			std::cerr << "\nINFO: Max pressure    = " << maxPress << " [Pa],   Min pressure    = " << minPress << " [Pa]\n";
			std::cerr <<   "      Max liq. fract. = " << maxFractQ << " [-],   Min liq. fract. = " << minFractQ << " [-]\n";
		}
		else
			std::cerr << "\nINFO for iteration " << iterationNo << " : Max pressure    = " << maxPress << " [Pa],   Min pressure    = " << minPress << " [Pa]\n\n";

		if (isFreeBC)
		{
			if (!isQuietMode)
				std::cerr <<   "      Max freeBC flux = " << _dataExc.getMaxFreeBCflux() << " [m3/s]\n";
		}

		if (svr_IncludeCapillaryPressure)
		{
			if (!isQuietMode)
				std::cerr <<   "      Max capil.press.= " << _dataExc.getMaxCapillaryPressure() << " [Pa]\n\n";
		}
		else
		{
			if (!isQuietMode)
				std::cerr << "\n";
		}
		
		
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Transferring computation results of pressure in pores in solveTransportEquations function took", timeMarker_1);
		/* END OF TRANSFER OF PRESSURES IN PORES **************************************************************************** */
		/* ****************************************************************************************************************** */

		
		/* ****************************************************************************************************************** */
		/* TRANSFER OF PRESSURES IN DUCTS (pore connections) **************************************************************** */
		/* WARNING: Only for connections located between 2 spheres being in contact */
		ret_channelPressure_all.clear();

		for ( int conect_id = 0 ; conect_id < _dataExc.getConnectionsNoInPoresys(oldGrid) ; conect_id++ )
		{
			if ( ch_con[conect_id].get<4>() == false )
			{
				// to jest połączenie między kulkami
				Real pressure = _dataExc.getConnectionAvgPressure_next(oldGrid, conect_id);

				if (thicknessSynchronized)
					ret_channelPressure_all.push_back(boost::make_tuple(
						  ch_con[conect_id].get<2>()     // kulka 1
						, ch_con[conect_id].get<3>()     // kulka 2
						, pressure // ciśnienie)
						, conect_id
					));
				else
					ret_channelPressure_all.push_back(boost::make_tuple(
						  ch_con[conect_id].get<2>()     // kulka 1
						, ch_con[conect_id].get<3>()     // kulka 2
						, pressure * zanotowane_na_boku_pcLen[conect_id] // ciśnienie * pcLen
						, conect_id
					));

				if ( (simMode == simul) && (opMode == debugMode) )
					debugFile << "Pressure in channel S2S [" << conect_id << "] transferred from CFD to DEM P = " <<
						pressure << " Pa,   and channel length = " << zanotowane_na_boku_pcLen[conect_id] << " m\n";
			}
		}
		
		if ( (simMode == simul) && (opMode == debugMode) )
			debugFile.flush();
		
		
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Transferring computation results of pressure in channels in solveTransportEquations function took", timeMarker_1);
		/* END OF TRANSFER OF PRESSURES IN DUCTS (pore connections) ********************************************************* */
		/* ****************************************************************************************************************** */


		/* ****************************************************************************************************************** */
		/* TRANSFER OF SHEAR STRESS IN DUCTS (pore connections) ************************************************************* */
		if (applyShearStress)
		{
			for ( int conect_id = 0 ; conect_id < _dataExc.getConnectionsNoInPoresys(oldGrid) ; conect_id++ )
			{
				Real       cisnienie_w_kanale     = _dataExc.getAvgShearStress_next(oldGrid, conect_id);
				Vector3r   wektor_kanalu          = ch_con[conect_id].get<8>() - ch_con[conect_id].get<7>();
				bool       miedzy_trojkatami      = ch_con[conect_id].get<4>();
				int        nr_trojkata_startowego = ch_con[conect_id].get<0>();
				int        nr_trojkata_koncowego  = ch_con[conect_id].get<1>();
				Real ulamek_kanalu_lezacy_w_startowym_trojkacie=-1;
				Real przeciecie_x=-1;
				Real przeciecie_y=-1;


				if (miedzy_trojkatami)
				{
					// OK, tutaj muszę to obliczyć. Mam początek i koniec kanału:
					const Vector3r& poczatek_kanalu = ch_con[conect_id].get<7>();
					const Vector3r& koniec___kanalu = ch_con[conect_id].get<8>();
					// mam długość kanału
					Real  dlugosc = wektor_kanalu.norm();
					Point_2D v1(-1000,-1000),v2(-1000,-1000);
					boost::tie(v1,v2) = stools.znajdz_dwa_wspolne_wierzcholki(*(por[nr_trojkata_startowego].begin()),*(por[nr_trojkata_koncowego].begin()));
					int przecinaja_sie=-1;


					przecinaja_sie = stools.get_line_intersection(
						 v1             .x(),v1             .y(),v2             .x(),v2             .y()
						,poczatek_kanalu.x(),poczatek_kanalu.y(),koniec___kanalu.x(),koniec___kanalu.y(),przeciecie_x,przeciecie_y);

					if (przecinaja_sie != 1 )
					{
						//std::cerr << "Ajajajaj, kanał nie przecina się z bokiem łączącym dwa trójkąty. A przecież on przechodzi między tymi trójkątami!!!\n";
						//std::cerr << "Nr. kanału: " << conect_id << "\n";
						//std::cerr << "Nr. trójkąta startowego czyli pora :" << nr_trojkata_startowego << "\n";
						//std::cerr << "Nr. trójkąta koncowego  czyli pora :" << nr_trojkata_koncowego  << "\n";
						//std::cerr << "Zakładam że pół kanału jest w jednym trójkącie, a pół w drugim, ale co tu się do cholery dzieje???\n\n";
						ulamek_kanalu_lezacy_w_startowym_trojkacie = 0.5;
					}
					else
					{
						Vector3r punkt_przeciecia( przeciecie_x , przeciecie_y , 0 );
						Vector3r do_punktu_przeciecia = punkt_przeciecia - poczatek_kanalu;
						ulamek_kanalu_lezacy_w_startowym_trojkacie = do_punktu_przeciecia.norm() / dlugosc;
					}
				}

				naprezenie_styczne_w_kanalach[conect_id] = boost::make_tuple(
					  cisnienie_w_kanale 
					, wektor_kanalu
					, miedzy_trojkatami
					, nr_trojkata_startowego
					, nr_trojkata_koncowego
					, ulamek_kanalu_lezacy_w_startowym_trojkacie  );   // minus oznacza przeciwny kierunek w kanale niż powyżej przyjęta orientacja.
			}
		}
		
		
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Transferring computation results of shear stress in solveTransportEquations function took", timeMarker_1);
		/* END OF TRANSFER OF SHEAR STRESS IN DUCTS (pore connections) ****************************************************** */
		/* ****************************************************************************************************************** */
	}
	/* END OF TRANSFER OF FLUID FLOW RESULTS TO DEM ********************************************************************* */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	
	
	
	
	
	
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* TRANSFER OF HEAT TRANSFER RESULTS TO DEM ************************************************************************* */
	std::multimap<Body::id_t, int>	body_to_cellno;
	std::map<Face_handle_2D, int>	face_handle_to_cellno;
	std::map<Body::id_t, Real>		avgTemperatureInBodies;
	int								maxBodyNo = 0;
	Real							maxTemperature = -1e20;
	Real							minTemperature = 1e20;
	std::vector<Vector3r>			effVelocityVectors;
	
	
	body_to_cellno.clear();
	face_handle_to_cellno.clear();
	avgTemperatureInBodies.clear();
	effVelocityVectors.clear();
	
	if (svr_IncludeEnergyEquation)
	{
		if (applyRadiusExpansion)
		{
			int cellID = 0;

			for (std::vector<Face_handle_2D>::iterator it = cellsInSpheres.begin(); it != cellsInSpheres.end(); it++, cellID++)
				face_handle_to_cellno.insert( std::pair<Face_handle_2D, int>(*it, cellID) );

			for (std::set<std::pair<Face_handle_2D, Body::id_t> >::iterator it = facesInSpheres2d.begin(); it != facesInSpheres2d.end(); it++)
			{
				Face_handle_2D	face = it->first;
				Body::id_t		body = it->second;
				int				cellno = face_handle_to_cellno.find(face)->second;

				body_to_cellno.insert( std::pair<Body::id_t, int>(body, cellno) );

				if (body > maxBodyNo) maxBodyNo = body;
			}

			for (int i = 0; i < maxBodyNo; i++)
			{
				std::pair< std::multimap<Body::id_t, int>::iterator, std::multimap<Body::id_t, int>::iterator >	cellsRange = body_to_cellno.equal_range(i);
				Real																							avgTemperature = 0.0;
				Body::id_t																						body = i;
				Real																							sumVolume = 0.0;

				for (std::multimap<Body::id_t, int>::iterator it = cellsRange.first; it != cellsRange.second; it++)
				{
					int			cellNo = it->second;
					Real		dT = _dataExc.simFlowPoresys.porecracksys._spheresysList[oldGrid].cellsList[cellNo].next_Temperature -
										_dataExc.simFlowPoresys.porecracksys._spheresysList[oldGrid].cellsList[cellNo].prev_Temperature;
					Real		cellVol = _dataExc.simFlowPoresys.porecracksys._spheresysList[oldGrid].cellsList[cellNo].cellVolume;


					sumVolume += cellVol;
					avgTemperature += dT * cellVol;
				}

				avgTemperature = avgTemperature / sumVolume;

				avgTemperatureInBodies.insert( std::pair<Body::id_t, Real>(body, avgTemperature) );
			}
		}
		
		
		for (int i = 0; i < (int)_dataExc.simFlowPoresys.porecracksys._spheresysList[oldGrid].cellsList.size(); i++)
		{
			Real	temp = 0.0;
			
			
			temp = _dataExc.simFlowPoresys.porecracksys._spheresysList[oldGrid].cellsList[i].next_Temperature;
			
			if (temp > maxTemperature) maxTemperature = temp;
			if (temp < minTemperature) minTemperature = temp;
		}
		
		for (int i = 0; i < (int)pores.size(); i++)
		{
			Real	temp = 0.0;
			
			
			temp = _dataExc.getPoreTemperature(oldGrid, i);
			
			if (temp > maxTemperature) maxTemperature = temp;
			if (temp < minTemperature) minTemperature = temp;
			
			effVelocityVectors.push_back( _dataExc.getEffectiveVelocityVector(oldGrid, i) );
		}
		
		if (!isQuietMode)
			std::cerr << "INFO: Max temperature = " << maxTemperature << " [K],   Min temperature = " << minTemperature << " [K]\n\n";
		else
			std::cerr << "INFO for iteration " << iterationNo << " : Max temperature = " << maxTemperature << ",   Min temperature = " << minTemperature << " [K]\n\n";
		
		
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Transferring computation results of temperature in pores and cells in solveTransportEquations function took", timeMarker_1);
	}
	/* END OF TRANSFER OF HEAT TRANSFER RESULTS TO DEM ****************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	/* ****************************************************************************************************************** */
	
	
	
	
	
	
	
	/* *********************************************************** */
	/* WRITE RESULTS TO VTU FILE ********************************* */
	if (writeResultsToVTUfile)
	{
		bool writeFile = _dataExc.getWriteResultsToVTUfile();
		
		if (writeFile)
		{
			char intStr[30] = "";
			char str[512] = "";
			
			sprintf(intStr, "%d", _dataExc.getIncNumber());
			strcat(str, writeVTUfilePath.c_str());
			strcat(str, "VPN_paraview_results-");
			strcat(str, intStr);
			strcat(str, ".vtu");
			
			writeResultsVTU.fileNameVTU = std::string(str);
			writeResultsVTU.initPressure = initialPressure;
			writeResultsVTU.initLiquidFraction = initialPoreFillRate;
			writeResultsVTU.includeEnegyEquation = svr_IncludeEnergyEquation;
			
			
			poreTemperature.clear();
			poreEnergy.clear();
			cellTemperature.clear();
			cellEnergy.clear();
			
			// PREPARE HEAT TRANSFER DATA
			if (svr_IncludeEnergyEquation)
			{
				for (int i = 0; i < (int)pores.size(); i++)
				{
					poreTemperature.push_back(_dataExc.getPoreTemperature(oldGrid, i));
					poreEnergy.push_back(_dataExc.getPoreEnergy(oldGrid, i));
				}

				for (int i = 0; i < (int)cellsInSpheres.size(); i++)
				{
					cellTemperature.push_back(_dataExc.getCellTemperature(oldGrid, i));
					cellEnergy.push_back(_dataExc.getCellEnergy(oldGrid, i));
				}
			}

			writeResultsVTU.writeResultsToVTUfile(facesInsideSpheres2d, pores, porePressureTrans, liquidFractionTrans, gasVelVectors,
													liquidVelVectors, velocityVectors, sphereMat, gasReynoldsNo, liquidReynoldsNo,
													poreTemperature, poreEnergy, cellTemperature, cellEnergy, effVelocityVectors, capillaryPresure,
													gasDensity, liquidDensity, cellsInSpheres);
			
			if (isPerformanceProfilerON)
				timeMarker_1 = perfomanceProfiler("Writing results to VTU file in solveTransportEquations function took", timeMarker_1);
		}
	}
	/* END OF WRITE RESULTS TO VTU FILE ************************** */
	/* *********************************************************** */
	/* *********************************************************** */
	
	

	
	/* *********************************************************** */
	/* RUNTIME PERFORMANCE CHECK ********************************* */
	if ( (simMode == simul) && (opMode == runMode) )
	{
		currTime = (long int)clock();
		prevDemTime = currTime;
		runShaleTime = currTime - prevShaleTime;

		if (!isQuietMode)
			std::cerr << "INFO: Performance rate:" << float(runDemTime)/float(runShaleTime) << " [DEM runtime / ShaleFlow runtime]\n";
	}
	/* END OF RUNTIME PERFORMANCE CHECK ************************** */
	/* *********************************************************** */
	
	
	if (opMode == debugMode)
	{
		if (debugFile.is_open())
			debugFile.flush();
	}

	if (!isQuietMode)
	{
		std::cerr << "\nEND OF ITERATION no. = " << iterationNo << ";   Simulation time = " << errCode.second*1000 << " ms\n";
		std::cerr << "--------------------------------------------------------------\n";
	}
	
	
	
	/* *********************************************************************** */
	/* ITERATION NUMBER ***************************************************** */
	if (simMode == simul)
		iterationNo += 1;
	/* END OF ITERATION NUMBER ********************************************** */
	/* *********************************************************************** */

	
	if (isPerformanceProfilerON)
		timeMarker_1 = perfomanceProfiler("Reaching the return point in solveTransportEquations function took", timeMarker_1);
	
	return boost::make_tuple(ret_pore_pressure,ret_vol_DEBUG , ret_channelPressure_all , naprezenie_styczne_w_kanalach, avgTemperatureInBodies);
}


std::map<int, int> VPNengine::findPoresAlongLine_alpha(Alpha_shape_2& TT, std::vector<std::set<Face_handle_2D> >& pors)
{
	std::map<int, int> ret; ret.clear();

	
	if(boundaryConditionsPointsStart.size() != boundaryConditionsPointsEnd.size()) {
		std::cerr << "Error: boundaryConditionsPointsStart.size() != boundaryConditionsPointsEnd.size()\n";
		exit(1);
	}
	if(boundaryConditionsPointsStart.size() != boundaryConditionsTypes.size()) {
		std::cerr << "Error: boundaryConditionsPointsStart.size() != boundaryConditionsTypes.size()\n";
		std::cerr << "Error: you must select one of following boundary conditions:  noBC, pressureBC, fluxBC, periodicBC, free;  for each start-end point for each line.\n";
		exit(1);
	}
	if(boundaryConditionsPointsStart.size() != boundaryConditionsStartValue.size()) {
		std::cerr << "Error: boundaryConditionsPointsStart.size() != boundaryConditionsStartValue.size()\n";
		exit(1);
	}
	if(boundaryConditionsPointsStart.size() != boundaryConditionsEndValue.size()) {
		std::cerr << "Error: boundaryConditionsPointsStart.size() != boundaryConditionsEndValue.size()\n";
		std::cerr << "You must put same values as in boundaryConditionsStartValue if you want constant BC\n";
		exit(1);
	}
	if(boundaryConditionsPointsStart.size() != boundaryConditionsIncPerIteration.size()) {
		std::cerr << "Error: boundaryConditionsPointsStart.size() != boundaryConditionsIncPerIteration.size()\n";
		std::cerr << "You must put zeros there if you want constant BC\n";
		exit(1);
	}
	if(boundaryConditionsPointsStart.size() != boundaryConditionsIncPerSecond.size()) {
		std::cerr << "Error: boundaryConditionsPointsStart.size() != boundaryConditionsIncPerSecond.size()\n";
		std::cerr << "You must put zeros there if you want constant BC\n";
		exit(1);
	}
	
	
	boundaryConditionsTypesConverted.resize(boundaryConditionsPointsStart.size());
	
	
	for (int i = 0 ; i < (int)boundaryConditionsPointsStart.size() ; i++)
	{
		std::set<int/* *numery porów */> tmp = findPoresAlongLineForOnePoint_alpha(TT,pors,boundaryConditionsPointsStart[i],boundaryConditionsPointsEnd[i]);
		
		for(std::set<int>::iterator it/* numer pora na warunku brzegowym */ = tmp.begin() ; it != tmp.end() ; it++ )
		{
			pore::pType ptmp;
			
			if(boundaryConditionsTypes[i] == "noBC"       ) { ptmp = pore::noBC      ; } else
			if(boundaryConditionsTypes[i] == "pressureBC" ) { ptmp = pore::pressureBC; } else
			if(boundaryConditionsTypes[i] == "fluxBC"     ) { ptmp = pore::fluxBC    ; } else
			if(boundaryConditionsTypes[i] == "periodicBC" ) { ptmp = pore::periodicBC; } else
			if(boundaryConditionsTypes[i] == "free"       ) { ptmp = pore::free      ; } else
			{
				std::cerr << "ERROR: only boundary conditions:  noBC, pressureBC, fluxBC, periodicBC, free; are supported\n";
				std::cerr << "       problem is with boundaryConditionsTypes[" <<i << "] == "<< boundaryConditionsTypes[i] <<"\n";
				exit(1);
			}
			
			boundaryConditionsTypesConverted[i] = ptmp;
			ret[*it /* numer pora */]=i /* numer warunku brzegowego */;
		}
	}
	
	return ret;
}



std::map<int, int> VPNengine::thermal_findPoresAlongLine_alpha(Alpha_shape_2& TT, std::vector<std::set<Face_handle_2D> >& pors)
{
	std::map<int, int> ret; ret.clear();

	
	if(BCthermalPointsStart.size() != BCthermalPointsEnd.size()) {
		std::cerr << "Error: BCthermalPointsStart.size() != BCthermalPointsEnd.size()\n";
		exit(1);
	}
	if(BCthermalPointsStart.size() != BCthermalTypes.size()) {
		std::cerr << "Error: BCthermalPointsStart.size() != BCthermalTypes.size()\n";
		std::cerr << "Error: you must select one of following boundary conditions:  nothermalBC, temperatureBC, heatFlux, thermalfree, convectiveBC;  for each start-end point for each line.\n";
		exit(1);
	}
	if(boundaryConditionsPointsStart.size() != boundaryConditionsStartValue.size()) {
		std::cerr << "Error: boundaryConditionsPointsStart.size() != boundaryConditionsStartValue.size()\n";
		exit(1);
	}
	if(BCthermalPointsStart.size() != BCthermalValue.size()) {
		std::cerr << "Error: BCthermalPointsStart.size() != BCthermalValue.size()\n";
		std::cerr << "You must put same values as in BCthermalValue if you want constant BC\n";
		exit(1);
	}

	
	
	thermal_boundaryConditionsTypesConverted.resize(BCthermalPointsStart.size());
	
	
	for (int i = 0 ; i < (int)BCthermalPointsStart.size() ; i++)
	{
		std::set<int/* *numery porów */> tmp = thermal_findPoresAlongLineForOnePoint_alpha(TT,pors,BCthermalPointsStart[i],BCthermalPointsEnd[i]);
		
		for(std::set<int>::iterator it/* numer pora na warunku brzegowym */ = tmp.begin() ; it != tmp.end() ; it++ )
		{
			pore::thermalBCtype ptmp;
			
			if(BCthermalTypes[i] == "nothermalBC"	) { ptmp = pore::thermalBCtype::nothermalBC;	} else
			if(BCthermalTypes[i] == "temperatureBC") { ptmp = pore::thermalBCtype::temperatureBC;	} else
			if(BCthermalTypes[i] == "heatFlux"     ) { ptmp = pore::thermalBCtype::heatFlux;		} else
			if(BCthermalTypes[i] == "thermalfree"	) { ptmp = pore::thermalBCtype::thermalfree;	} else
			if(BCthermalTypes[i] == "convectiveBC"	) { ptmp = pore::thermalBCtype::convectiveBC;	} else
			{
				std::cerr << "ERROR: only boundary conditions:  nothermalBC, temperatureBC, heatFlux, thermalfree, convectiveBC; are supported\n";
				std::cerr << "       problem is with BCthermalTypes[" <<i << "] == "<< BCthermalTypes[i] <<"\n";
				exit(1);
			}
			
			thermal_boundaryConditionsTypesConverted[i] = ptmp;
			ret[*it /* numer pora */]=i /* numer warunku brzegowego */;
		}
	}
	
	return ret;
}




std::map<int, int> VPNengine::findCellsAlongLine_alpha(Alpha_shape_2& TT, std::map<Face_handle_2D, int>& sCells)
{
	std::map<int, int> ret; ret.clear();

	
	if(BCthermalPointsStart.size() != BCthermalPointsEnd.size()) {
		std::cerr << "Error: BCthermalPointsStart.size() != BCthermalPointsEnd.size()\n";
		exit(1);
	}
	if(BCthermalPointsStart.size() != BCthermalTypes.size()) {
		std::cerr << "Error: BCthermalPointsStart.size() != BCthermalTypes.size()\n";
		std::cerr << "Error: you must select one of following boundary conditions:  noBC, temperatureBC, heatfluxBC;  for each start-end point for each line.\n";
		exit(1);
	}

	
	
	BCthermalTypesConverted.resize(BCthermalPointsStart.size());
	
	
	for (int i = 0 ; i < (int)BCthermalPointsStart.size() ; i++)
	{
		std::set<int/* *cell numbers */> tmp = findCellsAlongLineForOnePoint_alpha(TT, sCells, BCthermalPointsStart[i], BCthermalPointsEnd[i], i);
		
		for(std::set<int>::iterator it/* numer pora na warunku brzegowym */ = tmp.begin() ; it != tmp.end() ; it++ )
		{
			cell::pType ctmp;
			
			if(BCthermalTypes[i] == "noBC"       )			{ ctmp = cell::noBC;			} else
			if(BCthermalTypes[i] == "temperatureBC" )		{ ctmp = cell::temperatureBC;	} else
			if(BCthermalTypes[i] == "heatfluxBC"     )		{ ctmp = cell::heatfluxBC;		} else
			if(BCthermalTypes[i] == "free"       )			{ ctmp = cell::free;			} else
			if(BCthermalTypes[i] == "convectiveBC"       )	{ ctmp = cell::convectiveBC;	} else
			{
				std::cerr << "ERROR: only boundary conditions:  noBC, temperatureBC, heatfluxBC, free; are supported\n";
				std::cerr << "       problem is with boundaryConditionsTypes[" <<i << "] == "<< BCthermalTypes[i] <<"\n";
				exit(1);
			}
			
			BCthermalTypesConverted[i] = ctmp;
			ret[*it /* cell number */] = i /* numer warunku brzegowego */;
		}
	}
	
	return ret;
}


std::set<int> VPNengine::findPoresAlongLineForOnePoint_alpha(Alpha_shape_2& TT,std::vector<std::set<Face_handle_2D> >& pors, Vector3r boundaryPressureOnePointStart, Vector3r boundaryPressureOnePointEnd )
{

	// ok, now apply boundary conditions pressure, loop over all faces crossing the line
	std::set<int> listOfPoreIds;

	if (boundaryPressureOnePointStart == boundaryPressureOnePointEnd)
	{
		if (!isQuietMode)
			std::cerr << "nothing to find, because: boundaryPressureOnePointStart == boundaryPressureOnePointEnd\n";
		
		return listOfPoreIds;
	}


	Line_face_circulator_2D face_ci
		= TT.line_walk
		  (
		     Point_2D(    boundaryPressureOnePointStart.x()   ,   boundaryPressureOnePointStart.y()  )
		   , Point_2D(    boundaryPressureOnePointEnd  .x()   ,   boundaryPressureOnePointEnd  .y()  )
		  );
	Line_face_circulator_2D face_end = face_ci;

	
	if (face_ci == NULL)
	{
		if (!isQuietMode)
		{
			std::cerr <<  "\n\n----------------------- WARNING!!!! -----------------------\n";
			std::cerr <<  "The are no pores crossing the line\nfrom x="<<boundaryPressureOnePointStart.x()<<", y="<<boundaryPressureOnePointStart.y();
			std::cerr <<                                    "\n  to x="<<boundaryPressureOnePointEnd  .x()<<", y="<<boundaryPressureOnePointEnd  .y();
			std::cerr <<  "\naborting search for boundary contitions\n    boundaryConditionsPointsStart → boundaryConditionsPointsEnd\nto avoid a segfault!!!\n\n";
		}
		
		return listOfPoreIds;
	}

	
	do
	{
		Face_handle_2D cFace = face_ci;
		
		
		if (TT.classify(cFace, TT.get_alpha()) != TT.INTERIOR) continue;
		if (sortedPores.find(cFace) == sortedPores.end()) continue;
		
		// sprawdzam czy odcinek przechodzi przez trójkąt.
		// Właściwie to wiem, że przechodzi nieskończona linia wzdłuż tego odcinka, bo to mi dał Line_face_circulator_2D face_ci TT.line_walk()
		// Chodzi więc tylko o sprawdzenia końca i początku tego odcinka. Robię teraz w ten sposób, że jeżeli odcinek się nachodzi na AABB trójkąta to przyjmję że trójkąt się kwalifikuje.
		if (	std::max(cFace ->vertex(0)->point().x(),std::max(cFace ->vertex(1)->point().x(),cFace ->vertex(2)->point().x())) > std::min(boundaryPressureOnePointStart.x() , boundaryPressureOnePointEnd  .x() ) // najwyższy wierzchołek trójkąta jest powyżej najniższego końca odcinka
			and std::min(cFace ->vertex(0)->point().x(),std::min(cFace ->vertex(1)->point().x(),cFace ->vertex(2)->point().x())) < std::max(boundaryPressureOnePointStart.x() , boundaryPressureOnePointEnd  .x() ) //    niższy                              niżej   wyższego
			and std::max(cFace ->vertex(0)->point().y(),std::max(cFace ->vertex(1)->point().y(),cFace ->vertex(2)->point().y())) > std::min(boundaryPressureOnePointStart.y() , boundaryPressureOnePointEnd  .y() )
			and std::min(cFace ->vertex(0)->point().y(),std::min(cFace ->vertex(1)->point().y(),cFace ->vertex(2)->point().y())) < std::max(boundaryPressureOnePointStart.y() , boundaryPressureOnePointEnd  .y() )
		)
		{
			listOfPoreIds.insert(sortedPores.find(cFace)->second);
		}
		
	} while( ++face_ci != face_end );


	return listOfPoreIds;
}



std::set<int> VPNengine::thermal_findPoresAlongLineForOnePoint_alpha(Alpha_shape_2& TT,std::vector<std::set<Face_handle_2D> >& pors, Vector3r thermal_boundaryPointStart, Vector3r thermal_boundaryPointEnd )
{

	// ok, now apply boundary conditions pressure, loop over all faces crossing the line
	std::set<int> listOfPoreIds;

	if (thermal_boundaryPointStart == thermal_boundaryPointEnd)
	{
		if (!isQuietMode)
			std::cerr << "nothing to find, because: thermal_boundaryPointStart == thermal_boundaryPointEnd\n";
		
		return listOfPoreIds;
	}


	Line_face_circulator_2D face_ci
		= TT.line_walk
		  (
		     Point_2D(    thermal_boundaryPointStart.x()   ,   thermal_boundaryPointStart.y()  )
		   , Point_2D(    thermal_boundaryPointEnd  .x()   ,   thermal_boundaryPointEnd  .y()  )
		  );
	Line_face_circulator_2D face_end = face_ci;

	
	if (face_ci == NULL)
	{
		if (!isQuietMode)
		{
			std::cerr <<  "\n\n----------------------- WARNING!!!! -----------------------\n";
			std::cerr <<  "The are no pores crossing the line\nfrom x="<<thermal_boundaryPointStart.x()<<", y="<<thermal_boundaryPointStart.y();
			std::cerr <<                                    "\n  to x="<<thermal_boundaryPointEnd  .x()<<", y="<<thermal_boundaryPointEnd  .y();
			std::cerr <<  "\naborting search for boundary contitions\n    boundaryConditionsPointsStart → boundaryConditionsPointsEnd\nto avoid a segfault!!!\n\n";
		}
		
		return listOfPoreIds;
	}

	
	do
	{
		Face_handle_2D cFace = face_ci;
		
		
		if (TT.classify(cFace, TT.get_alpha()) != TT.INTERIOR) continue;
		if (sortedPores.find(cFace) == sortedPores.end()) continue;
		
		// sprawdzam czy odcinek przechodzi przez trójkąt.
		// Właściwie to wiem, że przechodzi nieskończona linia wzdłuż tego odcinka, bo to mi dał Line_face_circulator_2D face_ci TT.line_walk()
		// Chodzi więc tylko o sprawdzenia końca i początku tego odcinka. Robię teraz w ten sposób, że jeżeli odcinek się nachodzi na AABB trójkąta to przyjmję że trójkąt się kwalifikuje.
		if (	std::max(cFace ->vertex(0)->point().x(),std::max(cFace ->vertex(1)->point().x(),cFace ->vertex(2)->point().x())) > std::min(thermal_boundaryPointStart.x() , thermal_boundaryPointEnd  .x() ) // najwyższy wierzchołek trójkąta jest powyżej najniższego końca odcinka
			and std::min(cFace ->vertex(0)->point().x(),std::min(cFace ->vertex(1)->point().x(),cFace ->vertex(2)->point().x())) < std::max(thermal_boundaryPointStart.x() , thermal_boundaryPointEnd  .x() ) //    niższy                              niżej   wyższego
			and std::max(cFace ->vertex(0)->point().y(),std::max(cFace ->vertex(1)->point().y(),cFace ->vertex(2)->point().y())) > std::min(thermal_boundaryPointStart.y() , thermal_boundaryPointEnd  .y() )
			and std::min(cFace ->vertex(0)->point().y(),std::min(cFace ->vertex(1)->point().y(),cFace ->vertex(2)->point().y())) < std::max(thermal_boundaryPointStart.y() , thermal_boundaryPointEnd  .y() )
		)
		{
			listOfPoreIds.insert(sortedPores.find(cFace)->second);
		}
		
	} while( ++face_ci != face_end );


	return listOfPoreIds;
}



bool VPNengine::isEdgeParallelToThermalBC(Face_handle_2D face, Vector3r BCthermalPointsStart, Vector3r BCthermalPointsEnd)
{
	bool			isParallel = false;
	Point_2D		sp(BCthermalPointsStart[0], BCthermalPointsStart[1]);
	Point_2D		ep(BCthermalPointsEnd[0], BCthermalPointsEnd[1]);
	Segment_2D		boundary(sp, ep);
	
	
	for (int i = 0; i < 3; i++)
	{
		Point_2D		spE = face->vertex(face->ccw(i))->point();
		Point_2D		epE = face->vertex(face->cw(i))->point();
		Segment_2D		edge(spE, epE);
		
		
		if (CGAL::parallel(boundary, edge))
		{
			isParallel = true;
			break;
		}
	}
	
	
	return isParallel;
}



std::set<int> VPNengine::findCellsAlongLineForOnePoint_alpha(Alpha_shape_2& TT, std::map<Face_handle_2D, int>& sortCells, Vector3r BCthermalPointsStart, Vector3r BCthermalPointsEnd, int boundNo )
{

	// ok, now apply boundary conditions pressure, loop over all faces crossing the line
	std::set<int> listOfCellsIds;
	
	listOfCellsIds.clear();

	if (BCthermalPointsStart == BCthermalPointsEnd)
	{
		if (!isQuietMode)
			std::cerr << "WARNING: nothing to find, because: BCthermalPointsStart == BCthermalPointsEnd\n";
		
		return listOfCellsIds;
	}


	Line_face_circulator_2D face_ci
		= TT.line_walk
		  (
		     Point_2D(    BCthermalPointsStart.x()   ,   BCthermalPointsStart.y()  )
		   , Point_2D(    BCthermalPointsEnd  .x()   ,   BCthermalPointsEnd  .y()  )
		  );
	Line_face_circulator_2D face_end = face_ci;

	
	if (face_ci == NULL)
	{
		if (!isQuietMode)
		{
			std::cerr <<  "\n\n----------------------- WARNING!!!! -----------------------\n";
			std::cerr <<  "The are no cells crossing the line\nfrom x="<<BCthermalPointsStart.x()<<", y="<<BCthermalPointsStart.y();
			std::cerr <<                                    "\n  to x="<<BCthermalPointsEnd  .x()<<", y="<<BCthermalPointsEnd  .y();
			std::cerr <<  "\naborting search for boundary contitions\n    BCthermalPointsStart → BCthermalPointsEnd\nto avoid a segfault!!!\n\n";
		}
		
		return listOfCellsIds;
	}
	
	bool isMainFlowPath = false;
	
	for (int i = 0; i < (int)isBCmainFlowPath.size(); i++)
	{
		if (boost::to_upper_copy(isBCmainFlowPath[i]) == "YES")
			isMainFlowPath = true;
	}

	
	do
	{
		Face_handle_2D cFace = face_ci;
		
		
		if (TT.classify(cFace, TT.get_alpha()) != TT.INTERIOR) continue;
		if (sortCells.find(cFace) == sortCells.end()) continue;
		
		// sprawdzam czy odcinek przechodzi przez trójkąt.
		// Właściwie to wiem, że przechodzi nieskończona linia wzdłuż tego odcinka, bo to mi dał Line_face_circulator_2D face_ci TT.line_walk()
		// Chodzi więc tylko o sprawdzenia końca i początku tego odcinka. Robię teraz w ten sposób, że jeżeli odcinek się nachodzi na AABB trójkąta to przyjmję że trójkąt się kwalifikuje.
		if (	std::max(cFace ->vertex(0)->point().x(),std::max(cFace ->vertex(1)->point().x(),cFace ->vertex(2)->point().x())) > std::min(BCthermalPointsStart.x() , BCthermalPointsEnd  .x() ) // najwyższy wierzchołek trójkąta jest powyżej najniższego końca odcinka
			and std::min(cFace ->vertex(0)->point().x(),std::min(cFace ->vertex(1)->point().x(),cFace ->vertex(2)->point().x())) < std::max(BCthermalPointsStart.x() , BCthermalPointsEnd  .x() ) //    niższy                              niżej   wyższego
			and std::max(cFace ->vertex(0)->point().y(),std::max(cFace ->vertex(1)->point().y(),cFace ->vertex(2)->point().y())) > std::min(BCthermalPointsStart.y() , BCthermalPointsEnd  .y() )
			and std::min(cFace ->vertex(0)->point().y(),std::min(cFace ->vertex(1)->point().y(),cFace ->vertex(2)->point().y())) < std::max(BCthermalPointsStart.y() , BCthermalPointsEnd  .y() )
		)
		{
			
			if (isMainFlowPath)
				listOfCellsIds.insert(sortCells.find(cFace)->second);
			else
			{
				if ( isEdgeParallelToThermalBC(cFace, BCthermalPointsStart, BCthermalPointsEnd) )
					listOfCellsIds.insert(sortCells.find(cFace)->second);
			}
		}
		
	} while( ++face_ci != face_end );


	return listOfCellsIds;
}



std::pair<Real, Vector3r > VPNengine::findEdgeLengthBetweenTwoFaces_and_vector(Face_handle_2D insideFace,Face_handle_2D outsideFace) {
	Point_2D v1(-1000,-1000),v2(-1000,-1000);
	boost::tie(v1,v2) = stools.znajdz_dwa_wspolne_wierzcholki(insideFace,outsideFace);
	Real dist = sqrt(pow(v1.x() - v2.x() ,2.0) + pow(v1.y() - v2.y() ,2.0));
	return std::make_pair( dist, Vector3r(v1.x() - v2.x() , v1.y() - v2.y() , 0 ) );
}



std::pair<Real,Vector3r> VPNengine::findDistanceBetweenCentersOfTwoPoreTriangles_and_vector(int pore1, int pore2, std::vector<std::set<Face_handle_2D> >& porss)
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



void VPNengine::applyPorePressure(
	  Alpha_shape_2& mTT
	, std::vector<Real>& por_pres
	, std::map<Body::id_t, std::set<boost::tuple<Face_handle_2D, Face_handle_2D,int> > >& sph_nei_inside_outside
	, std::vector<boost::tuple<Body::id_t,Body::id_t,Real,int> >& channelPressure_id1_id2_pressTimesLength_chID
	, std::vector<boost::tuple <
		   Real     // ciśnienie w kanale
		 , Vector3r // wektor kanału od początku do końca (zawiera jego długość)
		 , bool     // true==między trójkątami , false==połączenie wciśnięte między kulki
		 , int      // nr. trójkąta startowego
		 , int      // nr. trójkąta końcowego
		 , Real     // ułamek kanału leżący w startowym trójkącie
		> >& channelShear                                                                  // ponumerowane po kanałach
	, bool printMaxMinPressure
	)
{
	
	// ZAMIANA CIŚNIENIA I NAPRĘŻEŃ ŚCINAJĄCYCH W KANAŁACH S2S POMIĘDZY KULKAMI W KONTAKCIE NA SIŁY DZIAŁAJĄCE NA KULKI
	for(std::vector<boost::tuple<Body::id_t,Body::id_t,Real,int> >::iterator it = channelPressure_id1_id2_pressTimesLength_chID.begin()
		; it != channelPressure_id1_id2_pressTimesLength_chID.end() ; it++ )
	{
		// kanał jest między kulkami (S2S)
		Body::id_t          id1 = it->get<0>();
		Body::id_t          id2 = it->get<1>();
		Real pressureTimesPcLen = it->get<2>();
		const Sphere* s1 = dynamic_cast<Sphere*>(((*(scene->bodies))[id1])->shape.get());
		const Sphere* s2 = dynamic_cast<Sphere*>(((*(scene->bodies))[id2])->shape.get());
		if(not (id1 != id2 and s1 and s2)) continue;
		Real  r1 = s1->radius;
		Real  r2 = s2->radius;
		Vector3r& pos1 = ((*(scene->bodies))[id1])->state->pos;
		Vector3r& pos2 = ((*(scene->bodies))[id2])->state->pos;
		Vector3r normal = pos2 - pos1;
		
		normal.normalize();
		
		Vector3r f1(0,0,0);
		Vector3r f2(0,0,0);
		int numer_kanalu = it->get<3>();


		
		if (thickness_2D_is_variable)
		{
			if (thicknessSynchronized)
			{
				/* pod zmienna pressureTimesPcLen jest teraz tylko ciśnienie */
				f1 = normal * (pressureTimesPcLen) * (r1*r1);
				f2 = normal * (pressureTimesPcLen) * (r2*r2);
				
				if (opMode == debugMode)
				{
					debugFile << "Channel no. (S2S) " << numer_kanalu << " : Normal force in sphere " << id1 << " is F1 = [" << -f1[0] << ", " << -f1[1] << "] N,   and in sphere " << id2 << 
						" is F2 = [" << f2[0] << ", " << f2[1] << "] N\n";
					debugFile << "       Pressure = " << pressureTimesPcLen << "Pa,    Area = " << r1*r2 << " m2\n";
				}
			}
			else
			{
				/* pod zmienna pressureTimesPcLen jest teraz ciśnienie * channel length */
				f1 = normal * (pressureTimesPcLen) * (r1*2.0);
				f2 = normal * (pressureTimesPcLen) * (r2*2.0);
				
				if (opMode == debugMode)
				{
					debugFile << "Channel no. (S2S) " << numer_kanalu << " : Normal force in sphere " << id1 << " is F1 = [" << -f1[0] << ", " << -f1[1] << "] N,   and in sphere " << id2 << 
						" is F2 = [" << f2[0] << ", " << f2[1] << "] N\n";
					debugFile << "       Pressure * channel length = " << pressureTimesPcLen << "Pa,    Width = " << r1*2.0 << " m\n";
				}
			}
		}
		else
		{
			// pod zmienna pressureTimesPcLen jest teraz ciśnienie * channel length */
			f1 = normal * (pressureTimesPcLen)       *      maxSphereRadius * 2.0;
			f2 = normal * (pressureTimesPcLen)       *      maxSphereRadius * 2.0;
		}

		scene->forces.addForce(id1, -f1);
		scene->forces.addForce(id2,  f2);

		if (applyShearStress)
		{
			// kanał jest między kulkami, a ja chcę podziałać ścinaniem na kulki
			Real     tangential_pressure                   = channelShear[numer_kanalu].get<0>();
			Vector3r tangential_vector_with_channel_length = channelShear[numer_kanalu].get<1>();
			
			if( channelShear[numer_kanalu].get<2>() == true ) {
				std::cerr << "Aajajaj, ten kanał = " << numer_kanalu << " miał być między dwiema kulkami, a nie jest!\n";
				exit(1);
			}
			
			Vector3r s1(0,0,0);
			Vector3r s2(0,0,0);
			
			
			// Zmieniono znak siły (był błąd) MK
			if (thickness_2D_is_variable)
			{
				s1 = tangential_vector_with_channel_length * tangential_pressure * (r1*2.0) * (-1);
				s2 = tangential_vector_with_channel_length * tangential_pressure * (r2*2.0) * (-1);
			} else
			{
				s1 = tangential_vector_with_channel_length * tangential_pressure       *      maxSphereRadius * 2.0 * (-1);
				s2 = tangential_vector_with_channel_length * tangential_pressure       *      maxSphereRadius * 2.0 * (-1);
			}
			
			if (opMode == debugMode)
			{
				debugFile << "Channel no. (S2S) " << numer_kanalu << " : Shear force in sphere (S2S) " << id1 << " is S1 = [" << s1[0] << ", " << s1[1] << "] N,   and in sphere " << id2 << 
					" is S2 = [" << s2[0] << ", " << s2[1] << "] N\n";
				debugFile << "       Pressure = " << tangential_pressure << "Pa,    Width = " << r1*2.0 << " m\n";
			}
			
			scene->forces.addForce(id1,  s1);
			scene->forces.addForce(id2,  s2);
		}
	}

	
	// ZAMIANA CIŚNIENIA W PORACH NA SIŁY DZIAŁAJĄCE NA KULKI
	for(std::map<Body::id_t,std::set<boost::tuple<Face_handle_2D,Face_handle_2D,int> > >::iterator it = sph_nei_inside_outside.begin()
		; it != sph_nei_inside_outside.end() ; it++ )
	{
		for(std::set<boost::tuple<Face_handle_2D,Face_handle_2D,int> >::iterator curr_face_pair_it = it->second.begin()
			; curr_face_pair_it != it->second.end()
			; curr_face_pair_it++ )
		{
			Body::id_t sphere_id = it->first;
			int        pore_id   = curr_face_pair_it->get<2>();
			Real pressure = por_pres[pore_id];


			// znajduję kierunek działania siły
			Vector3r& pos = ((*(scene->bodies))[sphere_id])->state->pos;
			Face_handle_2D insideFace =curr_face_pair_it->get<0>();
			K::Triangle_2 triangle(insideFace ->vertex(0)->point(),insideFace ->vertex(1)->point(),insideFace ->vertex(2)->point());
			Point_2D ctr = CGAL::centroid(triangle);
			Vector3r triangle_centr(ctr.x(),ctr.y(),0);
			Vector3r normal = pos - triangle_centr;
			normal.normalize();

			Face_handle_2D outsideFace =curr_face_pair_it->get<1>();
			
			if (mTT.classify(outsideFace, mTT.get_alpha()) != mTT.INTERIOR)
			{
				if (!isQuietMode)
					std::cerr << "NOTE: infiniteOutside face, ingoring\n";

				continue;
			}
			
			Vector3r wektor_boku_kulki_i_trojkata(0,0,0);
			Real dlugosc_boku_kulki_i_trojkata = 0;
			boost::tie(dlugosc_boku_kulki_i_trojkata,wektor_boku_kulki_i_trojkata) = findEdgeLengthBetweenTwoFaces_and_vector(insideFace,outsideFace);

			const Sphere* s = dynamic_cast<Sphere*>(((*(scene->bodies))[sphere_id])->shape.get());
			Real  radius = s->radius;
			Vector3r f(0,0,0);

			
			if (thickness_2D_is_variable)
				f = normal * (pressure) * dlugosc_boku_kulki_i_trojkata * (radius*2.0);
			else
				f = normal * (pressure) * dlugosc_boku_kulki_i_trojkata * maxSphereRadius * 2.0;

			if (opMode == debugMode)
			{
				debugFile << "Pore no. (T2T) " << pore_id << " : Normal force in sphere " << sphere_id << " is F = " << f[0] << ", " << f[1] << " N\n";
				debugFile << "      Pressure = " << pressure << " Pa,   Length = " << dlugosc_boku_kulki_i_trojkata << " m,   Width = " << radius*2.0 << " m\n";
			}

			scene->forces.addForce(sphere_id, f);

			if (applyShearStress)
			{
				//Body::id_t      sphere_id   = it->first;
				//Face_handle_2D  insideFace  = curr_face_pair_it->get<0>();
				//Face_handle_2D  outsideFace = curr_face_pair_it->get<1>();
				//int             pore_id     = curr_face_pair_it->get<2>();
				// żeby to było jasne: mam tutaj konkretną 
				// - kulkę o numerze sphere_id
				// - jej wewnątrzny Face_handle_2D
				// - jej zewnętrzny Face_handle_2D - czyli trójkąt opisujący pora
				// - numer tego pora. !!!

				// muszę znaleźć wszystkie kanały wychodzące z tego trójkąta o numerze pore_id, jedyny sposób to sprawdzić wszystkie kanały
				//for(const auto& kanal_info : channelShear )
				for(std::vector<boost::tuple <Real,Vector3r,bool,int,int,Real> >::iterator itt=channelShear.begin() ; itt!=channelShear.end() ; itt++ )
				{
					boost::tuple <Real,Vector3r,bool,int,int,Real>& kanal_info=*itt;
					bool to_jest_trojkat_startowy = false;
					bool mamy_kandydata           = false;
					
					
					if (kanal_info.get<2>() == true )
					{
						if (kanal_info.get<3>() == pore_id)
						{
							to_jest_trojkat_startowy = true;
							mamy_kandydata           = true;
						}
						else
							if (kanal_info.get<4>() == pore_id)
							{
								to_jest_trojkat_startowy = false;
								mamy_kandydata           = true;
							}
					}
					
					if (mamy_kandydata)
					{
						Real     tangential_pressure                        = kanal_info.get<0>();
						Vector3r tangential_vector_with_channel_length      = kanal_info.get<1>();
						Real     ulamek_kanalu_lezacy_w_startowym_trojkacie = kanal_info.get<5>();
						Real     ulamek_kanalu_lezacy_w_tym_______trojkacie = to_jest_trojkat_startowy ? ulamek_kanalu_lezacy_w_startowym_trojkacie : (1-ulamek_kanalu_lezacy_w_startowym_trojkacie);
						Real     dlugosc_kanalu_w_tym_trojkacie             = tangential_vector_with_channel_length.norm() * ulamek_kanalu_lezacy_w_tym_______trojkacie;
						Vector3r channel_direction                          = tangential_vector_with_channel_length;
						         channel_direction.normalize();
						Vector3r znormalizowany_wektor_boku_kulki_i_trojkata = wektor_boku_kulki_i_trojkata.normalized();
						Real cosinus_kata =  znormalizowany_wektor_boku_kulki_i_trojkata.dot(channel_direction);
						Real sinus_kata   = (znormalizowany_wektor_boku_kulki_i_trojkata.cross(channel_direction)).norm();
			
						Vector3r sh_tang(0,0,0);
						Vector3r sh_perp(0,0,0);
						
						
						if (thickness_2D_is_variable)
						{
							sh_tang = (znormalizowany_wektor_boku_kulki_i_trojkata * cosinus_kata * dlugosc_kanalu_w_tym_trojkacie) * tangential_pressure * (radius*2.0);
							sh_perp = ( normal                                     * sinus_kata   * dlugosc_kanalu_w_tym_trojkacie) * tangential_pressure * (radius*2.0);
							//sh    = ( normal                                     * dist                                         ) * (pressure)          * (radius*2.0) * thickness2Dfactor;
						}
						else
						{
							sh_tang = (znormalizowany_wektor_boku_kulki_i_trojkata * cosinus_kata * dlugosc_kanalu_w_tym_trojkacie) * tangential_pressure *                maxSphereRadius * 2.0;
							sh_perp = ( normal                                     * sinus_kata   * dlugosc_kanalu_w_tym_trojkacie) * tangential_pressure *                maxSphereRadius * 2.0;
							//sh    = ( normal                                     * dist                                         ) * (pressure)          *                thickness2Dfactor;
						}
						
						scene->forces.addForce(sphere_id, sh_tang);
						scene->forces.addForce(sphere_id, sh_perp);
						
						if (opMode == debugMode)
						{
							debugFile << "Pore no. (T2T) " << pore_id << " : Tang. shear force in sphere (T2T) " << sphere_id << " is S1 = [" << sh_tang[0] << ", " << sh_tang[1] << 
								"] N,   and Perp. shear force is S2 = [" << sh_perp[0] << ", " << sh_perp[1] << "] N\n";
							debugFile << "       Pressure = " << tangential_pressure << "Pa,    Width = " << radius*2.0 << " m\n";
						}
					}
				}
			}
		}
	}
	
	if (opMode == debugMode)
		debugFile.flush();
}



void VPNengine::applyPoreTemperature(std::map<Body::id_t, Real>& avgTemperatures)
{
	long			size = scene->bodies->size();
	
	
	for (long bid = 0; bid < size; bid++)
	{
		const shared_ptr<Body>& b(scene->bodies->operator [](bid));

		if (!b) continue;
		
		
		const Body::id_t&	id = b->getId();
		Sphere*				s = dynamic_cast<Sphere*>(b->shape.get());
		
		if (s)
		{
			std::map<Body::id_t, Real>::iterator	tempIt = avgTemperatures.find(id);
			
			if (tempIt != avgTemperatures.end())
			{
				Real									avgTemp = avgTemperatures.find(id)->second;
				const Material*							m1 = dynamic_cast<Material*>(((*(scene->bodies))[id])->material.get());
				Real									volExpCoeff = m1->thermexpancoeff;
				Real									V0 = (4.0 /3.0) * M_PI * pow(s->radius, 3.0);
				Real									V = V0 * (1.0 + volExpCoeff * avgTemp);
				Real									new_radius = pow( (3.0 * V) / (4.0 * M_PI), 0.333333333);


				s->radius = new_radius;
			}
		}
	}
}



bool VPNengine::isPerformRemeshing_by_interactions(bool isFirst)
{
    bool		performRemeshing = false;
	static bool	firstIter = true;
	int			roleNo = 0;
	Real		maxMove = 0.0;
	Real		prev_len = 0.0;
	Real		len = 0.0;
	bool		firstWrite = true;
	bool		interChanged = false;
	int			counter = -1;
    
	

    for (const shared_ptr<Interaction>& I : *scene->interactions)
    {
        const Body::id_t& id1 = I->getId1();
        const Body::id_t& id2 = I->getId2();
        const Sphere* s1 = dynamic_cast<Sphere*>(((*(scene->bodies))[id1])->shape.get());
        const Sphere* s2 = dynamic_cast<Sphere*>(((*(scene->bodies))[id2])->shape.get());

        if ( s1 and s2 )
		{
			Real									r1 = s1->radius;
            Real									r2 = s2->radius;
            Vector3r&								pos1 = ((*(scene->bodies))[id1])->state->pos;
            Vector3r&								pos2 = ((*(scene->bodies))[id2])->state->pos;
            Vector3r								diff = pos2-pos1;
			std::string								checksum = "";
			std::map<std::string, Real>::iterator	ineractionsOverlapsIterator;
			
			
			counter++;
			interChanged = false;
			len = diff.norm();
			maxMove = ((r1 + r2) / 2.0) * maxInteractMoveCoeff;
			
			
			checksum = atools.generateChecksum(std::min(id1, id2), std::max(id1, id2));
			
			if (firstIter)
			{
				ineractionsOverlaps.insert( std::pair<std::string, Real>(checksum, len) );
				
				performRemeshing = true;
				roleNo = 1;
			}
			else
			{
				ineractionsOverlapsIterator = ineractionsOverlaps.find(checksum);
				
				if (ineractionsOverlapsIterator == ineractionsOverlaps.end())
				{
					ineractionsOverlaps.insert( std::pair<std::string, Real>(checksum, len) );
					performRemeshing = true;
					roleNo = 2;
					
					interChanged = true;
				}
				else
				{
					prev_len = ineractionsOverlapsIterator->second;

					if (fabs(prev_len - len) > maxMove)
					{
						ineractionsOverlaps[checksum] = len;
						performRemeshing = true;
						roleNo = 3;
						
						interChanged = true;
					}
				}
			}
			
			if (isRemeshingControlLogged && interChanged)
			{
				if (firstWrite)
				{
					regFile << "INFO: REMESHING must be performed;   Total iter. no. = " << scene->iter << "\n";
					firstWrite = false;
				}
				
				regFile << "      No. of effected contact = " << counter << ",   Role no = " << roleNo << ",   dist. increment = " << (prev_len - len) << ",   max increment = " << maxMove << "\n";
			}
		}
    }

	
	if (performRemeshing)
    {
		if (isRemeshingControlLogged)
		{
			regFile << "\n";
			regFile.flush();
		}
    }
    
    
	
	if (!isFirst)
		firstIter = false;
	
    
    return performRemeshing;
}


/*
 * Function generates gravity centers of virtual pores:
 * por - vector of hendles to trangles faces.
 * 
 * Function returns vector of gravity centers.
*/
std::map< Body::id_t, Point_2D > VPNengine::generateSpheresGCs()
{
	std::map< Body::id_t, Point_2D >	GCs;
	long								size = scene->bodies->size();
	
	
	GCs.clear();
	
	for (long bid = 0; bid < size; bid++)
	{
		const shared_ptr<Body>& b(scene->bodies->operator [](bid));

		if (!b) continue;
		
		
		const Body::id_t&	id = b->getId();
		Vector3r&			pos = b->state->pos;
		const Sphere*		s = dynamic_cast<Sphere*>(b->shape.get());
		Point_2D			sphereGC = Point_2D(pos[0], pos[1]);

		
		if (s)
			GCs.insert( std::pair< Body::id_t, Point_2D >( id, sphereGC ) );
	}
	
	return GCs;
}



long int VPNengine::perfomanceProfiler(std::string str, long int timeMarker)
{
	long int retTimeMarker;
	
	retTimeMarker = clock();
	printf ("        %s : %f s\n", str.c_str(), ((float)( retTimeMarker - timeMarker) )/CLOCKS_PER_SEC);
	
	
	return retTimeMarker;
}



std::map<Vertex_handle_2D, Point_2D> VPNengine::generateGridVertexes(std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >& sphFaces)
{
	std::map<Vertex_handle_2D, Point_2D> ret;

	ret.clear();
	
	for (std::multimap< Face_handle_2D, std::pair< Body::id_t, int > >::iterator it = sphFaces.begin(); it != sphFaces.end(); it++)
	{
		Face_handle_2D		curr_face = it->first;
		int					neigh_i = it->second.second;
		Point_2D			p1 = curr_face->vertex(curr_face->ccw(neigh_i))->point();
		Point_2D			p2 = curr_face->vertex(curr_face->cw(neigh_i))->point();
		Vertex_handle_2D	vert1 = curr_face->vertex(curr_face->ccw(neigh_i));
		Vertex_handle_2D	vert2 = curr_face->vertex(curr_face->cw(neigh_i));
		
		ret.insert(std::pair<Vertex_handle_2D, Point_2D>(vert1, p1));
		ret.insert(std::pair<Vertex_handle_2D, Point_2D>(vert2, p2));
	}
	
	return ret;
}



void VPNengine::computeBoundingBox(Real& B_x_min, Real& B_x_max, Real& B_y_min, Real& B_y_max)
{
	long	size = scene->bodies->size();
	
	
	B_x_min = 1e20;
	B_x_max = -1e20;
	B_y_min = 1e20;
	B_y_max = -1e20;

	
	for (long bid = 0; bid < size; bid++)
	{
		const			shared_ptr<Body>& b(scene->bodies->operator [](bid));
		
		if (!b) continue;
		
		Vector3r&		pos = b->state->pos;
		const			Sphere*	s = dynamic_cast<Sphere*>(b->shape.get());

		
		if (s)
		{
			B_x_min = std::min(B_x_min, pos[0] - s->radius);
			B_x_max = std::max(B_x_max, pos[0] + s->radius);
			B_y_min = std::min(B_y_min, pos[1] - s->radius);
			B_y_max = std::max(B_y_max, pos[1] + s->radius);
		}
	}
	
	B_x_min = B_x_min - 0.001*fabs(B_x_max - B_x_min);
	B_x_max = B_x_max + 0.001*fabs(B_x_max - B_x_min);
	B_y_min = B_y_min - 0.001*fabs(B_y_max - B_y_min);
	B_y_max = B_y_max + 0.001*fabs(B_y_max - B_y_min);
}



void VPNengine::generateMaterialsInSphereTriangles(std::map<Face_handle_2D, int>& materialsInCells, std::set<std::pair<Face_handle_2D, Body::id_t> >& cellsInSpheres)
{
	materialsInCells.clear();
	
	for (std::set<std::pair<Face_handle_2D, Body::id_t> >::iterator it = cellsInSpheres.begin(); it != cellsInSpheres.end(); it++)
	{
		Body::id_t sphere_1 = it->second;
		const Material* m1 = dynamic_cast<Material*>(((*(scene->bodies))[sphere_1])->material.get());
		
		materialsInCells.insert(std::pair<Face_handle_2D, int>(it->first, m1->id));
	}
}



/*
 * Function initiates error file:
 * 
 * Function returns nothing.
*/
void VPNengine::initErrorFile()
{
	time_t timer;
	struct tm * timeinfo;
	
	
	if (errorFile.is_open()) errorFile.close();
	
	errorFile.open(writeFilePath + "VPN_error_log.txt", std::ofstream::trunc);
	
	time(&timer);
	timeinfo = localtime(&timer);
	
	errorFile << "RUN TIME ERROR LOG:   " << asctime(timeinfo);
	errorFile << "\n";
	
	errorFile.flush();
}


std::set<Point_2D> VPNengine::getMinEdgeLengthInTriang(Triang_2D& TT, Real& minLen)
{
	std::set<Point_2D>	alphaPoints;
	Real				len = 0.0;
	

	for (Triang_2D::Finite_faces_iterator it = TT.finite_faces_begin(); it != TT.finite_faces_end(); it++ )
	{
		Face_handle_2D current_face = it;
		
		if (TT.is_infinite(current_face)) continue;

		for (int i = 0; i < 3; i++)
		{
			Segment_2D seg = TT.segment(current_face, i);
			
			len = sqrt(seg.squared_length());

			if (len < minLen)
				minLen = len;

			if (alphaPoints.find(seg.source()) == alphaPoints.end())
				alphaPoints.insert(seg.source());
			
			if (alphaPoints.find(seg.target()) == alphaPoints.end())
				alphaPoints.insert(seg.target());
		}
	}
	
	
	return alphaPoints;
}



Real VPNengine::compPorosity(Alpha_shape_2& mTT, std::set<std::pair<Face_handle_2D, Body::id_t> >& facesInSpheres)
{
	Real	ret = 0.0;
	Real	totalArea = 0.0;
	Real	spheresArea = 0.0;
	
	
	for (Alpha_shape_2::Face_iterator it = mTT.faces_begin(); it != mTT.faces_end(); it++)
	{
		Face_handle_2D face = it;
		
		if (mTT.classify(face, mTT.get_alpha()) != mTT.INTERIOR) continue;		// this is face out of interior
		
		totalArea += mTT.triangle(face).area();
	}
	
	
	for (std::set<std::pair<Face_handle_2D, Body::id_t> >::iterator it = facesInSpheres.begin(); it != facesInSpheres.end(); it++)
	{
		Face_handle_2D face = it->first;
		
		spheresArea += mTT.triangle(face).area();
	}
	
	
	// Porosity
	ret = (totalArea - spheresArea) / totalArea;
	
	
	return ret;
}



void VPNengine::clearDRAWcontainers()
{
	// clear DRAW containers
	facesInSpheresDraw.clear();
	trianDraw.clear();
	triangleCentersDraw.clear();
	centersDraw.clear();
	poreCentrDraw.clear();
	poreFacesDraw.clear();
	sphereContactsDraw.clear();
	porVolDraw.clear();
	porVolDraw_DEBUG.clear();
	chanConectionsDraw.clear();
	chanProblemDraw.clear();
	chanCentersDraw.clear();
	chnPoresDraw.clear();
	cellCentrDraw.clear();
}



 void VPNengine::action()
{
    bool			isForcedRemeshing = false;
	static long int	engineIter = 0;
	static long int	iterBetweenRemeshing = 0;
	long int		timeMarker_1;
	int				noOutOfBox = 0;
	static bool		gridRemeshed = false;
	static bool		use_old = false;
	static Real		avgDiameter = 0.0;
	static Real		porosity = 0.0;
	Real			minRadius = 1e20;
	Real			countSpheres = 0;
	std::ofstream	spheresFile;
	std::map< Body::id_t, std::pair< Vector3r, Real > >	spheresList;
	std::multimap< Body::id_t, Body::id_t>				contactsList;
	

//	// *************************************************************************************************
//	// Definition to omit extra computations
	boost::tuple< std::vector<Real>, std::vector<Real>, std::vector< boost::tuple< Body::id_t, Body::id_t, Real, int > > 
			, std::vector<boost::tuple <
						  Real     // ciśnienie w kanale
						, Vector3r // wektor kanału (zawiera jego długość)
						, bool     // true==kanał T2T , false==kanał S2S
						, int      // nr. trójkąta startowego
						, int      // nr. trójkąta końcowego
						, Real     // ułamek kanału leżący w startowym trójkącie
			> >
			, std::map<Body::id_t, Real> >				myTuple;
	Draw_Type											what_to_draw;
	std::set<Vertex_handle_2D>							problematic_vertices;
	// *************************************************************************************************
	
    
	if (first)
    {
		std::cerr << "\n\n--------------------------------------------------------------\n";
		std::cerr << "INFO: VPNengine HAS BEEN STARTED\n\n";

		coresNumber = this->ompThreads;
		
		gridRemeshed = false;
		engineIter = 0;
		
		trianglesCenterPoreIdVol_p1_p2_p3.clear();
		trianglesCenterSphereIdVol_p1_p2_p3.clear();
		cracksSetOfAllInteractionsEver.clear();
		
		boundaryPores.clear();
		thermal_boundaryPores.clear();
		boundaryCells.clear();
		contacts.clear();
		centers_2d.clear();
		points_2d.clear();
		all_contacts_for_some_sphere_id.clear();
		all_points_around_some_sphere_id.clear();
		ineractionsOverlaps.clear();
		spheresPositions.clear();
		
		
		/* INITIATE Modules ********************** */
		stools = shaleTools();
		sniffer = sniff_bound();
		writeResultsVTU = writeVTU();
		atools = alphaShapeTools();
		_dataGrid = grid();
		/* *************************************** */
		

		if (writeFilePath != "")
		{
			if ( writeFilePath.find_last_of('/') != (writeFilePath.length()-1) )
				writeFilePath += "/";
			
			
			std::string fdir = writeFilePath;
			fdir.erase(fdir.length()-1);
			
			if (!boost::filesystem::exists(fdir))
			{
				boost::filesystem::path dir(fdir.c_str());

				if (!boost::filesystem::create_directory(dir))
					writeFilePath = "";
			}
		}
		
		if (writeVTUfilePath != "")
		{
			if ( writeVTUfilePath.find_last_of('/') != (writeVTUfilePath.length()-1) )
				writeVTUfilePath += "/";
			
			
			std::string fdir = writeVTUfilePath;
			fdir.erase(fdir.length()-1);
			
			if (!boost::filesystem::exists(fdir))
			{
				boost::filesystem::path dir(fdir.c_str());

				if (!boost::filesystem::create_directory(dir))
					writeVTUfilePath = "";
			}
		}

		
		initErrorFile();
		
		if (maxIterBetweenRemeshing == 0)
			maxIterBetweenRemeshing = std::numeric_limits<long int>::max();
    }
	else
	{
		std::cerr << "\n\n--------------------------------------------------------------\n";
		std::cerr <<   "INFO: STARTING TIME STEP no. = " << engineIter << "...\n";
	}
	
	
	
	// OPENS FILE TO WRITE SPHERES CONTACTS
	if (writeSpheresContacts)
	{
		if (spheresFile.is_open()) spheresFile.close();
		
		if (!spheresFile.is_open())
		{
			time_t timer;
			struct tm * timeinfo;

			time(&timer);
			timeinfo = localtime(&timer);

			std::string fpath = writeFilePath + "VPN_spheres_contacts.txt";
			spheresFile.open(fpath, std::ofstream::trunc);
			spheresFile << "LIST OF SPHERES AND THEIR CONTACTS:   Iteration no. = " << engineIter << ",   Time = " << asctime(timeinfo) << "\n\n";
		}

		spheresList.clear();
		contactsList.clear();
	}
	else if (spheresFile.is_open())
		spheresFile.close();
	
	
	
	
	// OPENS OR CLOSES DEBUG FILE DEPENDING ON THE RUN MODE
	if (isRunMode)
	{
		if (debugFile.is_open())
			debugFile.close();
	}
	else
	{
		if (debugFile.is_open()) debugFile.close();
		
		if (!debugFile.is_open())
		{
			time_t timer;
			struct tm * timeinfo;
			std::string fpath = writeFilePath + "VPN_debug_log.txt";

			time(&timer);
			timeinfo = localtime(&timer);

			debugFile.open(fpath, std::ofstream::trunc);
			debugFile << "DEBUG INFORMATION:   Iteration no. = " << engineIter << ",   Time = " << asctime(timeinfo) << "\n\n";
		}
	}
	
	
	

	// INITIATE STOOLS
	stools.floatPrec = floatPrec;
	stools.isQuietMode = isQuietMode;
	
	// INITIATE ATOOLS
	atools.floatPrec = floatPrec;
	atools.isQuietMode = isQuietMode;
	
	
	
	if (isRemeshingControlLogged)
	{
		if (!regFile.is_open())
		{
			std::string fpath = writeFilePath + "VPN_remeshing_log.txt";
			regFile.open(fpath, std::ofstream::trunc);
		}
	}
	else
	{
		if (regFile.is_open())
			regFile.close();
	}
	
	
	
	// WHAT TO DRAW *************************************************************************
	{
		int checksum = 0;
		
		if (drawPress) checksum++;
		if (drawLiquidFract) checksum++;
		if (drawGasFract) checksum++;
		if (drawTemperature) checksum++;
		if (drawEnergy) checksum++;
		
		if (checksum != 1)
		{
			std::cerr << "\nWARNING: Only 1 variable can be drawn. Stop simulation or default option will be chosen (pressure)\n";
			what_to_draw = Draw_Type::Pressure;
		}
		else
		{
			if (drawPress)
				what_to_draw = Draw_Type::Pressure;
			else if (drawLiquidFract)
				what_to_draw = Draw_Type::LiquidPhaseFraction;
			else if (drawGasFract)
				what_to_draw = Draw_Type::GasPhaseFraction;
			else if (drawTemperature)
				what_to_draw = Draw_Type::Temperature;
			else if (drawEnergy)
				what_to_draw = Draw_Type::Energy;
			else
				// ERROR
				what_to_draw = Draw_Type::Pressure;
			
			if (!svr_IncludeEnergyEquation)
			{
				if ( (what_to_draw == Draw_Type::Temperature) || (what_to_draw == Draw_Type::Energy) )
				{
					std::cerr << "\nWARNING: Energy equation isn't solved. Stop simulation or default option will be chosen (pressure)\n";
					what_to_draw = Draw_Type::Pressure;
				}
			}
		}
	}
	// **************************************************************************************
	
	

	// SET CURRENT VALUES *******************************************************************
    isForcedRemeshing = false;
	engineIter += 1;
	timeMarker_1 = 0;
	noOutOfBox = 0;
	
	timeMarker_1 = clock();
	if (isPerformanceProfilerON)
		std::cerr << "\nINFO: PROFILER TIMER HAS BENN STARTED\n";
	// **************************************************************************************
	
	
	// SHOULD REMESHING BE RUN?
	isForcedRemeshing = isPerformRemeshing_by_interactions(first);

	
	
	// MESH GENERATION **********************************************************************
	if ( (first) || (engineIter <= 2) || isForcedRemeshing || (iterBetweenRemeshing > maxIterBetweenRemeshing) )
	{
		if (isRemeshingControlLogged)
		{
			if (iterBetweenRemeshing > maxIterBetweenRemeshing)
			{
				regFile << "INFO: REMESHING must be performed;   Total iter. no. = " << scene->iter << "\n";
				regFile << "      No. of iterations between remeshing = " << iterBetweenRemeshing << "\n\n";
				regFile.flush();
			}
		}
		
		
		if (iterBetweenRemeshing > maxIterBetweenRemeshing)
			iterBetweenRemeshing = 0;
		
		gridRemeshed = true;
		iterBetweenRemeshing = 0;
		minRadius = 1e20;
		countSpheres = 0;
		
		
		std::cerr << "\n--------------------------------------------------------------\n";
		std::cerr << "INFO: STARTING REMESHING...\n";

		
		
		// Containers have to be prepared for next remeshing *************************************************
		points_2d.clear();
		centers_2d.clear();
		cracksSetOfCurrentInteractions.clear();
		cracksSetOfDeletedInteractions.clear();
		boundaryPores.clear();
		boundaryCells.clear();
		thermal_boundaryPores.clear();
		cPores.clear();
		cCells.clear();
		contacts.clear();
		channelsMaterials.clear();
		sphereNeighborsInsideOutside__GROUPS.clear();
		sphereNeighborsInsideOutside.clear();
		materialsInSphereTriangles.clear();
		allChannelsOnPaths.clear();
		cellMaterials.clear();
		faces_in_contact_with_spheres.clear();
		refinedChannelConnections.clear();
		facesInsideSpheres2d.clear();
		sphereCenters.clear();
		channelsS2S.clear();
		

		// clear find interactions 
		all_points_around_some_sphere_id.clear();
		all_contacts_for_some_sphere_id.clear();
		// ***************************************************************************************************


		// TRIANGULATION AND ALPHA SHAPES 2D MUST BE PREPARED ************************************************
		// Clear triangulation
		if (first)
		{
			mT.clear();
			oldmT.clear();
			use_old = false;
			
			sortedPores.clear();
			old_sortedPores.clear();
			
			sortedCells.clear();
			old_sortedCells.clear();
		}
		else
		{
			use_old = (!use_old);

			old_sortedPores = sortedPores;
			sortedPores.clear();
			
			old_sortedCells = sortedCells;
			sortedCells.clear();
		}
		// *************************************************************************************************
		


		// COMPUTE BOUNDING BOX ****************************************************************************
		computeBoundingBox(BB_x_min, BB_x_max, BB_y_min, BB_y_max);
		// *************************************************************************************************

		
		
		// *************************************************************************************************
		// Determine contacts between spheres: PART I
		for (const auto& I : *scene->interactions)
		{
			if (!I->isReal()) continue;
			
			const Body::id_t& id1 = I->getId1();
			const Body::id_t& id2 = I->getId2();
			const Sphere* s1 = dynamic_cast<Sphere*>(((*(scene->bodies))[id1])->shape.get());
			const Sphere* s2 = dynamic_cast<Sphere*>(((*(scene->bodies))[id2])->shape.get());

			if (s1 and s2)
			{
				// cracks allowed only between spheres
				cracksSetOfAllInteractionsEver.insert(std::make_pair(std::min(id1,id2),std::max(id1,id2)));
				cracksSetOfCurrentInteractions.insert(std::make_pair(std::min(id1,id2),std::max(id1,id2)));
			}
		}
		
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Determining contacts between spheres: PART I took", timeMarker_1);
		//*************************************************************************************************

		
		
		// *************************************************************************************************
		// Determine contacts between spheres: PART II
		maxSphereRadius = -1e20;
		
		for ( std::set<std::pair<Body::id_t,Body::id_t> >::iterator it_itrs_ever = cracksSetOfAllInteractionsEver.begin();
			it_itrs_ever != cracksSetOfAllInteractionsEver.end(); it_itrs_ever++ )
		{
			const Body::id_t& id1 = it_itrs_ever->first;  //I->getId1();
			const Body::id_t& id2 = it_itrs_ever->second; //I->getId2();
			const Sphere* s1 = dynamic_cast<Sphere*>(((*(scene->bodies))[id1])->shape.get());
			const Sphere* s2 = dynamic_cast<Sphere*>(((*(scene->bodies))[id2])->shape.get());
			
			if (s1 and s2)
			{
				// FIXME - współrzędne kontaktu mam zapisane w scene->interactions. Nie powiniennem tego tutaj liczyć, tylko tam sięgnąć.
				// FIXME - tylko, że tam nie są liczone według tego konkretnego wzoru deformacji kulek !!! - por. FIXME (22)
				Real r1 = s1->radius;
				Real r2 = s2->radius;
				Vector3r& pos1 = ((*(scene->bodies))[id1])->state->pos;
				Vector3r& pos2 = ((*(scene->bodies))[id2])->state->pos;
				Vector3r diff    = pos2 - pos1;
				Real     len     = diff.norm();
				Vector3r normal  = diff/len;
				Vector3r contact = pos1 + normal*r1; // FIXME - trzeba uwzględnić r2

				
				
				if (len == 0.0) continue;

				// FIXME - all this deformation and even without deformation (outer loop for this line) should go to some
				// interaction handling, so that it would be possible to make:
				// 1. no defromation (the outer fallback loop to this one)
				// 2. simple deformation that uses young modulus
				// 3. just center of geometrical overlap , like it is done in lines below FIXME (22)
				// 4. other kind, like Hertz-Mindlin real deformation
				// Those above are example four separate classes, with different laws.
				Real y1 = 0.0;
				Real x = -len + r1 + r2;

				if (x < 0) continue;

				y1 = (len*len + r1*r1 - r2*r2)/(2*len);  // FIXME (22) dwa (nawet trzy!) razy ten sam wzór.
				contact = pos1 + normal*y1;

				contacts.push_back(contact);

				if (first && writeSpheresContacts)
					contactsList.insert(std::pair<Body::id_t, Body::id_t>(id1, id2));

				all_contacts_for_some_sphere_id[id1].insert(boost::make_tuple(Point_2D(contact.x(),contact.y()),r1,r2,len));
				all_contacts_for_some_sphere_id[id2].insert(boost::make_tuple(Point_2D(contact.x(),contact.y()),r2,r1,len));
			}
		}
		
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Determining contacts between spheres: PART II took", timeMarker_1);
		//*************************************************************************************************


		
		//*************************************************************************************************
		// Draw circles around spheres, and add sphere centers:
		{
			long size = scene->bodies->size();
			long bid = 0;

			// PRIVATE IN PARALLEL MODE
			Body::id_t			id;
			Vector3r			pos;
			const Sphere*		s;
			const ElastMat*		e1;
			Real				r = 0.0;
			Real				cp = 0.0;
			Real				lambda = 0.0;
			Real				density = 0.0;
			Real				expanscoeff = 0.0;
			Real				angle = 0.0;
			Vector3r			rel_point_on_circle(0.0, 0.0, 0.0);
			Point_2D			contactP;
			Vector3r			contact(0.0, 0.0, 0.0);
			Vector3r			rel_cont(0.0, 0.0, 0.0);
			Real				dot_prod = 0.0;
			Real				r1 = 0.0;
			Real				r2 = 0.0;
			Real				d  = 0.0;
			Real				y1 = 0.0;
			Real				Cos_trigger = 0.0;
			Real				Cos_current = 0.0;
			Real				new_len = 0.0;
			Real				scaleFactor = 0.0;
			Vector3r			point_on_circle(0.0, 0.0, 0.0);
			Point_2D			the_point;
			Real				circleAngle = Mathr::TWO_PI;
			

			if (first) avgDiameter = 0.0;
			noOutOfBox = 0;



			for (bid = 0; bid < size; bid++)
			{
				const shared_ptr<Body>& b(scene->bodies->operator [](bid));

				if (!b) continue;

				id = b->getId();
				pos = b->state->pos;
				s = dynamic_cast<Sphere*>(b->shape.get());
				e1 = dynamic_cast<ElastMat*>(((*(scene->bodies))[id])->material.get());

				
				if (s)
				{
					r = s->radius;
					cp = e1->specheat;
					lambda = e1->heattranscoeff;
					density = e1->density;
					expanscoeff = e1->thermexpancoeff;

					cellMaterials.insert( std::pair<Body::id_t, std::tuple< Real, Real, Real, Real >>( id, std::tuple<Real, Real, Real, Real>( cp, lambda, density, expanscoeff ) ) );

					maxSphereRadius = std::max(maxSphereRadius, r);

					if (first && writeSpheresContacts)
						spheresList.insert( std::pair<Body::id_t, std::pair< Vector3r, Real >>(id, std::pair< Vector3r, Real >(pos, r))  );

					if (first)
					{
						avgDiameter += 2.0*r;
						countSpheres += 1;
					}
					
					minRadius = std::min(r,minRadius);

					
					for (angle = 0; angle < circleAngle; angle += angleInc)
					{
						//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
						//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
						//////////                                                                                                              //////////
						//////////                                         DEFORMACJE KULEK                                                     //////////
						//////////                                                                                                              //////////
						//////////            Jak zrobić uniwersalną reprezentację dowolnych scenariuszy deformacji tych kulek                  //////////
						//////////            żeby odtworzyć geometrię przepływu.                                                               //////////
						//////////            żeby się wklęsały dla wyższego ciśnienia                                                          //////////
						//////////                                                                                                              //////////
						//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
						//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

						rel_point_on_circle = Vector3r( r*std::cos(angle), r*std::sin(angle), 0);
						
						
						// make sure that point on circle NEVER is farther away than any contact for this sphere
						for (std::set< boost::tuple<Point_2D , Real /* r1 */ , Real /* r2*/ , Real /* d */  > >::iterator contact_it = all_contacts_for_some_sphere_id[id].begin()
						  ; contact_it != all_contacts_for_some_sphere_id[id].end()
						  ; contact_it++ )
						{
							contactP = contact_it->get<0>();
							contact = Vector3r(contactP.x(), contactP.y() ,0);
							rel_cont = contact - pos;
							dot_prod = rel_cont.dot(rel_point_on_circle);

							if ( dot_prod > 0 )
							{ 
								// są po tej samej stronie, trzeba zbadać dokładniej
								//Real dist = (rel_cont).norm();
								// z pliku ./Tejchman/LUPKI/wzorek-na-promien--polowe-dlugosci-kanalu.nb
								//             ____     d       → to odległość między kulkami
								//      __,,,--  | -    r1,r2   → to promienie kulek
								// ,,,--  r1    x|  -   x       → to poszukiwana wartość z twierdzenia Pitagorasa - połowa długości "kanału" czyli ile kulki się nachodzą
								// -------------------
								//           d     r2
								// // FIXME (22) patrz dużo wyżej: albo używam sztywność, albo liczę geometrycznie punkt według
								// // FIXME (22) patrz dużo wyżej  ./Tejchman/LUPKI/wzorek-na-promien--polowe-dlugosci-kanalu.nb
								// // FIXME (22) one prowadzą do różnych współrzędnych punktów kontaktu
								// // FIXME (22) obecnie zostanę przy geometrycznym liczeniu, ignorującym sztywność.
								r1 = contact_it->get<1>();
								r2 = contact_it->get<2>();
								d  = contact_it->get<3>();
								y1 = (d*d + r1*r1 - r2*r2)/(2*d);
								Cos_trigger = y1/r1;
								Cos_current = rel_cont.normalized().dot( rel_point_on_circle.normalized() );

								if (Cos_current >= Cos_trigger)
								{
									// ok, jesteśmy "w strefie rażenia", tzn punkt znajduje się wewnątrz innej kulki
									// trzeba go przesunąć
									// Uwaga: punkt może w zasadzie być wewnątrz kilku kulek. Trzeba to jakoś uwzględnić
									//// jakoś tak to przeskaluję, że wykorzystam lambdę skalującą
									//// kóra wynosi 0 gdy jest na samym brzegu strefy rażenia (tzn. Cos_current == Cos_trigger)
									//// a wynosi    1 gdy jest dokładnie na punkcie kontaktu, czyli Cos_current == 1

									new_len = y1/Cos_current;

									scaleFactor = new_len / r1;
									rel_point_on_circle *= scaleFactor;
								}
							}
						}

						point_on_circle = pos + rel_point_on_circle ; //( pos.x()+r*std::cos(angle) , pos.y()+r*std::sin(angle) , 0);
						the_point = Point_2D( point_on_circle.x() , point_on_circle.y() );

						// Points can't exceed the bounding box
						if ( (the_point.x() >= BB_x_min) && (the_point.x() <= BB_x_max) && (the_point.y() >= BB_y_min) && (the_point.y() <= BB_y_max) )
						{
							points_2d.push_back( the_point );
							all_points_around_some_sphere_id[id].push_back(the_point);
						}
						else
							noOutOfBox++;
					};

					// Points can't exceed the bounding box
					if ( (pos.x() >= BB_x_min) && (pos.x() <= BB_x_max) && (pos.y() >= BB_y_min) && (pos.y() <= BB_y_max) )
					{
						centers_2d.insert(std::make_pair(Point_2D(pos.x(),pos.y()),id)); // add next point in circle
						points_2d.push_back(Point_2D(pos.x(),pos.y()));	 // add sphere center
					}
					else
						noOutOfBox++;
				}
			}
		}
		
		
		
		if (first)
			avgDiameter = avgDiameter / countSpheres;
		
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Drawing circles around spheres took", timeMarker_1);
		//*************************************************************************************************

		
		
		Real minDistCheckSq = pow( (angleInc * minRadius / 3.0) , 2.0);
		
		//*************************************************************************************************
		// Add contact points of contact segment between two spheres:
		for (std::vector<Vector3r>::iterator it=contacts.begin() ; it!=contacts.end() ; it++ )
		{
			bool add_this = true;

			for (std::vector<Point_2D>::iterator it2 = points_2d.begin() ; it2 != points_2d.end() ; it2++)
			{
				Real distSq = pow( (it2->x() - it->x()) , 2.0) + pow( (it2->y() - it->y()) , 2.0);

				if ( (distSq < minDistCheckSq) && (distSq >= 0.0) )
				{
					add_this = false;
					break;
				}
			}

			if (add_this)
			{
				// Points can't exceed the bounding box
				if ( (it->x() >= BB_x_min) && (it->x() <= BB_x_max) && (it->y() >= BB_y_min) && (it->y() <= BB_y_max) )
					points_2d.push_back(Point_2D(it->x(),it->y()));
				else
					noOutOfBox++;
			}; // add all contact points
		}
		
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Adding contact points took", timeMarker_1);
		//*************************************************************************************************

		
		
		//*************************************************************************************************
		// Write spheres and contacts to file
		if (writeSpheresContacts)
		{
			// Write spheres
			spheresFile << "Spheres (id, x, y, z, radius):\n";
			spheresFile << spheresList.size() << "\n";
			
			for (std::map< Body::id_t, std::pair< Vector3r, Real > >::iterator it = spheresList.begin(); it != spheresList.end(); it++)
			{
				Body::id_t id = it->first;
				Real x = it->second.first[0];
				Real y = it->second.first[1];
				Real z = it->second.first[2];
				Real r = it->second.second;
				
				spheresFile << "   " << id << "   " << x << "   " << y << "   " << z << "   " << r << "\n";
			}
			
			spheresFile << "\n";
			
			
			// Write contacts
			spheresFile << "Contacts (sphere id 1, sphere id 2):\n";
			spheresFile << contactsList.size() << "\n";
			
			for (std::multimap<Body::id_t, Body::id_t>::iterator it = contactsList.begin(); it != contactsList.end(); it++)
			{
				Body::id_t id1 = it->first;
				Body::id_t id2 = it->second;
				
				spheresFile << "   " << id1 << "   " << id2 << "\n";
			}
			
			spheresFile.close();
		}
		//*************************************************************************************************
		

		if (noOutOfBox > 0)
		{
			if (!isQuietMode)
				std::cerr << "\nWARNING:   Number of points out of the bounding box = " << noOutOfBox << "\n\n";
		}
		
		
		
		//*************************************************************************************************
		// BASIC DELAUNAY TRIANGULATION:
		T.clear();
		T.insert(points_2d.begin(),points_2d.end());
		//*************************************************************************************************

		
		
		//*************************************************************************************************
		// DELETE SUSPICIOUS VERTICES FROM T:
		problematic_vertices.clear();

		
		problematic_vertices = stools.deleteSuspiciousVertexes(T, minRadius, angleInc);
		
		if (problematic_vertices.size() > 0)
			for (std::set<Vertex_handle_2D>::iterator it = problematic_vertices.begin() ; it != problematic_vertices.end() ; it++ )
				T.remove(*it);

		if (!isQuietMode)
			stools.printMinArea(T, "Minimum area of triangle after deleting");
		//*************************************************************************************************
		
		// Performance profiler: triangles has been generated
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Generating triangles took", timeMarker_1);
		
		
		
		//*************************************************************************************************
		// Generate Alpha_Shape_2D triangulation:
		{
			Real							minEdgeLen = 1e20;
			std::set<Point_2D>				prepData = getMinEdgeLengthInTriang(T, minEdgeLen);
			std::set<Point_2D>::iterator	firstPoint = prepData.begin();
			std::set<Point_2D>::iterator	endPoint = prepData.end();

			if (use_old)
			{
				oldmT.make_alpha_shape(firstPoint,endPoint);
				oldmT.set_mode(Alpha_shape_2::REGULARIZED);
				oldmT.set_alpha(minEdgeLen/alphaShape2DCoeff);
			}
			else
			{
				mT.make_alpha_shape(firstPoint,endPoint);
				mT.set_mode(Alpha_shape_2::REGULARIZED);
				mT.set_alpha(minEdgeLen/alphaShape2DCoeff);
			}
			
			
			// Performance profiler: Faces in spheres has been found
			if (isPerformanceProfilerON)
				timeMarker_1 = perfomanceProfiler("Generating Alpha Shapes took", timeMarker_1);
		}
		//*************************************************************************************************
		
		

		
		
		//*************************************************************************************************
		// Find all faces that are inside the spheres:
		if (use_old)
			facesInsideSpheres2d = atools.findAllFacesInsideSpheres_alpha(oldmT,all_points_around_some_sphere_id,centers_2d, coresNumber, chunkNo);
		else
			facesInsideSpheres2d = atools.findAllFacesInsideSpheres_alpha(mT,all_points_around_some_sphere_id,centers_2d, coresNumber, chunkNo);
		
		if (svr_IncludeEnergyEquation)
		{
			int cellID = 0;
					
			facesInsideSpheres.clear();
			sortedCells.clear();

			for (std::set<std::pair<Face_handle_2D, Body::id_t> >::iterator it = facesInsideSpheres2d.begin(); it != facesInsideSpheres2d.end(); it++, cellID++)
			{
				facesInsideSpheres.push_back(it->first);
				sortedCells.insert(std::pair<Face_handle_2D, int>(it->first, cellID));
			}
		}
		//*************************************************************************************************
		
		// Performance profiler: Faces in spheres has been found
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Finding faces inside spheres took", timeMarker_1);
		
		
		
		
		//*************************************************************************************************
		// Generate list of sphere IDs related to the triangle in sphere:
		if (improveMeshQuality)
		{
			std::set<Point_2D> add_points;

			if (use_old)
				add_points = atools.improveMesh_alpha(oldmT, facesInsideSpheres2d, illSkewnessTreshold);
			else
				add_points = atools.improveMesh_alpha(mT, facesInsideSpheres2d, illSkewnessTreshold);

			if (add_points.size() > 0)
			{
				if (!isQuietMode)
					std::cerr << "\nINFO: mesh is being improved by adding some (" << add_points.size() << ") points...\n\n";

				T.insert(add_points.begin(),add_points.end());

				//*************************************************************************************************
				// DELETE SUSPICIOUS VERTICES FROM T:
				problematic_vertices.clear();

				problematic_vertices = stools.deleteSuspiciousVertexes(T, minRadius, angleInc);

				if (problematic_vertices.size() > 0)
					for (std::set<Vertex_handle_2D>::iterator it = problematic_vertices.begin() ; it != problematic_vertices.end() ; it++ )
						T.remove(*it);

				if (!isQuietMode)
					stools.printMinArea(T, "Improvement: Minimum area of triangle after deleting");
				//*************************************************************************************************



				//*************************************************************************************************
				// CREATE NEW ALPHA_SHAPE_2D
				Real							minEdgeLen = 1e20;
				std::set<Point_2D>				prepData = getMinEdgeLengthInTriang(T, minEdgeLen);
				std::set<Point_2D>::iterator	firstPoint = prepData.begin();
				std::set<Point_2D>::iterator	endPoint = prepData.end();

				if (use_old)
				{
					oldmT.make_alpha_shape(firstPoint,endPoint);
					oldmT.set_mode(Alpha_shape_2::REGULARIZED);
					oldmT.set_alpha(minEdgeLen/alphaShape2DCoeff);
				}
				else
				{
					mT.make_alpha_shape(firstPoint,endPoint);
					mT.set_mode(Alpha_shape_2::REGULARIZED);
					mT.set_alpha(minEdgeLen/alphaShape2DCoeff);
				}	
				//*************************************************************************************************


				// Find all faces that are inside the spheres:
				facesInsideSpheres2d.clear();
				if (use_old)
					facesInsideSpheres2d = atools.findAllFacesInsideSpheres_alpha(oldmT,all_points_around_some_sphere_id,centers_2d, coresNumber, chunkNo);
				else
					facesInsideSpheres2d = atools.findAllFacesInsideSpheres_alpha(mT,all_points_around_some_sphere_id,centers_2d, coresNumber, chunkNo);
				
				if (svr_IncludeEnergyEquation)
				{
					int cellID = 0;
					
					facesInsideSpheres.clear();
					sortedCells.clear();
					
					for (std::set<std::pair<Face_handle_2D, Body::id_t> >::iterator it = facesInsideSpheres2d.begin(); it != facesInsideSpheres2d.end(); it++, cellID++)
					{
						facesInsideSpheres.push_back(it->first);
						sortedCells.insert(std::pair<Face_handle_2D, int>(it->first, cellID));
					}
				}
				//*************************************************************************************************	
			}


			// Performance profiler: Faces in spheres has been found
			if (isPerformanceProfilerON)
				timeMarker_1 = perfomanceProfiler("Improving grid took", timeMarker_1);
		}
		//*************************************************************************************************
		
		
		
		//*************************************************************************************************
		// Generate list of sphere IDs related to the triangle in sphere:
		generateMaterialsInSphereTriangles(materialsInSphereTriangles, facesInsideSpheres2d);
		//*************************************************************************************************
		
		
		
		// find all pores, with following simple algorithm:
		// 1. start at first face,
		// 2. join to it all neighbouring faces that are not facesInsideSpheres2d and not visited
		// 3. skip infinite faces - means that pore is on the boundary
		
		//*************************************************************************************************
		// Find pores which are not inside spheres and find channels between triangles:
		if (use_old)
			boost::tie(poreGroups,extraChannels) = atools.findAllPores_alpha(oldmT,facesInsideSpheres2d, channelsS2S, faces_in_contact_with_spheres, false, errorFile);
		else
			boost::tie(poreGroups,extraChannels) = atools.findAllPores_alpha(mT,facesInsideSpheres2d, channelsS2S, faces_in_contact_with_spheres, false, errorFile);

		// Performance profiler: Pores which are not inside spheres has been generated
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Finding pores outside spheres took (false option)", timeMarker_1);
		//*************************************************************************************************
		
		
		
		//*************************************************************************************************
		// Find pores which are not inside spheres and find channels between triangles:
		if (use_old)
			boost::tie(pores,extraChannels) = atools.findAllPores_alpha(oldmT,facesInsideSpheres2d, channelsS2S, faces_in_contact_with_spheres, true, errorFile);
		else
			boost::tie(pores,extraChannels) = atools.findAllPores_alpha(mT,facesInsideSpheres2d, channelsS2S, faces_in_contact_with_spheres, true, errorFile);

		int poreID = 0;
		for (std::vector<std::set<Face_handle_2D>>::iterator it = pores.begin(); it != pores.end(); it++, poreID++)
			sortedPores.insert(std::pair<Face_handle_2D, int>(*it->begin(), poreID));
		
		// Performance profiler: Chennels has been generated
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Finding channels took (true option)", timeMarker_1);
		//*************************************************************************************************


		
		
		//*************************************************************************************************
		// Determine relation between OLD grid and NEW grid
		int		remeshingCores = 0;
		
		if ( (parallelRemeshingCoresNo <= 0) && (coresNumber > 0))
			parallelRemeshingCoresNo = coresNumber;
		
		if (coresNumber <= 0)
			remeshingCores = 0;
		else
			remeshingCores = parallelRemeshingCoresNo;
			
		newPoreId_oldPoreId_Vol.clear();
		
		if (use_old)
			 newPoreId_oldPoreId_Vol = atools.transform_Pores_From_OldGrid_to_NewGrid(oldmT, mT, pores, old_sortedPores, remeshingCores, chunkNo);
		else
			newPoreId_oldPoreId_Vol = atools.transform_Pores_From_OldGrid_to_NewGrid(mT, oldmT, pores, old_sortedPores, remeshingCores, chunkNo);
		
		// Performance profiler: Relation between OLD pore grid and NEW pore grid been generated
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Finding relation between new and old pore grid took", timeMarker_1);
		
		
		
		// TRANSFORM SPHERES
		if (svr_IncludeEnergyEquation)
		{
			newSphereId_oldSphereId_Vol.clear();
			
			if (use_old)
				newSphereId_oldSphereId_Vol = atools.transform_Cells_From_OldGrid_to_NewGrid(oldmT, mT, facesInsideSpheres, old_sortedCells, remeshingCores, chunkNo);
			else
				newSphereId_oldSphereId_Vol = atools.transform_Cells_From_OldGrid_to_NewGrid(mT, oldmT, facesInsideSpheres, old_sortedCells, remeshingCores, chunkNo);

			// Performance profiler: Relation between OLD sphere grid and NEW sphere grid been generated
			if (isPerformanceProfilerON)
				timeMarker_1 = perfomanceProfiler("Finding relation between new and old sphere grid took", timeMarker_1);
		}
		//*************************************************************************************************

		

		//*************************************************************************************************
		// Compute pore volumes, gravity centers, etc.
		boost::tie(poreVolumes, poreCenters, trianglesCenterPoreIdVol_p1_p2_p3) = atools.calcPoreVolumesCenters_alpha(pores );

		// Performance profiler: Pore volumes have been computed
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Computing pore volumes took", timeMarker_1);
		
		if (svr_IncludeEnergyEquation)
		{
			// Compute sphere volumes, gravity centers, etc.
			boost::tie(sphereVolumes, sphereCenters, trianglesCenterSphereIdVol_p1_p2_p3) = atools.calcSphereVolumesCenters_alpha(facesInsideSpheres);
			
			// Performance profiler: Sphere volumes have been computed
			if (isPerformanceProfilerON)
				timeMarker_1 = perfomanceProfiler("Computing sphere volumes took", timeMarker_1);
		}
		//*************************************************************************************************


		
		
		//*************************************************************************************************
		// Find spheres neighbors
		if (use_old)
			sphereNeighborsInsideOutside__GROUPS = atools.findAllSphereNeighbors_alpha(oldmT, facesInsideSpheres2d, poreGroups);
		else
			sphereNeighborsInsideOutside__GROUPS = atools.findAllSphereNeighbors_alpha(mT, facesInsideSpheres2d, poreGroups);


		if (use_old)
			sphereNeighborsInsideOutside = atools.findAllSphereNeighbors_alpha(oldmT, facesInsideSpheres2d, pores);
		else
			sphereNeighborsInsideOutside = atools.findAllSphereNeighbors_alpha(mT, facesInsideSpheres2d, pores);

		// Performance profiler: Sphere neighbours have been found
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Finding sphere neighbours took", timeMarker_1);
		//*************************************************************************************************
		
		
		

		//*************************************************************************************************
		// Find pores conections (conection with channel)
		findPoreConnect = findPoreConnections(facesInsideSpheres2d, true , extraChannels, pores , poreGroups, faces_in_contact_with_spheres, channelsS2S);
		boost::tie(refinedChannelConnections, channelCenters, channelProblems) = findPoreConnect;

		// Performance profiler: Pore connections have been found
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Finding pore connections took", timeMarker_1);
		//*************************************************************************************************
		

		
		
		//*************************************************************************************************
		// Find pores with defined boundary conditions:
		if (use_old)
			boundaryPores = findPoresAlongLine_alpha(oldmT,pores);
		else
			boundaryPores = findPoresAlongLine_alpha(mT,pores);
		
		// Performance profiler: Pores with defined boundary conditions have been found
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Finding pores with fluid flow boundary conditions took", timeMarker_1);
		
		if (svr_IncludeEnergyEquation)
		{
			if (use_old)
				thermal_boundaryPores = thermal_findPoresAlongLine_alpha(oldmT,pores);
			else
				thermal_boundaryPores = thermal_findPoresAlongLine_alpha(mT,pores);
			
			if (isPerformanceProfilerON)
				timeMarker_1 = perfomanceProfiler("Finding pores with fluid flow thermal boundary conditions took", timeMarker_1);

			if (use_old)
				boundaryCells = findCellsAlongLine_alpha(oldmT, sortedCells);
			else
				boundaryCells = findCellsAlongLine_alpha(mT, sortedCells);
			
			if (isPerformanceProfilerON)
				timeMarker_1 = perfomanceProfiler("Finding cells with thermal boundary conditions took", timeMarker_1);
		}
		
		
		//*************************************************************************************************

		
		
		

		//*************************************************************************************************
		// Find pores on circumference of the specimen:
		if (use_old)
			cPores = atools.findCircumferencePores_alpha(oldmT,pores);
		else
			cPores = atools.findCircumferencePores_alpha(mT,pores);
		
		if (svr_IncludeEnergyEquation)
		{
			if (use_old)
				cCells = atools.findCircumferenceCells_alpha(oldmT, facesInsideSpheres);
			else
				cCells = atools.findCircumferenceCells_alpha(mT, facesInsideSpheres);
		}
		//*************************************************************************************************

		// Performance profiler: Pores on circumference have been found
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Finding pores on circumference took", timeMarker_1);
		
		
		
		//*************************************************************************************************
		// Compute porosity:
		if (first)
		{
			if (use_old)
				porosity = compPorosity(oldmT, facesInsideSpheres2d);
			else
				porosity = compPorosity(mT, facesInsideSpheres2d);
		}
		//*************************************************************************************************
		

		//*************************************************************************************************
		// RUN FLUID FLOW SIMULATION:
		if (svr_UpdatePoreVolumes)
		{
			bool									err = false;
			std::map< Body::id_t, Point_2D >		sGC;
			std::map<Vertex_handle_2D, Point_2D>	verticesOnSpheres;
			
			sGC.clear();
			verticesOnSpheres.clear();
			
			sGC = generateSpheresGCs();
			verticesOnSpheres = generateGridVertexes(faces_in_contact_with_spheres);
			
			err = _dataGrid.initializeAfterRemeshing(sGC, verticesOnSpheres, pores, faces_in_contact_with_spheres);
			if (err)
			{
				std::cerr << "\nCRITICAL ERROR: can't initialize object to compute pore volume changes!\n";
				stopRunningOnError();
			}
			
			if (isPerformanceProfilerON)
				timeMarker_1 = perfomanceProfiler("Initializing pores volumes update took", timeMarker_1);
		}
		
		
		if (!isQuietMode)
		{
			std::cerr << "\nINFO: GRID HAS BEEN REMESHED. TIME STEP NO. = " << engineIter << "\n";
			std::cerr << "--------------------------------------------------------------\n";
		}
		
		
		if (use_old)
			myTuple = solveTransportEquations( oldmT, _dataExcCALC, _firstShaleFlowRunCALC, poreVolumes, pores, refinedChannelConnections, newPoreId_oldPoreId_Vol, 
						boundaryPores, thermal_boundaryPores, cPores, false, channelsMaterials, materialsInSphereTriangles, facesInsideSpheres2d, newSphereId_oldSphereId_Vol,
						facesInsideSpheres, cCells, boundaryCells, cellMaterials, avgDiameter, porosity, timeMarker_1 );
		else
			myTuple = solveTransportEquations( mT, _dataExcCALC, _firstShaleFlowRunCALC, poreVolumes, pores, refinedChannelConnections, newPoreId_oldPoreId_Vol, 
						boundaryPores, thermal_boundaryPores, cPores, false, channelsMaterials, materialsInSphereTriangles, facesInsideSpheres2d, newSphereId_oldSphereId_Vol,
						facesInsideSpheres, cCells, boundaryCells, cellMaterials, avgDiameter, porosity, timeMarker_1 );
		
		boost::tie(porePressure, poreVolumes_DEBUG, channelPressure, channel_shear, avgTemperatures_in_Bodies) = myTuple;
		
		allChannelsOnPaths = _dataExcCALC.getChannelsOnPaths();
		
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Solving Transport equations took", timeMarker_1);
		//*************************************************************************************************
	}
	else
	{
		//*************************************************************************************************
		// RUN FLUID FLOW SIMULATION:
		if (svr_UpdatePoreVolumes)
		{
			bool								err = false;
			std::map< Body::id_t, Point_2D >	sGC;
			
			sGC = generateSpheresGCs();
			
			err = _dataGrid.updateVolumeIncrease(sGC, svr_UpdatePoreVolLimit, scene->dt);
			if (err)
			{
				std::cerr << "\nCRITICAL ERROR: can't update pore volume changes!\n";
				stopRunningOnError();
			}
			
			if (isPerformanceProfilerON)
				timeMarker_1 = perfomanceProfiler("Updating pores volumes took", timeMarker_1);
		}
		
		iterBetweenRemeshing += 1;
		
		
		if (!isQuietMode)
		{
			std::cerr << "\nINFO: GRID HASN'T BEEN REMESHED. TIME STEP NO. = " << engineIter << "\n";
			std::cerr << "--------------------------------------------------------------\n";
		}
		
		
		if (use_old)
			myTuple = solveTransportEquations( oldmT, _dataExcCALC, _firstShaleFlowRunCALC, poreVolumes, pores, refinedChannelConnections, newPoreId_oldPoreId_Vol,
						boundaryPores, thermal_boundaryPores, cPores, true, channelsMaterials, materialsInSphereTriangles, facesInsideSpheres2d, newSphereId_oldSphereId_Vol,
						facesInsideSpheres, cCells, boundaryCells, cellMaterials, avgDiameter, porosity, timeMarker_1 );
		else
			myTuple = solveTransportEquations( mT, _dataExcCALC, _firstShaleFlowRunCALC, poreVolumes, pores, refinedChannelConnections, newPoreId_oldPoreId_Vol,
						boundaryPores, thermal_boundaryPores, cPores, true, channelsMaterials, materialsInSphereTriangles, facesInsideSpheres2d, newSphereId_oldSphereId_Vol,
						facesInsideSpheres, cCells, boundaryCells, cellMaterials, avgDiameter, porosity, timeMarker_1 );
		
		boost::tie(porePressure, poreVolumes_DEBUG, channelPressure, channel_shear, avgTemperatures_in_Bodies) = myTuple;
		
		if (isPerformanceProfilerON)
			timeMarker_1 = perfomanceProfiler("Solving Transport equations took", timeMarker_1);
		//*************************************************************************************************
	}
	// **************************************************************************************
	
	

	//*************************************************************************************************
	// If data is not being drawn at this moment, update it:
	if ( gridRemeshed || (engineIter % drawMaxIterToSkip == 0) )
	{
		std::unique_lock<std::mutex>	lock(draw_mutex, std::try_to_lock);
		bool							generateNewData = gridRemeshed ? true : false;
		bool							isLocked = false;;
		
		if (lock.owns_lock())
			isLocked = true;

		if (gridRemeshed) gridRemeshed = false;


		if ( (generateNewData || (engineIter % drawMaxIterToSkip == 0)) )
		{
			clearDRAWcontainers();

			chanConectionsDraw = refinedChannelConnections;
			chanProblemDraw = channelProblems;
			chanCentersDraw = channelCenters;
			chnPoresDraw = cPores;

			if (use_old)
			{
				for (Triang_2D::Face_iterator it = oldmT.faces_begin(); it != oldmT.faces_end(); it++)
					if (oldmT.classify(it, oldmT.get_alpha()) == oldmT.INTERIOR)
						trianDraw.insert(it);
			}
			else
			{
				for (Triang_2D::Face_iterator it = mT.faces_begin(); it != mT.faces_end(); it++)
					if (mT.classify(it, mT.get_alpha()) == mT.INTERIOR)
						trianDraw.insert(it);
			}

			for (std::set<std::pair<Face_handle_2D, Body::id_t> >::iterator it = facesInsideSpheres2d.begin(); it != facesInsideSpheres2d.end(); it++)
				facesInSpheresDraw.insert(std::pair<Face_handle_2D, Body::id_t>(it->first, it->second));

			for (int i = 0; i < (int)poreCenters.size(); i++)
				poreCentrDraw.push_back(poreCenters[i]);



			for (int i = 0; i < (int)pores.size(); i++)
				poreFacesDraw.push_back(*pores[i].begin());

			if (svr_IncludeEnergyEquation && ( (what_to_draw == Draw_Type::Energy) || (what_to_draw == Draw_Type::Temperature) ) )
			{
				for (int i = 0; i < (int)sphereCenters.size(); i++)
					cellCentrDraw.push_back(sphereCenters[i]);

				for (int i = 0; i < (int)facesInsideSpheres.size(); i++)
					poreFacesDraw.push_back(facesInsideSpheres[i]);
			}



			for (int i = 0; i < (int)contacts.size(); i++)
				sphereContactsDraw.push_back(contacts[i]);

			for (std::set<boost::tuple<Point_2D,int,Real, Point_2D,Point_2D,Point_2D,Face_handle_2D> >::iterator it = trianglesCenterPoreIdVolDraw_p1_p2_p3.begin(); it != trianglesCenterPoreIdVolDraw_p1_p2_p3.end(); it++)
				triangleCentersDraw.insert(boost::make_tuple(it->get<0>(), it->get<1>(), it->get<6>()));

			for (std::set<std::pair<Point_2D, Body::id_t > >::iterator it = centers_2d.begin(); it != centers_2d.end(); it++)
				centersDraw.insert(it->second);


			setColors_for_PoresAndCells(poreColorDraw, _dataExcCALC ,what_to_draw, isLocked );

			
			if (isPerformanceProfilerON)
				timeMarker_1 = perfomanceProfiler("Preparing data (after remeshing) to plot took", timeMarker_1);
		}
	}
	else
	{
		if (!isQuietMode)
			std::cerr << "\nINFO: Interface hasn't been refreshed.\n\n";
	}
	
	if (isPerformanceProfilerON)
		timeMarker_1 = perfomanceProfiler("Preparing data to plot took totally", timeMarker_1);
	//*************************************************************************************************
	
	
	
	
	//*************************************************************************************************
	// Transfer pressure and shear stress in fluid from CFD to DEM:
	if (porePressure.size() > 0 )
	{
		if (!isQuietMode)
			std::cerr << "\nINFO: Applying pressures ....\n";
		
		if (use_old)
			applyPorePressure(oldmT, porePressure, sphereNeighborsInsideOutside, channelPressure, channel_shear, false);
		else
			applyPorePressure(mT, porePressure, sphereNeighborsInsideOutside, channelPressure, channel_shear, false);
		
		if (!isQuietMode)
			std::cerr << "      Applying pressures has been finished.\n";
	}
	else
	{
		std::cerr << "\nCRITICAL ERROR: in this timestep THERE IS NO FLUID in the system.\n\n";
		stopRunningOnError();
	}
	
	
	if (svr_IncludeEnergyEquation)
	{
		if ( applyRadiusExpansion && (avgTemperatures_in_Bodies.size() > 0) )
		{
			if (!isQuietMode)
				std::cerr << "\nINFO: Applying temperatures ....\n";

			applyPoreTemperature(avgTemperatures_in_Bodies);

			if (!isQuietMode)
				std::cerr << "      Applying temperatures has been finished.\n";
		}
	}
	else
		std::cerr << "\nINFO: No temperatures to apply.\n";
	
	
	if (isPerformanceProfilerON)
		timeMarker_1 = perfomanceProfiler("Applying pressures to spheres took", timeMarker_1);
	//*************************************************************************************************
	

	if (debugFile.is_open()) debugFile.close();
	
	
	
	if (isPerformanceProfilerON)
		std::cerr << "\nINFO: Profiler timer has benn stopped\n";
	
	
	
	if (!isQuietMode)
	{
		std::cerr << "\nINFO: END OF TIME STEP NO.  " << engineIter << "\n";
		std::cerr << "--------------------------------------------------------------\n";
	}
	
	
	first = false;
}

} // end of namespace YADE




#ifdef YADE_OPENGL
 
#include<lib/opengl/OpenGLWrapper.hpp>
#include<lib/opengl/GLUtils.hpp>
#include<pkg/common/GLDrawFunctors.hpp>
#include<pkg/common/OpenGLRenderer.hpp>
#include<GL/glu.h>
 
 
namespace yade { // Cannot have #include directive inside.

CREATE_LOGGER(GlExtra_VPNengine);



bool GlExtra_VPNengine::isCenter(Face_handle_2D it )
{
	if (vpnDrawEngine)
	{
		if (vpnDrawEngine->facesInSpheresDraw.size() > 0)
		{
			std::map<Face_handle_2D, Body::id_t>::iterator found = vpnDrawEngine->facesInSpheresDraw.find( it );

			if (found == vpnDrawEngine->facesInSpheresDraw.end()) return false;

			return found->first == it;
		}
	}
	
	return false;
}



void GlExtra_VPNengine::render()
{
	if (!vpnDrawEngine)
	{
		BOOST_FOREACH(boost::shared_ptr<Engine> e, scene->engines)
		{
			vpnDrawEngine = boost::dynamic_pointer_cast<VPNengine>(e);
			
			if (vpnDrawEngine)
				break;
		}
	}



	if (!vpnDrawEngine)
	{
		LOG_ERROR("No VPNengine in O.engines, killing myself.");
		std::cerr << "CRITICAL ERROR: No VPNengine in O.engines, killing myself.\n";
		dead = true;
		
		return;
	}

	
	
	std::unique_lock<std::mutex>	draw_lock(vpnDrawEngine->draw_mutex);

	if (!draw_lock.owns_lock()) return;
	

	
	if (vpnDrawEngine->trianDraw.size() > 0)
	{
		if (drawPores_NO_LIGHT) { glDisable(GL_LIGHTING); }


		
		if ( (int)vpnDrawEngine->poreFacesDraw.size() > 0 )
		{
			if (vpnDrawEngine->poreFacesDraw.size() == vpnDrawEngine->poreColorDraw.size())
			{
				// ****************************************************************************
				// DRAW PRESSURE OR PHASE FRACTION IN PORES
				glBegin(GL_TRIANGLES);
				glNormal3d(0 , 0 , 1 ); // wektor noramlny wszystkich rysowanych trójkątów jest taki sam

				std::vector<Face_handle_2D>::iterator	cur_por_it  = vpnDrawEngine->poreFacesDraw.begin();
				std::vector<Face_handle_2D>::iterator	cur_por_end = vpnDrawEngine->poreFacesDraw.end();
				int										color_it    = 0;

				for ( ; cur_por_it != cur_por_end ; cur_por_it++ , color_it++ )
				{
					glColor3v(vpnDrawEngine->poreColorDraw[color_it]);
					// tutaj cur_por_it jest wskaxnikiem do zawartości kontenera, czyli ( cur_por_it-> ) jest typu std::set<Face_handle_2D>, a więc jako kontener ma begin() i end()
					Face_handle_2D currFace = *cur_por_it;

					for (int i_local = 0 ; i_local < 3 ; i_local++)
					{
						Point_2D p = currFace->vertex(i_local)->point();

						glVertex3d(p.x(),p.y(),0);
					}
				}

				glEnd();
			}
		}
		// ****************************************************************************



		if (drawPores_NO_LIGHT) { glEnable(GL_LIGHTING); };

		
		
		// ****************************************************************************
		// Draw triangles in spheres
		if (drawSphereTriangles)
		{
			if ((int)vpnDrawEngine->facesInSpheresDraw.size() > 0)
			{
				glBegin(GL_TRIANGLES);
				glNormal3d(0 , 0 , 1 ); // wektor noramlny wszystkich rysowanych trójkątów jest taki sam

				for ( std::map<Face_handle_2D, Body::id_t>::iterator it = vpnDrawEngine->facesInSpheresDraw.begin(); it != vpnDrawEngine->facesInSpheresDraw.end(); it++)
				{
					Face_handle_2D curr_face = it->first;

					glColor3v(drawSphereColor);

					for (int i_local = 0 ; i_local < 3 ; i_local++)
					{
						Point_2D p = curr_face->vertex(i_local)->point();

						glVertex3d(p.x(),p.y(),0);
					}
				}

				glEnd();
			}
		}
		// ****************************************************************************

		
		
		

		// ****************************************************************************
		if (drawContacts)
		{
			if ((int)vpnDrawEngine->sphereContactsDraw.size() > 0)
			{
				for (std::vector<Vector3r>::iterator it = vpnDrawEngine->sphereContactsDraw.begin() ; it!= vpnDrawEngine->sphereContactsDraw.end() ; it++ )
				{
					glColor3f(0.6,0.3,0.3);
					glPushMatrix();
					Vector3r& pos = *it;
					glTranslatev(pos);
					glutSolidSphere(contactMarkingRadius,6,6);
					glPopMatrix();
				}
			}
		}
		// ****************************************************************************


		
		

		// ****************************************************************************
		if (drawPoreCenters or drawPoreId)
		{
			if ((int)vpnDrawEngine->poreCentrDraw.size() > 0)
			{
				// poniżej tak zobiłem, żeby jednocześnie używać iterator, oraz mieć aktualny numerek pore_id
				Body::id_t pore_id=0;

				for (std::vector<Vector3r>::iterator it = vpnDrawEngine->poreCentrDraw.begin() ; it!= vpnDrawEngine->poreCentrDraw.end() ; it++ , pore_id++ )
				{
					Vector3r pos = *it;

					if (drawPoreCenters)
					{
						glColor3f(0,0,1);
						glPushMatrix();
						glTranslatev(pos);
						glutSolidSphere(contactMarkingRadius,4,4);
						glPopMatrix();
					}

					if (drawPoreId and (drawSelectedPoreId==-1 or drawSelectedPoreId==pore_id))
					{
						std::string str = "";

						pos.z() += contactMarkingRadius/50; // to po to, żeby literki nie były zasłonięte przez trójkąty

						if(drawPoreId)       str = str + "pore_id=" + boost::lexical_cast<std::string>(pore_id)                          + " ; ";

						// niech kolor tekstu to negatyw koloru pory
						Vector3r txtCol(Vector3r(1,1,1) /*-vpnDrawEngine->poreColorDraw[pore_id] */);

						glColor3v(txtCol);
						glDisable(GL_LIGHTING);
						glDisable(GL_DEPTH_TEST);
						GLUtils::GLDrawText(str,pos,txtCol);
						glEnable(GL_DEPTH_TEST);
						glEnable(GL_LIGHTING);
					}
				}
			}
		}
		// ****************************************************************************
		
		
		
		
		
		// ****************************************************************************
		if (drawCellCenters or drawCellId)
		{
			if ((int)vpnDrawEngine->cellCentrDraw.size() > 0)
			{
				// poniżej tak zobiłem, żeby jednocześnie używać iterator, oraz mieć aktualny numerek pore_id
				Body::id_t cell_id=0;

				for (std::vector<Vector3r>::iterator it = vpnDrawEngine->cellCentrDraw.begin() ; it!= vpnDrawEngine->cellCentrDraw.end() ; it++ , cell_id++ )
				{
					Vector3r pos = *it;

					if (drawPoreCenters)
					{
						glColor3f(0,0,1);
						glPushMatrix();
						glTranslatev(pos);
						glutSolidSphere(contactMarkingRadius,4,4);
						glPopMatrix();
					}

					if (drawCellId and (drawSelectedCellId==-1 or drawSelectedCellId==cell_id))
					{
						std::string str = "";

						pos.z() += contactMarkingRadius/50; // to po to, żeby literki nie były zasłonięte przez trójkąty

						if(drawCellId)       str = str + "cell_id=" + boost::lexical_cast<std::string>(cell_id)                          + " ; ";

						// niech kolor tekstu to negatyw koloru pory
						Vector3r txtCol(Vector3r(1,1,1) /*-vpnDrawEngine->poreColorDraw[pore_id] */);

						glColor3v(txtCol);
						glDisable(GL_LIGHTING);
						glDisable(GL_DEPTH_TEST);
						GLUtils::GLDrawText(str,pos,txtCol);
						glEnable(GL_DEPTH_TEST);
						glEnable(GL_LIGHTING);
					}
				}
			}
		}
		// ****************************************************************************
		
		



		// ****************************************************************************
		glEnable(GL_FLAT);
		glShadeModel(GL_FLAT);
		glColor3f(1,1,1);
		glLineWidth(lineThickness);

		if (drawLines)
		{
			glBegin(GL_LINES);

			if (vpnDrawEngine->trianDraw.size() > 0)
			{
				for (std::set<Face_handle_2D>::iterator it = vpnDrawEngine->trianDraw.begin(); it != vpnDrawEngine->trianDraw.end(); it++ )
				{
					/*if(not isCenter(it)) */
					if (drawLines)
					{
						Face_handle_2D currFace = *it;

						glColor3f(1,1,1);

						// Draw only pores outside spheres
						for (int i_local = 0 ; i_local < 3 ; i_local++)
						{
							Point_2D p1 = currFace->vertex( i_local     )->point();
							Point_2D p2 = currFace->vertex((i_local+1)%3)->point();

							glVertex3d(p1.x(),p1.y(),contactMarkingRadius/50);
							glVertex3d(p2.x(),p2.y(),contactMarkingRadius/50);
						}
					}
				}
			}

			glEnd();
		}
		// ****************************************************************************


		

		// ****************************************************************************
		if (drawLines_PoresOnly)
		{
			if ((int)vpnDrawEngine->triangleCentersDraw.size() > 0)
			{
				glBegin(GL_LINES);

				for (std::set<boost::tuple<Point_2D, int, Face_handle_2D> >::iterator it = vpnDrawEngine->triangleCentersDraw.begin(); it != vpnDrawEngine->triangleCentersDraw.end() ; it++)
				{
					Face_handle_2D currFace = it->get<2>();

					glColor3f(1,1,1);

					for (int i_local = 0 ; i_local < 3 ; i_local++)
					{
						Point_2D p1 = currFace->vertex( i_local     )->point();
						Point_2D p2 = currFace->vertex((i_local+1)%3)->point();

						glVertex3d(p1.x(),p1.y(),contactMarkingRadius/50);
						glVertex3d(p2.x(),p2.y(),contactMarkingRadius/50);
					}
				}

				glEnd();
			}
		}
		// ****************************************************************************



		
		// ****************************************************************************
		glLineWidth(lineThickness);
		// ****************************************************************************


		

		// ****************************************************************************
		if (drawSphereId)
		{
			if ((int)vpnDrawEngine->centersDraw.size() > 0)
			{
				for (std::set<Body::id_t>::iterator it = vpnDrawEngine->centersDraw.begin(); it != vpnDrawEngine->centersDraw.end(); it++)
				{
					if ( (drawSphereIdSelected == -1) || (drawSphereIdSelected == *it) )
					{
						Body::id_t id = *it;
						Vector3r& pos = ((*(scene->bodies))[id])->state->pos;
						std::string str = boost::lexical_cast<std::string>(id);
						Vector3r txtCol(1,1,1);

						glDisable(GL_LIGHTING);
						glDisable(GL_DEPTH_TEST);
						glColor3v(txtCol);
						GLUtils::GLDrawText(str,pos,txtCol);
						glEnable(GL_LIGHTING);
						glEnable(GL_DEPTH_TEST);
					}
				}
			}
		}
		// ****************************************************************************


		

		// ****************************************************************************
		if (drawChannels || drawChannelsFlowPath)
		{
			if ((int)vpnDrawEngine->chanConectionsDraw.size() > 0)
			{
				int ch_id=0;

				for (std::vector<boost::tuple<int,int,Body::id_t,Body::id_t,bool/* między trójkątami */,Real /* pcWidth */, Real /* pcLen */, Vector3r /*ch_start */, Vector3r /* ch_end */> >::iterator ch_it = vpnDrawEngine->chanConectionsDraw.begin()
					; ch_it != vpnDrawEngine->chanConectionsDraw.end() ; ch_it++ , ch_id++ )
				{
					bool drawChannel = false;
					bool drawText = false;

					if (drawChannelsFlowPath && (vpnDrawEngine->allChannelsOnPaths.size() > 0) )
					{
						if ( (drawChannelSelected == -1) && (vpnDrawEngine->allChannelsOnPaths.find(ch_id) != vpnDrawEngine->allChannelsOnPaths.end()) )
						{
							drawChannel = true;
							drawText = true;
						}
						else if ( (drawChannelSelected == ch_id) && (vpnDrawEngine->allChannelsOnPaths.find(ch_id) != vpnDrawEngine->allChannelsOnPaths.end()) )
						{
							drawChannel = true;
							drawText = true;
						}
						else if ( (drawChannelSelected == -2) && (vpnDrawEngine->allChannelsOnPaths.find(ch_id) != vpnDrawEngine->allChannelsOnPaths.end()) )
						{
							drawChannel = true;
							drawText = false;
						}
						else
						{
							drawChannel = false;
							drawText = false;
						}
					}
					else if (drawChannels)
					{
						if (drawChannelSelected == -1)
						{
							drawChannel = true;
							drawText = true;
						}
						else if (drawChannelSelected == ch_id)
						{
							drawChannel = true;
							drawText = true;
						}
						else if (drawChannelSelected == -2)
						{
							drawChannel = true;
							drawText = false;
						}
						else
						{
							drawChannel = false;
							drawText = false;
						}
					}

					if (drawText)
					{
						std::string str("");

						if ((ch_it->get<4>() == false))
						{
							str = "ch_S2S=" + boost::lexical_cast<std::string>(ch_id) + ";p_ids=(";
							str = str      + boost::lexical_cast<std::string>(ch_it->get<0>()) + "," + boost::lexical_cast<std::string>(ch_it->get<1>()) +") sph=(";
							str = str      + boost::lexical_cast<std::string>(ch_it->get<2>()) + "," + boost::lexical_cast<std::string>(ch_it->get<3>()) +")";
						}
						else
						{
							str = "ch_T2T=" + boost::lexical_cast<std::string>(ch_id) + ";p_ids=(";
							str = str      + boost::lexical_cast<std::string>(ch_it->get<0>()) + "," + boost::lexical_cast<std::string>(ch_it->get<1>()) +") width,len=";
							str = str      + boost::lexical_cast<std::string>(ch_it->get<5>()) + "," + boost::lexical_cast<std::string>(ch_it->get<6>()) +")";
						}

						glDisable(GL_LIGHTING);
						glDisable(GL_DEPTH_TEST);
						Vector3r col = vpnDrawEngine->chanProblemDraw[ch_id] ? Vector3r(1,0,0) : Vector3r(1,1,1);
						GLUtils::GLDrawText(str,vpnDrawEngine->chanCentersDraw[ch_id],col);
						glEnable(GL_LIGHTING);
						glEnable(GL_DEPTH_TEST);
					}


					if ( drawChannel)
					{
						// jeszcze narusyję kreskę łączącą te dwa pory
						Face_handle_2D f1 = vpnDrawEngine->poreFacesDraw[ch_it->get<0>()];
						Face_handle_2D f2 = vpnDrawEngine->poreFacesDraw[ch_it->get<1>()];
						K::Triangle_2 triangle1(f1->vertex(0)->point(),f1->vertex(1)->point(),f1->vertex(2)->point());
						K::Triangle_2 triangle2(f2->vertex(0)->point(),f2->vertex(1)->point(),f2->vertex(2)->point());
						Point_2D ctr1 = CGAL::centroid(triangle1);
						Point_2D ctr2 = CGAL::centroid(triangle2);

						glColor3f(1,0.5,0.5);

						if ((ch_it->get<4>() == false)) { glColor3f(0.5,1.0,0.5);}

						glLineWidth(lineThickness+2);

						glBegin(GL_LINES);
						glVertex3d(ctr1.x(),ctr1.y(),contactMarkingRadius/50);
						glVertex3d(ctr2.x(),ctr2.y(),contactMarkingRadius/50);
						glEnd();

						glLineWidth(lineThickness);
					}
				}
			}
		}
		// ****************************************************************************


		

		// ****************************************************************************
		if ( drawPoreTriangles )
		{
			if ((int)vpnDrawEngine->triangleCentersDraw.size() > 0)
			{
				for (std::set<boost::tuple<Point_2D, int, Face_handle_2D> >::iterator it = vpnDrawEngine->triangleCentersDraw.begin(); it != vpnDrawEngine->triangleCentersDraw.end() ; it++)
				{
					Vector3r col = Vector3r(1,1,1);


					if (drawPoreTriangles)
					{
						std::string str = boost::lexical_cast<std::string>(it->get<1>());

						glDisable(GL_LIGHTING);
						glDisable(GL_DEPTH_TEST);
						Vector3r pos(it->get<0>().x() , it->get<0>().y() , contactMarkingRadius/50);
						GLUtils::GLDrawText(str,pos,col);
						glEnable(GL_LIGHTING);
						glEnable(GL_DEPTH_TEST);
					}
				}
			}
		}
		// ****************************************************************************

		


		// ****************************************************************************
		// Draw circumference of the specimen
		if (drawCicrcumfrence)
		{
			if (vpnDrawEngine->chnPoresDraw.size() > 0)
			{
				glBegin(GL_TRIANGLES);
				glNormal3d(0 , 0 , 1 ); // wektor noramlny wszystkich rysowanych trójkątów jest taki sam;

				for (std::map<int, short int>::iterator it = vpnDrawEngine->chnPoresDraw.begin(); it != vpnDrawEngine->chnPoresDraw.end(); it++)
				{
					int porID = it->first;

					if (porID >= (int)vpnDrawEngine->poreFacesDraw.size()) continue;

					Face_handle_2D curr_face = vpnDrawEngine->poreFacesDraw[porID];

					if (curr_face != NULL)
					{
						glColor3v(drawCircPoreColor);

						for (int i_local = 0 ; i_local < 3 ; i_local++)
						{
							Point_2D p = curr_face->vertex(i_local)->point();

							glVertex3d(p.x(),p.y(),0);
						}
					}
					else
						std::cerr << "WARNING: There is no such a pore face handle in circumference to draw (" << porID << ")\n";
				}

				glEnd();
			}
			else
				std::cerr << "INFO: There is no circumference pores to draw\n";

		}
		// ****************************************************************************
	}
}

} // end of namespace YADE

#endif
