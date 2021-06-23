/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */

/* 
 * File:   meshGenerator.cpp
 * Author: mkrzacze
 * 
 * Created on June 23, 2021, 7:10 AM
 */

#include <pkg/VPN_dem-cfd/engine/meshGenerator.hpp>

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

	
YADE_PLUGIN((meshGenerator));
CREATE_LOGGER(meshGenerator);



meshGenerator::~meshGenerator()
{
}


bool meshGenerator::pointInSphere(Vector3r spherePos, Real sphereRad, Vector3r point)
{
	bool		isInSphere = false;
	Vector3r	difference = spherePos - point;
	Real		distance = fabs(difference.norm())*0.99999;
  
  
	if (distance <= sphereRad)
		isInSphere = true;
	
  return isInSphere;
}



void meshGenerator::determineContacts_part_I(
										Scene*											scene
										, std::set<std::pair<Body::id_t,Body::id_t> >&	cracksSetOfAllInteractionsEver
										, std::set<std::pair<Body::id_t,Body::id_t> >&	cracksSetOfCurrentInteractions)
{
	// Determine contacts between spheres: PART I
	for (const auto& I : *scene->interactions)
	{
		//if (!I->isReal()) continue;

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
}



void meshGenerator::determineContacts_part_II(
										Scene*																										scene
										, std::set<std::pair<Body::id_t,Body::id_t> >&																cracksSetOfAllInteractionsEver
										, std::set<std::pair<Body::id_t,Body::id_t> >&																cracksSetOfCurrentInteractions
										, std::vector<Vector3r>&																					contacts
										, std::map<Body::id_t, std::set< boost::tuple<Point_2D, Real /* r1 */, Real /* r2*/, Real /* d */, Body::id_t /* id2 */ > > >&	all_contacts_for_some_sphere_id
										, std::multimap< Body::id_t, Body::id_t>&																	contactsList
										, bool																										first
										, bool																										writeSpheresContacts)
{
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

			all_contacts_for_some_sphere_id[id1].insert(boost::make_tuple(Point_2D(contact.x(),contact.y()),r1,r2,len,id2));
			all_contacts_for_some_sphere_id[id2].insert(boost::make_tuple(Point_2D(contact.x(),contact.y()),r2,r1,len,id1));
		}
	}
}



void meshGenerator::drawCircles(
										Scene*																										scene
										, std::map<Body::id_t, std::tuple<Real, Real, Real, Real>>&													cellMaterials
										, bool																										first
										, bool																										writeSpheresContacts
										, Real&																										maxSphereRadius
										, std::map< Body::id_t, std::pair< Vector3r, Real > >&														spheresList
										, Real&																										avgDiameter
										, int&																										countSpheres
										, Real&																										minRadius
										, std::map<Body::id_t, std::set< boost::tuple<Point_2D, Real /* r1 */, Real /* r2*/, Real /* d */, Body::id_t /* id2 */ > > >&	all_contacts_for_some_sphere_id
										, std::vector<Point_2D>&																					points_2d
										, std::map<Body::id_t , std::vector<Point_2D> >&															all_points_around_some_sphere_id
										, int&																										noOutOfBox
										, std::set<std::pair<Point_2D, Body::id_t > >&																centers_2d
										, Real																										angleInc
										, Real																										BB_x_min
										, Real																										BB_x_max
										, Real																										BB_y_min
										, Real																										BB_y_max)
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
	maxSphereRadius = -1e20;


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
				for (std::set< boost::tuple<Point_2D, Real /* r1 */, Real /* r2*/, Real /* d */, Body::id_t /* id2 */ > >::iterator contact_it = all_contacts_for_some_sphere_id[id].begin()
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




void meshGenerator::drawCircles_v1(
										Scene*																										scene
										, std::map<Body::id_t, std::tuple<Real, Real, Real, Real>>&													cellMaterials
										, bool																										first
										, bool																										writeSpheresContacts
										, Real&																										maxSphereRadius
										, std::map< Body::id_t, std::pair< Vector3r, Real > >&														spheresList
										, Real&																										avgDiameter
										, int&																										countSpheres
										, Real&																										minRadius
										, std::map<Body::id_t, std::set< boost::tuple<Point_2D, Real /* r1 */, Real /* r2*/, Real /* d */, Body::id_t /* id2 */ > > >&	all_contacts_for_some_sphere_id
										, std::vector<Point_2D>&																					points_2d
										, std::map<Body::id_t , std::vector<Point_2D> >&															all_points_around_some_sphere_id
										, int&																										noOutOfBox
										, std::set<std::pair<Point_2D, Body::id_t > >&																centers_2d
										, Real																										angleInc
										, Real																										BB_x_min
										, Real																										BB_x_max
										, Real																										BB_y_min
										, Real																										BB_y_max)
{
	long size = scene->bodies->size();
	long bid = 0;

	// PRIVATE IN PARALLEL MODE
	Body::id_t			id;
	Vector3r			pos;
	Vector3r			pos2;
	const Sphere*		s;
	const Sphere*		s2;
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
	maxSphereRadius = -1e20;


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
				for (std::set< boost::tuple<Point_2D, Real /* r1 */, Real /* r2*/, Real /* d */, Body::id_t /* id2 */ > >::iterator contact_it = all_contacts_for_some_sphere_id[id].begin()
				  ; contact_it != all_contacts_for_some_sphere_id[id].end()
				  ; contact_it++ )
				{
					std::cerr << "---------- DEBUG:    Analiza kontaktów kulki  id1 = " << id << "\n";
					Body::id_t					id2 = contact_it->get<4>();
					const shared_ptr<Body>&		b2(scene->bodies->operator [](id2));
					Real						radius = 0.0;
					
					if (!b2) continue;
					
					s2 = dynamic_cast<Sphere*>(b2->shape.get());
					
					if (!s2) continue;
					
					pos2 = b2->state->pos;
					radius = s2->radius;
					
					contactP = contact_it->get<0>();
					contact = Vector3r(contactP.x(), contactP.y() ,0);
					rel_cont = contact - pos;
					dot_prod = rel_cont.dot(rel_point_on_circle);

					std::cerr << "---------- DEBUG:    Przed próbą rozpoznania kontaktu pomiędzy kulkami   id1 = " << id << ",   id2 = " << id2 << "\n";
					if ( pointInSphere(pos, r, rel_point_on_circle) && pointInSphere(pos2, radius, rel_point_on_circle) )
					//if ( dot_prod > 0 )
					{ 
						std::cerr << "---------- DEBUG:    Rozpoznał wstępnie kontak pomiędzy kulkami   id1 = " << id << ",   id2 = " << id2 << "\n";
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
							std::cerr << "---------- DEBUG:    Rozpoznał prawdziwy kontak pomiędzy kulkami   id1 = " << id << ",   id2 = " << id2 << "\n";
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
					else
						std::cerr << "---------- DEBUG:    Kontak nie rozpoznany pomiędzy kulkami   id1 = " << id << ",   id2 = " << id2 << "\n";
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



void meshGenerator::addContactPoints(
										std::vector<Vector3r>&																						contacts
										, std::vector<Point_2D>																						points_2d
										, int&																										noOutOfBox
										, Real																										BB_x_min
										, Real																										BB_x_max
										, Real																										BB_y_min
										, Real																										BB_y_max
										, Real																										minRadius
										, Real																										angleInc)
{
	Real	minDistCheckSq = std::pow( angleInc * minRadius / 3.0 , 2.0);
	
	
	for (std::vector<Vector3r>::iterator it=contacts.begin() ; it!=contacts.end() ; it++ )
	{
		bool add_this = true;

		for (std::vector<Point_2D>::iterator it2 = points_2d.begin() ; it2 != points_2d.end() ; it2++)
		{
			Real distSq = std::pow(it2->x() - it->x() , 2.0) + std::pow(it2->y() - it->y() , 2.0);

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
}

} // end of namespace YADE