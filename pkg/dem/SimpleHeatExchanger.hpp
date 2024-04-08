// 2023 © Karol Brzeziński <karol.brze@gmail.com>
#pragma once
#include <core/Scene.hpp>
#include <pkg/common/PeriodicEngines.hpp>


namespace yade { // Cannot have #include directive inside.

class SimpleHeatExchanger : public PeriodicEngine {
private:

	void  init();
	void  energyFlow();
	void  energyFlowOneInteraction(Body::id_t id1, Body::id_t id2, Real A);
	void  updateTemp(); 
	void  updateColors();
	long unsigned int previousNumberOfBodies = 0;
	Real contactArea(Real r1, Real r2, Real penetrationDepth);//Provide radii of both spheres. If one of the radii is 0.0, assume that sphere is contacting facet.
	std::map<Body::id_t, long> bodyIdtoPosition;// maps the body id to its position in vector
	std::map<Body::id_t, vector<long>> clumpIdtoPosition;// maps the clump id to its positions in vector
	Real dTime = 0;//virtual time since last run
	Real lastTime = 0;//virtual time of last run (I know that there is virtLast property of periodic engine, but it is apparently equal to scene->time during the action().


public:
	void action() override;
	void addRealBody(Body::id_t bId, Real L_, Real T_ = 273.15, Real cap_ = 449., Real cond_ = 3.0 );
	void addBody(Body::id_t bId, Body::id_t cId, Real mass_, Real L_, Real T_ = 273.15, Real cap_ = 449., Real cond_ = 3.0, bool Real_ = true );
	void addAllBodiesFromSimulation(Real T_ = 273.15, Real cap_ = 449., Real cond_ = 3.0 );// Add all bodies from simulation assume L = sphere radius for spheres, 0 otherwise
	void addRealBodies(vector<Body::id_t> bodyIds_,  vector<Real> vectL_, Real T_ = 273.15, Real cap_ = 449., Real cond_ = 3.0);// 
	// clang-format off
		YADE_CLASS_BASE_DOC_ATTRS_CTOR_PY(SimpleHeatExchanger,PeriodicEngine,"Description...",//_PY required to make methods accesible
		((vector<Real>,mass,,,"Mass of this body twin."))
		((vector<Real>,L,,,"Characteristics length of the body (e.g. radius in case of spheres or zero in case of constant-temperature bodies (e.g. the ones without mass)."))
		((vector<Real>,T,,,"T - temperature in [K]."))
		((vector<Real>,cap,,,"Specific heat capacity [J/(kg*K)] (449 is value for granite)."))
		((vector<Real>,cond,,,"An analog of heat conductivity but the unit is not [W/(m*K)] but [W/(m^2*K)] - need to be found by callibration."))
		((vector<Body::id_t>,bodyIds,,,"Ids of bodies (actual bodies and dummyBodies). It is recommended to use negative values for dummy bodies so it is not mixed with real bodies."))
		((vector<bool>,bodyReal,,,"If true, body is real, else is dummyBody."))
		((vector<Real>,bodyEth,,Attr::readonly,"Thermal energy of body. Note it is here for reading purposes only, but I leave it for development phase.."))
		((vector<Body::id_t>,clumpIds,,,"ClumpId of this body twin."))
		((vector<Real>,dummyIntA,,,"Areas of interactions."))
		((vector<Body::id_t>,dummyIntId1,,,"Id1 of interactions."))
		((vector<Body::id_t>,dummyIntId2,,,"Id2 of interactions."))
		((bool,onlyDummyInt,false,,"If true, the heat is exchanged only via dummy interactions."))
		((vector<Real>,test,,,"For testing purposes, this vector is initialized with some numbers based on bodyId and ClumpId."))
		((int,mask,-1,,"Heat flows between only those real interactions that connect bodies with given mask. If mask equals -1, consider heat flow between all bodies that share real interactions. "))
		((Real,overWriteContactArea,-1,,"If positive number is given - overwrites area of all real interactions with this number."))
		((Real,minT,273.15,,"Minimum temperature for color scale."))
		((Real,maxT,,,"Maximum temperature for color scale."))
        ((bool,colorize,true,,"Whether color of bodies should be updated based on the temperature."))  
		((bool,needsInit,true,,"Should be set to true if setup changes, so the the bodyEth is initialized. Authomatically turns true if number of bodies changes."))
		((bool,heatPipeConcept,true,,"If true, takes into account body dimension L. In such a case, two bodies with L=0 cannot exchange heat. Otherwise, body dimension L is ignored. Also, conductivity is not averaged but set as minimum of two. This approach is recommended for the case where contact heat transfer is bottleneck for the heat flow."))
		((Real,facetThickness,-1,,"If negavitve, prescribe use 'L' for all interactions (normal behavior). Otherwise, prescribe 'facetThickness' instead of 'L' for facet-nonfacet bodies (and still 'L' between facets)."))
			,//this comma after all the params
			/*ctor*/,
		.def("addRealBody",&SimpleHeatExchanger::addRealBody,"Simplified adding of the real body, since some of the properties are taken from body information.")// makes the method accesible in python
		.def("addBody",&SimpleHeatExchanger::addBody,"Simplified adding of the any body (ral or dummy).")
		.def("addAllBodiesFromSimulation",&SimpleHeatExchanger::addAllBodiesFromSimulation,"Add all bodies from simulation assume L = sphere radius for spheres, 0 otherwise.")
		.def("addRealBodies",&SimpleHeatExchanger::addRealBodies,"Add real bodies from simulation lists of ids and L need to be provided.")
		);
	// clang-format on
	DECLARE_LOGGER;
};
REGISTER_SERIALIZABLE(SimpleHeatExchanger);




} // namespace yade
