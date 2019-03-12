// YADE-OpenFOAM coupling module, Deepak kn  deepak.kunhappan@3sr-grenoble.fr/deepak.kn1990@gmail.com
#ifdef YADE_FOAM

#pragma once 

#include <core/Scene.hpp> 
#include <core/Body.hpp>
#include <core/Omega.hpp>
#include <pkg/common/Sphere.hpp> 
#include <vector> 
#include <core/InteractionContainer.hpp> // for pairwise hydro interaction (to be implemented) 
#include <lib/serialization/Serializable.hpp>


class yadeFoamCoupling : public Serializable{


  private:
    // some variables for MPI_Send/Recv 
    const int sendTag=500;  
    MPI_Status status; 
    int rank, commSize; 


  public: 
    
    void initMPI(); 
    void setNumParticles(int); 
    void setIdList(const boost::python::list& );  
    void killMPI(); 
    void updateProcList();
    void castParticle();
    void castNumParticle(int); 
    void resetProcList(); 
    void recvHydroForce(); 
    void setHydroForce(); 
    void runCoupling(); 
    virtual ~yadeFoamCoupling(); 
    std::vector<int> bodyList; 
    std::vector<double> hydroForce; 
    std::vector<double> particleData;
    std::vector<int>  procList;
    
    YADE_CLASS_BASE_DOC_ATTRS_INIT_CTOR_PY(yadeFoamCoupling,Serializable,"desciption here", 
    ((int,numParticles,1, , "number of particles in coupling."))
    ((double,particleDensity,1, , "particle Density")) 
    ((double,fluidDensity,1, ,"fluidDensity")) 
    ,
    ,
    ,
    .def("setIdList", &yadeFoamCoupling::setIdList,boost::python::arg("bodyIdlist"), "list of body ids in hydroForce coupling")
    .def("initMPI", &yadeFoamCoupling::initMPI, "Initiallize MPI communicator for coupling. Should be called at the beginning of the script.")
    .def("killMPI", &yadeFoamCoupling::killMPI, "Destroy MPI, to be called at the end of the simulation")
    .def("setHydroForce", &yadeFoamCoupling::setHydroForce, "Apply hydrodynamic force on particles. Called by runCoupling")
    .def("setNumParticles",&yadeFoamCoupling::setNumParticles,boost::python::arg("numparticles"),"number of particles in coupling")
    .def("runCoupling",&yadeFoamCoupling::runCoupling,"Run the coupling.")
    )
    DECLARE_LOGGER; 
}; 
REGISTER_SERIALIZABLE(yadeFoamCoupling); 

#endif  
