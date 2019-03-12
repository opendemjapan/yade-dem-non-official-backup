// *  Deepak kn : deepak.kunhappan@3sr-grenoble.fr; deepak.kn1990@gmail.com
#ifdef YADE_FOAM 
#include <mpi.h>
#include "yadeFoamCoupling.hpp" 

CREATE_LOGGER(yadeFoamCoupling); 
YADE_PLUGIN((yadeFoamCoupling)); 

yadeFoamCoupling::~yadeFoamCoupling(){}


void yadeFoamCoupling::initMPI() {

  //modify for YADE-MPI, 
  
  int threads; 
  MPI_Init_thread(0,0,MPI_THREAD_SINGLE,&threads); 
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  std::cout  << "myrank = " << rank << std::endl;  
  MPI_Comm_size(MPI_COMM_WORLD, &commSize);
  std::cout << "commSize = " << commSize << endl;  
  int color = 2; //Foam uses 1  
  MPI_Comm yadeComm; // dummy communicator; 
  MPI_Comm_split(MPI_COMM_WORLD,color,rank,&yadeComm);

}


void yadeFoamCoupling::setNumParticles(int np){
  
  numParticles = np;
  bodyList.assign(numParticles, -1); 
  particleData.assign(numParticles*10, 1e-19); // because 10 doubles for each sphere; 
  procList.assign(numParticles, -1); 
  hydroForce.assign(numParticles*6, 1e-19); // 3 force, 3 torque 
  castNumParticle(numParticles); 
} 

void yadeFoamCoupling::setIdList(const boost::python::list& alist) {

  for (unsigned int i=0; i != bodyList.capacity(); ++i){
    bodyList[i] = boost::python::extract<int> (alist[i]); 
  }   

}


void yadeFoamCoupling::castParticle() {

  shared_ptr<Scene> aScene = Omega::instance().getScene(); 
#pragma omp parallel  
  for (unsigned int i=0; i != bodyList.capacity(); ++i)
  {
    const Body* b = (*aScene -> bodies)[bodyList[i]].get(); 
    if ( aScene-> isPeriodic){
      Vector3r pos = aScene->cell->wrapPt( b->state->pos); 
      particleData[i*10] = pos[0]; 
      particleData[i*10+1] = pos[1]; 
      particleData[i*10+2] = pos[2]; 
    }

    particleData[i*10] = b->state->pos[0]; 
    particleData[i*10+1] = b->state->pos[1]; 
    particleData[i*10+2] = b->state->pos[2]; 
    particleData[i*10+3] = b->state->vel[0]; 
    particleData[i*10+4] = b->state->vel[1]; 
    particleData[i*10+5] = b->state->vel[2]; 
    particleData[i*10+6] = b->state->angVel[0]; 
    particleData[i*10+7] = b->state->angVel[1]; 
    particleData[i*10+8] = b->state->angVel[2]; 
    shared_ptr<Sphere> s = YADE_PTR_DYN_CAST<Sphere>(b->shape); 
    particleData[i*10+9] = s->radius; 
  } 

  MPI_Bcast(&particleData.front(), particleData.capacity(), MPI_DOUBLE, rank, MPI_COMM_WORLD); 

}


void yadeFoamCoupling::castNumParticle(int value) {
  MPI_Bcast(&value, 1, MPI_INT, rank, MPI_COMM_WORLD); 

}


void yadeFoamCoupling::updateProcList()
{
  for (unsigned int i=0; i != bodyList.capacity(); ++i) 
  {
     int dummy_val = -5; 
     MPI_Allreduce(&dummy_val,&procList[i],1,MPI_INT, MPI_MAX, MPI_COMM_WORLD);
     if (procList[i] < 0 )  std::cout << "Particle not found in FOAM " << std::endl; 
   } 
} 

void yadeFoamCoupling::recvHydroForce() {

  for (unsigned int i=0; i!= procList.capacity(); ++i) {
    int recvFrom = procList[i]; 
    for (unsigned int j=0; j != 6; ++j) {
     MPI_Recv(&hydroForce[6*i+j],1,MPI_DOUBLE,recvFrom,sendTag,MPI_COMM_WORLD,&status); }
   }
}

void yadeFoamCoupling::setHydroForce() {


    shared_ptr<Scene> aScene = Omega::instance().getScene(); 

#pragma omp parallel for collapse(1)
    for (unsigned int i=0; i < bodyList.capacity(); ++i) {
       const Vector3r& fx=Vector3r(hydroForce[6*i], hydroForce[6*i+1], hydroForce[6*i+2]); 
       const Vector3r& tx=Vector3r(hydroForce[6*i+3], hydroForce[6*i+4], hydroForce[6*i+5]);
       aScene->forces.addForce(bodyList[i], fx); 
       aScene->forces.addTorque(bodyList[i], tx);
  }

}

void yadeFoamCoupling::resetProcList() { 
   int capacity = procList.capacity(); 
   procList.assign(capacity, -1); 
}

void yadeFoamCoupling::runCoupling() {

    castParticle(); 
    updateProcList(); 
    recvHydroForce(); 
}

void yadeFoamCoupling::killMPI() {
  MPI_Finalize(); 
}



#endif

