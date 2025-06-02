import os
from yade import mpy as mp

### example to test the hydrodynamic forces and correct OF-YADE coupling  ###



parallelYade=False
numProcOF=2
NSTEPS=100000000

compFricCoef = 0.00 # initial contact friction during the confining phase
finalFricCoef = 0.47 # contact friction during the deviatoric loading
wallFricCoef = 0.19 # contact friction during the deviatoric loading
densitySpheres = 2178
rhoF=1167
g = 9.81

young=6.3e6
poissonR=0.3
viscosityF=0.0291
L_tank = 0.04
W = 0.08
H = 0.40
Radius=L_tank/20.
#Radius=3.84e-3/2.
porosity=0.2
saveVTK=10000
mx = Vector3(L_tank,W,H)
mn = Vector3(0, 0 ,0)
mnSph = Vector3(L_tank, W, H*0.4)

O.materials.append(FrictMat(young=young,poisson=poissonR,frictionAngle=compFricCoef,density=densitySpheres,label='spheres'))
O.materials.append(FrictMat(young=young,poisson=poissonR,frictionAngle=wallFricCoef,density=0,label='walls'))

# O.materials.append(ViscElMat(en=restitCoef, et=1., young=young, poisson=poissonR, density=densitySpheres, frictionAngle=compFricCoef, label='spheres'))
# O.materials.append(ViscElMat(en=restitCoef, et=1., young=young, poisson=poissonR, density=0, frictionAngle=wallFricCoef, label='walls'))

walls = aabbWalls([mn, mx], thickness=0,material='walls')
wallIds = O.bodies.append(walls)

sp = pack.SpherePack()
sp.makeCloud(mn, mnSph, rMean=Radius, rRelFuzz=0.01,periodic=False,num=600)  #"seed" make the "random" generation always the same
sp.toSimulation(material='spheres')


sphereIDs = [b.id for b in O.bodies if type(b.shape) == Sphere]


print ("Numer of particles:", len(sphereIDs))


fluidCoupling = FoamCoupling()
fluidCoupling.couplingModeParallel = parallelYade
fluidCoupling.isGaussianInterp = True
fluidCoupling.rangeCell = 2

'''The yade specific (icoFoamYade, pimpleFoamYade) OpenFOAM solver can be found in $FOAM_USER_APPBIN, (
# full path here, the scond argument, 2 is the number of FoamProcs. '''
# fluidCoupling.SetOpenFoamSolver(os.environ.get('FOAM_USER_APPBIN')+'/icoFoamYade', 2)
# it also work without path after sourcing OFoam's bashrc
fluidCoupling.SetOpenFoamSolver("pimpleFoamYade", numProcOF)


newton=NewtonIntegrator(gravity=(-0,-0,-g),damping=0.5)

O.engines=[
 ForceResetter(),
 InsertionSortCollider([Bo1_Sphere_Aabb(), Bo1_Box_Aabb()], label='collider', allowBiggerThanPeriod=True),
 InteractionLoop(
  [Ig2_Sphere_Sphere_ScGeom(),Ig2_Box_Sphere_ScGeom(), Ig2_Wall_Sphere_ScGeom()],
  [Ip2_FrictMat_FrictMat_FrictPhys()],
  [Law2_ScGeom_FrictPhys_CundallStrack()],label="iloop"
 ),
        GlobalStiffnessTimeStepper(timestepSafetyCoefficient=0.1, timeStepUpdateInterval=1, parallelMode=parallelYade, label="ts"),
        fluidCoupling,  #to be called after timestepper
        newton,
        VTKRecorder(fileName='spheres/3d-vtk-', recorders=['spheres','boxes'], parallelMode=parallelYade, iterPeriod=saveVTK)]


collider.verletDist = 0.0075
mp.YADE_TIMING = False
mp.FLUID_COUPLING = True
mp.VERBOSE_OUTPUT = False
mp.USE_CPP_INTERS = True
mp.ERASE_REMOTE_MASTER = True
mp.REALLOC_FREQUENCY = 0
mp.fluidBodies = sphereIDs
#mp.commSplit = True
mp.DOMAIN_DECOMPOSITION = True


mp.mpirun(NSTEPS)
mp.mprint("RUN FINISH")
exit() 
