import os
from yade import mpy as mp

### example to test the hydrodynamic forces and correct OF-YADE coupling  ###

compFricCoef = 0.0 # initial contact friction during the confining phase
finalFricCoef = 0.47 # contact friction during the deviatoric loading
wallFricCoef = 0.19 # contact friction during the deviatoric loading
densitySpheres = 2000
g = 9.81

parallelYade=False
numProcOF=2

young=6.3e4
poissonR=0.5
L = 0.05
H = 0.06
W = 0.05

Radius=0.001
porosity=0.6
restitCoef=0.91

NSTEPS = 10000000
saveVTK=100

mx = Vector3(L,W,H)
mn = Vector3(0., 0. ,Radius*2)
mnSph = Vector3(L, W, H*0.7)

O.materials.append(FrictMat(young=young,poisson=poissonR,frictionAngle=compFricCoef,density=densitySpheres,label='spheres'))
O.materials.append(FrictMat(young=young,poisson=poissonR,frictionAngle=wallFricCoef,density=0,label='walls'))

#wallsLockId = O.bodies.append(box(center= (L_tank, H/2.,W/2.),extents=(0,H*1,1.2*W),fixed=True,wire=False,color = (1.,0.,0.),material='walls'))
#wallsBottomId = O.bodies.append(box(center= (L/2., W/2.,0),extents=(L*1.2,1.2*W,0),fixed=True,wire=False,color = (1.,0.,0.),material='walls'))

walls = aabbWalls([mn, mnSph], thickness=0,material='walls')
wallIds = O.bodies.append(walls)

sp = pack.SpherePack()

sp.makeCloud(mn, mnSph, rMean=Radius, rRelFuzz=0.01,periodic=False,num=4000)  #"seed" make the "random" generation always the same
sp.toSimulation(material='spheres')



sphereIDs = [b.id for b in O.bodies if type(b.shape) == Sphere]


print ("Numer of particles:", len(O.bodies))


fluidCoupling = FoamCoupling()
fluidCoupling.couplingModeParallel = parallelYade
fluidCoupling.isGaussianInterp = True
fluidCoupling.rangeCell =2

#use pimpleFoamYade for gaussianInterp (only in serial mode)
sphereIDs = [b.id for b in O.bodies if type(b.shape) == Sphere]


'''The yade specific (icoFoamYade, pimpleFoamYade) OpenFOAM solver can be found in $FOAM_USER_APPBIN, (
# full path here, the scond argument, 2 is the number of FoamProcs. '''
# fluidCoupling.SetOpenFoamSolver(os.environ.get('FOAM_USER_APPBIN')+'/icoFoamYade', 2)
# it also work without path after sourcing OFoam's bashrc
fluidCoupling.SetOpenFoamSolver("pimpleFoamYade", numProcOF)


with open('data.txt', 'a') as f:
            f.write("Time" + " " +"velocity"  + " " +"position" +  "\n")
            f.close


def saveData():
    for b in O.bodies:
        if type(b.shape) == Sphere:
                with open('data.txt', 'a') as f:
                            f.write(str(O.time) + " "+ str(b.state.vel[2]) + " " +str(b.state.pos[2]) +  "\n")
                            f.close
    return



newton=NewtonIntegrator(gravity=(-0,-0,-g),damping=0.4)

O.engines=[
 ForceResetter(),
 InsertionSortCollider([Bo1_Sphere_Aabb(), Bo1_Box_Aabb()], label='collider', allowBiggerThanPeriod=True),
 InteractionLoop(
  [Ig2_Sphere_Sphere_ScGeom(),Ig2_Box_Sphere_ScGeom(), Ig2_Wall_Sphere_ScGeom()],
  #[Ig2_Sphere_Sphere_ScGeom6D(interactionDetectionFactor=enlFactor),Ig2_Box_Sphere_ScGeom6D(interactionDetectionFactor=enlFactor), Ig2_Wall_Sphere_ScGeom()],
  [Ip2_FrictMat_FrictMat_FrictPhys()],
  [Law2_ScGeom_FrictPhys_CundallStrack()],label="iloop"
 ),
        GlobalStiffnessTimeStepper(timestepSafetyCoefficient=0.9, timeStepUpdateInterval=10, parallelMode=parallelYade, label="ts"),
        fluidCoupling,  #to be called after timestepper
        newton,
        VTKRecorder(fileName='spheres/3d-vtk-', recorders=['spheres'], parallelMode=parallelYade, iterPeriod=saveVTK),
        PyRunner(iterPeriod=10,command='saveData()',dead=0,label="data")]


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


O.dt = 1e-4
O.dynDt = False

mp.mpirun(NSTEPS)
mp.mprint("RUN FINISH")
exit()
