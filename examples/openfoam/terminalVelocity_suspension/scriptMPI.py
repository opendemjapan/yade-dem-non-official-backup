import os
from yade import mpy as mp

### example to test the hydrodynamic forces and correct OF-YADE coupling  ###

compFricCoef = 0.0 # initial contact friction during the confining phase
finalFricCoef = 0.47 # contact friction during the deviatoric loading
wallFricCoef = 0.19 # contact friction during the deviatoric loading
densitySpheres = 2000
g = 9.81

parallelYade=False 
numProcOF=4

young=6.3e7
poissonR=0.5
L = 0.05
W = 0.05
H = 0.05

Radius=0.0005
porosity=0.6
restitCoef=0.91

NSTEPS = 10000000
saveVTK=500
O.materials.append(ViscElMat(en=restitCoef, et=0.9, young=young, poisson=poissonR, density=densitySpheres, frictionAngle=compFricCoef, label='spheremat'))
O.materials.append(ViscElMat(en=restitCoef, et=0.9, young=young, poisson=poissonR, density=1000, frictionAngle=compFricCoef, label='spheremat_susp'))
O.materials.append(ViscElMat(en=restitCoef, et=0.9, young=young, poisson=poissonR, density=0, frictionAngle=wallFricCoef, label='walls'))

intruder=O.bodies.append(sphere((L/2., W/2, 3.*H/4),Radius, material='spheremat'))

mx = Vector3(L,W,H)
mn = Vector3(-0.0, -0.0, -0.0)

sp = pack.SpherePack()
sp.makeCloud((L/4, W/4., H/4.), (L*3/4., W*3/4.,3.*H/4-Radius*1.1), rMean=Radius/4.,rRelFuzz=0.0,periodic=False,num=2000)
sp.toSimulation(material='spheremat_susp')

sphereIDs = [b.id for b in O.bodies if type(b.shape) == Sphere]

walls = aabbWalls([mn, mx], thickness=0,material='walls')
wallIds = O.bodies.append(walls)



print ("Numer of particles:", len(sphereIDs))


fluidCoupling = FoamCoupling()
fluidCoupling.couplingModeParallel = parallelYade
fluidCoupling.isGaussianInterp = True
fluidCoupling.rangeCell = 3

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
                if isinstance(b.shape,Sphere):
                        if b.shape.radius==Radius:
                                with open('data.txt', 'a') as f:
                                        f.write(str(O.time) + " "+ str(b.state.vel[2]) + " " +str(b.state.pos[2]) +  "\n")
                                        f.close
        return



newton=NewtonIntegrator(gravity=(-0,-0,-g),damping=0.0)

O.engines=[
 ForceResetter(),
 InsertionSortCollider([Bo1_Sphere_Aabb(), Bo1_Box_Aabb()], label='collider', allowBiggerThanPeriod=True),
 InteractionLoop(
  [Ig2_Sphere_Sphere_ScGeom(),Ig2_Box_Sphere_ScGeom(), Ig2_Wall_Sphere_ScGeom()],
  [Ip2_ViscElMat_ViscElMat_ViscElPhys()],
  [Law2_ScGeom_ViscElPhys_Basic()],label="InteractionLoop"
 ),
        GlobalStiffnessTimeStepper(timestepSafetyCoefficient=0.7, timeStepUpdateInterval=100, parallelMode=parallelYade, label="ts"),
        fluidCoupling,  #to be called after timestepper
        newton,
        VTKRecorder(fileName='spheres/3d-vtk-', recorders=['spheres','boxes'], parallelMode=parallelYade, iterPeriod=saveVTK),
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


O.dt = 2e-5
O.dynDt = False

mp.mpirun(NSTEPS)
mp.mprint("RUN FINISH")
exit()
