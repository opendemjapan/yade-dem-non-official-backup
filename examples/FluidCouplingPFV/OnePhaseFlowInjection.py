#simulation that provides stress, porosity and permeability within all the points of the sample for each flux
from yade import pack,export
import yade.timing
from math import *
from pylab import rand
import os.path
import numpy as np
import matplotlib.pyplot as plt

O.periodic=True

#Input values
width=0.8
aperture=0.05*width
height=1
depth=0.4
numSpheres=1500 #Originally 5000 in the script from E.P. Montella
compFricDegree=10
rate=0.1
damp=0.0
mu=0.01
key='output0'
porosity=0.8
injectedFlux=-0.001
newSample=False#turn this true if you want to generate new sample by pluviation each time you run the script

#Deduced values 
filename="init"+key+str(numSpheres)
volume = width*height*depth
meanRad=pow(volume*(1-porosity)/(pi*(4/3.)*numSpheres),1/3.)
if (meanRad*6>depth): print("INCOMPATIBLE SIZES. INCREASE DEPTH OR INCREASE NUM_SPHERES")


if not os.path.isfile(filename+".yade") or newSample:#we create new sample if it does not exist...
	O.cell.hSize=Matrix3(width, 0, 0,
	     0 ,3.*height, 0,
	    0, 0, depth)
	O.materials.append(FrictMat(young=400000.0,poisson=0.5,frictionAngle=compFricDegree/180.0*pi, density=1600,label='spheres'))
	O.materials.append(FrictMat(young=400000.0,poisson=0.5,frictionAngle=radians(15), density=1000,label='walls'))
	lowBox = box( center=(width/2.0,height,width/2.0), extents=(width*1000.0,0,width*1000.0) ,fixed=True,wire=False)
	O.bodies.append(lowBox)
	topBox = box( center=(width/2.0,2*height+4*meanRad,width/2.0), extents=(width*1000.0,0,width*1000.0) ,fixed=True,wire=False)
	O.bodies.append(topBox)
	
	sp=pack.SpherePack()
	sp.makeCloud((0,height+2*meanRad,0),(width,2*height+2*meanRad,depth),-1,.002,numSpheres,periodic=True,porosity=porosity,seed=2)
	O.bodies.append([sphere(s[0],s[1],color=(0.6+0.15*rand(),0.5+0.15*rand(),0.15+0.15*rand()),material='spheres') for s in sp])
else:#... else we re-use the previous one
	O.load(filename+".yade")
	

Gl1_Sphere.stripes=True

O.usesTimeStepper=True

flow=PeriodicFlowEngine(
	dead=1,
	meshUpdateInterval=40,
	defTolerance=-1,
	debug=0,
	permeabilityFactor=1.0,
	useSolver=3,
	duplicateThreshold=depth,
	wallIds=[-1,-1,0,1,-1,-1],
	bndCondIsPressure=[0,0,0,1,0,0],
	viscosity=0.01,
	label="flow"
	)

newton=NewtonIntegrator(damping=damp,gravity=(0,-9.81,0))

O.engines=[
	ForceResetter(),
	InsertionSortCollider([Bo1_Sphere_Aabb(),Bo1_Box_Aabb()],allowBiggerThanPeriod=1),
	InteractionLoop(
		[Ig2_Sphere_Sphere_ScGeom(),Ig2_Box_Sphere_ScGeom()],
		[Ip2_FrictMat_FrictMat_FrictPhys()],
		[Law2_ScGeom_FrictPhys_CundallStrack()]
	),
	GlobalStiffnessTimeStepper(active=1,timeStepUpdateInterval=1000,timestepSafetyCoefficient=0.3, defaultDt=utils.PWaveTimeStep(),label='timestepper'),
	flow,
	newton,
	PyRunner(command="flow.saveVtk(key)",iterPeriod=25,dead=1,label="vtkE"),
	VTKRecorder(recorders=["spheres","velocity","stress"],iterPeriod=25,dead=1,fileName=key+'/',label="vtkR")
	]


## get static equilibrium and save the result for later use if nothing was reloaded

if not os.path.isfile(filename+".yade") or newSample:
	O.run(1000,1)
	while unbalancedForce()>0.01:
		O.run(100,1)
	# turn the recorders on
	vtkE.dead=vtkR.dead =0
	O.save(filename+".yade")

########## find particle at the top of the sample ##############
simpleHo=0

for s in O.bodies:
	if isinstance(s.shape,Sphere):
		pos=s.state.pos
		if pos[1]>simpleHo:
			simpleHo=pos[1]

########## define what to plot ##############


from yade import plot
import pylab

def myAddPlotData():
	index = flow.getCell(0.5*width,height,0.5*depth)
	if index>0:
		########## find particle at the top of the sample ##############
		simpleH=0
		for s in O.bodies:
			if isinstance(s.shape,Sphere):
				pos=s.state.pos
				if pos[1]>simpleH:
					simpleH=pos[1]
		########## function to compute hf ##############
		cavityh=height
		for s in O.bodies:
			v=s.state.vel
			magvel=pow((v[0]*v[0]+v[1]*v[1]+v[2]*v[2]),0.5)
			if magvel>0.14:
				pos=s.state.pos
				if pos[1]>cavityh:
					cavityh=pos[1]
		
		#########################
		plot.addData(t=O.time,i=O.iter,
		    p=flow.getPorePressure((0.5*width,height,0.5*depth)),
		    q=-injectedFlux,
		    Ho=simpleHo-1,
		    hf=cavityh-1,
		    H=simpleH-1)
		    
		H=simpleH-1
		hf=cavityh-1
		

#add a recorder
O.engines=O.engines+[PyRunner(command=('myAddPlotData()'),iterPeriod=50,label="recorder")]
plot.plots={'t':('p',None,('q','b')),'t ':('hf','H',('Ho','r--')),'q':('hf','H',('Ho','r--')),'t':'p'}

flow.dead=0
O.saveTmp()
plot.plot() #commented out in batch


def imposeFlux(valF):# identify the cells in the injection regions for distributing the inlet flux
	found=0
	listF1=[]
	for k in range(flow.nCells()):
		if 0 in flow.getVertices(k) and flow.getCellCenter(k)[0]>((width-aperture)/2.) and flow.getCellCenter(k)[0]<((width+aperture)/2.):
			listF1.append(k)                
	flow.clearImposedFlux()	
	if len(listF1)==0: flow.imposeFlux((0.5*width,height,0.5*depth),valF)
	else:
		for k in listF1: flow.imposeFlux(flow.getCellBarycenter(k),valF/float(len(listF1)))

##########################impose the costant flux########################

injectedFlux=-1 #this one is large and it will fluidize violently, see below for smoother hydro-loading
flow.blockHook="imposeFlux(injectedFlux)"

#NOTE:
# to change the injected flux later in the command line, change it in the global scope:
# globals()["injectedFlux"]=-0.03


