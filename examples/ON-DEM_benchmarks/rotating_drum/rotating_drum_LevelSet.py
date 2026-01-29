# -*- encoding=utf-8 -*-
# ON-DEM Benchmark of rotating drum using LevelSet particles
# 2025 © Vasileios Angelidakis <v.angelidakis@qub.ac.uk> ... other devs who work on this to add their names

readParamsFromTable(seed = 5,
					poisson = 0.45, # For High Density Polyethylene
					density = 1000,
					mu = 0.3,
					res = 25,
					kn = 4e3, # I have changed the stiffness beacause it looks too jumpy
					Nparticles = 200,
					)


from yade.params.table import *
from yade import plot
from yade import pack
import os


random.seed(seed) # initialise random number generator

mainDirectory=os.getcwd() 						# getcwd gets the Current Working Directory #''

#---------------------------------------------------------------------
# Materials

particlesMat	=	O.materials.append(ViscElMat(poisson=poisson, density=density, frictionAngle=atan(0.5), label='particles'))
drumMat		=	O.materials.append(ViscElMat(young=-1, poisson=0.35, density=1200, frictionAngle=atan(0.5), label='drum'))

ks = kn

#---------------------------------------------------------------------
# Generation of boundaries (drum + side walls)

# Drum
numFaces = 25
angle = radians(360) / numFaces
axis = Vector3(0, 1, 0)

radius = 0.10 # Drum radius
height = 0.06 # Drum height


width = (radius) * tan(pi / numFaces) # width of each drum segment
thickness = 0.002 # thickness of each drum segment



drum_ids=[]
for i in range(0,numFaces):
	center = Vector3((radius + thickness / 2.) * cos(i * angle), 0,  (radius + thickness / 2.) * sin(i * angle))  #*(axis.asDiagonal())
	O.bodies.append(levelSetBody(
		shape	=	"box",
		center	=	center,
		extents		=	Vector3(thickness,height/2,width),
		spacing		=	0.001,
		material	=	'drum',
		orientation	=	((0,1,0),0)))
	O.bodies[-1].state.blockedDOFs='xyzXYZ'
	O.bodies[-1].state.ori = Quaternion(axis, -i * angle)
	O.bodies[-1].shape.wire=False
	O.bodies[-1].shape.color=[1,0,0]
	O.bodies[-1].mask=3
	drum_ids.append(O.bodies[-1].id)


# Side wall with negative y coordinate
wall_neg = O.bodies.append(wall((0, -height/2, 0), 1, material = 'drum'))  # ground wall will have the same frictional material, and be non dynamic
O.bodies[-1].mask=3
O.bodies[-1].shape.color=[0,0.5,0.5]
O.bodies[-1].state.blockedDOFs='xyzXYZ'

# Side wall with positive y coordinate
wall_pos = O.bodies.append(wall((0,  height/2, 0), 1, material = 'drum'))  # ground wall will have the same frictional material, and be non dynamic
O.bodies[-1].mask=3
O.bodies[-1].shape.color=[0,0.5,0.5]
O.bodies[-1].state.blockedDOFs='xyzXYZ'



#---------------------------------------------------------------------
# Engines
O.engines=[
	ForceResetter(),
	InsertionSortCollider([Bo1_LevelSet_Aabb(), Bo1_Wall_Aabb()],verletDist = 0.0, label="collider", avoidSelfInteractionMask=2),
	InteractionLoop(
		[Ig2_LevelSet_LevelSet_ScGeom(label='ig2'), Ig2_Wall_LevelSet_ScGeom()],
		[Ip2_FrictMat_FrictMat_FrictPhys(kn = kn, ks = ks, label='ip2')],
		[Law2_ScGeom_FrictPhys_CundallStrack(label='law', sphericalBodies=False)],
		label = 'ILoop'),
	NewtonIntegrator(kinSplit=True,damping=0.0,gravity = (0,0,-9.81),label='newton'),
	RotationEngine(ids = drum_ids, 
				   angularVelocity = 5*math.pi/5.0, #1.0 is half a period of rotation (in seconds)
				   rotateAroundZero = True,
				   rotationAxis = Vector3(0, 1, 0),
				   zeroPoint = Vector3(0, 0, 0),
				   label = 'rotEng',
				   dead = False
				  )
]


O.dt=0.2e-5 / (sqrt(kn/1000.0))


#---------------------------------------------------------------------
# Function: Print unbalanced force ratio
def printUnbalancedForce():
		print(O.iter, ' | unbalancedForceLS: ', unbalancedForceLS())
O.engines=O.engines+[PyRunner(command='printUnbalancedForce()', iterPeriod=5000, dead=True, label='printUnb')] # Parameter to wait beafore shaking


#---------------------------------------------------------------------
# Function: Plot data periodically
def addPlotData(): # I put this function here beacause if the creation of the particle is done before it can create issues. In fact when Level Set particles are created they get an BB after 1 iteration and 

	plot.addData(
		iteration		= O.iter,
		kineticEnergy	= kineticEnergy()
	)

O.engines=O.engines+[PyRunner(command='addPlotData()',iterPeriod=100, dead=True, label='addData')]

plot.plots = {
	' iteration  ': ('kineticEnergy'),
}



#---------------------------------------------------------------------
# Generate particle packing
particleSize=0.01 #0.006

cylinder_predicate = pack.inCylinder((0,-height/2,0), (0,height/2,0), radius) # Create the boundary of the space where the particles will be created
sp = pack.regularHexa(predicate = cylinder_predicate, radius = particleSize/2, gap = 0.001) # Create the packing of spheres, without creating particles, only the particle positions


rx = particleSize/2
ry = rx
rz = rx

epsE = 0.1
epsN = 0.5
prec = 20



for s in sp:
	O.bodies.append(levelSetBody("superellipsoid", extents=(rx, ry, rz), epsilons=(epsE, epsN), spacing=2 * min(rx, ry, rz) / prec, center=s.state.pos, nSurfNodes=100, nodesPath=2))
	#O.bodies.append(levelSetBody(center=(0, 0, 0.03), grid=grid,distField=phi,nSurfNodes = 0, material = 'particles'))
	O.bodies[-1].shape.color=Vector3(random.random(), random.random(), random.random()) # Give it a random color
	O.bodies[-1].mask=1 



#---------------------------------------------------------------------
# Visualisation using qt

if not runningInBatch() :
	try:
		from yade import qt
		v = qt.View()
		rndr = qt.Renderer()
#		v.sceneRadius = 2*height
		
#		for i in drum_ids:
#			rndr.hideBody(i)
		
#		v.eyePosition=Vector3(0,-3*height,0.8*height)
#		v.upVector=Vector3(0,0,1)
#		v.viewDir=Vector3(0,1,0)
		
		v.ghosts = False

	except: pass


if not runningInBatch() :
	O.run(2,True)
	O.saveTmp()
	plot.plot(noShow=True)
else :
	O.run()

waitIfBatch()








