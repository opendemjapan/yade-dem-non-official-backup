# -*- encoding=utf-8 -*-
# 2025 © Vasileios Angelidakis <v.angelidakis@qub.ac.uk>
# Stacked cubes benchmark using polyhedra, and a linear visco-elastic contact law.

# ---------------------------------------------------------------
# Frequency of data output and total number of timestep
saveCount = int(1e6)
totalSteps = int(240e6)

# ---------------------------------------------------------------
# Materials
O.materials.append(ViscElMat(    young=2.4813909e9, poisson=1, en=0.73, et=0.73, frictionAngle=atan(0.55), density=2500, label='polyhedra'))

# ---------------------------------------------------------------
# Edge of each cube
diameter = 1.5e-3 # diameter of sphere of equivalent volume
edge = diameter*(pi/6)**(1/3) # 1.209e-3

# ---------------------------------------------------------------
# Polyhedral fixed body (base)
dx = 2*edge
dy = 2*edge
dz = 0.2*edge

vertices = (
(-dx/2, -dy/2, -dz/2), 
(-dx/2,  dy/2, -dz/2), 
( dx/2, -dy/2, -dz/2), 
( dx/2,  dy/2, -dz/2), 
(-dx/2, -dy/2,  dz/2), 
(-dx/2,  dy/2,  dz/2), 
( dx/2, -dy/2,  dz/2), 
( dx/2,  dy/2,  dz/2))

O.bodies.append(polyhedron( vertices, fixed=True,  color=[0.8,0.8,0.8], wire=True, material='polyhedra')); #cuboid 0 - fixed base
O.bodies[-1].state.pos=[0,0,-dz/2]

# ---------------------------------------------------------------
# Polyhedral free bodies (cubes)
vertices = (
(-edge/2, -edge/2, -edge/2), 
(-edge/2,  edge/2, -edge/2), 
( edge/2, -edge/2, -edge/2), 
( edge/2,  edge/2, -edge/2), 
(-edge/2, -edge/2,  edge/2), 
(-edge/2,  edge/2,  edge/2), 
( edge/2, -edge/2,  edge/2), 
( edge/2,  edge/2,  edge/2))

O.bodies.append(polyhedron( vertices, fixed=False,  color=[0.2,0.2,0.8], wire=True, material='polyhedra')); #cube 1 - bottom
O.bodies[-1].state.pos=[0,0,edge/2]

O.bodies.append(polyhedron( vertices, fixed=False, color=[0.2,0.8,0.2], wire=True, material='polyhedra')); #cube 2 - middle
O.bodies[-1].state.pos=[0,0,3*edge/2]

O.bodies.append(polyhedron( vertices, fixed=False, color=[0.8,0.2,0.2], wire=True, material='polyhedra')); #cube 3 - top
O.bodies[-1].state.pos=[0,0,5*edge/2]

# ---------------------------------------------------------------
# Engines
O.engines = [
	ForceResetter(),
	InsertionSortCollider([Bo1_Polyhedra_Aabb()], verletDist=0.0),
	InteractionLoop(
		[Ig2_Polyhedra_Polyhedra_ScGeom()],		# contact geometry
		[Ip2_ViscElMat_ViscElMat_ViscElPhys()],	# contact physics
		[Law2_ScGeom_ViscElPhys_Basic()]		# contact law
	),
	NewtonIntegrator(damping=0.0, gravity=(0, 0, -9.81), label='newton'),
]

# ---------------------------------------------------------------
# Timestep
O.dt = 1e-6

# ---------------------------------------------------------------
# Function to periodically save data
from yade import plot
def addPlotData():
	print(int(O.iter/1e6), 'million iterations completed')
	f01 = nan;	f12 = nan;	f23 = nan
	d01 = nan;	d12 = nan;	d23 = nan
	try:
		f01 = O.interactions[0,1].phys.normalForce[2] / (3 * O.bodies[-1].state.mass * abs(newton.gravity[2]))
#		print(O.interactions[0,1].phys.kn/(5e5), O.interactions[0,1].phys.ks/(5e5)) # used to back-calculate the necessary 'young' and 'poisson' values to get the target kn and ks
		d01 = O.interactions[0,1].geom.penetrationDepth
	except: pass
	
	try:
		f12 = O.interactions[1,2].phys.normalForce[2] / (2 * O.bodies[-1].state.mass * abs(newton.gravity[2]))
		d12 = O.interactions[1,2].geom.penetrationDepth
	except: pass
	
	try:
		f23 = O.interactions[2,3].phys.normalForce[2] / (1 * O.bodies[-1].state.mass * abs(newton.gravity[2]))
		d23 = O.interactions[2,3].geom.penetrationDepth
	except: pass
	
	dmean = ((d01 + d12 + d23) / 3) / diameter
	dmax  = max(d01, d12, d23) / diameter
	
	# Horizontal disdplacements of all cubes
	x1 = O.bodies[1].state.pos[0] / diameter
	x2 = O.bodies[2].state.pos[0] / diameter
	x3 = O.bodies[3].state.pos[0] / diameter
	
	w1 = O.bodies[1].state.angVel[2]
	w2 = O.bodies[2].state.angVel[2]
	w3 = O.bodies[3].state.angVel[2]
	
	plot.addData( iteration=O.iter, f01=f01, f12=f12, f23=f23, dmean=dmean, dmax=dmax, x1=x1, x2=x2, x3=x3, w1=w1, w2=w2, w3=w3)
	plot.saveDataTxt('YADE_stacked_cubes_polyhedra_ScGeom.txt')
#	print(O.iter, ' | ', f01, f12, f23, ' | ', d01, d12, d23, ' | ', x1, x2, x3, ' | ', w1, w2, w3)

# Ploy the forces between bodies 0-1, 1-2, 2-3, the mean and max overlaps, the horizontal displacement of each cube, and the X angular velocity
plot.plots = {'iteration': ('f01','f12','f23'), 'iteration ': ('dmean','dmax'), ' iteration ': ('x1', 'x2', 'x3'), 'iteration  ': ('w1', 'w2', 'w3')}
plot.plot(noShow=False)

O.engines = O.engines + [PyRunner(command='addPlotData()', iterPeriod=saveCount, dead=False)]

# TODO: Save all vertical forces in file "vert_forces.txt"
# TODO: Save mean and max overlaps in file "gap_mean_max.txt"
# TODO: Save the horizontal displacement and rotational velocity of each cube in file "dispX_wX.txt"

# ---------------------------------------------------------------
# Visualisation
from yade import qt
v = qt.View()
rndr = qt.Renderer() 

v.ortho=True

v.eyePosition = Vector3(0,-5*edge,1.5*edge)
v.viewDir = Vector3(0,1,0)
v.upVector = Vector3(0,0,1)

rndr.intrAllWire = True

O.saveTmp()
O.run(totalSteps)
