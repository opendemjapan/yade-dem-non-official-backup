# -*- encoding=utf-8 -*-
# 2025 © Vasileios Angelidakis <v.angelidakis@qub.ac.uk>
# Stacked cubes benchmark using the Potential Particles and a linear viscoelastic law.

# ---------------------------------------------------------------
# Frequency of data output and total number of timestep
saveCount = int(1e6)
totalSteps = int(240e6+1)

# ---------------------------------------------------------------
# Materials
O.materials.append(FrictMat(young=-1, poisson=-1, frictionAngle=atan(0.55), density=2500, label='polyhedra'))

# ---------------------------------------------------------------
# Edge of each cube
diameter = 1.5e-3 # diameter of sphere of equivalent volume
edge = diameter*(pi/6)**(1/3) # 1.209e-3

# ---------------------------------------------------------------
# Polyhedral fixed body (base)
from yade import potential_utils
dx = 2*edge
dy = 2*edge
dz = 0.2*edge


from numpy import array

def createCuboid(material, edges=Vector3(1, 1, 1), k=0.1, r=0.0, R=0.0, center=[0, 0, 0], mask=1, isBoundary=False, fixed=False, color=[-1, -1, -1]):
	aa = [1, -1, 0, 0, 0, 0]
	bb = [0, 0, 1, -1, 0, 0]
	cc = [0, 0, 0, 0, 1, -1]
	dd = [edges[0] / 2., edges[0] / 2., edges[1] / 2., edges[1] / 2., edges[2] / 2., edges[2] / 2.]

	if not r:
		r = min(dd) / 2.
	if not R:
		R = sqrt(3) * min(edges)/2

	cuboid = Body()
	cuboid.mask = mask
	cuboid.aspherical = True

	minAabb = 1.2 * Vector3(edges[0]/2, edges[1]/2, edges[2]/2), # used for visualisation only
	maxAabb = 1.2 * Vector3(edges[0]/2, edges[1]/2, edges[2]/2), # used for visualisation only
	minAabbRotated = 1.02 * Vector3(edges[0]/2, edges[1]/2, edges[2]/2),
	maxAabbRotated = 1.02 * Vector3(edges[0]/2, edges[1]/2, edges[2]/2),

	cuboid.shape = PotentialParticle(
		  k=k, a=aa, b=bb, c=cc, d=array(dd) - r, r=r, R=R, isBoundary=isBoundary, AabbMinMax=True, minAabb=minAabb[0], maxAabb=maxAabb[0], minAabbRotated=minAabbRotated[0], maxAabbRotated=maxAabbRotated[0], id=len(O.bodies)
	)
	if color[0] == -1:
		cuboid.shape.color = randomColor(seed=random.randint(0, 1E6))
	else:
		cuboid.shape.color = color
		
	volume = edges[0]*edges[1]*edges[2]
	inertia_X = (1/12) * volume * (edges[1]**2 + edges[2]**2) # to be precise, this is the inertia over the density
	inertia_Y = (1/12) * volume * (edges[0]**2 + edges[2]**2)
	inertia_Z = (1/12) * volume * (edges[0]**2 + edges[1]**2)
	
	utils._commonBodySetup(cuboid, volume, Vector3(inertia_X, inertia_Y, inertia_Z), material, pos=[0,0,0], fixed=fixed)
#	cuboid.state.ori = Quaternion((1,0,0),0)
	cuboid.state.pos = center
	return cuboid


k=0.1
r=edge/30

#O.bodies.append(createCuboid(material='polyhedra', k=k, r=r, R=5*edge, edges=[dx,dy,dz],center=[0,0,-dz/2-r/8], isBoundary=False, fixed=True, color=[0.8,0.8,0.8])) #cuboid 0 - fixed base

#O.bodies.append(createCuboid(material='polyhedra', k=k, r=r, R=sqrt(3)*edge, edges=[edge,edge,edge], center=[0,0,1*(edge/2+r/8)], isBoundary=False, fixed=False, color=[0.2,0.2,0.8])) #cube 1 - bottom
#O.bodies.append(createCuboid(material='polyhedra', k=k, r=r, R=sqrt(3)*edge, edges=[edge,edge,edge], center=[0,0,3*(edge/2+r/8)], isBoundary=False, fixed=False, color=[0.2,0.8,0.2])) #cube 2 - middle
#O.bodies.append(createCuboid(material='polyhedra', k=k, r=r, R=sqrt(3)*edge, edges=[edge,edge,edge], center=[0,0,5*(edge/2+r/8)], isBoundary=False, fixed=False, color=[0.8,0.2,0.2])) #cube 3 - top

O.bodies.append(createCuboid(material='polyhedra', k=k, r=r, R=5*edge, edges=[dx,dy,dz],center=[0,0,-(dz+2*k*r)/2], isBoundary=False, fixed=True, color=[0.8,0.8,0.8])) #cuboid 0 - fixed base

O.bodies.append(createCuboid(material='polyhedra', k=k, r=r, R=sqrt(3)*edge, edges=[edge,edge,edge], center=[0,0,1*(edge+2*k*r)/2], isBoundary=False, fixed=False, color=[0.2,0.2,0.8])) #cube 1 - bottom
O.bodies.append(createCuboid(material='polyhedra', k=k, r=r, R=sqrt(3)*edge, edges=[edge,edge,edge], center=[0,0,3*(edge+2*k*r)/2], isBoundary=False, fixed=False, color=[0.2,0.8,0.2])) #cube 2 - middle
O.bodies.append(createCuboid(material='polyhedra', k=k, r=r, R=sqrt(3)*edge, edges=[edge,edge,edge], center=[0,0,5*(edge+2*k*r)/2], isBoundary=False, fixed=False, color=[0.8,0.2,0.2])) #cube 3 - top

# FIXME: The Potential Particles are by definition slightly larger than "edge", as they are slightly curved to be strictly convex. I need to identify their exact width, as the "center" values above are approximate

for b in O.bodies:
	b.shape.wire=True

# ---------------------------------------------------------------
# Calculate viscous damping ratio from coefficient of restitution
en = 0.73
# Option 1: Traditional formula of beta-en
#	betan=-log(en)/(pi**2+(log(en)**2))**0.5	# This formula is only correct if we allow viscous attraction.

# Option 2: Thornton et al (2013) specifically for a Hertzian model with no attractive forces
h1 = -6.918798
h2 = -16.41105
h3 = 146.8049
h4 = -796.4559
h5 = 2928.711
h6 = -7206.864
h7 = 11494.29
h8 = -11342.18
h9 = 6276.757
h10 = -1489.915

alpha = en * (h1 + en * (h2 + en * (h3 + en * (h4 + en * (h5 + en * (h6 + en * (h7 + en * (h8 + en * (h9 + en * h10)))))))))
betan = 0 if en == 1.0 else sqrt(1 / (1 - ((1 + en)**2) * exp(alpha)) - 1)  # This is noted as gamma in Thornton et al (2013)

# ---------------------------------------------------------------
# Engines
O.engines = [
	ForceResetter(),
	InsertionSortCollider([PotentialParticle2AABB()], verletDist=0.0),
	InteractionLoop(
		[Ig2_PP_PP_ScGeom(twoDimension=False, calContactArea=False)],	# contact geometry
		[Ip2_FrictMat_FrictMat_KnKsPhys(kn_i=5e5, ks_i=5e5, Knormal=5e5, Kshear=5e5, viscousDamping=betan)],	# contact physics
		[Law2_SCG_KnKsPhys_KnKsLaw(initialOverlapDistance=edge*1e-6, label='law', neverErase=False, allowViscousAttraction=False, traceEnergy=False)]	# contact law
	),
	NewtonIntegrator(damping=0.0, exactAsphericalRot=True, gravity=(0, 0, -9.81), label='newton'),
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
	plot.saveDataTxt('YADE_stacked_cubes_PotentialParticle.txt')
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
#rndr.bound = True

#Gl1_PotentialParticle.sizeX=80
#Gl1_PotentialParticle.sizeY=80
#Gl1_PotentialParticle.sizeZ=80

O.saveTmp()
O.run(totalSteps)
