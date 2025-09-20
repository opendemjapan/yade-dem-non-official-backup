# 2020 © Vasileios Angelidakis <v.angelidakis2@ncl.ac.uk>
# 2020 © Bruno Chareyre <bruno.chareyre@grenoble-inp.fr>
# 2020 © Robert Caulk <rob.caulk@gmail.com>
# 2025 © Danny van der Haven <dannyvdhaven@gmail.com>

# Benchmark of basic performance of open-source DEM simulation systems
# WG1: Rotating Drum with spheres
# Units: SI (m, N, Pa, kg, sec)

#####################   1. INPUT/OUTPUT  #####################

rpm = -68	# Rotation speed of drum in rounds per minute
settleTime = 0.35		# Time to let the particles settle in drum
simulateTime = 0.01		# Runtime (incl. settling) with rotating drum, will be 3.0
recordTime = 0.01	# Time between recordings of results

# -------------------------------------------------------------------- #
# MPI initialization
numMPIThreads = 1

if numMPIThreads > 1:
	from yade import mpy as mp
	mp.initialize(numMPIThreads)

try:
	os.mkdir('WG1_input')
except:
	pass  # will pass if folders already exist

try:
	os.mkdir('WG1_output')
except:
	pass  # will pass if folders already exist

# -------------------------------------------------------------------- #
# Materials
Steel = O.materials.append(FrictMat(young=1.0e9, poisson=0.3, density=7850, label='Steel'))

# Coeff of restitution (e) / Coeff of friction (f)
# Self interactions
e_M1_M1 = 0.5
f_M1_M1 = 0.3
e_M2_M2 = 0.5
f_M2_M2 = 0.3
# Other interactions
e_M1_M2 = 0.5
f_M1_M2 = 0.3
# Interactions with the drum
e_M1_St = 0.6
f_M1_St = 0.4
e_M2_St = 0.6
f_M2_St = 0.4

M1 = O.materials.append(FrictMat(young=1.0e8, poisson=0.3, density=2500, label='M1'))
M2 = O.materials.append(FrictMat(young=0.5e8, poisson=0.3, density=2500, label='M2'))

F_g1g2 = atan(f_M1_M2)
F_g1g1 = atan(f_M1_M1)
F_g2g2 = atan(f_M2_M2)  # Friction Angle between granular material (g) and granular material (g).
F_gs = atan(f_M1_St)  # Friction Angle between granular material (g) and steel (s). Same for both materials

# Gravity
g = -9.81

# -------------------------------------------------------------------- #
# Load particles from .txt file

from yade import ymport

wallFile = 'WG1_Drum.stl'
spheres_M1 = 'StartSpheresBi1_NoCon.txt'
spheres_M2 = 'StartSpheresBi2_NoCon.txt'

# We can update this to allow auto-downloading of input files
# hasInputSpheres = os.path.exists('WG1_input/' + spheres_M1)
# if not hasInputSpheres:
# 	print("Downloading sphere file", spheres_M1)
# 	try:
# 		os.system('wget -nc -O WG1_input/' + spheres_M1 + ' http://yade-dem.org/publi/data/DEM8/' + spheres_M1)
# 		os.system('wget -nc -O WG1_input/' + spheres_M2 + ' http://yade-dem.org/publi/data/DEM8/' + spheres_M2)
# 	except:
# 		print("** probably no internet connection, grab", spheres_M1, "by yourself **")

# hasInputWall = os.path.exists('WG1_input/' + wallFile)
# if not hasInputWall:
# 	print("Downloading mesh file", wallFile)
# 	try:
# 		os.system('wget -nc -O WG1_input/' + wallFile + ' http://yade-dem.org/publi/data/DEM8/' + wallFile)
# 	except:
# 		print("** probably no internet connection, grab", wallFile, "by yourself **")

#####################   2. YADE PART  #####################

sp_m1 = ymport.text('WG1_input/' + spheres_M1, material=M1, color=(1, 0, 0))
sp_m2 = ymport.text('WG1_input/' + spheres_M2, material=M2, color=(0, 0, 1))
facets = ymport.stl('WG1_input/' + wallFile, color=(0, 1, 0), material=Steel)
drum_ids = range(len(facets))
angularVelocity = rpm * (2.0*3.141592653589793 / 60.0) # Angular velocity

# sp_m1 = sp_m1[0:10] # for quick testing
# sp_m2 = sp_m2[0:10]

## Engines
O.engines = [
        ForceResetter(),
        InsertionSortCollider([Bo1_Sphere_Aabb(), Bo1_Facet_Aabb()], label="collider"),
        InteractionLoop(
                [Ig2_Sphere_Sphere_ScGeom(), Ig2_Facet_Sphere_ScGeom(hertzian=True)],
                [Ip2_FrictMat_FrictMat_MindlinPhys(
                    frictAngle=MatchMaker(matches=((M1, M1, F_g1g1), (Steel, M1, F_gs), (Steel, M2, F_gs), (M1, M2, F_g1g2), (M2, M2, F_g2g2))),
                    en=MatchMaker(matches=((M1, M1, e_M1_M1), (Steel, M1, e_M1_St), (Steel, M2, e_M2_St), (M1, M2, e_M1_M2), (M2, M2, e_M2_M2)))
                )],
                [Law2_ScGeom_MindlinPhys_Mindlin(preventGranularRatcheting=False)],
        ),
        NewtonIntegrator(damping=0, gravity=[0, g, 0], label="newton"),
        RotationEngine(dead=1, rotateAroundZero=True, zeroPoint=(0, 0, 0), rotationAxis=(0, 0, 1), angularVelocity=angularVelocity, ids=drum_ids, label='rotation'),
        VTKRecorder(virtPeriod=recordTime,fileName='WG1_output/DrumSpheresBi-',recorders=['spheres','facets','velocity'])
]

# -------------------------------------------------------------------- #

# Initialise bodies in simulation
sp = sp_m1 + sp_m2
if numMPIThreads > 1:
	mp.mprint("Appending bodies, rank", mp.rank)
	if mp.rank == 0:
		O.bodies.append(facets)
		O.bodies.append(sp)
		mp.mprint("Master has", len(O.bodies), "facets")
	# tune mpi
	mp.VERBOSE_OUTPUT = False
	mp.REALLOCATE_FREQUENCY = 5
	mp.ACCUMULATE_FORCES = False
	mp.MAX_RANK_OUTPUT = 4
	mp.DOMAIN_DECOMPOSITION = True
	mp.MERGE_W_INTERACTIONS = False
else:
	O.bodies.append(facets)
	O.bodies.append(sp)


collider.verletDist = 0 # Disable verlet list, 2.5e-5 would be 10% of the smallest radius
O.dt = 2e-6
O.dynDt = False # Don't dynamically update time step
NSTEPS = int(recordTime/O.dt)
# Time to let the particles settle
n_settle = int(settleTime/O.dt)

# Counting the interactions
def countInteractions():
	partwall = 0
	partpart = 0
	for b in O.bodies:
		for intr in b.intrs():
			if intr.isReal:
				lab1 = O.bodies[intr.id1].material.label
				lab2 = O.bodies[intr.id2].material.label
				# No worries about steel-steel because there is no Ig2_facet_facet
				if (lab1=='Steel') or (lab2=='Steel'):
					partwall += 1
				else:
					partpart += 1
	# We counted each intr twice (once per involved particle), so correct
	partwall = partwall/2
	partpart = partpart/2
	return (partwall,partpart)

from yade import plot
plot.plots = {'time': ('part_drum', 'part_part', 'cundall','iteratons','CPUtime')}
def addPlotData(save=True, t1=0.0, t2=-1.0):
	partwall, partpart = countInteractions()
	cundall = len(sp) * NSTEPS / (t2 - t1)
	plot.addData(part_drum=partwall, part_part=partpart, cundall=cundall, time=O.time, iteratons=O.iter, CPUtime=(t2-t1))
	if save:
		plot.saveDataTxt('WG1_output/DrumSpheresBi_timing.txt', vars=('time', 'part_drum', 'part_part', 'cundall', 'iteratons', 'CPUtime'))

# Record the initial state for O.time=0.0
if (numMPIThreads > 1 and mp.rank == 0) or numMPIThreads <= 1:
	addPlotData(True) 

# Start timing and running
startTime = time.time() # Timing

import yade.timing
O.timingEnabled=True
yade.timing.reset()   

if numMPIThreads > 1:
	mp.mpirun(1, numMPIThreads, False)  # This is to eliminate initialization overhead in Cundall number and timings.
	mp.YADE_TIMING = True
	t1 = time.time()
	mp.mpirun(NSTEPS, withMerge=False)
	t2 = time.time()
	mp.mprint("num. bodies:", len([b for b in O.bodies]), " ", len(O.bodies))
	if mp.rank == 0:
		mp.mprint("CPU wall time for", NSTEPS,"iterations:", t2 - t1, "; Cundall number =", len(sp) * NSTEPS / (t2 - t1))
		partwall, partpart = countInteractions()
		mp.mprint("Number of interactions with wall:",partwall,", and between particles:",partpart)
	mp.YADE_TIMING = False
	mp.mergeScene()
else:
	O.run(1, True)
	t1 = time.time()
	O.run(NSTEPS, True)
	t2 = time.time()
	print("num. bodies:", len([b for b in O.bodies]), " ", len(O.bodies))
	print("CPU wall time for", NSTEPS, "iterations:", t2 - t1, "; Cundall number =", len(sp) * NSTEPS / (t2 - t1))
	partwall, partpart = countInteractions()
	print("Number of interactions with wall:",partwall,", and between particles:",partpart)

yade.timing.stats()

O.stopAtTime = simulateTime
substeps = NSTEPS
while O.time < simulateTime:
	diffTime = settleTime - O.time 
	if (abs(diffTime) < recordTime):	# Close
		if (diffTime > O.dt):	# Not yet reached 
			substeps = int(diffTime/O.dt) # Step until settleTime
		else:
			substeps = NSTEPS - int((O.time % recordTime)/O.dt) # Jump to restore to exact multiples of recordTime
	else:
		substeps = NSTEPS
	if abs(diffTime) < O.dt:
		if numMPIThreads > 1:
			if mp.rank == 0:
				rotation.dead = 0
				print('Particles settled and ready to rotate.')
		else:
			rotation.dead = 0
			print('Particles settled and ready to rotate.')

	# mp.YADE_TIMING = True
	t1 = time.time()
	t2 = t1
	# If numThreads=1 this will fall-back to normal O.run() and mp.rank=0
	if numMPIThreads > 1:
		mp.mpirun(substeps, numMPIThreads, withMerge=True)  # withMerge=False for better timing?
		if mp.rank != 0:
			t2 = time.time()
		# mp.YADE_TIMING = False
		# mp.mergeScene()
	else:
		O.run(substeps, True)
		t2 = time.time()
	if numMPIThreads > 1 and mp.rank != 0:
		continue  # mpi workers do not record
	addPlotData(True, t1, t2)
	plot.plot(noShow=True)
	print("Iteration", O.iter, "at", O.time, "s.")

# #####################   3. GUI and timings  #####################

# if opts.nogui == False and (numMPIThreads <= 1 or mp.rank == 0):
# 	from yade import qt
# 	v = qt.View()
# 	v.eyePosition = Vector3(0, 0, -0.4)
# 	#v.upVector    = Vector3(0,1,0)
# 	v.viewDir = Vector3(0, 1, 0)
# 	#	v.grid=(False,True,False)
# 	#	v.ortho       = True
# 	rndr = yade.qt.Renderer()
# 	#rndr.shape=False
# 	#rndr.bound=True
# print("stop at ", O.stopAtTime, " current=", O.time)

wallTime = time.time() - startTime
f = open("WG1_output/DrumSpheresBi_total_timings.txt", "a")
f.write('DrumSpheresBi ' + str(O.time) + ' ' + str(wallTime) + '\n')
