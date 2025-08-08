# 2025 © Karol Brzeziński <karol.brze@gmail.com>
# Rotating drum with polyhedra based on:
    # 2020 © Vasileios Angelidakis <v.angelidakis2@ncl.ac.uk>
    # 2020 © Bruno Chareyre <bruno.chareyre@grenoble-inp.fr>
    # 2020 © Robert Caulk <rob.caulk@gmail.com>

    # Benchmark of basic performance of open-source DEM simulation systems
    # Case 2: Rotating Drum

# Units: SI (m, N, Pa, kg, sec)

#####################   0. HELPER FUNCTIONS  #####################

def controller(startTime, simulatedTime):
    if rotation.dead and O.time>startTime:
        rotation.dead = False
    if O.time > startTime + simulatedTime:
        O.pause()


#####################   1. INPUT/OUTPUT  #####################
import os

home_dir = os.path.expanduser("~") # create input and output data in user homme directory to avoid cluttering the 'trunk'

inputDir = home_dir + '/inputData'
outputDir = home_dir + '/outputData'

angularVelocity = 2 * pi


startTime = 0.2
simulatedTime = 3

# -------------------------------------------------------------------- #
try:
	os.mkdir(inputDir)
except:
	pass  # will pass if folders already exist

try:
	os.mkdir(outputDir)
except:
	pass  # will pass if folders already exist

# -------------------------------------------------------------------- #
# Materials

Steel = O.materials.append(PolyhedraMat(young=210e9, poisson=0.2, density=7200, label='Steel'))


M1 = O.materials.append(PolyhedraMat(young=1.0e9, poisson=0.2, density=2500, label='M1')) 

M2 = O.materials.append(PolyhedraMat(young=0.5e9, poisson=0.2, density=2000, label='M2'))


# -------------------------------------------------------------------- #
# Load particles from .txt file

from yade import ymport, polyhedra_utils, export
import numpy as np
exporter = export.VTKExporter(outputDir+'/drum-SOFTER-')

spheres_M1 = 'Case2_Drum_PartCoordinates_M1.txt'
spheres_M2 = 'Case2_Drum_PartCoordinates_M2.txt'

hasInputSpheres = os.path.exists('{:s}'.format(inputDir) + spheres_M1)
if not hasInputSpheres:
	print("Downloading sphere file", spheres_M1)
	try:
		os.system('wget -nc -O {:s}/'.format(inputDir) + spheres_M1 + ' http://yade-dem.org/publi/data/DEM8/' + spheres_M1)
		os.system('wget -nc -O {:s}/'.format(inputDir) + spheres_M2 + ' http://yade-dem.org/publi/data/DEM8/' + spheres_M2)
	except:
		print("** probably no internet connection, grab", spheres_M1, "by yourself **")

#####################   2. YADE PART  #####################

sp_m1 = ymport.text('{:s}/'.format(inputDir) + spheres_M1, material=M1, color=(1, 0, 0))
sp_m2 = ymport.text('{:s}/'.format(inputDir) + spheres_M2, material=M2, color=(0, 0, 1))

drum_width = 0.06
drum_center = Vector3(0,0,0)
drum_thickness = 0.005# KB: assumed by myself
drum_segments = 50
drum_R_in = 0.1
drum_R_out = drum_R_in + drum_thickness

angles = np.linspace(0, 2 * pi, drum_segments)

drum_polyhedra = []
for angle in angles:
    vertices = []
    for y_side in [-1,1]:
        for R in [drum_R_in, drum_R_out]:
            for angle_shift in [- pi / (drum_segments-1), pi / (drum_segments-1)]:
                y_part = Vector3(0, 0.5 * y_side * drum_width, 0)
                xz_part = R * Vector3(sin(angle + angle_shift), 0 , cos(angle + angle_shift))
                vertices += [drum_center + y_part + xz_part]
    drum_polyhedra += [polyhedra_utils.polyhedra(O.materials[Steel], v = vertices, color = (0,1,0), fixed = True)]
drum_ids = O.bodies.append(drum_polyhedra)
#polyhedra drum sides
for side in [-1,1]:
    vertices = [Vector3( drum_R_out, side * drum_width / 2, drum_R_out),
                Vector3( -drum_R_out, side * drum_width / 2, drum_R_out),
                Vector3( drum_R_out, side * drum_width / 2, -drum_R_out),
                Vector3( -drum_R_out, side * drum_width / 2, -drum_R_out),
                Vector3( drum_R_out, side * (drum_width / 2 + drum_thickness), drum_R_out),
                Vector3( -drum_R_out, side * (drum_width / 2 + drum_thickness), drum_R_out),
                Vector3( drum_R_out, side * (drum_width / 2 + drum_thickness), -drum_R_out),
                Vector3( -drum_R_out, side * (drum_width / 2 + drum_thickness), -drum_R_out)]
    drum_wall = polyhedra_utils.polyhedra(O.materials[Steel], v = vertices, color = (0,1,0), fixed = True)
    drum_wall.shape.wire = True
    drum_ids += [O.bodies.append(drum_wall)]


## Engines
O.engines = [
        ForceResetter(),
        InsertionSortCollider([Bo1_Polyhedra_Aabb(), Bo1_Facet_Aabb()], label="collider"),
        InteractionLoop(
                [Ig2_Polyhedra_Polyhedra_PolyhedraGeom(), Ig2_Facet_Polyhedra_PolyhedraGeom()],
                [
                        Ip2_PolyhedraMat_PolyhedraMat_PolyhedraPhys()
                ],
                [Law2_PolyhedraGeom_PolyhedraPhys_Volumetric()],
        ),
        NewtonIntegrator(damping=0, gravity=[0, 0, -9.81], label="newton"),
        RotationEngine(
                dead=1, rotateAroundZero=True, zeroPoint=(0, 0, 0), rotationAxis=(0, 1, 0), angularVelocity=angularVelocity, ids=drum_ids, label='rotation'
        ),
        PyRunner(command = "exporter.exportPolyhedra(what = {'col':'b.shape.color','m':'b.state.mass'})", virtPeriod = 0.05, initRun = True),
        PyRunner(command = "controller(startTime = startTime, simulatedTime = simulatedTime)", virtPeriod = 0.01, initRun = True)
]

# -------------------------------------------------------------------- #

NSTEPS = 1000

##!!! limit number of bodies for testing purposes, set limN1 and limN2 to '-1' to include all the particles
limN1 = 50
limN2 = 50
sp = sp_m1[:limN1] + sp_m2[:limN2] 

# replace spheres with polyhedra
poly = []

cube_vertices = [Vector3(-1,-1,-1),
                Vector3(1,-1,-1),
                Vector3(-1,1,-1),
                Vector3(1,1,-1),
                Vector3(-1,-1,1),
                Vector3(1,-1,1),
                Vector3(-1,1,1),
                Vector3(1,1,1)]


##############
for sph in sp:
    r = sph.shape.radius
    col = sph.shape.color
    pos = sph.state.pos
    mat = sph.material
    half_d = r / 2 * (4 * pi / 3) ** (1 / 3)
    v = [vv * half_d + pos for vv in cube_vertices]
    poly += [polyhedra_utils.polyhedra(material = mat, v = v, color = col)]

O.bodies.append(poly)

#collider.verletDist = 1e-4  # 10% of smallest radius
collider.verletDist = 1e-5 #! KB: temporarily changed 

O.dt=0.5*PWaveTimeStep()

#### measurement of Cundall number
O.run(1, True)
t1 = time.time()
O.run(NSTEPS, True)
t2 = time.time()
print("num. bodies:", len([b for b in O.bodies]), " ", len(O.bodies))
print("CPU wall time for ", NSTEPS, " iterations:", t2 - t1, "; Cundall number =", len(sp) * NSTEPS / (t2 - t1))


############## run 
O.run()

