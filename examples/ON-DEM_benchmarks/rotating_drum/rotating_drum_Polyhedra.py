# 2025 © Karol Brzeziński <karol.brze@gmail.com>
# Rotating drum with polyhedra based on:
    # 2020 © Vasileios Angelidakis <v.angelidakis2@ncl.ac.uk>
    # 2020 © Bruno Chareyre <bruno.chareyre@grenoble-inp.fr>
    # 2020 © Robert Caulk <rob.caulk@gmail.com>

    # Benchmark of basic performance of open-source DEM simulation systems
    # Case 2: Rotating Drum

# Units: SI (m, N, Pa, kg, sec)
#####################   IMPORTS  #####################
import os
import pandas as pd
from yade import ymport, polyhedra_utils, export, plot
import numpy as np
#####################   0. HELPER FUNCTIONS  #####################
global lastExportTime 
lastExportTime = -0.1
exportInterval = 0.1

def controller(startTime, simulatedTime):
    if rotation.dead and O.time>startTime:
        rotation.dead = False
        export.textPolyhedra(outputDir+'/polyhedra_pos_after_settlement-case_{:s}_{:s}.txt'.format(case,sim_suffix))
    if O.time > startTime + simulatedTime:
        O.pause()
        plot.saveDataTxt(outputDir+'/plot-data-rotatingDrum-case_{:s}_{:s}.txt'.format(case,sim_suffix))
        export.textPolyhedra(outputDir+'/polyhedra_pos_after_mixing-case_{:s}_{:s}.txt'.format(case,sim_suffix))
    contactsNumberParticles = 0
    overlapVolumeParticles = 0
    contactsNumberParticlesWall = 0
    overlapVolumeParticlesWall = 0
    for ii in O.interactions:
        if ii.isReal:
            b1 = O.bodies[ii.id1]
            b2 = O.bodies[ii.id2]
            # extra check for polyhedra overlap, because many interactions persist that have zero force but large overlap volume (actually not overlapping polyhedra).
            if polyhedra_utils.do_Polyhedras_Intersect(b1.shape,b2.shape,b1.state,b2.state):
                if b1.material.id == Steel_id or b2.material.id == Steel_id:
                    contactsNumberParticlesWall += 1
                    if not(scGeom):
                        overlapVolumeParticlesWall += ii.geom.penetrationVolume
                else:
                    contactsNumberParticles += 1
                    if not(scGeom):
                        overlapVolumeParticles += ii.geom.penetrationVolume                
    plot.addData(time = O.time, contactsNumberParticles = contactsNumberParticles, overlapVolumeParticles = overlapVolumeParticles,
    contactsNumberParticlesWall = contactsNumberParticlesWall, overlapVolumeParticlesWall = overlapVolumeParticlesWall)
    
    ### exporting positions
    global lastExportTime 
    if O.time >= lastExportTime + exportInterval:
        lastExportTime = O.time
        df = pd.DataFrame(columns = ['BID','MatID','x','y','z','vx','vy','vz'])
        for b in O.bodies:
            if isinstance(b.shape, Polyhedra) and b.material.id != Steel_id:
                x,y,z = b.state.pos
                vx,vy,vz = b.state.vel
                df_tmp = pd.DataFrame({'BID':[b.id],'MatID':[b.material.id],'x':[x],'y':[y],'z':[z],'vx':[vx],'vy':[vy],'vz':[vz]})
                df = pd.concat([df,df_tmp])
        df.to_csv(outputDir +'/rotatingDrum-case_{:s}_{:s}_time_{:.1f}s_{:s}.csv'.format(case, 'ScGeom' if scGeom else 'volumetric',O.time,sim_suffix))
        
#####################   1. INPUT/OUTPUT  #####################


home_dir = os.path.expanduser("~") # create input and output data in user homme directory to avoid cluttering the 'trunk'

inputDir = home_dir + '/tmp/inputData'
outputDir = home_dir + '/tmp/outputData'

sim_suffix = 'v8'

# ScGeom or Volumetric
scGeom = False

if scGeom:
	Ig2 = Ig2_Polyhedra_Polyhedra_ScGeom()
	Ip2 = Ip2_ViscElMat_ViscElMat_ViscElPhys()
	Law2 = Law2_ScGeom_ViscElPhys_Basic()
else:
    Ig2 = Ig2_Polyhedra_Polyhedra_PolyhedraGeom()
    Ip2 = Ip2_PolyhedraMat_PolyhedraMat_PolyhedraPhys()
    Law2 = Law2_PolyhedraGeom_PolyhedraPhys_Volumetric()

# -------------------------------------------------------------------- #
try:
    os.mkdir(inputDir)
except:
    pass  # will pass if folders already exist

try:
    os.mkdir(outputDir)
except:
    pass  # will pass if folders already exist


data = pd.read_csv(inputDir +'/A_StartNonContactingCubes.txt', header = 5, sep = '\t', index_col = False,
    names = ["PID", "PTypeID", "PScale", "PBRadius", "PVol", "PMass", "PosCOM_x", "PosCOM_y", "PosCOM_z", "VelCOM_x", "VelCOM_y", "VelCOM_z", "PosAngQuart_w", "PosAngQuart_x", "PosAngQuart_y", "PosAngQuart_z", "VelAng_x", "VelAng_y", "VelAng_z", "Temp", "Coh"])
data_larger = data[data['PTypeID'] == 0]
data_smaler = data[data['PTypeID'] == 1]
    
largeEdge = 0.322441 * 0.01# edge of larger cubes provided by Nicolin G in cm (so called 4 mm)
smallEdge = 0.161184 * 0.01# edge of smaler cubes provided by Nicolin G in cm (so called 2 mm)

#####################   2. YADE PART  #####################
############ settings
case = 'A' # 'A' regular cubes, 'B' truncated
exporter = export.VTKExporter(outputDir+'/rotatingDrum-case_{:s}_{:s}_{:s}'.format(case, 'ScGeom' if scGeom else 'volumetric',sim_suffix))
angularVelocity = 2 * pi
startTime = 0.35
simulatedTime = 3

largerLimitN = -1# limit the number of the larger particles for testing purposes // set -1 to disable
smalerLimitN = -1# limit the number of the smaler particles for testing purposes // set -1 to disable


drum_width = 0.06
drum_center = Vector3(0,0,0)
drum_thickness = 0.005# KB: assumed by myself
drum_segments = 50
drum_R_in = 0.1
drum_R_out = drum_R_in + drum_thickness

angles = np.linspace(0, 2 * pi, drum_segments)

# mat settings
density = 2500 # computed from volumes and mass provided in start files by NG
frictionAngle = np.arctan(0.4)

# stiffness comment: 
# So far, NG only provided calibration for 1-cm cube (His result is 4N with 1e-8 volume overlap, which gives 1e-4 displacement overlap).
# As far as I understand, Blaze scales stiffness according to Hertz formula.
# Hence, in the case of linear law, I will just use decreased stiffness young_small = young_big * (size_small/size_big) ** 0.5
# For 1-cm cube I calibrated the model with 'cubeStiffness.py' file. The required young is 0.8e9
young_calibrated = 0.8e9# calibrated for 1 cm cube
if scGeom:
    young_calibrated *= 0.015 # I know this factor from calibration
young_m1 = young_calibrated * (0.322441 / 1) ** 0.5
young_m2 = young_calibrated * (0.161184  / 1) ** 0.5
young_steel = young_m1 * 10

### 

######### Materials


if scGeom:
    M1_id = O.materials.append(ViscElMat(young=young_m1, poisson=0.3, en=0.73, et=0.73, frictionAngle=frictionAngle, density=2500, label='M1'))
    M2_id = O.materials.append(ViscElMat(young=young_m2, poisson=0.3, en=0.73, et=0.73, frictionAngle=frictionAngle, density=2500, label='M2'))
    Steel_id = O.materials.append(ViscElMat(young=young_steel, poisson=0.3, en=0.73, et=0.73, frictionAngle=frictionAngle, density=7850, label='Steel'))

else:
    M1_id = O.materials.append(PolyhedraMat(young=young_m1, poisson=0.3, density=density, frictionAngle = frictionAngle, label='M1')) 

    M2_id = O.materials.append(PolyhedraMat(young=young_m2, poisson=0.3, density=density, frictionAngle = frictionAngle, label='M2'))

    # steel should be ten times stiffer than the material
    Steel_id = O.materials.append(PolyhedraMat(young=young_steel, poisson=0.3, density=7850, frictionAngle = frictionAngle, label='Steel'))

########## Bodies

drum_polyhedra = []
for angle in angles:
    vertices = []
    for y_side in [-1,1]:
        for R in [drum_R_in, drum_R_out]:
            for angle_shift in [- pi / (drum_segments-1), pi / (drum_segments-1)]:
                y_part = Vector3(0, 0.5 * y_side * drum_width, 0)
                xz_part = R * Vector3(sin(angle + angle_shift), 0 , cos(angle + angle_shift))
                vertices += [drum_center + y_part + xz_part]
    drum_polyhedra += [polyhedra_utils.polyhedra(O.materials[Steel_id], v = vertices, color = (0,1,0), fixed = True)]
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
    drum_wall = polyhedra_utils.polyhedra(O.materials[Steel_id], v = vertices, color = (0,1,0), fixed = True)
    drum_wall.shape.wire = True
    drum_ids += [O.bodies.append(drum_wall)]


## Engines
O.engines = [
        ForceResetter(),
        InsertionSortCollider([Bo1_Polyhedra_Aabb()], label="collider"),
        InteractionLoop(
                [Ig2],
                [
                        Ip2
                ],
                [Law2],
        ),
        NewtonIntegrator(damping=0.0, gravity=[0, 0, -9.81], label="newton"),
        RotationEngine(
                dead=1, rotateAroundZero=True, zeroPoint=(0, 0, 0), rotationAxis=(0, 1, 0), angularVelocity=angularVelocity, ids=drum_ids, label='rotation'
        ),
        #PyRunner(command = "exporter.exportPolyhedra(what = {'col':'b.shape.color','m':'b.state.mass', 'vel':'b.state.vel'})", virtPeriod = 0.05, initRun = True),
        PyRunner(command = "controller(startTime = startTime, simulatedTime = simulatedTime)", virtPeriod = 0.05, initRun = True)
]

# -------------------------------------------------------------------- #


# insert polyhedra particles
poly = []

if case == 'A':
    cube_vertices = [Vector3(-1,-1,-1),
                    Vector3(1,-1,-1),
                    Vector3(-1,1,-1),
                    Vector3(1,1,-1),
                    Vector3(-1,-1,1),
                    Vector3(1,-1,1),
                    Vector3(-1,1,1),
                    Vector3(1,1,1)]
elif case == 'B':
    cube_vertices = [Vector3(-1, -1, -1/3),
                    Vector3(-1, -1, 1/3),
                    Vector3(-1, -1/3, -1),
                    Vector3(-1, -1/3, 1),
                    Vector3(-1, 1/3, -1),
                    Vector3(-1, 1/3, 1),
                    Vector3(-1, 1, -1/3),
                    Vector3(-1, 1, 1/3),
                    Vector3(-1/3, -1, -1),
                    Vector3(-1/3, -1, 1),
                    Vector3(-1/3, 1, -1),
                    Vector3(-1/3, 1, 1),
                    Vector3(1/3, -1, -1),
                    Vector3(1/3, -1, 1),
                    Vector3(1/3, 1, -1),
                    Vector3(1/3, 1, 1),
                    Vector3(1, -1, -1/3),
                    Vector3(1, -1, 1/3),
                    Vector3(1, -1/3, -1),
                    Vector3(1, -1/3, 1),
                    Vector3(1, 1/3, -1),
                    Vector3(1, 1/3, 1),
                    Vector3(1, 1, -1/3),
                    Vector3(1, 1, 1/3)]    
else:
    print('\n Case defined incorrectly!')
                

# a little bit redundat two loops, but I think it is easier to read
if largerLimitN < 0:
    largerLimitN = len(data_larger)
 
for i in range(largerLimitN):
    row = data_larger.iloc[i]
    pos = (row.PosCOM_x, row.PosCOM_z, row.PosCOM_y) # note that I switchet y and z on purpose, since I have drum oriented differently than NG
    ori = Quaternion((row.PosAngQuart_x, row.PosAngQuart_z, row.PosAngQuart_y),row.PosAngQuart_w)
    color = (0,0,1)
    half_d = largeEdge / 2
    v = [vv * half_d + pos for vv in cube_vertices]
    p = polyhedra_utils.polyhedra(material = O.materials[M1_id], v = v, color = color)
    p.state.ori = ori
    poly += [p]
    
  
    
if smalerLimitN < 0:
    smalerLimitN = len(data_smaler)
    
 
for i in range(smalerLimitN):
    row = data_smaler.iloc[i]
    pos = (row.PosCOM_x, row.PosCOM_z, row.PosCOM_y) # note that I switchet y and z on purpose, since I have drum oriented differently than NG
    ori = Quaternion((row.PosAngQuart_x, row.PosAngQuart_z, row.PosAngQuart_y),row.PosAngQuart_w)
    color = (1,0,0)
    half_d = smallEdge / 2
    v = [vv * half_d + pos for vv in cube_vertices]
    p = polyhedra_utils.polyhedra(material = O.materials[M2_id], v = v, color = color)
    p.state.ori = ori
    poly += [p]
    
O.bodies.append(poly)

collider.verletDist = 0 # 

if scGeom:
    O.dt = 8.0e-6
else:
    O.dt=0.8*PWaveTimeStep()
#O.dt = 8.0e-6


############## run 
O.run()


