"""
Check test for ThermalEngine.
The test involves the compression of a periodic assembly of particles,
considering the following thermal effects:
- Thermal conduction between particles.
- Thermal expansion of particles.
- Heat generation by energy dissipation during particle interactions.
"""
from yade import pack, ymport, plot, utils, export, timing
import numpy as np

if ('THERMAL' in features):
# PARAMETERS ==============================================================================
    # Material properties
    mat_young           = 1e6
    mat_poisson         = 0.3
    mat_friction        = 0.1
    mat_density         = 1.0
    mat_heat_capacity   = 10.0
    mat_conductivity    = 1000.0
    mat_expansion_coeff = 1e-4

    # Particle properties
    radius_avg = 0.08
    radius_var = 0.30

    # Boundary properties
    cell_size = 1.0

    # Analysis settings
    time_step_ratio = 0.1
    strain_rate     = -0.1
    limit_steps     = 10000
    global_damping  = 0.0
    global_gravity  = (0,0,0)
    temp_ref        = 302.38313967161963
    tolerance       = 1e-5

    # Thermo-mechanical settings
    thermal_frequency            = 5            # Frequency of steps for thermal solution wrt mechanical solution
    thermal_tsSafetyFactor       = 0            # Thermal sub-stepping factor (if <= 0, thermal timestep is equal to DEM unless thermalFreq is set)
    thermal_conduction           = True         # Particle-particle conduction
    thermal_useBoBMethod         = True         # BoB model for particle-particle conduction
    thermal_thermoMech           = True         # Allow thermal expansion
    thermal_heatGenerationRatio  = 10.0          # Heat generation (if > 0, heat generation is computed as a ratio of frictional energy dissipation)
    thermal_particleT0           = 300          # Initial temperature of all particles (if NaN, it can be set individually by the user)
    thermal_particleDensity      = 0            # Thermal density of all particles (if > 0, it overrides material density for thermal calculations) - Cannot be used with thermal expansion
    thermal_bndCondIsTemperature = [False,False,False,False,False,False]  # Switch between temperature (True) and no-flux (False) boundary conditions
    thermal_thermalBndCondValue  = [0,0,0,0,0,0]  # Values of temperature boundary conditions
    thermal_thermalBndFlux       = [0,0,0,0,0,0]  # Values of flux boundary conditions

# EXECUTION ===============================================================================
    # Create materials
    mat_particles = FrictMat(young=mat_young, poisson=mat_poisson, density=mat_density, frictionAngle=mat_friction)
    O.materials.append(mat_particles)

    # Set boundary properties
    O.periodic = True
    O.cell.velGrad = Matrix3(strain_rate,strain_rate,0,0,strain_rate,0,0,0,strain_rate)

    # Create particles
    sp = pack.randomPeriPack(initSize=Vector3(cell_size,cell_size,cell_size), radius=radius_avg, rRelFuzz=radius_var, seed=1)
    sp.toSimulation(material=mat_particles)

    # Set analysis parameters
    timing.reset()
    O.dt = time_step_ratio * PWaveTimeStep()
    O.dynDt = False
    O.trackEnergy = True

    # Set engines
    O.engines = [
        ForceResetter(),
        InsertionSortCollider(
            [Bo1_Sphere_Aabb()]
        ),
        InteractionLoop(
            [Ig2_Sphere_Sphere_ScGeom()],
            [Ip2_FrictMat_FrictMat_FrictPhys()],
            [Law2_ScGeom_FrictPhys_CundallStrack()]
        ),
        ThermalEngine(label = 'engineThermal', dead = False,
            advection            = False,
            bndCondIsTemperature = thermal_bndCondIsTemperature,
            conduction           = thermal_conduction,
            flowEngine           = False,
            fluidConduction      = False,
            fluidK               = 0.0,
            fluidThermoMech      = False,
            fluidBeta            = 0.0,
            heatGenerationRatio  = thermal_heatGenerationRatio,
            particleAlpha        = float('nan'), # Set individually for each particle
            particleCp           = float('nan'), # Set individually for each particle
            particleDensity      = thermal_particleDensity,
            particleK            = float('nan'), # Set individually for each particle
            particleT0           = float('nan'), # Set individually for each particle
            solidThermoMech      = False,
            thermalBndCondValue  = thermal_thermalBndCondValue,
            thermalBndFlux       = thermal_thermalBndFlux,
            thermalFreq          = thermal_frequency,
            thermoMech           = thermal_thermoMech,
            tsSafetyFactor       = thermal_tsSafetyFactor,
            useBoBMethod         = thermal_useBoBMethod
        ),
        NewtonIntegrator(label='engineNI', dead=False,
            gravity = global_gravity,
            damping = global_damping
        )
    ]

    # Set particle thermal properties individually
    for b in O.bodies:
        if isinstance(b.shape, Sphere):
            b.state.Cp    = mat_heat_capacity
            b.state.k     = mat_conductivity
            b.state.alpha = mat_expansion_coeff
            b.state.temp  = thermal_particleT0

    # Run simulation
    O.run(limit_steps, wait=True)

    # Get average temperature
    mass_list, temp_list = [], []
    for b in O.bodies:
        if isinstance(b.shape, Sphere):
            mass_list.append(b.state.mass)
            temp_list.append(b.state.temp)
    temp_avg = np.average(temp_list, weights=mass_list)
    print('Average temperature = ', temp_avg)

    # Compare current and reference results
    if abs(temp_avg-temp_ref)/temp_ref > tolerance:
        raise YadeCheckError('ThermalEngine checktest: average temperature incorrect')

else:
    print("This checkThermalEngine.py cannot be executed because ENABLE_THERMAL is disabled")
