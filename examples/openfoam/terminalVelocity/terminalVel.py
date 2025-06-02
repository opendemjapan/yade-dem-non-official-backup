import matplotlib.pyplot as plt
<<<<<<< HEAD


=======
import numpy as np
>>>>>>> 5977c2793 (fixing the terminal velocity benchmark case. New boundary conditions and different setup is considered)
def read_data(filename):
	times = []
	velocities = []
	positions = []

	with open(filename, 'r') as file:
		# Skip header line if there is one
		header = file.readline()

		for line in file:
			# Split the line into values
			values = line.strip().split()
			if len(values) == 3:
				time, velocity, position = map(float, values)
				times.append(time)
				velocities.append(velocity)
				positions.append(position)

	return times, velocities, positions

################ Analytical solution ############
<<<<<<< HEAD
densityF = 1000
nu = 0.0001
mu = 1000 * nu
densityParticle = 1500
Radius = 0.0005
g = -9.81
=======
densityF=1000
nu=0.0001
mu=densityF*nu
densityParticle=2000
Radius=0.0005
g=-9.81

TermVel_analytical=(2*Radius*Radius*(densityParticle-densityF)*g)/(9*mu)
Reyonolds=abs(densityF*2*Radius*TermVel_analytical)/mu
print ("Reynolds number: ",Reyonolds)
print ("Terminal velocity: ",TermVel_analytical)
print ("buoyancy force: ", -4*Radius*Radius*Radius/3.*3.14159*g*(densityParticle-densityF))
>>>>>>> 5977c2793 (fixing the terminal velocity benchmark case. New boundary conditions and different setup is considered)

TermVel_analytical = (2 * Radius * Radius * (densityParticle - densityF) * g) / (9 * mu)
Reyonolds = abs(densityF * 2 * Radius * TermVel_analytical) / mu
print("Reynolds number: ", Reyonolds)
print("Terminal velocity: ", TermVel_analytical)


filename = 'data.txt'
times, velocities, positions = read_data(filename)

timeAnalytical = [times[0], times[-1]]
velAnalytical = [TermVel_analytical, TermVel_analytical]


tau = (2 * densityParticle * Radius**2) / (9 * mu)
velAnalytical_time = [TermVel_analytical * (1 - np.exp(-t / tau)) for t in times]

timePlot = []
velPlot = []
for t, v in zip(times, velAnalytical_time):
    if v > TermVel_analytical * 0.99:
        timePlot.append(t)
        velPlot.append(v)
    else:
        break



zAnalytical = [
    positions[0] + TermVel_analytical * (t + tau * np.exp(-t / tau) - tau)
    for t in times
]



################ Plots ############

plt.figure(figsize=(10, 5))
# Plot Time vs Velocity
plt.plot(times, velocities, marker='None', linestyle='--', color='b')
plt.plot(timePlot, velPlot, linestyle='-', color='k', label='Analytical')

plt.xlabel('Time [s]')
plt.ylabel('Velocity [m/s]')
plt.xlim(0, timePlot[-1] * 1.1)
plt.tight_layout()
plt.savefig("terminalVel.png")


plt.figure(figsize=(10, 5))
# Plot Time vs Position
plt.plot(times, positions, marker='None', linestyle='--', color='b',label='yade-OF')
plt.ylabel('Position [m]')
plt.xlabel('Time [s]')
plt.plot(times, zAnalytical, linestyle='-', color='k', label='Analytical')
plt.tight_layout()
plt.legend()
plt.savefig("terminalPos.png")
plt.show()
