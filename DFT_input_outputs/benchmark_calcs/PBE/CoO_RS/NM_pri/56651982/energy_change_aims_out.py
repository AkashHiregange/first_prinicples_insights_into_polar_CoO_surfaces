from ase import Atoms
from ase.calculators.aims import Aims
from ase.optimize import BFGS
from ase.io import read, write
from ase.io.trajectory import Trajectory
from ase.constraints import ExpCellFilter
from ase.build import surface
from ase.visualize import view

f = open('aims.out', 'r')
lines = f.readlines()

eig_value_change = []
tot_energy_change = []
scf_step = []
for line in lines:
    if '  | Change of sum of eigenvalues' in line:
        eig_value = line.split()[7]
        eig_value_change.append(float(eig_value))
    elif '  | Change of total energy' in line:
        tot_energy_value = line.split()[6]
        tot_energy_change.append(float(tot_energy_value))
    elif 'End self-consistency iteration' in line:
        scf_step.append(int(line.split()[4]))

print(eig_value_change)
print(tot_energy_change)
print(scf_step)


import matplotlib.pyplot as plt

fig, ax = plt.subplots(2,1)
ax[0].plot(scf_step[:30], eig_value_change[:30])
ax[0].set_title('eigenvalue change')
ax[1].plot(scf_step[:30], tot_energy_change[:30])
ax[0].set_title('Energy change')
#ax[0,1].plot(scf_step[102:], eig_value_change[102:])
#ax[1,1].plot(scf_step[102:], tot_energy_change[102:])
plt.show()
