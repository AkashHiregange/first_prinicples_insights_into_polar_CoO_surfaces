from ase import Atoms
from ase.calculators.aims import Aims
from ase.optimize import BFGS
from ase.io import read, write
from ase.io.trajectory import Trajectory
from ase.constraints import ExpCellFilter

# Old method of settings variables
#import os
#os.environ['ASE_AIMS_COMMAND']="mpirun -np "+os.environ['SLURM_NTASKS']+" /home/scw1057/software/fhi-aims/bin/aims."+os.environ['VERSION']+".scalapack.mpi.x"
#os.environ['AIMS_SPECIES_DIR']="/home/scw1057/software/fhi-aims/species_defaults/light"   # Light settings

#New method:
from carmm.run.aims_path import set_aims_command
set_aims_command(hpc="hawk", basis_set="intermediate", defaults=2020)

# Build molecule
crys = read('geometry.in')

xcorr = 'HSE06'

# Old method of setting up calculator
#calc = Aims(xc='PBE',
#            output=['dipole'],
#            sc_accuracy_etot=1e-6,
#            sc_accuracy_eev=1e-3,
#            sc_accuracy_rho=1e-6,
#            sc_accuracy_forces=1e-4,
#            use_pimd_wrapper=['localhost', port],
#           )

# New method that gives a default calculator
from carmm.run.aims_calculator import get_aims_and_sockets_calculator
sockets_calc, fhi_calc = get_aims_and_sockets_calculator(dimensions=3)

from carmm.run.aims_calculator import get_k_grid
k_grid = get_k_grid(crys, sampling_density=0.0234)

#k_grid = (1,1,1)

# Change some FHI-aims calculation settings
fhi_calc.set(
         spin='collinear',
	 xc_pre=['pbe', 50],
         xc=('hse06', 0.11),
         hse_unit='bohr',
         compute_forces=True,
         compute_analytical_stress=True,
         k_grid=k_grid,
         relativistic=('atomic_zora','scalar'),
         occupation_type=('gaussian','0.01'),
         n_max_pulay=20,
         charge_mix_param=0.05,
         sc_accuracy_etot=1e-6,
         sc_accuracy_eev=1e-3,
         sc_accuracy_rho=1e-6,
         sc_accuracy_forces=1e-4,
        )


crys.set_calculator(sockets_calc)

# Setup optimisation
ecf = ExpCellFilter(crys)

# Setup optimisation
dynamics = BFGS(ecf)
traj = Trajectory(f'Co3O4Opt_{xcorr}.traj', 'w', crys)
dynamics.attach(traj)

# Run optimisation
dynamics.run(fmax=0.01)

crys.write(f'Co3O4Opt_{xcorr}.xyz')

print('from the .xyz file')

crys = read(f'Co3O4Opt_{xcorr}.xyz')
print(f" Total energy: {crys.get_potential_energy()}")
print(f" Cell Volume: {crys.get_volume()}")
print(f" Cell parameters: {crys.get_cell_lengths_and_angles()}")

print('from the .traj file')

atoms = read(f'Co3O4Opt_{xcorr}.traj')
print(f" Total energy: {atoms.get_potential_energy()}")
print(f" Cell Volume: {atoms.get_volume()}")
print(f" Cell parameters: {atoms.get_cell_lengths_and_angles()}")

# At the end of a sockets calculation, you MUST close the calculator for safety
sockets_calc.close()
                          

