from ase import Atoms
from ase.calculators.aims import Aims
from ase.optimize import BFGS
from ase.io import read, write
from ase.io.trajectory import Trajectory
from ase.constraints import ExpCellFilter

#New method:
from carmm.run.aims_path import set_aims_command
set_aims_command(hpc="falcon_rome", basis_set="intermediate", defaults=2020)

# Build molecule
crys = read('CoO_RS_Opt_PBE_U_2.traj')

from carmm.run.aims_calculator import get_aims_calculator
fhi_calc = get_aims_calculator(dimensions=3, xc='pbe')

from carmm.run.aims_calculator import get_k_grid
k_grid = get_k_grid(crys, sampling_density=0.0234)

#k_grid = (1,1,1)

# Change some FHI-aims calculation settings
fhi_calc.set(
         spin='collinear',
         #xc_pre=['pbe', 50],
         override_warning_libxc="true",
         compute_forces=True,
         plus_u_petukhov_mixing= 1,
         plus_u={'Co':'3 d 2'},
         plus_u_matrix_control="True",
         compute_numerical_stress=True,
         k_grid=k_grid,
         elsi_restart=('read_and_write',10),
         elsi_restart_use_overlap=True,
         output=['mulliken_summary'],
         relativistic=('atomic_zora','scalar'),
         #occupation_type=('gaussian','0.01'),
         n_max_pulay=24,
         charge_mix_param=0.05,
         sc_accuracy_etot=1e-6,
         sc_accuracy_eev=1e-3,
         sc_accuracy_rho=1e-6,
         #sc_accuracy_forces=1e-4,
        )


crys.set_calculator(fhi_calc)

# Setup optimisation
#ecf = ExpCellFilter(crys)

# Setup optimisation
#dynamics = BFGS(ecf)
#traj = Trajectory(f'CoO_RS_Opt_PBE_U.traj', 'w', crys)
#dynamics.attach(traj)

# Run optimisation
#dynamics.run(fmax=0.01)

print(f" Total energy with tighter convergence criteria: {crys.get_potential_energy()}")
print(f" Cell Volume: {crys.get_volume()}")
print(f" Cell parameters: {crys.get_cell_lengths_and_angles()}")

# At the end of a sockets calculation, you MUST close the calculator for safety
                          

