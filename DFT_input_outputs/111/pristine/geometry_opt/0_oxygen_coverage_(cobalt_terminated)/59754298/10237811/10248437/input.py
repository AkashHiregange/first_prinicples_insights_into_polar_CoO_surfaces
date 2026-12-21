from ase import Atoms
from ase.calculators.aims import Aims
from ase.optimize import BFGS
from ase.io import read, write
from ase.io.trajectory import Trajectory
from ase.constraints import ExpCellFilter
from ase.build import surface
from ase.visualize import view
from ase.optimize.optimize import Dynamics
from carmm.utils.save_wavefunction_prev_step import irun

Dynamics.irun = irun

from carmm.run.aims_path import set_aims_command
set_aims_command(hpc="archer2", basis_set="intermediate", defaults=2020)

# Build molecule
surface = read('2_layer_freezed.traj')
#surface.rattle(stdev=0.01)

from carmm.run.aims_calculator import get_aims_calculator
fhi_calc = get_aims_calculator(dimensions=2, xc='libxc MGGA_X_RSCAN+MGGA_C_RSCAN')

from carmm.run.aims_calculator import get_k_grid
k_grid = get_k_grid(surface, sampling_density=0.0234)

# Change some FHI-aims calculation settings
fhi_calc.set(
         spin='collinear',
         override_warning_libxc="true",
         compute_forces=True,
         use_dipole_correction='True',
         evaluate_work_function=' ',
         k_grid=k_grid,
         n_max_pulay=40,
         occupation_type=('gaussian', '0.05'),
         charge_mix_param=0.05,
         force_correction=True,
         elsi_restart=('read_and_write', 10),
         elsi_restart_use_overlap=True,
         relativistic=('atomic_zora','scalar'),
         sc_accuracy_eev=1e-3,
         sc_accuracy_rho=1e-6,
         sc_accuracy_etot=1e-6
        )

surface.set_calculator(fhi_calc)
#surface_opt = BFGS(surface)
#traj = Trajectory('2_layer_freezed.traj', 'a',surface) 
#surface_opt.attach(traj) # starting BFGS optimisation
#surface_opt.run(fmax=0.01)
#optimised_surface=read("2_layer_freezed.traj")
energy_opt_surface = surface.get_potential_energy()
print('energy with a tighter convergence settings: ', energy_opt_surface)

