from ase.io import read
import numpy as np
import matplotlib.pyplot as plt

def get_non_fixed_atom_indices(atoms):
    fixed_indices = atoms.constraints[0].get_indices()
    non_fixed_indices = [i for i in range(len(atoms)) if i not in fixed_indices]
    return non_fixed_indices

def get_rmsd_position(atoms_1, atoms_2):
    indices = get_non_fixed_atom_indices(atoms_1)
    deviation = atoms_1.get_positions()-atoms_2.get_positions()
    root_mean_squared_deviation = np.mean(np.sqrt(deviation**2), axis=1)
    # print(root_mean_squared_deviation[indices])
    # print(np.mean(root_mean_squared_deviation[indices]))
    return np.mean(root_mean_squared_deviation[indices]), root_mean_squared_deviation

traj = read('2_layer_freezed.traj@:')
traj_force_corrected = read('2_layer_freezed_force_corrected.traj@:')

fmax_list = []
fmax_corrected_list = []
for atoms in traj:
    fmax_list.append(np.max(atoms.get_forces()))
for atoms in traj_force_corrected:
    fmax_corrected_list.append(np.max(atoms.get_forces()))
fig = plt.figure()
plt.plot(range(1,len(fmax_list)+1), fmax_list, label='Without Hartree potential force correction', marker='.', color='#D55E00')
plt.plot(range(1,len(fmax_corrected_list)+1), fmax_corrected_list, linestyle='--',label='With Hartree potential force correction',
         color='#0C7BDC',marker='.')
plt.grid()
plt.ylabel(r'max force ($\mathrm{f_{max}}$) eV $\mathrm{\AA^{-1}}$')
plt.xlabel(r'Optimisation step')
plt.legend()
plt.xlim((0,38))
plt.tight_layout()
plt.savefig('max force bfgs steps hartree potential comparison.jpg', dpi=300)
plt.show()
plt.close()

rmsd_list = []

traj_final = traj[-1]
traj_force_corrected_final = traj_force_corrected[-1]
rmsd_final = get_rmsd_position(traj_final, traj_force_corrected_final)[1]

for ind, atoms in enumerate(traj):
    # print(ind)
    rmsd = get_rmsd_position(atoms, traj_force_corrected[ind])[0]
    # print(rmsd)
    rmsd_list.append(rmsd)
# print(rmsd_list)
fig = plt.figure()

plt.scatter(range(1,len(rmsd_final)+1), rmsd_final, color='#0C7BDC')
plt.grid()
plt.ylabel(r'RMSD of atomic positions ($\AA$)')
plt.xlabel(r'Atom index')
# ax[1].set_xticks(list(range(1,len(rmsd_final)+1)))
# plt.legend()
plt.tight_layout()
plt.savefig('RMSD subplot.jpg', dpi=300)
plt.show()
plt.close()