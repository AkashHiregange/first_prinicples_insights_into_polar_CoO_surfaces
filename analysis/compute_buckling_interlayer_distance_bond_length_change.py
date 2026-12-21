import os
from ase.io import read
import numpy as np

def load_xyz(path):
    """
    Load an xyz (single frame). Returns (symbols_list, positions Nx3 numpy array).
    Uses ASE if available (keeps ordering), otherwise fallback.
    """
    atoms = read(path)
    syms = atoms.get_chemical_symbols()
    pos = atoms.get_positions()
    ind = list(range(len(atoms)))
    z_coord = pos[:, 2]
    sym_z_coord = list(zip(syms, ind, z_coord))
    sorted_z_coor_list = np.array(sorted(sym_z_coord, key=lambda x: x[2]))
    return syms, ind, np.array(pos), sorted_z_coor_list


def layers_by_z(sorted_list_by_z, number_of_layers, z_coordinates, z_gap_tol=0.5):
    """
    Identify topmost n_layers by iteratively grouping atoms starting from max z.
    z_gap_tol: grouping tolerance in Å (atoms within this z-distance are considered same layer).
    Returns a list of lists: indices per layer, layer 0 = topmost.
    """

    min_z = min(sorted_list_by_z[:, 2].astype(float))
    max_z = max(sorted_list_by_z[:, 2].astype(float))
    # print(min_z, max_z, 'slab length along the z-axis: ', float(max_z) - float(min_z))
    partition_z = np.round(np.linspace(float(max_z), float(min_z),number_of_layers),2)
    # print(f'partition in the z-axis: {partition_z}')
    z_coordinates = np.round(z_coordinates, 2)
    layers = []
    for i, z in enumerate(partition_z):
        if i==0:
            layer_ind = list(np.where(z_coordinates == z)[0])
        else:
            layer_ind = list(np.where((z_coordinates>=z) & (z_coordinates<partition_z[i-1]))[0])
        layers.append(layer_ind)
    return layers

def compute_buckling_within_a_layer(initial_xyz, final_xyz, layers_list):
    """
    :param initial_xyz:
    :param final_xyz:
    :param layers_list:
    :return:
    """
    buckling_value_by_layers_all = [] # the index here refers to layers. 0 index defines the buckling for 1 layer
    buckling_value_by_layers_O = []
    buckling_value_by_layers_Co = []
    surface_intial = read(initial_xyz)
    surface_final = read(final_xyz)
    z_position_initial = np.array(surface_intial.get_positions())[:,2]
    z_position_final = np.array(surface_final.get_positions())[:,2]

    O_ind = [atom.index for atom in surface_intial if atom.symbol == 'O']
    # print(O_ind)
    O_layers_list = [[x for x in sublist if x in O_ind] for sublist in layers_list]
    # print(O_layers_list)

    for layer in O_layers_list:
        buckling_array  = np.round(z_position_final[layer] - z_position_initial[layer],3)
        buckling_value_by_layers_O.append(np.mean(buckling_array))

    Co_ind = [atom.index for atom in surface_intial if atom.symbol == 'Co']
    # print(Co_ind)
    Co_layers_list = [[x for x in sublist if x in Co_ind] for sublist in layers_list]
    # print(Co_layers_list)

    for layer in Co_layers_list:
        buckling_array = np.round(z_position_final[layer] - z_position_initial[layer], 3)
        buckling_value_by_layers_Co.append(np.mean(buckling_array))

    for layer in layers_list:
        buckling_array  = np.round(z_position_final[layer] - z_position_initial[layer],3)
        buckling_value_by_layers_all.append(np.mean(np.abs(buckling_array)))

    return buckling_value_by_layers_all, buckling_value_by_layers_O, buckling_value_by_layers_Co


def interlayer_distances(initial_xyz, final_xyz, layers_list):
    """
    :param initial_xyz:
    :param final_xyz:
    :param layers_list:
    :return:
    """

    surface_intial = read(initial_xyz)
    surface_final = read(final_xyz)
    z_position_initial = np.array(surface_intial.get_positions())[:,2]
    z_position_final = np.array(surface_final.get_positions())[:,2]
    z_position_initial_for_layers = [z_position_initial[layer] for layer in layers_list]
    z_position_final_for_layers = [z_position_final[layer] for layer in layers_list]
    # print(layers_list)
    # print(z_position_initial_for_layers)
    interlayer_distance_initial = [np.mean(z_position_initial_for_layers[i+1])-np.mean(z_position_initial_for_layers[i]) for i in
                                   range(len(z_position_initial_for_layers)-1)]

    interlayer_distance_final = [np.mean(z_position_final_for_layers[i + 1] - np.mean(z_position_final_for_layers[i])) for i in
                                   range(len(z_position_final_for_layers) - 1)]

    interlayer_relaxation = (np.abs(np.array(interlayer_distance_final))-np.abs(np.array(interlayer_distance_initial)))/np.abs(np.array(interlayer_distance_initial))

    return np.round(interlayer_relaxation*100,2)

def bond_length_analysis(initial_xyz, final_xyz, layers_list):
    """
    :param initial_xyz:
    :param final_xyz:
    :param layers_list:
    :return:
    """

    surface_intial = read(initial_xyz)
    surface_intial.pbc = (True, True, False)
    surface_final = read(final_xyz)
    surface_final.pbc = (True, True, False)

    Co_ind = [atom.index for atom in surface_intial if atom.symbol == 'Co']
    O_ind = [atom.index for atom in surface_intial if atom.symbol == 'O']

    Co_layers_list = [[x for x in sublist if x in Co_ind] for sublist in layers_list]

    distances_initial = np.array(surface_intial.get_all_distances(mic=True))
    distances_final = np.array(surface_final.get_all_distances(mic=True))

    bond_length_initial_for_layers = []
    bond_length_final_for_layers = []
    for layer in Co_layers_list:
        distances_within_coordination_sphere_initial = distances_initial[layer][:,O_ind].flatten()
        mean_bond_length_within_coordination_sphere_initial = np.mean(distances_within_coordination_sphere_initial[np.where(distances_within_coordination_sphere_initial<2.2)[0]])
        bond_length_initial_for_layers.append(mean_bond_length_within_coordination_sphere_initial)
        distances_within_coordination_sphere_final = distances_final[layer][:, O_ind].flatten()
        mean_bond_length_within_coordination_sphere_final = np.mean(distances_within_coordination_sphere_final[
                                                                          np.where(
                                                                              distances_within_coordination_sphere_final < 2.2)[
                                                                              0]])
        bond_length_final_for_layers.append(mean_bond_length_within_coordination_sphere_final)

    change_in_bond_length_wrt_bulk = (np.array(bond_length_final_for_layers)-np.array(bond_length_initial_for_layers))/np.array(bond_length_initial_for_layers)
    return list(change_in_bond_length_wrt_bulk*100)


file_structure = [['100_initial.in', '100_final.traj', 12],['110_initial.in', '110_final.traj', 7],
                  ['111_0_initial.xyz', '111_0_final.xyz', 7], ['111_1_initial.xyz', '111_1_final.xyz', 7],
                  ['111_25_initial.in', '111_25_final.traj', 7], ['111_50_initial.in', '111_50_final.traj', 7],
                  ['111_75_initial.in', '111_75_final.traj', 7], ['111_oct_initial.in', '111_oct_final.traj', 7],
                  ['311_0_initial.in', '311_0_final.traj', 12],['311_1_initial.in', '311_1_final.traj', 12],
                  ['331_0_initial.in', '331_0_final.traj', 8],['331_1_initial.in', '331_1_final.traj', 8],
                  ['211_initial.in', '211_final.traj', 6], ['210_initial.in', '210_final.traj', 6]]

for structure in file_structure:
    print(structure)
    print('-'*15)
    print(structure[0]+'\n')
    syms, ind, position, sorted_list = load_xyz(structure[0])
    layers = layers_by_z(sorted_list, structure[2], position[:, 2])
    a, b, c = compute_buckling_within_a_layer(structure[0], structure[1], layers_list=layers)
    print(a, b, c)
    print(structure[0], interlayer_distances(structure[0], structure[1], layers_list=layers))
    print(structure[0], bond_length_analysis(structure[0], structure[1], layers_list=layers))
    print('-' * 15+'\n')
