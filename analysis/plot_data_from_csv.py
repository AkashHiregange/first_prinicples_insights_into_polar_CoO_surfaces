import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

labels = [r'(100)', r'(111)-O-100', r'(311)-O-100', r'(331)-O-100']
facet_list_imp = ['100_A_initial.in','111_C_initial.in','211_A_initial.in','311_A_initial.in']
markers = [
    'o',  # circle
    's','D',  # diamond  # square
    '*',  # star
    '+',  # plus
    'X',  # filled x
    '^',  # triangle up
    'v',  # triangle down
    'd',  # thin diamond
    'p',  # pentagon
    'h',  # hexagon 1
    'H',  # hexagon 2
    'x',  # x
    '|',  # vertical line
    '_',  # horizontal line
    '.',  # point
    ',',  # pixel
    '<',  # triangle left
    '>',  # triangle right
]
colors = [
    '#1f77b4',  # blue
    '#ff7f0e',  # orange
    '#2ca02c',  # green
    '#9467bd',  # purple
    '#8c564b',  # brown
    '#e377c2',  # pink
    '#7f7f7f',  # gray
    '#bcbd22',  # olive
    '#17becf',  # cyan
    '#000000',  # black
    '#ff1493',  # deep pink
    '#00ced1',  # dark turquoise
    '#d62728',  # red
]

data = pd.read_csv('bond_length_change.csv')
print(data.head())

fig = plt.figure()

for i, facet in enumerate(facet_list_imp):
    # x = ['b$_1$', 'b$_2$', 'b$_3$', 'b$_4$']
    # x = ['$\Delta$d$_{12}$', '$\Delta$d$_{23}$', '$\Delta$d$_{34}$', '$\Delta$d$_{45}$']
    #      '$\Delta$d$_{56}$']
    # x=['1','2','3','4']
    # x=['12','23','34','45']
    x = ['$\Delta$r$^{\mathrm{Co-O}}_{1}$', '$\Delta$r$^{\mathrm{Co-O}}_{2}$', '$\Delta$r$^{\mathrm{Co-O}}_{3}$', '$\Delta$r$^{\mathrm{Co-O}}_{4}$']
    #      '$\Delta$d$_{56}$']]
    y = data[facet]
    plt.scatter(x, y[:4], marker=markers[i], color=colors[i], label=labels[i])
# plt.ylabel('b$_i$ (Å)')
plt.ylabel('$\Delta$r$^{\mathrm{Co-O}}_{i}$ (%)')
# plt.ylabel('$\Delta$d$_{ij}$ (%)')
plt.xlabel('$i$ (Layer number)')
# plt.xlabel('$ij$ (Adjacent layer number)')
# plt.xticks([1,2,3,4])

plt.legend()
plt.savefig('bond_length_change_plot_Co3O4.png', dpi=400)
plt.show()
