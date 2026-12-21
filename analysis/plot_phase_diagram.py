import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

matte_hex = ['#2980B9','#E92866','#FFE82C','#D62728','#E377C2','#8C564B','#7F7F7F','#9467BD','#BCBD22','#17BECF','#AEC7E8','#FFBB78','#98DF8A','#FF9896','#C5B0D5',
             '#C49C94','#F7B6D2','#C7C7C7','#DBDB8D','#9EDAE5']
colors = {(1,1,1): matte_hex[0], (3,1,1): matte_hex[4], (3,3,1): matte_hex[3], (1,0,0): matte_hex[2]}
# Enable seaborn style
colors = sns.color_palette(None, 20).as_hex()

linestyles = [
    '-',  # solid line
    '--',  # dashed line
    '-.',  # dash-dot line
    ':',  # dotted line

    (0, (1, 1)),  # densely dotted
    (0, (5, 5)),  # loosely dashed
    (0, (3, 5, 1, 5)),  # dash-dot with long gaps
    (0, (5, 10)),  # loosely dashed with long gaps
    (0, (5, 1)),  # densely dashed
    (0, (3, 10, 1, 10)),  # dash-dot with very long gaps
    (0, (3, 5, 1, 5, 1, 5)),  # custom multi-pattern
    (0, (1, 10)),
    (0, (3, 1, 1, 1)),  # dash-dot with tight gaps
    'solid',  # long name for solid
    'dashed',  # long name for dashed
    'dashdot',  # long name for dash-dot
    'dotted',  # long name for dotted
]

mu = [0, -2.2]

# Data: surface energies (in meV/Å²) at μ_O = 0 and μ_O = 2.2 eV
surfaces = {
    '(111)-O-100': {'color': matte_hex[0], 'mu': [0, -2.2], 'gamma': [0.133, 0.275]},
    '(111)-Co-0': {'color': matte_hex[0], 'mu': [0, -2.2], 'gamma': [0.369, 0.226], },
    '(111)-O-25': {'color': matte_hex[0], 'mu': [0, -2.2], 'gamma': [0.256, 0.185]},
    '(111)-O(2,4)-50': {'color': matte_hex[0], 'mu': [0, -2.2], 'gamma': [0.179, 0.179]},
    '(111)-O-75': {'color': matte_hex[0], 'mu': [0, -2.2], 'gamma': [0.144, 0.215]},
    '(111)-O-Oct': {'color': matte_hex[0], 'mu': [0, -2.2], 'gamma': [0.150, 0.150]},
    '(311)-O-100': {'color': matte_hex[4], 'mu': [0, -2.2], 'gamma': [0.080, 0.161]},
    '(331)-O-100': {'color': matte_hex[3], 'mu': [0, -2.2], 'gamma': [0.118, 0.174]},
    '(210)': {'color': matte_hex[5], 'mu': [0, -2.2], 'gamma': [0.103, 0.103]},
    '(211)': {'color': matte_hex[6], 'mu': [0, -2.2], 'gamma': [0.180, 0.180]},
    '(311)-Co-0': {'color': matte_hex[4], 'mu': [0, -2.2], 'gamma': [0.248, 0.179]},
    '(331)-Co-0': {'color': matte_hex[3], 'mu': [0, -2.2], 'gamma': [0.234, 0.177]},
    '(100)': {'color': matte_hex[2], 'mu': [0, -2.2], 'gamma': [0.061, 0.061]},
    '(110)': {'color': matte_hex[1], 'mu': [0, -2.2], 'gamma': [0.129, 0.129]},
}

# Constants
k_B = 8.617e-5  # eV/K
T = 300  # Kelvin
p0 = 1  # atm

# μ_O range to plot (more than your data range)
mu_range = np.linspace(-2.5, 0.2, 100)

fig, ax = plt.subplots(figsize=(9, 6))

# Plot each surface extrapolated
for label, data in surfaces.items():
    m = (data['gamma'][1] - data['gamma'][0]) / (data['mu'][1] - data['mu'][0])
    b = data['gamma'][0]
    gamma_extrapolated = m * mu_range + b
    ax.plot(mu_range, gamma_extrapolated, label=label, color=colors[list(surfaces.keys()).index(label)],
            linestyle=linestyles[list(surfaces.keys()).index(label)])

# Labels and decorations
ax.set_xlabel(r"$\Delta\mu_{\mathrm{O}}$ (eV)", fontsize=12)
ax.set_ylabel(r"$E_{\mathrm{cleave}}$ (eV $\AA^{-2}$)", fontsize=12)
ax.set_xlim(-2.5, 0.2)
# ax.set_ylim(0, 6.5)


ax.axvline(-2.2, color='black', linestyle='--')
ax.axvline(0.0, color='black', linestyle='--')
# ax.axhline(0.0, color='black', linestyle='--')
ax.legend(bbox_to_anchor=(1, 1), fancybox=True)


# Secondary top x-axis: pO2
def mu_to_pO2(mu):
    return p0 * np.exp(2 * (mu + 0.27) / (k_B * T))


def pO2_to_mu(pO2):
    return 0.5 * k_B * T * np.log(pO2 / p0) + 0.27


secax = ax.secondary_xaxis('top', functions=(mu_to_pO2, pO2_to_mu))
secax.set_xlabel(r"$p_{\mathrm{O_2}}$ (atm), 300 K", fontsize=12)

# Set log scale for top axis
secax.set_xscale('log')
# ax.set_yticks(fontsize=11)
# ax.set_xticks(fontsize=11)
# secax.set_xticks([1e-20, 1e-15, 1e-10, 1e-5, 1, 1e5, 1e10])
secax.tick_params(axis='x', rotation=45)
# plt.fill_between(mu_range, -1, 0, color='grey', alpha=0.3)
plt.ylim((0, 0.4))

# plt.title("Surface Free Energy vs Δμₒ and $p_{O_2}$", fontsize=14)
plt.tight_layout()
plt.savefig('chemical potential vs Cleavage energy AFM CoO.png', dpi=700)
# plt.show()

import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

# Enable seaborn style
colors = sns.color_palette(None, 20).as_hex()

linestyles = [
    '-',  # solid line
    '--',  # dashed line
    '-.',  # dash-dot line
    ':',  # dotted line

    (0, (1, 1)),  # densely dotted
    (0, (5, 5)),  # loosely dashed
    (0, (3, 5, 1, 5)),  # dash-dot with long gaps
    (0, (5, 10)),  # loosely dashed with long gaps
    (0, (5, 1)),  # densely dashed
    (0, (3, 10, 1, 10)),  # dash-dot with very long gaps
    (0, (3, 5, 1, 5, 1, 5)),  # custom multi-pattern
    (0, (1, 10)),
    (0, (3, 1, 1, 1)),  # dash-dot with tight gaps
    'solid',  # long name for solid
    'dashed',  # long name for dashed
    'dashdot',  # long name for dash-dot
    'dotted',  # long name for dotted
]

mu = [0, -2.2]

# Data: surface energies (in meV/Å²) at μ_O = 0 and μ_O = 2.2 eV
surfaces = {
    '(111)-O-100': {'color': colors[3], 'mu': [0, -2.2], 'gamma': [-0.39, 1.88]},
    '(111)-Co-0': {'color': colors[0], 'mu': [0, -2.2], 'gamma': [5.83, 3.55], },
    '(111)-O-25': {'color': colors[1], 'mu': [0, -2.2], 'gamma': [3.46, 2.32]},
    '(111)-O(2,4)-50': {'color': colors[2], 'mu': [0, -2.2], 'gamma': [1.88, 1.88]},
    '(111)-O-75': {'color': colors[2], 'mu': [0, -2.2], 'gamma': [0.50, 1.64]},
    '(111)-O-Oct': {'color': colors[4], 'mu': [0, -2.2], 'gamma': [1.64, 1.64]},
    '(311)-O-100': {'color': colors[5], 'mu': [0, -2.2], 'gamma': [0.0328, 1.332]},
    '(331)-O-100': {'color': colors[6], 'mu': [0, -2.2], 'gamma': [0.38, 1.28]},
    '(210)': {'color': colors[6], 'mu': [0, -2.2], 'gamma': [1.42, 1.42]},
    '(211)': {'color': colors[6], 'mu': [0, -2.2], 'gamma': [2.01, 2.01]},
    '(311)-Co-0': {'color': colors[7], 'mu': [0, -2.2], 'gamma': [3.6, 2.49]},
    '(331)-Co-0': {'color': colors[8], 'mu': [0, -2.2], 'gamma': [3.05, 2.15]},
    '(100)': {'color': colors[9], 'mu': [0, -2.2], 'gamma': [0.97, 0.97]},
    '(110)': {'color': colors[10], 'mu': [0, -2.2], 'gamma': [1.77, 1.77]},
}

# Constants
k_B = 8.617e-5  # eV/K
T = 300  # Kelvin
p0 = 1  # atm

# μ_O range to plot (more than your data range)
mu_range = np.linspace(-2.5, 0.2, 100)

fig, ax = plt.subplots(figsize=(9, 6))

# Plot each surface extrapolated
for label, data in surfaces.items():
    m = (data['gamma'][1] - data['gamma'][0]) / (data['mu'][1] - data['mu'][0])
    b = data['gamma'][0]
    gamma_extrapolated = m * mu_range + b
    ax.plot(mu_range, gamma_extrapolated / 16.021675, label=label, color=colors[list(surfaces.keys()).index(label)],
            linestyle=linestyles[list(surfaces.keys()).index(label)])

# Labels and decorations
ax.set_xlabel(r"$\Delta\mu_{\mathrm{O}}$ (eV)", fontsize=12)
ax.set_ylabel(r"$\gamma$ (eV $\AA^{-2}$)", fontsize=12)
ax.set_xlim(-2.5, 0.2)
# ax.set_ylim(0, 6.5)


ax.axvline(-2.2, color='black', linestyle='--')
ax.axvline(0.0, color='black', linestyle='--')
# ax.axhline(0.0, color='black', linestyle='--')
ax.legend(bbox_to_anchor=(1, 1), fancybox=True)


# Secondary top x-axis: pO2
def mu_to_pO2(mu):
    return p0 * np.exp(2 * (mu + 0.27) / (k_B * T))


def pO2_to_mu(pO2):
    return 0.5 * k_B * T * np.log(pO2 / p0) + 0.27


secax = ax.secondary_xaxis('top', functions=(mu_to_pO2, pO2_to_mu))
secax.set_xlabel(r"$p_{\mathrm{O_2}}$ (atm), 300 K", fontsize=12)

# Set log scale for top axis
secax.set_xscale('log')
# ax.set_yticks(fontsize=11)
# ax.set_xticks(fontsize=11)
# secax.set_xticks([1e-20, 1e-15, 1e-10, 1e-5, 1, 1e5, 1e10])
secax.tick_params(axis='x', rotation=45)
plt.fill_between(mu_range, -1, 0, color='grey', alpha=0.3)
plt.ylim((0, 0.4))

# plt.title("Surface Free Energy vs Δμₒ and $p_{O_2}$", fontsize=14)
plt.tight_layout()
plt.savefig('chemical potential vs surface energy AFM CoO.png', dpi=700)
# plt.show()

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

'''
CoO RS surface energies as a function of number of oxygens on the surface, both oxygen rich and poor data has been plotted
'''

_111_oxygen_rich = [5.83,3.46,1.88,-0.39]
_111_oxygen_poor = [3.55,2.32,1.88,1.88]
_311_oxygen_rich = [3.6,0.0328]
_311_oxygen_poor = [2.49,1.332]
_331_oxygen_rich = [3.05,0.38]
_331_oxygen_poor = [2.15,1.28]

number_of_oxygens_111 = [0,0.035052338,0.070104675,0.14020935]
number_of_oxygens_311 = [0,0.073221923]
number_of_oxygens_331 = [0,0.055713539]


fig = plt.figure(figsize=(6,5))
plt.plot(number_of_oxygens_111, np.array(_111_oxygen_rich)/16.021675, color='#E69F00', linestyle = '-', marker='o', label='(111) - oxygen rich')
# plt.scatter(number_of_oxygens_111, _111_oxygen_rich, color='#E69F00', marker='o')
plt.plot(number_of_oxygens_111, np.array(_111_oxygen_poor)/16.021675, color='#E69F00', linestyle = '--', marker='o', label='(111) - oxygen poor')
# plt.scatter(number_of_oxygens_111, _111_oxygen_poor, color='#E69F00', marker='o')
plt.plot(number_of_oxygens_311, np.array(_311_oxygen_rich)/16.021675, color='#56B4E9', linestyle = '-', marker='v', label='(311) - oxygen rich')
# plt.scatter(number_of_oxygens_311, _311_oxygen_rich, color='#56B4E9', marker='v')
plt.plot(number_of_oxygens_311, np.array(_311_oxygen_poor)/16.021675, color='#56B4E9', linestyle = '--', marker='v', label='(311) - oxygen poor')
# plt.scatter(number_of_oxygens_311, _311_oxygen_poor, color='#56B4E9', marker='v')
plt.plot(number_of_oxygens_331, np.array(_331_oxygen_rich)/16.021675, color='#009E73', linestyle = '-', marker='^', label='(331) - oxygen rich')
# plt.scatter(number_of_oxygens_331, _331_oxygen_rich, color='#009E73', marker='^')
plt.plot(number_of_oxygens_331, np.array(_331_oxygen_poor)/16.021675, color='#009E73', linestyle = '--', marker='^', label='(331) - oxygen poor')
# plt.scatter(number_of_oxygens_331, _331_oxygen_poor, color='#009E73', )
plt.legend()
# plt.axhline(y=0, color='black', linestyle='--')
plt.xlabel('Number of oxygens per unit area (Å$^{-2}$)', fontsize=11)
plt.ylabel(r'$\gamma$ (eV $\AA$$^{-2}$)',fontsize=11)
plt.yticks(fontsize=11)
plt.xticks(fontsize=11)
plt.tight_layout()
plt.fill_between([-0.01,0.15], -0.06, 0, color='grey', alpha=0.3)
plt.xlim((-0.01,0.15))
plt.ylim((-0.06,0.4))
plt.gca().yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
plt.savefig('AFM-oxygen rich and oxygen poor.jpg', dpi=700)
# plt.show()