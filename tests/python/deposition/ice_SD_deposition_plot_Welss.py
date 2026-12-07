import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.size'] = 20
plt.rcParams['axes.labelsize'] = 22
plt.rcParams['xtick.labelsize'] = 20
plt.rcParams['ytick.labelsize'] = 20
plt.rcParams['lines.markersize'] = 5
dir = 'data/spherical_small_crystals/'

libc_runs = [
    ('data/habit_vs_T_libcloud_Shima_2020.csv',   'no modifications',                                                  'black', '.'),
    (dir + 'gamma.csv',                           r'modified $\Gamma$',                                                'lightblue', '.'),
    (dir + 'gamma_branching.csv',                 r'modified $\Gamma$, branching threshold',                           'tab:orange', '.'),
    (dir + 'gamma_spher_below_5um.csv',           r'modified $\Gamma$, spherical up to 5 $\mu$m',                      'pink', 'x'),
    (dir + 'gamma_branching_spher_below_5um.csv', r'modified $\Gamma$, branching threshold, spherical up to 5 $\mu$m', 'green', '.'),
    #(dir + 'gamma_branching_ventilation.csv', r'modified IGF, branching, vent.($\phi$)', 'tab:orange', 'x'),
    #(dir + 'gamma_branching_ventilation_ratio_only.csv', r'modified $\Gamma$, branching threshold, vent.($\phi$) ratio only', 'tab:purple', 'x'),
    #(dir + 'gamma_branching_ventilation_avg_only.csv', r'modified $\Gamma$, branching threshold, vent.($\phi$) avg only', 'tab:red', 'x'),
]

fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(20, 11), sharex=True)
for fname, label, color, marker in libc_runs:
    df = pd.read_csv(fname)
    T = df['T[K]'].to_numpy()
    m = df['m[ug]'].to_numpy()
    a = df['a[um]'].to_numpy()
    c = df['c[um]'].to_numpy()
    rho_i = df['rho[kg/m3]'].to_numpy()

    ax1.scatter(T, m, label=label, color=color, marker=marker)
    ax2.scatter(T, a, label=label, color=color, marker=marker)
    ax3.scatter(T, c, label=label, color=color, marker=marker)
    ax4.scatter(T, rho_i, label=label, color=color, marker=marker)


def read_dat(fname):
    d = pd.read_csv(fname, header=None, names=['T[C]', 'val'], skipinitialspace=True)
    return d['T[C]'].to_numpy() + 273.15, d['val'].to_numpy()

T_m,   m     = read_dat('data/Takahashi91_m.dat')
T_a,   a     = read_dat('data/Takahashi91_a_axis.dat')
T_c,   c     = read_dat('data/Takahashi91_b_axis.dat')
T_rho, rho_i = read_dat('data/Takahashi91_rho.dat')

#rho_i_derived = m * 1e-9 / (4/3 * np.pi * a * a * c * 1e-18)
rho_i_derived = m * 1e-9 / (3 * np.sqrt(3) * a * a * c * 1e-18)
T_rho_derived = T_a

color = 'tab:red'
size = 20
mark = "^"
l = 'T91'
ax1.scatter(T_m, m, label=l, color=color, s=size, marker=mark)
ax2.scatter(T_a, a, color=color, label=l, s=size, marker=mark)
ax3.scatter(T_c, c, color=color, label=l, s=size, marker=mark)
ax4.scatter(T_rho, rho_i, label=l, color=color, s=size, marker=mark)
#ax4.scatter(T_rho_derived, rho_i_derived, label='T91 (derived)', color='blue', s = size, marker = mark)

for ax in fig.axes:
    ax.grid()

ax1.set_ylabel(r'm [$\mu$g]')
ax2.set_ylabel(r'a [$\mu$m]')
ax3.set_ylabel(r'c [$\mu$m]')
ax4.set_ylabel(r'$\rho_{app}$ [kg/m$^3$]')
ax3.set_xlabel("T [K]")
ax4.set_xlabel("T [K]")
ax1.set_yscale("log")
ax2.set_yscale("log")
ax3.set_yscale("log")
ax1.set_ylim([0.1, 35])
ax2.set_ylim([1, 2e3])
ax3.set_ylim([1, 2e3])
ax4.set_ylim([200, 1000])

handles, labels = ax1.get_legend_handles_labels()
fig.legend(handles, labels,
           loc='upper center', bbox_to_anchor=(0.5, 0.0),
           ncols=2, fontsize=22, markerscale=3, frameon=False)

plt.tight_layout()
plt.savefig("ice_habits_Welss.pdf", dpi=300, bbox_inches='tight')