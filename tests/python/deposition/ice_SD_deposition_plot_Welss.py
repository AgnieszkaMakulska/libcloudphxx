import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams['font.size'] = 15
plt.rcParams['lines.markersize'] = 3

# UWLCM (libcloudph++) runs: (file, label, color, c-axis color)
libc_runs = [
    ('data/habit_vs_T_libcloud_Shima_2020.csv',                           'no modifications',                                                  'tab:blue',      'tab:blue'),
    ('data/habit_vs_T_libcloud_Welss_IGF_branching.csv',                  'modified IGF, branching',                         'tab:green',  'tab:green'),
    ('data/habit_vs_T_libcloud_Welss_IGF_branching_ventilation.csv',     r'modified IGF, branching, vent.($\phi$)',                               'tab:orange', 'tab:orange'),
    ('data/habit_vs_T_libcloud_Welss_IGF_branching_ventilation_density.csv',  r'modified IGF, branching, vent.($\phi$), $\rho_{dep}$',                 'tab:purple', 'tab:purple'),
    #('data/habit_vs_T_libcloud_Welss_IGF_branching_ventilation_size_constr.csv',  r'modified IGF, branching, vent.($\phi$), $\rho_{dep}$ JH2015, spherical below 10~$\mu$m', 'violet', 'violet'),
 ]

fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(16, 10), sharex=True)

for fname, label, color, color_c in libc_runs:
    df = pd.read_csv(fname)
    T = df['T[K]'].to_numpy()
    m = df['m[ug]'].to_numpy()
    a = df['a[um]'].to_numpy()
    c = df['c[um]'].to_numpy()
    rho_i = df['rho[kg/m3]'].to_numpy()

    ax1.scatter(T, m, label=label, color=color)
    ax2.scatter(T, a, label=label, color=color_c)
    ax3.scatter(T, c, label=label, color=color)
    ax4.scatter(T, rho_i, label=label, color=color)


def read_dat(fname):
    d = pd.read_csv(fname, header=None, names=['T[C]', 'val'], skipinitialspace=True)
    return d['T[C]'].to_numpy() + 273.15, d['val'].to_numpy()

T_m,   m     = read_dat('data/Takahashi91_m.dat')
T_a,   a     = read_dat('data/Takahashi91_a_axis.dat')
T_c,   c     = read_dat('data/Takahashi91_b_axis.dat')
#T_rho, rho_i = read_dat('data/Takahashi91_rho.dat')

rho_i = m * 1e-9 / (4/3 * np.pi * a * a * c * 1e-18)
T_rho = T_a

color = 'tab:red'
size = 20
mark = "^"
l = 'Takahashi 1991'
ax1.scatter(T_m, m, label=l, color=color, s = size, marker = mark)
ax2.scatter(T_a, a, color=color, label=l, s = size, marker = mark)
ax3.scatter(T_c, c, color=color, label=l, s = size, marker = mark)
ax4.scatter(T_rho, rho_i, label=l, color=color, s = size, marker = mark)

for ax in fig.axes:
    ax.legend(fontsize=10)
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
ax1.set_ylim([0.1, 20])
ax2.set_ylim([1, 2e3])
ax3.set_ylim([1, 2e3])
#ax4.set_ylim([250, 950])
plt.tight_layout()
plt.savefig("ice_habits_Welss.png", dpi=300)