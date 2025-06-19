import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import seaborn


seaborn.set()
seaborn.set_style("whitegrid", {'axes.grid' : False})
# cp = seaborn.color_palette()
mpl.rc('text', usetex=True)
# mpl.rc('text.latex', preamble=r'\usepackage{amssymb} \usepackage{amsmath}')
mpl.rc('legend', borderpad=0.5, borderaxespad=0.5)

lw = 3

# fig, ax = plt.subplots(figsize=(5,4))
fig, (ax, ax_2) = plt.subplots(2, 1, figsize=(0.7*5,0.7*7), sharex=True)

xlim = -1.5, 1.5
phi = np.linspace(xlim[0], xlim[1], 100)

def f(phi, r, u):
    return r*phi**2 + u*phi**4 + phi**6

ax.plot(phi, f(phi, 1, 1), label=r'$r > 0$')
ax.plot(phi, f(phi, 0, 1), label=r'$r = 0$')
ax.plot(phi, f(phi, -1, 1), label=r'$r < 0$')
ax.legend(title=r'$u > 0$')

# ax.set_xlabel(r'$\phi$')
ax.set_ylabel(r'$\mathcal{F}$')
# ax.set_xlim(xlim)
ax.set_ylim((-1, 2))
# ax.set_xticks([0])
ax.set_yticks([])

ax_2.plot(phi, f(phi, 0.5, -1), label=r'$r > r_c$')
ax_2.plot(phi, f(phi, 0.25, -1), label=r'$r = r_c$')
ax_2.plot(phi, f(phi, 0, -1), label=r'$r < r_c$')
ax_2.legend(title=r'$u < 0$')

ax_2.set_xlabel(r'$\phi$')
ax_2.set_ylabel(r'$\mathcal{F}$')
ax_2.set_xlim(xlim)
ax_2.set_ylim((-0.25, 0.5))
ax_2.set_xticks([0])
ax_2.set_yticks([])

plt.tight_layout()
# plt.show()
plt.savefig('tricritical_landau_potential.pdf', bbox_inches='tight')
