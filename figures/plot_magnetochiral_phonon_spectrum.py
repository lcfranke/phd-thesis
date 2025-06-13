from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import seaborn


seaborn.set()
seaborn.set_style("whitegrid", {'axes.grid' : False})
cp = seaborn.color_palette()
mpl.rc('text', usetex=True)
# mpl.rc('text.latex', preamble=r'\usepackage{amssymb} \usepackage{amsmath}')
mpl.rc('legend', borderpad=0.5, borderaxespad=0.5)


lw = 3

fig, ax = plt.subplots(figsize=(5,4))

q, m1, m2, m3, m4 = np.loadtxt(
    './magnetochiral_spectrum_cso_chiral.csv',
    delimiter=',',
    unpack=True,
)

ax.plot(q, m4)
ax.plot(q, m1)
ax.plot(q, m2)
ax.plot(q, m3)
# ax_tl.legend(title=r'$\lambda_{12} = 0$, $\lambda_{11} = 2\lambda_{44}$')
ax.set_xlabel(r'$q_\parallel$ ($D/2A$)')
ax.set_ylabel(r'$\omega$ ($\gamma D^2/2A$)')
ax.set_xlim((-0.75, 0.75))
ax.set_ylim((0, 6))


plt.tight_layout()
# plt.show()
plt.savefig('magnetochiral_phonon_spectrum.pdf', bbox_inches='tight')
