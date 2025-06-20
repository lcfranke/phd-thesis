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

# == Isotropic coupling plots ==
fig, ((ax_tl, ax_tm, ax_tr), (ax_bl, ax_bm, ax_br)) = plt.subplots(2, 3, figsize=(8, 4)) #, sharex=True, sharey=True)
# fig, ((ax_tl, ax_bl)) = plt.subplots(2, 1, figsize=(4, 3), sharex=True)

labs, Q, Ltw = np.loadtxt(
    './skyrmion_surface_twist_me_iso.csv',
    unpack=True,
)

ax_tl.plot(labs, Ltw*Q, 'o')
ax_tl.set_title(r'$\lambda_{12} = 0$, $\lambda_{11} = 2\lambda_{44}$')
ax_tl.set_ylabel(r'$L_\mathrm{tw}$ ($2A/D$)')

ax_bl.plot(labs, Q, 'o')
ax_bl.set_xlabel(r'$\lambda_{11}$')
ax_bl.set_ylabel(r'$Q_\mathrm{SkL}$ ($D/2A$)')


# == Chiral coupling plots ==
# fig, ((ax_tl, ax_bl)) = plt.subplots(2, 1, figsize=(4, 3), sharex=True)

l12, Q, Ltw = np.loadtxt(
    './skyrmion_surface_twist_me_chiral.csv',
    unpack=True,
)

ax_tm.plot(l12, Ltw*Q, 'o')
ax_tm.set_title(r'$\lambda_{11} = \lambda_{44} = 0$')

ax_bm.plot(l12, Q, 'o')
ax_bm.set_xlabel(r'$\lambda_{12}$')


# == Anisotropic coupling plots ==
# fig, ((ax_tl, ax_bl)) = plt.subplots(2, 1, figsize=(4, 3), sharex=True)

l11, l44, Q, Ltw = np.loadtxt(
    './skyrmion_surface_twist_me_cubic.csv',
    unpack=True,
)

la = l11 - 2*l44

ax_tr.plot(la, Ltw*Q, 'o')
ax_tr.set_title(r'$\lambda_{12} = 0$, $\lambda_{11} + 2\lambda_{11} = \mathrm{const.}$')

ax_br.plot(la, Q, 'o')
ax_br.set_xlabel(r'$\lambda_{11} - 2\lambda_{44}$')

plt.tight_layout()
# plt.show()
plt.savefig('skyrmion_surface_twist_sim_results.pdf', bbox_inches='tight')
