import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib as mpl

sns.set()

mpl.rc('text', usetex=True)
mpl.rc('font', size=40)

alpha = 0.3
x = np.linspace(-0.5, 0.5, 100)
r = x - 0.7*np.sign(x)*np.abs(x)**(1-alpha)

plt.plot(x, r, '-', color='black', lw=2) #, label='')

plt.xticks([0])
plt.yticks([0])
plt.xlabel(r'$x$', fontsize=30)
plt.ylabel(r'$r$', fontsize=30)
# plt.legend(loc=3, fontsize=12)
# plt.show()
plt.tight_layout()
plt.savefig('larkin_pikin_parameter.pdf')
