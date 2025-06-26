import argparse
from pathlib import Path

# import toml
import numpy as np
# import plotext as plt
# from scipy.optimize import curve_fit
# from colorama import Fore, Style

from fenics import File, Function
from fenics_me import Geometry



argp = argparse.ArgumentParser()
argp.add_argument('directory', type=Path)
args = argp.parse_args()

geo = Geometry.from_dir(args.directory)
V = geo.get_function_space(order=1)
m = Function(V)
u = Function(V)
m_xml = File(str(args.directory/'data_final_m.xml'))
u_xml = File(str(args.directory/'data_final_u.xml'))
m_xml >> m
u_xml >> u


Lx, Ly, _ = geo.dimensions
cols, rows = int(Lx/0.5), int(Ly/0.5)

m_data = np.array([[m(x/cols*Lx, y/rows*Ly, 0) for y in range(rows)] for x in range(cols)])
u_data = np.array([[u(x/cols*Lx, y/rows*Ly, 0) for y in range(rows)] for x in range(cols)])

np.savetxt('m_data_x.npy', m_data[:, :, 0])
np.savetxt('m_data_y.npy', m_data[:, :, 1])
np.savetxt('m_data_z.npy', m_data[:, :, 2])
np.savetxt('u_data_x.npy', u_data[:, :, 0])
np.savetxt('u_data_y.npy', u_data[:, :, 1])
np.savetxt('u_data_z.npy', u_data[:, :, 2])
