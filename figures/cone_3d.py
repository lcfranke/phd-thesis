import os
import colorsys
import numpy as np
from mayavi.mlab import *

seaborn_blue = (0.12156862745098039, 0.4666666666666667, 0.7058823529411765)
seaborn_blue_muted = (0.2823529411764706, 0.47058823529411764, 0.8156862745098039)

def to_mumax_colors_255(phi, theta):
    return (np.array([colorsys.hls_to_rgb(1-f/(2*np.pi), 0.5*(1+np.cos(t)), 1)+(1,) for f, t in zip(phi.ravel(), theta.ravel())])*255).astype(np.uint8)

def draw_cone_arrows(fig, theta, Q, a, b, n=50):
    x = np.zeros(n)
    z = np.linspace(b, a, n)
    A = 3
    u = A*np.sin(theta)*np.sin(Q*z)
    v = A*np.sin(theta)*np.cos(Q*z)
    w = A*np.cos(theta)*np.ones(n)
    # at_neg = np.where(u < 0)
    # at_pos = np.where(u >= 0)
    obj = quiver3d(x, x, np.flip(z),
                 np.flip(u), np.flip(v), np.flip(w),
                 scalars=np.arange(n), mode='arrow')
    obj.glyph.glyph_source.glyph_source.tip_length = 0.6
    obj.glyph.glyph_source.glyph_source.tip_radius = 0.2
    obj.glyph.glyph_source.glyph_source.shaft_radius = 0.1
    obj.glyph.color_mode = 'color_by_scalar'
    obj.module_manager.scalar_lut_manager.lut.table = to_mumax_colors_255(Q*z, np.array([theta for _ in range(n)]))
    # quiver3d(x[at_pos], x[at_pos], z[at_pos], u[at_pos], v[at_pos], w[at_pos],
                 # color=seaborn_blue, mode='arrow')

fig = figure(bgcolor=(1, 1, 1))
draw_cone_arrows(fig, theta=3.14/4, Q=10, a=-1, b=1, n=20)
fname = 'cone_3d.png'
savefig(fname, size=(2000, 4000))
os.system(f'convert {fname} -gravity center -transparent white -trim {fname}')

fig = figure(bgcolor=(1, 1, 1))
draw_cone_arrows(fig, theta=3.14/2, Q=10, a=-1, b=1, n=20)
fname = 'helix_3d.png'
savefig(fname, size=(2000, 4000))
os.system(f'convert {fname} -gravity center -transparent white -trim {fname}')
