import pprint
import colorsys
import numpy as np
from mayavi.mlab import *


def to_mumax_colors_255(phi, theta):
    return (np.array([colorsys.hls_to_rgb(1-f/(2*np.pi), 0.5*(1+np.cos(t)), 1)+(1,) for f, t in zip(phi.ravel(), theta.ravel())])*255).astype(np.uint8)


def skl(x, y, chi=np.pi/2):
    return sum(np.multiply.outer((q*np.cos(chi) + np.cross(q, (0,0,1))*np.sin(chi)), np.sin(q[0]*x + q[1]*y))
               + np.multiply.outer(np.array((0, 0, 1)), np.cos(q[0]*x + q[1]*y))
               for q in map(np.array, [(1, 0, 0), (-0.5, 0.5*np.sqrt(3), 0), (-0.5, -0.5*np.sqrt(3), 0)]))


def draw_skl_arrows():
    x, y = np.mgrid[-2*np.pi:2*np.pi:np.pi/10, -2*np.pi:2*np.pi:np.pi/10]
    z = np.zeros_like(x)

    # u, v, w = skl(x, y, chi=np.pi/2)
    u, v, w = skl(x, y, chi=0)

    # normalize vector
    norm = np.sqrt(u**2 + v**2 + w**2)
    u, v, w = u/norm, v/norm, w/norm

    theta = np.arccos(w)
    phi = np.arctan2(u, v)
    c = to_mumax_colors_255(phi, theta)

    obj = quiver3d(x, y, z, u, v, w, scale_factor=0.3, scalars=np.arange(c.shape[0]), mode='arrow')
    obj.glyph.glyph_source.glyph_source.tip_length = 0.6
    obj.glyph.glyph_source.glyph_source.tip_radius = 0.2
    obj.glyph.glyph_source.glyph_source.shaft_radius = 0.1
    obj.glyph.color_mode = 'color_by_scalar'
    obj.module_manager.scalar_lut_manager.lut.table = c
    return obj


figure(bgcolor=(1,1,1))

obj = draw_skl_arrows()
view(distance=21)
move(0, 0, -2.4)
# show()
# savefig('bloch_skyrmion_lattice.png')
savefig('neel_skyrmion_lattice.png')
