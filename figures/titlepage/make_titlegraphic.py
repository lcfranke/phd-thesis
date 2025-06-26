import pprint
import colorsys
import numpy as np
from mayavi.mlab import *


def to_mumax_colors_255(phi, theta):
    return (np.array([colorsys.hls_to_rgb(1-f/(2*np.pi), 0.5*(1+np.cos(t)), 1)+(1,) for f, t in zip(phi.ravel(), theta.ravel())])*255).astype(np.uint8)


def rearrange(fx, fy, fz):
    xcut = int(3*fx.shape[0]/4)
    ycut = int(fx.shape[1]/4)
    gx = np.append(fx[-fx.shape[0]+xcut:, :], fx[0:xcut, :], axis=0)
    gy = np.append(fy[-fx.shape[0]+xcut:, :], fy[0:xcut, :], axis=0)
    gz = np.append(fz[-fx.shape[0]+xcut:, :], fz[0:xcut, :], axis=0)
    gx = np.append(gx[:, -fx.shape[1]+ycut:], gx[:, 0:ycut], axis=1)
    gy = np.append(gy[:, -fx.shape[1]+ycut:], gy[:, 0:ycut], axis=1)
    gz = np.append(gz[:, -fx.shape[1]+ycut:], gz[:, 0:ycut], axis=1)
    return gx, gy, gz


def draw_skl_arrows():

    exaguration = 3

    ux, uy, z = map(np.loadtxt, [
        'u_data_x.npy',
        'u_data_y.npy',
        'u_data_z.npy',
    ])
    ux, uy, z = rearrange(ux, uy, z)

    Lx = 4*np.pi
    Ly = Lx/np.sqrt(3)
    x, y = np.mgrid[0:Lx:Lx/ux.shape[0], 0:Ly:Ly/ux.shape[1]]

    # xm, ym = x + exaguration*ux, y + exaguration*uy
    # zm = z*exaguration

    x, y = x + exaguration*ux, y + exaguration*uy
    z = z*exaguration

    mesh(x, y, z, color=(0,0,0),
         representation='wireframe')

    mx, my, mz = map(np.loadtxt, [
        'm_data_x.npy',
        'm_data_y.npy',
        'm_data_z.npy',
    ])
    mx, my, mz = rearrange(mx, my, mz)

    theta = np.arccos(mz*0.99)
    phi = np.arctan2(mx, my)
    c = to_mumax_colors_255(phi, theta)

    obj = quiver3d(x, y, z, mx, my, mz, scale_factor=0.3, scalars=np.arange(c.shape[0]), mode='arrow')
    obj.glyph.glyph_source.glyph_source.tip_length = 0.6
    obj.glyph.glyph_source.glyph_source.tip_radius = 0.2
    obj.glyph.glyph_source.glyph_source.shaft_radius = 0.1
    obj.glyph.color_mode = 'color_by_scalar'
    obj.module_manager.scalar_lut_manager.lut.table = c

    return obj


figure(bgcolor=(1,1,1))
obj = draw_skl_arrows()
view(azimuth=270, elevation=0, distance=21)
move(4, 0, 0)
# show()
savefig('titlegraphic.png', size=(2000, 4000))
