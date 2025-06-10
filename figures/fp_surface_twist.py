import colorsys
import numpy as np
from mayavi.mlab import *

seaborn_blue = (0.12156862745098039, 0.4666666666666667, 0.7058823529411765)
seaborn_blue_muted = (0.2823529411764706, 0.47058823529411764, 0.8156862745098039)


def draw_kink_line():
    z = np.linspace(-10, 10, 200)
    theta = 4*np.arctan(np.exp(-z))
    x = np.cos(theta)
    y = np.sin(theta)
    return plot3d(x, y, z, tube_radius=0.025, color=seaborn_blue)


def draw_kink_arrows(a, b, n=30):
    z = np.linspace(a, b, n)
    z0 = np.log(2+np.sqrt(3))
    theta = 4*np.arctan(np.exp(-(z-z0)))
    # theta = 2*np.pi - 4*np.arctan(np.exp(-(z-z0)))
    x = np.zeros(n)
    v = np.cos(theta)
    w = np.sin(theta)
    c = (np.array([colorsys.hls_to_rgb(1-t/(2*np.pi), 0.5, 1)+(1,) for t in theta])*255).astype(np.uint8)
    obj = quiver3d(x, x, z, v, w, x, scalars=np.arange(n), mode='arrow')
    obj.glyph.color_mode = 'color_by_scalar'
    obj.module_manager.scalar_lut_manager.lut.table = c
    return obj


def draw_surface():
    n = 3
    x, y = np.mgrid[-0.75:0.76:0.5, -0.75:0.76:0.5]
    z = np.zeros(x.shape) + 0.1
    return surf(x, y, z, color=(0, 0, 0), opacity=0.3)



figure(bgcolor=(1,1,1))

draw_kink_arrows(-5, 0)
draw_surface()
# view(
move(0, 0, 2)
show()
