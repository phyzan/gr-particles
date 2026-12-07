import numpy as np
# import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from mpl_toolkits.mplot3d import Axes3D  # pyright: ignore[reportMissingTypeStubs]

def draw_horizon(ax: Axes3D, spin: float, theta: np.ndarray, phi: np.ndarray):
    """
    The outer event horizon r+ = 1 + sqrt(1 - spin^2), in cks coordinates
    """

    alpha = spin
    r = 1 + np.sqrt(1 - alpha*alpha)

    sinTheta = np.sin(theta)
    sinPhi = np.sin(phi)
    cosPhi = np.cos(phi)

    X = sinTheta * (r*cosPhi - alpha*sinPhi)
    Y = sinTheta * (r*sinPhi - alpha*cosPhi)
    Z = r * np.cos(theta)

    ax.plot_surface(X, Y, Z, color="black", alpha=0.25, linewidth=0)

    ax.scatter(0, 0, 0, color="black", alpha=0.35, s=120, edgecolors="none")
    return Patch(color="black", alpha=0.25, label=f"BH ($\\alpha = {alpha:g}$)")


def draw_ergosphere(ax: Axes3D, spin: float, theta: np.ndarray, phi: np.ndarray):
    """
    The outer ergosurface (static limit) r_E = 1 + sqrt(1 - a^2 cos^2(theta))
    in cks coordinates.
    It is the outer boundary of the ergosphere. It touches the horizon at the poles and reaches r = 2, an equatiorial radius of sqrt(4 + a^2), at the equator.
    """

    alpha = spin

    sinTheta = np.sin(theta)
    sinPhi = np.sin(phi)
    cosPhi = np.cos(phi)
    cosTheta = np.cos(theta)

    r = 1 + np.sqrt(1 - (alpha * cosTheta) ** 2)
    x = sinTheta * (r*cosPhi - alpha*sinPhi)
    y = sinTheta * (r*sinPhi - alpha*cosPhi)
    z = r*cosTheta

    ax.plot_surface(x, y, z, color="tab:orange", alpha=0.12, linewidth=0)
    return Patch(color="tab:orange", alpha=0.12, label="Ergosphere")

# def plot_trajectory(t: np.ndarray, x: np.ndarray, coords: str, )    

