import sys
import numpy as np
from numpy.typing import NDArray
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from mpl_toolkits.mplot3d import Axes3D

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
    Y = sinTheta * (r*sinPhi + alpha*cosPhi)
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
    y = sinTheta * (r*sinPhi + alpha*cosPhi)
    z = r*cosTheta

    ax.plot_surface(x, y, z, color="tab:orange", alpha=0.12, linewidth=0)
    return Patch(color="tab:orange", alpha=0.12, label="Ergosphere")


def read_output(path: str) -> tuple[dict[str, float], NDArray[np.float64]]:
    """
    Reads the file written by the C++ code: a '#Header' section of 'key = value' lines,
    then a '#Data' section of three rows (x, y, z in cks), one column per sample.
    Returns the header and the trajectory as an array of shape (3, n_samples).
    """
    header: dict[str, float] = {}
    rows: list[NDArray[np.float64]] = []
    section = ""
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                section = line[1:].strip().lower()
                continue
            if section == "header":
                key, value = line.split("=", 1)
                header[key.strip()] = float(value)
            elif section == "data":
                rows.append(np.array(line.split(), dtype=np.float64))

    if len(rows) != 3:
        raise ValueError(f"Expected 3 data rows (x, y, z) in '{path}', found {len(rows)}")
    return header, np.vstack(rows)


def plot_trajectory(ax: Axes3D, x: NDArray[np.float64], t: NDArray[np.float64] | None = None):
    """
    Draws the trajectory x of shape (3, n_samples), in cks coordinates.
    If the sample times t are given, the curve is colored by time, otherwise it is drawn in one color.
    Returns the legend handles.
    """
    if t is None:
        ax.plot(x[0], x[1], x[2], color="tab:blue", linewidth=1.2)
    else:
        points = x.T.reshape(-1, 1, 3)
        segments = np.concatenate([points[:-1], points[1:]], axis=1)
        lc = Line3DCollection(segments, cmap="viridis", linewidth=1.2)
        lc.set_array(0.5 * (t[:-1] + t[1:]))
        ax.add_collection3d(lc)
        plt.colorbar(lc, ax=ax, shrink=0.6, pad=0.1, label="$t$ [M]")

    ax.scatter(x[0, 0], x[1, 0], x[2, 0], color="tab:green", s=40, depthshade=False)
    ax.scatter(x[0, -1], x[1, -1], x[2, -1], color="tab:red", s=40, depthshade=False)

    return [
        Line2D([], [], color="tab:blue", label="Trajectory"),
        Line2D([], [], marker="o", linestyle="", color="tab:green", label="Start"),
        Line2D([], [], marker="o", linestyle="", color="tab:red", label="End"),
    ]


def main(path: str):
    header, x = read_output(path)
    spin = header["spin"]

    theta, phi = np.meshgrid(np.linspace(0, np.pi, 50), np.linspace(0, 2*np.pi, 50))

    fig = plt.figure(figsize=(8, 8))
    ax: Axes3D = fig.add_subplot(projection="3d")

    handles = [
        draw_horizon(ax, spin, theta, phi),
        draw_ergosphere(ax, spin, theta, phi),
        *plot_trajectory(ax, x),
    ]

    # Equal scaling on all axes, so the horizon is not distorted
    lim = float(np.max(np.abs(x))) * 1.05
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-lim, lim)
    ax.set_box_aspect((1, 1, 1))

    ax.set_xlabel("$x$ [M]")
    ax.set_ylabel("$y$ [M]")
    ax.set_zlabel("$z$ [M]")
    ax.set_title(f"Particle trajectory, {x.shape[1]} samples")
    ax.legend(handles=handles, loc="upper left")

    plt.show()


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "here.csv")
