import argparse
import numpy as np
from numpy.typing import NDArray
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from mpl_toolkits.mplot3d import Axes3D

# All the colors of both the matplotlib and the html plot.
# Use hex codes or CSS names ("black"): plotly does not know matplotlib names like "tab:blue".
COLORS: dict[str, str] = {
    "horizon": "black",
    "singularity": "black",
    "ergosphere": "blue",
    "streamlines": "#9467bd",
    "trajectory": "#1f77b4",
    "start": "#2ca02c",
    "end": "#d62728",
    "time_cmap": "viridis", # matplotlib colormap, for a trajectory colored by time
}


def sks_to_cks(r: np.ndarray | float, theta: np.ndarray, phi: np.ndarray, spin: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    sinTheta = np.sin(theta)
    sinPhi = np.sin(phi)
    cosPhi = np.cos(phi)

    x = sinTheta * (r*cosPhi - spin*sinPhi)
    y = sinTheta * (r*sinPhi + spin*cosPhi)
    z = r * np.cos(theta)
    return x, y, z


def horizon_surface(spin: float, theta: np.ndarray, phi: np.ndarray):
    """
    The outer event horizon r+ = 1 + sqrt(1 - spin^2), in cks coordinates
    """
    return sks_to_cks(1 + np.sqrt(1 - spin*spin), theta, phi, spin)


def ergosphere_surface(spin: float, theta: np.ndarray, phi: np.ndarray):
    """
    The outer ergosurface (static limit) r_E = 1 + sqrt(1 - a^2 cos^2(theta))
    in cks coordinates.
    It is the outer boundary of the ergosphere. It touches the horizon at the poles and reaches r = 2, an equatiorial radius of sqrt(4 + a^2), at the equator.
    """
    return sks_to_cks(1 + np.sqrt(1 - (spin * np.cos(theta)) ** 2), theta, phi, spin)


def draw_horizon(ax: Axes3D, spin: float, theta: np.ndarray, phi: np.ndarray):
    X, Y, Z = horizon_surface(spin, theta, phi)
    ax.plot_surface(X, Y, Z, color=COLORS["horizon"], alpha=0.25, linewidth=0)

    ax.scatter(0, 0, 0, color=COLORS["singularity"], alpha=0.35, s=120, edgecolors="none")
    return Patch(color=COLORS["horizon"], alpha=0.25, label=f"BH ($\\alpha = {spin:g}$)")


def draw_ergosphere(ax: Axes3D, spin: float, theta: np.ndarray, phi: np.ndarray):
    x, y, z = ergosphere_surface(spin, theta, phi)
    ax.plot_surface(x, y, z, color=COLORS["ergosphere"], alpha=0.12, linewidth=0)
    return Patch(color=COLORS["ergosphere"], alpha=0.12, label="Ergosphere")


def read_output(path: str) -> tuple[dict[str, float], NDArray[np.float64], list[NDArray[np.float64]]]:
    """
    Reads the file written by the C++ code: a '#Header' section of 'key = value' lines,
    then a '#Data' section of three rows (x, y, z in cks), one column per sample,
    then a '#Streamlines' section with three such rows for every magnetic field line.
    Returns the header, the trajectory as an array of shape (3, n_samples), and the
    streamlines, each of shape (3, n_points).
    """
    header: dict[str, float] = {}
    rows: list[NDArray[np.float64]] = []
    line_rows: list[NDArray[np.float64]] = []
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
            elif section == "streamlines":
                line_rows.append(np.array(line.split(), dtype=np.float64))

    if len(rows) != 3:
        raise ValueError(f"Expected 3 data rows (x, y, z) in '{path}', found {len(rows)}")
    if len(line_rows) % 3 != 0:
        raise ValueError(f"Expected 3 rows (x, y, z) per streamline in '{path}', found {len(line_rows)} rows in total")
    streamlines = [np.vstack(line_rows[i:i+3]) for i in range(0, len(line_rows), 3)]
    return header, np.vstack(rows), streamlines


def plot_trajectory(ax: Axes3D, x: NDArray[np.float64], t: NDArray[np.float64] | None = None) -> list[Line2D]:
    """
    Draws the trajectory x of shape (3, n_samples), in cks coordinates.
    If the sample times t are given, the curve is colored by time, otherwise it is drawn in one color.
    Returns the legend handles.
    """
    if t is None:
        ax.plot(x[0], x[1], x[2], color=COLORS["trajectory"], linewidth=1.2)
    else:
        points = x.T.reshape(-1, 1, 3)
        segments = np.concatenate([points[:-1], points[1:]], axis=1)
        lc = Line3DCollection(segments, cmap=COLORS["time_cmap"], linewidth=1.2)
        lc.set_array(0.5 * (t[:-1] + t[1:]))
        ax.add_collection3d(lc)
        plt.colorbar(lc, ax=ax, shrink=0.6, pad=0.1, label="$t$ [M]")

    ax.scatter(x[0, 0], x[1, 0], x[2, 0], color=COLORS["start"], s=40, depthshade=False)
    ax.scatter(x[0, -1], x[1, -1], x[2, -1], color=COLORS["end"], s=40, depthshade=False)

    return [
        Line2D([], [], color=COLORS["trajectory"], label="Trajectory"),
        Line2D([], [], marker="o", linestyle="", color=COLORS["start"], label="Start"),
        Line2D([], [], marker="o", linestyle="", color=COLORS["end"], label="End"),
    ]


def plot_streamlines(ax: Axes3D, lines: list[NDArray[np.float64]]) -> list[Line2D]:
    """
    Draws the magnetic field lines, each of shape (3, n_points), in cks coordinates.
    Returns the legend handles.
    """
    if not lines:
        return []
    ax.add_collection3d(Line3DCollection([line.T for line in lines], colors=COLORS["streamlines"], linewidths=0.6, alpha=0.35))
    return [Line2D([], [], color=COLORS["streamlines"], linewidth=1, alpha=0.6, label=f"Magnetic field lines ({len(lines)})")]


def clip(x: NDArray[np.float64], lim: float) -> NDArray[np.float64]:
    """
    x with the points outside the box [-lim, lim]^3 set to nan, which are not drawn:
    matplotlib does not clip 3D curves at the limits of the axes.
    """
    return np.where(np.all(np.abs(x) <= lim, axis=0), x, np.nan)


def join_lines(lines: list[NDArray[np.float64]]) -> NDArray[np.float32]:
    """
    All the lines in one array of shape (3, n), with a nan column after each, where the curve is interrupted.
    Single precision, which is what the GPU draws.
    """
    gap = np.full((3, 1), np.nan)
    return np.hstack([part for line in lines for part in (line, gap)]).astype(np.float32)


def save_html(html: str, spin: float, x: NDArray[np.float64], streamlines: list[NDArray[np.float64]], lim: float, title: str):
    """
    Writes an interactive plot in a self-contained html file, which opens in any browser, also offline.
    Plotly draws 3D traces with WebGL, so on the GPU if the browser has hardware acceleration.
    """
    import plotly.graph_objects as go # only needed here

    theta, phi = np.meshgrid(np.linspace(0, np.pi, 60), np.linspace(0, 2*np.pi, 60))

    def surface(xyz: tuple[np.ndarray, np.ndarray, np.ndarray], color: str, opacity: float, name: str) -> go.Surface:
        xs, ys, zs = xyz
        return go.Surface(x=xs.astype(np.float32), y=ys.astype(np.float32), z=zs.astype(np.float32),
                          colorscale=[[0, color], [1, color]], showscale=False,
                          opacity=opacity, name=name, showlegend=True, hoverinfo="skip",
                          contours={c: {"highlight": False} for c in "xyz"})

    def point(i: int, color: str, name: str) -> go.Scatter3d:
        return go.Scatter3d(x=x[0, [i]], y=x[1, [i]], z=x[2, [i]], mode="markers", name=name,
                            marker={"color": color, "size": 5})

    fig = go.Figure()
    fig.add_trace(surface(horizon_surface(spin, theta, phi), COLORS["horizon"], 0.6, f"BH (α = {spin:g})"))
    fig.add_trace(surface(ergosphere_surface(spin, theta, phi), COLORS["ergosphere"], 0.2, "Ergosphere"))

    if streamlines:
        # One trace for all the lines: one trace per line would be far too slow
        joined = join_lines(streamlines)
        fig.add_trace(go.Scatter3d(x=joined[0], y=joined[1], z=joined[2], mode="lines", connectgaps=False, hoverinfo="skip", opacity=0.35,
                                   line={"color": COLORS["streamlines"], "width": 1.5}, name=f"Magnetic field lines ({len(streamlines)})"))

    orbit = x.astype(np.float32)
    fig.add_trace(go.Scatter3d(x=orbit[0], y=orbit[1], z=orbit[2], mode="lines", connectgaps=False, name="Trajectory",
                               line={"color": COLORS["trajectory"], "width": 4}))
    fig.add_trace(point(0, COLORS["start"], "Start"))
    fig.add_trace(point(-1, COLORS["end"], "End"))

    # Equal scaling on all axes, so the horizon is not distorted
    axis = {"range": [-lim, lim], "showspikes": False}
    fig.update_layout(
        title=title,
        scene={"xaxis": {**axis, "title": "x [M]"}, "yaxis": {**axis, "title": "y [M]"}, "zaxis": {**axis, "title": "z [M]"},
               "aspectmode": "cube"},
        legend={"x": 0.01, "y": 0.98, "itemsizing": "constant"},
        margin={"l": 0, "r": 0, "b": 0, "t": 50})
    fig.write_html(html, include_plotlyjs=True, config={"displaylogo": False, "responsive": True})
    print(f"Saved '{html}'")


def main(path: str, lim: float | None = None, html: str | None = None):
    """
    lim: half the width of the box drawn, in units of M. By default everything fits in it.
    html: if given, an interactive plot is saved in this file, instead of opening a matplotlib window.
    """
    header, x, streamlines = read_output(path)
    n_samples = x.shape[1]
    if lim is None:
        lim = float(max(np.max(np.abs(curve)) for curve in (x, *streamlines))) * 1.05
    else:
        x = clip(x, lim)
        streamlines = [clip(line, lim) for line in streamlines]
        streamlines = [line for line in streamlines if not np.all(np.isnan(line))]
    spin = header["spin"]
    title = f"Particle trajectory, {n_samples} samples"

    if html is not None:
        save_html(html, spin, x, streamlines, lim, title)
        return

    theta, phi = np.meshgrid(np.linspace(0, np.pi, 50), np.linspace(0, 2*np.pi, 50))

    fig = plt.figure(figsize=(8, 8))
    ax: Axes3D = fig.add_subplot(projection="3d")

    handles = [
        draw_horizon(ax, spin, theta, phi),
        draw_ergosphere(ax, spin, theta, phi),
        *plot_streamlines(ax, streamlines),
        *plot_trajectory(ax, x),
    ]

    # Equal scaling on all axes, so the horizon is not distorted
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-lim, lim)
    ax.set_box_aspect((1, 1, 1))

    ax.set_xlabel("$x$ [M]")
    ax.set_ylabel("$y$ [M]")
    ax.set_zlabel("$z$ [M]")
    ax.set_title(title)
    ax.legend(handles=handles, loc="upper left")

    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Plots the particle trajectory and the magnetic field lines")
    parser.add_argument("path", help="the output file of gr-particles")
    parser.add_argument("--lim", type=float, help="draw only the box [-lim, lim]^3, in units of M")
    parser.add_argument("--html", metavar="FILE", help="save an interactive plot in this .html file, to open in a browser (needs plotly)")
    args = parser.parse_args()
    main(args.path, args.lim, args.html)
