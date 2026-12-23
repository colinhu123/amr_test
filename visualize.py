import argparse
import struct
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.collections import PatchCollection
from matplotlib.patches import Rectangle, Patch


# ============================================================
# Configuration
# ============================================================

MAGIC = b"AMR1DB01"
VERSION = 1

EMPTY = 0
ACTIVE = 1
COVERED = 2
GHOST = 3

STATE_NAMES = {
    EMPTY: "EMPTY",
    ACTIVE: "ACTIVE",
    COVERED: "COVERED",
    GHOST: "GHOST",
}

STATE_COLORS = {
    EMPTY: "#E5E7EB",
    ACTIVE: "#2E9B62",
    COVERED: "#E4A33D",
    GHOST: "#5289CF",
}


# ============================================================
# Binary IO
# ============================================================

def read_struct(file, fmt):
    size = struct.calcsize(fmt)
    data = file.read(size)

    if len(data) != size:
        raise EOFError("Unexpected end of binary file")

    return struct.unpack(fmt, data)


def read_amr(filename):

    with open(filename, "rb") as f:

        magic = f.read(8)

        if magic != MAGIC:
            raise ValueError(
                f"Invalid AMR file: {filename}, magic={magic}"
            )

        version, = read_struct(f, "<I")

        if version != VERSION:
            raise ValueError(
                f"Unsupported version: {version}"
            )

        time, = read_struct(f, "<d")
        r, = read_struct(f, "<Q")
        nlevels, = read_struct(f, "<Q")

        # Base grid information
        x0, dx, nx = read_struct(f, "<ddQ")

        levels = []

        cell_dtype = np.dtype([
            ("state", "u1"),
            ("u", "<f8"),
        ])

        for l in range(nlevels):

            # Level information
            level_id, = read_struct(f, "<Q")
            local_x0, local_dx, local_nx = read_struct(
                f, "<ddQ"
            )

            raw = f.read(local_nx * cell_dtype.itemsize)

            if len(raw) != local_nx * cell_dtype.itemsize:
                raise EOFError(
                    f"Incomplete payload at level {l}"
                )

            cells = np.frombuffer(
                raw,
                dtype=cell_dtype,
            ).copy()

            # Cell-centered coordinates
            x = local_x0 + (
                np.arange(local_nx) + 0.5
            ) * local_dx

            levels.append({
                "level": level_id,
                "x0": local_x0,
                "dx": local_dx,
                "nx": local_nx,
                "x": x,
                "state": cells["state"],
                "u": cells["u"],
            })

    return {
        "time": time,
        "r": r,
        "nlevels": nlevels,
        "x0": x0,
        "dx": dx,
        "nx": nx,
        "levels": levels,
    }


# ============================================================
# Analytical solution
# ============================================================

def initial_condition(x):
    return 2.0 + np.sin(2.0 * np.pi * x)


def exact_solution(x, t, a):
    return initial_condition(x - a * t)


# ============================================================
# Composite solution
# ============================================================

def active_solution(frame):

    x_list = []
    u_list = []
    dx_list = []

    for level in frame["levels"]:

        mask = level["state"] == ACTIVE

        x_list.append(level["x"][mask])
        u_list.append(level["u"][mask])

        dx_list.append(
            np.full(
                np.count_nonzero(mask),
                level["dx"],
            )
        )

    x = np.concatenate(x_list)
    u = np.concatenate(u_list)
    dx = np.concatenate(dx_list)

    order = np.argsort(x)

    return x[order], u[order], dx[order]


# ============================================================
# Error diagnostics
# ============================================================

def compute_error(frame, a):

    x, u, dx = active_solution(frame)

    exact = exact_solution(
        x,
        frame["time"],
        a,
    )

    error = np.abs(u - exact)

    l1 = np.sum(error * dx) / np.sum(dx)

    l2 = np.sqrt(
        np.sum(error**2 * dx) / np.sum(dx)
    )

    linf = np.max(error)

    return l1, l2, linf


# ============================================================
# AMR topology visualization
# ============================================================

def draw_topology(ax, frame):

    ax.clear()

    patches = []
    colors = []

    for level in frame["levels"]:

        l = level["level"]
        dx = level["dx"]

        for i in range(level["nx"]):

            x_left = level["x0"] + i * dx
            state = int(level["state"][i])

            rect = Rectangle(
                (x_left, l - 0.35),
                dx,
                0.7,
            )

            patches.append(rect)
            colors.append(STATE_COLORS[state])

    collection = PatchCollection(
        patches,
        facecolors=colors,
        edgecolors="black",
        linewidths=0.15,
    )

    ax.add_collection(collection)

    ax.set_ylim(
        -0.6,
        frame["nlevels"] - 0.4,
    )

    ax.set_yticks(
        np.arange(frame["nlevels"])
    )

    ax.set_yticklabels([
        f"Level {l}"
        for l in range(frame["nlevels"])
    ])

    ax.set_xlabel("x")
    ax.set_title("AMR topology")

    legend = [
        Patch(
            facecolor=STATE_COLORS[s],
            label=STATE_NAMES[s],
        )
        for s in [ACTIVE, COVERED, GHOST, EMPTY]
    ]

    ax.legend(
        handles=legend,
        loc="upper right",
        ncol=4,
        fontsize=8,
    )


# ============================================================
# Main visualization class
# ============================================================

class AMRVisualizer:

    def __init__(
        self,
        files,
        a=2.0,
        show_exact=True,
    ):

        self.files = files
        self.a = a
        self.show_exact = show_exact

        first = read_amr(files[0])

        self.xmin = first["x0"]

        self.xmax = (
            first["x0"]
            + first["dx"] * first["nx"]
        )

        self.x_exact = np.linspace(
            self.xmin,
            self.xmax,
            2000,
        )

        self.fig, self.axes = plt.subplots(
            3,
            1,
            figsize=(13, 9),
            sharex=True,
            gridspec_kw={
                "height_ratios": [3, 3, 1.5]
            },
        )

        self.fig.subplots_adjust(
            hspace=0.35,
            top=0.91,
            bottom=0.08,
        )

        self.level_colors = plt.get_cmap("tab10")

    # --------------------------------------------------------
    # Composite solution
    # --------------------------------------------------------

    def draw_composite(self, ax, frame):

        ax.clear()

        t = frame["time"]

        if self.show_exact:

            ax.plot(
                self.x_exact,
                exact_solution(
                    self.x_exact,
                    t,
                    self.a,
                ),
                color="black",
                linewidth=1.5,
                label="Exact solution",
            )

        for level in frame["levels"]:

            l = level["level"]
            mask = level["state"] == ACTIVE

            ax.scatter(
                level["x"][mask],
                level["u"][mask],
                s=12,
                color=self.level_colors(l % 10),
                label=f"Level {l}",
                zorder=3,
            )

        ax.set_ylabel("u")
        ax.set_title("Composite solution: ACTIVE cells")
        ax.grid(alpha=0.25)
        ax.legend(loc="upper right")

        if self.show_exact:

            l1, l2, linf = compute_error(
                frame,
                self.a,
            )

            ax.text(
                0.015,
                0.96,
                (
                    f"L1   = {l1:.4e}\n"
                    f"L2   = {l2:.4e}\n"
                    f"Linf = {linf:.4e}"
                ),
                transform=ax.transAxes,
                verticalalignment="top",
                fontfamily="monospace",
                fontsize=9,
                bbox={
                    "facecolor": "white",
                    "alpha": 0.85,
                    "edgecolor": "lightgray",
                },
            )

    # --------------------------------------------------------
    # Level-wise solution
    # --------------------------------------------------------

    def draw_levels(self, ax, frame):

        ax.clear()

        t = frame["time"]

        if self.show_exact:

            ax.plot(
                self.x_exact,
                exact_solution(
                    self.x_exact,
                    t,
                    self.a,
                ),
                "k--",
                linewidth=1.0,
                alpha=0.5,
            )

        for level in frame["levels"]:

            l = level["level"]
            color = self.level_colors(l % 10)

            x = level["x"]
            u = level["u"]
            states = level["state"]

            active = states == ACTIVE
            covered = states == COVERED
            ghost = states == GHOST

            # NaN breaks the line across EMPTY regions.
            valid_u = np.where(
                states != EMPTY,
                u,
                np.nan,
            )

            ax.plot(
                x,
                valid_u,
                color=color,
                linewidth=0.8,
                alpha=0.5,
            )

            ax.scatter(
                x[active],
                u[active],
                color=color,
                marker="o",
                s=13,
                label=f"L{l} ACTIVE",
            )

            ax.scatter(
                x[covered],
                u[covered],
                edgecolors=color,
                facecolors="none",
                marker="s",
                s=23,
                label=f"L{l} COVERED",
            )

            ax.scatter(
                x[ghost],
                u[ghost],
                color=color,
                marker="x",
                s=30,
                label=f"L{l} GHOST",
            )

        ax.set_ylabel("u")
        ax.set_title(
            "Level-wise solution: ACTIVE / COVERED / GHOST"
        )

        ax.grid(alpha=0.25)

        handles, labels = ax.get_legend_handles_labels()

        if handles:
            ax.legend(
                handles,
                labels,
                loc="upper right",
                ncol=3,
                fontsize=8,
            )

    # --------------------------------------------------------
    # Update animation frame
    # --------------------------------------------------------

    def update(self, frame_idx):

        frame = read_amr(
            self.files[frame_idx]
        )

        t = frame["time"]

        self.draw_composite(
            self.axes[0],
            frame,
        )

        self.draw_levels(
            self.axes[1],
            frame,
        )

        draw_topology(
            self.axes[2],
            frame,
        )

        for ax in self.axes:

            ax.set_xlim(
                self.xmin,
                self.xmax,
            )

        self.fig.suptitle(
            (
                "1D Static AMR — Linear Advection\n"
                f"t = {t:.6f}    "
                f"Frame {frame_idx + 1}/{len(self.files)}"
            ),
            fontsize=14,
        )

        return []

    # --------------------------------------------------------
    # Show static frame
    # --------------------------------------------------------

    def show_frame(self, frame_idx):

        self.update(frame_idx)
        plt.show()

    # --------------------------------------------------------
    # Animation
    # --------------------------------------------------------

    def animate(self, fps=20, save=None):

        animation = FuncAnimation(
            self.fig,
            self.update,
            frames=len(self.files),
            interval=1000.0 / fps,
            blit=False,
            repeat=True,
            cache_frame_data=False,
        )

        if save is not None:

            print(f"Saving animation to {save}")

            animation.save(
                save,
                writer=PillowWriter(fps=fps),
                dpi=120,
            )

            print("Animation saved.")

        else:
            plt.show()


# ============================================================
# Main
# ============================================================

def main():

    parser = argparse.ArgumentParser(
        description="1D Static AMR visualizer"
    )

    parser.add_argument(
        "directory",
        nargs="?",
        default="data",
        help="Directory containing frame_*.bin",
    )

    parser.add_argument(
        "--a",
        type=float,
        default=2.0,
        help="Advection velocity (matches constant::A in src/constant.rs)",
    )

    parser.add_argument(
        "--fps",
        type=int,
        default=20,
        help="Animation frame rate",
    )

    parser.add_argument(
        "--frame",
        type=int,
        default=None,
        help="Display a single frame",
    )

    parser.add_argument(
        "--save",
        type=str,
        default=None,
        help="Save animation or static image",
    )

    parser.add_argument(
        "--no-exact",
        action="store_true",
        help="Disable analytical solution",
    )

    args = parser.parse_args()

    directory = Path(args.directory)

    files = sorted(
        directory.glob("frame_*.bin")
    )

    if not files:
        raise FileNotFoundError(
            f"No frame_*.bin files found in {directory}"
        )

    print(f"Found {len(files)} frames")

    visualizer = AMRVisualizer(
        files,
        a=args.a,
        show_exact=not args.no_exact,
    )

    if args.frame is not None:

        idx = args.frame

        if idx < 0:
            idx += len(files)

        if not 0 <= idx < len(files):
            raise IndexError("Frame index out of range")

        visualizer.update(idx)

        if args.save:
            visualizer.fig.savefig(
                args.save,
                dpi=180,
                bbox_inches="tight",
            )
        else:
            plt.show()

    elif args.save and Path(args.save).suffix.lower() in (
        ".png", ".pdf", ".svg", ".jpg"
    ):

        visualizer.update(len(files) - 1)

        visualizer.fig.savefig(
            args.save,
            dpi=180,
            bbox_inches="tight",
        )

    else:

        visualizer.animate(
            fps=args.fps,
            save=args.save,
        )


if __name__ == "__main__":
    main()