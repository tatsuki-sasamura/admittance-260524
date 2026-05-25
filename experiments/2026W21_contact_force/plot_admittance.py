# %%
"""Admittance vs. contact force: one 4-panel figure per frequency window.

For each frequency window (folder) the full contact-force series is
overlaid in a single figure of four panels:

    (a) |Y|   admittance magnitude        (mS)
    (b) arg Y  admittance phase            (deg)
    (c) G      conductance  = Re(Y)        (mS)
    (d) B      susceptance  = Im(Y)        (mS)

Curves are coloured by stage displacement ``d`` (mm) -- the proxy for
contact force (larger d -> more spring compression -> higher force) --
from dark (low force) to bright (high force).

Raw data is read from the OneDrive dataset resolved by
``admittance_260524.config`` (``ADM_DATA_ROOT``); nothing is written back
there. Figures are saved to ``plots/<window>.png`` at the repo root.

Run from the repo root::

    python experiments/2026W21_contact_force/plot_admittance.py
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D

from admittance_260524 import config
from admittance_260524.io_hioki import load_window

S_TO_MS = 1e3  # siemens -> millisiemens


def _plot_window(window: str, out_dir: Path) -> Path:
    sweeps = load_window(config.window_dir(window))

    # Colour by contact force (d): dark = low force, bright = high force.
    d_vals = np.array([s.d_mm for s in sweeps])
    norm = Normalize(d_vals.min(), d_vals.max())
    colors = mpl.colormaps["viridis"](norm(d_vals))

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.4), sharex=True)
    (ax_mag, ax_ph), (ax_g, ax_b) = axes

    panels = [
        (ax_mag, lambda s: s.mag_y * S_TO_MS, r"$|Y|$ (mS)", "(a)"),
        (ax_ph, lambda s: s.phase_y_deg, r"$\arg Y$ (deg)", "(b)"),
        (ax_g, lambda s: s.conductance * S_TO_MS, r"$G$ (mS)", "(c)"),
        (ax_b, lambda s: s.susceptance * S_TO_MS, r"$B$ (mS)", "(d)"),
    ]

    for ax, fn, ylabel, tag in panels:
        for s, c in zip(sweeps, colors):
            ax.plot(s.freq_hz / 1e6, fn(s), color=c, lw=0.8)
        ax.set_ylabel(ylabel)
        ax.set_title(tag, loc="left", fontsize="medium")
        ax.margins(x=0)
    for ax in (ax_g, ax_b):
        ax.set_xlabel("Frequency (MHz)")

    # One shared legend for the contact-force series.
    handles = [
        Line2D([], [], color=c, lw=1.2, label=f"d = {s.d_mm:g} mm")
        for s, c in zip(sweeps, colors)
    ]
    fig.legend(
        handles=handles,
        title="stage displacement",
        loc="center left",
        bbox_to_anchor=(1.0, 0.5),
        frameon=False,
        fontsize="small",
    )
    fig.suptitle(f"Admittance vs. contact force — {window}", y=1.0)
    fig.tight_layout()

    out_path = out_dir / f"{window}.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "windows",
        nargs="*",
        default=list(config.WINDOWS),
        help="frequency-window folder name(s); default: all three",
    )
    args = parser.parse_args()

    out_dir = config.ROOT_DIR / "plots"
    out_dir.mkdir(parents=True, exist_ok=True)

    for window in args.windows:
        out_path = _plot_window(window, out_dir)
        print(f"[plot] {window}: saved {out_path}")


if __name__ == "__main__":
    main()
