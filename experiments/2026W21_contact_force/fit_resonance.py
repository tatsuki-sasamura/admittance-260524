# %%
"""Fit each resonance with the BVD model; plot f_s and Q vs contact force.

For the two fine windows -- the lower mode (``fine_1.87-1.95MHz``, ~1.90 MHz)
and the upper mode (``fine_2.01-2.08MHz``, ~2.04 MHz) -- every contact-force
sweep is fitted with a Butterworth-Van Dyke model (see
``admittance_260524.bvd``). The wide overview scan is intentionally excluded:
it has only ~3-7 points across each peak, too coarse for a reliable Q.

Outputs (repo ``plots/``):
  * ``resonance_vs_force.png`` -- f_s(d) and Q_m(d) for both modes
  * ``fit_quality_<window>.png`` -- measured vs fitted G, and the G-B circle,
    for every sweep (sanity-check every fit)
  * ``fit_results.csv`` -- full table of fitted + derived parameters

Run from the repo root::

    python experiments/2026W21_contact_force/fit_resonance.py
"""
from __future__ import annotations

import csv

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize

from admittance_260524 import config
from admittance_260524.bvd import BVDFit, bvd_admittance, fit_bvd
from admittance_260524.io_hioki import Sweep, load_window

# (folder, short mode label, plot colour)
MODES = [
    ("fine_1.87-1.95MHz", "lower (~1.90 MHz)", "tab:blue"),
    ("fine_2.01-2.08MHz", "upper (~2.04 MHz)", "tab:red"),
]
S_TO_MS = 1e3


def _fit_window(window: str) -> tuple[list[Sweep], list[BVDFit]]:
    sweeps = load_window(config.window_dir(window))
    fits = [fit_bvd(s.freq_hz, s.conductance + 1j * s.susceptance) for s in sweeps]
    return sweeps, fits


def _plot_fit_quality(window: str, sweeps, fits, out_dir):
    d_vals = np.array([s.d_mm for s in sweeps])
    norm = Normalize(d_vals.min(), d_vals.max())
    colors = mpl.colormaps["viridis"](norm(d_vals))

    fig, (ax_g, ax_c) = plt.subplots(1, 2, figsize=(7.4, 3.4))
    for s, ft, c in zip(sweeps, fits, colors):
        sel = (s.freq_hz >= ft.f_lo) & (s.freq_hz <= ft.f_hi)
        f, g, b = s.freq_hz[sel], s.conductance[sel], s.susceptance[sel]
        # measured G (points) + fitted G (line)
        ax_g.plot(f / 1e6, g * S_TO_MS, ".", ms=2, color=c, alpha=0.5)
        f_dense = np.linspace(ft.f_lo, ft.f_hi, 800)
        g_fit = bvd_admittance(f_dense, ft.g_max, ft.f_s, ft.q_m, ft.c0).real
        ax_g.plot(f_dense / 1e6, g_fit * S_TO_MS, "-", lw=0.8, color=c,
                  label=f"d={s.d_mm:g} mm")
        # admittance (G-B) circle: measured points + fitted circle
        ax_c.plot(g * S_TO_MS, b * S_TO_MS, ".", ms=2, color=c, alpha=0.5)
        y_fit = bvd_admittance(f_dense, ft.g_max, ft.f_s, ft.q_m, ft.c0)
        ax_c.plot(y_fit.real * S_TO_MS, y_fit.imag * S_TO_MS, "-", lw=0.8, color=c)

    ax_g.set_xlabel("Frequency (MHz)")
    ax_g.set_ylabel(r"$G$ (mS)")
    ax_g.set_title("(a) conductance: data vs BVD fit", loc="left", fontsize="medium")
    ax_g.legend(fontsize="xx-small", ncol=2)
    ax_c.set_xlabel(r"$G$ (mS)")
    ax_c.set_ylabel(r"$B$ (mS)")
    ax_c.set_title("(b) admittance circle", loc="left", fontsize="medium")
    ax_c.set_aspect("equal", adjustable="datalim")
    fig.suptitle(f"BVD fit quality — {window}", y=1.0)
    fig.tight_layout()
    out = out_dir / f"fit_quality_{window}.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def _plot_vs_force(results, out_dir):
    fig, (ax_f, ax_q) = plt.subplots(1, 2, figsize=(7.2, 3.2))
    for window, label, color in MODES:
        rows = sorted((r for r in results if r["window"] == window), key=lambda r: r["d_mm"])
        d = [r["d_mm"] for r in rows]
        f0 = rows[0]["f_s"]  # reference = lowest-force point of this mode
        # Modes are ~140 kHz apart, so plot the shift Δf_s to expose the
        # sub-kHz within-mode trend; absolute f_s is in the legend + CSV.
        dfs = [(r["f_s"] - f0) / 1e3 for r in rows]
        lab = f"{label}, $f_s^0$={f0/1e6:.4f} MHz"
        ax_f.plot(d, dfs, "o-", color=color, ms=4, label=lab)
        ax_q.plot(d, [r["q_m"] for r in rows], "o-", color=color, ms=4, label=label)
    ax_f.axhline(0, color="0.6", lw=0.5, zorder=0)
    ax_f.set_xlabel("stage displacement $d$ (mm)")
    ax_f.set_ylabel(r"$\Delta f_s$ (kHz, rel. to $f_s^0$)")
    ax_f.set_title("(a) series-resonance shift", loc="left", fontsize="medium")
    ax_f.legend(fontsize="xx-small")
    ax_q.set_xlabel("stage displacement $d$ (mm)")
    ax_q.set_ylabel(r"$Q_m$")
    ax_q.set_title("(b) quality factor", loc="left", fontsize="medium")
    ax_q.legend(fontsize="small")
    fig.suptitle("Resonance vs. contact force (BVD fit)", y=1.0)
    fig.tight_layout()
    out = out_dir / "resonance_vs_force.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def main() -> None:
    out_dir = config.ROOT_DIR / "plots"
    out_dir.mkdir(parents=True, exist_ok=True)

    results = []
    for window, label, _ in MODES:
        sweeps, fits = _fit_window(window)
        q = _plot_fit_quality(window, sweeps, fits, out_dir)
        print(f"[fit] {window}: saved {q}")
        for s, ft in zip(sweeps, fits):
            results.append({"window": window, "mode": label, "d_mm": s.d_mm,
                            "f_s": ft.f_s, "q_m": ft.q_m, "f_p": ft.f_p,
                            "k2_eff": ft.k2_eff, "r_m": ft.r_m, "l_m": ft.l_m,
                            "c_m": ft.c_m, "c0": ft.c0, "g_max": ft.g_max,
                            "r2_g": ft.r2_g, "n_pts": ft.n_pts})

    vs = _plot_vs_force(results, out_dir)
    print(f"[fit] saved {vs}")

    csv_path = out_dir / "fit_results.csv"
    with open(csv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["window", "mode", "d_mm", "f_s_MHz", "Q_m", "f_p_MHz", "k2_eff",
                    "R_m_ohm", "L_m_mH", "C_m_fF", "C0_pF", "G_max_mS", "R2_G", "n_pts"])
        for r in results:
            w.writerow([r["window"], r["mode"], f"{r['d_mm']:g}",
                        f"{r['f_s']/1e6:.5f}", f"{r['q_m']:.1f}", f"{r['f_p']/1e6:.5f}",
                        f"{r['k2_eff']:.5f}", f"{r['r_m']:.3f}", f"{r['l_m']*1e3:.4f}",
                        f"{r['c_m']*1e15:.4f}", f"{r['c0']*1e12:.3f}",
                        f"{r['g_max']*1e3:.3f}", f"{r['r2_g']:.4f}", r["n_pts"]])
    print(f"[fit] saved {csv_path}")

    # console summary
    print(f"\n{'window':20s} {'d(mm)':>6s} {'f_s(MHz)':>10s} {'Q_m':>7s} "
          f"{'f_p(MHz)':>10s} {'k^2(%)':>7s} {'R2_G':>7s}")
    for r in results:
        print(f"{r['window']:20s} {r['d_mm']:6.1f} {r['f_s']/1e6:10.5f} {r['q_m']:7.0f} "
              f"{r['f_p']/1e6:10.5f} {100*r['k2_eff']:7.3f} {r['r2_g']:7.4f}")


if __name__ == "__main__":
    main()
