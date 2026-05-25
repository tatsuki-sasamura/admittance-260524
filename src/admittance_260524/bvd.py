"""Butterworth–Van Dyke (BVD) fit of a single admittance resonance.

The piezo near one resonance is modelled as a motional branch
(R_m, L_m, C_m in series) in parallel with the static capacitance C_0:

    Y(f) = j w C_0 + 1 / (R_m + j w L_m + 1/(j w C_m)),   w = 2*pi*f

We reparametrise the motional branch by physically meaningful, O(1)-scaled
quantities so the nonlinear fit is well-conditioned:

    G_max = 1/R_m          peak (series-resonance) conductance
    f_s   = 1/(2*pi*sqrt(L_m C_m))   series (motional) resonance
    Q     = (1/R_m) sqrt(L_m/C_m)    motional quality factor

from which  L_m = Q/(w_s G_max),  C_m = G_max/(w_s Q),  R_m = 1/G_max.

Derived metrics:

    f_p  = f_s sqrt(1 + C_m/C_0)      parallel (anti-)resonance
    k^2  = 1 - (f_s/f_p)^2            effective coupling

The conductance peak (G) is what pins f_s and Q; C_0 only offsets the
susceptance baseline. f_p / k^2 depend on C_0 and are therefore the least
certain outputs when the window is narrow (see the R^2 / note in the fit).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares


def bvd_admittance(
    f: np.ndarray, g_max: float, f_s: float, q: float, c0: float
) -> np.ndarray:
    """Complex BVD admittance Y(f) for the (G_max, f_s, Q, C_0) parametrisation."""
    w = 2 * np.pi * np.asarray(f)
    w_s = 2 * np.pi * f_s
    r_m = 1.0 / g_max
    l_m = q / (w_s * g_max)
    c_m = g_max / (w_s * q)
    z_m = r_m + 1j * (w * l_m - 1.0 / (w * c_m))
    return 1j * w * c0 + 1.0 / z_m


@dataclass
class BVDFit:
    """Result of a BVD fit over one resonance window."""

    f_s: float        # series resonance (Hz)
    q_m: float        # motional quality factor
    f_p: float        # parallel / anti-resonance (Hz)
    k2_eff: float     # effective coupling k^2 = 1-(f_s/f_p)^2
    r_m: float        # motional resistance (ohm)
    l_m: float        # motional inductance (H)
    c_m: float        # motional capacitance (F)
    c0: float         # static capacitance (F)
    g_max: float      # peak conductance (S)
    r2_g: float       # R^2 of the fit on conductance G
    n_pts: int        # points used in the fit
    f_lo: float       # fit-window bounds (Hz)
    f_hi: float


def _halfpower_bw(f: np.ndarray, g: np.ndarray) -> float | None:
    """Crude -3 dB bandwidth of the conductance peak, for an initial Q guess."""
    i = int(np.argmax(g))
    half = g[i] / 2.0

    def cross(step: int):
        j = i
        while 0 <= j + step < len(g) and g[j] > half:
            j += step
        if not (0 <= j < len(g)) or not (0 <= j - step < len(g)):
            return None
        y0, y1 = g[j - step], g[j]
        return f[j - step] + (half - y0) * (f[j] - f[j - step]) / (y1 - y0) if y1 != y0 else f[j]

    lo, hi = cross(-1), cross(1)
    if lo is None or hi is None or hi <= lo:
        return None
    return hi - lo


def fit_bvd(freq: np.ndarray, y: np.ndarray, fit_halfwidth_hz: float | None = None) -> BVDFit:
    """Fit the BVD model to complex admittance ``y`` over a window around the G-peak.

    Parameters
    ----------
    freq : array
        Frequencies (Hz).
    y : complex array
        Measured admittance G + jB (S). Use the *admittance* phase convention
        (``Sweep.conductance`` / ``Sweep.susceptance``).
    fit_halfwidth_hz : float, optional
        Half-width of the frequency window (centred on the conductance peak)
        used for the fit, to exclude neighbouring modes and noisy low-signal
        tails. If ``None`` (default) it is chosen adaptively as ``2.5x`` the
        -3 dB bandwidth, clipped to [8, 12] kHz — wide enough to capture the
        resonance wings, narrow enough to reject adjacent structure.
    """
    freq = np.asarray(freq, dtype=float)
    g = np.asarray(y.real, dtype=float)
    b = np.asarray(y.imag, dtype=float)

    # --- restrict to a window around the conductance peak --------------------
    i_pk = int(np.argmax(g))
    f_pk = freq[i_pk]
    if fit_halfwidth_hz is None:
        bw_full = _halfpower_bw(freq, g)
        fit_halfwidth_hz = float(np.clip(2.5 * bw_full, 8e3, 12e3)) if bw_full else 10e3
    sel = np.abs(freq - f_pk) <= fit_halfwidth_hz
    if sel.sum() < 12:  # widen if too few points
        order = np.argsort(np.abs(freq - f_pk))
        sel = np.zeros_like(g, dtype=bool)
        sel[order[: max(24, sel.sum())]] = True
    fw, gw, bw_ = freq[sel], g[sel], b[sel]
    yw = gw + 1j * bw_

    # --- initial guesses -----------------------------------------------------
    g_max0 = float(gw.max())
    f_s0 = float(fw[np.argmax(gw)])
    bw3 = _halfpower_bw(fw, gw)
    q0 = float(f_s0 / bw3) if bw3 else 500.0
    off = gw < 0.1 * g_max0           # off-peak points → C_0 from susceptance baseline
    c0_0 = float(np.median(bw_[off] / (2 * np.pi * fw[off]))) if off.any() else 1e-9
    c0_0 = max(c0_0, 1e-12)
    p0 = np.array([g_max0, f_s0, q0, c0_0])

    def resid(p):
        ym = bvd_admittance(fw, *p)
        return np.concatenate([ym.real - yw.real, ym.imag - yw.imag])

    res = least_squares(
        resid, p0,
        bounds=([1e-6, fw.min(), 1.0, 0.0], [10.0, fw.max(), 1e5, 1e-6]),
        x_scale=np.abs(p0), method="trf", max_nfev=10000,
    )
    g_max, f_s, q, c0 = res.x

    # --- derived quantities --------------------------------------------------
    w_s = 2 * np.pi * f_s
    r_m = 1.0 / g_max
    l_m = q / (w_s * g_max)
    c_m = g_max / (w_s * q)
    f_p = f_s * np.sqrt(1 + c_m / c0) if c0 > 0 else np.nan
    k2 = 1 - (f_s / f_p) ** 2 if np.isfinite(f_p) else np.nan

    g_fit = bvd_admittance(fw, *res.x).real
    ss_res = float(np.sum((gw - g_fit) ** 2))
    ss_tot = float(np.sum((gw - gw.mean()) ** 2))
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else np.nan

    return BVDFit(
        f_s=f_s, q_m=q, f_p=f_p, k2_eff=k2,
        r_m=r_m, l_m=l_m, c_m=c_m, c0=c0, g_max=g_max,
        r2_g=r2, n_pts=int(sel.sum()), f_lo=float(fw.min()), f_hi=float(fw.max()),
    )
