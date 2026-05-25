"""Reader for HIOKI IM7581 CSV exports.

Each file has a ~20-line instrument header, then a data table that starts
at the row labelled ``"No.","FREQ[Hz]",...``. We locate that header row
by name (robust to header-length changes), then read frequency, admittance
magnitude ``Y[S]`` and ``PHASE[deg]`` by column name.

The complex admittance is reconstructed as ``Y = |Y| * exp(j*phase)`` so the
real (conductance G) and imaginary (susceptance B) parts are available:

    G = |Y| cos(phase)      B = |Y| sin(phase)
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

# d = stage displacement (mm) encoded in the filename, e.g. "d1.0_215716.CSV".
_FNAME_RE = re.compile(r"^d(?P<d>[0-9]+(?:\.[0-9]+)?)_(?P<time>\d{6})", re.IGNORECASE)


@dataclass
class Sweep:
    """One admittance sweep at a single contact-force setting."""

    d_mm: float          # stage displacement (mm) — proxy for contact force
    time: str            # original acquisition time HHMMSS
    path: Path
    freq_hz: np.ndarray
    mag_y: np.ndarray    # |Y|  (S)
    phase_deg: np.ndarray

    @property
    def conductance(self) -> np.ndarray:
        """G = Re(Y) = |Y| cos(phase)  (S)."""
        return self.mag_y * np.cos(np.deg2rad(self.phase_deg))

    @property
    def susceptance(self) -> np.ndarray:
        """B = Im(Y) = |Y| sin(phase)  (S)."""
        return self.mag_y * np.sin(np.deg2rad(self.phase_deg))


def _to_float(token: str) -> float:
    return float(token.strip().strip('"'))


def read_csv(path: Path) -> Sweep:
    """Parse a single HIOKI IM7581 CSV export into a :class:`Sweep`."""
    path = Path(path)
    with open(path, newline="", encoding="latin-1") as f:
        rows = list(csv.reader(f))

    # Find the column-header row and map the columns we need by name.
    hdr_idx = next(
        i for i, r in enumerate(rows) if r and r[0].strip().strip('"') == "No."
    )
    header = [c.strip().strip('"') for c in rows[hdr_idx]]
    col = {name: j for j, name in enumerate(header)}
    i_freq, i_mag, i_phase = col["FREQ[Hz]"], col["Y[S]"], col["PHASE[deg]"]

    freq, mag, phase = [], [], []
    for r in rows[hdr_idx + 1:]:
        if not r or not r[0].strip().strip('"'):
            continue
        freq.append(_to_float(r[i_freq]))
        mag.append(_to_float(r[i_mag]))
        phase.append(_to_float(r[i_phase]))

    m = _FNAME_RE.match(path.name)
    if m is None:
        raise ValueError(f"Unexpected filename (want d<mm>_<HHMMSS>): {path.name}")

    return Sweep(
        d_mm=float(m.group("d")),
        time=m.group("time"),
        path=path,
        freq_hz=np.asarray(freq),
        mag_y=np.asarray(mag),
        phase_deg=np.asarray(phase),
    )


def load_window(folder: Path) -> list[Sweep]:
    """Load every ``d*.CSV`` sweep in a frequency-window folder, sorted by d."""
    folder = Path(folder)
    sweeps = [read_csv(p) for p in folder.glob("d*.CSV")]
    if not sweeps:
        raise FileNotFoundError(f"No d*.CSV files in {folder}")
    return sorted(sweeps, key=lambda s: s.d_mm)
