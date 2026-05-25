"""Shared configuration: publication style and dataset path resolution.

Mirrors the conventions of the ``ldv-analysis`` project:

* matplotlib runs head-less (Agg) and adopts the SciencePlots
  ``["science", "ieee"]`` style, falling back to ``no-latex`` when no
  system LaTeX is present (so the typography/colours apply but matplotlib
  mathtext does the rendering). Set ``ADM_NO_STYLE=1`` to skip styling.
* The raw dataset is kept on OneDrive, outside this repo. Its location is
  resolved from the ``ADM_DATA_ROOT`` env var, then a ``.env`` file at the
  repo root, then a hard-coded fallback.
"""

from __future__ import annotations

import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# --- Publication style -------------------------------------------------------
if os.environ.get("ADM_NO_STYLE") != "1":
    import shutil

    import scienceplots  # noqa: F401  — registers the styles

    if shutil.which("latex"):
        plt.style.use(["science", "ieee"])
    else:
        plt.style.use(["science", "ieee", "no-latex"])

# Respect the requested figsize when saving (don't auto-crop to bbox).
plt.rcParams["savefig.bbox"] = "standard"

# --- Paths -------------------------------------------------------------------
ROOT_DIR = Path(__file__).resolve().parents[2]

# Dataset on OneDrive (folder of CSV/BMP files); not committed to the repo.
_DEFAULT_DATA_ROOT = "D:/OneDrive - Lund University/Data/260524material"


def _resolve_env(key: str, default: str = "") -> str:
    """Read a config key from an env var, else a ``.env`` file at repo root."""
    val = os.environ.get(key)
    if val:
        return val
    env_file = ROOT_DIR / ".env"
    if env_file.is_file():
        for line in env_file.read_text().splitlines():
            line = line.strip()
            if line.startswith("#") or "=" not in line:
                continue
            k, _, v = line.partition("=")
            if k.strip() == key:
                return v.strip().strip("\"'")
    return default


DATA_ROOT = Path(_resolve_env("ADM_DATA_ROOT", _DEFAULT_DATA_ROOT))

# The three frequency windows (each folder = one window, swept across the
# same contact-force series d).
WINDOWS = (
    "wide_1.5-2.5MHz",
    "fine_2.01-2.08MHz",
    "fine_1.87-1.95MHz",
)


def window_dir(window: str) -> Path:
    """Resolve a frequency-window folder under ``DATA_ROOT`` (existence not checked)."""
    return DATA_ROOT / window
