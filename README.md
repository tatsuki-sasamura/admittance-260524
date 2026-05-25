# admittance-260524

Analysis of admittance-vs-contact-force measurements on a piezo plate,
acquired **2026-05-24** with a **HIOKI IM7581** impedance analyzer.

A piezo plate is pressed against a spring-loaded electrode; the stage
displacement **`d` (mm)** past first contact sets the contact force (larger
`d` → more spring compression → higher force). Each frequency window was
swept across the same `d` series to see how the resonances respond.

> The raw dataset (the `260524material` folder of HIOKI CSV/BMP exports)
> lives on **OneDrive**, *not* in this repo. See that folder's own
> `README.md` for the full measurement log and file-naming scheme.

## Layout

```
admittance-260524/
├── src/admittance_260524/
│   ├── config.py        # SciencePlots style + dataset-path resolution (.env)
│   ├── io_hioki.py       # HIOKI IM7581 CSV reader → Sweep (|Y|, phase, G, B)
│   └── bvd.py            # Butterworth–Van Dyke fit → f_s, Q_m, f_p, k²_eff
├── experiments/
│   └── 2026W21_contact_force/
│       ├── plot_admittance.py   # 4-panel overlay figure per frequency window
│       └── fit_resonance.py     # BVD fit; f_s(d) & Q(d) for both fine modes
├── plots/                # output figures (gitignored)
├── .env(.example)        # ADM_DATA_ROOT → dataset folder on OneDrive
└── pyproject.toml
```

## Setup

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install setuptools wheel          # Python 3.13 venvs omit these
pip install -e .
```

The dataset path is read from `ADM_DATA_ROOT` (env var, else `.env`, else a
built-in fallback). Copy `.env.example` to `.env` and point it at your local
OneDrive copy of `260524material`.

## Usage

```powershell
# all three frequency windows
python experiments/2026W21_contact_force/plot_admittance.py

# or a single window
python experiments/2026W21_contact_force/plot_admittance.py fine_1.87-1.95MHz
```

Each run writes `plots/<window>.png`: a 2×2 panel figure overlaying the full
contact-force series, coloured dark→bright with increasing `d`:

| panel | quantity | definition |
|---|---|---|
| (a) | `|Y|` | admittance magnitude (mS) |
| (b) | `arg Y` | admittance phase (deg) |
| (c) | `G` | conductance = Re(Y) = `|Y|·cos φ` (mS) |
| (d) | `B` | susceptance = Im(Y) = `|Y|·sin φ` (mS) |

`G` and `B` are reconstructed from the CSV's `Y[S]` magnitude and
`PHASE[deg]` columns. **Note:** on this instrument `PHASE[deg]` is the
*impedance* phase, so the admittance phase used here is its negative
(`phase_y = -PHASE`). This flips the sign of `arg Y` and `B`; `|Y|` and `G`
are unaffected. See `io_hioki.py` for the full derivation.

### Resonance fitting

```powershell
python experiments/2026W21_contact_force/fit_resonance.py
```

Fits each sweep of the two *fine* windows with a Butterworth–Van Dyke model
(motional R–L–C in parallel with static C₀; see `bvd.py`) over an adaptive
window scaled to each peak's −3 dB bandwidth. The wide overview scan is
excluded — only ~3–7 points span each peak, too coarse for a reliable Q.
Outputs:

- `resonance_vs_force.png` — Δf_s(d) and Q_m(d) for the lower (~1.90 MHz) and
  upper (~2.04 MHz) modes.
- `fit_quality_<window>.png` — measured vs fitted `G` and the `G`–`B`
  admittance circle, every sweep (to verify each fit).
- `fit_results.csv` — f_s, Q_m, f_p, k²_eff, R_m, L_m, C_m, C₀, R²(G), n.

f_s is the **series resonance** (peak of `G`); Q_m the motional quality
factor; f_p / k²_eff depend on C₀ and are the least-certain outputs over a
narrow window. Typical fits reach R²(G) ≈ 0.99.

## Style

Figures use the **SciencePlots `["science", "ieee"]`** style, with an
automatic `no-latex` fallback when no system LaTeX is found (so the
typography/colours still apply, rendered by matplotlib mathtext). Set
`ADM_NO_STYLE=1` to disable styling entirely.
