# Contact force vs. resonance — admittance analysis (260524 dataset)

**Date:** 2026-05-25
**Data:** `260524material` (HIOKI IM7581, acquired 2026-05-24), on OneDrive
**Scripts:** `experiments/2026W21_contact_force/{plot_admittance,fit_resonance}.py`

## Summary

A piezo plate was pressed against a spring-loaded electrode; stage displacement
`d` (mm) past first contact sets the contact force (larger `d` → more spring
compression → higher force). Admittance was swept across the same `d` series in
three frequency windows. Fitting each resonance with a Butterworth–Van Dyke
(BVD) model gives:

- **Light contact adds large loss.** The lower mode's motional resistance rises
  from a floor of ~14 Ω (firm contact) to **29.5 Ω at d = 0.2 mm**, halving Q
  (~900 → ~420). The excess collapses steeply with force and is gone by d ≈ 2 mm.
- **Contact stiffening is tiny.** f_s shifts only ~0.9 kHz (lower) / ~0.4 kHz
  (upper) over the whole series — ~0.05% / 0.02%. Direction is *upward* (added
  stiffness, not mass loading).
- **At decent contact pressure (d ≳ 2 mm) the contact stops affecting the loss
  metrics** (Q, R_m, G_max plateau to within ±~5% scatter); a small residual
  f_s drift (~90 ppm/mm lower, ~25 ppm/mm upper) remains and does *not* saturate.

## Which dataset to use

| Window | Resolution | Pts across −3 dB G-peak | Use |
|---|---|---|---|
| `wide_1.5-2.5MHz` | ~1.3 kHz/pt | 3–7 | Locate resonances only — too coarse for Q |
| `fine_2.01-2.08MHz` | ~88 Hz/pt | 37–49 | Upper mode (~2.04 MHz) |
| `fine_1.87-1.95MHz` | ~100 Hz/pt | 20–46 | **Best** — lower mode (~1.90 MHz), 8 force levels incl. d=0.2/0.5 |

The wide scan's "peak" even hops between the two modes across the force series
(max-G at 2.036 MHz for d=1–3, then 1.896 MHz for d=4–6), so it can't track one
mode. Q and f_s come from the two fine windows.

## Method

- Admittance reconstructed from `Y[S]` (magnitude) and `PHASE[deg]`. **Note:**
  `PHASE[deg]` is the *impedance* phase on this instrument, so the admittance
  phase is its negative (`phase_y = −PHASE`). Confirmed empirically: off-resonance
  the piezo is C0-dominated (admittance phase ~+90°), but the file reports ~−90°.
  This flips `arg Y` and susceptance `B`; `|Y|` and conductance `G` are unaffected.
- BVD model: motional `R_m–L_m–C_m` in series, parallel with static `C0`,
  parametrised by `(G_max, f_s, Q, C0)` for a well-conditioned nonlinear
  least-squares fit. Fit window adaptive = 2.5× the −3 dB bandwidth (clipped
  8–12 kHz) to exclude adjacent modes and noisy low-signal tails.
- f_s = series resonance (peak of `G`); Q_m = motional quality factor. Typical
  fit quality R²(G) ≈ 0.99.

## Results (BVD fit)

Lower window (`fine_1.87-1.95MHz`):

| d (mm) | f_s (MHz) | Q_m | R_m (Ω) | G_max (mS) |
|---|---|---|---|---|
| 0.2 | 1.89498 | 420 | 29.5 | 33.9 |
| 0.5 | 1.89507 | 567 | 21.6 | 46.3 |
| 1.0 | 1.89516 | 744 | 16.4 | 61.2 |
| 2.0 | 1.89521 | 820 | 14.8 | 67.5 |
| 3.0 | 1.89552 | 903 | 13.6 | 73.5 |
| 4.0 | 1.89563 | 872 | 14.2 | 70.4 |
| 5.0 | 1.89579 | 819 | 15.2 | 65.7 |
| 6.0 | 1.89591 | 853 | 14.5 | 69.1 |

Upper window (`fine_2.01-2.08MHz`), d = 1–6 only:

| d (mm) | f_s (MHz) | Q_m | R_m (Ω) |
|---|---|---|---|
| 1.0 | 2.03600 | 731 | 16.4 |
| 2.0 | 2.03621 | 680 | 17.8 |
| 3.0 | 2.03626 | 706 | 17.1 |
| 4.0 | 2.03629 | 658 | 18.3 |
| 5.0 | 2.03634 | 653 | 18.6 |
| 6.0 | 2.03640 | 702 | 17.2 |

Figures: `plots/resonance_vs_force.png` (Δf_s and Q vs d), `plots/fit_quality_*.png`
(data-vs-fit + admittance circle), full table `plots/fit_results.csv`.

## Discussion — loss vs. contact pressure

**Q1: Does low contact pressure add loss?** Yes, clearly. Excess motional
resistance over the ~14 Ω floor:

| d (mm) | 0.2 | 0.5 | 1 | ≥2 |
|---|---|---|---|---|
| excess R_m (Ω) | ~15.5 | ~7.6 | ~2.4 | ~0 |

Steep, force-dependent, saturating by d ≈ 2 mm. That floor (~14 Ω, Q ~850–900)
is the *intrinsic* loss (material + radiation + mounting), independent of contact.

**Q2: Is it electrical contact resistance?** Cannot be decided from these
spectra. The excess is concentrated at d = 0.2 / 0.5 mm — points that exist
**only in the lower window** (the upper window was never measured below d = 1).
In the overlapping range (d ≥ 1) both modes are flat and similar (R_m ~14–18 Ω),
so there is no mode-selectivity evidence either way.

- The behaviour *is consistent* with a series electrical contact resistance:
  a steep R_c(F) collapse (≈ halving per step, qualitatively like Holm
  constriction resistance R_c ∝ F^(−1/2)), with `L_m`, `C_m`, `f_s` essentially
  constant (≲1–2%) — i.e. a pure added resistance that damps the peak without
  moving the resonance.
- But mechanical interfacial damping (micro-slip / imperfect acoustic clamping)
  produces the *same* signature in |Y|. The two are degenerate from admittance
  spectra alone.

> **Earlier claim retracted:** an initial argument that the loss was "mechanical,
> not electrical" rested on the upper mode showing no low-force rise — invalid,
> because the upper mode has no d = 0.2 / 0.5 data to compare.

**Q3: Does decent contact pressure remove the contact effect?**
- **Loss (Q, R_m, G_max): yes** — flat to within ±~5% scatter for d ≥ 2 mm.
- **Frequency (f_s): almost** — a small residual upward drift remains and does
  not saturate: ~0.18 kHz/mm (lower, ~90 ppm/mm), ~0.05 kHz/mm (upper, ~25 ppm/mm).
- Practical rule: for ~0.1% / kHz precision the contact is negligible at decent
  pressure. For sub-kHz precision, **fix the working point (d ≈ 3–4 mm: lowest
  R_m, highest Q, off the steep region)** and hold it constant so the drift cancels.

## Caveats

- `f_p`, `k²_eff`, `C0` from these narrow single-mode fits are **not reliable**:
  the fitted C0 is ~80 pF in the lower window vs ~250 pF in the upper window for
  the *same* device, so C0 is absorbing the local susceptance baseline (incl.
  adjacent-mode tails), not the true clamped capacitance. Robust outputs are
  **f_s, Q_m, R_m, G_max**.
- Single device, single session. "Decent pressure" is defined as *on the
  R_m/Q plateau*, not an absolute `d` — the plateau force is uncalibrated and
  will differ per setup/sample.
- Sample/piezo material still TBD (see dataset README).

## Next measurement

Measure the **upper mode at d = 0.2 and 0.5 mm**. A series *electrical* contact
resistance is common to the whole device → it should add the **same absolute Ω**
to both modes' R_m. If the upper mode shows a matching ~15 Ω rise at d = 0.2 →
electrical contact resistance confirmed; if it stays flat → loss is mechanical
and lower-mode-specific. A 4-wire DC contact-resistance-vs-force measurement
would pin it down independently.
