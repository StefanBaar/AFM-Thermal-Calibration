# AFM calibration — v8

## Installation

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

On Windows activate with `.venv\Scripts\activate`. Open http://localhost:8501.

## Quick start

1. Drop the laser-ON cantilever file in the sidebar. Optionally drop the laser-OFF detector file in the second selector. Unzip archives first. Headerless DIFF,SUM or DIFF,SUM,absolute ticks,relative ticks files are supported, including extensionless CSV files.
2. Select **Thermal amplitude**, **Sader–GCI**, or **Both** (default). Select the medium and signal convention. Thermal calibration requires the measured InvOLS for that signal; GCI does not.
3. For GCI, select the appropriate cantilever/medium preset or enter a validated custom A coefficient. The default is AC40 liquid. For air and liquid use the corresponding coefficient, not the same number.
4. Set fit limits around the fundamental resonance. Initial AC40 ranges: liquid 8–90 kHz, air 50–160 kHz. Do not fit higher modes. Use a longer Welch FFT for narrow resonances.
5. For thermal amplitude, choose the full fitted peak (default), finite integration range, or measured area plus fitted tails. Integration limits can be linked to or independent of the fit limits. The shaded green band in the plots shows the finite integration window. In GCI-only mode the shaded grey band shows the fit window; integration controls are hidden.
6. Inspect the main-window results and plots. Both methods use one SHO fit to the same PSD; GCI uses its natural frequency and Q only. In Both mode the two k results and their ratio are displayed. The optional inferred InvOLS (Advanced) is conditional on GCI and the full fitted area.
7. Run window / FFT sensitivity if required. Export the spectrum CSV and calibration JSON from the sidebar. See [detailed guide](docs/USER_GUIDE.md) for the model and interpretation.

## GCI coefficients

The reference-coefficient implementation uses `k = A * Q * f0**1.3` with f0 in Hz and A in SI units. The interface accepts A in nN·s^1.3/m and multiplies by 1e-9 internally.

| Cantilever | Air A | Liquid A (SHO) |
|---|---:|---:|
| AC40 | 0.634 | 87.7 |
| AC10 | 0.0344 | 4.26 |

Source: Sumbul F, Hassanpour N, Rodriguez-Ramos J and Rico F (2020), *One-Step Calibration of AFM in Liquid*, Frontiers in Physics 8:301, Tables 1–2. https://doi.org/10.3389/fphy.2020.00301

These are model-, geometry- and medium-specific empirical coefficients. Do not apply AC40 values to AC160 or a different liquid without validation. AC10 resonances can exceed the AFM6 Nyquist limit. This implementation is modified Sader/GCI, not the conventional dimension-based Sader hydrodynamic calculation.

## Tests

`python test_thermal.py`, `python test_simple.py`, `python test_reporting.py`, `python test_gci.py`.

## v7: fitting and interference

- Default fit: Welch gamma-likelihood objective (constant effective averages), excluding automatically detected narrow lines. Linear and legacy log-PSD objectives remain selectable. The model remains an SHO; systematic residuals are not removed by changing the objective.
- The spike detector compares each spectrum on its native frequency grid, using a 4 kHz local median, 5 dB default excess, narrow half-prominence width and three-bin matching tolerance. Detection is heuristic; shared lines suggest shared interference, and unmatched lines do not prove optical origin. Use a contemporaneous detector recording.
- Exclusion removes detected intervals from fitting, not from the displayed raw PSD. In direct-integration modes, flagged bins are replaced with the fitted thermal continuum when exclusion is enabled; finite-band integration is a trapezoid sum on the sampled grid. Exports include both the original and integration PSD and the interference mask.
- The optional residual plot and 1/f noise floor help diagnose model mismatch. The default 16,384-sample Welch FFT has 58.1 Hz resolution at 952.381 kHz.
- An equation reference with symbol definitions is shown below the plots. The GCI reference remains specific to the SHO model, cantilever geometry and medium.
- Test case: recording 095449, detector 101149, 8–90 kHz, 16,384 samples, InvOLS 250 nm/unit, 298 K, C=0.8174. Legacy log fit without exclusion: thermal 0.27192 N/m, GCI 0.10107 N/m. Likelihood with 5 dB exclusion: thermal 0.26856 N/m, GCI 0.10231 N/m. Residual low-frequency mismatch remains.

## v8: natural-frequency adjustment

- Automatic mode jointly fits the SHO natural frequency f₀, Q, integrated area and background.
- Manual mode initializes a sidebar slider from the automatic result and fixes f₀ during refitting. Q, area and background are optimized again. Reset restores the automatic frequency to slider resolution. Changing the fit context initializes a new slider.
- The green dashed marker is f₀; the purple dash-dot marker is the fitted SHO maximum, f_peak = f₀ sqrt(1 − 1/(2Q²)) for Q > 1/sqrt(2). Manual mode also shows the automatic f₀ as a grey dotted marker.
- Both k values, residual comparisons, exports and optional sensitivity analysis use the selected fit. Manual constraints are diagnostic, not an independent calibration. The JSON records automatic and fixed frequencies and residuals.
- Run `python test_fixed_frequency.py` for locked-frequency and peak-position tests.

### Natural frequency and spectral maximum

The frequency explanation directly below the PSD plots evaluates the SHO relation
`f_max = f0 * sqrt(1 - 1/(2*Q**2))` using the current fit. The fitted natural
frequency `f0` is the GCI input; `f_max` is the maximum of the thermal SHO
component, not the largest raw PSD bin or the maximum including background.
The purple marker shows `f_max`, and the green marker shows `f0`. At
`Q <= 1/sqrt(2)` there is no nonzero-frequency PSD maximum. Manual mode fixes
`f0` and refits Q, so the displayed peak and shift update automatically.
This relationship is exact for the SHO model; frequency-dependent damping
in liquid can cause deviations from that model.
