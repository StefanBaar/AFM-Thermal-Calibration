# AFM calibration — v6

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
