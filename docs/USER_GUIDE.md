# AFM thermal calibration — v5

## Run

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

On Windows activate with `.venv\Scripts\activate`. Open http://localhost:8501.

## Workflow

1. In the sidebar drop the cantilever recording (laser ON) and the detector recording (laser OFF). Extract ZIP archives first. Headerless comma-separated DIFF,SUM or DIFF,SUM,absolute ticks,relative ticks are accepted, including extensionless files.
2. Enter the measured InvOLS and select the exact signal convention used to calibrate it. Default: 250 nm/unit, 2 DIFF / SUM. The reference k is only a comparison, never a fit constraint.
3. Set the fit limits around the first resonance (8–90 kHz is an initial AC40 liquid setting). Dotted vertical lines indicate these limits.
4. Select the integration limits, either linked to the fit limits or independent. The green region and filled area show the finite integration band. Select full fitted resonance (default), measured finite-window area, or measured area plus fitted tails. Full-fit k uses the analytical integral over 0–infinity, not only the shaded area.
5. Inspect both PSD panels, sharing the frequency axis and pm²/Hz units. Detail view uses robust amplitude limits to avoid low-frequency drift obscuring the resonance; extreme peaks may be clipped in this view. Full spectrum shows all amplitudes. Choose linear or logarithmic overview; the subtracted PSD remains linear to retain negative values. Zoom with Plotly.
6. Compare the three k values under the plots. Run the window / FFT sensitivity check in the sidebar if needed. Export spectrum CSV from the sidebar.

## Method and limitations

Welch FFT length sets frequency resolution (fs/N). Hann and 50% overlap are fixed. Smaller segments give more averaging but blur narrow resonances. Sampling rate comes from the 40 MHz FPGA timestamps where available; nonuniform timing is rejected. Older files use the fallback rate.

The detector-only PSD uses raw DIFF, scaled by the square of the signal normalization factor based on mean laser-on SUM. The optional extra constant floor accounts approximately for laser-on noise. The single SHO is fitted to measured PSD including the background. No higher modes are fitted. Background-subtracted values remain signed. Finite-window integration may include residual interference or omit thermal tails; tail correction assumes the SHO model is valid. The 0.8174 optical lever correction is approximate and geometry-dependent. The model does not correct detector transfer function, aliasing, or frequency-dependent fluid damping. Absolute accuracy requires independent calibration of sensitivity and stiffness.

The upload arrays and PSD are cached separately. Changing InvOLS does not require a new FFT. Browser upload/rendering time is separate from analysis. Tests: `python test_thermal.py`, `python test_simple.py`, `python test_reporting.py`.
