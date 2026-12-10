# AFM thermal calibration — v4

A simplified local Streamlit application for thermal calibration using one cantilever recording and one laser-off detector recording. No directory paths or multiple-mode fitting are required.

## Install and run

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

On Windows activate with `.venv\Scripts\activate` instead. Open http://localhost:8501 if the browser does not open automatically.

## Workflow

1. Drop the original laser-on CSV (or extensionless recording) into the left file selector.
2. Drop the original laser-off detector CSV into the right selector. Extract individual files from ZIP archives first. The app accepts two columns (DIFF, SUM) or four (DIFF, SUM, absolute ticks, relative ticks), without a header.
3. Enter the independently calibrated InvOLS (default 250 nm/V). It must correspond to the signal convention in Advanced settings (default 2 DIFF / SUM).
4. Inspect the spectrum and set the lower and upper frequency limits around the fundamental resonance. For an AC40 in liquid, start with 8–90 kHz. For other cantilevers or media, select the appropriate range. Higher modes are not fit or included deliberately.
5. Read k, natural frequency and Q. The upper plot shows measured PSD, scaled detector-only PSD, total background and combined fit. The lower plot shows signed background subtraction and the fitted fundamental resonance. The gray band marks the fit window. Use Plotly zoom to inspect details.
6. Open **Check reliability / Welch and window sensitivity** and run the comparison to check whether the result depends strongly on numerical settings. Download the spectrum CSV as needed.

## Advanced settings

- Welch segment samples: FFT length. Frequency resolution = sampling frequency / segment length. Smaller segments give more averages but blur narrow peaks; larger segments give finer resolution but noisier estimates. Default 16384, Hann window and 50% overlap. For narrow resonances in air choose a length sufficient to resolve the linewidth. Welch overlap means adjacent segments share half their samples, not that half the spectrum is discarded.
- Sampling: timestamped files use the 40 MHz FPGA tick differences. Nonuniform timestamps are rejected. For two-column files enter the actual rate; the fallback is not evidence of the actual rate.
- Signal: the laser-off PSD is calculated from raw DIFF, never divided by near-zero SUM. For normalized measurements it is multiplied by the squared normalization factor using the mean laser-on SUM. This is an approximation and assumes matching electronics gain and loading. The extra constant noise floor (default enabled) accounts approximately for laser-on noise not measured by the laser-off recording.
- The fit uses a single area-normalized SHO model and logarithmic residuals. The full fitted area, including extrapolated tails, is used for k. Direct finite-window integration is shown for comparison and retains signed residuals. It can miss thermal power.
- Correction factor 0.8174 is an approximate optical lever correction, not a universal constant. The SHO approximation does not account for frequency-dependent hydrodynamic loading, detector transfer function, aliasing, laser spot geometry or systematic InvOLS error.
- A stable fit does not establish absolute calibration accuracy. Do not treat the nominal manufacturer value as a fit target.

## Performance

CSV parsing, PSD and fitting are cached separately. Changing only InvOLS, temperature or correction factor does not redo the PSD or resonance fit. Upload transfer, plotting and Streamlit cache serialization may still take time. The previous full-featured interface and report tools remain in Git history; v4 focuses on a single calibration and spectrum CSV export.

## Tests

```bash
python test_thermal.py
python test_reporting.py
python test_simple.py
```
