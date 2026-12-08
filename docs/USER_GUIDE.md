# User guide — AFM thermal calibration

## 1. Install and start

Install Python 3.11 or newer. In a terminal, enter the repository folder. On macOS/Linux:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

On Windows PowerShell:

```powershell
py -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe -m streamlit run app.py
```

Open http://localhost:8501. Stop the local server with Ctrl+C in the terminal. All analysis is local; the app does not control the AFM hardware.

## 2. Load recordings

Use the sidebar file picker for CSV, extensionless AFM6 files or ZIP archives. Alternatively, enter a local file or directory path. Choose laser-on recordings under **Thermal recordings** and optional laser-off or rigid-chip recordings under **Background recordings**. Do not select the same file in both groups. Select the background type to match the acquisition.

The file format is headerless and comma-separated:

| Column | Quantity |
|---|---|
| 1 | Raw DIFF, V |
| 2 | Raw SUM, V |
| 3 | Absolute FPGA ticks (optional, U32) |
| 4 | Relative FPGA ticks (required if column 3 exists) |

Older files have only columns 1–2. Do not mix old normalized DIFF files with raw DIFF files; for an already normalized signal in column 1, select Raw DIFF to avoid a second normalization and interpret the signal units accordingly. The same InvOLS and normalization are applied to all selected thermal recordings. Analyze different calibrations in separate sessions.

## 3. Verify acquisition

For the four-column format, the app derives sampling rate from absolute ticks, using the FPGA clock (40 MHz by default). For a 42-tick period, the expected result is 952380.952 Hz and 1.05 µs. Check the diagnostics table: uniform intervals, sample count, mean SUM, jitter, mismatch count and Nyquist bandwidth. Nonuniform time intervals block Welch fitting. A mismatch between loop ticks and absolute tick intervals can indicate skipped iterations; timestamps cannot prove that each ADC conversion is independent.

For two-column data, specify the independently verified rate in **Fallback sample rate**. Do not assume the old 1 MHz setting is correct. The estimated 207 kHz rate for Dec. 3 is not independently verified.

## 4. Set calibration and PSD parameters

Start with the following for the Dec. 4 AC40 liquid measurements:

| Control | Starting value |
|---|---|
| Signal convention | 2 DIFF / SUM |
| Additional gain | 1 |
| InvOLS | 150 nm per normalized unit |
| Temperature | 298 K |
| First-mode correction | 0.8174 (provisional) |
| Nominal stiffness | 0.09 N/m (reference only) |
| Welch segment length | 32768 |
| Window / overlap | Hann / 50% |

**InvOLS must refer to exactly the same signal convention used for the PSD.** Changing the normalization by a factor of two requires halving/doubling the calibrated sensitivity accordingly. Never adjust calibration merely to match nominal stiffness. Correction C = 1 returns the uncorrected apparent k. For accurate geometry-dependent correction, consult the cantilever model and laser position.

Longer Welch segments improve frequency resolution but reduce the number of averaged segments; shorter segments do the opposite. Use more segments for smoother estimates of broad liquid peaks, and enough frequency resolution for narrow air peaks.

## 5. Choose a resonance visually

1. Select a **Preview recording**. The full spectrum is displayed before fitting.
2. Use the plot toolbar's box-select tool. Drag a rectangle over the first resonance and enough baseline on both sides. Include the desired PSD points vertically as well as horizontally.
3. Choose **Mode 1** under Apply selection to, then press **Apply selected frequency range**. The corresponding numeric lower/upper limits and initial f0 guess update.
4. Alternatively type the lower and upper limits directly in **Fit settings (kHz)**. For AC40 liquid start at 8–90 kHz with f0 = 31 kHz and Q = 1.8. For other cantilevers adjust the values.
5. To locate candidate peaks, expand **Peak picking**, choose smoothing FWHM and minimum prominence, and press **Detect peaks**. Select a candidate and **Use selected peak** to set the initial guess for the chosen mode. This does not establish that the peak is thermal or identify its mode number.
6. To exclude a narrow interference peak, box-select it and apply the selection to **Exclude interference**. Or enter ranges like `61.0:61.3, 67.1:67.4` in kHz. Exclusion masks remove bins from the fit, not from the original recording.
7. If investigating the broad 200–280 kHz feature, enable **Fit second mode simultaneously**. Use 180–300 kHz and f0 = 235 kHz as provisional starting values. Keep both fit bands nonoverlapping and below the shared Nyquist frequency. The second mode contributes no area directly to the first-mode stiffness calculation.

The fit updates when settings change. For liquid, the observed PSD maximum can be below the fitted natural frequency. Do not confuse peak position with f0.

## 6. Choose a background

- **White:** constant background fitted simultaneously with the SHO modes.
- **White + 1/f:** adds a low-frequency component; compare with white rather than assuming it is superior.
- **Measured only:** use selected reference PSD after scaling it into the same signal units.
- **Measured + white:** use the measured reference plus a fitted constant floor.

For the measured models, the multiplier acts on the PSD (power), not amplitude. A laser-off reference measures electronics without laser-on optical effects. A rigid-chip laser-on reference may better characterize optical contributions, but its conditions and gain must match. The app does not automatically infer the correct background. Compare alternative fits and check residuals.

## 7. Inspect all figures

| Figure | How to interpret it |
|---|---|
| k by recording | Repeatability and outliers; nominal value is not a fitting constraint. |
| Mean spectrum | Comparison across recordings on a common frequency grid. |
| Fit + background | Measured signal, total model, individual modes, fitted and optional measured background. Gray bands are fitted regions; red bands are excluded. |
| Raw channels | Unnormalized DIFF and SUM PSDs, useful for detecting instrument noise. |
| Subtracted spectrum | Signed measured minus background; mode-1 target additionally subtracts other fitted modes. Negative residuals are retained. On a log axis they are hidden. |
| Sensitivity to InvOLS | Shows the inverse-square calibration dependence. |

Use the Plotly toolbar to zoom, pan, reset axes and inspect points. For the selected-recording figures, use the **Inspect spectrum** dropdown. Check whether the fitted line follows the broad resonance rather than individual electronic peaks. Confirm that the fitted background is reasonable on both sides of the peak.

## 8. Interpret k and assess robustness

`k_N_m` is the corrected first-mode estimate using the full analytic fitted SHO area. `apparent_k_N_m` is the result before correction. `band_k_N_m` uses a signed finite-band integral with excluded bins replaced by the model; missing thermal tails can make this result larger. Compare the two, but do not equate them.

Reject poorly constrained fits (weak resonance, nonconvergence, parameter bounds, implausible Q, structured residuals). Change fit limits, background, exclusions and PSD segment length and check how much k changes. Compare the resulting mean and between-file SD. A small SD does not prove absolute accuracy. A high k can reflect an underestimated InvOLS, incorrect normalization, loss of thermal power or model mismatch.

For the December 4 dataset, the original provisional SHO calculation gave about 0.30 N/m corrected, compared with 0.09 N/m nominal. Do not interpret that disagreement as a confirmed spring constant until independent calibration and model validation are completed.

## 9. Export results

At the bottom of the app, download the results CSV, selected spectrum CSV and settings JSON. The spectrum CSV contains original PSD, background, modes, fitted total and signed subtraction, and identifies fit bins. When a reference is selected, it also contains its scaled PSD and the measured-minus-reference residual.

Click **Prepare PNG, HTML and PDF downloads**. Download the six-figure PNG ZIP (200 dpi), the self-contained interactive HTML report or the static PDF report. The reports capture the currently inspected recording, selected ensemble, calibration settings, source archive hashes and quality notes. Rebuild the exports after changing settings. The preview plot is a selection tool; it is not one of the six exported analysis plots.

## 10. Troubleshooting

- No data: check the local path, ZIP contents and selected thermal recordings.
- SUM near zero: use laser-off files only as background, not normalized thermal data.
- Invalid range: put f0 strictly inside the range and below the common Nyquist limit.
- Too few bins: enlarge the range, increase Welch segment length or remove excessive exclusions.
- Poor fit: inspect raw channels and background, try a different fit range and initial guess, and check the laser spot and InvOLS.
- Large files: use a local path rather than browser upload. Reduce the number of selected files if memory is limited.

## Scientific scope

The current model is one- or two-mode SHO with selectable background. In liquid, frequency-dependent hydrodynamic damping may require a Sader–Bellon model for accurate absolute calibration. Optical lever geometry, detector transfer function, aliasing and independently measured contact sensitivity remain external validation requirements.
