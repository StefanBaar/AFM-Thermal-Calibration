# AFM thermal noise calibration (AFM6)

Local Streamlit app. No cloud service or instrument connection is required.

## Start (macOS / Linux)

```sh
cd afm-thermal-calibration
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Windows PowerShell: use `py -m venv .venv`, then `.venv\Scripts\python.exe -m pip install -r requirements.txt` and `.venv\Scripts\python.exe -m streamlit run app.py`.

Open the local URL printed by Streamlit (usually http://localhost:8501). Use the file picker or enter a local path to a file/directory. Files are processed on the machine running the app. The configured upload limit is 500 MB per file; use a local path for larger recordings.

## User guide

See [Step-by-step usage](docs/USER_GUIDE.md) for the complete workflow, graphical range selection, peak picking, diagnostics, background subtraction and exports. The same guide is available inside the app.

## Inputs

Headerless comma-separated files (extension optional):
- Old format: `DIFF,SUM` (specify actual sampling frequency manually).
- New format: `DIFF,SUM,AbsoluteTicks,RelativeTicks` (40 MHz FPGA clock default, U32 rollover handled).
- ZIP archives containing either format; hidden Mac metadata is ignored. Select one or more thermal records and optional distinct background records.

All selected files use the same calibration settings. For measurements with different InvOLS or fallback rates, analyze separately. The app blocks thermal calibration for nonuniform absolute timestamps. Equal timestamps spacing does not prove that the ADC itself produces fresh independent samples every loop. Relative/absolute tick differences are flagged, not silently corrected.

## Suggested starting settings: Dec. 4 AC40 in liquid

- Mode: `2 DIFF / SUM`; **verify this is the same signal used for contact InvOLS**.
- InvOLS: 150 nm per normalized unit; temperature 298 K.
- C = 0.8174 (approximate conventional rectangular-beam correction; change to a validated value for your geometry and laser spot). C = 1 reports the uncorrected apparent k.
- Welch: Hann, 32768 samples, 50% overlap.
- Mode 1: 8–90 kHz, f0 guess 31 kHz, Q guess 1.8.
- White background, Log PSD residuals. Compare other background models and narrower/wider fit bands.
- Optional mode 2: 180–300 kHz, 235 kHz initial guess. Its identity is not assumed; only mode 1 area determines k.
- Older Dec. 3 liquid data: actual sampling rate was not measured; 207 kHz is only an estimate from resonance matching, not an independent calibration.

## Mathematics

One-sided Welch density S(f) is fitted to a normalized SHO plus background:

```
S_mode(f) = [2 A / (pi f0 Q)] / [(1-(f/f0)^2)^2 + (f/(f0 Q))^2]
k = C k_B T / (InvOLS_m^2 A)
```

A is the analytic area of the modeled PSD from zero to infinity. f0 is the undamped natural frequency, not the peak position in a damped spectrum. The optional second mode is fitted jointly with the same background and contributes no area to the first-mode k. A diagnostic finite-band integral is also reported; excluded bins are reconstructed from the first-mode fit. This finite-band estimate is generally higher than full-area k when thermal tails are omitted. Negative residual bins are retained to avoid positive clipping bias.

A laser-off raw DIFF spectrum is scaled by `(normalization factor / mean SUM)^2` (or unity in raw mode), including the common additional gain. This is an approximation, not a measurement of all laser-on optical noise. A rigid-chip background can instead use the same signal convention. Measured backgrounds are interpolated onto the thermal spectrum's frequency grid; fit bins outside their bandwidth are excluded. Check their timing before use.

Log residuals, relative residuals and linear residuals are selectable; none is an exact confidence interval for the fitted k. Between-file SD reflects repeatability, not systematic errors. Nonuniform timestamps require a different spectral analysis; no silent interpolation is performed. Aliasing, detector bandwidth, electronic gain, laser geometry, fluid hydrodynamics and contact calibration errors are not corrected automatically. A full Sader–Bellon model is not implemented. Nominal k is displayed for comparison only and never constrains fitting.

## References

- Sader et al., geometry and optical lever sensitivity: https://pubmed.ncbi.nlm.nih.gov/25430115/
- Accuracy of AFM cantilever thermal calibration in fluid of varying viscosities: https://pmc.ncbi.nlm.nih.gov/articles/PMC13749077/
- One-step calibration in liquid: https://doi.org/10.3389/fphy.2020.00301

## Tests

`python test_thermal.py` checks analytic area normalization, synthetic fit recovery, timestamp rollover and normalization scaling. The fitting core was also tested on all five Dec. 4 recordings; with the defaults above the mean corrected k is approximately 0.298 N/m (uncorrected ~0.365 N/m), not a validated absolute calibration. `python test_reporting.py` checks peak picking, averaging on a shared grid and PNG, HTML and PDF export. Browser interaction testing has not been performed.

## Git workflow

The repository is initialized on `main`. To publish it, create an empty repository on your preferred Git hosting service, then run:

```sh
git remote add origin <YOUR_REPOSITORY_URL>
git push -u origin main
```

Set your own local commit identity for future commits with `git config user.name` and `git config user.email`. Experimental data, exported reports, virtual environments and local secrets are excluded by `.gitignore`.
