# AFM6 LabVIEW acquisition

This is the acquisition program accompanying the Python calibration app. The descriptions below are based on the supplied LabVIEW 25.0 project, VI files and the LabVIEW-generated HTML documentation, not on a reconstruction of the diagrams. The VIs and supplied compiled bitfile are unchanged. No LabVIEW execution, compilation or hardware test was performed.

## Project contents

| File | Role |
|---|---|
| [`SpringConstantAFM6.lvproj`](../labview/SpringConstantAFM6.lvproj) | LabVIEW project with PXIe-7858R FPGA target and 40 MHz onboard clock |
| [`Host.vi`](../labview/Host.vi) | Host-side acquisition, waveform preview, PSD, histogram and save |
| [`FPGA.vi`](../labview/FPGA.vi) | Parallel sensor-acquisition and stage-output loops |
| [`FPGA Bitfiles/`](../labview/FPGA%20Bitfiles/) | Original compiled `ForceVolumeFPGA` bitfile |
| [`html/HOST/Host.html`](../labview/html/HOST/Host.html) | Original host export, with all referenced images |
| [`html/FPGA/FPGA.html`](../labview/html/FPGA/FPGA.html) | Original FPGA export, with all referenced images |

The machine-specific `.aliases`, `.lvlps` and `.UserState` files are intentionally excluded; LabVIEW can regenerate local settings. The project and bitfile should be checked against the installed LabVIEW FPGA Module, NI-RIO driver, chassis and target resource before use. The host diagram selects `PXI1Slot2` and the `ForceVolumeFPGA` build; this is specific to the supplied system. The source project declares LabVIEW save version 25.0. The FPGA front panel export says `Sampling (uSec)` while the host refers to `Count(uSec)`; verify the actual deployed bitfile/interface names before running, rather than treating screenshots as proof of compatibility.

## FPGA.vi

![FPGA front panel](../labview/html/FPGA/FPGAp.jpg)

The panel shows raw DIFF and SUM, three stage-position sensor indicators, stage controls and offsets, stage conversion factor, output indicators, sampling interval, transfer switch, tick count and FPGA stop.

![FPGA block diagram — sensor inputs and stage outputs](../labview/html/FPGA/FPGAd.jpg)

### Sensor Inputs loop

1. Reads `Deflection DIFF` and `Deflection SUM` (project I/O mapping: Connector0/AI0 and AI1), plus X/Y/Z position sensors. The two deflection channels are passed through without normalization in this recording path. Stage-position channels are displayed but not included in the thermal CSV.
2. The loop timer is controlled by the requested sampling interval in microseconds. A tick-count node supplies an absolute count; subtraction of the preceding count gives the elapsed ticks. The initial feedback value is zero, so the first relative tick is not necessarily a meaningful intersample interval.
3. The FIFO write case builds a four-element fixed-point array in **SUM, DIFF, absolute ticks, relative ticks** order. The project specifies four elements per FPGA write and a depth of 32,767 elements. The fixed-point conversion is visible; ADC resolution is not inferred from the FIFO word size.
4. `Transfer AND NOT previous_timeout_latch` enables writes. The FIFO write timeout is zero. The OR/feedback latch preserves a detected timeout and suppresses subsequent writes until reinitialization; the False case returns False to the OR but does not clear a previously latched timeout. This avoids continuing after a detected overflow but does not itself guarantee a complete recording. The supplied diagram does not show a dedicated host-visible FIFO overflow indicator.

![FPGA transfer-disabled case](../labview/html/FPGA/FPGAd1.jpg)

### Stage Outputs loop

A separate loop reads the stage commands and offsets, applies `Stage um->V`, and uses range/coercion and feedback nodes before writing the sample-stage X/Y/Z outputs. The drawing shows numeric limits −1 and 11 and zeros wired to the other tip/mirror output terminals. `Yscan` selects the alternate X/Y routing case ([exported True case](../labview/html/FPGA/FPGAd2.jpg)). Both loops use the FPGA stop condition.

**Hardware caution:** this is not a passive read-only VI. Its stage-output loop writes to analog outputs, and the host resets the FPGA at startup and shutdown. Verify retraction, safe stage commands, channel mapping and safe reset behavior on AFM6 before running. Do not operate simultaneously with the normal AFM control VI. The supplied screenshot does not establish that all stage commands are safe for every instrument configuration.

## Host.vi

![Host front panel](../labview/html/HOST/Hostp.jpg)

| Control | Function |
|---|---|
| Count(uSec) | Requested FPGA loop interval; also used for host preview waveform `dt` |
| Power of 2 | Exponent controlling the number of **FIFO elements** per read, not samples per channel |
| Window / export mode / averaging | LabVIEW preview spectrum settings (independent of Python Welch settings) |
| intervals | Preview histogram bins |
| base path / SAVE | Destination and save action for the current returned acquisition block |
| Stop | Leaves the host loop and follows the cleanup chain |

![Host block diagram — initialization, acquisition, preview, save and cleanup](../labview/html/HOST/Hostd.jpg)

### Initialization and acquisition

1. Opens the FPGA reference, resets the FPGA, initializes FPGA Stop and Transfer to False and the initial Count to 10 µs, configures a requested host FIFO depth of 16,777,216 elements, starts the FIFO, runs the FPGA without waiting for completion, then sets Transfer True.
2. Each host loop writes the requested Count, then calls `FIFO.Read` for `2^Power of 2` elements with a 30,000 ms timeout. The FIFO data are decimated into four interleaved channels and converted to DBL. First output is SUM, second is DIFF, third and fourth are ticks. For a complete read with exponent 21 this is 524,288 samples per channel; exponent 22 gives 1,048,576.
3. Builds DIFF and SUM waveforms and displays them. The raw deflection waveform also feeds the LabVIEW PSD and histogram VIs. The host sets `dt = Count(uSec) × 10⁻⁶`, rather than deriving it from measured timestamps.
4. On SAVE, the diagram builds a 2D array in **DIFF, SUM, absolute ticks, relative ticks** order, transposes it for row-per-sample output and writes comma-separated numeric data with fixed decimal formatting. The path is `base path/YYYYMMDD/HHMMSS` (no extension is required); a date folder is created if needed. The False SAVE case performs no write. The export contains time-domain data, not the preview PSD.
5. The host loop exits on Stop or error status. The diagram then sets Transfer False, stops the FIFO, resets the FPGA and closes the reference. Use the normal Stop control rather than aborting the VI, and verify safe stage state before reset. Error handling and cleanup behavior under real hardware faults have not been tested here.

## CSV and actual sample rate

Each row contains:

```text
DIFF [V],SUM [V],absolute FPGA ticks,relative FPGA ticks
```

For example, the first rows of recording `095449` (rounded here for readability) contain DIFF ≈ 0.00775 V, SUM ≈ 2.23648 V, and successive absolute tick values differing by 42. The project clock is 40 MHz. Compute the interval and sampling frequency from successive **unsigned 32-bit** absolute counts, handling rollover:

```text
delta_ticks[i] = (ticks[i] - ticks[i-1]) mod 2^32
dt = delta_ticks / 40,000,000
fs = 40,000,000 / mean(delta_ticks)
```

At 42 ticks the actual `dt` is 1.05 µs and `fs` is 952,380.952 Hz. This is not exactly 1 MHz even when the front panel requests 1 µs. The timestamps describe the acquisition-loop cadence; they do not directly establish the ADC aperture instant. For files without timestamps, Python needs a verified fallback sampling rate. The app rejects nonuniform tick spacing rather than applying ordinary Welch to irregular samples.

## Recording workflow

- Retract the tip away from the sample, disable force modulation and feedback using the established AFM6 operating procedure, verify stage safety, then use the host VI. Choose an interval and a complete-block size consistent with the desired resonance and host throughput.
- Record a laser-ON cantilever block, save it, and record a separate laser-OFF detector background with the same gain, sampling settings and electronics. Avoid changing other conditions between the two recordings. The dark file is optional, but useful for interference comparison. Raw dark DIFF must not be divided by near-zero SUM.
- Stop normally. Drop the exported files into the Python sidebar. The app calculates normalized deflection (default `D = 2 DIFF / SUM`), converts dark DIFF PSD approximately using the laser-ON mean SUM, estimates Welch PSD using actual timestamps, fits the first resonance and calculates thermal amplitude and/or Sader–GCI stiffness. The Python plots and formulas are the calibration analysis; the LabVIEW PSD is a preview.

The original HTML exports are included in full; they may be opened locally without LabVIEW. They are static documentation, not an executable or simulation of the instrument.
