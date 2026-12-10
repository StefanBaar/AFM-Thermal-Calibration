"""Reference-coefficient (GCI) calibration using a fundamental SHO fit.
Sumbul et al., Front. Phys. 8:301 (2020), Tables 1–2.
https://doi.org/10.3389/fphy.2020.00301
"""
import math
from thermal import KB

# A in nN s^1.3 / m; frequency in Hz, never kHz or rad/s.
PRESETS = {
    'AC40 — liquid (SHO)': 87.7,
    'AC40 — air': 0.634,
    'AC10 — liquid (SHO)': 4.26,
    'AC10 — air': 0.0344,
}


def stiffness(f0_hz, q, a_nano):
    if not all(math.isfinite(v) and v > 0 for v in (f0_hz, q, a_nano)):
        raise ValueError('GCI requires positive finite f0, Q and A.')
    return a_nano * 1e-9 * q * f0_hz ** 1.3


def inferred_invols(area, k, temp, correction):
    if not all(math.isfinite(v) and v > 0 for v in (area, k, temp, correction)):
        raise ValueError('InvOLS inference requires positive finite inputs.')
    return 1e9 * math.sqrt(correction * KB * temp / (k * area))
