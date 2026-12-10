import numpy as np
from gci import PRESETS, stiffness, inferred_invols
from simple import analyze
from thermal import sho, calibration

# Paper's AC40 mean parameters and SI scaling.
assert np.isclose(stiffness(29750, 1.634, PRESETS['AC40 — liquid (SHO)']), .094, rtol=.02)
assert np.isclose(stiffness(108000, 40, PRESETS['AC40 — air']), .089, rtol=.03)
# Inversion uses the identical thermal convention.
k=stiffness(31000,1.8,87.7); a=4e-7
s=inferred_invols(a,k,298,.8174)
assert np.isclose(calibration(a,s,298,.8174)['k_N_m'],k)
# A uniform gain changes the thermal area, not f0, Q or GCI stiffness.
f=np.arange(0,100001,100.); bg=np.full_like(f,1e-12)
for gain in (.5, 1., 2.):
    p=(sho(f,31000,1.8,a)+bg)*gain**2
    for b in (None,(f,bg*gain**2,{})):
        r=analyze((f,p,{'sum_mean':2.}),b,8000,90000,'2 DIFF / SUM')['fit']['results'][0]
        assert np.isclose(stiffness(r['f0_Hz'],r['Q'],87.7),k,rtol=1e-4)
        assert np.isclose(r['area'],a*gain**2,rtol=1e-4)
for bad in (0,-1,float('nan')):
    try: stiffness(31000,1.8,bad)
    except ValueError: pass
    else: raise AssertionError('Invalid coefficient accepted')
print('GCI coefficient, gain invariance, optional background and InvOLS inversion tests passed.')
