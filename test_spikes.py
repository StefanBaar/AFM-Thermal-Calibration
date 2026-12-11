import numpy as np
from spikes import compare
from simple import analyze
from thermal import sho
from gci import stiffness
f=np.arange(0,100001,100.); bg=np.full_like(f,1e-12); H=sho(f,31000,1.8,4e-7)
p=H+bg+2e-13; b=bg.copy(); p=p.copy()
for hz in [16000,61000]: p[int(hz/100)]+=2e-10
for hz in [61000,81000]: b[int(hz/100)]+=1e-10
s=(f,p,{'sum_mean':2.}); off=(f,b,{})
rows=compare(s,off,5)
assert [(r['f_Hz'],r['status']) for r in rows]==[(16000.,'Laser ON only detected'),(61000.,'Both'),(81000.,'Detector only detected')]
assert all(r['status']=='Not checked' for r in compare(s,None,5))
excluded=[(r['lo_Hz'],r['hi_Hz']) for r in rows]
for w in ['Welch likelihood','Linear PSD','Log PSD']:
    r=analyze(s,off,8000,90000,'2 DIFF / SUM',True,w,excluded)
    z=r['fit']['results'][0]
    assert np.isclose(z['area'],4e-7,rtol=1e-4),z
    assert np.isclose(stiffness(z['f0_Hz'],z['Q'],87.7),stiffness(31000,1.8,87.7),rtol=1e-4)
    assert not r['fit']['mask'][160] and not r['fit']['mask'][610] and not r['fit']['mask'][810]
    assert r['p'][160]==p[160]
print('Spike classification, exclusion, raw PSD preservation and all fit objectives passed.')
