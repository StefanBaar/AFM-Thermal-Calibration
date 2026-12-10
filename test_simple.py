import numpy as np
from simple import parse, analyze
from thermal import sho, calibration
f=np.arange(0,100001,100.)
area=4e-7
bg=np.full_like(f,1e-12)
info={'sum_mean':2.0}
r=analyze((f,sho(f,31000,1.8,area)+bg+2e-13,info),(f,bg,{}),8000,90000,'2 DIFF / SUM')
assert np.isclose(r['fit']['results'][0]['area'],area,rtol=1e-4)
a=parse(('0.01,2.2,42,42\n'*256).encode()); assert a.shape==(256,4)
assert np.isclose(calibration(area,250,298,.8174)['k_N_m'],.1345157152928,rtol=.001)
print('Simplified workflow tests passed.')
