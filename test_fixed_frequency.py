import numpy as np
from thermal import sho, fit_psd
from simple import analyze
from gci import stiffness
f=np.linspace(0,150000,3001)
p=sho(f,31000,1.8,5e-7)+1e-13
kwargs=dict(ranges=[(8000,90000)],guesses=[(27000,2.)])
a=fit_psd(f,p,**kwargs)
b=fit_psd(f,p,**kwargs,fixed_f0=31000)
c=fit_psd(f,p,**kwargs,fixed_f0=26000)
assert not a['f0_fixed'] and b['f0_fixed']
assert b['results'][0]['f0_Hz']==31000 and c['results'][0]['f0_Hz']==26000
assert np.isclose(b['results'][0]['Q'],1.8,rtol=1e-5)
assert np.isclose(b['results'][0]['area'],5e-7,rtol=1e-5)
assert c['rms_residual']>a['rms_residual']
assert not np.isclose(c['results'][0]['Q'],b['results'][0]['Q'])
assert not np.isclose(c['results'][0]['area'],b['results'][0]['area'],rtol=1e-3,atol=0)
assert np.isclose(b['results'][0]['peak_Hz'],31000*np.sqrt(1-1/(2*1.8**2)))
assert stiffness(c['results'][0]['f0_Hz'],c['results'][0]['Q'],87.7)!=stiffness(b['results'][0]['f0_Hz'],b['results'][0]['Q'],87.7)
assert analyze((f,p,{'sum_mean':2}),None,8000,90000,'2 DIFF / SUM',fixed_f0=26000)['fit']['results'][0]['f0_Hz']==26000
for bad in (8000,90000,float('nan')):
    try: fit_psd(f,p,**kwargs,fixed_f0=bad)
    except ValueError: pass
    else: raise AssertionError('invalid frequency accepted')
print('Fixed-frequency refit, peak formula and validation tests passed.')
