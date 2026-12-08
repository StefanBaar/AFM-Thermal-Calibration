import numpy as np
from scipy.integrate import quad
from thermal import sho, fit_psd, spectrum, calibration
for q in (.4,1.8,40):
    val=quad(lambda x: sho(x*31000,31000,q,2e-6)*31000,0,np.inf,epsabs=1e-13)[0]
    assert np.isclose(val,2e-6,rtol=1e-6)
f=np.linspace(0,476190,16385); p=sho(f,31000,1.8,5e-7)+1e-13
r=fit_psd(f,p,[(8000,90000)],[(31000,1.8)])['results'][0]
assert np.isclose(r['area'],5e-7,rtol=1e-5)
assert np.isclose(r['f0_Hz'],31000,rtol=1e-5)
rng=np.random.default_rng(7); n=4096
a=np.column_stack([rng.normal(0,.001,n),np.full(n,2.4),(np.arange(n,dtype=np.int64)*42+2**32-100)%2**32,np.full(n,42)])
_,p1,_,_,i=spectrum(a,1e6,40e6,1024,.5,'hann','DIFF / SUM')
_,p2,_,_,_=spectrum(a,1e6,40e6,1024,.5,'hann','2 DIFF / SUM')
assert i['tick_min']==i['tick_max']==42 and i['tick_mismatch']==0
assert np.isclose(i['fs'],40e6/42)
assert np.allclose(p2,4*p1,rtol=1e-12,atol=0)
assert np.isclose(calibration(1e-6,150,298,1)['k_N_m']/calibration(1e-6,300,298,1)['k_N_m'],4)
print('All numerical tests passed.')
