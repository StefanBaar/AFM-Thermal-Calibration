import numpy as np
from scipy.integrate import quad
from theory import peak_ratio,area_fraction
from thermal import sho
for q in (.4,1/np.sqrt(2),1.8,15.,100.):
    f0=29.53
    r=float(peak_ratio(q))
    x=np.unique(np.r_[np.linspace(0,2*f0,100001),r*f0])
    assert abs(x[np.argmax(sho(x,f0,q,1))]-f0*r)<1e-3
    frac=area_fraction(8,90,f0,q)
    direct=quad(lambda f: sho(f,f0,q,1),8,90,points=[f0],epsabs=1e-10)[0]
    assert np.isclose(frac,direct,rtol=1e-8)
    assert 0<frac<1
    assert area_fraction(0,10*f0,f0,q)>frac
    assert np.isclose(area_fraction(8e3,90e3,f0*1e3,q),frac)
print('Theory peak ratio and finite-area tests passed.')
