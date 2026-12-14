import numpy as np
from scipy.special import kv
from sader import calculate, gamma_rect, gamma_i, RECT, MAALI, elasticities, warnings
from sensitivity import scenarios, effects, tornado
# Independent direct unscaled-Bessel computation at Re=1, tau=0 (polynomials reduce to constants).
z=np.sqrt(1j)
ref=(.91324-.024134j)*(1+4j*kv(1,-1j*z)/(z*kv(0,-1j*z)))
assert np.allclose(gamma_rect(1),ref,rtol=1e-13)
re=np.logspace(-6,4,1000)
assert np.all(np.isfinite(gamma_rect(re))) and np.all(gamma_rect(re).imag>0)
args=(29454,1.785,38,16,997.05,.89)
k,r,g=calculate(*args,RECT)
assert np.isclose(r,13.268781912057985)
assert np.isclose(k,.0948038613891855)
assert np.isclose(calculate(*args,MAALI)[0],.09506200648767206)
assert np.isclose(calculate(args[0],2*args[1],*args[2:])[0],2*k)
assert np.isclose(calculate(*args[:2],2*args[2],*args[3:])[0],2*k)
assert len(warnings(*args))==2
try: calculate(*args[:-1],0)
except ValueError: pass
else: raise AssertionError('Invalid viscosity accepted')
models=scenarios(args[0],args[1],2e-7,250,298,.8174,87.7,(*args[2:],RECT))
for name,(p,fn) in models.items():
    rows=effects(p,fn,.1)
    assert all(np.isfinite(z['minus']) and np.isfinite(z['plus']) for z in rows)
    if name=='Thermal': assert np.isclose(rows[0]['plus'],100*(1/1.1**2-1))
    if name=='Conventional Sader':
        for row in rows: assert np.isclose(row['elasticity'],elasticities(*args)[row['parameter']],rtol=1e-7)
assert len(tornado(models,.1).data)==6
print('Rectangular hydrodynamic function, Maali, unit conversions, linear factors, warnings and sensitivity tests passed.')
