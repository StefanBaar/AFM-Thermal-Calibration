"""Dimension-based Sader calibration (1999); hydrodynamics Sader (1998), Maali (2005).
Input frequency in Hz, dimensions in micrometres, density kg/m³, viscosity mPa·s.
The resonance parameters are obtained from the existing SHO fit, not a hydrodynamic PSD fit.
"""
import numpy as np
from scipy.special import kve

RECT = 'Sader 1998 (rectangular)'
MAALI = 'Maali 2005 (approximation)'
MODELS = [RECT, MAALI]
GEOMETRY = {'AC40': (38., 16.), 'AC160': (160., 40.)}
FLUIDS = {'Water (25 °C)': (997.05, .89), 'Air (25 °C, 1 atm)': (1.184, .0184)}


def gamma_rect(re):
    """Sader 1998 eqs. 18, 20–22; calibrated interpolation 1e-6 <= Re <= 1e4.
    Exponentially scaled Bessel functions preserve the K1/K0 ratio.
    """
    re=np.asarray(re,dtype=float)
    if np.any(~np.isfinite(re)) or np.any(re<=0): raise ValueError('Re must be positive and finite.')
    t=np.log10(re); p=np.polynomial.polynomial.polyval
    real=p(t,[.91324,-.48274,.46842,-.12886,.044055,-.0035117,.00069085])/p(t,[1,-.56964,.48690,-.13444,.045155,-.0035862,.00069085])
    imag=p(t,[-.024134,-.029256,.016294,-.00010961,.000064577,-.000044510])/p(t,[1,-.59702,.55182,-.18357,.079156,-.014369,.0028361])
    z=np.sqrt(1j*re)
    return (real+1j*imag)*(1+4j*kve(1,-1j*z)/(z*kve(0,-1j*z)))


def gamma_i(re, model=RECT):
    if model==RECT: return gamma_rect(re).imag
    if model==MAALI: return 3.8018/np.sqrt(2*np.asarray(re))+2.7364/(2*np.asarray(re))
    raise ValueError('Unknown hydrodynamic function.')


def calculate(f0_hz,q,L_um,b_um,rho,eta_mpas,model=RECT):
    vals=np.broadcast_arrays(*[np.asarray(x,dtype=float) for x in (f0_hz,q,L_um,b_um,rho,eta_mpas)])
    if any(np.any(~np.isfinite(x)) or np.any(x<=0) for x in vals): raise ValueError('Sader requires positive finite inputs.')
    f,q,L,b,rho,eta=vals; L=L*1e-6; b=b*1e-6; eta=eta*1e-3
    w=2*np.pi*f; re=rho*w*b*b/(4*eta); gi=gamma_i(re,model)
    k=.1906*rho*L*b*b*q*w*w*gi
    if np.any(~np.isfinite(k)) or np.any(k<=0): raise ValueError('Nonphysical hydrodynamic result.')
    return k,re,gi


def warnings(f0_hz,q,L_um,b_um,rho,eta_mpas,model=RECT):
    _,re,_=calculate(f0_hz,q,L_um,b_um,rho,eta_mpas,model)
    out=[]
    if q<5: out.append('Low Q: weak-damping approximation is questionable (Q < 5 is a diagnostic threshold, not a validity boundary).')
    if L_um/b_um<5: out.append('Short/wide beam: L/b < 5; slender rectangular-beam approximation may be inaccurate.')
    lo,hi=(1e-6,1e4) if model==RECT else (1,1000)
    if not lo<=re<=hi: out.append(f'Re = {re:.3g} outside the recommended {lo:g}–{hi:g} interval; extrapolated result.')
    return out


def elasticities(f0_hz,q,L_um,b_um,rho,eta_mpas,model=RECT):
    """Local logarithmic derivatives d ln k / d ln x, all other inputs fixed."""
    _,re,_=calculate(f0_hz,q,L_um,b_um,rho,eta_mpas,model)
    h=1e-4
    g=(np.log(gamma_i(re*np.exp(h),model))-np.log(gamma_i(re*np.exp(-h),model)))/(2*h)
    return dict(f0=2+g,Q=1.,L=1.,b=2+2*g,rho=1+g,eta=-g)
