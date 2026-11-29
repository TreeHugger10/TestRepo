"""Analytic synthetic plane-wave test; no material coefficients are inferred."""
import numpy as np
from optical_math import EPS0,C0,coupling_per_volt,rotate_eo_tensor

def main():
    n=2.;area=2e-12;wavelength=1550e-9;r_value=1e-12;rf_value=3.
    weight=np.full((4,3),area/12);z0=1/(EPS0*C0)
    ex=np.sqrt(2*z0/(n*area))
    e=np.zeros((4,3,3),complex);h=np.zeros_like(e);rf=np.zeros_like(e)
    e[...,0]=ex;h[...,1]=n*ex/z0;rf[...,0]=rf_value
    r=np.zeros((3,3,3));r[0,0,0]=r_value
    kw=dict(e=e,h=h,weight=weight,ln_weight=weight,epsr_ln_xyz=np.array([n*n]*3),rf_per_V=rf,r_mode=r,wavelength_m=wavelength)
    expected=-np.pi/wavelength*n**3*r_value*rf_value
    measured=coupling_per_volt(**kw)
    np.testing.assert_allclose(measured,expected,rtol=1e-12,atol=1e-20)
    phase=np.exp(.7j)
    np.testing.assert_allclose(coupling_per_volt(**dict(kw,e=e*phase,h=h*phase)),expected,rtol=1e-12,atol=1e-20)
    np.testing.assert_allclose(coupling_per_volt(**dict(kw,rf_per_V=-rf)),-expected,rtol=1e-12,atol=1e-20)
    R=np.array([[0.,0.,1.],[1.,0.,0.],[0.,1.,0.]])
    crystal=np.zeros((3,3,3));crystal[2,2,2]=r_value
    np.testing.assert_array_equal(rotate_eo_tensor(crystal,R),r)
    print('PASS: analytic plane-wave Pockels slope, phase invariance, voltage polarity, full tensor rotation')
if __name__=='__main__':main()
