#!/usr/bin/env python3
"""Evaluate the actual isotropic soft-p qQ reduced tadpole with transported R.

The hard companion numerator removes its leading ell denominator. The
remaining soft loop is a shifted rapidity tadpole; its full-d evaluation is
needed because its longitudinal-only expression has a 1/eta pole. This is a
sector result, not the complete vector-family subtraction.
"""
from pathlib import Path
import json
import mpmath as m
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
m.mp.dps=70
out={}
def check(name,v,w,tol='1e-35'):
    err=abs(v-w)/max(1,abs(v),abs(w))
    assert err<m.mpf(tol),(name,v,w,err)
    out[name]={'analytic':m.nstr(v,48),'independent':m.nstr(w,48),'relative_error':m.nstr(err,10),'tolerance':tol}
    print(name,'PASS',m.nstr(err,8),flush=True)

def closed(d,eta,aa,la,mass2,nu):
    h=eta/2;r=d/2-1;c=aa/(m.sqrt(2)*la)
    return (-1j*nu**eta*(m.sqrt(2)*la)**(-eta)/(4*m.pi)**(d/2)
        *m.gamma(m.mpf('.5')-h)/m.sqrt(m.pi)*m.gamma(h-r)
        *mass2**(r-h)*m.hyp2f1(h,h-r,m.mpf('.5'),-c*c/mass2))

# A true common convergence domain for the independent Euclidean-component
# integration. Analytic continuation to d=4-2epsilon follows only afterwards.
dv=m.mpf('2.4');et=m.mpf('.7');aa=m.mpf('1.31');la=m.mpf('.43')
mass2=m.mpc('.83','-.19');nu=m.mpf('1.17');c=aa/(m.sqrt(2)*la)
b=(3-dv)/2
pref=-1j*nu**et*(m.sqrt(2)*la)**(-et)*m.gamma(b)/(4*m.pi)**((dv-1)/2)/(2*m.pi)
f=lambda w:((w-c)**2+mass2)**(-b)
num=pref*m.quad(lambda t:t**(-et)*(f(t)+f(-t)),[0,m.mpf('.02'),m.mpf('.2'),1,c,5,20,100,m.inf])
check('full_d_shifted_tadpole_real_axis',closed(dv,et,aa,la,mass2,nu),num,'1e-19')

# Independent Feynman-parameter integral for the remaining one-dimensional
# convolution. It has a fixed integrable end-point, no fitted coefficients.
h=et/2;r=dv/2-1
param=m.quad(lambda t:t**(h-1)*(1-t)**(-h-m.mpf('.5'))*(mass2+t*c*c)**(r-h),
             [0,m.mpf('.01'),m.mpf('.2'),m.mpf('.8'),m.mpf('.99'),1])
pref2=-1j*nu**et*(m.sqrt(2)*la)**(-et)/(4*m.pi)**(dv/2)*m.gamma(h-r)/m.gamma(h)
check('full_d_shifted_tadpole_Euler_parameter',closed(dv,et,aa,la,mass2,nu),pref2*param,'1e-10')

def massless(d,eta,aa,la,nu):
    h=eta/2;r=d/2-1;c=aa/(m.sqrt(2)*la)
    return (-1j*nu**eta*(m.sqrt(2)*la)**(-eta)/(4*m.pi)**(d/2)
        *m.gamma(m.mpf('.5')-h)*m.gamma(h-r)*m.gamma(r)
        /(m.gamma(h)*m.gamma(r+m.mpf('.5')-h))*(c*c)**(r-h))

# This test is in the dimensionally meromorphic domain, not a direct UV-
# convergent real integral. The distinction is recorded in the output.
dd=4-2*m.mpf('.23');ee=m.mpf('.17');tiny=m.mpf('1e-18')*(1-1j)
check('massless_hypergeometric_branch',massless(dd,ee,aa,la,nu),closed(dd,ee,aa,la,tiny,nu),'1e-12')
r=dd/2-1;c=aa/(m.sqrt(2)*la)
eta_slope=(-1j/(4*m.pi)**(dd/2)*m.sqrt(m.pi)*m.gamma(-r)*m.gamma(r)
           /(2*m.gamma(r+m.mpf('.5')))*(c*c)**r)
# Symmetric high-precision derivative avoids asking gamma(0) at the origin.
hh=m.mpf('1e-24')
der=(massless(dd,hh,aa,la,nu)-massless(dd,-hh,aa,la,nu))/(2*hh)
check('massless_branch_has_no_eta_pole',eta_slope,der,'1e-40')
tad0=-1j*m.gamma(1-dd/2)/(4*m.pi)**(dd/2)*mass2**(dd/2-1)
vv=(closed(dd,hh,aa,la,mass2,nu)+closed(dd,-hh,aa,la,mass2,nu))/2
check('eta_zero_keeps_massive_tadpole',tad0,vv,'1e-40')

out['formula']={
 'd':'4-2 epsilon','r':'d/2-1','h':'eta/2','c':'a/(sqrt(2)*lambda)',
 'I_d':'-i nu^eta (sqrt(2)*lambda)^(-eta)/(4pi)^(d/2) * Gamma(1/2-h)/sqrt(pi) * Gamma(h-r) * (m2)^(r-h) * 2F1(h,h-r;1/2;-c^2/m2)',
 'physical_mass':'m2=-i delta with original delta>0',
 'original_transport':'a=x_h-lambda^2 W; regulator nu^eta |a+lambda(Z+U)|^(-eta), never replaced by a regulator on soft p',
 'massless_branch':'-i nu^eta (sqrt(2)*lambda)^(-eta)/(4pi)^(d/2) * Gamma(1/2-h)Gamma(h-r)Gamma(r)/(Gamma(h)Gamma(r+1/2-h)) * (c^2)^(r-h)',
 'eta_zero':'-i Gamma(1-d/2)/(4pi)^(d/2) (m2)^(d/2-1)',
 'massless_eta_zero':'O(eta) at generic epsilon because 1/Gamma(eta/2)=eta/2+O(eta^2); possible dimensional poles remain explicit',
 'nested_K_mass_bound':'after the angularly odd leading term vanishes, massive tadpole times the K=0 boundary is at worst (m2)^(1-2 epsilon); tends to zero for 0<Re epsilon<1/2',
 'W_tail':'massless branch times Dr^-1 DQ^-2 behaves |W|^(-1-2 epsilon-eta), convergent for Re(2epsilon+eta)>0',
 'not_claimed':'No complete finite full/operator endpoint remainder: the original D_ell subleading boundary and other soft-quark charts/contacts require their own assignments.'}
out['status']='PASS'
(ROOT/'results/shifted_soft_quark_tadpole.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS: shifted physical-momentum rapidity tadpole evaluated in full d.')
