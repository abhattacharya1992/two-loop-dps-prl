#!/usr/bin/env python3
"""Exact residues and variable-offset bounds for the eikonal interbeam exchange.
Transverse Gram variables are arbitrary. This is an integrated result for the
projected/eikonal Glauber sector with compact transverse test functions (or
independent analytic UV regulation); not a claim of full QCD overlap closure.
"""
import sympy as s
import mpmath as mp
mp.mp.dps=45

def residues():
    x,z,c,K,Q,L=s.symbols('x z c K Q L',real=True)
    # p.n=1; K=|k_T|^2, Q=k_T.l_T, L=|l_T|^2, positive Euclidean transverse dot.
    d1=2*x*z-K;d2=-2*(1-x)*z-K;d3=2*x*(z+c)-(K+2*Q+L)
    root=-K/(2*(1-x));ud=(K/(1-x)+(K+2*Q+L)/x)/2
    rd=1/(-2*(1-x)*d1.subs(z,root)*d3.subs(z,root))
    assert s.cancel(rd-1/(4*x*K*(c-ud)))==0
    # Complete square: a daughter offset cannot be less than l_T^2/2.
    assert s.cancel(ud-L/2-(K+2*(1-x)*Q+(1-x)**2*L)/(2*x*(1-x)))==0
    u0=L/2;up=(K/x+(K-2*Q+L)/(1-x))/2
    h2=K-2*x*Q+x*x*L
    assert s.cancel(up-u0-h2/(2*x*(1-x)))==0
    d2p=2*(1-x)*(c-z)-(K-2*Q+L)
    rootp=c-(K-2*Q+L)/(2*(1-x))
    rp=1/(-2*(1-x)*d1.subs(z,rootp)*(2*c-L))
    assert s.cancel(rp+1/(8*x*(1-x)*(c-u0)*(c-up)))==0
    # Multiply parent residue by the leading -2 p.n emission numerator.
    # The common 2*pi*i from the contour is omitted on both sides.
    assert s.cancel(-2*rp-(1/(c-up)-1/(c-u0))/(2*h2))==0
    # Negative control: treating parent as a single pole leaves a nonzero coefficient.
    assert s.cancel(-2*rp-1/(2*h2*(c-up)))!=0
    return 5

def static_parent():
    # Derive the exact finite difference at arbitrary offsets. The sign of
    # the phase is fixed by the common incoming prescription. J0=-2*pi^2.
    u,v,h=s.symbols('u v h',positive=True); eta=s.symbols('eta',real=True)
    C=-2*s.pi**2+2*s.I*s.pi**2*s.tan(s.pi*eta/2)
    J=lambda a,b:C*(a+b)**(-eta)
    assert s.limit(J(u+h,v)-J(u,v),eta,0)==0
    assert s.limit(s.diff(J(u,v),u),eta,0)==0 # coincident parent poles
    assert s.limit(J(u+h,v+h)-J(u,v+h)-J(u+h,v)+J(u,v),eta,0)==0
    assert s.limit(J(u+h,v),eta,0)!=0 # omitted pole control
    return 3

def bound(lam,M,R=mp.mpf(1),quadratic=True):
    L=lam*mp.sqrt(M)
    assert L<R
    if quadratic:return L**2*(mp.pi+2)/4+L**2/2*(mp.log(R/L)**2+mp.pi*mp.log(R/L))
    return L*(2*mp.pi+5)

def radial(lam,W,quadratic=True):
    def f(r):
        if r==0:return mp.mpc(0)
        rho2=lam*lam*W(r)
        if rho2==0:return mp.mpc(0)
        u=r*r/rho2
        phase=(1-mp.cos(r)) if quadratic else (mp.exp(1j*r)-1)
        return -phase*(mp.log(u)-1j*mp.pi)/(r*(1+u))
    return mp.quad(f,[0,lam/2,lam,2*lam,mp.sqrt(lam),mp.mpf('0.5'),1])

def variable_offsets():
    # W bounded above, may approach zero: no positive lower bound is used.
    cases=[('nonconstant',lambda r:(1+r*r)*(mp.mpf('.3')+(r-mp.mpf('.2'))**2),mp.mpf(3)),('vanishing at origin',lambda r:r*r*(1+r*r),mp.mpf(2))]
    count=0
    for name,W,M in cases:
        for lam in map(mp.mpf,['0.1','0.01','0.001']):
            for q in (True,False):
                a=abs(radial(lam,W,q));b=bound(lam,M,quadratic=q)
                assert a<=b,(name,lam,q,a,b)
                print(name,'lambda',mp.nstr(lam,4),'quadratic' if q else 'linear','error',mp.nstr(a,9),'bound',mp.nstr(b,9),flush=True)
                count+=1
    return count
if __name__=='__main__':
    print('Exact residue identities:',residues(),flush=True)
    print('Parent/static identities:',static_parent(),flush=True)
    print('Variable-offset error-bound checks:',variable_offsets(),flush=True)
    print('PASS: projected interbeam eikonal model, with compact transverse support; no full overlap closure claimed.')
