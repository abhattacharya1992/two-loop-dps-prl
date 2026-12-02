#!/usr/bin/env python3
"""Independent checks for one cross-pair longitudinal integral and static overlap.
The transverse test is an explicitly specified subtracted scalar model, NOT
an integration of the full two-loop graph or a proof of all zero bins.
"""
import mpmath as mp
import sympy as s
mp.mp.dps=65

def static_pv(d,eta):
    # t=a-c, perform c contour at fixed t. Combine both halves of the
    # t-axis and use t/d -> 1/u on its large-magnitude part. The PV at 1
    # is now an ordinary convergent integral.
    fun=lambda u: (2*eta if u==1 else 2*(u**(-eta)-u**eta)/(1-u*u))
    return d**(-eta)*mp.quad(fun,[0,mp.mpf('0.25'),mp.mpf('0.75'),1])

def static_J(u,v,eta):
    d=u+v
    if d==0: return mp.mpc(0) # analytic scaleless prescription, not d->0
    if d<0: raise ValueError('only nonnegative offsets here')
    pv=static_pv(d,eta)
    return 2j*mp.pi*(pv+1j*mp.pi*d**(-eta))

def static_check():
    u,v=map(mp.mpf,['0.37','2.13'])
    count=0
    for eta in map(mp.mpf,['0.05','0.17','0.31']):
        for a,b in ((u,v),(u,0),(0,v)):
            d=a+b;actual=static_J(a,b,eta)
            expected=(-2*mp.pi**2+2j*mp.pi**2*mp.tan(mp.pi*eta/2))*d**(-eta)
            assert abs(actual-expected)<mp.mpf('1e-39'),(eta,a,b,actual-expected)
            count+=1
    return count

def overlaps_check():
    u,v=map(mp.mpf,['0.37','2.13'])
    for eta in map(mp.mpf,['0.05','0.17','0.31']):
        uv=static_J(u,v,eta);u0=static_J(u,0,eta);ov=static_J(0,v,eta)
        daughter=uv;left=ov-uv;right=u0-uv;parent=-ov-u0+uv
        assert abs(daughter+left+right+parent)<mp.mpf('1e-55')
        assert abs(daughter+left+right)>1 # omit parent-parent control
    a,c,u,v=s.symbols('a c u v'); A=s.Symbol('A');
    dd=1/((c-u)*(-a-v))
    pd=(1/c-1/(c-u))/(-a-v)
    dp=1/(c-u)*(1/(-a)-1/(-a-v))
    pp=(1/c-1/(c-u))*(1/(-a)-1/(-a-v))
    assert s.cancel(dd+pd+dp+pp-1/(c*(-a)))==0
    assert s.cancel(dd+pd+dp-1/(c*(-a)))!=0
    return 3

def pv_longitudinal(A,u,v):
    # Numerical PV in v_long=w, after removing the residue at w=u by
    # mapping the two subintervals onto (0,1).  The kernel is exactly
    # 1/[(w-u)(A+v*w)]. Use w=u*t for (0,u), w=u/t for (u,infty).
    # The two singular terms combine at t=1 (symmetric cutoff in w has
    # the same PV limit). This is a numerical calculation, no log input.
    def f(t):
        if t==1: return (A-v*u)/(A+v*u)**2
        return (1/(A*t+v*u)-1/(A+v*u*t))/(1-t)
    return mp.quad(f,[0,mp.mpf('0.25'),mp.mpf('0.75'),1])

def longitudinal_check():
    count=0
    for A,u,v in [('1.4','.12','.19'),('2','.07','.42'),('.0002','.02','.03')]:
        A,u,v=map(mp.mpf,(A,u,v))
        pv=pv_longitudinal(A,u,v)
        # Direct PV quadrature + causal residue, independent of log evaluation.
        num=2j*mp.pi*(pv-1j*mp.pi/(A+u*v))
        exact=2j*mp.pi/(A+u*v)*(mp.log(A/(u*v))-1j*mp.pi)
        assert abs(num-exact)<mp.mpf('1e-45')*max(1,abs(exact)),(num,exact)
        count+=1
    return count

def regulated_regions(A,u,v,eta):
    # One scalar exchange, common eta prescription of the manuscript.
    # Collinear integral: -2*pi*i/A * int_0^infty t^(-1-eta)/(1+u*t/A) dt
    # continued from -1<eta<0. Soft quadrant rapidities use sinh and cosh.
    C=lambda z: -2j*mp.pi/A*(z/A)**eta*mp.pi/mp.sin(mp.pi*eta)
    Ys=mp.beta(eta/2,1-eta)
    Yc=mp.power(2,-eta)*mp.beta(mp.mpf('0.5'),eta/2)
    Rs=mp.mpf('0.5')*A**(-1-eta/2)*(mp.pi/mp.tan(mp.pi*eta/2)-1j*mp.pi)
    Rc=-mp.mpf('0.5')*A**(-1-eta/2)*mp.pi/mp.sin(mp.pi*eta/2)
    soft=-4*(Ys*Rs+Yc*Rc)
    glauber=-static_J(u,v,eta)/A
    return C(u),C(v),soft,glauber

def regulated_region_check():
    A,u,v=map(mp.mpf,['0.23','0.011','0.037'])
    target=2j*mp.pi/A*(mp.log(A/(u*v))-1j*mp.pi)
    old=None
    for eta in map(mp.mpf,['0.02','0.002','0.0002','0.00002']):
        c1,c2,soft,g=regulated_regions(A,u,v,eta)
        err=abs(sum((c1,c2,soft,g))-target)
        # The residual vanishes linearly with eta; dropping any of the
        # collinear regions or the Glauber term cannot yield this limit.
        if old is not None: assert err<old/8
        old=err
        assert abs((c1+c2+soft)-target)>1
        print('eta',mp.nstr(eta,5),'region-sum error',mp.nstr(err,8))
    return 4

def transverse_error(lam):
    # Units Q=1. A=lambda^2*r^2, sigma1*sigma2=lambda^4, b=1/lambda.
    # After scaling d^2l, the radial exact - LP error, with the common
    # factor 2*pi*i and angular measure removed, is the expression below.
    # J0(r)-1 is the angular average of exp(i l.b)-1.
    def integrand(r):
        if r==0:return mp.mpc(0)
        W=mp.besselj(0,r)-1
        return -lam**2*W*(mp.log(r*r/(lam*lam))-1j*mp.pi)/(r*(r*r+lam*lam))
    return mp.quad(integrand,[0,lam,mp.sqrt(lam),1])

def transverse_check():
    # |J0(r)-1| <= r^2/4. Use a rigorous upper bound on the integral
    # from the triangle inequality. Here eta=epsilon=0 for the *difference*,
    # which is convergent. For c in a positive compact interval the same
    # proof works with changed constants; no uniform claim at c=0.
    prev=None
    for lam in map(mp.mpf,['.1','.03','.01','.003','.001']):
        err=transverse_error(lam)
        T=1/lam**2
        # exact integral of abs(log t)/(1+t) from 0 to T, T>=1
        int_abslog=mp.pi**2/6+mp.log(T)*mp.log1p(T)+mp.polylog(2,-T)
        bound=lam**2/8*(int_abslog+mp.pi*mp.log1p(T))
        assert abs(err)<=bound
        if prev is not None: assert abs(err)<prev
        prev=abs(err)
        print('lambda',mp.nstr(lam,5),'error',mp.nstr(abs(err),10),'bound',mp.nstr(bound,10),
              'error/[lambda^2 log^2(1/lambda)]',mp.nstr(abs(err)/(lam**2*mp.log(1/lam)**2),8))
    # Negative control: remove the transverse subtraction. The error is
    # then nonintegrable at r=0, since the LP term contains log(r)/r.
    assert s.limit(s.log(s.Symbol('z',positive=True))/s.Symbol('z',positive=True),s.Symbol('z',positive=True),0,dir='+')==-s.oo

if __name__=='__main__':
    print('Static PV integrals:',static_check(),flush=True)
    print('Regulated attachment sums:',overlaps_check(),flush=True)
    print('Cross-pair longitudinal integrals:',longitudinal_check(),flush=True)
    print('Regulated cross-pair region sums:',regulated_region_check(),flush=True)
    transverse_check()
    print('PASS: subtracted scalar model only; no full transverse or renormalised overlap closure claimed.')
