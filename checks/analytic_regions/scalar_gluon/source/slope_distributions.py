#!/usr/bin/env python3
"""New finite-width hard-slope distributions from freshly regenerated scalars.
This evaluates particular z-boundary distributions, not complete matching.
"""
from pathlib import Path
import sys, pickle, json
import sympy as s
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'regenerated/source'))
import exact_scalar as a
mp.mp.dps=55
OUT=ROOT/'outputs'
raw=pickle.loads((ROOT/'regenerated/results/scalar_exact.pkl').read_bytes())['data']
laur=pickle.loads((ROOT/'regenerated/results/scalar_laurent.pkl').read_bytes())
DQ=a.dot(a.add(a.k1,a.k2),a.add(a.k1,a.k2))+s.I*a.delta
D3=a.dot(a.k3,a.k3)+s.I*a.delta
Dm=a.dot(a.m,a.m)+s.I*a.delta
Dn=a.dot(a.n,a.n)+s.I*a.delta
Z=a.add(a.scale(-2*a.eK,a.R),a.scale(-(2-a.x),a.e))
O=a.add(a.scale(2*(a.fK-a.fQ),a.R),a.scale(-(a.x-a.xh),a.f))
F0=a.dot(a.k3,a.n)*a.dot(Z,O)-a.dot(Z,a.n)*a.dot(O,a.k3)
base=F0/(4*(a.x-a.z)*a.z*DQ*D3*Dm*Dn)
hh=2*a.d-3
C23=base*(hh*(2*(a.x-a.z)-a.xh)-a.z)/(a.xh-a.x+a.z)
C31=base*(hh*(2*a.z-a.xh)-(a.x-a.z))/(a.xh-a.z)
Cct=base*2*hh
compress={DQ:s.Symbol('DeltaQ'),D3:s.Symbol('Delta3'),Dm:s.Symbol('Deltam'),Dn:s.Symbol('Deltan')}
print('Begin symbolic C0',flush=True)
for hi,target in [(0,Cct),(2,C23),(3,C31)]:
    print('C0 hard',hi,flush=True)
    actual=next(r['coeff'][0] for r in laur if r['source']==0 and r['hard']==hi)
    assert s.cancel((actual-target).xreplace(compress))==0
print('C0 checks done',flush=True)
assert all(not r['coeff'].get(1,0) for r in laur)
assert all(not r['coeff'].get(0,0) for r in laur if r['source']!=0)
RR=F0*(2*(a.d-1)*a.xh-a.x)/(4*a.xh*(a.x-a.xh)*DQ*D3*Dm*Dn)
assert s.cancel(s.cancel(((a.z-(a.x-a.xh))*C23).xreplace(compress)).subs(a.z,a.x-a.xh)-RR.xreplace(compress))==0
assert s.cancel(s.cancel(((a.xh-a.z)*C31).xreplace(compress)).subs(a.z,a.xh)-RR.xreplace(compress))==0
combined=Cct+C23+C31
expected=base*(a.x**2+2*(a.d-2)*a.x*a.xh-4*(a.d-1)*(a.x-a.z)*a.z)/((a.xh-a.z)*(a.xh-a.x+a.z))
assert s.cancel((combined-expected).xreplace(compress))==0
r=s.Rational
K=[r(1,3),r(1,4)]; L=[r(1,7),-r(1,5)]; q=[r(1,6),r(1,8)]
edot=lambda p,q:sum(pi*qi for pi,qi in zip(p,q))
sub={a.x:r(3,5),a.xh:r(2,5),a.y:r(1,3),a.v:-r(1,7),a.delta:r(1,23),a.d:r(15,4),
 a.K2:edot(K,K),a.L2:edot(L,L),a.Q2:edot(q,q),a.KL:edot(K,L),a.KQ:edot(K,q),a.LQ:edot(L,q),
 a.eK:-K[0],a.eL:-L[0],a.eQ:-q[0],a.fK:-K[0],a.fL:-L[0],a.fQ:-q[0],a.ef:-1}
ev=lambda e:mp.mpc(str(s.N(s.re(e),60)),str(s.N(s.im(e),60)))
def rational_mp(expr):
    nn,dd=s.fraction(s.cancel(expr))
    nc=[ev(c) for c in s.Poly(nn,a.z).all_coeffs()]
    dc=[ev(c) for c in s.Poly(dd,a.z).all_coeffs()]
    return lambda zz:mp.polyval(nc,zz)/mp.polyval(dc,zz)
res=ev(RR.subs(sub)); results=[]
print('Starting numerical slopes',flush=True)
for hi,C0,z0,causal_sign in [(2,C23,r(1,5),1),(3,C31,r(2,5),-1)]:
    rec=next(rec for rec in raw if rec['source']==0 and rec['hard']==hi)
    print('Building numeric polynomial',hi,flush=True)
    N=s.Poly(rec['numerator'].subs(sub),a.u,a.z).as_expr()
    Den=rec['denominator'].subs(sub)
    phi=1+2*(a.z-z0)+(a.z-z0)**2
    c0=s.cancel(C0.subs(sub)*phi-(RR if hi==2 else -RR).subs(sub)/(a.z-z0))
    cf=rational_mp(c0)
    center=mp.mpf(str(z0)); width=mp.mpf('.04')
    lo=center-width; up=center+width
    pv=mp.quad(cf,[lo,center,up])
    for U in [1000,10000,-1000,-10000]:
        print('Quadrature',hi,U,flush=True)
        rat=s.cancel((N*phi/Den).subs(a.u,U)); fun=rational_mp(rat)
        den_factors=[a.dot(k,k)+s.I*a.delta for k in (a.k1,a.k2,a.k3,a.m,a.n)]+[rec['source_den'],rec['hard_den']]
        roots=[]
        for df in den_factors:
            pol=s.Poly(df.subs(sub).subs(a.u,U),a.z)
            if pol.degree()==1: roots.append(ev(-pol.nth(0)/pol.nth(1)))
        cuts=[lo,up]
        for pole in roots:
            if lo<mp.re(pole)<up:
                for k in [-1000,-100,-10,-1,0,1,10,100,1000]:
                    cut=mp.re(pole)+k*abs(mp.im(pole))
                    if lo<cut<up:cuts.append(cut)
        cuts=sorted(set(cuts))
        eta=mp.mpf('.37'); vv=mp.mpf(str(sub[a.v]))
        regulated=lambda zz:abs(mp.mpf(U)/(mp.mpf(U)-vv+zz))**eta*fun(zz)
        value=mp.quad(regulated,cuts)
        prediction=pv+causal_sign*1j*mp.pi*mp.sign(U)*res
        error=abs(value-prediction)/max(1,abs(prediction))
        assert error<mp.mpf('0.03'),(hi,U,error)
        results.append({'hard':hi,'u':U,'eta':str(eta),'normalized_integral':str(value),'distribution_prediction':str(prediction),'relative_error':str(error)})
    for sign in [1,-1]:
        es=[mp.mpf(q['relative_error']) for q in results if q['hard']==hi and mp.sign(q['u'])==sign]
        assert es[1]<es[0]/5,(hi,sign,es)
    print('Exact integral',hi,flush=True)
    U=37; f=s.cancel((N*phi/Den).subs(a.u,U))
    np,dp=map(lambda e:s.Poly(e,a.z),s.fraction(f))
    qp,rp=s.div(np,dp); ant=s.integrate(qp.as_expr(),a.z)
    exact=ev(ant.subs(a.z,s.Rational(str(up)))-ant.subs(a.z,s.Rational(str(lo))))
    rootdict=s.roots(dp.as_expr(),a.z)
    assert all(mult==1 for mult in rootdict.values())
    roots=list(rootdict)
    assert len(roots)==dp.degree()
    for pole in roots:
        residue=s.cancel(rp.as_expr().subs(a.z,pole)/s.diff(dp.as_expr(),a.z).subs(a.z,pole))
        bp=ev(pole); exact+=ev(residue)*(mp.log(up-bp)-mp.log(lo-bp))
    ff=rational_mp(f); cuts=[lo,up]
    for pole in roots:
        bp=ev(pole)
        for k in [-100,-10,-1,0,1,10,100]:
            cut=mp.re(bp)+k*abs(mp.im(bp))
            if lo<cut<up:cuts.append(cut)
    direct=mp.quad(ff,sorted(set(cuts)))
    err=abs(direct-exact)/max(1,abs(exact)); assert err<mp.mpf('1e-35'),(hi,err)
    results.append({'hard':hi,'finite_u':U,'exact_log_integral':str(exact),'real_axis_quadrature':str(direct),'relative_error':str(err)})
summary={'status':'PASS','scope':'Evaluated leading hard-slope z-distributions at fixed generic outer variables; not complete matched endpoint amplitude.',
 'formula':'I_12,23 -> PV C23 + i*pi*sgn(u)*R*delta(z-(x-h)); I_12,31 -> PV C31 - i*pi*sgn(u)*R*delta(z-h)',
 'R':str(RR),'combined_delta_on_test_function':'i*pi*sgn(u)*R*(phi(x-h)-phi(h))',
 'new_cancellation':'Leading hard-slope delta terms cancel on a common test function equal at x-h and h. This is not a complete endpoint cancellation.',
 'fixed_point':{str(k):str(v) for k,v in sub.items()},'checks':results}
(OUT/'slope_distributions.json').write_text(json.dumps(summary,indent=2)+'\n')
print('PASS: generic-d C0; original-width hard-slope distributions; transported-regulator quadrature; independent logarithmic integration.')
