#!/usr/bin/env python3
"""Actual remaining H31 term after the finite-width inverse-port cancellation.

Fresh standalone algebra and integrals.  No result file or project module is
read.  The leading outer k denominator is used here; retained finite-lambda
k-slope formulas are a separate ordered subintegral.
"""
from pathlib import Path
import json,time
import sympy as s
import mpmath as m
ROOT=Path(__file__).resolve().parents[1]
(ROOT/'results').mkdir(parents=True,exist_ok=True)
m.mp.dps=65
out={};start=time.time()
def check(name,a,b,tol='1e-36'):
    error=abs(a-b)/max(1,abs(a),abs(b))
    assert error<m.mpf(tol),(name,a,b,error)
    out[name]={'closed':m.nstr(a,55),'independent':m.nstr(b,55),
               'relative_error':m.nstr(error,12),'tolerance':tol}
    print(name,'PASS',m.nstr(error,8),flush=True)

h,y,v,g,t=s.symbols('h y v g t',positive=True)
n0=g*v*(v+1-y)*(v+2-y)
n31=2*h*v*n0
assert s.factor(n31/(2*h*(y-v))-v/y*(n0+n31/(2*h*(y-v))))==0
b=1-y
np=(b+y*t)*(1+b+y*t)
regular_p=s.cancel((np-2)/(1-t))
assert s.simplify(s.integrate(regular_p,(t,0,1))-(-3*y+y*y/2))==0
negative=-b*b*(1-t)*(1+b-b*t)/(y+b*t)
# Differentiate an elementary primitive to avoid symbolic branch guessing.
primitive=s.integrate(negative,t)
assert s.factor(s.diff(primitive,t)-negative)==0
negative_exact=s.simplify(primitive.subs(t,1)-primitive.subs(t,0))
assert s.simplify(negative_exact-(s.Rational(5,2)-3*y+y*y/2+2*s.log(y)))==0
out['symbolic']={'hard31_to_proper_ratio':'v/y',
 'positive_regular':str(-3*y+y*y/2),
 'negative_regular':str(s.Rational(5,2)-3*y+y*y/2+2*s.log(y)),
 'full_regular':str(s.Rational(5,2)-6*y+y*y+2*s.log(y)),
 'log_B_coefficient':0,'independent_h_y':True}
print('actual H31/proper ratio and two exact regular integrals PASS',flush=True)

def data(A,B,E,h,y,lam):
    b=1-y
    cp=h/lam**2-A/(2*h)
    cm=h/lam**2+A/(2*(1-h))
    pp=(B,E-B-2*y*cp,2*y*cp)
    pm=(B,E-B+2*b*cm,-2*b*cm)
    def roots(p):
        d=m.sqrt(p[1]**2-4*p[0]*p[2])
        return ((-p[1]+d)/(2*p[0]),(-p[1]-d)/(2*p[0]))
    return b,pp,pm,roots(pp),roots(pm)
def poly(p,t):return p[0]+p[1]*t+p[2]*t*t
def grid(roots):
    pts={m.mpf(z) for z in ('0','.001','.01','.05','.2','.5','.8','.95','.99','.999','1')}
    for x in roots:
        if not x:continue
        r=1/x
        if 0<m.re(r)<1:
            for k in (-5,-1,0,1,5):
                z=m.re(r)+k*abs(m.im(r))
                if 0<z<1:pts.add(z)
    return sorted(pts)
def endpoint(eta,A,B,E,h,y,lam):
    b,pp,pm,xp,xm=data(A,B,E,h,y,lam)
    gp1=2*(1j*E)**(-eta)
    def positive(t):
        n=(b+y*t)*(1+b+y*t)
        return t**eta*(1-t)**(eta-1)*(n*(1j*poly(pp,t))**(-eta)-gp1)
    jp=(2*y)**eta*(gp1*m.beta(eta+1,eta)+m.quad(positive,grid(xp)))
    def negative(t):
        return t**eta*(1-t)**(eta+1)*(1+b-b*t)/(y+b*t)*(1j*poly(pm,t))**(-eta)
    jm=-b*b*(2*b)**eta*m.quad(negative,grid(xm))
    return jp,jm
def series(a,bs,c,zs,nmax=240):
    assert max(abs(z) for z in zs)<m.mpf('.75')
    co=[m.mpc(1)]+[m.mpc(0)]*nmax
    for bv,z in zip(bs,zs):
        term=[m.mpc(1)]
        for n in range(1,nmax+1):term.append(term[-1]*(bv+n-1)*z/n)
        co=[sum((co[k]*term[n-k] for k in range(n+1)),m.mpc(0)) for n in range(nmax+1)]
    ans=m.mpc(0);ratio=m.mpc(1);tail=[]
    for n in range(nmax+1):
        if n:ratio*=(a+n-1)/(c+n-1)
        term=ratio*co[n];ans+=term;tail.append(abs(term))
    assert max(tail[-5:])<m.mpf('1e-48')
    return ans
def special(eta,A,B,E,h,y,lam):
    b,pp,pm,xp,xm=data(A,B,E,h,y,lam)
    pc=(b*(1+b),y*(3-2*y),y*y);mc=(1+b,-b)
    jp=(2*y/(1j*B))**eta*sum(pc[n]*m.beta(eta+n+1,eta)*
        series(eta+n+1,[eta,eta],2*eta+n+1,xp) for n in range(3))
    jm=-b*b/y*(2*b/(1j*B))**eta*sum(mc[n]*m.beta(eta+n+1,eta+2)*
        series(eta+n+1,[eta,eta,1],2*eta+n+3,[*xm,-b/y]) for n in range(2))
    return jp,jm

# The independent multiple series converges absolutely at these generic data.
As=m.mpc('.05','-.01');Bs=m.mpc(2,'-.01');Es=m.mpc('1.9','-.01')
hs=m.mpf('.4');ys=m.mpf('.8');ls=m.mpf(1);etas=m.mpf('.73')
sp=special(etas,As,Bs,Es,hs,ys,ls)
ep=endpoint(etas,As,Bs,Es,hs,ys,ls)
check('weighted_Appell_F1',sp[0],ep[0],'1e-38')
check('weighted_Lauricella_FD3',sp[1],ep[1],'1e-38')

# Causal generic component from the original physical-plus-evanescent momenta.
h=m.mpf(3)/5;y=m.mpf(2)/5;lam=m.mpf(3)/10;nu=m.mpf(7)/5
A=m.mpf(962938729)/3607203600-m.j/19
B=m.mpf(13731)/207025-m.j/19
E=m.mpf(888625)/20142144-1j*m.mpf(1)/19
eta=m.mpf(37)/100
jp,jm=endpoint(eta,A,B,E,h,y,lam)
b,pp,pm,xp,xm=data(A,B,E,h,y,lam)
def directp(t):
    v=y*t;aa=h/lam**2-A/(2*h)-B/(2*v)+E/(2*(v-y))
    return (b+y*t)*(1+b+y*t)/(1-t)*(-1j*aa)**(-eta)
def directm(t):
    v=-b*t;aa=h/lam**2+A/(2*(1-h))-B/(2*v)+E/(2*(v+b))
    return -b*b*(1-t)*(1+b-b*t)/(y+b*t)*(1j*aa)**(-eta)
check('weighted_positive_original_poles',jp,m.quad(directp,grid(xp)),'1e-23')
check('weighted_negative_original_poles',jm,m.quad(directm,grid(xm)),'1e-35')
tiny=m.mpf('1e-10')
p1,m1=endpoint(tiny,A,B,E,h,y,lam)
p2,m2=endpoint(-tiny,A,B,E,h,y,lam)
fp=-3*y+y*y/2-2*m.log(1j*E/(2*y))
fm=m.mpf(5)/2-3*y+y*y/2+2*m.log(y)
check('H31_positive_eta_residue',tiny*(p1-p2)/2,2,'1e-17')
check('H31_negative_no_eta_residue',tiny*(m1-m2)/2,0,'1e-17')
check('H31_positive_eta_finite',(p1+p2)/2,fp,'1e-17')
check('H31_negative_eta_finite',(m1+m2)/2,fm,'1e-17')
pref=-1j*(-1)*h*(1+h)/(64*m.pi*A*E)
full=pref*(nu/lam**2)**eta/m.cos(m.pi*eta/2)*(jp+jm)
out['finite_eta']={'h':str(h),'y':str(y),'lambda':str(lam),'eta':str(eta),
 'J31_plus':m.nstr(jp,55),'J31_minus':m.nstr(jm,55),'four_longitudinal':m.nstr(full,55)}
out['laurent']={'prefactor':'-i(e.f)h(1+h)/(64pi A_delta E_delta)',
 'residue':2,'finite':'2log(nu/lambda^2)-2log(iE_delta/(2y))+5/2-6y+y^2+2log(y)',
 'log_B_coefficient':0,
 'scope':'Specified leading outer H31 region only; Q(v)M6 and original slope/endpoint overlaps remain.'}
out['status']='PASS';out['elapsed_seconds']=time.time()-start
(ROOT/'results/weighted_h31.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS weighted H31 exact finite-eta and Laurent check',flush=True)
