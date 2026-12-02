#!/usr/bin/env python3
"""Exact ordered H31 contact moments with the retained k chi slope.

The eta=0 kernel is inserted before v integration. This is a specified ordered
subintegral, not an exchange of the original eta/v/lambda limits.
"""
from pathlib import Path
import json,time
import sympy as s
import mpmath as m
ROOT=Path(__file__).resolve().parents[1];(ROOT/'results').mkdir(parents=True,exist_ok=True)
m.mp.dps=70
out={};start=time.time()
v,b,y,k2,k1,k0=s.symbols('v b y k2 k1 k0')
np=v*(v+b)*(v+b+1);nm=v*(v+b)**2*(v+b+1)
kp=k2*v*v+k1*v+k0;qm=(v-y)*kp
qp,rp=s.div(np,kp,v);qn,rn=s.div(nm,qm,v)
assert s.expand(qp-(v/k2+(2*b+1)/k2-k1/k2**2))==0
assert s.expand(qn-(v/k2+(3*b+1)/k2-(k1-y*k2)/k2**2))==0
out['exact_quotients']={'positive':str(qp),'negative':str(qn)}
def roots(a,b,c):
    d=m.sqrt(b*b-4*a*c)
    return ((-b+d)/(2*a),(-b-d)/(2*a))
def check(name,a,b):
    err=abs(a-b)/max(1,abs(a),abs(b))
    assert err<m.mpf('1e-55'),(name,a,b,err)
    out[name]={'closed':m.nstr(a,60),'quadrature':m.nstr(b,60),'relative_error':m.nstr(err,10)}
    print(name,'PASS',m.nstr(err,7),flush=True)
for case,(hs,ys,ls,cs,es,ds) in enumerate([
 ('.6','.4','.3','.174936868686868686868686868687','.0441181075490000','.052631578947368421052631578947'),
 ('.37','.71','.43','.8','1.3','.19')]):
    h,y,lam,C,E,delta=map(m.mpf,(hs,ys,ls,cs,es,ds))
    C-=1j*delta;E-=1j*delta;b=1-y;k2=-2*(1-h)
    k1p=2*(1-h)*y+lam**2*(E-C);k0p=lam**2*C*y
    k1m=-2*(1-h)*b+lam**2*(E-C);k0m=-lam**2*C*b
    kp=lambda v:k2*v*v+k1p*v+k0p
    km=lambda v:k2*v*v+k1m*v+k0m
    np=lambda v:v*(v+b)*(v+b+1)
    nm=lambda v:v*(v+b)**2*(v+b+1)
    rp=roots(k2,k1p,k0p);rm=roots(k2,k1m,k0m)
    lp=lambda r:m.log(y-r)-m.log(-r)
    lm=lambda r:m.log(-r)-m.log(-b-r)
    ip=y*y/(2*k2)+y*((2*b+1)/k2-k1p/k2**2)
    ip+=sum(np(r)/(2*k2*r+k1p)*lp(r) for r in rp)
    im=-b*b/(2*k2)+b*((3*b+1)/k2-(k1m-y*k2)/k2**2)
    im+=nm(y)/km(y)*m.log(y)
    im+=sum(nm(r)/((r-y)*(2*k2*r+k1m))*lm(r) for r in rm)
    check('positive_contact_'+str(case),ip,m.quad(lambda v:np(v)/kp(v),[0,y/4,y/2,3*y/4,y]))
    check('negative_contact_'+str(case),im,m.quad(lambda v:nm(v)/((v-y)*km(v)),[-b,-3*b/4,-b/2,-b/4,0]))
out['scope']='Ordered eta0 H31 M_withoutH with partial original k restoration; Q M6 moments are separate.'
out['normalization']='i g/(32pi A E) * (negative_moment-positive_moment)'
out['status']='PASS';out['elapsed_seconds']=time.time()-start
(ROOT/'results/ordered_contact_moments.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS exact two-root/three-root ordered H31 contact moments',flush=True)
