from pathlib import Path
import sys
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'regenerated/source'))
import exact_scalar as a
Q=a.add(a.k1,a.k2)
source=a.V(a.P,a.scale(-1,Q),a.scale(-1,a.k3),'a','t','k')
pol=[(1,(),(('a',a.e),('A',a.f)))]
Bparts={'T':a.T(Q,a.m,'t','b'),'g':[(1,(('t','b'),),())],'QQ':[(1,(),(('t',Q),('b',Q)))]}
la,xi,om=s.symbols('lambda xi omega',real=True)
subs={a.x:a.xh+la**2*xi,a.v:la**2*om,a.K2:la**2*a.K2,a.Q2:la**2*a.Q2,a.KQ:la**2*a.KQ,a.eK:la*a.eK,a.eQ:la*a.eQ,a.fK:la*a.fK,a.fQ:la*a.fQ}
res={}
for key,B in Bparts.items():
 N=s.expand(a.sew(source,B,a.hard2,a.opposite,pol))
 Nlp=s.Poly(s.expand(N.subs(subs,simultaneous=True)),la)
 deg=min(i[0] for i in Nlp.monoms())
 coeff=s.factor(Nlp.nth(deg))
 print(key,'degree',deg,'coef=',coeff,flush=True)
 res[key]=(N,deg,coeff)
# Q source identity after hard 2 transversality, open Q opposite.
Qsource=[(a.dot(a.k3,a.k3),(),(('k',a.e),('b',Q)))]
identity=s.expand(res['QQ'][0]-a.sew(Qsource,a.hard2,a.opposite,[(1,(),(('A',a.f),))]))
assert identity==0
(ROOT/'support/outer_bubble_output.txt').write_text('\n'.join(key+' DEG='+str(deg)+'\n'+str(coeff) for key,(N,deg,coeff) in res.items())+'\n')
KW,eW,fW=s.symbols('KW eW fW')
form=s.factor(res['T'][2].subs({a.KQ:a.K2+KW,a.eQ:a.eK+eW,a.fQ:a.fK+fW}))
print('T_KW=',s.collect(s.expand(form),[a.ef*KW,a.eK*fW,eW*a.fK]))
hh=a.xh; yy=a.y; DD=a.d-2
AA=1-hh-yy+2*hh*yy
BB=DD*hh*(1-hh)*yy*(1-yy)-hh*(1-hh)-yy*(1-yy)
CC=hh+yy-2*hh*yy
GG=(2-hh)*(1-hh)*(2-yy)*(1-yy)
assert s.expand(form-4*(-AA*a.ef*KW+BB*a.eK*fW+CC*eW*a.fK))==0
assert s.factor(res['g'][2]-a.ef*GG)==0
assert s.expand(BB+CC-((hh-yy)**2+DD*hh*(1-hh)*yy*(1-yy)))==0
assert s.expand(res['QQ'][2]-a.ef*hh*(hh-1)*(yy-2)*(yy-1)*(-a.K2-2*(1-hh)*om))==0
print('PASS: leading open tensor, inverse-propagator contraction, and fraction polynomials')
