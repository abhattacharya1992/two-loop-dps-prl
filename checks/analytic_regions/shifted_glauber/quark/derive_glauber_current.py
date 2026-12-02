#!/usr/bin/env python3
"""Phase III: exact open-Clifford quark Glauber current and causal residues.

No repository or Phase I/II module is imported. The Clifford algebra is formal:
P.R=1, P^2=R^2=0, four independent transverse vectors, with symbolic dot products.
Thus these are arbitrary-variable identities, not fixed-point gamma checks.
All generated files stay beside this script in shifted_glauber/quark.
"""
from pathlib import Path
import json
import sympy as s

BASE=Path(__file__).resolve().parent
lam,x,bres,ares,cres=s.symbols('lambda x b_res a_res c_res')
xb=1-x
names=('P','R','K','L','E','U')
P,R,K,L,E,U=range(6)
k2,l2,kl,eK,eL,eU,uK,uL,e2,u2=s.symbols('K2 L2 KdotL EdotK EdotL EdotU UdotK UdotL E2 U2')
g={}
for i in range(6):
    for j in range(6):g[i,j]=s.Integer(0)
g[P,R]=g[R,P]=s.Integer(1)
for (i,j),v in { (K,K):-k2,(L,L):-l2,(K,L):-kl,
                 (E,K):-eK,(E,L):-eL,(E,U):-eU,
                 (U,K):-uK,(U,L):-uL,(E,E):-e2,(U,U):-u2}.items():
    g[i,j]=g[j,i]=v

normal_cache={}
def normal(word):
    """Sort a Clifford word using vi*vj=-vj*vi+2gij and vi^2=gii."""
    word=tuple(word)
    if word in normal_cache:return normal_cache[word]
    for pos in range(len(word)-1):
        i,j=word[pos:pos+2]
        if i==j:
            result={w:g[i,i]*v for w,v in normal(word[:pos]+word[pos+2:]).items()}
            result={w:v for w,v in result.items() if v!=0}
            normal_cache[word]=result
            return result
        if i>j:
            swapped=word[:pos]+(j,i)+word[pos+2:]
            result={w:-v for w,v in normal(swapped).items()}
            if g[i,j]!=0:
                for w,v in normal(word[:pos]+word[pos+2:]).items():
                    result[w]=result.get(w,0)+2*g[i,j]*v
            result={w:s.expand(v) for w,v in result.items() if v!=0}
            normal_cache[word]=result
            return result
    normal_cache[word]={word:s.Integer(1)}
    return normal_cache[word]

class C:
    def __init__(self,terms=None):self.t={w:s.expand(v) for w,v in (terms or {}).items() if v!=0}
    def __add__(self,other):
        if not isinstance(other,C):other=C({():other})
        result=dict(self.t)
        for w,v in other.t.items():result[w]=result.get(w,0)+v
        return C(result)
    __radd__=__add__
    def __neg__(self):return C({w:-v for w,v in self.t.items()})
    def __sub__(self,other):return self+-other
    def __rsub__(self,other):return -self+other
    def __mul__(self,other):
        if not isinstance(other,C):return C({w:v*other for w,v in self.t.items()})
        result={}
        for w,v in self.t.items():
            for ww,vv in other.t.items():
                for ordered,factor in normal(w+ww).items():
                    result[ordered]=result.get(ordered,0)+v*vv*factor
        return C(result)
    def __rmul__(self,other):return self*other
    def coeff(self,power):return C({w:s.expand(v).coeff(lam,power) for w,v in self.t.items()})
    def json(self):return {' '.join(names[i] for i in w) or '1':str(s.factor(v)) for w,v in self.t.items()}

v=[C({(i,):1}) for i in range(6)]
ps,rs,ks,ls,es,us=v
def dot(a,b):
    ab=a*b+b*a
    assert all(w==() or s.expand(c)==0 for w,c in ab.t.items())
    return s.expand(ab.t.get((),0)/2)

checks=[]
def zero(label,expression):
    if isinstance(expression,C):
        residual={w:s.factor(z) for w,z in expression.t.items() if s.expand(z)!=0}
        printed=expression.json() if residual else {}
    else:
        residual=s.factor(s.cancel(expression));printed=str(residual)
    ok=not bool(residual)
    checks.append({'label':label,'passed':ok,'residual':printed})
    if not ok:raise AssertionError((label,printed))

k=x*ps+lam*ks+lam**2*bres*rs
ell=lam*ls+lam**2*(ares*ps+cres*rs)
minus_kbar=k+ell-ps
def B(V):return ps*(x*es*V-xb*V*es)
def parent_vertex(pol):
    return dot(-2*ps+ell,pol)*es+dot(ps-2*ell,es)*pol+dot(pol,es)*(ps+ell)

currents={}
for label,pol in [('R',rs),('T',us),('P',ps)]:
    currents[label]={
      'q': k*pol*(k+ell)*es*minus_kbar,
      'qbar': k*es*(k-ps)*pol*minus_kbar,
      'parent': k*parent_vertex(pol)*minus_kbar,
    }
targets={'q':2*x*B(ks+ls),'qbar':-2*xb*B(ks),'parent':-2*B(ks+x*ls)}
for attachment,current in currents['R'].items():
    zero(attachment+' R zeroth coefficient',current.coeff(0))
    zero(attachment+' R shifted leading Clifford current',current.coeff(1)-targets[attachment])
for attachment,current in currents['T'].items():
    for power in (0,1):zero(attachment+f' transverse coefficient {power}',current.coeff(power))
for attachment,current in currents['P'].items():
    for power in (0,1,2):zero(attachment+f' P coefficient {power}',current.coeff(power))

# First transverse components are retained explicitly for endpoint power bounds.
ms=ks+ls
AT=dot(ls,us)*es-2*dot(ls,es)*us+dot(us,es)*ls
transverse_closed={
 'q':ps*(-xb*ks*us*ms*es+x*ks*us*es*ms+x*us*ms*es*ms
          +2*x*xb*(bres+cres)*us*es),
 'qbar':ps*(-xb*ks*es*ks*us-xb*ks*es*us*ms+x*es*ks*us*ms
             +2*x*xb*bres*es*us),
 'parent':ps*(-dot(us,es)*ks*ms-xb*ks*AT+x*AT*ms
               -2*x*xb*cres*dot(us,es)),
}
for attachment,formula in transverse_closed.items():
    zero(attachment+' first transverse current in compact Clifford form',
         currents['T'][attachment].coeff(2)-formula)

# Explicit parent transverse vertex term is essential for the x L shift.
naive_parent=-2*k*es*minus_kbar
parent_defect=naive_parent.coeff(1)-targets['parent']
zero('parent omission defect equals -4 x(1-x) (epsilon.L) Pslash',
     parent_defect-4*x*xb*eL*ps) # epsilon.L=-EdotL for Euclidean named inputs
assert parent_defect.t

# Finite-width causal residues. C is minus the emitted residual lightcone energy.
u,Cenergy,delta=s.symbols('u C delta', real=True)
M2=k2+2*kl+l2
H2=k2+2*x*kl+x*x*l2
Ef=k2/x+M2/xb
D1=x*u-k2+s.I*delta
D1p=x*(u-Cenergy)-M2+s.I*delta
D2=-xb*u-k2+s.I*delta
D2p=xb*(Cenergy-u)-M2+s.I*delta
DP=Cenergy-l2+s.I*delta
upper=Cenergy-M2/xb+s.I*delta/xb
lower=(k2-s.I*delta)/x
Ik=2*s.pi*s.I/(-xb)/(D1.subs(u,upper)*D1p.subs(u,upper))
Ib=-2*s.pi*s.I/x/(D2.subs(u,lower)*D2p.subs(u,lower))
Ip=2*s.pi*s.I/(-xb)/(D1.subs(u,upper)*DP)
energy_den=Cenergy-Ef+s.I*delta/(x*xb)
zero('shifted daughter energy gap',Ef-l2-H2/(x*xb))
zero('quark causal residue including finite delta',x*Ik-2*s.pi*s.I/((M2-s.I*delta)*energy_den))
zero('antiquark causal residue including finite delta',xb*Ib-2*s.pi*s.I/((k2-s.I*delta)*energy_den))
zero('parent causal residue including finite delta',Ip+2*s.pi*s.I/(x*xb*energy_den*DP))
parent_gap=H2-s.I*delta*(1-x*xb)
zero('finite-width spectral partial fraction',
     (1/DP-1/energy_den)/parent_gap+1/(x*xb*DP*energy_den))
zero('coalescence-safe unpartial-fractioned parent kernel',
     (energy_den-DP)*x*xb+parent_gap)

# Relative colour/phase algebra uses independent formal words, not a fixed Nc.
AB,BA=s.symbols('t_a_t_b t_b_t_a')
T1,T2,Tp=BA,-AB,BA-AB
f_parent=Tp/s.I  # f^{a h b} t^h=f^{b a h}t^h=[t^b,t^a]/i
zero('colour conservation in the open quark colour matrix',T1+T2-Tp)
zero('quark relative vertex/propagator phase',2*x*BA-2*x*T1)
zero('antiquark relative colour-flow phase',-2*xb*AB-2*xb*T2)
zero('parent relative QCD3/propagator phase',(-s.I*f_parent)*(-2)-2*Tp)

# Good-component and instantaneous-propagator identities in P.R=1 convention.
Pi=ps*rs*s.Rational(1,2)
zero('good-spinor projector is idempotent',Pi*Pi-Pi)
zero('instantaneous fermion adjacent to leading Glauber vertex vanishes',rs*rs)
pon=k-(dot(k,k)/(2*x))*rs
zero('on-shell momentum projection',dot(pon,pon))
zero('fermion numerator decomposition',k-pon-dot(k,k)/(2*x)*rs)

result={
 'scope':'Formal d-dimensional open Clifford numerator identities, relative colour/phase algebra, and original-propagator finite-width longitudinal residues. No transverse integration or complete region-forest theorem.',
 'checks':checks,'number_of_checks':len(checks),'all_passed':all(row['passed'] for row in checks),
 'leading_R_currents':{name:current.coeff(1).json() for name,current in currents['R'].items()},
 'first_transverse_current_coefficients':{name:current.coeff(2).json() for name,current in currents['T'].items()},
 'negative_control_missing_parent_transverse_term':parent_defect.json(),
 'scalar_definitions':{'M2':str(M2),'H2':str(H2),'E':str(Ef),'parent_gap_finite_delta':str(parent_gap)},
 'finite_width_residues':{'x_Ik':str(s.factor(x*Ik)),'xb_Iqbar':str(s.factor(xb*Ib)),'Ip':str(s.factor(Ip))},
}
(BASE/'glauber_current_results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:result[k] for k in ['scope','number_of_checks','all_passed']},indent=2))
