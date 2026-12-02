#!/usr/bin/env python3
"""Phase III only: exact first-transverse residues and their longitudinal tail.

The import is the newly derived open-Clifford calculation in this directory.
No Phase I/II, repository, matching, or numerical-fit module is consulted.
All identities are checked after clearing scalar denominators; a trial with
fully expanded rational Clifford coefficients was abandoned as unnecessary.
"""
from pathlib import Path
import json
import derive_glauber_current as d

s=d.s
ps,ks,ms,es,us=d.ps,d.ks,d.ms,d.es,d.us
x,xb=d.x,d.xb
checks=[]

def check(label, expr):
    if isinstance(expr,d.C):
        reduced={w:s.factor(s.cancel(v)) for w,v in expr.t.items()}
        remainder={" ".join(d.names[i] for i in w):str(v)
                   for w,v in reduced.items() if v!=0}
    else:
        remainder=str(s.factor(s.cancel(expr)))
        if remainder=="0": remainder={}
    checks.append({"label":label,"passed":not bool(remainder),"residual":remainder})
    if remainder: raise AssertionError((label,remainder))

def substitute_coefficients(expr, values):
    return d.C({w:s.expand(v.subs(values)) for w,v in expr.t.items()})

# These are the coefficients of the physical, lambda-rescaled numerators.
Aq=ps*(-xb*ks*us*ms*es+x*ks*us*es*ms+x*us*ms*es*ms
       -x*(d.M2-s.I*d.delta)*us*es)
Ab=ps*(-xb*ks*es*ks*us-xb*ks*es*us*ms+x*es*ks*us*ms
       +xb*(d.k2-s.I*d.delta)*es*us)
Q0=ps*(-d.dot(es,us)*ks*ms-xb*ks*d.AT+x*d.AT*ms)
Qp=Q0+x*xb*d.Cenergy*d.dot(es,us)*ps

check("quark transverse numerator at original upper pole",
      substitute_coefficients(d.transverse_closed['q'],
         {d.bres:-d.cres-(d.M2-s.I*d.delta)/(2*xb)})-Aq)
check("antiquark transverse numerator at original lower pole",
      substitute_coefficients(d.transverse_closed['qbar'],
         {d.bres:(d.k2-s.I*d.delta)/(2*x)})-Ab)
check("parent transverse numerator after energy-variable conversion",
      substitute_coefficients(d.transverse_closed['parent'],
         {d.cres:-d.Cenergy/2})-Qp)

# Exact pole-preserving subtraction of the parent 1/C tail.
C,E,F,wq,wg=s.symbols('C E F width_q width_g')
Delta=C-E+s.I*wq
Dp=C-F+s.I*wg
check("parent longitudinal-tail subtraction",
      C/(Delta*Dp)-1/Dp-(E-s.I*wq)/(Delta*Dp))
check("common-pole subtraction for the daughter tail",
      1/Delta-1/Dp-(E-F-s.I*(wq-wg))/(Delta*Dp))

# A fully physical transverse specialization proves that the full current's
# 1/C coefficient does not vanish by its colour conservation identity alone.
# L=0, u=e, e^2=-1, e.K=0, K^2_E>0, delta=0.
Aq_test=ps*(-xb*ks*es*ks*es+x*ks*es*es*ks+x*es*ks*es*ks
            -x*d.k2*es*es)
Ab_test=ps*(-xb*ks*es*ks*es-xb*ks*es*es*ks+x*es*ks*es*ks
            +xb*d.k2*es*es)
check("nonzero-tail specialization quark numerator",
      substitute_coefficients(Aq_test,{d.eK:0,d.e2:1})-d.k2*ps)
check("nonzero-tail specialization antiquark numerator",
      substitute_coefficients(Ab_test,{d.eK:0,d.e2:1})+d.k2*ps)
tq,tb=s.symbols('Tq Tqbar')
check("full transverse tail at that specialization",
      xb*tq+x*tb-x*xb*(tq+tb)-(xb**2*tq+x**2*tb))

result={
 "scope":"First transverse-current residues, exact asymptotic pole subtraction, and a nonzero full-current tail. This is not a complete collinear/soft region-forest subtraction.",
 "number_of_checks":len(checks),"all_passed":all(row['passed'] for row in checks),
 "checks":checks,
 "transverse_numerators_at_residue":{
    "quark":Aq.json(),"antiquark":Ab.json(),"parent":Qp.json()},
 "normalization":"Strip 2*g*(2*pi*i), as in the leading spectral current.",
 "parent_residue":"Tp * Pslash [Q0 + x(1-x) C (e.u)] / [2x(1-x) Delta(C) Dp(C)]",
 "parent_overlap":"Tp * (e.u) * Pslash / [2 Dp(C)]",
 "specialized_full_tail":"Pslash*[Tq*(1-x)/x + Tqbar*x/(1-x)]/2 at L=0, u=e, e^2=-1, e.K=0, delta=0",
 "limitation":"A 1/C longitudinal tail gives logarithmic, not power, enhancement with a fixed physical cutoff. The TT contribution still has its generic lambda^2 suppression on compact transverse domains; uniform transverse endpoints and matching the subtraction to other regions are separate requirements."
}
Path(__file__).with_name('transverse_overlap_results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:result[k] for k in ['scope','number_of_checks','all_passed']},indent=2),flush=True)
