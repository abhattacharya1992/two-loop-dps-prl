#!/usr/bin/env python3
"""Generic formal-d source-quark v infinity coefficients and finite complements.

u=-v+w is imposed before extracting the numerator power.  The repeated Q
residue is differentiated as one original D_Q squared denominator.
"""
import sympy as s,json,time
import formal_lp as f
from functools import lru_cache
from pathlib import Path
OUT=Path(__file__).resolve().parent
w=s.Symbol('w')

def setup():
    f.routed.update({
      'Q':[(0,f.x-f.sg,'P'),(0,1,'K'),(1,s.Rational(1,2),'R')],
      'r':[(0,1-f.x+f.sg,'P'),(0,-1,'K'),(1,-s.Rational(1,2),'R')],
      'm':[(0,f.sg,'P'),(0,1,'q'),(0,-1,'K'),(0,f.y,'R'),(1,-s.Rational(1,2),'R')],
      'r2':[(0,-f.sg,'P'),(0,-1,'q'),(0,1,'K'),(0,1-f.y,'R'),(1,s.Rational(1,2),'R')],
    })
def main():
    setup();start=time.time()
    # Contract the original eight-gamma traces with complete routed vectors;
    # this avoids an unnecessary expansion into thousands of basis words.
    vectors={name:tuple((coef*w**power,base) for power,coef,base in vals) for name,vals in f.routed.items() if name in ['Q','r','m','r2']}
    @lru_cache(None)
    def vdot(a,b):
        va=vectors.get(a,((s.S.One,a),));vb=vectors.get(b,((s.S.One,b),))
        return s.expand(sum(c1*c2*f.dot(v1,v2) for c1,v1 in va for c2,v2 in vb))
    @lru_cache(None)
    def tr(word):
        if not word:return s.Integer(4)
        return s.expand(sum((-1)**(j-1)*vdot(word[0],word[j])*tr(word[1:j]+word[j+1:]) for j in range(1,len(word))))
    n2poly=s.Poly(s.expand((f.d-2)*f.dot('R','A')*tr(('Q','e','r','B','r2','f','m','R'))/2),w)
    n2=[s.collect(n2poly.nth(k),f.d) for k in range(5)]
    print('n2 generated',time.time()-start,flush=True)
    # Cyclic Q R Q = 2(x-Sigma)Q - Q² R reduces the ten-gamma word
    # before expansion, and retains Q²=(x-Sigma)w+K² at finite width.
    vqa=tr(('Q','e','r','B','r2','f','m','A'))
    vra=tr(('R','e','r','B','r2','f','m','A'))
    n1poly=s.Poly(s.expand(-(f.d-2)*(2*(f.x-f.sg)*vqa-((f.x-f.sg)*w+f.dot('K','K'))*vra)/2),w)
    n1=[s.collect(n1poly.nth(k),f.d) for k in range(5)]
    print('n1 generated',time.time()-start,flush=True)
    data={'n2_coefficients_w':{str(k):str(v) for k,v in enumerate(n2)},'n1_coefficients_w':{str(k):str(v) for k,v in enumerate(n1)},'degree_n2':max(k for k,v in enumerate(n2) if v!=0),'degree_n1':max(k for k,v in enumerate(n1) if v!=0),
       'formal_reduction_n2':'(d-2)/2 (R.A) tr[Q e r B r2 f m R]',
       'formal_reduction_n1':'-(d-2)/2 tr[R Q e r B r2 f m A Q]',
       'u_upper_residue_support':'x-1<Sigma<0: r only; 0<Sigma<x: minus Q residue; outside: zero. Boundary surfaces excluded until full finite-pole/infinity combination.',
       'A_v_qh_negative_sigma':'-i n2(wr)/(alpha chi z (-beta) Dm(wr) Dr2(wr) DQ(wr))',
       'A_v_qh_positive_sigma':'+i n2(wQ)/(alpha chi z xn Dr(wQ) Dm(wQ) Dr2(wQ))',
       'A_v_qQ_negative_sigma':'-i n1(wr)/(alpha z (-beta) Dm(wr) Dr2(wr) DQ(wr)^2)',
       'A_v_qQ_positive_sigma':'+i/(alpha z xn^2) d/dw[n1(w)/(Dr(w) Dm(w) Dr2(w))] at wQ',
       'widths':'Every D has original +i delta; wr=-(B-i delta)/beta, wQ=(B-i delta)/xn. No replacement widths.',
       'finite_complement':'For the exact post-u rational R(v), subtract A_v/(v-c) with one fixed c=2z+i Lambda (Lambda>0). Integrate subtracted function, falling as v^-2, by exact finite-width J_eta divided differences. Add A_v J_eta(i Lambda)*(2nu)^eta/(2pi). This is an identity, not an independent endpoint prescription; Lambda cancels.'}
    (OUT/'v_boundary_formal_results.json').write_text(json.dumps(data,indent=2))
    print('degrees',data['degree_n2'],data['degree_n1'],flush=True)
if __name__=='__main__':main()
