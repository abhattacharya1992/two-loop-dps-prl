#!/usr/bin/env python3
"""Fresh finite-width ordered B2 commutator; widths of partial sums add.
C12−C21 over 2 gives K with A=a+iσ1, B=b+iσ2, X=A+B.
K=R^mu gperp^(lambda nu)/A−gperp^(lambda mu)R^nu/B
  +R^mu R^nu[p_perp^lambda/(B X)−ell_perp^lambda/(A X)].
"""
import derive_endpoint_fast as eng
from derive_endpoint_fast import *
eng.DEPTH=2
sig1,sig2,sigm=s.symbols('sig1 sig2 sigm',positive=True)

def Gperp(a,b):return [(1,((a,b),),()),(-1,(),((a,P),(b,R))),(-1,(),((a,R),(b,P)))]
A=x-z+s.I*lam**2*sig1;B=z+s.I*lam**2*sig2;X=x+s.I*lam**2*(sig1+sig2);Y=y-v+s.I*lam**2*sigm
# Width lambda scaling is written explicitly, so scale only momenta thereafter.
Kparts=[]
Kparts.append(([(c,gs,vs+(('i',R),)) for c,gs,vs in Gperp('wB','j')],A,'K1'))
Kparts.append(([(-c,gs,vs+(('j',R),)) for c,gs,vs in Gperp('wB','i')],B,'K2'))
Kparts.append(([(1,(),(('i',R),('j',R),('wB',sub(K,L))))],B*X,'K3'))
Kparts.append(([(-1,(),(('i',R),('j',R),('wB',L)))],A*X,'K4'))
Pparts=[(Gperp('tB','b'),s.Integer(1),'P0'),([(-1,(),(('tB',sub(Q,K)),('b',P)))],Y,'P1')]
C=epstensor(scale(x,P),scale(y-v,R),'wB','tB','eW')

if __name__=='__main__':
    tic=time.time();records=[]
    for si,(st,sd) in enumerate(source):
      for kt,kd,kn in Kparts:
       for pt,pd,pn in Pparts:
        ht=tprod(tprod(lift(kt),C),lift(pt))
        coeffs=fastcoeffs(st,ht,weights[si]);dr=den_coeffs(kd*pd)
        rec={'source':si,'part':kn+pn,'N':coeffs,'source_den':den_coeffs(sd),'wilson_den':dr}
        records.append(rec)
        print(si,kn,pn,'N',[(j,s.count_ops(c)) for j,c in coeffs.items() if c!=0],'elapsed',round(time.time()-tic,2),flush=True)
      with open(OUT/'wilson_endpoint_fresh.pkl','wb') as fh:pickle.dump(records,fh)
      with open(OUT/'wilson_endpoint_fresh.txt','w') as fh:
       for rr in records:
        fh.write(f"SOURCE {rr['source']} PART {rr['part']}\nsource_den={rr['source_den']}\nwilson_den={rr['wilson_den']}\n")
        for i,c in rr['N'].items():fh.write(f"N_lam^{i}={c}\n")
        fh.write('\n')
    print('DONE',flush=True)
