#!/usr/bin/env python3
"""Necessary positive Schwinger faces of the two actually calculated LP charts.

This checks limiting Landau stationarity M X=j. It is not an enumeration of
the full global endpoint forest, and retains no fitted amplitude information.
"""
import sympy as s,json
from pathlib import Path
OUT=Path(__file__).resolve().parent.parent/'results'
OUT.mkdir(parents=True,exist_ok=True)
sp,sr,sl,sm,sr2,sh,sQ,sbar,sS=s.symbols('sp sr sl sm sr2 sh sQ sbar sS',nonnegative=True)
x,y=s.symbols('x y',positive=True)
A0=sp+sbar;B0=sr+sQ;C0=sl+sS;m=sm+sr2
a=A0+B0+sh+m;c1=A0+sh
M=s.Matrix([[a,-c1],[-c1,c1+C0]])
jP=s.Matrix([sr+sbar+(sh+m)*x,sS-sbar-sh*x])
jR=s.Matrix([(sh+m)*y-sr2,-sh*y])

def main():
    gP=s.simplify(M*s.Matrix([x,0])-jP);gR=-jR
    pP=s.simplify(M*s.Matrix([x,x])-jP);pR=-jR
    expectedG=s.Matrix([x*(sp+sQ)-(1-x)*(sr+sbar),-x*sp+(1-x)*sbar-sS])
    expectedP=s.Matrix([x*sQ-(1-x)*sr-sbar-x*sh,x*sl-(1-x)*sS+sbar+x*sh])
    assert s.simplify(gP-expectedG)==s.zeros(2,1)
    assert s.simplify(pP-expectedP)==s.zeros(2,1)
    common={sh:0,sm:(1-y)*sr2/y}
    G={
      'qh':{sp:0,sbar:0,sS:0,sQ:(1-x)*sr/x},
      'barh':{sr:0,sQ:0,sS:0,sp:(1-x)*sbar/x},
      'gh':{sp:0,sr:0,sbar:0,sQ:0,sS:0},
      'qQ':{sp:0,sbar:0,sS:0,sQ:(1-x)*sr/x},
      'barQ':{sS:0,sp:(1-x)*sbar/x,sQ:(1-x)*sr/x},
      'gQ':{sp:0,sbar:0,sS:0,sQ:(1-x)*sr/x},
    }
    soft={
      'qh':{sl:0,sbar:0,sS:0,sQ:(1-x)*sr/x},
      'barh':{sl:0,sbar:0,sS:0,sQ:0,sr:0},
      'gh':{sbar:0,sQ:0,sr:0,sl:(1-x)*sS/x},
      'qQ':{sl:0,sbar:0,sS:0,sQ:(1-x)*sr/x},
      'barQ':{sl:0,sbar:0,sS:0,sQ:(1-x)*sr/x},
      'gQ':{sbar:0,sl:(1-x)*sS/x,sQ:(1-x)*sr/x},
    }
    results={}
    for label,faces,pcoeff,rcoeff in [('G',G,gP,gR),('soft_p',soft,pP,pR)]:
        results[label]={'P_coefficients':[str(s.expand(v)) for v in pcoeff],'R_coefficients':[str(s.expand(v)) for v in rcoeff],'faces':{}}
        for name,subs in faces.items():
            full=dict(common);full.update(subs)
            residual=[s.factor(v.subs(full,simultaneous=True)) for v in list(pcoeff)+list(rcoeff)]
            assert residual==[0,0,0,0],(label,name,residual)
            results[label]['faces'][name]={'substitutions':{str(k):str(v) for k,v in full.items()},'residual':[str(v) for v in residual]}
    (OUT/'quark_parameter_faces.json').write_text(json.dumps(results,indent=2))
    print('All twelve graph/region parameter-face constraints satisfy exact stationarity.')
    print('Positivity conclusions assume 0<x,y<1. They are necessary faces of these charts, not the full forest.')
if __name__=='__main__':main()
