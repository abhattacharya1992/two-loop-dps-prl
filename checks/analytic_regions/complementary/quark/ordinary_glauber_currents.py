#!/usr/bin/env python3
"""Direct tree quark/gluon Glauber-current matching from routed spinors.

No Born division: this checks the Clifford elements against generic one- and
three-gamma probes and then sews the actual ordered vector currents.
"""
import formal_lp as f
import sympy as s,json
from pathlib import Path
OUT=Path(__file__).resolve().parent
def trace_lin(terms,probe):return s.expand(sum(c*f.trace(word+probe) for c,word in terms))
def JP(k):return [(1-f.x,(k,'e','P')),(-f.x,('P','e',k))]
def JR():return [(1-f.y,('R','f','q')),(-(1-f.y),('R','f','K')),(-f.y,('q','f','R')),(f.y,('K','f','R'))]
def main():
    results={}
    for probe in [('A',),('A','B','w')]:
        k=trace_lin(JP('K'),probe);l=trace_lin(JP('L'),probe);r=trace_lin(JR(),probe)
        actualq=f.word_coeffs(('p','R','Q','e','r')+probe,1)[1]
        actualbar=f.word_coeffs(('p','e','bar','R','r')+probe,1)[1]
        actualright=f.word_coeffs(('r2','f','m','P','h')+probe,1)[1]
        actualg=2*f.word_coeffs(('p','e','r')+probe,1)[1]+2*f.dot('L','e')*f.word_coeffs(('p','R','r')+probe,0)[0]
        tests={'q':actualq-2*f.x*k,'bar':actualbar-2*(1-f.x)*(k-l),'right':actualright-2*f.y*r,'parent':actualg-2*(f.x*k+(1-f.x)*(k-l))}
        for name,res in tests.items():
            res=s.factor(res);assert res==0,(name,probe,res)
            results[name+'_'+'_'.join(probe)]=str(res)
    (OUT/'ordinary_glauber_currents_results.json').write_text(json.dumps(results,indent=2))
    print('All projected tree Glauber Clifford identities checked exactly; no d specialization.')
if __name__=='__main__':main()
