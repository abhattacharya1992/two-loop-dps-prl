#!/usr/bin/env python3
"""Actual open hard-Ward descendant numerators and finite-width multisets."""
import formal_lp as f
import sympy as s,json,time
from pathlib import Path
OUT=Path(__file__).resolve().parent

def multiply(a,b,n=2):
    return [s.factor(sum(a[i]*b[k-i] for i in range(k+1))) for k in range(n+1)]

def contacts(source,kind,n=2):
    left=() if kind=='p' else ('p',)
    tail=('r','B','r2','f')+(('h','A') if kind=='m' else ('m','A'))+(('Q',) if kind=='p' else ())
    if source=='q':return f.word_coeffs(left+('w','Q','e')+tail,n)
    if source=='bar':return [-v for v in f.word_coeffs(left+('e','bar','w')+tail,n)]
    a=f.word_coeffs(left+('minusPell',)+tail,n)
    b=f.word_coeffs(left+('w',)+tail,n)
    c=f.word_coeffs(left+('e',)+tail,n)
    b=multiply([0,2*f.dot('L','e'),0],b,n)
    c=multiply([2*f.dot('P','w'),-f.dot('L','w'),-f.Z*f.dot('P','w')-f.T*f.dot('R','w')],c,n)
    return [s.factor(f.dot('e','w')*a[k]+b[k]+c[k]) for k in range(n+1)]

def multisets(source):
    rho={'q':'Q','bar':'bar','g':'S'}[source]
    B=['p','r','ell','m','r2',rho]
    return [
      {'sign':-1,'numerator':'Cp','explicit_width':0,'denominators':['r','ell','m','r2',rho,'Q']},
      {'sign':1,'numerator':'Cm','explicit_width':0,'denominators':['p','r','ell','r2',rho,'h']},
      {'sign':1,'numerator':'Cp','explicit_width':1,'denominators':B+['Q']},
      {'sign':-1,'numerator':'Cm','explicit_width':1,'denominators':B+['h']},
      {'sign':1,'numerator':'C0','explicit_width':1,'denominators':B+['h']},
      {'sign':-1,'numerator':'C0','explicit_width':1,'denominators':B+['Q']},
    ]

def main():
    result={};start=time.time()
    for source in ['q','bar','g']:
        result[source]={'denominator_descendants':multisets(source)}
        for kind in ['p','m','0']:
            vals=contacts(source,kind)
            result[source]['C'+kind]={str(i):str(v) for i,v in enumerate(vals)}
            print(source,kind,'leading powers',[i for i,v in enumerate(vals) if v!=0],flush=True)
        (OUT/'lp_contacts_results.json').write_text(json.dumps(result,indent=2))
    print('seconds',time.time()-start,flush=True)
if __name__=='__main__':main()
