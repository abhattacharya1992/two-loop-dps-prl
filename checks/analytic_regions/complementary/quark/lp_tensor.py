#!/usr/bin/env python3
"""Compact and integrated transverse forms of the actual six-word LP tensor."""
import formal_lp as f
import sympy as s
import json,re
from pathlib import Path
OUT=Path(__file__).resolve().parent
D=s.Symbol('D')
f.transverse.update({'M','A','B'})
f.trace.cache_clear();f.contracted.cache_clear()
def T(k='K',m='M'):
    # P/R reduction, valid after replacing A,B by their transverse projections.
    return s.expand(-f.trace((k,'e','B','f',m,'A'))
        +2*f.x*f.dot(k,'e')*f.trace(('B','f',m,'A'))
        +2*f.y*f.dot(m,'f')*f.trace((k,'e','B','A'))
        -4*f.x*f.y*f.dot(k,'e')*f.dot(m,'f')*f.trace(('B','A')))

def transverse_contract(word):
    # g_perp metric, including its d-2 trace.
    positions=[i for i,v in enumerate(word) if v=='I'];assert len(positions)==2
    i,j=positions
    def replace(a,b):
        w=list(word);w[i]=a;w[j]=b;return f.trace(tuple(w))
    return s.expand(f.contracted(tuple(word))-replace('P','R')-replace('R','P'))

def metric_T():
    # All termwise contractions are explicit; no angular replacement at d=4.
    return s.factor(-transverse_contract(('I','e','B','f','I','A'))
        +2*f.x*f.trace(('B','f','e','A'))
        +2*f.y*f.trace(('f','e','B','A'))
        -4*f.x*f.y*f.dot('e','f')*f.trace(('B','A'))).subs(f.d,D+2)

def main():
    result=T();metric=s.factor(metric_T())
    print('T(K,M)=',result)
    print('gperp contraction=',metric)
    print('Euclidean covariance contraction=',-metric)
    tqq=s.factor(T('q','q'))
    (OUT/'lp_tensor_results.json').write_text(json.dumps({'T':str(result),'metric_contraction':str(metric),'euclidean_covariance_contraction':str(-metric),'Tqq':str(tqq)},indent=2))
if __name__=='__main__':main()
