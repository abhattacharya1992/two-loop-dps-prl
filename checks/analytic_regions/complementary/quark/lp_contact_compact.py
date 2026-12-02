#!/usr/bin/env python3
"""Verify all contact LP tensors for the leading n-sector Glauber probe w=R."""
import sympy as s,json,re
import formal_lp as f
from pathlib import Path
OUT=Path(__file__).resolve().parent
f.transverse.update({'A','B'});f.trace.cache_clear();f.contracted.cache_clear()

def JP(k):
    return [(1-f.x,(k,'e','P')),(-f.x,('P','e',k))]
def JR():
    return [(1-f.y,('R','f','q')),(-(1-f.y),('R','f','K')),(-f.y,('q','f','R')),(f.y,('K','f','R'))]
def bilinear(left,right= None):
    if right is None:right=JR()
    return s.expand(sum(c1*c2*f.trace(w1+('B',)+w2+('A',)) for c1,w1 in left for c2,w2 in right))
def add(u,v,m=1):return u+[(m*c,w) for c,w in v]
def scale(u,a):return [(a*c,w) for c,w in u]
def main():
    raw=json.load(open(OUT/'lp_contacts_results.json'))
    loc={a:s.Symbol(a) for rr in raw.values() for kind in ['Cp','Cm','C0'] for a in re.findall(r'[A-Za-z][A-Za-z0-9_]*',rr[kind]['2'])}
    sub={loc.get(k,s.Symbol(k)):v for k,v in {'Pw':1,'Rw':0,'Aw':0,'Bw':0,'ew':0,'fw':0,'Kw':0,'Lw':0,'qw':0,'AP':0,'AR':0,'BP':0,'BR':0}.items()}
    jK=JP('K');jKL=add(jK,JP('L'),-1)
    source={'q':scale(jK,2*f.x),'bar':scale(jKL,-2*(1-f.x)),'g':scale(add(scale(jK,f.x),scale(jKL,1-f.x)),2)}
    results={}
    for src in ['q','bar','g']:
        expected0=bilinear(source[src])
        expectedm=expected0+bilinear(source[src],[(1-f.y,('R','f','L'))])
        expectedp=expected0
        if src=='bar':expectedp+=bilinear([(-2*(1-f.x)**2,('L','e','P'))])
        if src=='g':expectedp+=bilinear([(2*(1-f.x),('L','e','P'))])
        for kind,expected in [('C0',expected0),('Cm',expectedm),('Cp',expectedp)]:
            actual=s.sympify(raw[src][kind]['2'],locals=loc).subs(sub)
            residual=s.factor(actual-expected)
            assert residual==0,(src,kind,residual)
            results[src+'_'+kind]={'residual':str(residual),'expanded':str(s.factor(expected))}
    (OUT/'lp_contact_compact_results.json').write_text(json.dumps(results,indent=2))
    print('All nine compact leading contact identities exactly verified at formal d.')
if __name__=='__main__':main()
