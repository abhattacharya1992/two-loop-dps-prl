#!/usr/bin/env python3
"""Apply actual C_p,C_m to their six-propagator, finite-Abel source measures."""
import sympy as s,json,time
from pathlib import Path
from formal_source import build_parameters,Engine,demonstration_gram,d
OUT=Path(__file__).resolve().parent
def main():
    common={'p':s.Rational(1,3),'r':s.Rational(2,5),'ell':s.Rational(3,7),'m':s.Rational(4,9),'r2':s.Rational(5,11)}
    results={};start=time.time()
    for source in ['q','bar','g']:
        for kind in ['p','m']:
            weights=dict(common);del weights['p' if kind=='p' else 'm']
            src='Q1' if source=='q' else ('bar' if source=='bar' else 'S')
            weights[src]=s.Rational(6,13)
            weights['Q2' if kind=='p' else 'h']=s.Rational(7,15)
            assert len(weights)==6
            par=build_parameters(weights,s.Rational(2,7),s.Rational(3,8),s.Rational(1,17),-5)
            engine=Engine(par,demonstration_gram(-5))
            poly=engine.contact(source,kind)
            result={'N':6,'weights':{k:str(v) for k,v in weights.items()},'coefficients':{str(k[0]):str(s.factor(v)) for k,v in poly.terms()},'degree_d':s.Poly(poly.as_expr(),d).degree(),'degree_t':poly.degree(),'A_tau':str(par['A']),'B_tau':str(par['B']),'z0':str(par['z0']),'phase':str(par['phase'])}
            results[source+'_'+kind]=result
            (OUT/'formal_contact_measures_results.json').write_text(json.dumps(results,indent=2))
            print(source,kind,'N=6','degree t',poly.degree(),'degree d',result['degree_d'],'seconds',time.time()-start,flush=True)
    print('All six actual contact measures evaluated.',flush=True)
if __name__=='__main__':main()
