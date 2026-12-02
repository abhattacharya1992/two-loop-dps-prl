#!/usr/bin/env python3
"""Apply source-Ward daughter numerators with their correct N=6 measures.

The source Ward identity is first sewn at the original common delta.
Physical incoming e.P=0 is used, and no daughter square is replaced by D
without also retaining its -i delta remainder.
"""
import sympy as s,json,time
from pathlib import Path
from formal_source import Engine,build_parameters,demonstration_gram,d
OUT=Path(__file__).resolve().parent

def numerator(engine,kind,hard):
    tail=('B','r2','f','m')+(('w','h','A') if hard=='h' else ('A','Q','w'))
    sign=-1 if hard=='h' else 1
    if kind=='q_p':return sign*engine.expected(('Q','e','r')+tail)
    if kind=='bar_r':return sign*engine.expected(('p','e','bar')+tail)
    if kind=='g_p':return sign*engine.expected(('r',)+tail,linear=(('ell','e'),))
    if kind=='g_r':return sign*engine.expected(('p',)+tail,linear=(('ell','e'),))
    if kind=='base':return sign*engine.expected(('p','e','r')+tail)
    raise ValueError(kind)

def main():
    common={'p':s.Rational(1,3),'r':s.Rational(2,5),'ell':s.Rational(3,7),'m':s.Rational(4,9),'r2':s.Rational(5,11)}
    results={};start=time.time()
    for kind in ['q_p','bar_r','g_p','g_r']:
        for hard in ['h','Q']:
            weights=dict(common);del weights['p' if kind.endswith('_p') else 'r']
            source='Q1' if kind.startswith('q_') else ('bar' if kind.startswith('bar_') else 'S')
            weights[source]=s.Rational(6,13);weights['h' if hard=='h' else 'Q2']=s.Rational(7,15)
            assert len(weights)==6
            par=build_parameters(weights,s.Rational(2,7),s.Rational(3,8),s.Rational(1,17),-5)
            engine=Engine(par,demonstration_gram(-5))
            poly=numerator(engine,kind,hard)
            results[kind+'_'+hard]={'N':6,'weights':{k:str(v) for k,v in weights.items()},'coefficients':{str(k[0]):str(s.factor(v)) for k,v in poly.terms()},'degree_d':str(s.Poly(poly.as_expr(),d).degree()),'degree_t':str(poly.degree()),'A_tau':str(par['A']),'B_tau':str(par['B']),'z0':str(par['z0']),'phase':str(par['phase'])}
            (OUT/'formal_source_ward_results.json').write_text(json.dumps(results,indent=2))
            print(kind,hard,'N6','degree t',poly.degree(),'seconds',time.time()-start,flush=True)
    print('All eight source-Ward six-factor numerator integrals evaluated.',flush=True)
    # Width descendants must keep the original seven parameters.  Here the
    # source inverse-port remainder and the explicit Q.28 width term are
    # evaluated together, before any delta boundary or parameter endpoint.
    for source in ['q','bar','g']:
        for hard in ['h','Q']:
            weights=dict(common)
            port='Q1' if source=='q' else ('bar' if source=='bar' else 'S')
            weights[port]=s.Rational(6,13);weights['h' if hard=='h' else 'Q2']=s.Rational(7,15)
            assert len(weights)==7
            par=build_parameters(weights,s.Rational(2,7),s.Rational(3,8),s.Rational(1,17),-5)
            engine=Engine(par,demonstration_gram(-5))
            base=numerator(engine,'base',hard)
            if source=='q':combined=-numerator(engine,'q_p',hard)+base
            elif source=='bar':combined=numerator(engine,'bar_r',hard)-base
            else:combined=-numerator(engine,'g_p',hard)-numerator(engine,'g_r',hard)-base
            results[source+'_'+hard+'_width']={'N':7,'explicit_factor':'i delta','weights':{k:str(v) for k,v in weights.items()},'coefficients':{str(k[0]):str(s.factor(v)) for k,v in combined.terms()},'degree_d':str(s.Poly(combined.as_expr(),d).degree()),'degree_t':str(combined.degree()),'A_tau':str(par['A']),'B_tau':str(par['B']),'z0':str(par['z0']),'phase':str(par['phase'])}
            (OUT/'formal_source_ward_results.json').write_text(json.dumps(results,indent=2))
            print(source,hard,'N7 finite-width combination','seconds',time.time()-start,flush=True)
    print('All six combined source-Ward finite-width N7 descendants evaluated.',flush=True)
if __name__=='__main__':main()
