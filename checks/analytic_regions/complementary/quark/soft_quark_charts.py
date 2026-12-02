#!/usr/bin/env python3
"""Actual six-word scaling at two distinct p-soft endpoints, formal d."""
import formal_lp as f
import sympy as s,json,time,argparse
from pathlib import Path
OUT=Path(__file__).resolve().parent
W=s.Symbol('W')

def chart_glauber_p():
    f.routed.update({
      'p':[(1,1,'K'),(1,-1,'L'),(2,-f.sg-f.Z,'P'),(2,f.U,'R')],
      'ell':[(0,f.x,'P'),(1,1,'L'),(2,f.Z,'P'),(2,f.T,'R')],
      'h':[(0,f.x,'P'),(0,f.y,'R'),(1,1,'q'),(1,-1,'K'),(1,1,'L'),(2,f.sg+f.Z,'P'),(2,-f.U,'R')],
      'bar':[(0,1,'P'),(1,1,'L'),(1,-1,'K'),(2,f.sg+f.Z,'P'),(2,-f.U,'R')],
      'minusPell':[(0,-1-f.x,'P'),(1,-1,'L'),(2,-f.Z,'P'),(2,-f.T,'R')],
      'twoPell':[(0,2-f.x,'P'),(1,-1,'L'),(2,-f.Z,'P'),(2,-f.T,'R')],
    })
def chart_isotropic_p():
    f.routed.update({
      'p':[(1,-f.Z,'P'),(1,1,'K'),(1,-1,'L'),(1,f.U,'R'),(2,-f.sg,'P')],
      'ell':[(0,f.x,'P'),(1,f.Z,'P'),(1,1,'L'),(1,-f.U,'R'),(2,W,'R')],
      'r':[(0,1-f.x,'P'),(1,-1,'K'),(2,f.sg,'P'),(2,-W,'R')],
      'm':[(0,f.y,'R'),(1,1,'q'),(1,-1,'K'),(2,f.sg,'P'),(2,-W,'R')],
      'r2':[(0,1-f.y,'R'),(1,1,'K'),(1,-1,'q'),(2,-f.sg,'P'),(2,W,'R')],
      'h':[(0,f.x,'P'),(0,f.y,'R'),(1,f.Z,'P'),(1,1,'q'),(1,-1,'K'),(1,1,'L'),(1,-f.U,'R'),(2,f.sg,'P')],
      'Q':[(0,f.x,'P'),(1,1,'K'),(2,-f.sg,'P'),(2,W,'R')],
      'bar':[(0,1,'P'),(1,f.Z,'P'),(1,1,'L'),(1,-1,'K'),(1,-f.U,'R'),(2,f.sg,'P')],
      'minusPell':[(0,-1-f.x,'P'),(1,-f.Z,'P'),(1,-1,'L'),(1,f.U,'R'),(2,-W,'R')],
      'twoPell':[(0,2-f.x,'P'),(1,-f.Z,'P'),(1,-1,'L'),(1,f.U,'R'),(2,-W,'R')],
    })
def main():
    ap=argparse.ArgumentParser();ap.add_argument('chart',choices=['p_glauber','p_isotropic']);ap.add_argument('--maxpow',type=int,default=2);ap.add_argument('--only',choices=['qQ','qh']);arg=ap.parse_args()
    (chart_glauber_p if arg.chart=='p_glauber' else chart_isotropic_p)()
    start=time.time()
    if arg.only=='qQ':res={'qQ':[-v for v in f.word_coeffs(('p','I','Q','e','r','B','r2','f','m','A','Q','I'),arg.maxpow,True)]}
    elif arg.only=='qh':res={'qh':f.word_coeffs(('p','I','Q','e','r','B','r2','f','m','I','h','A'),arg.maxpow,True)}
    else:res=f.six_coefficients(arg.maxpow)
    output={k:{str(i):str(v) for i,v in enumerate(vals)} for k,vals in res.items()}
    minima={k:next((i for i,v in enumerate(vals) if v!=0),f'>{arg.maxpow}') for k,vals in res.items()}
    data={'chart':arg.chart,'formal_d':True,'minima':minima,'numerators':output,'seconds':time.time()-start}
    (OUT/(arg.chart+('_'+arg.only if arg.only else '')+'_results.json')).write_text(json.dumps(data,indent=2))
    print('MINIMA',minima,'seconds',time.time()-start,flush=True)
if __name__=='__main__':main()
