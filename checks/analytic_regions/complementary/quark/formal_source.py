#!/usr/bin/env python3
"""Apply all six vector numerators and hard contacts to the finite-Abel source.

This is a formal-d Gaussian/Clifford evaluator, not an integer-dimensional
matrix check.  For any Schwinger weights it returns an explicit polynomial in
the last real Fourier variable t.  Its coefficients multiply the H_n moments
listed below, so no longitudinal, transverse, source derivative, or gamma
trace remains.  Positive Schwinger integrations are still required.

The equivalent full-momentum Gaussian uses X=(Q,ell), the inverse M matrix W,
and the *original*, source-independent damping exp[-tau (ell.R)^2].  Conditional
means and covariances follow by a null rank-one Sherman-Morrison inversion.
All metric contractions have g^a_a=d and tr(1)=4.
"""
from __future__ import annotations
from functools import lru_cache
from pathlib import Path
import sympy as s
import json,time,argparse

OUT=Path(__file__).resolve().parent
d,t=s.symbols('d t')

ROUTES={
 'Q':((1,0),(0,0,0)), 'ell':((0,1),(0,0,0)),
 'p':((1,-1),(0,0,0)), 'r':((-1,0),(1,0,0)),
 'm':((-1,0),('x','y',1)), 'r2':((1,0),('-x','1-y',-1)),
 'h':((-1,1),('x','y',1)), 'bar':((-1,1),(1,0,0)),
 'S':((0,-1),(1,0,0)),
 'minusPell':((0,-1),(-1,0,0)), 'twoPell':((0,-1),(2,0,0)),
}

def build_parameters(weights,x,y,tau,q2):
    """weights is a true active multiset: use Q1,Q2 for repeated D_Q."""
    agg={k:s.S.Zero for k in ['p','r','ell','m','r2','h','Q','bar','S']}
    for name,value in weights.items():
        key='Q' if name.startswith('Q') else name
        agg[key]+=s.sympify(value)
    sp,sr,sl,sm,sr2,sh,sQ,sbar,sS=[agg[k] for k in ['p','r','ell','m','r2','h','Q','bar','S']]
    A0=sp+sbar;B0=sr+sQ;C0=sl+sS;h=sh;m=sm+sr2
    a=A0+B0+h+m;b=B0+m;c1=A0+h;UU=a*C0+b*c1
    W=s.Matrix([[c1+C0,c1],[c1,a]])/UU
    # P,R,q coefficients of j_Q and j_ell, in -2 j_i.X_i.
    jQ=s.Matrix([sr+sbar+(h+m)*x,(h+m)*y-sr2,h+m])
    jL=s.Matrix([sS-sbar-h*x,-h*y,-h])
    X0=[W[i,0]*jQ+W[i,1]*jL for i in range(2)]
    z0=X0[1][0];r=W[1,1];kappa=1/r
    means=[]
    for i in range(2):
        wi=W[i,1]
        means.append(X0[i]+s.Matrix([wi/r*t,-wi/r*t-s.I*tau*wi*(z0+t),0]))
    ellP=X0[1][1]
    B0long=-2*kappa*(ellP-z0)
    Atau=tau-2*s.I*kappa;Btau=B0long+2*s.I*tau*z0
    # Scalar source prefactor = QT.13 divided by H0.  Exponent constant below.
    jdotj=sum((jQ if i==0 else jL)[0]*X0[i][1]+(jQ if i==0 else jL)[1]*X0[i][0]+(jQ if i==0 else jL)[2]*X0[i][2]*q2 for i in range(2))
    H2=2*x*y+q2
    Cext=(sm+sh)*H2+sr2*(2*(-x)*(1-y)+q2)
    scalar_phase=s.expand(Cext-jdotj)
    return {'weights':weights,'aggregate':agg,'x':x,'y':y,'tau':tau,'q2':q2,'W':W,'U':UU,'a':a,'kappa':kappa,'z0':z0,'A':Atau,'B':Btau,'means':means,'phase':scalar_phase}

class Engine:
    def __init__(self,params,external_gram):
        self.p=params;self.gram=external_gram
        self.routes={}
        for name,(coeff,constant) in ROUTES.items():
            const=s.Matrix([s.sympify(c,locals={'x':params['x'],'y':params['y']}) for c in constant])
            self.routes[name]=(s.Matrix(coeff),const)
        self.clifford=lru_cache(None)(self._clifford)
        self.dot=lru_cache(None)(self._dot)
    def _dot(self,v,w):
        if v.startswith('@') or w.startswith('@'):
            if not v.startswith('@'):v,w=w,v
            c,b=self.routes[v[1:]]
            vv=b+c[0]*self.p['means'][0]+c[1]*self.p['means'][1]
            if w.startswith('@'):
                c2,b2=self.routes[w[1:]];ww=b2+c2[0]*self.p['means'][0]+c2[1]*self.p['means'][1]
                return s.expand(vv[0]*ww[1]+vv[1]*ww[0]+vv[2]*ww[2]*self.p['q2'])
            return s.expand(sum(vv[i]*self.dot(base,w) for i,base in enumerate(('P','R','q'))))
        return self.gram.get((v,w),self.gram.get((w,v),s.Symbol('g_'+''.join(sorted((v,w))))))
    def _clifford(self,word):
        if not word:return s.Integer(4)
        if len(word)%2:return s.S.Zero
        dummy=next((v for v in word if v.startswith('#')),None)
        if dummy is not None:
            i,j=[k for k,v in enumerate(word) if v==dummy]
            inside=word[i+1:j];outside=word[j+1:]+word[:i];n=len(inside)
            result=(-1)**n*d*self.clifford(inside+outside)
            result+=2*sum((-1)**k*self.clifford(inside[:k]+inside[k+1:]+(v,)+outside) for k,v in enumerate(inside))
            return s.expand(result)
        v=word[0]
        return s.expand(sum((-1)**(j-1)*self.dot(v,word[j])*self.clifford(word[1:j]+word[j+1:]) for j in range(1,len(word))))
    def covariance(self,r1,r2):
        c1,_=self.routes[r1];c2,_=self.routes[r2];W=self.p['W']
        cg=s.I*s.Rational(1,2)*(c1.T*W*c2)[0]
        rr=self.p['tau']*s.Rational(1,2)*(c1.T*W[:,1])[0]*(c2.T*W[:,1])[0]
        return cg,rr
    def expected(self,word,linear=()):
        """linear=((route,probe),...) denotes a scalar route.probe factor."""
        initial=list(word)
        slots=[('gamma',i,v) for i,v in enumerate(word) if v in self.routes]
        slots += [('scalar',i,r,probe) for i,(r,probe) in enumerate(linear)]
        result=s.S.Zero
        def rec(active,letters,coeff,counter):
            nonlocal result
            if not active:
                result+=coeff*self.clifford(tuple(letters));return
            first=active[0];rest=active[1:];kind,pos,route,*probe=first
            # Unpaired slot becomes the conditional mean.
            ll=list(letters);cc=coeff
            if kind=='gamma':ll[pos]='@'+route
            else:cc*=self.dot('@'+route,probe[0])
            rec(rest,ll,cc,counter)
            for j,second in enumerate(rest):
                k2,p2,r2,*pr2=second;remaining=rest[:j]+rest[j+1:]
                cg,cr=self.covariance(route,r2)
                if cg:
                    ll=list(letters);cc=coeff*cg
                    if kind=='gamma' and k2=='gamma':ll[pos]=ll[p2]='#'+str(counter)
                    elif kind=='gamma':ll[pos]=pr2[0]
                    elif k2=='gamma':ll[p2]=probe[0]
                    else:cc*=self.dot(probe[0],pr2[0])
                    if cc:rec(remaining,ll,cc,counter+1)
                if cr:
                    ll=list(letters);cc=coeff*cr
                    if kind=='gamma':ll[pos]='R'
                    else:cc*=self.dot('R',probe[0])
                    if k2=='gamma':ll[p2]='R'
                    else:cc*=self.dot('R',pr2[0])
                    if cc:rec(remaining,ll,cc,counter)
        rec(slots,initial,s.S.One,1)
        return s.Poly(s.expand(result),t)

    def numerator(self,name):
        direct={
          'qh':(1,('p','#0','Q','e','r','B','r2','f','m','#0','h','A')),
          'barh':(-1,('p','e','bar','#0','r','B','r2','f','m','#0','h','A')),
          'qQ':(-1,('p','#0','Q','e','r','B','r2','f','m','A','Q','#0')),
          'barQ':(1,('p','e','bar','#0','r','B','r2','f','m','A','Q','#0')),
        }
        if name in direct:
            sign,word=direct[name];return self.expected(word)*sign
        assert name in ('gh','gQ')
        sign=1 if name=='gh' else -1
        def tail(vertex):return (vertex,'h','A') if name=='gh' else ('A','Q',vertex)
        a=self.expected(('p','minusPell','r','B','r2','f','m')+tail('e'))
        b=self.expected(('p','#0','r','B','r2','f','m')+tail('#0'),linear=(('ell','e'),))
        c=self.expected(('p','e','r','B','r2','f','m')+tail('twoPell'))
        return sign*(a+2*b+c)

    def contact(self,source,kind):
        """C_p,C_m,C_0 with the source gluon index contracted by arbitrary w."""
        left=() if kind=='p' else ('p',)
        tail=('r','B','r2','f')+ (('h','A') if kind=='m' else ('m','A')) + (('Q',) if kind=='p' else ())
        if source=='q':return self.expected(left+('w','Q','e')+tail)
        if source=='bar':return -self.expected(left+('e','bar','w')+tail)
        assert source=='g'
        a=self.dot('e','w')*self.expected(left+('minusPell',)+tail)
        b=2*self.expected(left+('w',)+tail,linear=(('ell','e'),))
        c=self.expected(left+('e',)+tail,linear=(('twoPell','w'),))
        return a+b+c

def H(n,eta,A,B):
    """Actual evaluated final real Fourier moment, finite original Abel tau."""
    if n%2==0:
        aa=(eta+n)/2
        return s.gamma(aa)*A**(-aa)*s.hyper([aa],[s.Rational(1,2)],-B**2/(4*A))
    aa=(eta+n+1)/2
    return s.I*B*s.gamma(aa)*A**(-aa)*s.hyper([aa],[s.Rational(3,2)],-B**2/(4*A))

def generic_external_gram(q2):
    g={('P','P'):0,('R','R'):0,('P','R'):1,('q','q'):q2}
    for v in ['q','e','f']:g[('P',v)]=g[('R',v)]=0
    return g

def demonstration_gram(q2):
    """One physical probe configuration; d remains an indeterminate."""
    # Exact Minkowski vectors in components with P.R=1.  q has q²=-5.
    vv={'P':s.Matrix([1,0,0,1]),'R':s.Matrix([s.Rational(1,2),0,0,-s.Rational(1,2)]),
        'q':s.Matrix([0,1,2,0]),'e':s.Matrix([0,2,-1,0]),'f':s.Matrix([0,1,3,0]),
        'A':s.Matrix([1,2,1,-1]),'B':s.Matrix([2,-1,1,1]),'w':s.Matrix([1,1,-2,2])}
    metric=s.diag(1,-1,-1,-1)
    return {(a,b):(v.T*metric*w)[0] for a,v in vv.items() for b,w in vv.items()}

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--generic-external',action='store_true');parser.add_argument('--contacts',action='store_true');parser.add_argument('--only');args=parser.parse_args()
    # All weights positive rational, common denominator widths are external to
    # the polynomial and remain exp(-delta sum weights). This is an independent
    # formal-d test/evaluation of the exact source operator, not a coefficient fit.
    common={'p':s.Rational(1,3),'r':s.Rational(2,5),'ell':s.Rational(3,7),'m':s.Rational(4,9),'r2':s.Rational(5,11)}
    output_path=OUT/('formal_source_generic.json' if args.generic_external else 'formal_source_results.json')
    ans=json.loads(output_path.read_text()) if args.only and output_path.exists() else {}
    start=time.time()
    names=[args.only] if args.only else ['qh','barh','gh','qQ','barQ','gQ']
    for name in names:
        ws=dict(common)
        src='Q' if name.startswith('q') else ('bar' if name.startswith('bar') else 'S')
        ws[src+'1' if src=='Q' else src]=s.Rational(6,13)
        if name.endswith('h'):ws['h']=s.Rational(7,15)
        else:ws['Q2']=s.Rational(7,15)
        p=build_parameters(ws,s.Rational(2,7),s.Rational(3,8),s.Rational(1,17),-5)
        engine=Engine(p,generic_external_gram(-5) if args.generic_external else demonstration_gram(-5))
        poly=engine.numerator(name)
        coeff={str(k[0]):str(s.factor(v)) for k,v in poly.terms()}
        ans[name]={'N':len(ws),'weights':{k:str(v) for k,v in ws.items()},'degree_t':poly.degree(),'coefficients':coeff,'d_is_symbolic':True,'A_tau':str(p['A']),'B_tau':str(p['B']),'z0':str(p['z0']),'phase':str(p['phase'])}
        print(name,'degree t',poly.degree(),'degree d',s.Poly(poly.as_expr(),d).degree(),'seconds',time.time()-start,flush=True)
        if args.contacts:
            # The actual source of this denominator family only.  The lower
            # six-factor contacts have separate, correctly reduced measures.
            actual_source='q' if name.startswith('q') else ('bar' if name.startswith('bar') else 'g')
            for srccontact in [actual_source]:
                for kind in ['p','m','0']:
                    cp=engine.contact(srccontact,kind)
                    ans[name][f'C_{kind}_{srccontact}']={str(k[0]):str(s.factor(v)) for k,v in cp.terms()}
            print('contacts complete',name,flush=True)
        output_path.write_text(json.dumps(ans,indent=2))
    print('seconds',time.time()-start,flush=True)

if __name__=='__main__':main()
