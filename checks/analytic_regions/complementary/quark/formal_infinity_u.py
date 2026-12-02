#!/usr/bin/env python3
"""Fresh all-six formal-d u-infinity audit, with corrected original gQ order."""
import formal_lp as f
import sympy as s,json
from pathlib import Path
OUT=Path(__file__).resolve().parent
v,z=s.symbols('v z')
def setup():
    f.routed.update({
      'p':[(0,f.x-f.sg-z,'P'),(0,1,'K'),(0,-1,'L'),(1,s.Rational(1,2),'R')],
      'r':[(0,1-f.x+f.sg,'P'),(0,-1,'K'),(0,-v/2,'R'),(1,-s.Rational(1,2),'R')],
      'm':[(0,f.sg,'P'),(0,1,'q'),(0,-1,'K'),(0,f.y-v/2,'R'),(1,-s.Rational(1,2),'R')],
      'r2':[(0,-f.sg,'P'),(0,-1,'q'),(0,1,'K'),(0,1-f.y+v/2,'R'),(1,s.Rational(1,2),'R')],
      'h':[(0,z+f.sg,'P'),(0,1,'q'),(0,-1,'K'),(0,1,'L'),(0,f.y,'R'),(1,-s.Rational(1,2),'R')],
      'Q':[(0,f.x-f.sg,'P'),(0,1,'K'),(0,v/2,'R'),(1,s.Rational(1,2),'R')],
      'bar':[(0,1-f.x+f.sg+z,'P'),(0,1,'L'),(0,-1,'K'),(1,-s.Rational(1,2),'R')],
      'minusPell':[(0,-1-z,'P'),(0,-1,'L'),(0,-v/2,'R')],
      'twoPell':[(0,2-z,'P'),(0,-1,'L'),(0,-v/2,'R')],
    })
def exact(word,power,contract=False):
    choices=[f.choices(w) for w in word]
    maxima=[0]*(len(word)+1)
    for i in range(len(word)-1,-1,-1):maxima[i]=maxima[i+1]+max(p for p,c,w in choices[i])
    result=s.S.Zero;fn=f.contracted if contract else f.trace
    def rec(i,left,coeff,letters):
        nonlocal result
        if left<0 or left>maxima[i]:return
        if i==len(word):
            if left==0:result+=coeff*fn(tuple(letters))
            return
        for p,c,w in choices[i]:rec(i+1,left-p,coeff*c,letters+[w])
    rec(0,power,s.S.One,[])
    return s.factor(s.expand(result))
def main():
    setup();res={}
    for name,sign,word in [
      ('qh',1,('p','I','Q','e','r','B','r2','f','m','I','h','A')),
      ('barh',-1,('p','e','bar','I','r','B','r2','f','m','I','h','A')),
      ('qQ',-1,('p','I','Q','e','r','B','r2','f','m','A','Q','I')),
      ('barQ',1,('p','e','bar','I','r','B','r2','f','m','A','Q','I'))]:
        for power in [6,5]:
            value=sign*exact(word,power,True);assert value==0
            res[name+'_u'+str(power)]=str(value)
    for name,sign in [('gh',1),('gQ',-1)]:
        def tail(w):return (w,'h','A') if name=='gh' else ('A','Q',w)
        for power in [5,4]:
            val=sign*(exact(('p','minusPell','r','B','r2','f','m')+tail('e'),power)+2*f.dot('L','e')*exact(('p','I','r','B','r2','f','m')+tail('I'),power,True)+exact(('p','e','r','B','r2','f','m')+tail('twoPell'),power))
            val=s.factor(val)
            expected=2*f.sg*(1+z)*f.dot('R','A')*f.dot('R','B')*f.dot('e','f') if name=='gh' and power==4 else 0
            assert s.factor(val-expected)==0,(name,power,val)
            res[name+'_u'+str(power)]=str(val)
    (OUT/'formal_infinity_u_results.json').write_text(json.dumps(res,indent=2))
    print('All-six formal-d infinity audit passed. Only gh has u^-1; corrected gQ u^4 is zero.')
if __name__=='__main__':main()
