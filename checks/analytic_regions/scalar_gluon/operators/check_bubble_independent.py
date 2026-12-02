#!/usr/bin/env python3
"""Independent Cartesian source12/contact bubble and outer tensor checks.
Does not import the original source or the support agent's contraction code.
"""
import json,time,platform
from pathlib import Path
from itertools import product
import sympy as s
import mpmath as mp
R=s.Rational
OUT=Path(__file__).resolve().parent/'outputs';OUT.mkdir(exist_ok=True)
start=time.time();counts={}

def geometry(N):
    signs=[1]+[-1]*(N-1);G=s.diag(*signs)
    dot=lambda p,q:sum(signs[i]*p[i]*q[i] for i in range(N))
    add=lambda p,q:tuple(x+y for x,y in zip(p,q))
    neg=lambda p:tuple(-x for x in p)
    g=lambda i,j: signs[i] if i==j else 0
    def V(p,q,r,a,b,c):return g(a,b)*(p[c]-q[c])+g(b,c)*(q[a]-r[a])+g(c,a)*(r[b]-p[b])
    def T(p,q):return s.Matrix(N,N,lambda i,j:dot(p,q)*g(i,j)-p[j]*q[i])
    return signs,G,dot,add,neg,g,V,T

for N in (4,5,6):
    sg,G,dot,add,neg,g,V,T=geometry(N)
    p=tuple(R(2*i+3,7*i+8) for i in range(N))
    Q=tuple(R(3*i+5,5*i+6) for i in range(N))
    m=tuple(R((-1)**i*(i+3),4*i+5) for i in range(N))
    q=tuple(a-b for a,b in zip(Q,p))
    n=0
    for a,b in product(range(N),repeat=2):
        actual=sum(sg[i]*sg[j]*V(Q,neg(p),neg(q),a,i,j)*V(p,q,m,i,j,b) for i,j in product(range(N),repeat=2))
        expected=3*T(Q,m)[a,b]+(3-N)*Q[a]*Q[b]+(2*N-3)*(Q[a]*p[b]+p[a]*Q[b])+(6-4*N)*p[a]*p[b]+g(a,b)*(-2*dot(Q,Q)+2*dot(Q,p)-2*dot(p,p))
        assert s.cancel(actual-expected)==0,(N,a,b)
        n+=1
    counts[f'Cartesian_bubble_numerator_d{N}']=n
    print('PASS Cartesian bubble numerator',N,flush=True)

# Independent equal-complex-mass tensor reduction through Feynman parameters.
mp.mp.dps=70
eps=mp.mpf('.37');d=4-2*eps;q2=mp.mpf('-1.7');mass2=-1j*mp.mpf('.031')
# Common i/(4 pi)^(d/2) suppressed. This factor cancels every comparison.
def bubble_density(t):return mp.gamma(eps)*(mass2-t*(1-t)*q2)**(-eps)
b0=mp.quad(bubble_density,[0,.5,1])
t0=-mp.gamma(eps-1)*mass2**(1-eps)
Aparam=mp.quad(lambda t:(mass2-t*(1-t)*q2)*bubble_density(t)/(d-2),[0,.5,1])
Bparam=mp.quad(lambda t:t*t*bubble_density(t),[0,.5,1])
Ared=(2*t0+(4*mass2-q2)*b0)/(4*(d-1))
Bred=(d*q2*b0+2*(d-2)*t0-4*mass2*b0)/(4*(d-1)*q2)
errors=[abs(Aparam-Ared),abs(Bparam-Bred)]
assert max(errors)<mp.mpf('1e-60'),errors
counts['finite_width_Feynman_parameter_tensor_moments']=2
print('PASS independent Feynman-parameter vs denominator-identity tensor moments',flush=True)

# Independently check the actual outer sewn tensor in Cartesian components.
# h,y are limiting fixed fractions; x=h+lambda² xi, v=lambda² omega.
lam=s.symbols('lambda',real=True)
h=R(3,5);y=R(2,7);xi=R(1,11);omega=R(-2,13)
for N in (4,5,6):
    sg,G,dot,add,neg,g,V,T=geometry(N)
    P=(1,)+tuple(0 for _ in range(N-2))+(1,)
    RR=(R(1,2),)+tuple(0 for _ in range(N-2))+(R(-1,2),)
    KK=(0,)+tuple(R(j+1,2*j+5) for j in range(N-2))+(0,)
    WW=(0,)+tuple(R((-1)**j*(j+2),3*j+7) for j in range(N-2))+(0,)
    x=h+lam**2*xi;v=lam**2*omega
    Q=tuple(x*P[i]+v*RR[i]+lam*KK[i] for i in range(N))
    k=tuple(P[i]-Q[i] for i in range(N))
    m=tuple((h-x)*P[i]+(y-v)*RR[i]+lam*WW[i] for i in range(N))
    n=tuple(RR[i]-m[i] for i in range(N))
    pairs=[(1,1),(1,2)]
    for ie,jf in pairs:
        e=tuple(s.Integer(i==ie) for i in range(N));f=tuple(s.Integer(i==jf) for i in range(N))
        source=s.Matrix(N,N,lambda a,b:sum(sg[c]*e[c]*V(P,neg(Q),neg(k),c,a,b) for c in range(N)))
        opposite=s.Matrix(N,N,lambda a,b:sum(sg[c]*f[c]*V(RR,neg(m),neg(n),c,a,b) for c in range(N)))
        # Remove O(lambda^3) entries at each product; preserves target lambda².
        trunc=lambda M:M.applyfunc(lambda t:s.Poly(s.expand(t),lam).nth(0)+lam*s.Poly(s.expand(t),lam).nth(1)+lam**2*s.Poly(s.expand(t),lam).nth(2))
        def sew(hard):
            cur=G*hard*G
            for fac in (opposite,G,T(k,n).T,G):cur=trunc(cur*fac)
            return s.expand(sum(source[a,b]*cur[a,b] for a,b in product(range(N),repeat=2)))
        nt=sew(T(Q,m));ng=sew(G);nqq=sew(s.Matrix(Q)*s.Matrix(Q).T)
        ef=dot(e,f);eK=dot(e,KK);fK=dot(f,KK);eW=dot(e,WW);fW=dot(f,WW);KW=-dot(KK,WW)
        AA=1-h-y+2*h*y;CC=h+y-2*h*y
        BB=(N-2)*h*(1-h)*y*(1-y)-h*(1-h)-y*(1-y)
        expectT=4*(-AA*ef*KW+BB*eK*fW+CC*eW*fK)
        expectg=ef*(2-h)*(1-h)*(2-y)*(1-y)
        expectQQ=ef*h*(h-1)*(y-2)*(y-1)*s.Poly(dot(k,k),lam).nth(2)
        assert s.Poly(nt,lam).nth(0)==0 and s.Poly(nt,lam).nth(1)==0
        assert s.factor(s.Poly(nt,lam).nth(2)-expectT)==0,('T',N,ie,jf,s.Poly(nt,lam).nth(2),expectT)
        assert s.factor(s.Poly(ng,lam).nth(0)-expectg)==0,('g',N,ie,jf)
        assert s.factor(s.Poly(nqq,lam).nth(2)-expectQQ)==0,('QQ',N,ie,jf)
    counts[f'outer_LP_tensors_d{N}']=3*len(pairs)
    print('PASS independent Cartesian outer LP tensors',N,flush=True)

# UV Laurent subtraction includes the O(epsilon) tensor rational term.
e=s.symbols('epsilon');dd=4-2*e
BB,TT,M2,Q2,QQ,GG,TH=s.symbols('b t M2 Q2 QQ GG TH')
bubble=1/e+BB;tad=M2*(1/e+TT)
expr=bubble*(3*TH+(dd*QQ-Q2*GG)/(2*(dd-1)))
expr+=(GG*((5-4*dd)*tad-(6*dd-8)*M2*bubble)+QQ/Q2*(2*dd-3)*(2*M2*bubble-(dd-2)*tad))/(dd-1)
pole=3*TH+s.Rational(2,3)*QQ-s.Rational(1,6)*Q2*GG-9*M2*GG
finite=(3*TH+s.Rational(2,3)*QQ-s.Rational(1,6)*Q2*GG)*BB+(QQ-Q2*GG)/9
finite+=GG*M2*(-s.Rational(11,3)*TT-s.Rational(16,3)*BB+s.Rational(2,3))
finite+=QQ/Q2*s.Rational(10,3)*M2*(BB-TT+1)
assert s.simplify(s.limit(e*expr,e,0)-pole)==0
assert s.simplify(s.limit(expr-pole/e,e,0)-finite)==0
counts['finite_width_UV_Laurent_coefficients']=2
res={'status':'PASS','scope':'Independent actual bubble and outer-DPS numerator checks; no overlap-subtracted endpoint coefficient.',
 'counts':counts,'check_count':sum(counts.values()),'finite_width_moment_errors':[str(t) for t in errors],
 'mpmath_dps':mp.mp.dps,'seconds':time.time()-start,'python':platform.python_version(),'sympy':s.__version__,'mpmath':mp.__version__}
(OUT/'bubble_independent_checks.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
