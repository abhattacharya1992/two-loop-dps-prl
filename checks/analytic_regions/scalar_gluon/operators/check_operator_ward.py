#!/usr/bin/env python3
"""Independent scalar component checks. No archived outputs are loaded.
Run from any directory. Produces JSON in the adjacent outputs directory.
"""
import json, platform, sys, time
from pathlib import Path
from functools import lru_cache
from itertools import product
import sympy as s
import mpmath as mp

OUT=Path(__file__).resolve().parent/'outputs'; OUT.mkdir(exist_ok=True)
start=time.time(); counts={}; R=s.Rational

def component_checks(N):
    sg=[1]+[-1]*(N-1)
    g=lambda a,b:sg[a] if a==b else s.S.Zero
    dot=lambda p,q:sum(sg[i]*p[i]*q[i] for i in range(N))
    add=lambda p,q:tuple(p[i]+q[i] for i in range(N))
    neg=lambda p:tuple(-a for a in p)
    # All rational, nonexceptional, genuinely N-dimensional off-shell momenta.
    p=tuple(R((i+1)*2+1,(i+2)*3) for i in range(N))
    q=tuple(R((-1)**i*(i+3),(i+1)*5+2) for i in range(N))
    r=tuple(R((i+2)**2, (i+3)*7) for i in range(N))
    delta=R(2,31)
    def V(p,q,r,a,b,c):
        return g(a,b)*(p[c]-q[c])+g(b,c)*(q[a]-r[a])+g(c,a)*(r[b]-p[b])
    def T(p,q,a,b):return dot(p,q)*g(a,b)-p[b]*q[a]
    def Pi(p,a,b):return dot(p,p)*g(a,b)-p[a]*p[b]
    def den(p):return dot(p,p)+s.I*delta
    @lru_cache(None)
    def J(a,b,c):
        ans=V(p,q,r,a,b,c)
        for ka,kb,kc,ia,ib,ic in [(p,q,r,a,b,c),(q,r,p,b,c,a),(r,p,q,c,a,b)]:
            ks=add(ka,kb)
            ans+=sum(V(ka,kb,neg(ks),ia,ib,j)*sg[j]*T(ks,kc,j,ic) for j in range(N))/den(ks)
        return ans
    count=0
    for b,c in product(range(N),repeat=2):
        lhs=sum(sg[a]*p[a]*J(a,b,c) for a in range(N))
        pq,pr=add(p,q),add(p,r)
        rhs=-sum((Pi(q,b,j)+s.I*delta*g(b,j))*sg[j]*T(pq,r,j,c) for j in range(N))/den(pq)
        rhs+=sum((Pi(r,c,j)+s.I*delta*g(c,j))*sg[j]*T(pr,q,j,b) for j in range(N))/den(pr)
        assert s.cancel(lhs-rhs)==0,('hard Ward',N,b,c)
        # Contact cancellation is exact at finite original widths.
        split=-T(pq,r,b,c)/(den(r)*den(pq))+T(pr,q,c,b)/(den(q)*den(pr))
        split+=q[b]*(dot(p,r)*q[c]-dot(q,r)*p[c])/(den(q)*den(r)*den(pq))
        split-=r[c]*(dot(p,q)*r[b]-dot(q,r)*p[b])/(den(q)*den(r)*den(pr))
        assert s.cancel(lhs/(den(q)*den(r))-split)==0,('contact',N,b,c)
        count+=2
    return count

for N in (4,5,6):
    counts[f'finite_width_hard_and_contact_d{N}']=component_checks(N)
    print(f'PASS finite-width scalar Ward and descendant identities in d={N}', flush=True)

# Complete quadratic Wilson rule, with additive *ordered* widths.
a,b,rho1,rho2=s.symbols('a b rho1 rho2',real=True)
A=a+s.I*rho1;B=b+s.I*rho2;S=A+B
k1,k2=s.symbols('k1 k2') # any transverse component, identity is tensor-component independent
derivative=(k1+k2)/(S*B)-k2/(A*B)
assert s.factor(derivative-(k1/(S*B)-k2/(S*A)))==0
reverse=(k1+k2)/(S*A)-k1/(A*B)
assert s.factor(derivative+reverse)==0
# Coefficients of g_perp and of the R-vector, after k1_mu contraction.
ward_g=a/A
ward_R=-k1/B+a*derivative
assert s.factor(ward_g-(1-s.I*rho1/A))==0
assert s.factor(ward_R-(-(k1+k2)/S-s.I*rho1*derivative))==0
ward2_g=-b/B
ward2_R=k2/A+b*derivative
assert s.factor(ward2_g-(-1+s.I*rho2/B))==0
assert s.factor(ward2_R-((k1+k2)/S-s.I*rho2*derivative))==0
# Omitting the derivative piece fails the interior Ward identity generically.
wrong=s.factor((-k1/b)-(-(k1+k2)/(a+b)))
assert wrong!=0
counts['quadratic_B_ordered_identities']=7
print('PASS additive ordered-width quadratic B Ward identities; derivative omission detected',flush=True)

# Exact transverse projection vs leading coefficient, direct Cartesian contractions.
N=6;sg=[1]+[-1]*(N-1)
P=(1,0,0,0,0,1);Rvec=(s.Rational(1,2),0,0,0,0,-s.Rational(1,2))
x,xi,v,w=s.symbols('x xi v w');ks=s.symbols('K1:5');ms=s.symbols('M1:5')
K=(0,*ks,0);M=(0,*ms,0)
Q=tuple(x*P[i]+v*Rvec[i]+K[i] for i in range(N))
mm=tuple(xi*P[i]+w*Rvec[i]+M[i] for i in range(N))
dot=lambda p,q:sum(sg[i]*p[i]*q[i] for i in range(N))
for l,t in product(range(1,5),repeat=2):
    metric=-int(l==t)
    exact=dot(Q,mm)*metric-Q[t]*mm[l]
    diff=(xi*v+dot(K,M))*metric-M[l]*K[t]
    assert s.expand(exact-x*w*metric-diff)==0
counts['exact_projection_difference_components']=16
print('PASS exact off-shell minus leading coefficient, all d=6 transverse components',flush=True)

# Exact width-pinch endpoint integral; first mapped to compact real interval.
mp.mp.dps=65
eta=mp.mpf('0.27');rho=mp.mpf('0.037');nu=mp.mpf('1.4')
# w=rho*t/(1-t), positive half-line; then smooth cusp with t=s**(1/(1-eta)).
power=1/(1-eta)
def integrand(sv):
    if sv==0:return 2*power*rho**(-eta)*nu**eta
    if sv==1:return mp.mpf('0')
    t=sv**power
    z=t/(1-t)
    dt=power*sv**(power-1)
    return 2*nu**eta*rho**(-eta)*z**(-eta)/(1+z*z)*dt/(1-t)**2
numeric=mp.quad(integrand,[0,mp.mpf('.25'),mp.mpf('.75'),1])/(2*mp.pi)
exact=(nu/rho)**eta/(2*mp.cos(mp.pi*eta/2))
err=abs(numeric-exact)
assert err<mp.mpf('1e-45'),err
# A shifted cusp independently evaluated on three intervals. Compare Cauchy transform.
a0=mp.mpf('.61');rho=mp.mpf('.09');eta=mp.mpf('.31')
def Cauchy(c):return mp.pi*((-c)**(-eta)-c**(-eta))/mp.sin(mp.pi*eta)
# i rho/(w²+rho²) = [1/(w-i rho)-1/(w+i rho)]/2.
exact_shift=nu**eta*(Cauchy(1j*rho-a0)-Cauchy(-1j*rho-a0))/(4*mp.pi)
def shifted_t(t):
    # t=w-a0 is coordinate at the regulator cusp.
    return nu**eta*abs(t)**(-eta)*1j*rho/((t+a0)**2+rho**2)/(2*mp.pi)
shift_num=mp.quad(shifted_t,[-mp.inf,-a0,0,a0,mp.inf])
shift_err=abs(shift_num-exact_shift)
assert shift_err<mp.mpf('1e-40'),shift_err
counts['regulated_width_pinch_quadratures']=2
result={'scope':'Operator vertices and exact width-pinch master only; E_H is not evaluated here.',
        'checks':counts,'check_count':sum(counts.values()),
        'pinch_master_error':str(err),'shifted_cusp_error':str(shift_err),
        'mpmath_dps':mp.mp.dps,'elapsed_seconds':time.time()-start,
        'python':platform.python_version(),'sympy':s.__version__,'mpmath':mp.__version__,
        'archived_serialized_outputs_read':False,'status':'PASS'}
(OUT/'operator_checks.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
