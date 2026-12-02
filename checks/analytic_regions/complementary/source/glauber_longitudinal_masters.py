#!/usr/bin/env python3
"""New causal four-longitudinal integrals for the actual soft-gluon chart.

The numerator reductions are supplied separately. This module evaluates the
constant-in-energy tensor coefficients after those reductions. It compares
the direct real-axis Cauchy integral, positive-Fourier-parameter Laplace
integral, and closed Gamma-function result. No matching value is input.
"""
from pathlib import Path
import json
import mpmath as m
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
m.mp.dps=65
results={}
def record(name,x,y,tol='1e-40'):
    err=abs(x-y)/max(1,abs(x),abs(y))
    assert err<m.mpf(tol),(name,x,y,err)
    results[name]={'first':m.nstr(x,48),'second':m.nstr(y,48),'relative_error':m.nstr(err,10),'tolerance':tol}
    print(name,'PASS',m.nstr(err,7),flush=True)

# Derive the parameter support and exponent, rather than read archived data.
x,y,sp,sk,sm,sn,h,sq,sb,ss,k=s.symbols('x y sp sk sm sn h sq sb ss k',real=True)
A,B,C,E,H=s.symbols('A B C E H')
equations=[2*y*h+k,2*x*sp-2*(1-x)*sb+2*ss+k,
           -2*(1-x)*sk+2*x*sq-2*ss-k,-2*y*sm+2*(1-y)*sn-2*y*h]
sol=s.solve(equations,[k,sp,sk,sn],dict=True)[0]
expected={k:-2*y*h,sp:((1-x)*sb-ss+y*h)/x,
          sk:(x*sq-ss+y*h)/(1-x),sn:y*(sm+h)/(1-y)}
assert all(s.simplify(sol[v]-expected[v])==0 for v in expected)
jac=s.factor(s.det(s.Matrix(equations).jacobian([k,sp,sk,sn])))
assert s.simplify(abs(jac.subs({x:s.Rational(2,5),y:s.Rational(3,5)}))-
                  (8*x*(1-x)*(1-y)).subs({x:s.Rational(2,5),y:s.Rational(3,5)}))==0
phase=A*(sp+sb)+C*(sk+sq)+E*(sm+sn)+H*h+B*ss
phase=s.factor(phase.subs(sol))
Om0=H+y*(A/x+C/(1-x)+E/(1-y)); DD=B-A/x-C/(1-x)
target=Om0*h+E*sm/(1-y)+A*sb/x+C*sq/(1-x)+DD*ss
assert s.simplify(phase-target)==0
Om1=s.factor(Om0+y*DD)
assert s.simplify(Om1-(H+y*(B+E/(1-y))))==0
results['parameter_derivation']={'solutions':{str(v):str(sol[v]) for v in sol},
 'absolute_jacobian':'8*x*(1-x)*(1-y)', 'phase':str(target),
 'S31_support':'0 <= ss <= y*h; h,sm >= 0; source12 sq>=0; source23 sb>=0',
 'Omega0':str(Om0),'Omega1':str(Om1),'D':str(DD)}

# Finite original quadratic widths and independent Wilson path damping.
xv=m.mpf('.43');yv=m.mpf('.61');eta=m.mpf('.37');nu=m.mpf('1.27')
delta=m.mpf('.19');zeta=m.mpf('.13')
Av=m.mpf('.72')-1j*delta; Bv=m.mpf('.91')-1j*delta
Cv=m.mpf('1.13')-1j*delta; Ev=m.mpf('.83')-1j*delta
Hv=m.mpf('1.31')-1j*delta
Dv=Bv-Av/xv-Cv/(1-xv)
omH0=Hv+yv*(Av/xv+Cv/(1-xv)+Ev/(1-yv))
omH1=Hv+yv*(Bv+Ev/(1-yv))
omW0=yv*(Av/xv+Cv/(1-xv))-2j*yv*zeta
omW1=yv*Bv-2j*yv*zeta
ceta=m.gamma(1-eta)*m.sin(m.pi*eta/2)/m.pi
P=nu**eta*(2*yv)**(eta-1)/(16*xv*(1-xv)*Ev*Bv*m.cos(m.pi*eta/2))
def power(om):return (1j*om)**(-eta)
def closed(kind,om0,om1):
    if kind=='12':return -(1-xv)/Cv*P*power(om0)
    if kind=='23':return -xv/Av*P*power(om0)
    if kind=='31':return -P*(power(om0)-power(om1))/Dv
    raise ValueError(kind)
def real_axis(kind,om0,om1):
    c0=om0/(2*yv);c1=om1/(2*yv)
    if kind=='12': pref=-1j*nu**eta/(16*xv*yv*Ev*Bv*Cv); f=lambda w:1/(w-c0)
    elif kind=='23':pref=-1j*nu**eta/(16*yv*(1-xv)*Ev*Bv*Av);f=lambda w:1/(w-c0)
    else:pref=1j*nu**eta/(32*xv*yv*(1-xv)*Ev*Bv);f=lambda w:1/((w-c0)*(w-c1))
    return pref*m.quad(lambda t:t**(-eta)*(f(t)+f(-t)),[0,m.mpf('.03'),m.mpf('.3'),1,3,10,50,m.inf])/(2*m.pi)
def laplace(kind,om0,om1):
    pref=nu**eta*ceta*(2*yv)**(eta-1)/(8*xv*(1-xv)*Ev*Bv)
    f=lambda h:h**(eta-1)*m.exp(-1j*om0*h)
    if kind=='12': pref*=-(1-xv)/Cv
    elif kind=='23':pref*=-xv/Av
    else:f=lambda h:h**(eta-1)*(m.exp(-1j*om0*h)-m.exp(-1j*om1*h))/(-Dv)
    return pref*m.quad(f,[0,m.mpf('.05'),m.mpf('.2'),1,4,12,40,m.inf])
for mode,o0,o1 in [('hard',omH0,omH1),('Wilson',omW0,omW1)]:
 for kind in ['12','23','31']:
    val=closed(kind,o0,o1)
    record(mode+'_'+kind+'_real_axis',val,real_axis(kind,o0,o1),'1e-35')
    record(mode+'_'+kind+'_Laplace',val,laplace(kind,o0,o1),'1e-23')

# An actual divided difference, not independently assigned slope prescriptions.
for o0 in [omH0,omW0]:
    diff=lambda dd:(power(o0)-power(o0+yv*dd))/dd
    limiting=eta*yv*power(o0)/o0
    record('repeated_pole_'+str(o0),limiting,diff(m.mpf('1e-25')),'1e-23')

# Eta-linear hard-minus-Wilson coefficients. No declaration about the complete
# endpoint-family remainder is made; the chart zero needs the convergence proof.
P0=1/(32*xv*yv*(1-xv)*Ev*Bv)
slopes={
 '12':-(1-xv)/Cv*P0*(m.log(1j*omW0)-m.log(1j*omH0)),
 '23':-xv/Av*P0*(m.log(1j*omW0)-m.log(1j*omH0)),
 '31':-P0/Dv*(m.log(1j*omH1)-m.log(1j*omH0)-m.log(1j*omW1)+m.log(1j*omW0))}
for kind in slopes:
    def delta_at(ee):
        pp=nu**ee*(2*yv)**(ee-1)/(16*xv*(1-xv)*Ev*Bv*m.cos(m.pi*ee/2))
        f=lambda om:(1j*om)**(-ee)
        if kind=='12':return -(1-xv)/Cv*pp*(f(omH0)-f(omW0))
        if kind=='23':return -xv/Av*pp*(f(omH0)-f(omW0))
        return -pp/Dv*(f(omH0)-f(omH1)-f(omW0)+f(omW1))
    record('eta_derivative_'+kind,slopes[kind],m.diff(delta_at,0),'1e-40')
results['scope']='Actual four-longitudinal energy-independent tensor masters; all-R virtual support; no frozen opposite fraction; eta limit at fixed original widths must be combined with the stated transverse/overlap proof.'
results['status']='PASS'
(OUT/'glauber_longitudinal_masters.json').write_text(json.dumps(results,indent=2)+'\n')
print('All four-longitudinal master checks passed.',flush=True)

