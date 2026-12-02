#!/usr/bin/env python3
"""Independent formal algebra and real quadrature checks of source operations."""
import sympy as s,mpmath as mp,json
from pathlib import Path
from formal_source import build_parameters
OUT=Path(__file__).resolve().parent
def main():
    a,b,c,tau=s.symbols('a b c tau',nonzero=True)
    M=s.Matrix([[a,-c],[-c,b]]);W=M.inv();g=s.Matrix([[0,1],[1,0]])
    e=s.Matrix([0,0,1,0]);v=s.Matrix([0,W[0,1],0,W[1,1]])
    H=s.I*s.kronecker_product(M,g)-tau*e*e.T
    Hinv=-s.I*s.kronecker_product(W,g)-tau*v*v.T
    assert all(s.factor(x)==0 for x in H*Hinv-s.eye(4))
    results={'finite_original_Abel_inverse_residual':'zero 4x4 matrix','covariance':'i W_ij g/2 + tau W_i2 W_j2 R R/2'}
    common={'p':s.Rational(1,3),'r':s.Rational(2,5),'ell':s.Rational(3,7),'m':s.Rational(4,9),'r2':s.Rational(5,11)}
    x=s.Rational(2,7);y=s.Rational(3,8)
    checks={}
    for name,source,hard in [('qh','Q1','h'),('barh','bar','h'),('gh','S','h'),('qQ','Q1','Q2'),('barQ','bar','Q2'),('gQ','S','Q2')]:
        ws=dict(common);ws[source]=s.Rational(6,13);ws[hard]=s.Rational(7,15)
        p=build_parameters(ws,x,y,s.Rational(1,17),-5);ag=p['aggregate'];sp,sr,sl,sm,sr2,sh,sQ,sbar,sS=[ag[k] for k in ['p','r','ell','m','r2','h','Q','bar','S']]
        A0=sp+sbar;B0=sr+sQ;C0=sl+sS;h=sh;m=sm+sr2;a=A0+B0+h+m;b=B0+m;c1=A0+h;UU=p['U']
        c0=x*sp-(1-x)*sr+x*sQ-(1-x)*sbar;e0=-(1-x)*sr+x*sQ-sS;f=2*y*(sh+sm)-2*(1-y)*sr2;g1=2*y*sh
        G=b*c0-a*e0;V=(h+m)*(A0*B0+A0*C0+B0*C0)+h*m*(A0+B0)
        C=(f*(C0*c0+c1*e0)+g1*G)/UU
        r1=s.factor(p['z0']-G/UU);r2=s.factor(p['phase']-C-V*(-5)/UU)
        B0long=g1-f*c1/a+2*(UU/a)*(G/UU)
        r3=s.factor(p['B']-B0long-2*s.I*p['tau']*p['z0'])
        assert r1==r2==r3==0,(name,r1,r2,r3)
        checks[name]={'z0_residual':str(r1),'phase_residual':str(r2),'Btau_residual':str(r3),'N':len(ws)}
    results['QT13_agreement']=checks
    mp.mp.dps=45;eta=mp.mpf('0.4');AA=mp.mpc('0.9','-1.1');BB=mp.mpc('0.4','0.2')
    quad=[]
    for n in range(7):
        if n%2==0:
            aa=(eta+n)/2;closed=mp.gamma(aa)*AA**(-aa)*mp.hyp1f1(aa,mp.mpf('0.5'),-BB**2/(4*AA))
        else:
            aa=(eta+n+1)/2;closed=1j*BB*mp.gamma(aa)*AA**(-aa)*mp.hyp1f1(aa,mp.mpf('1.5'),-BB**2/(4*AA))
        # t=r^(1/eta) removes the integrable cusp exactly.
        def integrand(r):
            if r==0:return 2/eta if n==0 else 0
            tt=r**(1/eta)
            return tt**n*mp.exp(-AA*tt**2)*(mp.exp(1j*BB*tt)+(-1)**n*mp.exp(-1j*BB*tt))/eta
        integral=mp.quad(integrand,[0,mp.mpf('0.5'),1,mp.mpf('1.5'),2,3,4])
        err=abs(integral-closed)/max(1,abs(closed));assert err<mp.mpf('1e-38'),(n,err)
        quad.append({'n':n,'relative_error':mp.nstr(err,8)})
    results['real_Fourier_moment_quadrature']=quad
    Dp,Dr,Dl,Dm,Dr2,Drho,DQ,Dh,delta,Cp,Cm,C0=s.symbols('Dp Dr Dl Dm Dr2 Drho DQ Dh delta Cp Cm C0')
    B=Dp*Dr*Dl*Dm*Dr2*Drho
    original=(-(Dp-s.I*delta)*Cp/DQ+(Dm-s.I*delta)*Cm/Dh+s.I*delta*(1/Dh-1/DQ)*C0)/B
    daughters=-Cp/(Dr*Dl*Dm*Dr2*Drho*DQ)+Cm/(Dp*Dr*Dl*Dr2*Drho*Dh)+s.I*delta*(Cp/(B*DQ)-Cm/(B*Dh)+C0/(B*Dh)-C0/(B*DQ))
    assert s.factor(original-daughters)==0
    results['finite_width_hard_contact_residual']='0'
    (OUT/'source_checks_results.json').write_text(json.dumps(results,indent=2))
    print(json.dumps(results,indent=2))
if __name__=='__main__':main()
