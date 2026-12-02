#!/usr/bin/env python3
"""Independent generic-x W integral and full-D open angular tensor reduction.

No scalar-channel input and no fitted component.  All angular tensor claims
are covariant in the open transverse indices.  Real quadratures check the
independently derived closed formulas.
"""
from pathlib import Path
import sympy as s
import mpmath as mp
import json,time

OUT=Path(__file__).resolve().parent.parent/'results'
OUT.mkdir(parents=True,exist_ok=True)

def J_minus_p(p,c):
    return -mp.pi*((-c)**p-c**p)/mp.sin(mp.pi*p)
def Jprime_minus_p(p,c):
    return mp.pi*p*((-c)**(p-1)+c**(p-1))/mp.sin(mp.pi*p)
def F_closed(p,C,x,lam):
    b=1-x;w0=x/lam**2;aC=-C/(2*b);bC=C/(2*x)
    return -lam**(2*p)/(2*mp.pi)*(b/(2*C**2)*(J_minus_p(p,aC-w0)-J_minus_p(p,bC-w0))+Jprime_minus_p(p,bC-w0)/(4*x*C))
def F_real_quad(p,C,x,lam):
    b=1-x;w0=x/lam**2
    def R(w):return 1/((-2*b*w-C)*(2*x*w-C)**2)
    def f(t):
        if t==0:return 0
        return lam**(2*p)*t**p*(R(w0+t)+R(w0-t))/(2*mp.pi)
    return mp.quad(f,[0,mp.mpf('0.3'),1,3,10,30,mp.inf])

def angular_quad(D,k,Q,delta,n):
    alpha=(D-1)/2
    # Beta(alpha,alpha) measure, with both endpoint singularities removed.
    pref=mp.mpf('0.5')**alpha/(alpha*mp.beta(alpha,alpha))
    def f(r):
        u=mp.mpf('0.5')*r**(1/alpha)
        z=1-2*u
        Eplus=k*k+Q*Q-2*k*Q*z-1j*delta
        Eminus=k*k+Q*Q+2*k*Q*z-1j*delta
        return pref*(1-u)**(alpha-1)*(z**n/Eplus+(-z)**n/Eminus)
    return mp.quad(f,[0,mp.mpf('0.3'),mp.mpf('0.8'),1])

def main():
    t0=time.time();results={}
    # Generic-x, common-width partial fractions, including the repeated pole.
    W,C,x=s.symbols('W C x',nonzero=True);b=1-x
    aC=-C/(2*b);bC=C/(2*x)
    original=1/((-2*b*W-C)*(2*x*W-C)**2)
    reduced=-(b/(2*C**2)*(1/(W-aC)-1/(W-bC))+1/(4*x*C*(W-bC)**2))
    residual=s.factor(original-reduced);assert residual==0
    results['W_partial_fraction_residual']=str(residual)
    results['absolute_convergence_strip']='-1 < Re p < 2; individual J expressions are continued from -1 < Re p < 0 only after combining the exact partial fractions.'
    # Laurent expansion at the coalescing W=0 pole cluster.  The two J
    # boundary constants retain their different original half-planes.
    p,lam,w0=s.symbols('p lam w0',positive=True)
    Aplus=-s.tan(s.pi*p/2)+s.I;Aminus=-s.tan(s.pi*p/2)-s.I
    up=w0**p*(1+p*C/(2*b*w0)+p*(p-1)*C**2/(8*b**2*w0**2))
    down=w0**p*(1-p*C/(2*x*w0)+p*(p-1)*C**2/(8*x**2*w0**2))
    deriv=-p*w0**(p-1)*(1-(p-1)*C/(2*x*w0))
    approximation=-lam**(2*p)/2*(b/(2*C**2)*(Aplus*up-Aminus*down)+Aminus*deriv/(4*x*C))
    cminus2=s.simplify(s.expand(approximation*C**2).subs(C,0))
    cminus1=s.simplify(s.diff(s.expand(approximation*C**2),C).subs(C,0))
    assert s.simplify(cminus2+s.I*b*lam**(2*p)*w0**p/2)==0
    assert s.simplify(cminus1+s.I*p*lam**(2*p)*w0**(p-1)/4)==0
    results['small_C']={'C^-2':'-i (1-x) x^p/2','C^-1':'-i p lambda^2 x^(p-1)/4','general_shifted_function':'For the original shifted tadpole G(W), the local-pole terms are -i(1-x)G(0)/(2 C^2)+i Gprime(0)/(4 C). The leading K-soft subtraction keeps the full original G(0)=I_d(x,-i delta).'}
    # The apparent individual J pole at p=1 cancels in the full W expression.
    ca,cb=s.symbols('ca cb')
    residue=s.factor(b/(2*C**2)*(aC-bC)+1/(4*x*C))
    assert residue==0
    results['p_equals_one_pole_cancellation']=str(residue)
    print('Exact W partial fractions, common-pole expansion, and p=1 cancellation passed.',flush=True)
    mp.mp.dps=50
    Wchecks=[]
    samples=[('2/7','6/5','3/5','7/5','3/5'),('3/8','13/10','4/7','3/2','1/4'),('2/3','1/5','5/6','4/3','2/5')]
    for xx,pp,ll,cc,dd in samples:
        xx=mp.mpf(xx);pp=mp.mpf(pp);ll=mp.mpf(ll);CC=mp.mpc(mp.mpf(cc),-mp.mpf(dd))
        closed=F_closed(pp,CC,xx,ll);quad=F_real_quad(pp,CC,xx,ll)
        err=abs(closed-quad)/max(1,abs(closed))
        assert err<mp.mpf('1e-38'),(xx,pp,err)
        Wchecks.append({'x':str(xx),'p':str(pp),'lambda':str(ll),'C':str(CC),'relative_error':mp.nstr(err,10)})
    results['W_real_quadrature']=Wchecks
    print('Three generic-x W quadratures passed.',flush=True)
    # Full angular tensor H_ij=<K_i(q-K)_j/E>, not a selected polarization.
    D,k,Q,m2=s.symbols('D k Q m2',positive=True)
    E0=Q**2+m2;a=E0+k**2;B=2*k*Q
    z=B**2/a**2
    A0_series=s.series((1+s.Rational(1,1)*s.Rational(1,2)/(D/2)*z+s.Rational(1,2)*s.Rational(3,2)/((D/2)*(D/2+1))*z**2)/a,k,0,6).removeO()
    A1=(a*A0_series-1)/B;A2=a*(a*A0_series-1)/B**2
    hdelta=-k**2*(A0_series-A2)/(D-1)
    hnn=k*Q*A1-k**2*A2-hdelta
    hdelta2=s.expand(s.series(hdelta,k,0,4).removeO()).coeff(k,2)
    hnn2=s.expand(s.series(hnn,k,0,4).removeO()).coeff(k,2)
    assert s.factor(hdelta2+1/(D*E0))==0
    assert s.factor(hnn2-2*Q**2/(D*E0**2))==0
    results['angular_formulas']={
      'A0':'1/a * 2F1(1/2,1;D/2;B^2/a^2), a=k^2+q^2-i delta, B=2k|q|',
      'A1':'(a A0-1)/B', 'A2':'a(a A0-1)/B^2',
      'H_delta':'-k^2(A0-A2)/(D-1)',
      'H_nn':'k |q| A1-k^2 A2-H_delta',
      'full_tensor':'<K_i(q-K)_j/E>=H_delta delta_ij+H_nn q_i q_j/q^2',
      'actual_quark_tensor':'<T(K,q-K)/E>=H_delta T_delta+H_nn T(q,q)/q^2',
      'small_k_even':'k^2/D [-T_delta/(q^2-i delta)+2 T(q,q)/(q^2-i delta)^2]+O(k^4)',
      'small_k_odd':'K_i q_j/(q^2-i delta); it integrates to zero against the radial C and original shifted W/tadpole factor.',
    }
    angular=[]
    for DD,kk,QQ,dd in [('6/5','1/5','7/6','2/5'),('5/4','7/6','7/6','1/3'),('13/10','9/5','4/5','1/4')]:
        DD,kk,QQ,dd=map(mp.mpf,(DD,kk,QQ,dd));aa=kk**2+QQ**2-1j*dd;BB=2*kk*QQ
        av0=mp.hyp2f1(mp.mpf('0.5'),1,DD/2,BB**2/aa**2)/aa
        av1=(aa*av0-1)/BB;av2=aa*(aa*av0-1)/BB**2
        errs=[]
        for n,closed in enumerate([av0,av1,av2]):
            quad=angular_quad(DD,kk,QQ,dd,n);err=abs(quad-closed)/max(1,abs(closed));assert err<mp.mpf('1e-38'),(DD,n,err);errs.append(mp.nstr(err,10))
        angular.append({'D':str(DD),'k':str(kk),'Q':str(QQ),'delta':str(dd),'A0_A1_A2_relative_errors':errs})
    results['angular_real_quadrature']=angular
    print('Full-D angular moments and symbolic small-k tensor coefficient passed.',flush=True)
    # Exact homogeneous soft overlap, all original complex-mass phases retained.
    DD=mp.mpf('6/5');delta=mp.mpf('2/5');mass2=-1j*delta
    omega=2*mp.pi**(DD/2)/mp.gamma(DD/2)
    radial=omega/(2*mp.pi)**DD*mp.quad(lambda kk:kk**(DD+1)/(kk*kk+mass2)**2,[0,mp.mpf('0.5'),1,3,10,mp.inf])
    gamma=DD/2/(4*mp.pi)**(DD/2)*mp.gamma(1-DD/2)*mass2**(DD/2-1)
    err=abs(radial-gamma)/max(1,abs(gamma));assert err<mp.mpf('1e-32'),err
    results['homogeneous_overlap']={
      'tensor_integral':'(4pi)^(-D/2) Gamma(1-D/2) (-i delta)^(D/2-1) [-delta_ij/(2 E0)+q_i q_j/E0^2], E0=q^2-i delta',
      'actual_T_integral':'(4pi)^(-D/2) Gamma(1-D/2) (-i delta)^(D/2-1) [-T_delta/(2 E0)+T(q,q)/E0^2]',
      'full_shifted_tadpole_coefficient':'Multiply by -i(1-x) I_d(x,-i delta)/2 for the leading original W-pole cluster; do not replace I_d by its massless branch before assigning this overlap.',
      'radial_relative_error':mp.nstr(err,10),
    }
    results['common_strip']={
      'D':'1 < Re D < 4/3', 'epsilon':'1/3 < Re epsilon < 1/2',
      'p':'p=D-eta; choose eta near 0 so Re p>1 and 3 Re D-2 Re eta<4',
      'K0_after_subtraction_radial_power':'D-1 (bounded angular integrand)',
      'K0_unaveraged_radial_power':'D-2 after subtracting both the odd linear and quadratic Taylor terms. The odd subtraction integrates exactly to zero at finite delta.',
      'full_Taylor_subtraction':'Multiply Fsoft by K_i q_j/E0 - K_i K_j/E0 + 2 K_i q_j (K.q)/E0^2. The linear odd term is retained until its exact finite-width angular integral is taken.',
      'K_equals_q_absolute_local_radial_power':'D-2',
      'large_K_radial_power':'3D-2eta-5',
      'subtraction_large_K_radial_power':'D-3',
      'W_threshold':'F_p and its repeated-pole contribution are locally bounded because Re p>1; logarithmic eta derivatives remain bounded there.',
      'eta_conclusion':'After subtracting the full leading K-soft term, dominated holomorphy in eta near 0 gives no compensating 1/eta pole in this massless reduced chart. This does not assign the complete full-family remainder.',
    }
    results['elapsed_seconds']=time.time()-t0
    (OUT/'quark_residual_extension.json').write_text(json.dumps(results,indent=2))
    print('Homogeneous finite-width overlap checked. Common-strip proof recorded; no global matching claim.',flush=True)

if __name__=='__main__':main()
