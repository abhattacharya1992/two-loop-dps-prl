#!/usr/bin/env python3
"""Independent BMHV G-chart numerator and hatted transverse integrations.

Scope: preparatory tensor identities and explicitly defined transverse masters.
This is NOT an axial endpoint amplitude, subtraction or matching coefficient.
All conventions and algebra come from the newly written local Clifford module.
"""
from pathlib import Path
import contextlib
import io
import json
import sympy as s

with contextlib.redirect_stdout(io.StringIO()):
    import formal_axial_algebra as c

HERE=Path(__file__).resolve().parent
x,y=s.symbols('x y')
k1,k2,m1,m2,kh,mh,mt=s.symbols('k1 k2 m1 m2 k_hat_parallel m_hat_parallel m_hat_orthogonal')
e1,e2,f1,f2,A1,A2,B1,B2=s.symbols('e1 e2 f1 f2 A1 A2 B1 B2')

def transverse_slash(a,b):
    return c.add(c.scale(-a,c.gamma(1)),c.scale(-b,c.gamma(2)))

P=c.add(c.gamma(0),c.scale(-1,c.gamma(3)))
R=c.scale(s.Rational(1,2),c.add(c.gamma(0),c.gamma(3)))
ee=transverse_slash(e1,e2)
ff=transverse_slash(f1,f2)
AA=transverse_slash(A1,A2)
BB=transverse_slash(B1,B2)
kb=transverse_slash(k1,k2)
mb=transverse_slash(m1,m2)
khslash=c.scale(-kh,c.gamma(4))
mhslash=c.add(c.scale(-mh,c.gamma(4)),c.scale(-mt,c.gamma(5)))
kk=c.add(kb,khslash)
mm=c.add(mb,mhslash)

def JP(k):
    return c.add(c.scale(1-x,c.mul(k,ee,P)),c.scale(-x,c.mul(P,ee,k)))

def JR(m):
    return c.add(c.scale(1-y,c.mul(R,ff,m)),c.scale(-y,c.mul(m,ff,R)))

def trace(*factors):
    return s.factor(4*c.mul(*factors).get((),0))

assert c.equal(JP(khslash),c.mul(khslash,ee,P))
assert c.equal(JR(mhslash),c.scale(-1,c.mul(mhslash,ff,R)))
H=trace(ee,P,BB,ff,R,AA)
dot=lambda a,b: -sum(i*j for i,j in zip(a,b))
H_expected=4*(dot((A1,A2),(f1,f2))*dot((B1,B2),(e1,e2))
              +dot((A1,A2),(e1,e2))*dot((B1,B2),(f1,f2))
              -dot((A1,A2),(B1,B2))*dot((e1,e2),(f1,f2)))
assert s.simplify(H-H_expected)==0

Tvv=trace(JP(kk),BB,JR(mm),AA)
Tax=trace(JP(kk),BB,c.g5,JR(mm),AA,c.g5)
hat_lorentz_dot=-kh*mh
Delta=s.factor(Tax-Tvv)
assert s.simplify(Delta+2*hat_lorentz_dot*H)==0
assert trace(JP(khslash),BB,JR(mb),AA)==0
assert trace(JP(kb),BB,JR(mhslash),AA)==0
assert s.diff(Delta,x)==0 and s.diff(Delta,y)==0

# Spin projectors are a check of the same P.R=1 Clifford convention.
Pn=c.scale(s.Rational(1,2),c.mul(P,R))
Pnb=c.scale(s.Rational(1,2),c.mul(R,P))
assert c.equal(c.mul(Pn,Pn),Pn)
assert c.equal(c.mul(Pnb,Pnb),Pnb)
assert c.equal(c.add(Pn,Pnb),c.unit)
assert c.mul(Pn,Pnb)=={}

# Generic tensor convolution independently derived by Feynman parameters.
# q is physical, so qhat=0.  Hat Lorentz dot is minus the Euclidean contraction.
D,a,b,cc,q2=s.symbols('D a b c q2')
lam=a+b-D/2-1
Tpref=(q2**(-lam)/(4*s.pi)**(D/2)*s.gamma(lam)*s.gamma(D/2-a+1)
       *s.gamma(D/2-b+1)/(s.gamma(a)*s.gamma(b)*s.gamma(D-a-b+2)))
ell=a+b+cc-D-1
Spref=(q2**(-ell)/(4*s.pi)**D*s.gamma(ell)*s.gamma(D/2-a+1)
       *s.gamma(D/2-b+1)*s.gamma(D/2-cc)
       /(s.gamma(a)*s.gamma(b)*s.gamma(cc)*s.gamma(3*D/2-a-b-cc+2)))
# Check the sequential vector convolution cancellations symbolically.
B=b+cc-D/2
Vbc=((4*s.pi)**(-D/2)*s.gamma(B)*s.gamma(D/2-b+1)*s.gamma(D/2-cc)
     /(s.gamma(b)*s.gamma(cc)*s.gamma(D-b-cc+1)))
S_sequential=Vbc*Tpref.subs({b:B},simultaneous=True)
assert s.simplify(S_sequential/Spref)==1
T11=s.simplify(Tpref.subs({a:1,b:1}))
S111=s.simplify(Spref.subs({a:1,b:1,cc:1}))
S111_alternative=-(q2)**(D-2)*s.gamma(D/2)*s.gamma(3-D)*s.gamma(D/2-1)**2/(2*(4*s.pi)**D*s.gamma(3*D/2-1))
assert s.simplify(s.expand_func(S111/S111_alternative))==1

eps,Lmu,mu2,Hsym=s.symbols('eps L_mu mu2 H')
# One factor (e^gamma mu^2/4pi)^eps for each transverse integration.
T11_MS=(s.exp(s.EulerGamma*eps+Lmu*eps)/(4*s.pi)
        *s.gamma(eps)*s.gamma(1-eps)**2/s.gamma(2-2*eps))
S111_MS=(s.exp(2*s.EulerGamma*eps+2*Lmu*eps)/(4*s.pi)**2
         *s.gamma(2*eps)*s.gamma(1-eps)**2*s.gamma(-eps)/s.gamma(2-3*eps))
hat_dimension=-2*eps
hat_T11=hat_dimension*T11_MS/2
hat_S111=hat_dimension*S111_MS/2
Delta_T11=-2*Hsym*hat_T11
Delta_S111=-2*Hsym*hat_S111

# Expand normalized logarithms only after the Dhat contractions above.
log_T=(s.EulerGamma*eps+Lmu*eps+s.loggamma(1+eps)
       +2*s.loggamma(1-eps)-s.loggamma(1-2*eps)-s.log(1-2*eps))
log_S=(2*s.EulerGamma*eps+2*Lmu*eps+s.loggamma(1+2*eps)
       +3*s.loggamma(1-eps)-s.loggamma(1-3*eps)-s.log(1-3*eps))
norm_T=s.series(s.exp(s.series(log_T,eps,0,3).removeO()),eps,0,3).removeO()
norm_S=s.series(s.exp(s.series(log_S,eps,0,3).removeO()),eps,0,3).removeO()
Delta_T_series=s.expand(Hsym*norm_T/(2*s.pi))
Delta_S_series=s.expand(-Hsym*norm_S/(16*s.pi**2*eps))
assert s.simplify(Delta_T_series.coeff(eps,0)-Hsym/(2*s.pi))==0
assert s.simplify(Delta_S_series.coeff(eps,-1)+Hsym/(16*s.pi**2))==0
assert s.simplify(Delta_S_series.coeff(eps,0)+Hsym*(2*Lmu+3)/(16*s.pi**2))==0

out={
 'scope':'Actual BMHV numerator identity and transverse master integrations for the specified leading Glauber chart; no complete axial endpoint or overlap subtraction is claimed.',
 'external_vectors':'A,B,e,f,P,R physical; k,m full d transverse; P.R=1; khat.mhat is Lorentzian.',
 'JP_hat':'slash(khat)*slash(e)*slash(P)',
 'JR_hat':'-slash(mhat)*slash(f)*slash(R)',
 'H_trace':str(H),
 'H_covariant':'4*[(A.f)*(B.e)+(A.e)*(B.f)-(A.B)*(e.f)]',
 'Delta_AA_minus_VV':'-2*(khat.mhat)*H',
 'single_hat_terms':'Exactly zero in the trace; no integrated vanishing assumption.',
 'x_y_dependence_of_difference':'None',
 'checks':{'formal_clifford_JP_JR_hat_reduction':True,'H_trace_covariant_identity':True,
            'original_order_AA_minus_VV_identity':True,'single_hat_traces_zero':True,
            'x_y_independence':True,'spin_projectors':True,
            'sequential_sunset_convolution':True,'equivalent_S111_gamma_representations':True},
 'T_ab_definition':'integral d^D k/(2pi)^D k^i*(q-k)^j/[(k^2)^a*((q-k)^2)^b]',
 'T_ab_prefactor':str(Tpref),
 'T_ab_tensor':'Tpref*(-delta_ij/2 + (a+b-D/2-1)*q_i*q_j/q2)',
 'S_abc_definition':'integral d^D k d^D m/(2pi)^(2D) k^i*m^j/[(k^2)^a*(m^2)^b*((q-k-m)^2)^c]',
 'S_abc_prefactor':str(Spref),
 'S_abc_tensor':'Spref*(-delta_ij/2+(a+b+c-D-1)*q_i*q_j/q2)',
 'hat_contraction_before_expansion':'Lorentz-hat integral=(d-4)*prefactor/2; qhat=0; d-4=D-2. Delta_AA-VV=-(d-4)*H*prefactor.',
 'T11_MS_prefactor':str(T11_MS),
 'S111_MS_prefactor':str(S111_MS),
 'L_mu_definition':'log(mu^2/q2)',
 'Delta_T11_exact':str(Delta_T11),
 'Delta_S111_exact':str(Delta_S111),
 'Delta_T11_series_through_eps2':str(Delta_T_series)+' + O(eps^3)',
 'Delta_S111_series_through_eps1':str(Delta_S_series)+' + O(eps^2)',
 'one_loop_classification':'At eps^0 the isolated correction H/(2pi) is independent of q and therefore a transverse contact. Its O(eps) terms cannot be dropped before multiplication by other poles.',
 'sunset_pole_warning':'The massless S111 is meromorphic continuation, with no common UV/IR convergence domain at a=b=c=1 near D=2. The l=q-k-m soft face and UV subgraphs must be assigned using the original regulated graph and overlap forest. Its 1/eps pole is not labeled purely UV or automatically minimally subtracted here.',
 'finite_common_width_one_loop_hat':'(d-4)/2*(4pi)^(-D/2)*Gamma(1-D/2)*integral_0^1 dt [m_delta^2+t(1-t)q2]^(D/2-1); m_delta^2=-i*delta continued from Re(m_delta^2)>0.',
 'finite_common_width_sunset_hat':'(d-4)/2*(4pi)^(-D)*Gamma(2-D)*integral_simplex da db dc delta(1-a-b-c) c*U^(-D/2-1)*[m_delta^2+q2*a*b*c/U]^(D-2), U=a*b+a*c+b*c. Keep the original causal continuation, UV faces and actual graph-specific inherited widths.',
 'finite_width_scope':'The equal-transverse-mass formulas define separate check masters. Real endpoint residues may generate unequal rational multiples of the original delta. They cannot be replaced by this equal-mass master without deriving that map.',
 'missing':['Complete vector endpoint','Longitudinal/rapidity coefficients multiplying these masters','Original finite-delta to massless-sunset comparison','All nested soft/Glauber/ultrasoft overlaps','Local-current and EFT matrix-element insertions','Full physical/evanescent operator renormalization'],
 'endpoint_coefficients_assigned':False,
}
(HERE/'axial_glauber_tensor.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
print('PASS: formal BMHV leading-G tensor and integrated hatted one-/two-loop transverse masters, before epsilon expansion.')
