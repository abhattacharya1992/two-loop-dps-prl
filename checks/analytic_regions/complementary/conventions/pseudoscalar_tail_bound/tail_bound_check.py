#!/usr/bin/env python3
"""Independent integrated-bound audit of the subtracted outer tail.

The actual bilinear tensor is recorded from the fresh open-tensor
calculation, not inferred from an endpoint. No project files or archived
results are read. This is not the boundary of the original covariant graph.
"""
from pathlib import Path
import json
import sympy as s
import mpmath as m

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'; OUT.mkdir(parents=True,exist_ok=True)
m.mp.dps=65
checks={}

def symbolic(name,lhs,rhs=0):
    residual=s.simplify(s.expand_func((lhs-rhs).rewrite(s.gamma)))
    assert residual==0,(name,residual)
    checks[name]={'status':'PASS','residual':str(residual)}
    print(name,'PASS',flush=True)

def numeric(name,lhs,rhs,tol='1e-35'):
    err=abs(lhs-rhs)/max(1,abs(lhs),abs(rhs))
    assert err<m.mpf(tol),(name,lhs,rhs,err)
    checks[name]={'status':'PASS','relative_error':m.nstr(err,14),'tolerance':tol}
    print(name,'PASS',m.nstr(err,8),flush=True)

h,y=s.symbols('h y',positive=True)
D,ep,theta=s.symbols('D epsilon theta',positive=True)
k,l,Q=s.symbols('k l Q',positive=True)
u,v,w=s.symbols('u v w',real=True)
eef,eqfq=s.symbols('Euclidean_e_dot_f e_q_f_q')
cc=h+y-2*h*y
beta=(h-y)**2+2*h*(1-h)*y*(1-y)
symbolic('actual_source_and_k_propagator_normalization',
         s.I*(-8*y*(1-h))*(-1/(2*(1-h)))/(16*s.pi*y),s.I/(4*s.pi))

# This polynomial preserves the barred physical tensor, independently of
# the full D-dimensional denominator invariants.
a1,a2,b1,b2,e1,e2,f1,f2=s.symbols('a1 a2 b1 b2 e1 e2 f1 f2')
# e_i,f_i are Euclidean physical components: (e.f)_M=-(e_E.f_E).
# The two mixed Minkowski contractions contribute two minus signs.
F=-cc*(e1*f1+e2*f2)*(a1*b1+a2*b2)+(beta+1-cc)*(e1*a1+e2*a2)*(f1*b1+f2*b2)+(cc-1)*(e1*b1+e2*b2)*(f1*a1+f2*a2)
symbolic('actual_tensor_A_corner_zero',F.subs({a1:0,a2:0}))
symbolic('actual_tensor_E_corner_zero',F.subs({b1:0,b2:0}))
scale_a,scale_b=s.symbols('scale_a scale_b')
symbolic('actual_tensor_exact_bilinearity',
         F.subs({a1:scale_a*a1,a2:scale_a*a2,b1:scale_b*b1,b2:scale_b*b2},simultaneous=True),scale_a*scale_b*F)

# Endpoint-subtracted continuation of the formerly nonintegrable Gram
# azimuth.  Its constant, odd, and quadratic moments are evaluated before
# retaining the two positive polar weights, which require only D>1.
ND=s.gamma((D-1)/2)/(s.sqrt(s.pi)*s.gamma((D-2)/2))
symbolic('angular_constant_moment',ND*s.beta(s.Rational(1,2),(D-2)/2),1)
symbolic('angular_quadratic_moment_from_convergent_side',
         ND*s.beta(s.Rational(3,2),(D-2)/2),1/(D-1))
symbolic('endpoint_subtracted_quadratic_moment',
         1-ND*s.beta(s.Rational(1,2),D/2),1/(D-1))
symbolic('endpoint_subtracted_fourth_moment',
         1-ND*(s.beta(s.Rational(1,2),D/2)+s.beta(s.Rational(3,2),D/2)),
         3/((D-1)*(D+1)))
dv=m.mpf('1.6')
nd=m.gamma((dv-1)/2)/(m.sqrt(m.pi)*m.gamma((dv-2)/2))
# For g=.7+.3*w+w², subtract its endpoint interpolant 1.7+.3*w.
continued=m.mpf('1.7')-nd*m.quad(lambda z:(1-z*z)**((dv-2)/2),[-1,0,1])
numeric('endpoint_subtracted_azimuth_below_D_two',continued,m.mpf('.7')+1/(dv-1),'1e-45')

# Conditional L first moment, followed by the physical K second moment.
K1=k*v; K2=k*s.sqrt(1-v*v)*w
F_K=F.subs({a1:K1,a2:K2,b1:K1-Q,b2:K2},simultaneous=True).expand()
poly=s.Poly(F_K,w)
Favg=poly.coeff_monomial(1)+poly.coeff_monomial(w*w)/(D-1)
X=k*k*v*v-k*Q*v
Y=k*k*(1-v*v)/(D-1)
target=-cc*(e1*f1+e2*f2)*(X+Y)+beta*(e1*f1*X+e2*f2*Y)
symbolic('full_barred_K_angular_tensor',Favg,target)
bq=s.symbols('bar_q_squared_over_q_squared')
bar_KK=k*k*(v*v*bq+(1-v*v)*(2-bq)/(D-1))
hat_KK=k*k*(v*v*(1-bq)+(1-v*v)*(D-3+bq)/(D-1))
symbolic('independent_barred_and_hat_trace_sum',bar_KK+hat_KK,k*k)
symbolic('generic_barred_K_q_moment',bar_KK-k*Q*v*bq,bq*X+(2-bq)*Y)
symbolic('conditional_L_linear_moment',
         (k-l*u)**2+l*l*(1-u*u),k*k+l*l-2*k*l*u)
r2=k*k+Q*Q-2*k*Q*v
symbolic('averaged_longitudinal_tensor_bound_identity',
         k*k*r2-X*X,k*k*((1-v*v)*(k*v-Q)**2+k*k*(1-v*v)))
symbolic('averaged_transverse_tensor_bound_identity',
         k*k*r2-(k*k*(1-v*v))**2,
         k*k*((k*v-Q)**2+k*k*(1-v*v)*v*v))

# Exact causal geometry of z and 1-z.
kk,ll,delta=s.symbols('K_squared L_squared delta',nonnegative=True)
M=h*kk+(1-h)*ll
zsym=h*(kk-s.I*delta)/(M-s.I*delta)
symbolic('causal_z_real_and_imaginary_parts',zsym,
         h*(kk*M+delta**2)/(M**2+delta**2)+s.I*h*delta*(kk-M)/(M**2+delta**2))
symbolic('causal_z_unit_disk_margin',M*M+delta*delta-h*h*(kk*kk+delta*delta),
         2*h*(1-h)*kk*ll+(1-h)**2*ll*ll+(1-h*h)*delta*delta)
symbolic('causal_one_minus_z_identity',1-zsym,(1-h)*(ll-s.I*delta)/(M-s.I*delta))

def B(z,eta):
    if eta==0:return m.mpc(0)
    return (-m.digamma(1+eta)-m.euler+1/eta-m.pi*z**eta/m.sin(m.pi*eta)
            -z/(1-eta)*m.hyp2f1(1,1-eta,2-eta,z)
            +m.log(z)-m.log(1-z)+m.pi*m.tan(m.pi*eta/2))
def I(z,eta):
    return z**(1-eta)*m.quad(lambda t:t**(-eta)/(1-z*t),[0,m.mpf('.5'),1])
def dB(z,eta):
    return (1-z**eta)/z-z**(eta-1)*(eta*m.pi/m.sin(m.pi*eta)-1+eta*I(z,eta))
def b1(z):return m.pi**2/6-m.polylog(2,z)-m.log(z)**2/2

for j,(kv,lv,dd,eta) in enumerate([
        (m.mpf('.3'),m.mpf('1.7'),m.mpf('.19'),m.mpf('.13')),
        (m.mpf('1.7'),m.mpf('.3'),m.mpf('.19'),-m.mpf('.17')),
        (m.mpf('.03'),m.mpf('2.1'),m.mpf('.7'),m.mpf('.11')+m.j*m.mpf('.07'))]):
    hv=m.mpf('.41')
    zz=hv*(kv-m.j*dd)/(hv*kv+(1-hv)*lv-m.j*dd)
    assert 0<m.re(zz)<1 and abs(zz)<1 and abs(1-zz)<1
    numeric(f'hypergeometric_integral_identity_{j}',
            zz/(1-eta)*m.hyp2f1(1,1-eta,2-eta,zz),zz**eta*I(zz,eta),'1e-45')
    numeric(f'exact_B_z_derivative_{j}',m.diff(lambda z:B(z,eta),zz),dB(zz,eta),'1e-40')
    de=m.mpf('1e-15')
    numeric(f'B_eta_linear_coefficient_{j}',(B(zz,de)-B(zz,-de))/(2*de),b1(zz),'1e-27')
    at_one=(-m.digamma(1+eta)+m.digamma(1-eta)+1/eta-m.pi/m.sin(m.pi*eta)+m.pi*m.tan(m.pi*eta/2))
    numeric(f'B_at_one_reflection_identity_{j}',at_one,0,'1e-50')

# Exact radial primitives underlying the sector bounds. Logarithms are
# their derivatives in the strict positive exponent margins.
R=s.symbols('R',positive=True)
soft_low=R**(2*D-3)/((D-2*theta)*(2*D-3))
symbolic('nested_K_soft_radial_primitive',s.diff(soft_low,R),R**(D-4+2*theta)*R**(D-2*theta)/(D-2*theta))
soft_high=R**(2*D-3)/(D*(2*D-3))
symbolic('nested_L_soft_radial_primitive',s.diff(soft_high,R),R**(D-4)*R**D/D)
symbolic('simultaneous_soft_margin',2*(2-2*ep)-3,1-4*ep)
symbolic('simultaneous_UV_margin',4-2*(2-2*ep),4*ep)
symbolic('hierarchical_UV_angular_margin',(2-2*ep)-1-2*theta,1-2*ep-2*theta)

# Separate continuation clarification for the earlier G/(1-T_L)G masters.
# Only their actual positive quadratic structure is used, not an amplitude
# or an endpoint. These identities remove the third-vector Gram angle.
wa,wb,wh,Ksq,qsq,Kq=s.symbols('w_A w_B w_H K_squared q_squared K_dot_q',nonnegative=True)
alpha=wa+wb+wh
V2=(wa+wh)**2*Ksq+wh**2*qsq-2*wh*(wa+wh)*Kq
constant=(wa+wh)*Ksq+wh*qsq-2*wh*Kq
positive_remainder=(wa*wb*Ksq+wb*wh*(Ksq+qsq-2*Kq)+wa*wh*qsq)/alpha
symbolic('earlier_G_one_axis_completion_of_square',constant-V2/alpha,positive_remainder)
j1,j2,V1,V2c=s.symbols('j1 j2 V1 V2')
generating=s.exp((j1*V1+j2*V2c)/alpha+(j1*j1+j2*j2)/(4*alpha))
symbolic('earlier_G_Gaussian_first_moment',s.diff(generating,j1).subs({j1:0,j2:0}),V1/alpha)
symbolic('earlier_G_Gaussian_second_moment',s.diff(generating,j1,2).subs({j1:0,j2:0}),V1**2/alpha**2+1/(2*alpha))
symbolic('earlier_G_Gaussian_third_moment',s.diff(generating,j1,3).subs({j1:0,j2:0}),V1**3/alpha**3+3*V1/(2*alpha**2))
qH=m.mpf('1.37');qW=m.mpf('.71');ee=-m.mpf('.19')
proper=m.quad(lambda t:t**(ee-1)*(m.exp(-t*qH)-m.exp(-t*qW)),[0,1,m.inf])/m.gamma(ee)
numeric('earlier_G_Mellin_boundary_cancellation_at_negative_eta',proper,qH**(-ee)-qW**(-ee),'1e-40')

# An endpoint grid checks the inherited complex branches and samples the
# proved majorant. It is a numerical corroboration, not the proof of it.
samples=[]
th=m.mpf('.24')
for eta in [m.mpf('.12'),-m.mpf('.12'),m.mpf('.09')+m.j*m.mpf('.1')]:
    for ratio in [m.mpf('1e-8'),m.mpf('.03'),m.mpf(1),m.mpf('1e8')]:
        for dd in [m.mpf('1e-9'),m.mpf('.2')]:
            hv=m.mpf('.41');kv=ratio;lv=m.mpf(1)
            zz=hv*(kv-m.j*dd)/(hv*kv+(1-hv)*lv-m.j*dd)
            bound=abs(eta)*abs(zz)**(-th)*(1+abs(m.log(zz))**2)*abs(1-zz)*(1+abs(m.log(1-zz)))
            samples.append(abs(B(zz,eta))/bound)
assert max(samples)<100
checks['complex_causal_endpoint_majorant_grid']={'status':'PASS','sample_count':len(samples),
  'maximum_normalized_ratio':m.nstr(max(samples),16),'meaning':'Corroboration only; the report derives the uniform bound.'}
print('complex_causal_endpoint_majorant_grid PASS',flush=True)

result={
 'status':'PASS','check_count':len(checks),'checks':checks,
 'scope':'Explicitly subtracted mathematical joint-scaled boundary of the already-derived outer longitudinal master only.',
 'inputs':'No project files or archived results read. The actual T(0) tensor is supplied by the independent fresh open-tensor calculation and checked here for bilinearity/normalization.',
 'tensor':{
   'T0':'-8*y*(1-h)*F_A(K-L,K-q)',
   'F_A':'c*(e.f)*(bar a.bar b)+(beta+1-c)*(e.a)*(f.b)+(c-1)*(e.b)*(f.a)',
   'metric_convention':'e.f is mostly-minus Minkowski; barred a.bar b is Euclidean. Define Eef=e_E.f_E=-(e.f)_M and Euclidean e_q,f_q. Each mixed product has two Minkowski minus signs.',
   'c':'h+y-2*h*y','beta':'(h-y)^2+2*h*(1-h)*y*(1-y)',
   'full_metric_part_at_v_zero':0,
   'actual_kernel':'i/(4pi)*(nu/h)^eta*F_A(K-L,K-q)*B_eta(z)/(A*E*B)',
   'A':'(K-L)^2-i delta','B':'L^2-i delta','C':'K^2-i delta','E':'(q-K)^2-i delta'},
 'B_eta':{
   'formula':'-psi(1+eta)-gamma_E+1/eta-pi*z^eta/sin(pi eta)-z/(1-eta)*2F1(1,1-eta;2-eta;z)+log(z/(1-z))+pi*tan(pi eta/2)',
   'z':'h*C/[h*C+(1-h)*B]',
   'derivative':'(1-z^eta)/z-z^(eta-1)*[eta*pi/sin(pi eta)-1+eta*I_eta(z)]',
   'I_eta':'integral_0^z t^(-eta)/(1-t) dt',
   'B_zero':0,'B_at_one':0,
   'eta_coefficient':'pi²/6-Li2(z)-(log z)²/2',
   'uniform_bound':'C_theta*|eta|*|z|^(-theta)*(1+|log z|²)*|1-z|*(1+|log(1-z)|)'},
 'dimensional_continuation':{
   'initial_definition':'Finite radial cutoffs and positive widths in a genuine Euclidean dimension large enough to embed the barred plane and generic q, followed by exact polynomial azimuth moments and their endpoint-subtracted continuation.',
   'azimuth_functional':'A_D[g]=(g(1)+g(-1))/2+N_D integral_-1^1 (1-w²)^((D-4)/2)*[g(w)-linear_endpoint_interpolant(g)] dw',
   'N_D':'Gamma((D-1)/2)/(sqrt(pi)*Gamma((D-2)/2))',
   'moments':{'one':'1','w':'0','w²':'1/(D-1)'},
   'conditional_L':'<K-L>=(1-l*u/k)*K',
   'K_tensor':'(1-l*u/k)*{-c*Eef*[bq*X+(2-bq)*Y]+beta*[e_q*f_q*X+(Eef-e_q*f_q)*Y]}, bq=bar(q)²/q² independent, Eef=-(e.f)_M, X=k²v²-k|q|v, Y=k²(1-v²)/(D-1)',
   'remaining_polar_weights':'(1-u²)^((D-3)/2)*(1-v²)^((D-3)/2), genuinely integrable for Re D>1',
   'raw_three_vector_Gram_measure_used_below_D_two':False},
 'uniform_transverse_majorant':{
   'formula':'C*|eta|*(1+l²/k²)^theta*[1+log²(1+l²/k²)]*[1+log(1+k²/l²)]/[|K-L|*|q-K|*(k²+l²)]',
   'width':'Uniform for the original common delta>=0 at fixed nonzero q and interior h,y.',
   'common_domain':'0<Re epsilon<1/4; choose 0<theta<1/4 and |eta|<theta, with compact strict margins.',
   'soft_simultaneous_radial_degree':'rho^(2D-4)',
   'UV_simultaneous_radial_degree':'rho^(2D-5)',
   'single_A_E':'a^(D-2), e^(D-2)',
   'K_soft_extra':'k^(D-1-2theta)',
   'L_soft':'l^(D-1) times logarithms',
   'L_UV_K_bounded':'l^(D-4+2theta)',
   'UV_hierarchy_margin':'D-1-2theta>0'},
 'integrated_result':{
   'statement':'The explicitly subtracted boundary integral is holomorphic in eta near zero and equals eta times a bounded holomorphic function in the common generic-epsilon domain.',
   'rapidity_finite_part':0,
   'compensating_transverse_1_over_eta':False,
   'common_width_eta_limit':'Uniform at fixed nonzero q and compact interior fractions for this specified mathematical boundary.',
   'complete_original_graph_endpoint':None},
 'earlier_G_continuation_clarification':{
   'positive_L_quadratics':'B=L², A=(L-K)², H=(L+q-K)²; rapidity quadratic factors are nonnegative combinations after removing the divided difference.',
   'Gaussian_axis':'V=[(w_A+w_H)K-w_H q]/alpha, alpha=w_A+w_B+w_H>0',
   'positive_remainder':'[w_A*w_B*K²+w_B*w_H*(K-q)²+w_A*w_H*q²]/alpha',
   'actual_L_numerator_degree':'N12 independent of L; N23,N31 linear in L; total transverse degree two.',
   'proper_time_boundary':'The common constant term in exp(-t Q_H)-exp(-t Q_W) cancels before continuation. Integral t^(eta-1) times the difference extends to Re eta>-1; 1/Gamma(eta) is analytic with a zero at eta=0.',
   'positive_segment_alternative':'Q_H^(-eta)-Q_W^(-eta)=-eta*(Q_H-Q_W)*integral_0^1 [(1-s)Q_W+sQ_H]^(-1-eta) ds. A second divided difference uses power 2+eta. Additional polynomial factors are handled by the displayed Gaussian generator and endpoint-subtracted moments, with no D=2 pole.',
   'meaning':'Sequential one-axis Gaussian continuation plus exact polynomial K azimuth moments supplies the dimensional interpretation of the earlier restricted G bounds. No raw positive three-vector Gram measure is used below D=2.',
   'scope':'Continuation clarification for already specified G and T_L masters only; no new original-Abel, forest, or full-endpoint conclusion.'},
 'unresolved':[
   'Original daughter slopes after v=lambda²*w drives Z=O(lambda^-2), so original z=lambda² Z is O(1).',
   'Identification with an original covariant graph boundary or a physical forest incidence.',
   'Full transverse/eta exchange of the original finite-eta Appell/Lauricella family.',
   'Complete E_ps, left unassigned.'],
}
(OUT/'tail_bound_checks.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS:',len(checks),'new tail-bound checks; complete E_ps unassigned.',flush=True)
