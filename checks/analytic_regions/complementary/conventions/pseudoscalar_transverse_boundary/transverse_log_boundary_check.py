#!/usr/bin/env python3
"""Source-only logarithmic transverse-boundary calculation and overlap audit.

No external/project results are read. The scalar integral of the newly
computed pseudoscalar proper boundary is derived independently here; no
scalar-channel endpoint is used. Outputs stay in this new directory.
"""
from pathlib import Path
import json
import sympy as s
import mpmath as m

HERE=Path(__file__).resolve().parent
OUT=HERE/'results';OUT.mkdir(parents=True,exist_ok=True)
m.mp.dps=60
ep,c,Lq,La=s.symbols('epsilon c L_q L_a')
D=2-2*ep
checks={}

def symbolic(name,a,b=0):
    z=s.simplify(a-b)
    assert z==0,(name,z)
    checks[name]={'status':'PASS','residual':str(z)}
    print(name,'PASS',flush=True)

def numeric(name,a,b,tol='1e-35'):
    err=abs(a-b)/max(1,abs(a),abs(b))
    assert err<m.mpf(tol),(name,a,b,err)
    checks[name]={'status':'PASS','value':m.nstr(a,43),'comparison':m.nstr(b,43),
                  'relative_error':m.nstr(err,12),'tolerance':tol}
    print(name,'PASS',m.nstr(err,7),flush=True)

def G(a,b):
    return s.gamma(a+b-D/2)*s.gamma(D/2-a)*s.gamma(D/2-b)/(s.gamma(a)*s.gamma(b)*s.gamma(D-a-b))
Jgamma=s.gamma(-ep)**2*s.gamma(1-ep-c)*s.gamma(c+2*ep)/(s.gamma(c)*s.gamma(1-3*ep-c))
symbolic('sequential_bubbles_derive_homogeneous_sunset',G(1,c)*G(1,c+ep),Jgamma)

# Independent Riesz difference operator: its subtractions remain inside the
# integral. No isolated scaleless integral is deleted.
FT=lambda z:4**(D/2-z)*s.pi**(D/2)*s.gamma(D/2-z)/s.gamma(z)
symbolic('double_Riesz_operator_same_Gamma_coefficient',
         s.gamma(-ep)**2/4**(2*ep)*FT(c)/FT(c+2*ep),Jgamma)

def glog(a):
    return -s.EulerGamma*a*ep+sum((-1)**n*s.zeta(n)*(a*ep)**n/s.Integer(n) for n in range(2,5))
def exp3(z):return s.series(s.exp(z),ep,0,4).removeO().expand()
Tser=exp3(La*ep+s.EulerGamma*ep+glog(1))/ep
Bser=exp3(Lq*ep+s.EulerGamma*ep+glog(1)+2*glog(-1)-glog(-2))/ep**2
Jser=-exp3(2*Lq*ep+2*s.EulerGamma*ep+3*glog(-1)+glog(2)-glog(-3))/(2*ep**3)
Jtarget=-(1/(2*ep**3)+Lq/ep**2+(Lq**2-s.zeta(2)/2)/ep
          +2*Lq**3/3-s.zeta(2)*Lq-16*s.zeta(3)/3)
symbolic('homogeneous_log_master_Laurent',s.series(Jser,ep,0,1).removeO(),Jtarget)
region=s.series(Jser+2*Tser*Bser-Lq*Tser**2,ep,0,1).removeO().expand()
region_target=3/(2*ep**3)+2*La/ep**2+(La**2+s.zeta(2)/2)/ep+(La-Lq)**3/3
symbolic('massive_region_sum_poles_and_finite_cube',region,region_target)
symbolic('region_sum_UV_poles_q_independent',s.diff(region-(La-Lq)**3/3,Lq))
H0ser=s.series(Tser*(-La+1/ep-s.zeta(2)*ep+s.zeta(3)*ep**2),ep,0,1).removeO()
symbolic('massive_one_soft_UV_pole_and_local_finite_part',
         H0ser,1/ep**2-(La**2+s.zeta(2))/2)
symbolic('proper_boundary_cubic_log_normalization',
         s.I/(32*s.pi)/(3*(4*s.pi)**2),s.I/(1536*s.pi**3))

eps=m.mpf('.23');mu2=m.mpf('1.17');q=m.mpf('.83')
C=1/(4*m.pi);CE=m.exp(m.euler*eps)*mu2**eps*C
Tad=lambda a:CE*m.gamma(eps)*a**(-eps)
Bhard=lambda ss:CE*ss**(-eps)*m.gamma(1+eps)*m.gamma(1-eps)**2/(eps**2*m.gamma(1-2*eps))
Jhard=lambda ss:-m.exp(2*m.euler*eps)*mu2**(2*eps)*C**2*ss**(-2*eps)*m.gamma(-eps)**2*m.gamma(1-eps)*m.gamma(2*eps)/m.gamma(1-3*eps)
def Jc(z,ss):
    return (m.exp(2*m.euler*eps)*mu2**(2*eps)*C**2*ss**(-z-2*eps)
            *m.gamma(-eps)**2*m.gamma(1-eps-z)*m.gamma(z+2*eps)*m.rgamma(z)/m.gamma(1-3*eps-z))
numeric('auxiliary_power_derivative_at_generic_epsilon',-m.diff(lambda z:Jc(z,q),0),Jhard(q),'1e-45')

def Phi(e,z):return 2*e*z*m.hyper([1,1,1+e],[2,m.mpf('1.5')],z)
def H(ss,a):
    return Tad(a)*(m.log(a/mu2)-m.digamma(eps)-m.euler-Phi(eps,-ss/(4*a)))
def Hparam(ss,a):
    def f(u):
        if u==0:return -eps*ss/a
        return m.expm1(-eps*m.log1p(ss*u*(1-u)/a))/u
    ph=m.quad(f,[0,m.mpf('.1'),m.mpf('.5'),m.mpf('.9'),1])
    return Tad(a)*(m.log(a/mu2)-m.digamma(eps)-m.euler-ph)
a=-1j*m.mpf('.17')
numeric('exact_massive_one_soft_3F2_vs_parameter',H(q,a),Hparam(q,a),'1e-40')
def raw_power(n):
    return CE*m.gamma(n-1+eps)/m.gamma(n)*a**(1-eps-n)*mu2**(n-1)
numeric('one_soft_q_zero_from_tadpole_derivative',H(0,a),-m.diff(raw_power,1),'1e-45')
numeric('one_soft_q_derivative_at_zero',m.diff(lambda ss:H(ss,a),0),eps*Tad(a)/(2*a),'1e-45')
z=-q/(4*a)
numeric('one_soft_exact_epsilon_zero_nonlocal_part',
        -2*C*z*m.hyper([1,1,1],[2,m.mpf('1.5')],z),
        2*C*m.asinh(m.sqrt(q)/(2*m.sqrt(a)))**2,'1e-45')

asym=[]
for width in [m.mpf('1e-3'),m.mpf('1e-5'),m.mpf('1e-7')]:
    az=-1j*width
    remainder=H(q,az)-Tad(az)*m.log(q/mu2)-Bhard(q)
    first=2*az*Tad(az)/((1-eps)*q)-2*eps*(1+2*eps)/(1+eps)*az/q*Bhard(q)
    asym.append({'width':str(width),'remainder':m.nstr(remainder,35),'first_correction':m.nstr(first,35),
                 'ratio':m.nstr(remainder/first,35),'T_times_remainder':m.nstr(Tad(az)*remainder,35)})
numeric('one_soft_two_region_first_mass_correction',remainder/first,1,'1e-5')

# Literal Fourier multiplier of the finite difference operator.
power=1/(1-eps)
def low(u):
    if u==0:return -power
    v=u**power
    return power*u**(power-1)*v**(-1-eps)*m.expm1(-v)
def high(u):
    if u==0:return -1/eps
    return m.expm1(-u**(-1/eps))/eps
numeric('Riesz_difference_Schwinger_integral',m.quad(low,[0,1])+m.quad(high,[0,1]),m.gamma(-eps),'1e-40')

# Finite-width D=2 derivative: all UV-local terms disappear before epsilon=0.
def bubble(ss,aa):
    if ss==0:return 1/(4*m.pi*aa)
    return m.asinh(m.sqrt(ss)/(2*m.sqrt(aa)))/(m.pi*m.sqrt(ss*(ss+4*aa)))
def kernel(ss,ll,aa):
    rr=m.sqrt((ss+ll+aa)**2-4*ss*ll)
    if ll>=ss:return 2*aa*ss/(rr*(rr+ll-ss+aa))
    return 1-2*aa*ss/(rr*(rr+ss-ll-aa))
numeric('massive_bubble_against_positive_parameter',bubble(m.mpf('1.31'),a),
        C*m.quad(lambda u:1/(a+m.mpf('1.31')*u*(1-u)),[0,m.mpf('.5'),1]),'1e-45')
ll=m.mpf('.57')
angle=m.quad(lambda th:(q-m.sqrt(q*ll)*m.cos(th))/(q+ll+a-2*m.sqrt(q*ll)*m.cos(th)),[0,m.pi,2*m.pi])/(2*m.pi)
numeric('logarithm_angular_derivative_kernel',kernel(q,ll,a),angle,'1e-45')

def radial_cuts(ss,aa):
    rho=abs(aa);w=4*m.sqrt(rho*ss)
    vals=[m.mpf(0),rho,10*rho,ss/4,ss/2,ss,ss*1.5,2*ss,10*ss,100*ss]
    vals.extend(v for v in [ss-w,ss+w] if v>0)
    return sorted(set(vals))+[m.inf]
def dJ(ss,aa):
    return C*m.quad(lambda ll:bubble(ll,aa)*kernel(ss,ll,aa),radial_cuts(ss,aa))
step=C*m.quad(lambda ll:bubble(ll,a),[0,abs(a),q])
step_exact=m.asinh(m.sqrt(q)/(2*m.sqrt(a)))**2/(4*m.pi**2)
numeric('step_integral_exact_causal_branch',step,step_exact,'1e-40')

rho,aa,tt=s.symbols('rho alpha t',nonnegative=True)
disc=(aa+(1+s.sqrt(rho))**2)*(aa+(1-s.sqrt(rho))**2)
symbolic('smoothing_discriminant_factorization',s.expand(disc),(1-rho)**2+2*aa*(1+rho)+aa**2)
derivative_sequence=[]
for ratio in [m.mpf('1e-2'),m.mpf('1e-4'),m.mpf('1e-6')]:
    az=-1j*q*ratio
    actual=dJ(q,az)
    exact_step=m.asinh(m.sqrt(q)/(2*m.sqrt(az)))**2/(4*m.pi**2)
    leading=C**2*m.log(q/az)**2
    scale=ratio**(m.mpf(1)/3)*(1+abs(m.log(ratio))**2)
    derivative_sequence.append({'delta_over_q2':str(ratio),'actual':m.nstr(actual,35),
      'step':m.nstr(exact_step,35),'leading_log_square':m.nstr(leading,35),
      'smoothing_error':m.nstr(actual-exact_step,35),'error_over_proved_scale':m.nstr(abs(actual-exact_step)/scale,20)})
assert abs(actual-leading)<m.mpf('1e-4')
checks['causal_derivative_small_width_sequence']={'status':'PASS','last_error':m.nstr(abs(actual-leading),15)}
print('causal_derivative_small_width_sequence PASS',flush=True)

result={
 'status':'PASS','check_count':len(checks),'checks':checks,
 'input':'No external files or archived results; current proper-boundary tensor coefficient is recorded as supplied by the independent longitudinal calculation.',
 'log_reference':'log((momentum²+a)/mu²); changing the reference only changes a q-independent T(a)² term.',
 'source_tensor_prefactor':'i*(e.f)*h*(1+h)*(1-y)*(2-y)/(32*pi)',
 'outer_scope':'eta^0 Laurent coefficient at fixed transverse invariants, not a rapidity-renormalized graph; exchange with the full finite-eta transverse integral and v-boundary forests is unproved.',
 'homogeneous_master':{
  'J_c':'exp(2gamma_E eps)*mu^(4eps)/(4pi)^2*(q²)^(-c-2eps)*Gamma(-eps)^2*Gamma(1-eps-c)*Gamma(c+2eps)/(Gamma(c)*Gamma(1-3eps-c))',
  'J_log':'-d/dc J_c at c=0, at generic epsilon',
  'Laurent_stripped_1_over_4pi_squared':str(Jtarget),
  'unsubtracted_common_UV_IR_strip_at_c_zero':False},
 'exact_candidate_overlaps':{
  'a':'-i delta, one common original causal width',
  'T':'exp(gamma_E eps)*mu^(2eps)/(4pi)*Gamma(eps)*a^(-eps)',
  'H':'T*[log(a/mu²)-psi(eps)-gamma_E-2eps*z*3F2(1,1,1+eps;2,3/2;z)], z=-q²/(4a)',
  'single_t':'T*H','single_r':'T*H',
  'double':'T²*log((q²+a)/mu²)',
  'leading_double':'T²*log(q²/mu²)',
  'H_hard':'exp(gamma_E eps)*mu^(2eps)/(4pi)*(q²)^(-eps)*Gamma(1+eps)*Gamma(1-eps)^2/[eps²*Gamma(1-2eps)]',
  'H_mass_expansion':'T log(q²/mu²)+H_hard+2aT/[(1-eps)q²]-2eps(1+2eps)/(1+eps)*a H_hard/q²+O(a^(2-eps),a²)',
  'subleading_log_surface':'The first correction proportional to a*T contains both r=0 and r=q massive surfaces; they are suppressed and are not extra leading corners.',
  'physical_forest_incidence':'UNASSIGNED: these are evaluated candidate transverse corner expansions of the actual integrated log block.'},
 'subtracted_transverse_block':{
  'definition':'J_sub=J-2T H+T² log((q²+a)/mu²)',
  'literal_numerator':'log((q-t-r)²+a)-log((q-r)²+a)-log((q-t)²+a)+log(q²+a)',
  'massless_common_strip':'0<Re epsilon<1/2',
  'massless_value':'J_log homogeneous Gamma expression, proved using the literal double Riesz difference operator; no isolated scaleless-zero deletion.',
  'nested_log_surface':'t->0 and q-r->0 jointly has radial degree rho^(2D-3), integrable D>1; strict hierarchy has 1/(|t||q-r|) with logarithmic refinements.',
  'causal_width_limit':'Uniform for the common width in the closed right-half-plane mass sector, with q² fixed nonzero.'},
 'massive_region_sum':{
  'leading':'J_HH+2T H_hard+T² log(q²/mu²)',
  'UV_poles_stripped_1_over_4pi_squared':'3/(2eps³)+2La/eps²+(La²+zeta2/2)/eps; all independent of q',
  'finite_stripped_1_over_4pi_squared':'(La-Lq)^3/3=log(q²/a)^3/3',
  'pole_owners':['Finite-a original integral has UV poles only.','T Gamma(eps) is UV of extended soft tadpole.','H_hard has UV double pole plus IR collinear pole, cancelled by the soft-extension UV partner.','J_HH poles are mixed before the candidate IR corner subtraction; do not label all as UV.'],
  'normalization':'Displayed local pole polynomial uses the declared mu² logarithm reference.'},
 'finite_width_nonlocal_proof':{
  'bubble':'asinh(sqrt(l²)/(2sqrt(a)))/(pi*sqrt(l²*(l²+4a)))',
  'q²_derivative':'integral_0^infinity dl²/(4pi)*bubble*0.5*[1+(q²-l²-a)/sqrt((q²+l²+a)^2-4q²l²)]',
  'step_integral':'asinh(sqrt(q²)/(2sqrt(a)))²/(4pi²)',
  'uniform_error':'O((|a|/q²)^(1/3)*(1+log²(q²/|a|))) on |arg a|<=pi/2, including a=-i delta',
  'finite_difference':'J_UV(s,a)-J_UV(s0,a)=[log³(s/a)-log³(s0/a)]/[3(4pi)^2]+o(1)',
  'meaning':'Genuine nonlocal part of this proper-boundary block modulo q-independent transverse contact terms; retains IR delta logs.'},
 'asymptotic_one_soft_checks':asym,'derivative_checks':derivative_sequence,
 'missing_assignments':[
  {'name':'Original regulated graph T_t/T_r forest incidences','value':None},
  {'name':'v=0 and v=y longitudinal slope overlaps, including lambda^(2eta)/eta terms','value':None},
  {'name':'Exchange of eta Laurent coefficient extraction with full transverse integration; possible O(eta) times transverse 1/eta terms','value':None},
  {'name':'Ordinary two-parton operator subtraction and Ward/source partners','value':None},
  {'name':'Full physical QCD UV/counterterm forest','value':None},
  {'name':'Complete E_ps','value':None}],
}
(OUT/'transverse_log_boundary_checks.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS:',len(checks),'new transverse log-boundary checks; full E_ps unassigned.',flush=True)
