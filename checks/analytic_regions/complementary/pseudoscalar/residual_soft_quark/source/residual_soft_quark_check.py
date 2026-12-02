#!/usr/bin/env python3
"""Independent finite-width eta=0 ordered soft-quark residual.
This does not exchange limits in the original massless eta-regulated family.
Pseudoscalar source/results/report are neither imported nor modified.
"""
from pathlib import Path
import mpmath as mp,json
mp.mp.dps=75
BASE=Path(__file__).resolve().parents[1];OUT=BASE/'results';OUT.mkdir(parents=True,exist_ok=True)
eps=mp.mpf('.2');D=2-2*eps;x=mp.mpf('.4');y=mp.mpf('.35');delta=mp.mpf('.07');a=-mp.j*delta;s=mp.mpf('.8')

def tensor_coeff(ep,aa,ss):
 z=-ss/(4*aa)
 fdelta=-mp.gamma(1+ep)*aa**(-1-ep)*mp.hyp2f1(1+ep,1,mp.mpf('1.5'),z)/(4*(4*mp.pi)**(1-ep))
 fqq=mp.gamma(2+ep)*aa**(-2-ep)*mp.hyp2f1(2+ep,2,mp.mpf('2.5'),z)/(12*(4*mp.pi)**(1-ep))
 return fdelta,fqq

def param_coeff(ep,aa,ss):
 I0=mp.quad(lambda u:(aa+ss*u*(1-u))**(-1-ep),[0,mp.mpf('.5'),1])
 I1=mp.quad(lambda u:u*(1-u)*(aa+ss*u*(1-u))**(-2-ep),[0,mp.mpf('.5'),1])
 return -mp.gamma(1+ep)*I0/(4*(4*mp.pi)**(1-ep)),mp.gamma(2+ep)*I1/(2*(4*mp.pi)**(1-ep))

def tad(ep,aa):return -mp.j*mp.gamma(ep-1)*aa**(1-ep)/(4*mp.pi)**(2-ep)

def residual(ep,aa,ss):
 f0,fq=tensor_coeff(ep,aa,ss);fac=(1-x)*tad(ep,aa)/4
 return fac*(f0+ss*fq),fac*f0 # parallel, perpendicular physical components

def rel(a,b):return abs(a-b)/max(1,abs(b))
fd,fq=tensor_coeff(eps,a,s);pd,pq=param_coeff(eps,a,s)
assert rel(fd,pd)<mp.mpf('1e-65') and rel(fq,pq)<mp.mpf('1e-65')
# Formal D trace verified independently through scalar propagator identities.
scalar11=lambda aa:mp.gamma(1+eps)/(4*mp.pi)**(1-eps)*mp.quad(lambda u:(aa+s*u*(1-u))**(-1-eps),[0,mp.mpf('.5'),1])
scalar21=-mp.diff(scalar11,a)/2
tad2=mp.gamma(1+eps)*a**(-1-eps)/(4*mp.pi)**(1-eps)
trace_rhs=(s+2*a)*scalar21/2-scalar11(a)/2-tad2/2
assert rel(D*fd+s*fq,trace_rhs)<mp.mpf('1e-65')
# W and opposite-fraction residues are checked against the actual real integrals.
C=mp.mpf('.3')+a;E=mp.mpf('.4')+a
Wr=-C/(2*(1-x));WQ=C/(2*x)
wfun=lambda w:1/((-2*(1-x)*w-C)*(2*x*w-C)**2)
cuts=sorted(set([mp.mpf(-2),mp.mpf(0),mp.mpf(2)]+[mp.re(pp)+sgn*abs(mp.im(pp)) for pp in [Wr,WQ] for sgn in [-2,0,2]]))
wq=mp.quad(wfun,[-mp.inf]+cuts+[mp.inf])/(2*mp.pi);we=-mp.j*(1-x)/(2*C*C)
assert rel(wq,we)<mp.mpf('1e-65')
cr=-E/(2*y);cn=E/(2*(1-y));cfun=lambda u:1/((-2*y*u-E)*(2*(1-y)*u-E))
cuts2=sorted(set([mp.mpf(-2),mp.mpf(0),mp.mpf(2)]+[mp.re(pp)+sgn*abs(mp.im(pp)) for pp in [cr,cn] for sgn in [-2,0,2]]))
cq=mp.quad(cfun,[-mp.inf]+cuts2+[mp.inf])/(2*mp.pi);ce=mp.j/(2*E)
assert rel(cq,ce)<mp.mpf('1e-65')
# Soft and hard regions retain their UV and IR pole identities separately.
def soft_coeff(ep,aa,ss):
 pre=mp.gamma(ep)*aa**(-ep)/(4*mp.pi)**(1-ep)
 return -pre/(2*ss),pre/(ss*ss)
def hard_coeff(ep,ss):
 pre=mp.gamma(1+ep)*mp.beta(-ep,-ep)*ss**(-1-ep)/(4*mp.pi)**(1-ep)
 return -pre/4,pre*(1+ep)/(2*ss)
asym=[]
for dd in map(mp.mpf,['1e-3','1e-6','1e-12','1e-24']):
 aa=-mp.j*dd;tt=tensor_coeff(eps,aa,s);soft=soft_coeff(eps,aa,s);hard=hard_coeff(eps,s)
 total=residual(eps,aa,s)
 leading=[(1-x)*tad(eps,aa)*(soft[0]+s*soft[1])/4,(1-x)*tad(eps,aa)*soft[0]/4]
 asym.append({'delta':str(dd),'residual_parallel':str(total[0]),'residual_perpendicular':str(total[1]),'soft_plus_hard_error_delta':str(rel(tt[0],soft[0]+hard[0])),'soft_plus_hard_error_qq':str(rel(tt[1],soft[1]+hard[1])),'parallel_over_leading':str(total[0]/leading[0]),'perpendicular_over_leading':str(total[1]/leading[1]),'parallel_scaled_by_a_power':str(total[0]/aa**(1-2*eps))})
assert mp.mpf(asym[-1]['soft_plus_hard_error_delta'])<mp.mpf('1e-18')
# epsilon=0 elementary check fixes log branch and finite angular tensor.
I0=lambda ss,aa:4/mp.sqrt(ss*(ss+4*aa))*mp.atanh(mp.sqrt(ss/(ss+4*aa)))
d0,q0=tensor_coeff(mp.mpf(0),a,s)
assert rel(d0,-I0(s,a)/(16*mp.pi))<mp.mpf('1e-65')
assert rel(q0,-mp.diff(lambda ss:I0(ss,a),s)/(8*mp.pi))<mp.mpf('1e-65')
# q=0 is nonuniform pointwise; the exact limit follows directly from 2F1(0).
qzero=-mp.gamma(1+eps)*a**(-1-eps)/(4*(4*mp.pi)**(1-eps))
assert rel(tensor_coeff(eps,a,mp.mpf(0))[0],qzero)<mp.mpf('1e-65')
# Absolute compact-test-function bound, valid for real0<eps<1/3.
Ct=(8/eps)/(4*mp.pi)**(1-eps)*(mp.gamma(1+eps)*2**((1+eps)/2)/4+mp.gamma(2+eps)*2**((2+eps)/2)/2)
Cr=(1-x)*abs(mp.gamma(eps-1))*Ct/(4*(4*mp.pi)**(2-eps))
pointbound=Cr*delta**(1-2*eps)/(delta+s)
assert max(abs(v) for v in residual(eps,a,s))<=pointbound
distconst=Cr*mp.gamma(eps)/(4*mp.pi)**(1-eps)
# The positive radial integral itself is checked after endpoint-flattening substitution.
ks=1/(1-eps);kt=1/eps
rad=mp.quad(lambda t:ks/(1+t**ks),[0,1])+mp.quad(lambda t:kt/(1+t**kt),[0,1])
assert rel(rad,mp.gamma(eps)*mp.gamma(1-eps))<mp.mpf('1e-65')
result={'definition':'finite-width eta=0 ordered reduced graph only; no original-family limit interchange','epsilon':str(eps),'D':str(D),'a':str(a),'q_squared':str(s),'W_integral_exact':str(we),'W_integral_quadrature':str(wq),'W_relative_error':str(rel(wq,we)),'opposite_residue_exact':str(ce),'opposite_residue_quadrature':str(cq),'opposite_relative_error':str(rel(cq,ce)),'tensor_delta_coefficient':str(fd),'tensor_qq_coefficient':str(fq),'parameter_check_errors':[str(rel(fd,pd)),str(rel(fq,pq))],'formal_D_trace_identity_error':str(rel(D*fd+s*fq,trace_rhs)),'residual_parallel_perpendicular':[str(v) for v in residual(eps,a,s)],'small_a_asymptotics':asym,'epsilon0_elementary_branch_check':True,'q0_pointwise_nonuniformity':'tad*T21 scales a^(-2epsilon), not a^(1-2epsilon)','distribution_bound':'|R_ij| <= C_epsilon delta^(1-2epsilon)/(delta+q²); compact-test-function norm <= Cprime delta^(1-3epsilon),0<epsilon<1/3','distribution_constant_at_point':str(distconst),'distribution_radial_integral_check':str(rel(rad,mp.gamma(eps)*mp.gamma(1-eps))),'UV_IR_ownership':'T21 soft Gamma(epsilon) pole is UV; its hard Beta(-epsilon,-epsilon) pole is IR; tadpole Gamma(epsilon-1) has local UV pole proportional to a','physical_endpoint_claim':False}
(OUT/'residual_soft_quark_checks.json').write_text(json.dumps(result,indent=2)+'\n')
for k,v in result.items():print(k,':',v,flush=True)
