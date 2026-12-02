#!/usr/bin/env python3
"""All four longitudinal integrations of the actual proper PS H0+H31 boundary.

The result is a bare specified outer-region function at positive Re eta.
Its Laurent coefficient is not a rapidity-renormalized graph or family.
"""
from pathlib import Path
import json,time
import mpmath as m
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
(ROOT/'results').mkdir(parents=True,exist_ok=True)
m.mp.dps=75
out={};start=time.time()
def check(name,a,b,tol='1e-38'):
 err=abs(a-b)/max(1,abs(a),abs(b))
 assert err<m.mpf(tol),(name,a,b,err)
 out[name]={'analytic':m.nstr(a,60),'independent':m.nstr(b,60),'relative_error':m.nstr(err,12),'tolerance':tol}
 print(name,'PASS',m.nstr(err,8),flush=True)
def polynomial_coefficients(A,B,E,h,y,lam):
 # b belongs to the v=-b*t map.  The upper U pole instead contains 1-h.
 b=1-y;cp=h/lam**2-A/(2*h);cm=h/lam**2+A/(2*(1-h))
 pp=[B,E-B-2*y*cp,2*y*cp];pm=[B,E-B+2*b*cm,-2*b*cm]
 return b,cp,cm,pp,pm
def variables(A,B,E,h,y,lam):
 b,cp,cm,pp,pm=polynomial_coefficients(A,B,E,h,y,lam)
 def roots(p):
  dd=m.sqrt(p[1]**2-4*p[0]*p[2]);return ((-p[1]+dd)/(2*p[0]),(-p[1]-dd)/(2*p[0]))
 return b,cp,cm,pp,pm,roots(pp),roots(pm)
def pol(p,t):return p[0]+p[1]*t+p[2]*t*t

# Substantive map checks use the roots of the original propagators, rather
# than another copy of the polynomial definition. h and y are independent.
hh,yy,ll,tt,uu,vv,xx=s.symbols('h y lambda t U v chi',positive=True)
AA,BB,EE=s.symbols('A_delta B_delta E_delta')
sb,scp,scm,spp,spm=polynomial_coefficients(AA,BB,EE,hh,yy,ll)
up=s.solve(2*hh*uu-AA,uu)[0]
us=s.solve(-2*(1-hh)*uu-AA,uu)[0]
xp=s.solve(2*(vv-yy)*xx-EE,xx)[0]
xm=s.solve(2*(vv+1-yy)*xx-EE,xx)[0]
phasep=hh/ll**2-up-BB/(2*vv)+xp
phasem=hh/ll**2-us-BB/(2*vv)+xm
mapplus=s.factor(-pol(spp,tt)/(2*yy*tt*(1-tt))-phasep.subs(vv,yy*tt))
mapminus=s.factor(pol(spm,tt)/(2*sb*tt*(1-tt))-phasem.subs(vv,-sb*tt))
assert mapplus==mapminus==0
wrong_cm=hh/ll**2+AA/(2*sb)
wrong_pm=[BB,EE-BB+2*sb*wrong_cm,-2*sb*wrong_cm]
old_map_error=s.factor(pol(wrong_pm,tt)/(2*sb*tt*(1-tt))-phasem.subs(vv,-sb*tt))
assert old_map_error!=0
zz,kf,sp,ss,sl,sm,sn=s.symbols('Z k s_p s_s s_ell s_m s_n',real=True)
joint_phase=(sp*(2*hh*uu-AA)+ss*(-2*(1-hh)*uu-AA)+sl*(2*vv*zz-BB)
 +sm*(2*(vv-yy)*xx-EE)+sn*(2*(vv+1-yy)*xx-EE)
 +kf*(hh/ll**2+xx-zz-uu))
phase_constraints=(2*hh*sp-2*(1-hh)*ss-kf,2*vv*sl-kf,
 2*(vv-yy)*sm+2*(vv+1-yy)*sn+kf)
phase_derivative_residuals=[s.simplify(s.diff(joint_phase,q)-c)
 for q,c in zip((uu,zz,xx),phase_constraints)]
assert phase_derivative_residuals==[0,0,0]
ar,br,er,dd=s.symbols('A B E delta_bar',real=True)
imsub={AA:ar-s.I*dd,BB:br-s.I*dd,EE:er-s.I*dd}
assert s.simplify(s.im(pol(spp,tt).subs(imsub))+dd*(1+yy/hh*tt*(1-tt)))==0
assert s.simplify(s.im(pol(spm,tt).subs(imsub))+dd*(1+(1-yy)/(1-hh)*tt*(1-tt)))==0
out['independent_symbolic_maps']={
 'positive_map_residual':str(mapplus),'negative_map_residual':str(mapminus),
 'upper_U_pole_from_original_denominator':str(us),
 'old_incorrect_denominator_residual':str(old_map_error),
 'independent_h_y':True,
 'positive_branch_width':'delta_bar*[1+(y/h)t(1-t)]',
 'negative_branch_width':'delta_bar*[1+((1-y)/(1-h))t(1-t)]'}
print('independent original-pole polynomial maps PASS',flush=True)

def cuts(roots):
 cc={m.mpf(0),m.mpf('.001'),m.mpf('.01'),m.mpf('.05'),m.mpf('.2'),m.mpf('.5'),m.mpf('.8'),m.mpf('.95'),m.mpf('.99'),m.mpf('.999'),m.mpf(1)}
 for x in roots:
  if not x:continue
  r=1/x
  if 0<m.re(r)<1:
   for k in (-5,-1,0,1,5):
    q=m.re(r)+k*abs(m.im(r))
    if 0<q<1:cc.add(q)
 return sorted(cc)

def endpoint_integrals(eta,A,B,E,h,y,lam):
 """Analytic endpoint subtraction, valid across eta=0 except its known poles.
 Direct polynomial branches use Re(i P)>0, never separately chosen factor phases.
 """
 b,cp,cm,pp,pm,xp,xm=variables(A,B,E,h,y,lam)
 P0=b*(1+b)
 g0=P0*(1j*B)**(-eta);g1=2*(1j*E)**(-eta)
 def rp(t):
  n=(b+y*t)*(1+b+y*t)
  g=n*(1j*pol(pp,t))**(-eta)
  return t**(eta-1)*(1-t)**(eta-1)*(g-(1-t)*g0-t*g1)
 jp=(2*y)**eta*((g0+g1)*m.beta(eta,eta+1)+m.quad(rp,cuts(xp)))
 gm0=(1+b)/y*(1j*B)**(-eta)
 def rm(t):
  ratio=(1+b-b*t)/(y+b*t)
  return t**(eta-1)*(1-t)**(eta+1)*(ratio*(1j*pol(pm,t))**(-eta)-gm0)
 jm=b*y*(2*b)**eta*(gm0*m.beta(eta,eta+2)+m.quad(rm,cuts(xm)))
 return jp,jm

def multiseries(a,bs,c,zs,nmax=260):
 """Independent convergent Lauricella/Appell series, grouped by total degree."""
 assert max(abs(z) for z in zs)<m.mpf('.75')
 coeff=[m.mpc(1)]+[m.mpc(0)]*nmax
 for b,z in zip(bs,zs):
  f=[m.mpc(1)]
  for n in range(1,nmax+1):f.append(f[-1]*(b+n-1)*z/n)
  coeff=[sum((coeff[k]*f[n-k] for k in range(n+1)),m.mpc(0)) for n in range(nmax+1)]
 total=m.mpc(0);ratio=m.mpc(1);last=[]
 for n in range(nmax+1):
  if n:ratio*= (a+n-1)/(c+n-1)
  term=ratio*coeff[n];total+=term;last.append(abs(term))
 assert max(last[-5:])<m.mpf('1e-55')
 return total

def special_functions(eta,A,B,E,h,y,lam):
 b,cp,cm,pp,pm,xp,xm=variables(A,B,E,h,y,lam)
 pc=[b*(1+b),y*(3-2*y),y*y];mc=[1+b,-b]
 jp=(2*y/(1j*B))**eta*sum(pc[n]*m.beta(eta+n,eta)*multiseries(eta+n,[eta,eta],2*eta+n,xp) for n in range(3))
 jm=b*(2*b/(1j*B))**eta*sum(mc[n]*m.beta(eta+n,eta+2)*multiseries(eta+n,[eta,eta,1],2*eta+n+2,[*xm,-b/y]) for n in range(2))
 return jp,jm

# Genuine common convergence domain for an independent multiple-series check.
As=m.mpc('.05','-.01');Bs=m.mpc(2,'-.01');Es=m.mpc('1.9','-.01')
hs=m.mpf('.4');ys=m.mpf('.8');ls=m.mpf(1);etas=m.mpf('.73')
a=special_functions(etas,As,Bs,Es,hs,ys,ls)
bb=endpoint_integrals(etas,As,Bs,Es,hs,ys,ls)
check('Appell_F1_positive_branch',a[0],bb[0],'1e-45')
check('Lauricella_FD3_negative_branch',a[1],bb[1],'1e-45')

# Physical-width diagnostic, with a sharp but finite causal polynomial crossing.
h=m.mpf(3)/5;y=m.mpf(2)/5;by=1-y;lam=m.mpf(3)/10;nu=m.mpf(7)/5;ef=m.mpf(-1)
delta=m.mpf(1)/19
A=m.mpf(962938729)/3607203600-1j*delta
B=m.mpf(13731)/207025-1j*delta
E=m.mpf(888625)/20142144-1j*delta
P0=by*(1+by);eta=m.mpf(37)/100
jp,jm=endpoint_integrals(eta,A,B,E,h,y,lam)
C=-1j*ef*h*(1+h)/(64*m.pi*A*E)
full=C*(nu/lam**2)**eta/m.cos(m.pi*eta/2)*(jp+jm)
out['physical_finite_eta']={'eta':str(eta),'lambda':str(lam),'J_plus':m.nstr(jp,60),'J_minus':m.nstr(jm,60),'four_longitudinal_integral':m.nstr(full,60),
 'phase_rule':'Use Log(i P_plus/minus(t)) with Re(iP)>0. Hypergeometric continuation is defined from this causal Euler contour.'}
# Independent numerical v integrals use Aplus/Aminus from the original U
# and chi pole positions; they do not use cminus or Pminus in the integrand.
def direct_plus(t):
 v=y*t
 aa=h/lam**2-A/(2*h)-B/(2*v)+E/(2*(v-y))
 return (by+y*t)*(1+by+y*t)/(t*(1-t))*(-1j*aa)**(-eta)
def direct_minus(t):
 v=-by*t
 aa=h/lam**2+A/(2*(1-h))-B/(2*v)+E/(2*(v+1-y))
 return by*y*(1-t)*(1+by-by*t)/(t*(y+by*t))*(1j*aa)**(-eta)
_,_,_,_,_,roots_plus,roots_minus=variables(A,B,E,h,y,lam)
check('positive_original_pole_v_integral',jp,m.quad(direct_plus,cuts(roots_plus)),'1e-25')
check('negative_original_pole_v_integral',jm,m.quad(direct_minus,cuts(roots_minus)),'1e-25')
# Independently establish the regular negative eta-zero integral symbolically.
t,ysym=s.symbols('t y',positive=True);bsym=1-ysym
rat=(1-t)*(2-ysym-bsym*t)/(ysym+bsym*t)
reg=s.factor((rat-(2-ysym)/ysym)/t)
assert s.factor(reg-(1-2/(ysym*(ysym+bsym*t))))==0
out['negative_regular_identity']='b*y * integral_0^1 dt [((1-t)(2-y-bt)/(y+bt))-(2-y)/y]/t = b*y + 2 log y'
# Analytic endpoint expansion, checked by a symmetric eta evaluation.
fpplus=-y*y-P0*m.log(1j*B/(2*y))-2*m.log(1j*E/(2*y))
fpminus=by*y+2*m.log(y)-P0*m.log(1j*B/(2*by))
tiny=m.mpf('1e-12')
p1,m1=endpoint_integrals(tiny,A,B,E,h,y,lam)
p2,m2=endpoint_integrals(-tiny,A,B,E,h,y,lam)
check('positive_eta_residue',tiny*(p1-p2)/2,P0+2,'1e-20')
check('negative_eta_residue',tiny*(m1-m2)/2,P0,'1e-20')
check('positive_eta_finite_coefficient',(p1+p2)/2,fpplus,'1e-20')
check('negative_eta_finite_coefficient',(m1+m2)/2,fpminus,'1e-20')
Reta=2*(P0+1);Feta=Reta*m.log(nu/lam**2)+fpplus+fpminus
fulltiny1=C*(nu/lam**2)**tiny/m.cos(m.pi*tiny/2)*(p1+m1)
fulltiny2=C*(nu/lam**2)**(-tiny)/m.cos(m.pi*tiny/2)*(p2+m2)
check('full_eta_pole',tiny*(fulltiny1-fulltiny2)/2,C*Reta,'1e-20')
check('full_eta_finite_coefficient',(fulltiny1+fulltiny2)/2,C*Feta,'1e-20')

# Independent positive-Schwinger/Fourier support and the final damped k integral.
ce=lambda et:m.gamma(1-et)*m.sin(m.pi*et/2)/m.pi
check('Fourier_normalization',ce(eta)*m.gamma(eta),1/(2*m.cos(m.pi*eta/2)),'1e-65')
lf=m.mpf('.6');etf=m.mpf('.73')
for vv in [m.mpf('.2'),m.mpf('-.3')]:
 kp=1 if vv>0 else -1
 up=A/(2*h) if kp>0 else -A/(2*(1-h))
 cc=E/(2*(vv-y)) if kp>0 else E/(2*(vv+1-y))
 phase=h/lf**2-up-B/(2*vv)+cc
 assert kp*m.im(phase)>0
 fun=lambda k:k**(etf-1)*m.exp(1j*kp*k*phase)
 integ=m.quad(fun,[0,m.mpf('.1'),1,4,16,64,128,256,512])
 numeric=1j/(8*A*E*abs(vv))*ce(etf)*nu**etf*lf**(-2*etf)*integ
 analytic=1j*nu**etf*lf**(-2*etf)/(16*A*E*abs(vv)*m.cos(m.pi*etf/2))*(-1j*kp*phase)**(-etf)
 check('damped_Fourier_k_'+('positive' if kp>0 else 'negative'),analytic,numeric,'1e-28')
support=[]
for vv in [m.mpf('-.8'),m.mpf('-.3'),m.mpf('.2'),m.mpf('.8')]:
 kp=1 if vv>0 else -1
 r=vv-y;ss=vv+1-y
 # Z demands k*v>0. In the surviving k chamber the chi Schwinger delta
 # has positive-parameter support exactly between the two opposite slopes.
 allowed=(kp>0 and r<0<ss) or (kp<0 and r<0<ss)
 assert allowed==(y-1<vv<y)
 support.append({'v':str(vv),'k_sign':kp,'chi_support':allowed})
out['support_checks']=support
out['joint_Schwinger_constraints']={
 'parameters':'s_p,s_s,s_ell,s_m,s_n >= 0, with the original positive widths',
 'U':'k=2h*s_p-2(1-h)*s_s',
 'Z':'k=2v*s_ell',
 'chi':'k=-2[(v-y)*s_m+(v+1-y)*s_n]',
 'verified_phase_derivative_residuals':[str(z) for z in phase_derivative_residuals],
 'prescription':'Joint causal positive-Schwinger/Fourier distribution followed by its stated meromorphic continuation; not an absolute Fubini assertion for separately reordered real-coordinate integrals.'}
out['formula']={
 'actual_tensor_prefactor':'(e.f) h(1+h)y (v+1-y)(v+2-y)/[2(v-y-i0)]',
 'original_regulator':'nu^eta lambda^(-2eta) |h/lambda^2+chi-Z-U|^-eta',
 'three_longitudinal_positive':'i nu^eta lambda^(-2eta)/(16 A_delta E_delta v cos(pi eta/2)) [-i Aplus(v)]^-eta, 0<v<y',
 'three_longitudinal_negative':'i nu^eta lambda^(-2eta)/(16 A_delta E_delta |v| cos(pi eta/2)) [i Aminus(v)]^-eta, y-1<v<0',
 'Aplus':'h/lambda^2-A_delta/(2h)-B_delta/(2v)+E_delta/[2(v-y)]',
 'Aminus':'h/lambda^2+A_delta/[2(1-h)]-B_delta/(2v)+E_delta/[2(v+1-y)]',
 'Pplus':'B_delta+(E_delta-B_delta-2y*cplus)t+2y*cplus*t^2',
 'Pminus':'B_delta+(E_delta-B_delta+2b*cminus)t-2b*cminus*t^2',
 'cplus':'h/lambda^2-A_delta/(2h)','cminus':'h/lambda^2+A_delta/[2(1-h)]','b':'1-y',
 'factor_roots':'P_pm(t)=B_delta*(1-x_pm,1*t)*(1-x_pm,2*t); continuation follows the unfactored causal polynomial',
 'full':'C*(nu/lambda^2)^eta/cos(pi eta/2) * (J_plus+J_minus), C=-i(e.f)h(1+h)/(64pi A_delta E_delta)',
 'J_plus':'(2y/(iB_delta))^eta sum_{n=0}^2 p_n Beta(eta+n,eta) AppellF1(eta+n;eta,eta;2eta+n;x_plus1,x_plus2)',
 'p_coefficients':['b(1+b)','y(3-2y)','y^2'],
 'J_minus':'b*(2b/(iB_delta))^eta sum_{n=0}^1 a_n Beta(eta+n,eta+2) LauricellaFD3(eta+n;eta,eta,1;2eta+n+2;x_minus1,x_minus2,-b/y)',
 'a_coefficients':['1+b','-b'],
 'positive_eta_strip':'0<Re eta<1 at fixed causal transverse widths; endpoint poles are reached only by analytic continuation',
 'Laurent_plus':'(P0+2)/eta-y^2-P0 log(iB_delta/(2y))-2 log(iE_delta/(2y))+O(eta)',
 'Laurent_minus':'P0/eta+b*y+2 log y-P0 log(iB_delta/(2b))+O(eta)',
 'Laurent_full':'C*{2(P0+1)/eta+2(P0+1)log(nu/lambda^2)+b*y-y^2+2log y-P0[log(iB_delta/(2y))+log(iB_delta/(2b))]-2log(iE_delta/(2y))+O(eta)}',
 'P0':'b(1+b)',
 'nonlocal_log_B_coefficient':'+i(e.f)h(1+h)P0/(32pi A_delta E_delta)',
 'not_renormalized':'These are Laurent coefficients of the specified proper outer region. Original finite-width/discarded-slope overlaps at v=0,y can carry lambda^(2eta)/eta; no physical rapidity subtraction or full E is assigned.'}
out['correction_record']={
 'status':'CORRECTED; earlier finite-eta value superseded',
 'error':'The first polynomial implementation used 1-y in cminus where the original upper U pole requires 1-h.',
 'incorrect_formula':'cminus=h/lambda^2+A_delta/[2(1-y)]',
 'correct_formula':'cminus=h/lambda^2+A_delta/[2(1-h)]',
 'superseded_four_longitudinal_value':'-9.45015926210237094606084284264680304159774492438855553703938 + 4.05038524409058366788636836010052323748430378244120470906345 i',
 'superseded_value_is_not_used':True,
 'unchanged':'Positive branch and eta pole/finite coefficients; those coefficients depend only on endpoint polynomial values.',
 'new_checks':'Independent symbolic maps from original U and chi poles at independent h,y; direct numerical v integrals from original Aplus/Aminus.'}
out['status']='PASS'
(ROOT/'results/longitudinal_completion.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS actual proper tensor: four longitudinal integrals evaluated; elapsed',time.time()-start,flush=True)
