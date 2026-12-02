#!/usr/bin/env python3
"""Regenerate actual tensors, then evaluate the finite-v pole functional.

The H0+H31 diagnostic is a proper integral and needs no infinity convention.
The complete source23 finite-part value is explicitly a symmetric reference;
its cutoff ambiguity is retained, not called a physical endpoint assignment.
"""
from pathlib import Path
import json,time
import sympy as s
import mpmath as mp
from component_polynomials import calc,DATA
ROOT=Path(__file__).resolve().parents[1]
(ROOT/'results').mkdir(parents=True,exist_ok=True)
la,v=s.symbols('la v');db=s.Rational(1,19)
z1,z2,zm=s.Rational(1,23),s.Rational(1,29),s.Rational(1,31)
mp.mp.dps=70
out={};start=time.time()
def report(name,got,want,tol='1e-35'):
 err=abs(got-want)/max(1,abs(got),abs(want))
 assert err<mp.mpf(tol),(name,got,want,err)
 out[name]={'value':mp.nstr(got,55),'independent':mp.nstr(want,55),'relative_error':mp.nstr(err,10)}
 print(name,'PASS',mp.nstr(err,7),flush=True)
def cv(x):
 z=s.N(x,80);return mp.mpc(str(s.re(z)),str(s.im(z)))
def polyval(cc,x):
 ans=mp.mpc(0)
 for c in reversed(cc):ans=ans*x+c
 return ans
raw={}
for src in (12,23,31,4):
 raw[src]=calc(5,src)
 (ROOT/'results'/f'actual_v_polynomials_s{src}_d5.json').write_text(json.dumps(raw[src],indent=2)+'\n')
 print('fresh source',src,'dimension5',flush=True)
for dim in (6,7):
 rr=calc(dim,23)
 assert rr['numerator_coefficients']==raw[23]['numerator_coefficients']
 (ROOT/'results'/f'actual_v_polynomials_s23_d{dim}.json').write_text(json.dumps(rr,indent=2)+'\n')
 print('fresh extra-ambient-dimension agreement',dim,flush=True)
raw4=calc(4,23)
(ROOT/'results'/'actual_v_polynomials_s23_d4_physical.json').write_text(json.dumps(raw4,indent=2)+'\n')
class Family:
 def __init__(self,rr):
  self.src=rr['source'];self.N={k:s.sympify(t) for k,t in rr['numerators'].items()}
  self.D={k:s.sympify(t)+s.I*la**2*db for k,t in rr['denominators_without_width'].items()}
  self.W={k:s.sympify(t)+s.I*la**2*z for (k,t),z in zip(rr['wilson_denominators'].items(),[z1,z2,z1+z2,zm])}
  self.base=[self.D[k] for k in ('p','ell','k','m','n')]+([] if self.src==4 else [self.D['S'+str(self.src)]])
  self.terms=[]
  for name,num in self.N.items():
   ds=list(self.base);sign=1
   if name in ('H23','H31'):ds.append(self.D[name])
   elif name.startswith('W'):
    sign=-1;ik=int(name[1]);ip=int(name[-1]);kk={1:['Aw'],2:['Bw'],3:['Bw','Xw'],4:['Aw','Xw']}[ik]
    ds += [self.W[k] for k in kk]+([self.W['Yw']] if ip else [])
   self.terms.append((name,sign,num,ds))
 def tail(self,selected=None):
  ans=0
  for name,sign,num,ds in self.terms:
   if selected and name not in selected:continue
   nd=sum(s.degree(d,v) for d in ds)
   assert s.degree(num,v)<=nd-1
   lead=s.Poly(num,v).coeff_monomial(v**(nd-1))
   if lead:ans +=sign*lead/s.prod(s.Poly(d,v).LC() for d in ds)
  return s.factor(ans)
 def numeric(self,lam,selected=None):
  terms=[];poles=[];residues=[];tail=mp.mpc(0)
  for name,sign,num,ds in self.terms:
   if selected and name not in selected:continue
   np=s.Poly(num,v);cc=[cv(np.nth(j).subs(la,lam)) for j in range(np.degree()+1)]
   dd=[(cv(s.Poly(d,v).nth(1).subs(la,lam)),cv(s.Poly(d,v).nth(0).subs(la,lam))) for d in ds]
   terms.append((name,sign,cc,dd))
   for j,(aa,bb) in enumerate(dd):
    if abs(aa)==0:continue
    pp=-bb/aa;den=aa
    for k,(ak,bk) in enumerate(dd):
     if k!=j:den*=ak*pp+bk
    res=sign*polyval(cc,pp)/den
    poles.append(pp);residues.append((name,pp,res))
  tail=sum((res for name,p,res in residues),mp.mpc(0))
  upper=sum((res for name,p,res in residues if mp.im(p)>0),mp.mpc(0))
  return {'terms':terms,'poles':poles,'residues':residues,'tail':tail,'upper':upper,'symmetric_reference':1j*(upper-tail/2)}
fams={src:Family(rr) for src,rr in raw.items()}
tails={src:f.tail() for src,f in fams.items()}
assert tails[12]==tails[31]==tails[4]==0
assert tails[23]!=0
f=fams[23]
assert f.tail({'H0','H31'})==0
assert f.tail(set(k for k in f.N if k.startswith('W')))==0
assert s.factor(tails[23]-f.tail({'H23'}))==0
out['exact_infinity']={'per_source':{str(src):str(t) for src,t in tails.items()},
 'only_nonzero_source_hard':'source23/hard23',
 'proper_H0_H31':True,'Wilson_tail':0,
 'tail_definition':'F(v)=C_infinity/v+O(v^-2), before multiplying the v-independent physical regulator',
 'asymmetric_cutoff_difference':'Integral[-a R,b R]-Integral[-R,R] -> C_infinity*log(b/a)/(2pi)',
 'full_tensor_scope':'Exact specialized component, with physical epsilon and d=5 full metrics; extra unused ambient dimensions 6 and 7 agree. The nonzero component disproves an identically zero tensor tail, but is not a complete generic-invariant tail polynomial.'}
# Symbolic leading outer rational function, with all transverse denominator invariants retained.
co=lambda p,j:s.Poly(p,la).coeff_monomial(la**j)
h,y,Z,chi,U=[DATA[k] for k in ('h','y','Z','chi','U')]
base0=s.prod(co(f.D[k],2) for k in ('p','ell','m','n','S23'))*(-2*(1-h)*v)
H=co(f.N['H0'],0)+co(f.N['H23'],2)/co(f.D['H23'],2)+co(f.N['H31'],0)/(2*h*(y-v))
WW=sum(co(f.N[f'W{i}P{j}'],2)/(Z+s.I*z2)/(h if i==3 else 1)/(y-v if j else 1) for i in (2,3) for j in (0,1))
outer=s.cancel((H-WW)/base0)
C0=s.factor(s.limit(v*outer,v,0))
Cy=s.factor((-co(f.N['H31'],0)/(2*h*base0)).subs(v,y))
pp,qq=s.fraction(outer);assert s.degree(qq,v)-s.degree(pp,v)==1
Cinf=s.factor(s.Poly(pp,v).LC()/s.Poly(qq,v).LC())
assert s.factor(Cinf-s.limit(la**10*tails[23],la,0))==0
inner=s.I*C0/2
proper=s.I*Cy
ref=s.I*(C0+Cy-Cinf/2)
boundary=ref-inner
pairs=s.I*(C0-Cinf)/2
K,L,Q=[DATA[k] for k in ('K','L','q')]
eu=lambda a,b:sum(x*y for x,y in zip(a,b))
A=eu([a-b for a,b in zip(K,L)],[a-b for a,b in zip(K,L)])
B=eu(L,L);E=eu([a-b for a,b in zip(Q,K)],[a-b for a,b in zip(Q,K)])
ef=-(DATA['e'][0]*DATA['f'][0]+DATA['e'][1]*DATA['f'][1])
dp=2*h*U-A+s.I*db;ds=-2*(1-h)*U-A+s.I*db
Cy_generic=ef*h*(1+h)*y/(dp*ds*(2*y*Z-B+s.I*db)*(-E+s.I*db)*(2*chi-E+s.I*db))
assert s.factor(Cy-Cy_generic)==0
out['leading_boundary']={
 'outer_rational':str(s.factor(outer)),
 'n0':str(s.factor(co(f.N['H0'],0))),'n23':str(s.factor(co(f.N['H23'],2))),'n31':str(s.factor(co(f.N['H31'],0))),
 'w2_P0':str(s.factor(co(f.N['W2P0'],2))),'w2_P1':str(s.factor(co(f.N['W2P1'],2))),
 'w3_P0':str(s.factor(co(f.N['W3P0'],2))),'w3_P1':str(s.factor(co(f.N['W3P1'],2))),
 'C0_exact':str(C0),'Cy_exact':str(Cy),'Cinf_exact':str(Cinf),
 'proper_residue_exact':str(s.factor(proper)),
 'inner_symmetric_reference_exact':str(s.factor(inner)),
 'full_symmetric_reference_exact':str(s.factor(ref)),
 'full_minus_inner_exact':str(s.factor(boundary)),
 'hard23_minus_W_boundary_exact':str(s.factor(pairs)),
 'proper_residue_numeric':mp.nstr(cv(proper),55),
 'full_minus_inner_numeric':mp.nstr(cv(boundary),55),
 'full_symmetric_reference_numeric':mp.nstr(cv(ref),55),
 'Cinf_numeric':mp.nstr(cv(Cinf),55),
 'generic_proper_result':'i (e.f) h(1+h)y/[d_p d_s (2yZ-B+i delta_bar)(-E+i delta_bar)(2chi-E+i delta_bar)] for Z>0,chi>0',
 'generic_proper_kernel':'(e.f)h(1+h)y(v+1-y)(v+2-y)/[2 d_p d_s (v-y-i0) d_ell(v) d_m(v) d_n(v)]',
 'generic_other_signs':'i[Cy+theta(-Z)C_ell+theta(-chi)(C_m+C_n)], residues of the displayed proper rational kernel; slope-zero faces require separate matching.'}
# Finite-width contour reduction from actual unexpanded numerators.
sequence=[]
for den in (5,10,20,40,80,160,320):
 lam=s.Rational(1,den);rr=f.numeric(lam)
 pp=f.numeric(lam,{'H0','H31'})
 norm=mp.mpf(1)/den**10
 val=norm*pp['symmetric_reference']
 refval=norm*rr['symmetric_reference']
 assert abs(pp['tail']*norm)<mp.mpf('1e-55')
 sequence.append({'lambda':str(lam),'proper_scaled':mp.nstr(val,55),'proper_error':mp.nstr(abs(val-cv(proper)),15),
  'full_scaled_symmetric_reference':mp.nstr(refval,55),'full_error':mp.nstr(abs(refval-cv(ref)),15)})
 print('finite lambda',lam,'proper error',mp.nstr(abs(val-cv(proper)),8),flush=True)
assert mp.mpf(sequence[-1]['proper_error'])<mp.mpf('0.03')
assert mp.mpf(sequence[-1]['full_error'])<mp.mpf('2')
# The proper H0+H31 integral: independent convergent real-axis quadrature.
lam=s.Rational(1,5);rr=f.numeric(lam,{'H0','H31'})
combined=s.Poly(s.expand(f.N['H0']*f.D['H31']+f.N['H31']),v)
assert combined.degree()<=3
cc=[cv(combined.nth(j).subs(la,lam)) for j in range(combined.degree()+1)]
dd=[(cv(s.Poly(d,v).nth(1).subs(la,lam)),cv(s.Poly(d,v).nth(0).subs(la,lam))) for d in f.base+[f.D['H31']]]
norm=mp.mpf(1)/5**10
def proper_real(t):return norm*polyval(cc,t)/mp.fprod(a*t+b for a,b in dd)
cuts={mp.mpf(-5),mp.mpf(-2),mp.mpf(-1),mp.mpf(0),mp.mpf(1),mp.mpf(2),mp.mpf(5)}
for p in rr['poles']:
 for scale in (-8,-2,0,2,8):cuts.add(mp.re(p)+scale*abs(mp.im(p)))
quad=mp.quad(proper_real,[-mp.inf]+sorted(cuts)+[mp.inf])/(2*mp.pi)
report('proper_finite_width_real_integral',norm*rr['symmetric_reference'],quad,'1e-38')
# Exact rational partial-fraction antiderivative also evaluates arbitrary cutoffs.
rr=f.numeric(s.Rational(1,10))
Rcut=mp.mpf('1e11');ratio=mp.mpf(2)
# Difference between [-R,2R] and [-R,R] only integrates the positive tail,
# so there is no branch ambiguity in this independently evaluated logarithm.
diff=sum((res*mp.log((ratio*Rcut-p)/(Rcut-p)) for name,p,res in rr['residues']),mp.mpc(0))/(2*mp.pi)
expected=rr['tail']*mp.log(ratio)/(2*mp.pi)
report('exact_asymmetric_cutoff_increment',mp.mpf('1e-10')*diff,mp.mpf('1e-10')*expected,'1e-9')
out['finite_width_sequence']=sequence
out['finite_width_functional']={
 'reference':'i sum_(Im pole>0) Res F - i C_infinity/2; all poles and residues are obtained from actual finite-width rational factors.',
 'proper_pair':'For H0+H31, C_infinity=0 exactly and the expression is an ordinary absolutely convergent real integral.',
 'residue':'For each term N/prod D_j, Res at v_j = N(v_j)/[D_j_prime prod_(k!=j)D_k(v_j)], with its actual sign and numerator polynomial.',
 'normalization':'dv/(2pi); lambda^10 normalization for the source23 integrated boundary, physical regulator factored exactly because it is independent of v.',
 'full_source_warning':'The full source sum retains the same nonzero source23/hard23 infinity coefficient. Therefore this one-dimensional rational family and its v-independent rapidity/Abel factors do not alone fix an arbitrary endpoint completion.',
 'unresolved':'Joint original integration order/infinity prescription, integration over U,Z,chi and K,L, moving transported cusp, physical evanescent operator projections and full Ward/forest/operator partners.'}
out['kinematics']={'h':'3/5','y':'2/5','chi':'2/7','Z':'3/8','U':'7/13',
 'physical_transverse_K':'(1/3,1/4)','evanescent_K':'1/11',
 'physical_transverse_L':'(1/7,-1/5)','evanescent_L':'-1/13',
 'physical_transverse_q':'(1/6,1/8)','evanescent_q':'2/17',
 'e':'(0,1,2,0,0)','f':'(0,3,-1,0,0)','e_dot_f':'-1',
 'P':'(1,0,0,1,0)','R':'(1/2,0,0,-1/2,0)',
 'dimension':'5 with physical four-dimensional epsilon; 6,7 extra unused dimensions checked independently',
 'delta':'lambda^2/19','sigma1':'lambda^2/23','sigma2':'lambda^2/29','sigma_m':'lambda^2/31','sigma_partial_sum':'sigma1+sigma2',
 'regulator':'nu^eta |h+lambda^2(chi-Z-U)|^-eta, exactly independent of v, not replaced by a regulator on the soft daughter',
 'color_phase':'Source weight -1/2 included. Overall +i g_s^4 c_A1 c_A2 C_A^2 delta^(aa_prime) and graph multiplicities remain external.',
 'A_exact':str(A),'B_exact':str(B),'E_exact':str(E)}
out['status']='PASS: evaluated proper boundary and explicit unresolved marginal completion; no full matching correction.'
(ROOT/'results'/'boundary_analysis.json').write_text(json.dumps(out,indent=2)+'\n')
print(out['status'],'elapsed',time.time()-start,flush=True)
