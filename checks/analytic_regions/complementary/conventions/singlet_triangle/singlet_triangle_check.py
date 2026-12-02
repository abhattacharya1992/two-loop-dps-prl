#!/usr/bin/env python3
"""Source-only actual BMHV AVV numerator and hard-invariant analytic check.

No external files, anomaly coefficient, scalar-channel result or fit is loaded.
The formal-d Clifford contraction uses symbolic multiplicity d-4 for hat axes.
"""
from pathlib import Path
from itertools import product
import json
import sympy as s
import mpmath as m

HERE=Path(__file__).resolve().parent
RESULTS=HERE/'results'
RESULTS.mkdir(parents=True,exist_ok=True)
m.mp.dps=65
d,ep,x,y,q1,q2,beta,gamma=s.symbols('d epsilon x y q1 q2 beta gamma')
checks={}

def check(name,value):
    assert value,name
    checks[name]={'status':'PASS'}
    print(name,'PASS',flush=True)

def numcheck(name,a,b,tol='1e-35'):
    err=abs(a-b)/max(1,abs(a),abs(b))
    assert err<m.mpf(tol),(name,a,b,err)
    checks[name]={'status':'PASS','value':m.nstr(a,43),'comparison':m.nstr(b,43),
                  'relative_error':m.nstr(err,12),'tolerance':tol}
    print(name,'PASS',m.nstr(err,6),flush=True)

def blade_product(a,b):
    w=list(a);fac=s.S.One
    for j in b:
        fac*=(-1)**sum(i>j for i in w)
        if j in w:
            fac*=1 if j==0 else -1
            w.remove(j)
        else:
            w.append(j);w.sort()
    return fac,tuple(w)

def mul(*words):
    out={():s.S.One}
    for word in words:
        nxt={}
        for a,ca in out.items():
            for b,cb in word.items():
                f,c=blade_product(a,b)
                nxt[c]=nxt.get(c,0)+f*ca*cb
        out=nxt
    return out

def scale(z,w):return {k:z*v for k,v in w.items()}
def G(j,lower=False):return {(j,):s.Integer(-1 if lower and j else 1)}
G5={(0,1,2,3):s.I}
def tr(*words):return s.expand(4*mul(*words).get((),0))
def slash(v):return {(j,):v[j]*(1 if j==0 else -1) for j in range(len(v)) if v[j]!=0}
def vv(a,b,z=1):return [a[j]+z*b[j] for j in range(len(a))]
def vs(z,a):return [z*v for v in a]
def dot(a,b):return sum(a[j]*b[j]*(1 if j==0 else -1) for j in range(len(a)))

P=[s.S.One,0,0,s.S.One]
R=[s.Rational(1,2),0,0,-s.Rational(1,2)]
H=vv(vv(vs(x,P),vs(y,R)),[0,q1,q2,0])
V=vv(vs(beta,P),vs(gamma,H))
aa=vs(-1,V);bb=vv(P,V,-1);cc=vv(H,V,-1)
v2=vv(vv(vs(2-d,H),vs(d-6,P)),vs(d+2,V))
Saa,Sbb,Scc,Sv2=map(slash,[aa,bb,cc,v2])
check('lightcone_kinematics',s.expand(dot(P,P))==0 and dot(P,R)==1 and s.expand(dot(P,H)-y)==0)
hard_s=s.expand(dot(H,H));hard_t=s.expand(dot(vv(P,H,-1),vv(P,H,-1)))
check('two_hard_invariants_and_nonzero_Gram',s.expand(hard_s-(2*x*y-q1*q1-q2*q2))==0 and s.expand(hard_s-hard_t-2*y)==0)

def polynomial_record(p):
    return [{'beta_power':int(mon[0]),'gamma_power':int(mon[1]),'coefficient':str(s.factor(c))}
            for mon,c in s.Poly(s.expand(p),beta,gamma).terms() if c!=0]

def simplex_polynomial_integral(p):
    return s.expand(sum(c*s.factorial(j)*s.factorial(k)/s.factorial(j+k+2)
                        for (j,k),c in s.Poly(s.expand(p),beta,gamma).terms()))

numerators={};raw={};nzero=0
for mu,la,rho in product(range(4),repeat=3):
    axial=mul(G(rho),G5)
    N0=tr(Saa,G(mu),Sbb,G(la),Scc,axial)
    N2=0
    for al in range(5):
        mult=s.S.One if al<4 else d-4
        N2+=mult*(tr(G(al,True),G(mu),G(al),G(la),Scc,axial)
                  +tr(G(al,True),G(mu),Sbb,G(la),G(al),axial)
                  +tr(Saa,G(mu),G(al,True),G(la),G(al),axial))
    N2=s.expand(N2)
    assert s.expand(N2-tr(Sv2,G(mu),G(la),axial))==0
    col=-2*beta*(1-beta)*P[mu]*tr(slash(P),G(la),slash(H),axial)
    assert s.expand(N0.subs(gamma,0)-col)==0
    if mu in (1,2):assert N0.subs(gamma,0)==0
    UV=simplex_polynomial_integral(N2)
    UVexpected=(d-4)/3*tr(slash(vv(vs(2,P),H,-1)),G(mu),G(la),axial)
    assert s.expand(UV-UVexpected)==0
    key=f'{mu},{la},{rho}'
    numerators[key]={'N0':polynomial_record(N0),'S2':polynomial_record(N2)}
    raw[(mu,la,rho)]=(N0,N2)
    nzero+=int(N0==0 and N2==0)
check('actual_full_d_BMHV_quadratic_numerator_all_64_components',True)
check('actual_open_collinear_coefficient_all_64_components',True)
check('physical_transverse_numerator_divisible_by_gamma',True)
check('evanescent_UV_parameter_average_all_64_components',True)
for mu,rho in product(range(4),repeat=2):
    axial=mul(G(rho),G5)
    assert tr(Saa,G(mu),Sbb,G(4),Scc,axial)==0
for rho in range(4):
    assert tr(Saa,G(4),Sbb,G(4),Scc,mul(G(rho),G5))==0
check('hat_exchange_support_vanishes_for_physical_external_momenta',True)

# Reverse the full word and physical fermion arrows. This preserves BMHV
# even with an independent hatted loop component; gamma5 is not commuted.
for j in range(4):
    axial=mul(G(j),G5)
    cc_ax={blade:(-1)**(len(blade)*(len(blade)+1)//2)*coef for blade,coef in axial.items()}
    assert all(s.expand(cc_ax[k]-axial[k])==0 for k in axial)
u=[s.Rational(7,5),s.Rational(1,3),-s.Rational(2,7),s.Rational(1,5),s.Rational(2,5)]
P5=P+[0];H5=H+[0]
su,sup,suh=map(slash,[u,vv(u,P5),vv(u,H5)])
for mu,la,rho in product(range(4),repeat=3):
    ga=mul(G(rho),G5)
    direct=tr(su,G(mu),sup,G(la),suh,ga)
    reverse=tr(ga,scale(-1,suh),G(la),scale(-1,sup),G(mu),scale(-1,su))
    assert s.expand(direct-reverse)==0
check('AVV_reverse_orientation_adds_with_hatted_loop_component',True)

def moment(a,b,k,nu,S,T):
    return (m.beta(k+1-nu,a+b+2-nu)*m.beta(a+1,b+1)*T**(-nu)
            *m.hyp2f1(nu,a+1,a+b+2,1-S/T))

def beta_quad(A,B):
    return (m.mpf('.5')**A/A*m.quad(lambda u:(1-m.mpf('.5')*u**(1/A))**(B-1),[0,1])
           +m.mpf('.5')**B/B*m.quad(lambda u:(1-m.mpf('.5')*u**(1/B))**(A-1),[0,1]))

def contour_moment(a,b,k,nu,S,T,kappa):
    def fun(t):
        z=t+1j*kappa*t*(1-t)
        dz=1+1j*kappa*(1-2*t)
        return dz*z**a*(1-z)**b*(T+(S-T)*z)**(-nu)
    return beta_quad(k+1-nu,a+b+2-nu)*m.quad(fun,[0,m.mpf('.2'),m.mpf('.5'),m.mpf('.8'),1])

S=m.mpc('2.31','-.13');T=m.mpc('1.27','-.09')
for a,b,k,nu in [(0,0,0,m.mpf('.77')),(0,1,1,m.mpf('1.23')),
                 (2,0,0,m.mpf('.23')),(0,0,1,m.mpf('.23'))]:
    numcheck(f'parameter_moment_Euclidean_{a}_{b}_{k}_{nu}',moment(a,b,k,nu,S,T),contour_moment(a,b,k,nu,S,T,0),'1e-35')

xv=m.mpf('.43');yv=m.mpf('.37');q1v=m.mpf('.08');q2v=m.mpf('.05')
sv=2*xv*yv-q1v*q1v-q2v*q2v
tv=-2*(1-xv)*yv-q1v*q1v-q2v*q2v
tiny=m.mpf('1e-45');Sp=-sv-1j*tiny;Tp=-tv-1j*tiny
for a,b,k,nu in [(0,0,0,m.mpf('.77')),(0,1,1,m.mpf('1.23')),(0,0,0,m.mpf('.23'))]:
    numcheck(f'physical_causal_contour_moment_{a}_{b}_{k}_{nu}',moment(a,b,k,nu,Sp,Tp),contour_moment(a,b,k,nu,Sp,Tp,m.mpf('.6')),'1e-32')

ee=m.mpf('-.23')
tri_param=-1j*m.gamma(1+ee)/(4*m.pi)**(2-ee)*moment(0,0,0,1+ee,Sp,Tp)
rg=m.gamma(1+ee)*m.gamma(1-ee)**2/m.gamma(1-2*ee)
tri_scalar=1j*rg/(4*m.pi)**(2-ee)*(Sp**(-ee)-Tp**(-ee))/(ee**2*(sv-tv))
numcheck('two_mass_scalar_triangle_exact',tri_param,tri_scalar,'1e-40')

ir=(Sp+Tp)/(2*(Sp-Tp)**2)-Sp*Tp*(m.log(Sp)-m.log(Tp))/(Sp-Tp)**3
def ir_fun(z):
    r=z+1j*m.mpf('.6')*z*(1-z)
    return (1+1j*m.mpf('.6')*(1-2*z))*r*(1-r)/(Tp+(Sp-Tp)*r)
numcheck('actual_open_IR_coefficient_hard_log',ir,m.quad(ir_fun,[0,m.mpf('.5'),1]),'1e-40')

# One actual physical open component evaluated from its generated polynomial.
ee=m.mpf('.23')
sub={x:s.Rational(43,100),y:s.Rational(37,100),q1:s.Rational(8,100),q2:s.Rational(5,100),d:4-2*s.Rational(23,100)}
def component_value(use_quad=False):
    p0,p2=raw[(1,2,0)]
    total=[]
    for poly,nu in [(p0,1+ee),(p2,ee)]:
        acc=0
        for (j,k),co in s.Poly(poly,beta,gamma).terms():
            cv=m.mpc(str(s.re(co.subs(sub)).evalf(60)),str(s.im(co.subs(sub)).evalf(60)))
            if cv:
                mm=(contour_moment(0,j,k,nu,Sp,Tp,m.mpf('.6')) if use_quad
                    else moment(0,j,k,nu,Sp,Tp))
                acc+=cv*mm
        total.append(acc)
    return 1j/(4*m.pi)**(2-ee)*(-m.gamma(1+ee)*total[0]+m.gamma(ee)*total[1]/2)
value=component_value(False)
numcheck('actual_AVV_component_all_parameter_moments',value,component_value(True),'1e-30')

# Explicit fixed contour lower bound at q=0, valid in an analytic q ball.
kap=m.mpf('.6');L=2*yv;r0=1-xv
bound=L*min(min(r0,1-r0)/2,kap*r0*(1-r0)/4)
minimum=min(abs(2*(1-xv)*yv-L*(t+1j*kap*t*(1-t))) for t in [m.mpf(j)/400 for j in range(401)])
check('fixed_hard_contour_has_positive_uniform_lower_bound',minimum>=bound>0)
cross_t=s.expand(hard_t.subs({x:1-x,y:1-y,q1:-q1,q2:-q2},simultaneous=True))
check('crossed_hard_partner_map',s.expand(cross_t-(-2*x*(1-y)-q1*q1-q2*q2))==0)
hard_s2=2*(1-x)*(1-y)-q1*q1-q2*q2
jac=s.factor(s.det(s.Matrix([hard_s,hard_s2]).jacobian([x,y])))
check('fixed_hard_invariant_fraction_Jacobian',s.expand(jac-4*(x-y))==0)
dx=-1/(2*(x-y));dy=1/(2*(x-y))
check('analytic_fraction_flow_and_rapidity_arguments',
      s.simplify(2*y*dx+2*x*dy-1)==0
      and s.simplify(-2*(1-y)*dx-2*(1-x)*dy-1)==0
      and s.simplify(-dx+dy-1/(x-y))==0)

result={
 'status':'PASS','check_count':len(checks),'checks':checks,
 'source_inputs':'None; actual specified trace and kinematics are encoded directly.',
 'BMHV':{'gamma5':'+i gamma0 gamma1 gamma2 gamma3','tr1':4,
          'full_d_contraction':'four physical axes plus symbolic (d-4) hat multiplicity',
          'N0':'tr[slash(a) gamma_mu slash(b) gamma_lambda slash(c) Gamma_A_rho]',
          'S2':'tr[slash(v2) gamma_mu gamma_lambda Gamma_A_rho]',
          'v2':'(2-d)H+(d-6)P+(d+2)(beta P+gamma H)',
          'parameter_UV_average':'(d-4)/3*tr[(2slash(P)-slash(H)) gamma_mu gamma_lambda Gamma_A_rho]',
          'evanescent_UV_piece_retained':True},
 'moment_rule':{'M_abc_nu':'B(c+1-nu,a+b+2-nu)*B(a+1,b+1)*T^-nu*2F1(nu,a+1;a+b+2;1-S/T)',
                'loop':'i/(4pi)^(d/2)*[-Gamma(1+epsilon)*integral N0 Delta^(-1-epsilon)+Gamma(epsilon)/2*integral S2 Delta^(-epsilon)]',
                'MS_measure':'multiply by (exp(gamma_E)*mu²/(4pi))^epsilon',
                'S':'-p3²-i0','T':'-(P-p3)²-i0'},
 'IR':{'actual_boundary':'N0|gamma=0=-2beta(1-beta)P_mu tr[slash(P)gamma_lambda slash(H)Gamma_A_rho]',
       'physical_transverse_projection':'annihilates the open collinear pole exactly',
       'unprojected_poles':'retained as analytic hard-invariant coefficients, not set to zero'},
 'orientation':{'AVV_pair':'adds','one_pair_color':'2 T_F delta_ac',
                'double_pair_color':'4 T_F² delta_ab','flavor':'(sum_f a1_f)(sum_g a2_g), left open'},
 'analyticity':{'fixed_contour':'r=t+i*kappa*t*(1-t),0<=t<=1,kappa>0',
               'q0_lower_bound':'2y*min(min(x,1-x)/2,kappa*x*(1-x)/4)>0',
               'projected_initial_domain':'1/2<Re epsilon<1; then meromorphic continuation',
               'open_IR_coefficients':'analytic on same local causal hard-invariant sheet',
               'regulator':'Only if fixed exchange belongs to declared R_eta class: (nu/(1-x+y))^eta. It is independent of explicit transverse q at fixed fractions and analytic through the induced fraction dependence in a nonthreshold fixed-hard-invariant limit.',
               'fixed_hard_invariants':'Jacobian d(s3,s4)/d(x,y)=4(x-y); away x=y the induced x(qT²),y(qT²) are analytic and preserve the contour bound on a smaller neighborhood.',
               'crossed_map':'x->1-x,y->1-y,q->-q; kprime²=-2x(1-y)-q²; rapidity absolute argument=x+1-y>0',
               'beam_reflection':'preserves nonzero hard invariant/Gram conditions',
               'LP_nonanalytic_q_contribution':0,
               'analytic_hard_amplitude':'Generally nonzero; no complete closed hard amplitude claimed.',
               'local_counterterms':'Preserve analyticity; no anomaly normalization needed for this classification.',
               'full_axial_endpoint':None},
 'actual_component_example':{'mu_lambda_rho':[1,2,0],'epsilon':str(ee),'x':str(xv),'y':str(yv),'q1':str(q1v),'q2':str(q2v),'raw_loop_value':m.nstr(value,43)},
 'open_numerator_polynomials':numerators,
}
(RESULTS/'singlet_triangle_checks.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS:',len(checks),'actual-numerator and hard-triangle checks.',flush=True)
