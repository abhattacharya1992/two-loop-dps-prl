#!/usr/bin/env python3
"""Fresh generic-x checks for the explicitly K-soft-subtracted reduced chart.

This file does not execute or modify the completed audit/convention scripts.
It reads only the current continuation's actual open quark tensor.
"""
from pathlib import Path
import json
import sympy as s
import mpmath as m

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
m.mp.dps=70
out={'checks':{}}


def symcheck(name,v,w=0):
    z=s.factor(v-w)
    assert z==0,(name,z)
    out['checks'][name]={'status':'PASS','residual':str(z)}
    print(name,'PASS',flush=True)


def numcheck(name,v,w,tol='1e-30'):
    er=abs(v-w)/max(1,abs(v),abs(w))
    assert er<m.mpf(tol),(name,v,w,er)
    out['checks'][name]={'status':'PASS','value':m.nstr(v,45),
                         'comparison':m.nstr(w,45),'relative_error':m.nstr(er,12),
                         'tolerance':tol}
    print(name,'PASS',m.nstr(er,7),flush=True)


W,C,x=s.symbols('W C x')
b=1-x
r=-C/(2*b)
q=C/(2*x)
pf=-b/(2*C**2)*(1/(W-r)-1/(W-q))-1/(4*x*C)/(W-q)**2
symcheck('generic_x_exact_partial_fraction',pf,1/((-2*b*W-C)*(2*x*W-C)**2))


def J(z,c):
    return m.pi*((-c)**(-z)-c**(-z))/m.sin(m.pi*z)


def Jp(z,c):
    return m.pi*z*((-c)**(-z-1)+c**(-z-1))/m.sin(m.pi*z)


def F(power,cc,xx,lam):
    bb=1-xx; w0=xx/lam**2
    rr=-cc/(2*bb)-w0; qq=cc/(2*xx)-w0
    return -lam**(2*power)/(2*m.pi)*(bb/(2*cc**2)*(J(-power,rr)-J(-power,qq))+Jp(-power,qq)/(4*xx*cc))


xx=m.mpf('.43'); yy=m.mpf('.37'); lam=m.mpf('.53')
ep=m.mpf('.39'); dim=2-2*ep; et=m.mpf('.07'); power=dim-et
cc=m.mpc('.71','-.13'); w0=xx/lam**2
wf=lambda w:abs(xx-lam**2*w)**power/((-2*(1-xx)*w-cc)*(2*xx*w-cc)**2)/(2*m.pi)
cuts=sorted(set([-20,-3,0,5,30,w0,m.re(-cc/(2*(1-xx))),m.re(cc/(2*xx))]))
qreal=m.quad(wf,[-m.inf]+cuts+[m.inf])
numcheck('generic_x_W_against_real_axis',F(power,cc,xx,lam),qreal,'1e-30')

tiny=m.mpc('1e-14','-2e-15')
f0=-1j*(1-xx)*xx**power/2
f1=-1j*power*lam**2*xx**(power-1)/4
numcheck('generic_x_small_C_leading',tiny**2*F(power,tiny,xx,lam),f0,'1e-12')
numcheck('generic_x_small_C_next',tiny*(F(power,tiny,xx,lam)-f0/tiny**2),f1,'1e-12')

# Exact normalized angular reduction of any actual bilinear T_ij K_i(q-K)_j.
def angular_coeff(DD,kk,qq2,aa=0):
    tt=kk**2; z=qq2+tt+aa
    A=m.hyp2f1(m.mpf('.5'),1,DD/2,4*qq2*tt/z**2)/z
    gd=((z*z-4*qq2*tt)*A-z)/(4*qq2*(DD-1))
    gp=(2*qq2-z)*(z*A-1)/(4*qq2)
    return gd,gp-gd


q2=m.mpf('.83'); kk=m.mpf('.37'); aa=-1j*m.mpf('.07')
norm=m.gamma(dim/2)/(m.sqrt(m.pi)*m.gamma((dim-1)/2))
flatten=1/(dim-1)


def angular_quad(fun):
    def integrand(u):
        if u==0:
            # The mapped endpoint has a finite limit; quadrature need not
            # sample that single point to define the integral.
            return m.mpf(0)
        th=m.pi/2*u**flatten
        wt=m.sin(th)**(dim-2)*(m.pi/2)*flatten*u**(flatten-1)
        return wt*(fun(m.cos(th))+fun(-m.cos(th)))
    return norm*m.quad(integrand,[0,m.mpf('.1'),m.mpf('.5'),1])


E=lambda z:q2+kk*kk-2*m.sqrt(q2)*kk*z+aa
gdq=angular_quad(lambda z:-kk*kk*(1-z*z)/((dim-1)*E(z)))
gpq=angular_quad(lambda z:(m.sqrt(q2)*kk*z-kk*kk*z*z)/E(z))
gd,gn=angular_coeff(dim,kk,q2,aa)
numcheck('exact_angular_metric_coefficient',gd,gdq,'1e-30')
numcheck('exact_angular_parallel_coefficient',gd+gn,gpq,'1e-30')

raw=json.loads((ROOT/'quark/lp_tensor_results.json').read_text())
Td=s.sympify(raw['euclidean_covariance_contraction'])
Tq=s.sympify(raw['Tqq'])
out['actual_tensor']={'T_delta':str(Td),'T_qq':str(Tq)}
D,ss,Tdelta,Tqq=s.symbols('D s T_delta T_qq')
A0=(-Tdelta/ss+2*Tqq/ss**2)/D
A1=(D-2)/(D*(D+2))*(Tdelta/ss**2-4*Tqq/ss**3)
out['angular_reduction']={
 'A0':'[-T_delta/q2+2*T_qq/q2^2]/D',
 'A1':'(D-2)/[D(D+2)]*[T_delta/q2^2-4*T_qq/q2^3]',
 'H_small_K':'A0*K^2+A1*K^4+O(K^6)',
 'H_large_K':'-T_delta/D+O(1/K^2)',
 'Q_shell':'H_delta remains bounded; H_parallel is at worst |K-|q||^(D-2), locally integrable for D>1',
}
tdv=4*(-dim+4*xx*yy-2*xx-2*yy+2); tqv=-4*q2
a0v=(-tdv/q2+2*tqv/q2**2)/dim
a1v=(dim-2)/(dim*(dim+2))*(tdv/q2**2-4*tqv/q2**3)
smallk=m.mpf('1e-8')
dsmall,nsmall=angular_coeff(dim,smallk,q2)
hsmall=dsmall*tdv+nsmall*tqv/q2
numcheck('actual_angular_small_K_coefficient',hsmall/smallk**2,a0v,'1e-13')
numcheck('actual_angular_next_even_coefficient',(hsmall-a0v*smallk**2)/smallk**4,a1v,'1e-12')

# Full shifted tadpole at its ORIGINAL translated regulator, not a frozen
# |x|^-eta factor multiplying an ordinary unshifted tadpole.
nu=m.mpf('1.17'); mu2=m.mpf('1.31')


def tad_shift(eeta,shift,mass2):
    dd=4-2*ep; hh=eeta/2; rr=dd/2-1; cs=shift/(m.sqrt(2)*lam)
    return (-1j*nu**eeta*(m.sqrt(2)*lam)**(-eeta)/(4*m.pi)**(dd/2)
       *m.gamma(m.mpf('.5')-hh)/m.sqrt(m.pi)*m.gamma(hh-rr)
       *mass2**(rr-hh)*m.hyp2f1(hh,hh-rr,m.mpf('.5'),-cs*cs/mass2))


def massless_pref(eeta):
    dd=4-2*ep; hh=eeta/2; rr=dd/2-1
    return (-1j*nu**eeta*(m.sqrt(2)*lam)**(-dim)/(4*m.pi)**(dd/2)
       *m.gamma(m.mpf('.5')-hh)*m.gamma(hh-rr)*m.gamma(rr)
       *m.rgamma(hh)/m.gamma(rr+m.mpf('.5')-hh))


dd=4-2*ep; rr=dd/2-1
q_slope=(-1j*(m.sqrt(2)*lam)**(-dim)/(4*m.pi)**(dd/2)
         *m.sqrt(m.pi)*m.gamma(-rr)*m.gamma(rr)/(2*m.gamma(rr+m.mpf('.5'))))
numcheck('massless_prefactor_eta_zero',massless_pref(0),0,'1e-60')
numcheck('massless_prefactor_exact_eta_slope',m.diff(massless_pref,0),q_slope,'1e-55')
mass2=-1j*m.mpf('.07')
tad0=-1j*m.gamma(ep-1)/(4*m.pi)**(2-ep)*mass2**(1-ep)
numcheck('finite_width_tad_eta_zero',tad_shift(0,xx,mass2),tad0,'1e-55')

# Exact width scaling in the moving regulator cusp, including the first
# derivative needed by the double W pole. This is the nonuniform region
# that a fixed-shift asymptotic expansion would miss.
cusp_values=[]
for width in [m.mpf('1e-3'),m.mpf('1e-6'),m.mpf('1e-9')]:
    shift=m.mpf('.8')*m.sqrt(width)
    dv=m.diff(lambda sh:tad_shift(et,sh,-1j*width),shift)
    dm=massless_pref(et)*power*shift**(power-1)
    scaled=(dv-dm)/width**((power-1)/2)
    cusp_values.append(scaled)
numcheck('moving_cusp_first_derivative_scaling_1',cusp_values[0],cusp_values[1],'1e-55')
numcheck('moving_cusp_first_derivative_scaling_2',cusp_values[1],cusp_values[2],'1e-55')
out['moving_cusp']={'power':str(power),'scaled_derivative_difference':m.nstr(cusp_values[0],45),
 'proof':'For alpha<Re p-1, local C^(1,alpha) bounds and convergence in a smaller exponent follow from this exact cusp scaling and the two large-argument hypergeometric branches. The double-pole remainder is |W-Wq|^(alpha-1).'}

# Actual K-soft overlap: raw rank-two radial integral, with its full-D
# factor, checked directly at the causal width.
measure=(m.exp(m.euler)*mu2/(4*m.pi))**ep
sphere=2*m.pi**(dim/2)/m.gamma(dim/2)/(2*m.pi)**dim
radial=measure*sphere*m.quad(lambda k:k**(dim+1)/(k*k+mass2)**2,
                            [0,m.mpf('.01'),m.mpf('.1'),1,10,m.inf])
radial_exact=dim/2*m.exp(m.euler*ep)*mu2**ep/(4*m.pi)*m.gamma(ep)*mass2**(-ep)
numcheck('actual_K_soft_Gamma_overlap',radial,radial_exact,'1e-40')
symcheck('actual_open_soft_tensor_coefficient',D*A0/2,-Tdelta/(2*ss)+Tqq/ss**2)
out['K_soft_overlap']={
 'regulator':'T_K replaces the W shift by zero in the original translated distribution; it leaves I_d(x,m2) intact.',
 'after_opposite_residue':'(1-x)/4 * I_d_MS(x,m2) * exp(gamma_E*epsilon)*mu^(2epsilon)/(4pi)*Gamma(epsilon)*(m2)^(-epsilon) * [-T_delta/(2q2)+T_qq/q2^2]',
 'm2':'-i delta; same original positive causal width',
 'massless_eta_fixed':'Leading O(eta)*(m2)^(-epsilon), generally nonuniform as delta->0',
 'eta_zero_first':'Proportional to (m2)^(1-2epsilon), vanishes for epsilon<1/2 at fixed q!=0',
 'pole_owners':'Gamma(epsilon) is the UV pole of the homogeneous K-soft extension; its massless IR partner is retained separately. I_d has its independent full-d UV poles.',
}

# The exact eta=0 subtracted graph is not identically zero at finite width.
# Its surviving hard tensor fixes a different ordered small-width power.
width=m.mpf('1e-24'); az=-1j*width
ms=measure
fd=-ms*m.gamma(1+ep)*az**(-1-ep)*m.hyp2f1(1+ep,1,m.mpf('1.5'),-q2/(4*az))/(4*(4*m.pi)**(1-ep))
fq=ms*m.gamma(2+ep)*az**(-2-ep)*m.hyp2f1(2+ep,2,m.mpf('2.5'),-q2/(4*az))/(12*(4*m.pi)**(1-ep))
full=tdv*fd+tqv*fq
soft=ms*m.gamma(ep)*az**(-ep)/(4*m.pi)**(1-ep)*(-tdv/(2*q2)+tqv/q2**2)
hard=(ms*m.gamma(1+ep)*m.beta(-ep,-ep)*q2**(-1-ep)/(4*m.pi)**(1-ep)
      *(-tdv/4+(1+ep)*tqv/(2*q2)))
numcheck('ordered_subtracted_tensor_retains_hard_piece',full-soft,hard,'1e-12')
ordered=(1-xx)/4*ms*tad_shift(0,xx,az)*(full-soft)
ordered_limit=(-1j*(1-xx)/4*ms*m.gamma(ep-1)/(4*m.pi)**(2-ep))*hard
numcheck('ordered_subtracted_power_is_one_minus_epsilon',ordered/az**(1-ep),ordered_limit,'1e-12')
out['ordered_eta_zero_after_subtraction']={
 'exact':'(1-x)/4 * tad_MS(a_delta) * T_ij*(T21_full_MS-T21_soft_MS)',
 'finite_delta_identically_zero':False,
 'leading_width_power':'a_delta^(1-epsilon)*T21_hard_MS',
 'distinction':'The uniform eta/delta majorant is not inferred from this ordered identity; its massive-branch bounds are supplied separately.',
}

# Elementary certificates used in the uniform K=0 remainder proof.
t,a=s.symbols('t a',nonnegative=True)
symcheck('hard_width_remainder_certificate',(t+a)**2-4*a*t,(t-a)**2)
out['convergence']={
 'massless_common_strip':'1/3<Re epsilon<1/2 with |Re eta| small enough that Re(3epsilon+eta)>1 and Re p>1',
 'K_zero_after_even_subtraction':'bounded kernel, radial K^(D-1); D>0',
 'q_shell':'radial |K-|q||^(D-2); D>1',
 'moving_cusp':'p>1 gives uniform C^(1,alpha) control for some alpha>0',
 'UV_full':'K^(1-6epsilon-2eta); Re(3epsilon+eta)>1',
 'UV_extension':'K^(-1-2epsilon); Re epsilon>0',
 'finite_width_K_zero_terms':['delta*K^2/(K^2+delta)^2 <= 1/4','K^4/(K^2+delta)^2 <= 1','K^2/|K^2-i delta| <= 1'],
 'joint_eta_delta':'Uniform including eta=0 at fixed lambda>0,q²>0 and interior fractions; no division by the vanishing massless prefactor in the proof.',
 'isolated_Abel_starting_domain':'2<Re d<min(3,2+Re eta), 0<Re eta<1, finite delta; original exp[-tau(x+lambda Z)^2] bounded by one on the real domain',
 'not_proved':'Full original QT.13 joint Abel/region exchange or complete endpoint family',
}
out['result']={'restricted_subtracted_reduced_chart_rapidity_finite_part':0,
 'basis':'Actual K-soft subtraction plus common convergence strip and causal-width comparison, followed by the independently evaluated O(eta) prefactor.',
 'full_endpoint':None,'finite_redefinition_introduced':False}
out['status']='PASS';out['check_count']=len(out['checks'])
(HERE/'residual_k_soft_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS:',out['check_count'],'fresh K-soft reduced-chart checks.',flush=True)
