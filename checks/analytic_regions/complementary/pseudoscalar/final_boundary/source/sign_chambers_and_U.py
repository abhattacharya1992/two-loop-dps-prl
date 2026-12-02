#!/usr/bin/env python3
"""Evaluate the generic proper V boundary in all nonzero-slope chambers,
then integrate U with the exact transported physical rapidity regulator.
"""
from pathlib import Path
import json
import sympy as s
import mpmath as m
ROOT=Path(__file__).resolve().parents[1];m.mp.dps=65
(ROOT/'results').mkdir(parents=True,exist_ok=True)
Z,c,L,E=s.symbols('Z chi L_y E_delta',nonzero=True)
w=s.symbols('w')
F=(w+1)*(w+2)/(w*(L+2*Z*w))
wl=-L/(2*Z);wm=E/(2*c);wn=wm-1
r0=2/(L*(-E)*(2*c-E))
rl=(wl+1)*(wl+2)/(wl*(2*Z)*(2*c*wl-E)*(2*c*(wl+1)-E))
rm=(wm+1)*(wm+2)/(4*c**2*wm*(L+2*Z*wm))
rn=-(wn+1)*(wn+2)/(4*c**2*wn*(L+2*Z*wn))
assert s.factor(r0+rl+rm+rn)==0
assert s.factor(rm+rn-(F.subs(w,wm)-F.subs(w,wn))/(4*c**2))==0
out={'residue_identity':'r_y+r_ell+r_m+r_n=0',
 'variables':'w=v-y, L_y=2Z y-B_delta, B_delta=B-i delta_bar, E_delta=E-i delta_bar',
 'kernel_without_prefactor':'(w+1)(w+2)/[w (L_y+2Z w)(2chi w-E_delta)(2chi(w+1)-E_delta)]',
 'prefactor':'(e.f) h(1+h)y/[2 d_p d_s]',
 'residues':{'r_y':str(r0),'r_ell':str(s.factor(rl)),'r_m':str(s.factor(rm)),'r_n':str(s.factor(rn))},
 'coincident_form':'r_m+r_n=[F(E_delta/(2chi))-F(E_delta/(2chi)-1)]/(4chi^2), F(w)=(w+1)(w+2)/[w(L_y+2Zw)]; residues at coalescing same-side poles are summed before the limit.',
 'V_integral':'i (e.f)h(1+h)y/[2d_p d_s] * [r_y+theta(-Z)r_ell+theta(-chi)(r_m+r_n)]',
 'sign_chambers':{'Z>0,chi>0':'r_y','Z<0,chi>0':'r_y+r_ell=-(r_m+r_n)','Z>0,chi<0':'r_y+r_m+r_n=-r_ell','Z<0,chi<0':'0'},
 'slope_zero_faces':'Z=0 and chi=0 are not assigned by a theta(0) choice. Their infinity/overlap limits remain separate.'}
# U integral: true absolute strip -1<Re eta<1 at fixed nonzero causal width.
h=m.mpf(3)/5;yy=m.mpf(2)/5;chi=m.mpf(2)/7;zz=m.mpf(3)/8
kv=[m.mpf(1)/3,m.mpf(1)/4,m.mpf(1)/11];lv=[m.mpf(1)/7,-m.mpf(1)/5,-m.mpf(1)/13]
AA=sum((k-l)**2 for k,l in zip(kv,lv))-1j*m.mpf(1)/19
lam=m.mpf(3)/10;nu=m.mpf(7)/5;eta=m.mpf(37)/100
shift=h/lam**2+chi-zz
up=AA/(2*h);us=-AA/(2*(1-h))
J=lambda p:m.pi*((-p)**(-eta)-p**(-eta))/m.sin(m.pi*eta)
closed=-nu**eta*lam**(-2*eta)/(4*m.pi*AA)*(J(up-shift)-J(us-shift))
def fn(u):return nu**eta*abs(h+lam**2*(chi-zz-u))**(-eta)/((2*h*u-AA)*(-2*(1-h)*u-AA))
cuts={m.mpf(-10),m.mpf(-2),m.mpf(-1),m.mpf(0),m.mpf(1),m.mpf(2),shift-m.mpf(1),shift,shift+m.mpf(1),m.mpf(10)}
for p in (up,us):
 for k in (-8,-2,0,2,8):cuts.add(m.re(p)+k*abs(m.im(p)))
quad=m.quad(fn,[-m.inf]+sorted(cuts)+[m.inf])/(2*m.pi)
err=abs(closed-quad)/max(1,abs(closed),abs(quad))
assert err<m.mpf('1e-29'),(closed,quad,err)
# Verify the eta-zero value by the closed function's symmetric analytic limit.
def of_eta(et):
 jj=lambda p:m.pi*((-p)**(-et)-p**(-et))/m.sin(m.pi*et)
 return -nu**et*lam**(-2*et)/(4*m.pi*AA)*(jj(up-shift)-jj(us-shift))
tiny=m.mpf('1e-24');zero=(of_eta(tiny)+of_eta(-tiny))/2
assert abs(zero-1j/(2*AA))<m.mpf('1e-42')
out['U_integral']={'closed':'-nu^eta lambda^(-2eta)/(4pi A_delta) * [J_eta(u_p-a/lambda^2)-J_eta(u_s-a/lambda^2)]',
 'J_eta':'pi[(-c)^(-eta)-c^(-eta)]/sin(pi eta), principal branches',
 'a':'h+lambda^2(chi-Z)','u_p':'A_delta/(2h), lower half-plane','u_s':'-A_delta/[2(1-h)], upper half-plane',
 'absolute_strip':'-1<Re eta<1 for the two-pole U integral at finite delta_bar',
 'eta_zero':'i/(2 A_delta)',
 'closed_numeric':m.nstr(closed,55),'quadrature_numeric':m.nstr(quad,55),'relative_error':m.nstr(err,12),
 'eta_zero_limit_check_error':m.nstr(abs(zero-1j/(2*AA)),12),
 'physical_regulator':'nu^eta |h+lambda^2(chi-Z-U)|^-eta, unchanged through the integration',
 'parameters':{'h':'3/5','chi':'2/7','Z':'3/8','lambda':'3/10','nu':'7/5','eta':'37/100','delta_bar':'1/19','A_delta_numeric':m.nstr(AA,55)}}
out['V_then_U']='i (e.f)h(1+h)y/2 * U_eta * [r_y+theta(-Z)r_ell+theta(-chi)(r_m+r_n)]'
out['V_then_U_eta_zero']='-(e.f)h(1+h)y/(4 A_delta) * [r_y+theta(-Z)r_ell+theta(-chi)(r_m+r_n)]'
out['scope']='Proper leading H0+H31 boundary only; remaining chi,Z,K,L integrations, slope-zero overlaps, moving-cusp matching and complete operator/Ward/forest partners are not evaluated.'
out['status']='PASS'
(ROOT/'results/sign_chambers_and_U.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS all nonzero-slope V chambers and exact transported-regulator U integral; relative error',m.nstr(err,8),flush=True)
