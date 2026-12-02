#!/usr/bin/env python3
"""Fresh open-tensor extraction; no archived numerator polynomial is read."""
from pathlib import Path
import json,time
import sympy as s
import tail_tensor_components as tc
ROOT=Path(__file__).resolve().parents[1];(ROOT/'results').mkdir(parents=True,exist_ok=True)
h,y,v,U,Z,chi=s.symbols('h y v U Z chi')
xs=s.symbols('Kx Lx Qx');ys=s.symbols('Ky Ly Qy');hs=s.symbols('Kh Lh Qh')
trans=tuple(z for tup in zip(xs,ys,hs) for z in tup)
vec=[s.Matrix([xs[i],ys[i],hs[i]]) for i in range(3)]
e1,e2,f1,f2,db=s.symbols('e1 e2 f1 f2 delta_bar')
ef=-(e1*f1+e2*f2)
ex=s.Matrix([-(e1*xs[i]+e2*ys[i]) for i in range(3)])
fx=s.Matrix([-(f1*xs[i]+f2*ys[i]) for i in range(3)])
raw={};tic=time.time()
for ei,fi in ((1,1),(1,2)):
 tc.DATA['e']=[s.Rational(ei==1),s.Rational(ei==2)];tc.DATA['f']=[s.Rational(fi==1),s.Rational(fi==2)]
 rr=tc.calc(5,23);raw[(ei,fi)]=rr
 (ROOT/'results'/f'tail_tensor_component_{ei}{fi}.json').write_text(json.dumps(rr,indent=2)+'\n')
 print('fresh basis component',ei,fi,flush=True)
p11=s.Poly(s.sympify(raw[(1,1)]['constant_term']),*trans)
p12=s.Poly(s.sympify(raw[(1,2)]['constant_term']),*trans)
Ms=s.zeros(3);Mh=s.zeros(3);B=s.zeros(3)
for i in range(3):
 for j in range(i,3):
  scalar=-p11.coeff_monomial(ys[i]*ys[j])
  hat=-p11.coeff_monomial(hs[i]*hs[j])
  Ms[i,j]=Ms[j,i]=s.factor(scalar/(1 if i==j else 2))
  Mh[i,j]=Mh[j,i]=s.factor(hat/(1 if i==j else 2))
for i in range(3):
 for j in range(3):
  B[i,j]=s.factor(p11.coeff_monomial(xs[i]**2)+Ms[i,i]) if i==j else s.factor(p12.coeff_monomial(xs[i]*ys[j]))
Mf=Mh;Mb=Ms-Mh
rec=ef*sum(Mf[i,j]*(vec[i].dot(vec[j]))+Mb[i,j]*(xs[i]*xs[j]+ys[i]*ys[j]) for i in range(3) for j in range(3))+(ex.T*B*fx)[0]
assert s.expand(rec.subs({e1:1,e2:0,f1:1,f2:0})-p11.as_expr())==0
assert s.expand(rec.subs({e1:1,e2:0,f1:0,f2:1})-p12.as_expr())==0
# A new generic-probe contraction checks reconstruction and a new ambient
# dimension checks that no free metric trace was replaced by the physical 4.
tc.DATA['e']=[s.Rational(1),s.Rational(2)];tc.DATA['f']=[s.Rational(3),s.Rational(-1)]
generic=tc.calc(5,23);extra=tc.calc(6,23)
actual=s.sympify(generic['constant_term'])
assert s.expand(actual-rec.subs({e1:1,e2:2,f1:3,f2:-1}))==0
assert s.expand(actual-s.sympify(extra['constant_term']))==0
print('fresh generic-probe and ambient-dimension reconstruction PASS',flush=True)
# Coefficients of the actual energy perturbations, not a fit to points.
g=ef*h*(1-h)*(1+h);n0=g*v*(v+1-y)*(v+2-y)
zcoef=-2*y*n0;chicoef=2*y*g*v*(1-y)*(v+1-y)
for coords,expected in [('U',s.S.Zero),('Z',zcoef),('chi',chicoef)]:
 got=s.sympify(generic['coordinate_coefficients'][coords]);want=expected.subs({e1:1,e2:2,f1:3,f2:-1})
 assert s.expand(got-want)==0
# Independent known leading G numerator follows at v=0, with barred and full
# invariants left distinct until this exact component representation.
a=vec[0]-vec[1];b=vec[0]-vec[2]
cc=h+y-2*h*y;bb=(h-y)**2+2*h*(1-h)*y*(1-y)
ea=-(e1*a[0]+e2*a[1]);fa=-(f1*a[0]+f2*a[1]);eb=-(e1*b[0]+e2*b[1]);fb=-(f1*b[0]+f2*b[1])
FA=cc*ef*(a[0]*b[0]+a[1]*b[1])+(bb+1-cc)*ea*fb+(cc-1)*eb*fa
assert s.expand(rec.subs(v,0)+8*y*(1-h)*FA)==0
# Original finite-width inverse-port identity, in the leading outer family.
Hv=(vec[2]-vec[0]+vec[1]).dot(vec[2]-vec[0]+vec[1])-s.I*db
Ev=(vec[2]-vec[0]).dot(vec[2]-vec[0])-s.I*db
DH=2*y*(Z-chi)-Hv;DN=2*(v+1-y)*chi-Ev
Q=rec-n0*Hv-y*g*v*(v+1)*Ev
n=zcoef*Z+chicoef*chi+rec
assert s.expand(n-(-n0*DH-y*g*v*(v+1)*DN+Q))==0
matrices={name:[[str(s.factor(M[i,j]/(1-h))) for j in range(3)] for i in range(3)] for name,M in [('full',Mf),('barred',Mb),('probe',B)]}
S=s.Matrix([[0,0,1],[-1,0,1],[0,-1,1]])  # old (K,L,q) from (a,b,k)
natural={name:s.simplify(S.T*M*S/(1-h)) for name,M in [('full',Mf),('barred',Mb),('probe',B)]}
rv=v+1-y;sv=v+2-y;Rpair=rv*sv
tau=h*(h+1)*v;rho=h*v*(h-1)*Rpair;kappa=h*h*v*Rpair;alpha=-tau*y*rv
Aaux=(-4*y*cc+v*((3-5*y)*h*h+(1-9*y)*h+2*y)
 +v*v*((13-2*y)*h*h+7*h)/2+h*h*v**3)
Paux=(-8*y*(bb+1-cc)
 +v*(2*h*h*(15*y*y-7*y-1)+2*h*(-9*y*y+y+3)+12*y*y-4*y-4)
 +v*v*(-h*h*(13*y+3)+h*(9-y)-2*y-6)+v**3*(-h*h+3*h-2))
Qaux=(-8*y*(cc-1)+v*(h*h*(4-6*y)-14*h*y+4*y+4)
 +v*v*(h*h*(10-y)+h*(y+4)+6-2*y)+v**3*(h*h-h+2))
simple_full=alpha*s.Matrix([[0,1,0],[1,1,-1],[0,-1,0]])
simple_bar=s.Matrix([[rho,Aaux,-kappa],[Aaux,tau*(v*v+10*v+4),tau*(-2*v*v+2*v*y-13*v+10*y-6)/2],[-kappa,tau*(-2*v*v+2*v*y-13*v+10*y-6)/2,tau*Rpair]])
simple_probe=s.Matrix([[-rho,Paux,v*(h-2)*(h-1)*Rpair],
 [Qaux,tau*(v*v-6*v*y+10*v-4*y+4),tau*(-v*v+v*y-10*v+6*y-4)],
 [-v*(h*h-h+2)*Rpair,-tau*(v*v-7*v*y+3*v+6*y*y-6*y+2),tau*Rpair]])
for name,M in [('full',simple_full),('barred',simple_bar),('probe',simple_probe)]:
 assert all(s.expand(z)==0 for z in natural[name]-M),name
out={'basis':['K','L','q'],'overall_factor':'1-h',
 'tensor':'T(v)=(1-h){(e.f) sum_ij [Mfull_ij X_i.dot_E.X_j+Mbar_ij barX_i.dot_E.barX_j] + sum_ij Mprobe_ij (e.X_i)(f.X_j)}',
 'matrices':matrices,
 'compact_basis':['a=K-L','b=K-q','k=K'],
 'compact_matrices':{name:[[str(s.factor(z)) for z in row] for row in M.tolist()] for name,M in natural.items()},
 'compact_auxiliaries':{'r':'v+1-y','s':'v+2-y','R':'r*s','tau':'h(h+1)v','rho':'h*v*(h-1)*R','kappa':'h^2*v*R','alpha':'-tau*y*r','c':str(cc),'beta':str(bb),'A(v)':str(s.factor(Aaux)),'P(v)':str(s.factor(Paux)),'Q(v)':str(s.factor(Qaux))},
 'numerator':'n23=−2y n0 Z+2y g v(1-y)(v+1-y)chi+T(v)',
 'g':'(e.f)h(1-h)(1+h)','n0':'g v(v+1-y)(v+2-y)',
 'inverse_port_identity':'n23=−n0 D_H−y g v(v+1)D_n+Q(v)',
 'Q':'T(v)−n0 H_delta−y g v(v+1)E_delta',
 'explicit_width_remnant':'+i delta_bar [n0+y g v(v+1)] in Q relative to real H_T,E_T',
 'formal_d_argument':'Every unrestricted sewn index is either anchored to a physical epsilon/probe or carried by a transverse momentum; no unanchored full-metric cycle occurs. The transverse degree is exactly two, so the evanescent component products lift uniquely to full-minus-barred dot products by orthogonal symmetry. A fresh sixth-dimension contraction agrees identically.',
 'checks':{'fresh_component_11':True,'fresh_component_12':True,'fresh_generic_probes':True,'fresh_extra_ambient_dimension':True,'independent_h_y_energy_coefficients':True,'finite_width_inverse_port_identity':True,'v0_known_G_tensor':True,'compact_open_matrices':True},
 'status':'PASS'}
(ROOT/'results/open_tail_tensor.json').write_text(json.dumps(out,indent=2)+'\n')
print('full/barred/probe matrices saved; compact-basis identities PASS',flush=True)
print('PASS open full/barred tensor, elapsed',time.time()-tic,flush=True)
