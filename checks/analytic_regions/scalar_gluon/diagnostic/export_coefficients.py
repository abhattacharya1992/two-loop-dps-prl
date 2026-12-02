from pathlib import Path
import pickle,sys,sympy as s,json
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root/'regenerated/source'))
import exact_scalar as a
with open(root/'diagnostic/physical_correlated.pkl','rb') as f:data=pickle.load(f)
with open(root/'diagnostic/physical_Cm1_compact.pkl','rb') as f:compact=pickle.load(f)
w=compact['variable'];x,z,xh=a.x,a.z,a.xh
raw=next(r['Cm1'] for r in data if r['source']==2 and r['hard']==3)
# Strip exactly the signed physical denominators from this single graph.
DL,DS,DH=s.symbols('DL DS DH');Dl,Ds,Dh=compact['Dl'],compact['Ds'],compact['Dh']
rr=raw.xreplace({s.expand(Dl):DL,s.expand(Ds):DS,s.expand(Dh):DH,s.expand(-Dh):-DH})
F=16*(x-1)*(x-xh)**2*(x-z)
N=s.cancel(rr*F*DL*DS*DH)
assert not N.has(DL,DS,DH)
pols=[a.eL,a.eQ,a.ef,a.fK,a.fL,a.fQ];pcs=s.Poly(N,*pols);items={}
for mon,c in pcs.terms():
 if mon==(0,0,1,0,0,0):
  vl=[w,a.y,a.L2,a.LQ];temp=s.Poly(c,*vl)
  items[mon]=s.Add(*(s.factor(cc)*s.prod(v**k for v,k in zip(vl,m)) for m,cc in temp.terms()))
 else:items[mon]=s.factor(c)
print('N31 coefficient table')
for mon,c in items.items():print(mon,c)
(root/'diagnostic/N31_coefficients.json').write_text(json.dumps({','.join(map(str,m)):str(c) for m,c in items.items()},indent=2)+'\n')
with open(root/'diagnostic/N31_coefficients.pkl','wb') as f:pickle.dump(items,f)
# Latex with moderate length display per tensor monomial.
ls=[r'\subsection{Explicit open-tensor numerator of the physical arc}',r'Put $a=x-z$, $b=x_h-z$, and $t=2x-x_h-1$. The affine numerator in Eq.~\eqref{eq:physical-v-coeff} is',r'\begin{equation}',r'P(w)=\frac{N_{31}(w)-\displaystyle\frac{(e\cdot f)zb t(a^2+x-1)}{x(a-1)}D_s(w)}{16(x-1)(x-x_h)^2a}.',r'\end{equation}',r'The following coefficients completely specify $N_{31}$; the notation $eL=e\cdot L$, $fK=f\cdot K$, etc. denotes Minkowski transverse products. Here $L2=\boldsymbol L^2$ and $LQ=\boldsymbol L\cdot\boldsymbol q$.']
for mon,c in items.items():
 label=' '.join(str(p) for p,k in zip(pols,mon) for _ in range(k))
 if mon==(0,0,1,0,0,0):
  vl=[w,a.y,a.L2,a.LQ];temp=s.Poly(c,*vl)
  ls.append(r'For the coefficient of $ef$, write $N_g=G_w(w-z)+G_y y+G_T(L2-LQ)$, where')
  for name,var in [('G_w',w),('G_y',a.y),('G_T',a.L2)]:
   cc=s.factor(s.diff(c,var));ls += [r'\begin{equation}',name+'='+s.latex(cc)+'.',r'\end{equation}']
 else:
  ls += [r'\begin{equation}',r'N_{'+label.replace(' ','\,')+'}='+s.latex(c)+'.',r'\end{equation}']
(root/'diagnostic/physical_coefficients.tex').write_text('\n'.join(ls)+'\n')
