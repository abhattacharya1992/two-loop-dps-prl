from derive_endpoint import *
rec=pickle.load(open(OUT/'leading_hard23_fresh.pkl','rb'))
ss={bareK:eK,bareL:eL,bareQ:eQ,barfK:fK,barfL:fL,barfQ:fQ,baref:ef}
c=xh+y-2*xh*y;b=(xh-y)**2+2*xh*(1-xh)*y*(1-y)
# F(A,K-Q) for A=K+r L; physical external e,f; barred quadratic products.
r=s.symbols('r')
F=c*ef*(barK2-barKQ+r*(barKL-barLQ))+(b+1-c)*(eK+r*eL)*(fK-fQ)+(c-1)*(eK-eQ)*(fK+r*fL)
check=[]
for si,wt,r0 in [(0,16*xh*y,0),(1,8*y*(xh-1),-1),(2,8*y,xh-1)]:
 rr=rec[si];direct=rr['N'][2].xreplace(ss);compact=wt*F.subs(r,r0)
 diff=s.factor(direct-compact);check.append(diff==0)
 print('source',si,'compact check',diff,flush=True)
with open(OUT/'leading_compact.tex','w') as fh:
 fh.write(r'''\[
 c=h+y-2hy,\quad b=(h-y)^2+2h(1-h)y(1-y),\qquad
 \mathcal F_A(a,b_T)=c(e\cdot f)\,\bar a\cdot_E\bar b_T
 +(b+1-c)(e\cdot a)(f\cdot b_T)+(c-1)(e\cdot b_T)(f\cdot a).
 \]
 Here $a,b_T$ are transverse Euclidean vectors, while $e\cdot a$ is the original mostly-minus scalar product. For physical external polarizations, the freshly contracted source numerators at hard pair 23 are
 \[
 N_{12,23}^{(2)}=16hy\mathcal F_A(K,K-q_T),\quad
 N_{23,23}^{(2)}=-8y(1-h)\mathcal F_A(K-L,K-q_T),\quad
 N_{31,23}^{(2)}=8y\mathcal F_A(K-(1-h)L,K-q_T).
 \]
 The formula retains barred scalar products. Equality of barred and full quadratic transverse invariants is not assumed. The full arbitrary external $d$-vector form is stored separately.'''+'\n')
assert all(check)
