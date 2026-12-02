import sympy as s
from itertools import product
from pathlib import Path
N=5
d=s.symbols('d')
p,Q,m,X,Y=[tuple(s.Integer(i==j) for j in range(N)) for i in range(N)]
syms={ (i,j):s.Symbol(['p','Q','m','X','Y'][i]+['p','Q','m','X','Y'][j]) for i in range(N) for j in range(i,N)}
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(c,a):return tuple(c*x for x in a)
def sub(a,b):return add(a,scale(-1,b))
def dot(a,b):return s.expand(sum(ai*bj*syms[tuple(sorted((i,j)))] for i,ai in enumerate(a) for j,bj in enumerate(b)))
def V(a,b,c,i,j,k):return [(1,[(i,j)],[(k,sub(a,b))]),(1,[(j,k)],[(i,sub(b,c))]),(1,[(k,i)],[(j,sub(c,a))])]
def contract(ts):
 parent={};gs=[];vs=[];coef=1
 def root(a):
  parent.setdefault(a,a)
  if parent[a]!=a:parent[a]=root(parent[a])
  return parent[a]
 for c,g,v in ts:coef*=c;gs+=g;vs+=v
 for a,b in gs:parent[root(a)]=root(b)
 for a,v in vs:root(a)
 groups={root(a):[] for a in parent}
 for a,v in vs:groups[root(a)].append(v)
 for vv in groups.values():
  if len(vv)==0:coef*=d
  elif len(vv)==2:coef*=dot(*vv)
  else:raise ValueError(vv)
 return coef
q=sub(Q,p)
v1=V(Q,scale(-1,p),scale(-1,q),'a','i','j')
v2=V(p,q,m,'i','j','b')
pol=[(1,[],[('a',X),('b',Y)])]
num=s.expand(sum(contract(t) for t in product(v1,v2,pol)))
print('NUM=',s.factor(num))
# Exact finite-width tensor reduction, retaining equal-complex-mass tadpole.
mass2,B0,T0=s.symbols('mass2 B0 T0')
q2=syms[1,1]
A=(T0/2+(mass2-q2/4)*B0)/(d-1)
B=((d-2)*T0/2+(d*q2/4-mass2)*B0)/((d-1)*q2)
pvars=[syms[0,j] for j in range(N)]
def moment_mon(exponents):
 powers=[j for j,n in enumerate(exponents) for _ in range(n)]
 if len(powers)==0:return B0
 if powers==[0]:return T0+mass2*B0
 if 0 in powers:raise ValueError(powers)
 if len(powers)==1:return syms[1,powers[0]]*B0/2
 if len(powers)==2:
  i,j=powers
  return A*syms[tuple(sorted((i,j)))]+B*syms[tuple(sorted((1,i)))]*syms[tuple(sorted((1,j)))]
 raise ValueError(powers)
result=s.factor(sum(coef*moment_mon(exps) for exps,coef in s.Poly(num,*pvars).terms()))
print('INTEGRATED=',result)
print('ZERO_WIDTH=',s.factor(result.subs({T0:0,mass2:0})))
(Path(__file__).parent/'bubble_tensor_output.txt').write_text('NUM='+str(num)+'\nRESULT='+str(result)+'\nZERO_WIDTH='+str(s.factor(result.subs({T0:0,mass2:0})))+'\n')
# Assert exact agreement with independently stated compact open-tensor result.
QX,QY,Qm,XY,mX=syms[1,3],syms[1,4],syms[1,2],syms[3,4],syms[2,3]
compact=B0*(3*(Qm*XY-mX*QY)+(d*QX*QY-q2*XY)/(2*(d-1)))
compact+=(XY*((5-4*d)*T0-(6*d-8)*mass2*B0)+QX*QY/q2*(2*d-3)*(2*mass2*B0-(d-2)*T0))/(d-1)
assert s.factor(result-compact)==0
assert s.factor(d*A+B*q2-(T0+mass2*B0))==0
assert s.factor(A*q2+B*q2**2-(q2**2*B0/4+q2*T0/2))==0
print('PASS: finite-width bubble tensor and both independent moment contractions')
